//! Noise flooding ("smudging") for the multiparty key-switching protocols.

use fhe_math::rq::{Ntt, Poly, PowerBasis};
use num_bigint::BigUint;
use rand::{CryptoRng, Rng as RngCore};
use zeroize::Zeroizing;

use crate::bfv::{Ciphertext, Parameters};
use crate::error::{MultipartyError, ParameterSource};
use crate::{Error, Result};

/// Public description of the noise that hides the ciphertext noise in
/// decryption and key-switching shares.
///
/// Aggregating shares reveals the noise of the input ciphertext, which depends
/// on the secret keys and on the encrypted computation. Each party therefore
/// adds fresh noise that is exponentially larger than the ciphertext noise. All
/// parties must agree on this public value before computing their shares.
///
/// # Noise distribution
///
/// For ring degree `N`, a bound `B` on the infinity norm of the ciphertext
/// noise and a statistical security of `λ` bits, every coefficient is uniform
/// in `[-2^k, 2^k)`, where `k` is the smallest integer such that
/// `2^k >= 2^λ * N * B`. Shifting this distribution by the ciphertext noise
/// changes it by a statistical distance of at most `2^-(λ + 1)` over all `N`
/// coefficients. The noise of one honest party is enough.
///
/// The [Multiparty BFV](https://eprint.iacr.org/2020/304.pdf) paper instead
/// samples a Gaussian of *variance* `2^λ' * σ_ct^2`, that is a standard
/// deviation larger by a factor `2^(λ'/2)`. Its example of `λ' = 128` thus
/// widens the noise by 64 bits, comparable to `λ = 64` here.
///
/// # Security assumptions
///
/// * Parties follow the protocol (the adversary is passive), and at least one
///   party that contributes a share is honest.
/// * `ciphertext_noise_bound` really bounds the noise. It cannot be checked
///   from the ciphertext: an underestimate silently weakens the protection. Do
///   not take it from an untrusted party.
/// * The statistical loss adds up. After releasing shares for `Q` ciphertexts,
///   or `Q` times for the same one, only `λ - log2(Q)` bits remain.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NoiseFlooding {
    par: Parameters,
    level: usize,
    num_parties: usize,
    ciphertext_noise_bound: BigUint,
    /// Each coefficient is uniform in `[-2^log_bound, 2^log_bound)`.
    log_bound: usize,
}

impl NoiseFlooding {
    /// Smallest accepted statistical security, in bits.
    pub const MIN_STATISTICAL_SECURITY: usize = 40;

    /// Size the flooding noise for ciphertexts at `level` whose noise has an
    /// infinity norm of at most `ciphertext_noise_bound`, when `num_parties`
    /// shares are aggregated.
    ///
    /// The noise is relative to the encoded plaintext, as measured by
    /// [`SecretKey::measure_noise_vartime`](crate::bfv::SecretKey::measure_noise_vartime).
    /// Start from [`Self::fresh_ciphertext_noise_bound`] and account for every
    /// homomorphic operation. Adding ciphertexts adds their bounds, plus one
    /// per addition for plaintext rounding.
    ///
    /// Returns an error if `statistical_security` is less than
    /// [`Self::MIN_STATISTICAL_SECURITY`], or if the ciphertext modulus at
    /// `level` is too small for the result to decrypt correctly.
    pub fn new(
        par: &Parameters,
        level: usize,
        num_parties: usize,
        ciphertext_noise_bound: &BigUint,
        statistical_security: usize,
    ) -> Result<Self> {
        if statistical_security < Self::MIN_STATISTICAL_SECURITY {
            return Err(MultipartyError::InsufficientStatisticalSecurity {
                actual: statistical_security,
                minimum: Self::MIN_STATISTICAL_SECURITY,
            }
            .into());
        }
        if num_parties == 0 {
            return Err(MultipartyError::NoShares.into());
        }
        let modulus_bits = par.context_at_level(level)?.modulus().bits();

        // ceil(log2(N * B)), treating a noiseless ciphertext as B = 1.
        let shift_bound = (ciphertext_noise_bound * par.degree()).max(BigUint::from(par.degree()));
        let log_bound = (shift_bound - 1u32)
            .bits()
            .saturating_add(statistical_security as u64);
        // Reject before computing 2^log_bound, which could be arbitrarily large.
        if log_bound >= modulus_bits {
            return Err(MultipartyError::FloodingNoiseTooLarge {
                noise_bits: log_bound,
                maximum_bits: max_noise(par, level)?.bits(),
            }
            .into());
        }

        let flooding = Self {
            par: par.clone(),
            level,
            num_parties,
            ciphertext_noise_bound: ciphertext_noise_bound.clone(),
            log_bound: log_bound as usize,
        };
        flooding.check_correctness(&flooding.output_noise_bound())?;
        Ok(flooding)
    }

    /// Worst-case noise of a fresh ciphertext at `level`, encrypted under a
    /// collective public key aggregated from `num_parties` shares.
    ///
    /// The bound always holds, rather than with high probability. It assumes
    /// keys and ciphertexts honestly generated by this library.
    pub fn fresh_ciphertext_noise_bound(
        par: &Parameters,
        level: usize,
        num_parties: usize,
    ) -> Result<BigUint> {
        par.context_at_level(level)?;
        // The noise is u * e_pk + e1 + e2 * s.
        Ok(public_key_noise_bound(par, level, num_parties) + error_bound(par))
    }

    /// Bound on the absolute value of the noise added by each party.
    #[must_use]
    pub fn flooding_bound(&self) -> BigUint {
        BigUint::from(1u32) << self.log_bound
    }

    /// Bound on the noise after aggregating all [`DecryptionShare`]s or
    /// [`SecretKeySwitchShare`]s.
    ///
    /// This is the bound to use when flooding the output of a key switch in a
    /// later protocol.
    ///
    /// [`DecryptionShare`]: super::DecryptionShare
    /// [`SecretKeySwitchShare`]: super::SecretKeySwitchShare
    #[must_use]
    pub fn output_noise_bound(&self) -> BigUint {
        &self.ciphertext_noise_bound + self.flooding_bound() * self.num_parties
    }

    /// Bound on the noise after aggregating all [`PublicKeySwitchShare`]s, when
    /// the output public key was aggregated from `output_key_parties` shares
    /// (one for an ordinary key).
    ///
    /// Returns an error if the output might not decrypt correctly.
    ///
    /// [`PublicKeySwitchShare`]: super::PublicKeySwitchShare
    pub fn public_key_switch_output_noise_bound(
        &self,
        output_key_parties: usize,
    ) -> Result<BigUint> {
        let encryption = public_key_noise_bound(&self.par, self.level, output_key_parties);
        let bound = self.output_noise_bound() + encryption * self.num_parties;
        self.check_correctness(&bound)?;
        Ok(bound)
    }

    /// Check that this value was created for the parameters and level of `ct`.
    pub(crate) fn validate_for(&self, ct: &Ciphertext) -> Result<()> {
        if self.par != ct.par {
            return Err(Error::ParameterMismatch {
                left: ParameterSource::NoiseFlooding,
                right: ParameterSource::Ciphertext,
            });
        }
        if self.level != ct.level {
            return Err(Error::InvalidLevel {
                level: ct.level,
                min_level: self.level,
                max_level: self.level,
            });
        }
        Ok(())
    }

    /// Sample the flooding noise.
    ///
    /// The noise is `v - 2^k` with `v` uniform over `k + 1` bits, so neither
    /// rejection sampling nor big-integer arithmetic touches secret values.
    pub(crate) fn sample<R: RngCore + CryptoRng>(
        &self,
        rng: &mut R,
    ) -> Result<Zeroizing<Poly<Ntt>>> {
        let ctx = self.par.context_at_level(self.level)?;
        let degree = self.par.degree();
        let radix = BigUint::from(1u32) << 64;

        // The most significant limb holds the 1 to 64 leading bits.
        let lower_limbs = self.log_bound / 64;
        let mut mask = u64::MAX >> (63 - self.log_bound % 64);

        let mut noise = Zeroizing::new(Poly::<PowerBasis>::zero(ctx));
        let mut limb = Zeroizing::new(vec![0u64; degree]);
        for _ in 0..=lower_limbs {
            limb.iter_mut().for_each(|v| *v = rng.next_u64() & mask);
            *noise.as_mut() *= &radix;
            *noise.as_mut() +=
                Zeroizing::new(Poly::<PowerBasis>::from_coefficients(&limb, ctx)?).as_ref();
            mask = u64::MAX;
        }
        *noise.as_mut() -= &Poly::<PowerBasis>::from_biguint_coefficients(
            &vec![self.flooding_bound(); degree],
            ctx,
        )?;

        let noise = std::mem::replace(noise.as_mut(), Poly::<PowerBasis>::zero(ctx));
        Ok(Zeroizing::new(noise.into_ntt()))
    }

    fn check_correctness(&self, noise_bound: &BigUint) -> Result<()> {
        let maximum = max_noise(&self.par, self.level)?;
        if noise_bound > &maximum {
            return Err(MultipartyError::FloodingNoiseTooLarge {
                noise_bits: noise_bound.bits(),
                maximum_bits: maximum.bits(),
            }
            .into());
        }
        Ok(())
    }
}

/// Largest noise for which decryption is guaranteed: `q / 4t`. Decryption fails
/// around `q / 2t`; the factor of two absorbs plaintext and scaling roundings.
fn max_noise(par: &Parameters, level: usize) -> Result<BigUint> {
    Ok(par.context_at_level(level)?.modulus() / (par.plaintext_modulus() * 4u32))
}

/// Largest absolute value of the centered binomial error and key distribution.
fn error_bound(par: &Parameters) -> BigUint {
    BigUint::from(par.noise_variance()) * 2u32
}

/// Worst-case value of `u * e_pk + e * s`, the noise that encrypting under a
/// public key adds in addition to the error on the first component. Here
/// `e_pk` and `s` are the noise and the secret of a key with `num_parties`
/// shares, while `u` and `e` are fresh errors.
fn public_key_noise_bound(par: &Parameters, level: usize, num_parties: usize) -> BigUint {
    let error = error_bound(par);
    let secret = &error * num_parties;
    let mut key_noise = secret.clone();
    if level > 0 {
        // Every modulus switch at least halves the noise and adds at most
        // (1 + N * |s|) / 2 of rounding, so all roundings sum to at most
        // 1 + N * |s|.
        key_noise += &secret * par.degree() + 1u32;
    }
    (key_noise + secret) * error * par.degree()
}

#[cfg(test)]
mod tests {
    use super::NoiseFlooding;
    use crate::Error;
    use crate::bfv::{Ciphertext, Encoding, Parameters, Plaintext, PublicKey, SecretKey};
    use crate::error::MultipartyError;
    use crate::mbfv::{
        AggregateIter, CommonRandomPoly, DecryptionShare, PublicKeyShare, PublicKeySwitchShare,
        SecretKeySwitchShare,
    };
    use fhe_math::rq::{Ntt, Poly, PowerBasis};
    use num_bigint::{BigInt, BigUint};
    use rand::rng;
    use std::sync::Arc;

    const SECURITY: usize = NoiseFlooding::MIN_STATISTICAL_SECURITY;

    fn centered(poly: &Poly<Ntt>) -> Vec<BigInt> {
        let q = poly.ctx().modulus();
        Vec::<BigUint>::from(&poly.to_power_basis())
            .into_iter()
            .map(|c| {
                if &c * 2u32 > *q {
                    BigInt::from(c) - BigInt::from(q.clone())
                } else {
                    BigInt::from(c)
                }
            })
            .collect()
    }

    /// Infinity norm of the ciphertext noise.
    fn noise(sk: &SecretKey, ct: &Ciphertext, pt: &Plaintext) -> BigUint {
        let s = Poly::<PowerBasis>::from_signed_coefficients(&sk.coeffs, ct.c[0].ctx())
            .unwrap()
            .into_ntt();
        let mut phase = &ct.c[1] * &s;
        phase += &ct.c[0];
        phase -= &pt.to_poly();
        centered(&phase)
            .iter()
            .map(|c| c.magnitude().clone())
            .max()
            .unwrap()
    }

    fn sum_keys(shares: &[SecretKey]) -> SecretKey {
        let mut coeffs = vec![0i64; shares[0].coeffs.len()];
        for share in shares {
            coeffs
                .iter_mut()
                .zip(share.coeffs.iter())
                .for_each(|(a, b)| *a += b);
        }
        SecretKey::new(coeffs, &shares[0].par)
    }

    #[test]
    fn noise_size_follows_ciphertext_bound() {
        let par = Parameters::test_parameters(3, 16);
        for (bound, security, expected) in [
            (0u64, 40, 44),
            (1, 40, 44),
            (2, 40, 45),
            (1 << 20, 40, 64),
            ((1 << 20) + 1, 40, 65),
            (1 << 20, 64, 88),
        ] {
            let flooding = NoiseFlooding::new(&par, 0, 3, &bound.into(), security).unwrap();
            assert_eq!(flooding.flooding_bound(), BigUint::from(1u32) << expected);
        }
    }

    #[test]
    fn samples_cover_exactly_the_expected_range() {
        let mut rng = rng();
        let par = Parameters::test_parameters(3, 256);
        // Exercise sampling on both sides of the 64-bit limb boundaries.
        for log_bound in [48usize, 62, 63, 64, 65, 126, 127, 128] {
            let mut flooding =
                NoiseFlooding::new(&par, 0, 1, &BigUint::from(1u32), SECURITY).unwrap();
            flooding.log_bound = log_bound;
            let bound = BigInt::from(flooding.flooding_bound());
            let samples = (0..20)
                .flat_map(|_| centered(&flooding.sample(&mut rng).unwrap()))
                .collect::<Vec<_>>();
            assert!(samples.iter().all(|e| *e >= -&bound && *e < bound));
            // Each of the eight equal slices of the range is hit: missing one
            // has probability below 2^-900.
            for slice in 0..8 {
                let low = -&bound + &bound * slice / 4;
                let high = &low + &bound / 4;
                assert!(samples.iter().any(|e| *e >= low && *e < high));
            }
        }
    }

    #[test]
    fn rejects_unsupported_settings() {
        let par = Parameters::test_parameters(2, 16);
        let one = BigUint::from(1u32);
        assert_eq!(
            NoiseFlooding::new(&par, 0, 1, &one, SECURITY - 1).unwrap_err(),
            Error::Multiparty(MultipartyError::InsufficientStatisticalSecurity {
                actual: SECURITY - 1,
                minimum: SECURITY,
            })
        );
        assert_eq!(
            NoiseFlooding::new(&par, 0, 0, &one, SECURITY).unwrap_err(),
            Error::Multiparty(MultipartyError::NoShares)
        );
        assert!(matches!(
            NoiseFlooding::new(&par, 2, 1, &one, SECURITY),
            Err(Error::InvalidLevel { .. })
        ));
        assert!(matches!(
            NoiseFlooding::new(&par, 0, 1, &one, usize::MAX),
            Err(Error::Multiparty(
                MultipartyError::FloodingNoiseTooLarge { .. }
            ))
        ));
    }

    #[test]
    fn enforces_the_modulus_limit() {
        // q has 124 bits and t = 1153, so q / 4t lies between 2^111 and 2^112.
        let par = Parameters::test_parameters(2, 16);
        let one = BigUint::from(1u32);
        let too_large = |result: crate::Result<NoiseFlooding>| {
            matches!(
                result,
                Err(Error::Multiparty(
                    MultipartyError::FloodingNoiseTooLarge { .. }
                ))
            )
        };
        // N = 16 contributes 4 bits, and the other terms must fit in 111.
        assert!(NoiseFlooding::new(&par, 0, 1, &one, 107).is_ok());
        assert!(too_large(NoiseFlooding::new(&par, 0, 1, &one, 108)));
        assert!(NoiseFlooding::new(&par, 0, 16, &one, 103).is_ok());
        assert!(too_large(NoiseFlooding::new(&par, 0, 16, &one, 104)));
        assert!(NoiseFlooding::new(&par, 0, 1, &(&one << 67), 40).is_ok());
        assert!(too_large(NoiseFlooding::new(&par, 0, 1, &(&one << 68), 40)));
        // The last level only has a 62-bit modulus.
        assert!(NoiseFlooding::new(&par, 1, 1, &one, 45).is_ok());
        assert!(too_large(NoiseFlooding::new(&par, 1, 1, &one, 46)));
    }

    #[test]
    fn largest_accepted_noise_decrypts() {
        let mut rng = rng();
        let par = Parameters::test_parameters(2, 16);
        let sk = SecretKey::generate(&par, &mut rng);
        for level in 0..=par.max_level() {
            let ctx = par.context_at_level(level).unwrap();
            let values = (0..16).map(|i| i * 1152 / 15).collect::<Vec<u64>>();
            let pt =
                Plaintext::encode_at_level(&par, &values, Encoding::Polynomial, level).unwrap();
            let maximum = super::max_noise(&par, level).unwrap();
            for error in [maximum.clone(), ctx.modulus() - &maximum] {
                let error = Poly::<PowerBasis>::from_biguint_coefficients(&vec![error; 16], ctx)
                    .unwrap()
                    .into_ntt();
                let ct = Ciphertext::from_components(
                    vec![&pt.to_poly() + &error, Poly::<Ntt>::zero(ctx)],
                    &par,
                )
                .unwrap();
                assert_eq!(noise(&sk, &ct, &pt), maximum);
                assert_eq!(sk.decrypt(&ct).unwrap(), pt);
            }
        }
    }

    #[test]
    fn rejects_flooding_for_another_ciphertext_kind() {
        let mut rng = rng();
        let par = Parameters::test_parameters(3, 16);
        let sk = SecretKey::generate(&par, &mut rng);
        let pk = PublicKey::from_secret_key(&sk, &mut rng);
        let ct = Arc::new(Ciphertext::trivial_zero(&par, 0).unwrap());
        let one = BigUint::from(1u32);

        let level = NoiseFlooding::new(&par, 1, 1, &one, SECURITY).unwrap();
        let foreign =
            NoiseFlooding::new(&Parameters::test_parameters(2, 16), 0, 1, &one, SECURITY).unwrap();
        for (flooding, is_level) in [(level, true), (foreign, false)] {
            for error in [
                DecryptionShare::new(&sk, &ct, &flooding, &mut rng).err(),
                SecretKeySwitchShare::new(&sk, &sk, ct.clone(), &flooding, &mut rng).err(),
                PublicKeySwitchShare::new(&sk, &pk, &ct, &flooding, &mut rng).err(),
            ] {
                if is_level {
                    assert!(matches!(error, Some(Error::InvalidLevel { .. })));
                } else {
                    assert!(matches!(error, Some(Error::ParameterMismatch { .. })));
                }
            }
        }
    }

    #[test]
    fn fresh_noise_bound_holds() {
        let mut rng = rng();
        for num_parties in [1, 7] {
            let par = Parameters::test_parameters(3, 64);
            let crp = CommonRandomPoly::new(&par, &mut rng).unwrap();
            let shares = (0..num_parties)
                .map(|_| SecretKey::generate(&par, &mut rng))
                .collect::<Vec<_>>();
            let pk: PublicKey = shares
                .iter()
                .map(|s| PublicKeyShare::new(s, crp.clone(), &mut rng))
                .aggregate()
                .unwrap();
            let sk = sum_keys(&shares);
            for level in 0..=par.max_level() {
                let bound =
                    NoiseFlooding::fresh_ciphertext_noise_bound(&par, level, num_parties).unwrap();
                let pt = Plaintext::zero(&par, level).unwrap();
                for _ in 0..20 {
                    let ct = pk.encrypt(&pt, &mut rng).unwrap();
                    assert!(noise(&sk, &ct, &pt) <= bound);
                }
            }
        }
    }

    /// Every protocol must flood the ciphertext noise and stay within the
    /// advertised output bound, even with a single contributing party.
    #[test]
    fn shares_flood_the_ciphertext_noise() {
        let mut rng = rng();
        let par = Parameters::test_parameters(3, 64);
        for level in 0..par.max_level() {
            for num_parties in [1, 4] {
                let sk_in = (0..num_parties)
                    .map(|_| SecretKey::generate(&par, &mut rng))
                    .collect::<Vec<_>>();
                let sk_out = (0..num_parties)
                    .map(|_| SecretKey::generate(&par, &mut rng))
                    .collect::<Vec<_>>();
                let sk_out_sum = sum_keys(&sk_out);
                let pk_out = PublicKey::from_secret_key(&sk_out[0], &mut rng);

                let pt =
                    Plaintext::encode_at_level(&par, &[7u64], Encoding::Polynomial, level).unwrap();
                let ct: Ciphertext = sum_keys(&sk_in).encrypt(&pt, &mut rng).unwrap();
                let ct = Arc::new(ct);
                let bound =
                    NoiseFlooding::fresh_ciphertext_noise_bound(&par, level, num_parties).unwrap();
                let flooding =
                    NoiseFlooding::new(&par, level, num_parties, &bound, SECURITY).unwrap();
                // All 64 coefficients falling below this has probability at
                // most 2^-256 for one party, and is no likelier for several.
                let minimum = flooding.flooding_bound() >> 4;

                let switched: Ciphertext = sk_in
                    .iter()
                    .zip(&sk_out)
                    .map(|(i, o)| SecretKeySwitchShare::new(i, o, ct.clone(), &flooding, &mut rng))
                    .aggregate()
                    .unwrap();
                let measured = noise(&sk_out_sum, &switched, &pt);
                assert!(measured >= minimum && measured <= flooding.output_noise_bound());

                // Decryption shares sum to the plaintext plus the noise.
                let decrypted: Ciphertext = sk_in
                    .iter()
                    .map(|s| Ok(DecryptionShare::new(s, &ct, &flooding, &mut rng)?.sks_share))
                    .aggregate()
                    .unwrap();
                let zero = SecretKey::new(vec![0; par.degree()], &par);
                let measured = noise(&zero, &decrypted, &pt);
                assert!(measured >= minimum && measured <= flooding.output_noise_bound());

                let switched: Ciphertext = sk_in
                    .iter()
                    .map(|s| PublicKeySwitchShare::new(s, &pk_out, &ct, &flooding, &mut rng))
                    .aggregate()
                    .unwrap();
                let measured = noise(&sk_out[0], &switched, &pt);
                assert!(measured >= minimum);
                assert!(measured <= flooding.public_key_switch_output_noise_bound(1).unwrap());
            }
        }
    }
}
