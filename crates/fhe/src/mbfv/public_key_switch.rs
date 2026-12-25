use fhe_math::rq::{Ntt, Poly, PowerBasis};

use rand::{CryptoRng, Rng as RngCore};
use zeroize::Zeroizing;

use crate::bfv::{Ciphertext, Parameters, PublicKey, SecretKey};
use crate::{Error, Result};

use super::{Aggregate, NoiseFlooding};

/// A party's share in the public key switch protocol.
///
/// Each party uses the `PublicKeySwitchShare` to generate their share of the
/// new ciphertext and participate in the "Protocol 4: PubKeySwitch" protocol detailed in [Multiparty BFV](https://eprint.iacr.org/2020/304.pdf) p7. Use the [`Aggregate`] impl to combine the shares into a [`Ciphertext`].
pub struct PublicKeySwitchShare {
    pub(crate) par: Parameters,
    /// The first component of the input ciphertext
    pub(crate) c0: Poly<Ntt>,
    pub(crate) h0_share: Poly<Ntt>,
    pub(crate) h1_share: Poly<Ntt>,
}

impl PublicKeySwitchShare {
    /// Participate in a new PubKeySwitch protocol.
    ///
    /// 1. *Private input*: BFV secret key share
    /// 2. *Public input*: BFV output public key
    /// 3. *Public input*: Ciphertext
    /// 4. *Public input*: Noise flooding, sized from a bound on the ciphertext
    ///    noise
    ///
    /// The noise budget is checked for an output key held by a single party. If
    /// `public_key` is a collective key, first check that
    /// [`NoiseFlooding::public_key_switch_output_noise_bound`] succeeds for its
    /// number of parties.
    pub fn new<R: RngCore + CryptoRng>(
        sk_share: &SecretKey,
        public_key: &PublicKey,
        ct: &Ciphertext,
        flooding: &NoiseFlooding,
        rng: &mut R,
    ) -> Result<Self> {
        if sk_share.par != public_key.par {
            return Err(Error::ParameterMismatch {
                left: crate::error::ParameterSource::SecretKey,
                right: crate::error::ParameterSource::PublicKey,
            });
        }
        if public_key.par != ct.par {
            return Err(Error::ParameterMismatch {
                left: crate::error::ParameterSource::PublicKey,
                right: crate::error::ParameterSource::Ciphertext,
            });
        }
        ct.validate_for(&ct.par)?;
        if ct.len() != 2 {
            return Err(crate::error::CiphertextError::InvalidPolynomialCount {
                operation: crate::error::CiphertextOperation::MultipartyKeySwitch,
                actual: ct.len(),
                expected: 2,
            }
            .into());
        }
        flooding.validate_for(ct)?;
        flooding.public_key_switch_output_noise_bound(1)?;
        let par = sk_share.par.clone();

        // Get appropriate context / level for the following computations
        let mut pk_ct = public_key.c.clone();
        while pk_ct.level != ct.level {
            pk_ct.switch_down()?;
        }
        let ctx = par.context_at_level(ct.level)?;

        let mut s = Zeroizing::new(
            Poly::<PowerBasis>::from_signed_coefficients(sk_share.coeffs.as_ref(), ctx)?.into_ntt(),
        );
        s.disallow_variable_time_computations();

        let u = Zeroizing::new(Poly::<Ntt>::small(ctx, par.inner.variance, rng)?);
        // Only e0 needs to flood the ciphertext noise. The noise from u and e1 is
        // independent of the input ciphertext and of the secret key share.
        let e0 = flooding.sample(rng)?;
        let e1 = Zeroizing::new(Poly::<Ntt>::small(ctx, par.inner.variance, rng)?);

        let mut h0 = pk_ct.c[0].clone();
        h0.disallow_variable_time_computations();
        h0 *= u.as_ref();
        *s.as_mut() *= &ct.c[1];
        h0 += s.as_ref();
        h0 += e0.as_ref();

        let mut h1 = pk_ct.c[1].clone();
        h1.disallow_variable_time_computations();
        h1 *= u.as_ref();
        h1 += e1.as_ref();

        let variable_time = crate::VariableTime::new(crate::PublicData::assert_public());
        h0.allow_variable_time_computations(variable_time);
        h1.allow_variable_time_computations(variable_time);

        Ok(Self {
            par,
            c0: ct.c[0].clone(),
            h0_share: h0,
            h1_share: h1,
        })
    }
}

impl Aggregate<PublicKeySwitchShare> for Ciphertext {
    fn from_shares<T>(iter: T) -> Result<Self>
    where
        T: IntoIterator<Item = PublicKeySwitchShare>,
    {
        let mut shares = iter.into_iter();
        let share = shares
            .next()
            .ok_or(crate::error::MultipartyError::NoShares)?;
        let mut h0 = share.h0_share;
        let mut h1 = share.h1_share;
        for sh in shares {
            h0 += &sh.h0_share;
            h1 += &sh.h1_share;
        }

        let c0 = &share.c0 + &h0;

        Ciphertext::from_components(vec![c0, h1], &share.par)
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use rand::rng;

    use crate::{
        bfv::{Encoding, Parameters, Plaintext, PublicKey, SecretKey},
        mbfv::{
            AggregateIter, CommonRandomPoly, NoiseFlooding, PublicKeyShare, PublicKeySwitchShare,
        },
    };

    const NUM_PARTIES: usize = 11;
    const SECURITY: usize = NoiseFlooding::MIN_STATISTICAL_SECURITY;

    struct Party {
        sk_share: SecretKey,
        pk_share: PublicKeyShare,
    }

    #[test]
    fn encrypt_keyswitch_decrypt() {
        let mut rng = rng();
        for par in [
            Parameters::test_parameters(2, 16),
            Parameters::test_parameters(6, 32),
        ] {
            // The 62-bit modulus of the last level cannot fit the flooding noise.
            for level in 0..par.max_level() {
                for _ in 0..20 {
                    let crp = CommonRandomPoly::new(&par, &mut rng).unwrap();

                    // Parties collectively generate public key
                    let mut parties: Vec<Party> = vec![];
                    for _ in 0..NUM_PARTIES {
                        let sk_share = SecretKey::generate(&par, &mut rng);
                        let pk_share =
                            PublicKeyShare::new(&sk_share, crp.clone(), &mut rng).unwrap();
                        parties.push(Party { sk_share, pk_share })
                    }

                    let public_key: PublicKey = parties
                        .iter()
                        .map(|p| p.pk_share.clone())
                        .aggregate()
                        .unwrap();

                    // Use it to encrypt a random polynomial ct1
                    let pt1 = Plaintext::encode_at_level(
                        &par,
                        &fhe_math::zq::Modulus::new(par.plaintext_modulus_u64().unwrap())
                            .unwrap()
                            .random_vec(par.degree(), &mut rng),
                        Encoding::Polynomial,
                        level,
                    )
                    .unwrap();
                    let ct1 = Arc::new(public_key.encrypt(&pt1, &mut rng).unwrap());

                    // Key switch ct1 to a new keypair
                    let sk_out = SecretKey::generate(&par, &mut rng);
                    let pk_out = PublicKey::from_secret_key(&sk_out, &mut rng);
                    let bound =
                        NoiseFlooding::fresh_ciphertext_noise_bound(&par, level, NUM_PARTIES)
                            .unwrap();
                    let flooding =
                        NoiseFlooding::new(&par, level, NUM_PARTIES, &bound, SECURITY).unwrap();
                    let ct2 = parties
                        .iter()
                        .map(|p| {
                            PublicKeySwitchShare::new(
                                &p.sk_share,
                                &pk_out,
                                &ct1,
                                &flooding,
                                &mut rng,
                            )
                        })
                        .aggregate()
                        .unwrap();

                    let pt2 = sk_out.decrypt(&ct2).unwrap();
                    assert_eq!(pt1.poly_ntt, pt2.poly_ntt);
                }
            }
        }
    }

    #[test]
    fn rejects_unrelinearized_and_empty_ciphertexts() {
        let params = Parameters::test_parameters(2, 16);
        let mut rng = rng();
        let sk = SecretKey::generate(&params, &mut rng);
        let pk = PublicKey::from_secret_key(&sk, &mut rng);
        let pt = Plaintext::encode(&params, &[3u64], Encoding::Polynomial).unwrap();
        let ct: crate::bfv::Ciphertext = sk.encrypt(&pt, &mut rng).unwrap();
        let bound = NoiseFlooding::fresh_ciphertext_noise_bound(&params, 0, 1).unwrap();
        let flooding = NoiseFlooding::new(&params, 0, 1, &bound, SECURITY).unwrap();
        assert!(PublicKeySwitchShare::new(&sk, &pk, &ct, &flooding, &mut rng).is_ok());
        assert!(matches!(
            PublicKeySwitchShare::new(&sk, &pk, &(ct.multiply(&ct).unwrap()), &flooding, &mut rng),
            Err(crate::Error::Ciphertext(
                crate::error::CiphertextError::InvalidPolynomialCount { actual: 3, .. }
            ))
        ));
        assert!(
            PublicKeySwitchShare::new(
                &sk,
                &pk,
                &crate::bfv::Ciphertext::invalid_empty(&params),
                &flooding,
                &mut rng
            )
            .is_err()
        );
    }
}
