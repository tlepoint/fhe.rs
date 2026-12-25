use std::sync::Arc;

use fhe_math::rq::{Ntt, Poly, PowerBasis};
use itertools::Itertools;
use num_bigint::BigUint;
use rand::{CryptoRng, Rng as RngCore};
use zeroize::Zeroizing;

use crate::bfv::{Ciphertext, Parameters, Plaintext, SecretKey};
use crate::{Error, Result};

use super::{Aggregate, NoiseFlooding};

/// A party's share in the secret key switch protocol.
///
/// Each party uses the `SecretKeySwitchShare` to generate their share of the
/// new ciphertext and participate in the "Protocol 3: KeySwitch" protocol
/// detailed in [Multiparty BFV](https://eprint.iacr.org/2020/304.pdf) p7. Use the [`Aggregate`] impl to combine the
/// shares into a [`Ciphertext`].
///
/// Note: this protocol assumes the output key is split into the same number of
/// parties as the input key, and is likely only useful for niche scenarios.
pub struct SecretKeySwitchShare {
    pub(crate) par: Parameters,
    /// The original input ciphertext
    // Probably doesn't need to be Arc in real usage but w/e
    pub(crate) ct: Arc<Ciphertext>,
    pub(crate) h_share: Poly<Ntt>,
}

impl SecretKeySwitchShare {
    /// Participate in a new KeySwitch protocol
    ///
    /// 1. *Private input*: BFV input secret key share
    /// 2. *Private input*: BFV output secret key share
    /// 3. *Public input*: Input ciphertext to keyswitch
    /// 4. *Public input*: Noise flooding, sized from a bound on the ciphertext
    ///    noise
    pub fn new<R: RngCore + CryptoRng>(
        sk_input_share: &SecretKey,
        sk_output_share: &SecretKey,
        ct: Arc<Ciphertext>,
        flooding: &NoiseFlooding,
        rng: &mut R,
    ) -> Result<Self> {
        if sk_input_share.par != sk_output_share.par {
            return Err(Error::ParameterMismatch {
                left: crate::error::ParameterSource::InputSecretKey,
                right: crate::error::ParameterSource::OutputSecretKey,
            });
        }
        if sk_output_share.par != ct.par {
            return Err(Error::ParameterMismatch {
                left: crate::error::ParameterSource::OutputSecretKey,
                right: crate::error::ParameterSource::Ciphertext,
            });
        }
        // Note: M-BFV implementation only supports ciphertext of length 2
        if ct.len() != 2 {
            return Err(crate::error::CiphertextError::InvalidPolynomialCount {
                operation: crate::error::CiphertextOperation::MultipartyKeySwitch,
                actual: ct.len(),
                expected: 2,
            }
            .into());
        }
        flooding.validate_for(&ct)?;

        let par = sk_input_share.par.clone();
        let s_in = Zeroizing::new(
            Poly::<PowerBasis>::from_signed_coefficients(
                sk_input_share.coeffs.as_ref(),
                ct.c[0].ctx(),
            )?
            .into_ntt(),
        );
        let s_out = Zeroizing::new(
            Poly::<PowerBasis>::from_signed_coefficients(
                sk_output_share.coeffs.as_ref(),
                ct.c[0].ctx(),
            )?
            .into_ntt(),
        );

        // Sample error, exponentially larger than the ciphertext noise
        let e = flooding.sample(rng)?;

        // Create h_i share
        let mut h_share = s_in.as_ref() - s_out.as_ref();
        h_share.disallow_variable_time_computations();
        h_share *= &ct.c[1];
        h_share += e.as_ref();

        Ok(Self { par, ct, h_share })
    }
}

impl Aggregate<SecretKeySwitchShare> for Ciphertext {
    fn from_shares<T>(iter: T) -> Result<Self>
    where
        T: IntoIterator<Item = SecretKeySwitchShare>,
    {
        let mut shares = iter.into_iter();
        let share = shares
            .next()
            .ok_or(crate::error::MultipartyError::NoShares)?;
        let mut h = share.h_share;
        for sh in shares {
            h += &sh.h_share;
        }

        let c0 = &share.ct.c[0] + &h;
        let c1 = share.ct.c[1].clone();

        Ciphertext::from_components(vec![c0, c1], &share.par)
    }
}

/// A party's share in the decryption protocol.
///
/// Each party uses the `DecryptionShare` to generate their share of the
/// plaintext output. Note that this is a special case of the "Protocol 3:
/// KeySwitch" protocol detailed in [Multiparty BFV](https://eprint.iacr.org/2020/304.pdf) (p7), using an output key of zero. Use the
/// [`Aggregate`] impl to combine the shares into a [`Plaintext`].
pub struct DecryptionShare {
    pub(crate) sks_share: SecretKeySwitchShare,
}

impl DecryptionShare {
    /// Participate in a new Decryption protocol.
    ///
    /// 1. *Private input*: BFV input secret key share
    /// 2. *Public input*: Ciphertext to decrypt
    /// 3. *Public input*: Noise flooding, sized from a bound on the ciphertext
    ///    noise
    pub fn new<R: RngCore + CryptoRng>(
        sk_input_share: &SecretKey,
        ct: &Arc<Ciphertext>,
        flooding: &NoiseFlooding,
        rng: &mut R,
    ) -> Result<Self> {
        let par = &sk_input_share.par;
        let zero = SecretKey::new(vec![0; par.degree()], par);
        let sks_share =
            SecretKeySwitchShare::new(sk_input_share, &zero, ct.clone(), flooding, rng)?;
        Ok(DecryptionShare { sks_share })
    }
}

impl Aggregate<DecryptionShare> for Plaintext {
    fn from_shares<T>(iter: T) -> Result<Self>
    where
        T: IntoIterator<Item = DecryptionShare>,
    {
        let sks_shares = iter.into_iter().map(|s| s.sks_share);
        let ct = Ciphertext::from_shares(sks_shares)?;

        // Note: during SKS, c[1]*sk has already been added to c[0].
        let mut c = Zeroizing::new(ct.c[0].clone());
        c.disallow_variable_time_computations();
        let ctx = c.ctx().clone();
        let c_inner = std::mem::replace(c.as_mut(), Poly::<Ntt>::zero(&ctx));
        let c = c_inner.into_power_basis();

        // The true decryption part is done during SKS; all that is left is to scale
        let ctx_lvl = ct.par.context_level_at(ct.level)?;
        let d = Zeroizing::new(c.scale(&ctx_lvl.cipher_plain_context.scaler)?);

        let v: Vec<BigUint> = Vec::<BigUint>::from(d.as_ref())
            .into_iter()
            .map(|vi| vi + ct.par.plaintext_modulus())
            .collect_vec();

        let mut w = v[..ct.par.degree()].to_vec();
        let q_poly = d.as_ref().ctx().modulus();
        w.iter_mut().for_each(|wi| *wi %= q_poly);

        ct.par.inner.plaintext.reduce_vec(&mut w);

        let poly =
            Poly::<PowerBasis>::from_biguint_coefficients(w.as_slice(), ct.c[0].ctx())?.into_ntt();

        let pt = Plaintext {
            par: ct.par.clone(),

            poly_ntt: poly,
        };

        Ok(pt)
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use rand::rng;

    use crate::{
        bfv::{Encoding, Parameters, Plaintext, PublicKey, SecretKey},
        mbfv::{
            Aggregate, AggregateIter, CommonRandomPoly, DecryptionShare, NoiseFlooding,
            PublicKeyShare, SecretKeySwitchShare,
        },
    };

    const NUM_PARTIES: usize = 11;
    const SECURITY: usize = NoiseFlooding::MIN_STATISTICAL_SECURITY;

    struct Party {
        sk_share: SecretKey,
        pk_share: PublicKeyShare,
    }

    #[test]
    fn encrypt_decrypt() {
        let mut rng = rng();
        for par in [
            Parameters::test_parameters(2, 16),
            Parameters::test_parameters(6, 32),
        ] {
            // The 62-bit modulus of the last level cannot fit the flooding noise.
            for level in 0..par.max_level() {
                for _ in 0..20 {
                    let crp = CommonRandomPoly::new(&par, &mut rng).unwrap();

                    let mut parties: Vec<Party> = vec![];

                    // Parties collectively generate public key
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

                    // Use it to encrypt a random polynomial
                    let q =
                        fhe_math::zq::Modulus::new(par.plaintext_modulus_u64().unwrap()).unwrap();
                    let pt1 = Plaintext::encode_at_level(
                        &par,
                        &q.random_vec(par.degree(), &mut rng),
                        Encoding::Polynomial,
                        level,
                    )
                    .unwrap();
                    let ct = Arc::new(public_key.encrypt(&pt1, &mut rng).unwrap());

                    let bound =
                        NoiseFlooding::fresh_ciphertext_noise_bound(&par, level, NUM_PARTIES)
                            .unwrap();
                    let flooding =
                        NoiseFlooding::new(&par, level, NUM_PARTIES, &bound, SECURITY).unwrap();

                    // Parties perform a collective decryption
                    let decryption_shares = parties
                        .iter()
                        .map(|p| DecryptionShare::new(&p.sk_share, &ct, &flooding, &mut rng));
                    let pt2 = Plaintext::from_shares(decryption_shares).unwrap();

                    assert_eq!(pt1.poly_ntt, pt2.poly_ntt);
                }
            }
        }
    }

    #[test]
    fn encrypt_keyswitch_decrypt() {
        let mut rng = rng();
        for par in [
            Parameters::test_parameters(3, 16),
            Parameters::test_parameters(6, 32),
        ] {
            // Flooding twice needs a modulus of at least three primes.
            for level in 0..par.max_level() - 1 {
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

                    let public_key =
                        PublicKey::from_shares(parties.iter().map(|p| p.pk_share.clone())).unwrap();

                    // Use it to encrypt a random polynomial ct1
                    let q =
                        fhe_math::zq::Modulus::new(par.plaintext_modulus_u64().unwrap()).unwrap();
                    let pt1 = Plaintext::encode_at_level(
                        &par,
                        &q.random_vec(par.degree(), &mut rng),
                        Encoding::Polynomial,
                        level,
                    )
                    .unwrap();
                    let ct1 = Arc::new(public_key.encrypt(&pt1, &mut rng).unwrap());

                    // Key switch ct1 to a different set of parties
                    let mut out_parties = Vec::new();
                    for _ in 0..NUM_PARTIES {
                        let sk_share = SecretKey::generate(&par, &mut rng);
                        let pk_share =
                            PublicKeyShare::new(&sk_share, crp.clone(), &mut rng).unwrap();
                        out_parties.push(Party { sk_share, pk_share })
                    }
                    let bound =
                        NoiseFlooding::fresh_ciphertext_noise_bound(&par, level, NUM_PARTIES)
                            .unwrap();
                    let flooding =
                        NoiseFlooding::new(&par, level, NUM_PARTIES, &bound, SECURITY).unwrap();
                    let ct2 = parties
                        .iter()
                        .zip(out_parties.iter())
                        .map(|(ip, op)| {
                            SecretKeySwitchShare::new(
                                &ip.sk_share,
                                &op.sk_share,
                                ct1.clone(),
                                &flooding,
                                &mut rng,
                            )
                        })
                        .aggregate()
                        .unwrap();
                    let ct2 = Arc::new(ct2);

                    // The second protocol must flood the noise added by the first
                    let flooding = NoiseFlooding::new(
                        &par,
                        level,
                        NUM_PARTIES,
                        &flooding.output_noise_bound(),
                        SECURITY,
                    )
                    .unwrap();
                    // The second set of parties then does a collective decryption
                    let pt2: Plaintext = out_parties
                        .iter()
                        .map(|p| DecryptionShare::new(&p.sk_share, &ct2, &flooding, &mut rng))
                        .aggregate()
                        .unwrap();

                    assert_eq!(pt1.poly_ntt, pt2.poly_ntt);
                }
            }
        }
    }

    #[test]
    fn collective_keys_enable_homomorphic_addition() {
        let mut rng = rng();
        for par in [
            Parameters::test_parameters(2, 16),
            Parameters::test_parameters(6, 32),
        ] {
            // The 62-bit modulus of the last level cannot fit the flooding noise.
            for level in 0..par.max_level() {
                for _ in 0..20 {
                    let crp = CommonRandomPoly::new(&par, &mut rng).unwrap();

                    let mut parties: Vec<Party> = vec![];

                    // Parties collectively generate public key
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

                    // Parties encrypt two plaintexts
                    let q =
                        fhe_math::zq::Modulus::new(par.plaintext_modulus_u64().unwrap()).unwrap();
                    let a = q.random_vec(par.degree(), &mut rng);
                    let b = q.random_vec(par.degree(), &mut rng);
                    let mut expected = a.clone();
                    q.add_vec(&mut expected, &b);

                    let pt_a =
                        Plaintext::encode_at_level(&par, &a, Encoding::Polynomial, level).unwrap();
                    let pt_b =
                        Plaintext::encode_at_level(&par, &b, Encoding::Polynomial, level).unwrap();
                    let ct_a = public_key.encrypt(&pt_a, &mut rng).unwrap();
                    let ct_b = public_key.encrypt(&pt_b, &mut rng).unwrap();

                    // and add them together
                    let ct = Arc::new(ct_a.add(&ct_b).unwrap());

                    // Adding ciphertexts adds their noise, plus a rounding error of one
                    let bound =
                        NoiseFlooding::fresh_ciphertext_noise_bound(&par, level, NUM_PARTIES)
                            .unwrap();
                    let flooding = NoiseFlooding::new(
                        &par,
                        level,
                        NUM_PARTIES,
                        &(bound * 2u32 + 1u32),
                        SECURITY,
                    )
                    .unwrap();

                    // Parties perform a collective decryption
                    let pt: Plaintext = parties
                        .iter()
                        .map(|p| DecryptionShare::new(&p.sk_share, &ct, &flooding, &mut rng))
                        .aggregate()
                        .unwrap();

                    assert_eq!(pt.decode(Encoding::Polynomial).unwrap(), expected);
                }
            }
        }
    }
}
