//! Multiparty protocols where every message crosses a byte boundary.
#![cfg(feature = "experimental-mbfv")]
#![expect(clippy::indexing_slicing, reason = "fixtures have known lengths")]

use std::sync::Arc;

use fhe::bfv::{
    Ciphertext, Encoding, Parameters, Plaintext, PublicKey, SecretKey,
    evaluation::RelinearizationKey,
};
use fhe::error::{MultipartyError, SerializationError, SerializedPolynomialComponent};
use fhe::mbfv::{
    AggregateIter, CommonRandomPoly, DecryptionShare, NoiseFlooding, PublicKeyShare,
    PublicKeySwitchShare, RelinKeyGenerator, RelinKeyShare, SecretKeySwitchShare,
    round::{R1, R1Aggregated, R2},
};
use fhe::{DecodeLimits, Error, Result};
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;

const NUM_PARTIES: usize = 3;
const VALUES: [u64; 3] = [2, 3, 5];

fn parameters() -> Result<Parameters> {
    Parameters::builder()
        .degree(16)
        .plaintext_modulus(1153_u64)
        .ciphertext_modulus_bits([62, 62, 62])
        .build()
}

struct Setup {
    par: Parameters,
    rng: ChaCha8Rng,
    sks: Vec<SecretKey>,
    pk: PublicKey,
}

/// Generate a collective public key from shares received as bytes.
fn setup() -> Result<Setup> {
    let par = parameters()?;
    let mut rng = ChaCha8Rng::seed_from_u64(0x5e71);
    let sks: Vec<_> = (0..NUM_PARTIES)
        .map(|_| SecretKey::generate(&par, &mut rng))
        .collect();
    let crp = CommonRandomPoly::new(&par, &mut rng)?;
    let crp_bytes = crp.to_bytes();
    let pk = sks
        .iter()
        .map(|sk| {
            let party_crp = CommonRandomPoly::from_bytes(&crp_bytes, &par)?;
            assert_eq!(party_crp, crp);
            let share = PublicKeyShare::new(sk, party_crp, &mut rng)?;
            let received = PublicKeyShare::from_bytes(&share.to_bytes(), &par, crp.clone())?;
            assert_eq!(received, share);
            Ok(received)
        })
        .aggregate()?;
    Ok(Setup { par, rng, sks, pk })
}

impl Setup {
    fn encrypt(&mut self, level: usize) -> Result<(Arc<Ciphertext>, NoiseFlooding)> {
        let pt = Plaintext::encode_at_level(&self.par, &VALUES, Encoding::Simd, level)?;
        let ct = self.pk.encrypt(&pt, &mut self.rng)?;
        let bound = NoiseFlooding::fresh_ciphertext_noise_bound(&self.par, level, NUM_PARTIES)?;
        let flooding = NoiseFlooding::new(
            &self.par,
            level,
            NUM_PARTIES,
            &bound,
            NoiseFlooding::MIN_STATISTICAL_SECURITY,
        )?;
        Ok((Arc::new(ct), flooding))
    }
}

fn assert_values(pt: &Plaintext) -> Result<()> {
    assert_eq!(pt.decode(Encoding::Simd)?[..VALUES.len()], VALUES);
    Ok(())
}

/// Every strict prefix must be rejected without panicking.
fn assert_rejects_truncation<T>(bytes: &[u8], import: impl Fn(&[u8]) -> Result<T>) {
    assert!(import(bytes).is_ok());
    for len in 0..bytes.len() {
        assert!(import(&bytes[..len]).is_err(), "accepted {len} bytes");
    }
}

#[test]
fn common_random_polynomials_keep_their_level() -> Result<()> {
    let par = parameters()?;
    let mut rng = ChaCha8Rng::seed_from_u64(1);
    for level in 0..=par.max_level() {
        let crp = CommonRandomPoly::new_leveled(&par, level, &mut rng)?;
        assert_eq!(CommonRandomPoly::from_bytes(&crp.to_bytes(), &par)?, crp);
    }
    Ok(())
}

#[test]
fn decryption_and_key_switching() -> Result<()> {
    let mut s = setup()?;
    // The modulus of the last level cannot fit the flooding noise.
    for level in 0..s.par.max_level() {
        let (ct, flooding) = s.encrypt(level)?;

        let pt: Plaintext = s
            .sks
            .iter()
            .map(|sk| {
                let bytes = DecryptionShare::new(sk, &ct, &flooding, &mut s.rng)?.to_bytes();
                let received = DecryptionShare::from_bytes(&bytes, &ct)?;
                assert_eq!(received.to_bytes(), bytes);
                Ok(received)
            })
            .aggregate()?;
        assert_values(&pt)?;

        let out_sk = SecretKey::generate(&s.par, &mut s.rng);
        let out_pk = PublicKey::from_secret_key(&out_sk, &mut s.rng);
        let switched: Ciphertext = s
            .sks
            .iter()
            .map(|sk| {
                let bytes =
                    PublicKeySwitchShare::new(sk, &out_pk, &ct, &flooding, &mut s.rng)?.to_bytes();
                let received = PublicKeySwitchShare::from_bytes(&bytes, &ct)?;
                assert_eq!(received.to_bytes(), bytes);
                Ok(received)
            })
            .aggregate()?;
        assert_values(&out_sk.decrypt(&switched)?)?;

        // Switch to the same collective key, so that the parties can decrypt.
        let switched: Ciphertext = s
            .sks
            .iter()
            .map(|sk| {
                let bytes = SecretKeySwitchShare::new(sk, sk, ct.clone(), &flooding, &mut s.rng)?
                    .to_bytes();
                let received = SecretKeySwitchShare::from_bytes(&bytes, ct.clone())?;
                assert_eq!(received.to_bytes(), bytes);
                Ok(received)
            })
            .aggregate()?;
        let switched = Arc::new(switched);
        let flooding = NoiseFlooding::new(
            &s.par,
            level,
            NUM_PARTIES,
            &NoiseFlooding::fresh_ciphertext_noise_bound(&s.par, level, NUM_PARTIES)?,
            NoiseFlooding::MIN_STATISTICAL_SECURITY,
        )?;
        let pt: Plaintext = s
            .sks
            .iter()
            .map(|sk| DecryptionShare::new(sk, &switched, &flooding, &mut s.rng))
            .aggregate()?;
        assert_values(&pt)?;
    }
    Ok(())
}

struct RelinMessages {
    r1: Vec<u8>,
    aggregated: Arc<RelinKeyShare<R1Aggregated>>,
    r2: Vec<Vec<u8>>,
}

fn relin_messages(s: &mut Setup) -> Result<RelinMessages> {
    let crp = CommonRandomPoly::new_vec(&s.par, &mut s.rng)?;
    let mut r1_messages = vec![];
    let mut generators = vec![];
    for sk in &s.sks {
        let (share, next) = RelinKeyGenerator::new(sk, &crp, &mut s.rng)?.round_1(&mut s.rng)?;
        let bytes = share.to_bytes();
        assert_eq!(RelinKeyShare::<R1>::from_bytes(&bytes, &s.par)?, share);
        r1_messages.push(bytes);
        generators.push(next);
    }
    let aggregated: RelinKeyShare<R1Aggregated> = r1_messages
        .iter()
        .map(|bytes| RelinKeyShare::<R1>::from_bytes(bytes, &s.par))
        .aggregate()?;
    let aggregated_bytes = aggregated.to_bytes();
    let aggregated = Arc::new(aggregated);

    let mut r2 = vec![];
    for generator in generators {
        // Each party decodes its own copy of the aggregation.
        let received = Arc::new(RelinKeyShare::<R1Aggregated>::from_bytes(
            &aggregated_bytes,
            &s.par,
        )?);
        assert_eq!(received, aggregated);
        let share = generator.round_2(&received, &mut s.rng)?;
        let bytes = share.to_bytes();
        assert_eq!(RelinKeyShare::<R2>::from_bytes(&bytes, &aggregated)?, share);
        r2.push(bytes);
    }
    Ok(RelinMessages {
        r1: r1_messages.swap_remove(0),
        aggregated,
        r2,
    })
}

#[test]
fn relinearization_key_generation() -> Result<()> {
    let mut s = setup()?;
    let messages = relin_messages(&mut s)?;
    let rlk: RelinearizationKey = messages
        .r2
        .iter()
        .map(|bytes| RelinKeyShare::<R2>::from_bytes(bytes, &messages.aggregated))
        .aggregate()?;

    let (ct, _) = s.encrypt(0)?;
    let mut product = ct.multiply(&ct)?;
    rlk.relinearize(&mut product)?;
    let product = Arc::new(product);
    // Far above the noise of one multiplication, far below the 186-bit modulus.
    let flooding = NoiseFlooding::new(
        &s.par,
        0,
        NUM_PARTIES,
        &(num_bigint::BigUint::from(1u32) << 100),
        NoiseFlooding::MIN_STATISTICAL_SECURITY,
    )?;
    let pt: Plaintext = s
        .sks
        .iter()
        .map(|sk| {
            let share = DecryptionShare::new(sk, &product, &flooding, &mut s.rng)?;
            DecryptionShare::from_bytes(&share.to_bytes(), &product)
        })
        .aggregate()?;
    assert_eq!(
        pt.decode(Encoding::Simd)?[..VALUES.len()],
        VALUES.map(|v| v * v)
    );
    Ok(())
}

#[test]
fn relinearization_shares_reject_other_rounds_and_shapes() -> Result<()> {
    let mut s = setup()?;
    let messages = relin_messages(&mut s)?;
    let aggregated = messages.aggregated.to_bytes();
    let is_wrong_round = |error| {
        matches!(
            error,
            Error::SerializationError(SerializationError::InvalidRelinKeyShareRound { .. })
        )
    };
    for bytes in [&aggregated, &messages.r2[0]] {
        let error = RelinKeyShare::<R1>::from_bytes(bytes, &s.par).unwrap_err();
        assert!(is_wrong_round(error));
    }
    for bytes in [&messages.r1, &messages.r2[0]] {
        let error = RelinKeyShare::<R1Aggregated>::from_bytes(bytes, &s.par).unwrap_err();
        assert!(is_wrong_round(error));
    }
    for bytes in [&messages.r1, &aggregated] {
        let error = RelinKeyShare::<R2>::from_bytes(bytes, &messages.aggregated).unwrap_err();
        assert!(is_wrong_round(error));
    }

    // Concatenated protobuf messages merge, doubling the repeated fields.
    let doubled = [messages.r1.as_slice(), messages.r1.as_slice()].concat();
    assert_eq!(
        RelinKeyShare::<R1>::from_bytes(&doubled, &s.par).unwrap_err(),
        Error::SerializationError(SerializationError::WrongPolynomialCount {
            component: SerializedPolynomialComponent::RelinKeyShareH0,
            expected: 3,
            actual: 6,
        })
    );
    Ok(())
}

#[test]
fn malformed_messages_are_rejected() -> Result<()> {
    let mut s = setup()?;
    let par = s.par.clone();
    let (ct, flooding) = s.encrypt(0)?;
    let crp = CommonRandomPoly::new(&par, &mut s.rng)?;
    let sk = &s.sks[0];

    assert_rejects_truncation(&crp.to_bytes(), |b| CommonRandomPoly::from_bytes(b, &par));
    let share = PublicKeyShare::new(sk, crp.clone(), &mut s.rng)?;
    assert_rejects_truncation(&share.to_bytes(), |b| {
        PublicKeyShare::from_bytes(b, &par, crp.clone())
    });
    let share = PublicKeySwitchShare::new(sk, &s.pk, &ct, &flooding, &mut s.rng)?;
    assert_rejects_truncation(&share.to_bytes(), |b| {
        PublicKeySwitchShare::from_bytes(b, &ct)
    });
    let share = SecretKeySwitchShare::new(sk, sk, ct.clone(), &flooding, &mut s.rng)?;
    assert_rejects_truncation(&share.to_bytes(), |b| {
        SecretKeySwitchShare::from_bytes(b, ct.clone())
    });
    let share = DecryptionShare::new(sk, &ct, &flooding, &mut s.rng)?;
    assert_rejects_truncation(&share.to_bytes(), |b| DecryptionShare::from_bytes(b, &ct));

    let messages = relin_messages(&mut s)?;
    assert_rejects_truncation(&messages.r1, |b| RelinKeyShare::<R1>::from_bytes(b, &par));
    assert_rejects_truncation(&messages.aggregated.to_bytes(), |b| {
        RelinKeyShare::<R1Aggregated>::from_bytes(b, &par)
    });
    assert_rejects_truncation(&messages.r2[0], |b| {
        RelinKeyShare::<R2>::from_bytes(b, &messages.aggregated)
    });
    Ok(())
}

#[test]
fn shares_must_match_the_receivers_inputs() -> Result<()> {
    let mut s = setup()?;
    let (ct, flooding) = s.encrypt(0)?;
    let (lower_ct, _) = s.encrypt(1)?;
    let sk = &s.sks[0];

    let bytes = DecryptionShare::new(sk, &ct, &flooding, &mut s.rng)?.to_bytes();
    assert!(DecryptionShare::from_bytes(&bytes, &lower_ct).is_err());
    let unrelinearized = Arc::new(ct.multiply(&ct)?);
    assert!(DecryptionShare::from_bytes(&bytes, &unrelinearized).is_err());

    let crp = CommonRandomPoly::new(&s.par, &mut s.rng)?;
    let lower_crp = CommonRandomPoly::new_leveled(&s.par, 1, &mut s.rng)?;
    let bytes = PublicKeyShare::new(sk, crp, &mut s.rng)?.to_bytes();
    assert_eq!(
        PublicKeyShare::from_bytes(&bytes, &s.par, lower_crp).unwrap_err(),
        MultipartyError::IncompatibleShares.into()
    );
    Ok(())
}

#[test]
fn resource_limits_apply_to_repeated_polynomials() -> Result<()> {
    let mut s = setup()?;
    let messages = relin_messages(&mut s)?;
    let mut limits = DecodeLimits {
        max_polynomials: 6,
        ..DecodeLimits::default()
    };
    assert!(RelinKeyShare::<R1>::from_bytes_with_limits(&messages.r1, &s.par, &limits).is_ok());
    limits.max_polynomials = 5;
    assert!(RelinKeyShare::<R1>::from_bytes_with_limits(&messages.r1, &s.par, &limits).is_err());
    Ok(())
}
