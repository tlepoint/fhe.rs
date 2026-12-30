use super::{NoiseBound, UpperBound, from_biguint, to_biguint};
use crate::Error;
use crate::bfv::{Ciphertext, Encoding, Parameters, Plaintext, PublicKey, SecretKey};
use crate::error::NoiseBoundError;
use fhe_math::rq::{Ntt, Poly, PowerBasis};
use num_bigint::BigUint;
use proptest::prelude::*;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};

/// Exact infinity norm of the noise of `ct` with respect to the message `m`.
fn exact_noise(sk: &SecretKey, ct: &Ciphertext, m: &[u64]) -> BigUint {
    let par = ct.parameters();
    let pt = Plaintext::encode_at_level(par, m, Encoding::Polynomial, ct.level()).unwrap();
    let s = Poly::<PowerBasis>::from_signed_coefficients(&sk.coeffs, ct.c[0].ctx())
        .unwrap()
        .into_ntt();
    let mut phase = &ct.c[1] * &s;
    phase += &ct.c[0];
    phase -= &pt.to_poly();
    let q = phase.ctx().modulus().clone();
    Vec::<BigUint>::from(&phase.into_power_basis())
        .into_iter()
        .map(|c| if &c * 2u32 > q { &q - c } else { c })
        .max()
        .unwrap()
}

/// A ciphertext paired with its message and its public bound.
struct Tracked {
    ct: Ciphertext,
    m: Vec<u64>,
    bound: NoiseBound,
}

impl Tracked {
    fn check(&self, sk: &SecretKey) {
        let noise = exact_noise(sk, &self.ct, &self.m);
        assert!(
            noise <= self.bound.infinity_bound(),
            "noise {noise} exceeds bound {}",
            self.bound.infinity_bound()
        );
        if self.bound.is_decryptable().unwrap() {
            let pt = sk.decrypt(&self.ct).unwrap();
            assert_eq!(pt.decode(Encoding::Polynomial).unwrap(), self.m);
        }
    }
}

fn t_of(par: &Parameters) -> u64 {
    par.plaintext_modulus_u64().unwrap()
}

fn random_message(par: &Parameters, rng: &mut impl Rng) -> Vec<u64> {
    let t = t_of(par);
    (0..par.degree()).map(|_| rng.random_range(0..t)).collect()
}

/// The negacyclic product of two messages modulo t.
fn mul_messages(a: &[u64], b: &[u64], t: u64) -> Vec<u64> {
    let n = a.len();
    let mut out = vec![0u64; n];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            let p = x * y % t;
            let k = (i + j) % n;
            out[k] = if i + j < n {
                (out[k] + p) % t
            } else {
                (out[k] + t - p) % t
            };
        }
    }
    out
}

fn encrypt_fresh(
    par: &Parameters,
    sk: &SecretKey,
    pk: &PublicKey,
    public: bool,
    rng: &mut StdRng,
) -> Tracked {
    let m = random_message(par, rng);
    let pt = Plaintext::encode(par, &m, Encoding::Polynomial).unwrap();
    let (ct, bound) = if public {
        (
            pk.encrypt(&pt, rng).unwrap(),
            NoiseBound::fresh_public_key(par, 0, 1).unwrap(),
        )
    } else {
        (
            sk.encrypt(&pt, rng).unwrap(),
            NoiseBound::fresh_secret_key(par, 0).unwrap(),
        )
    };
    Tracked { ct, m, bound }
}

/// One step of a random circuit.
#[derive(Debug, Clone)]
enum Step {
    Add(usize, usize),
    Subtract(usize, usize),
    Negate(usize),
    AddPlaintext(usize),
    SubtractPlaintext(usize),
    MultiplyPlaintext(usize, bool),
}

fn apply(par: &Parameters, pool: &mut Vec<Tracked>, step: &Step, rng: &mut StdRng) {
    let t = t_of(par);
    let len = pool.len();
    let out = match *step {
        Step::Add(i, j) => {
            let (a, b) = (&pool[i % len], &pool[j % len]);
            Tracked {
                ct: a.ct.add(&b.ct).unwrap(),
                m: a.m.iter().zip(&b.m).map(|(x, y)| (x + y) % t).collect(),
                bound: a.bound.add(&b.bound).unwrap(),
            }
        }
        Step::Subtract(i, j) => {
            let (a, b) = (&pool[i % len], &pool[j % len]);
            Tracked {
                ct: a.ct.subtract(&b.ct).unwrap(),
                m: a.m.iter().zip(&b.m).map(|(x, y)| (x + t - y) % t).collect(),
                bound: a.bound.subtract(&b.bound).unwrap(),
            }
        }
        Step::Negate(i) => {
            let a = &pool[i % len];
            Tracked {
                ct: -&a.ct,
                m: a.m.iter().map(|x| (t - x) % t).collect(),
                bound: a.bound.negate().unwrap(),
            }
        }
        Step::AddPlaintext(i) | Step::SubtractPlaintext(i) => {
            let a = &pool[i % len];
            let p = random_message(par, rng);
            let pt = Plaintext::encode(par, &p, Encoding::Polynomial).unwrap();
            let (ct, m) = if matches!(step, Step::AddPlaintext(_)) {
                (
                    a.ct.add_plaintext(&pt).unwrap(),
                    a.m.iter().zip(&p).map(|(x, y)| (x + y) % t).collect(),
                )
            } else {
                (
                    a.ct.subtract_plaintext(&pt).unwrap(),
                    a.m.iter().zip(&p).map(|(x, y)| (x + t - y) % t).collect(),
                )
            };
            Tracked {
                ct,
                m,
                bound: a.bound.add_plaintext().unwrap(),
            }
        }
        Step::MultiplyPlaintext(i, public) => {
            let a = &pool[i % len];
            // Sparse plaintexts keep the noise small enough to chain steps.
            let mut p = vec![0u64; par.degree()];
            for _ in 0..3 {
                let k = rng.random_range(0..par.degree());
                p[k] = rng.random_range(0..t);
            }
            let pt = Plaintext::encode(par, &p, Encoding::Polynomial).unwrap();
            let bound = if public {
                a.bound.multiply_plaintext(&pt).unwrap()
            } else {
                a.bound.multiply_secret_plaintext().unwrap()
            };
            Tracked {
                ct: a.ct.multiply_plaintext(&pt).unwrap(),
                m: mul_messages(&a.m, &p, t),
                bound,
            }
        }
    };
    pool.push(out);
}

fn step_strategy() -> impl Strategy<Value = Step> {
    prop_oneof![
        (0usize..64, 0usize..64).prop_map(|(i, j)| Step::Add(i, j)),
        (0usize..64, 0usize..64).prop_map(|(i, j)| Step::Subtract(i, j)),
        (0usize..64).prop_map(Step::Negate),
        (0usize..64).prop_map(Step::AddPlaintext),
        (0usize..64).prop_map(Step::SubtractPlaintext),
        (0usize..64, any::<bool>()).prop_map(|(i, p)| Step::MultiplyPlaintext(i, p)),
    ]
}

fn run_circuit(degree: usize, seed: u64, steps: &[Step]) {
    let mut rng = StdRng::seed_from_u64(seed);
    let par = Parameters::test_parameters(3, degree);
    let sk = SecretKey::generate(&par, &mut rng);
    let pk = PublicKey::from_secret_key(&sk, &mut rng);
    let mut pool: Vec<Tracked> = (0..4)
        .map(|i| encrypt_fresh(&par, &sk, &pk, i % 2 == 0, &mut rng))
        .collect();
    for t in &pool {
        t.check(&sk);
    }
    for step in steps {
        apply(&par, &mut pool, step, &mut rng);
        pool.last().unwrap().check(&sk);
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(32))]

    #[test]
    fn random_circuits_stay_below_the_bound(
        seed in any::<u64>(),
        steps in prop::collection::vec(step_strategy(), 1..12),
    ) {
        run_circuit(16, seed, &steps);
    }

    #[test]
    fn biguint_conversion_rounds_up(bytes in prop::collection::vec(any::<u8>(), 0..40)) {
        let x = BigUint::from_bytes_le(&bytes);
        let bound = to_biguint(from_biguint(&x).unwrap());
        prop_assert!(bound >= x);
        // Rounding loses at most one unit in the 63rd bit.
        prop_assert!(bound - &x <= (BigUint::from(1u32) << x.bits().saturating_sub(63)));
    }
}

#[test]
fn every_operation_at_degree_1024() {
    let steps = [
        Step::Add(0, 1),
        Step::Subtract(4, 2),
        Step::Negate(5),
        Step::AddPlaintext(6),
        Step::SubtractPlaintext(7),
        Step::MultiplyPlaintext(8, true),
        Step::MultiplyPlaintext(3, false),
        Step::Add(9, 10),
    ];
    run_circuit(1024, 0, &steps);
}

#[test]
fn fresh_public_key_matches_kim_polyakov_zucca() {
    // With delta = N, KPZ21 (eq. 4) bounds fresh public-key noise by
    // B_err (1 + 2 N B_key); here B_err = B_key = 2 * variance.
    for degree in [16usize, 1024] {
        let par = Parameters::test_parameters(3, degree);
        let b = 2 * par.noise_variance() as u64;
        let expected = b * (1 + 2 * degree as u64 * b);
        let bound = NoiseBound::fresh_public_key(&par, 0, 1).unwrap();
        assert_eq!(bound.infinity_bound(), BigUint::from(expected));
    }
}

/// A fresh ciphertext whose error has every coefficient equal to the largest
/// value the sampler returns, 2 * variance. This is a valid, if unlucky, fresh
/// secret-key encryption of zero.
fn extreme_fresh_zero(par: &Parameters) -> Ciphertext {
    let ctx = par.context_at_level(0).unwrap();
    let e = vec![2 * par.noise_variance() as i64; par.degree()];
    let error = Poly::<PowerBasis>::from_signed_coefficients(&e, ctx)
        .unwrap()
        .into_ntt();
    Ciphertext::from_components(vec![error, Poly::<Ntt>::zero(ctx)], par).unwrap()
}

#[test]
fn repeated_multiplication_by_all_ones_exceeds_heuristics() {
    // Choe, Kang and Stehlé multiply by sum_j x^j to make the noise grow by
    // a factor close to N instead of sqrt(N). The bound must follow.
    let mut rng = StdRng::seed_from_u64(1);
    let par = Parameters::test_parameters(3, 1024);
    let n = par.degree();
    let sk = SecretKey::generate(&par, &mut rng);
    let ones = Plaintext::encode(&par, &vec![1u64; n], Encoding::Polynomial).unwrap();
    let fresh = 2 * par.noise_variance() as u64;

    let mut ct = extreme_fresh_zero(&par);
    let mut bound = NoiseBound::fresh_secret_key(&par, 0).unwrap();
    let mut heuristic = BigUint::from(fresh);
    for _ in 0..2 {
        ct = ct.multiply_plaintext(&ones).unwrap();
        bound = bound.multiply_plaintext(&ones).unwrap();
        // A sqrt(N) growth with a factor 2 of slack.
        heuristic *= 2 * (n as f64).sqrt() as u64;
        let noise = exact_noise(&sk, &ct, &vec![0; n]);
        assert!(noise <= bound.infinity_bound());
        assert!(
            noise > heuristic,
            "noise {noise} below heuristic {heuristic}"
        );
    }
}

#[test]
fn repeated_addition_exceeds_heuristics() {
    // Adding k copies of one ciphertext multiplies its noise by k, while a
    // heuristic for independent noise predicts sqrt(k).
    let mut rng = StdRng::seed_from_u64(2);
    let par = Parameters::test_parameters(3, 16);
    let sk = SecretKey::generate(&par, &mut rng);
    let fresh = extreme_fresh_zero(&par);
    let fresh_bound = NoiseBound::fresh_secret_key(&par, 0).unwrap();
    let (mut ct, mut bound) = (fresh.clone(), fresh_bound.clone());
    for k in 2u64..=64 {
        ct = ct.add(&fresh).unwrap();
        bound = bound.add(&fresh_bound).unwrap();
        let noise = exact_noise(&sk, &ct, &[0; 16]);
        assert!(noise <= bound.infinity_bound());
        assert_eq!(noise, BigUint::from(k * 2 * par.noise_variance() as u64));
    }
}

#[test]
fn decryptability_and_margin() {
    let par = Parameters::test_parameters(1, 16);
    let mut bound = NoiseBound::fresh_secret_key(&par, 0).unwrap();
    assert!(bound.is_decryptable().unwrap());
    let margin = bound.margin_bits().unwrap();
    assert!(margin > 0);
    // Each secret plaintext multiplication costs about log2(16 * 1152) bits.
    while bound.is_decryptable().unwrap() {
        bound.ensure_decryptable().unwrap();
        bound = bound.multiply_secret_plaintext().unwrap();
    }
    assert_eq!(bound.margin_bits().unwrap(), 0);
    assert!(matches!(
        bound.ensure_decryptable(),
        Err(Error::NoiseBound(NoiseBoundError::NotDecryptable { .. }))
    ));
    // The margin is tight: doubling a decryptable bound `margin` times keeps
    // it decryptable.
    let fresh = NoiseBound::fresh_secret_key(&par, 0).unwrap();
    let q = par.context_at_level(0).unwrap().modulus();
    let doubled = (fresh.infinity_bound() + 1u32) << margin;
    assert!(par.plaintext_modulus() * 2u32 * doubled <= *q);
}

#[test]
fn rejects_mismatched_inputs() {
    let par = Parameters::test_parameters(3, 16);
    let other = Parameters::test_parameters(2, 16);
    let a = NoiseBound::fresh_secret_key(&par, 0).unwrap();
    let b = NoiseBound::fresh_secret_key(&other, 0).unwrap();
    let c = NoiseBound::fresh_secret_key(&par, 1).unwrap();
    assert!(a.add(&b).is_err());
    assert!(a.subtract(&c).is_err());
    let pt = Plaintext::zero(&par, 1).unwrap();
    assert!(a.multiply_plaintext(&pt).is_err());
    assert!(NoiseBound::fresh_secret_key(&par, 3).is_err());
    assert!(NoiseBound::fresh_public_key(&par, 1, 1).is_err());
    assert!(matches!(
        NoiseBound::fresh_public_key(&par, 0, 0),
        Err(Error::NoiseBound(NoiseBoundError::NoKeyParties))
    ));
}

#[test]
fn accessors_and_plaintext_mismatch() {
    let par = Parameters::test_parameters(3, 16);
    let other = Parameters::test_parameters(2, 16);
    let bound = NoiseBound::fresh_secret_key(&par, 1).unwrap();
    assert_eq!(bound.level(), 1);
    assert!(Parameters::compatible(bound.parameters(), &par));
    let pt = Plaintext::zero(&other, 0).unwrap();
    assert!(matches!(
        bound.multiply_plaintext(&pt),
        Err(Error::ParameterMismatch { .. })
    ));
    // A multiparty public key is looser than a single-party one.
    let single = NoiseBound::fresh_public_key(&par, 0, 1).unwrap();
    let three = NoiseBound::fresh_public_key(&par, 0, 3).unwrap();
    assert!(three.infinity_bound() > single.infinity_bound());
}

#[test]
fn overflow_is_reported() {
    let par = Parameters::test_parameters(3, 16);
    let mut bound = NoiseBound::fresh_secret_key(&par, 0).unwrap();
    bound.bound = UpperBound {
        mantissa: u64::MAX,
        exponent: u32::MAX,
    };
    for result in [
        bound.negate(),
        bound.add_plaintext(),
        bound.add(&bound),
        bound.multiply_secret_plaintext(),
    ] {
        assert_eq!(result, Err(Error::NoiseBound(NoiseBoundError::Overflow)));
    }
    assert!(!bound.is_decryptable().unwrap());
}

fn exact(x: UpperBound) -> BigUint {
    to_biguint(x)
}

proptest! {
    #[test]
    fn upper_bound_arithmetic_rounds_up(
        (m1, e1) in (any::<u64>(), 0u32..200),
        (m2, e2) in (any::<u64>(), 0u32..200),
    ) {
        let a = UpperBound { mantissa: m1, exponent: e1 };
        let b = UpperBound { mantissa: m2, exponent: e2 };
        let sum = exact(a.add(b).unwrap());
        prop_assert!(sum >= exact(a) + exact(b));
        let product = exact(a.mul(b).unwrap());
        prop_assert!(product >= exact(a) * exact(b));
        // Rounding up costs at most a factor 1 + 2^-62.
        let limit = |x: BigUint| &x + (&x >> 62u32) + (BigUint::from(1u32) << (e1.max(e2) + 1));
        prop_assert!(sum <= limit(exact(a) + exact(b)));
        prop_assert!(product <= limit(exact(a) * exact(b)) + (BigUint::from(1u32) << (e1 + e2 + 1)));
    }
}
