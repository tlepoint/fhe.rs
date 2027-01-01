use super::{NoiseBound, UpperBound, check_product_count, from_biguint, to_biguint};
use crate::Error;
use crate::bfv::evaluation::{
    CiphertextProductAccumulator, EvaluationKey, MultiplicationPlan, MultiplicationScaling,
    RelinearizationKey,
};
use crate::bfv::{Ciphertext, Encoding, Parameters, Plaintext, PublicKey, SecretKey};
use crate::error::NoiseBoundError;
use fhe_math::rns::ScalingFactor;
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
    // c0 + c1 s + c2 s^2 + ...
    let mut phase = ct.c[0].clone();
    let mut power = s.clone();
    for c in &ct.c[1..] {
        phase += &(c * &power);
        power = &power * &s;
    }
    phase -= &pt.to_poly();
    let q = phase.ctx().modulus().clone();
    Vec::<BigUint>::from(&phase.into_power_basis())
        .into_iter()
        .map(|c| if &c * 2u32 > q { &q - c } else { c })
        .max()
        .unwrap()
}

/// A ciphertext paired with its message and its public bound.
#[derive(Clone)]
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
            let p = (u128::from(x) * u128::from(y) % u128::from(t)) as u64;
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
    assert!(NoiseBound::fresh_public_key(&par, 3, 1).is_err());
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

/// The image of m under X -> X^k, in Z_t[X] / (X^n + 1).
fn substitute_message(m: &[u64], k: usize, t: u64) -> Vec<u64> {
    let n = m.len();
    let mut out = vec![0u64; n];
    for (i, &x) in m.iter().enumerate() {
        let j = i * k % (2 * n);
        if j < n {
            out[j] = (out[j] + x) % t;
        } else {
            out[j - n] = (out[j - n] + t - x) % t;
        }
    }
    out
}

fn add_messages(a: &[u64], b: &[u64], t: u64) -> Vec<u64> {
    a.iter().zip(b).map(|(x, y)| (x + y) % t).collect()
}

/// A fresh encryption at `level` under the secret key or the public key.
fn encrypt_at_level(
    par: &Parameters,
    sk: &SecretKey,
    pk: &PublicKey,
    level: usize,
    public: bool,
    rng: &mut StdRng,
) -> Tracked {
    let m = random_message(par, rng);
    let pt = Plaintext::encode_at_level(par, &m, Encoding::Polynomial, level).unwrap();
    let (ct, bound) = if public {
        (
            pk.encrypt(&pt, rng).unwrap(),
            NoiseBound::fresh_public_key(par, level, 1).unwrap(),
        )
    } else {
        (
            sk.encrypt(&pt, rng).unwrap(),
            NoiseBound::fresh_secret_key(par, level).unwrap(),
        )
    };
    Tracked { ct, m, bound }
}

impl Tracked {
    fn multiply(&self, other: &Self) -> Self {
        let t = t_of(self.ct.parameters());
        Tracked {
            ct: self.ct.multiply(&other.ct).unwrap(),
            m: mul_messages(&self.m, &other.m, t),
            bound: self.bound.multiply(&other.bound).unwrap(),
        }
    }

    fn square(&self) -> Self {
        let t = t_of(self.ct.parameters());
        Tracked {
            ct: self.ct.square().unwrap(),
            m: mul_messages(&self.m, &self.m, t),
            bound: self.bound.square().unwrap(),
        }
    }

    fn relinearize(mut self, rk: &RelinearizationKey) -> Self {
        rk.relinearize(&mut self.ct).unwrap();
        self.bound = self.bound.relinearize(rk).unwrap();
        self
    }

    fn switch_down(mut self) -> Self {
        self.ct.switch_down().unwrap();
        self.bound = self.bound.switch_down().unwrap();
        self
    }

    fn rotate_columns(&self, ek: &EvaluationKey, i: usize) -> Self {
        let t = t_of(self.ct.parameters());
        let k = ek.rot_to_gk_exponent[&i];
        Tracked {
            ct: ek.rotate_columns(&self.ct, i).unwrap(),
            m: substitute_message(&self.m, k, t),
            bound: self.bound.rotate_columns(ek, i).unwrap(),
        }
    }

    fn rotate_rows(&self, ek: &EvaluationKey) -> Self {
        let t = t_of(self.ct.parameters());
        let n = self.m.len();
        Tracked {
            ct: ek.rotate_rows(&self.ct).unwrap(),
            m: substitute_message(&self.m, 2 * n - 1, t),
            bound: self.bound.rotate_rows(ek).unwrap(),
        }
    }

    fn inner_sum(&self, ek: &EvaluationKey) -> Self {
        let t = t_of(self.ct.parameters());
        let n = self.m.len();
        let mut m = self.m.clone();
        let mut i = 1;
        while i < n / 2 {
            let rotated = substitute_message(&m, ek.rot_to_gk_exponent[&i], t);
            m = add_messages(&m, &rotated, t);
            i *= 2;
        }
        let rotated = substitute_message(&m, 2 * n - 1, t);
        Tracked {
            ct: ek.inner_sum(&self.ct).unwrap(),
            m: add_messages(&m, &rotated, t),
            bound: self.bound.inner_sum(ek).unwrap(),
        }
    }
}

#[test]
fn products_stay_below_the_bound() {
    for (degree, seed) in [(16usize, 3u64), (1024, 4)] {
        let mut rng = StdRng::seed_from_u64(seed);
        let par = Parameters::test_parameters(4, degree);
        let sk = SecretKey::generate(&par, &mut rng);
        let pk = PublicKey::from_secret_key(&sk, &mut rng);
        let rk = RelinearizationKey::new(&sk, &mut rng).unwrap();
        let a = encrypt_at_level(&par, &sk, &pk, 0, true, &mut rng);
        let b = encrypt_at_level(&par, &sk, &pk, 0, false, &mut rng);
        let product = a.multiply(&b);
        assert_eq!(product.bound.parts(), 3);
        product.check(&sk);
        let product = product.relinearize(&rk);
        assert_eq!(product.bound.parts(), 2);
        product.check(&sk);
        let squared = product.square();
        squared.check(&sk);
        let squared = squared.relinearize(&rk);
        squared.check(&sk);
        assert!(squared.bound.is_decryptable().unwrap());
        let switched = squared.switch_down();
        assert_eq!(switched.bound.level(), 1);
        switched.check(&sk);
        let cubed = switched.multiply(&a.clone().switch_down());
        cubed.check(&sk);
    }
}

#[test]
fn relinearization_with_a_key_at_a_lower_level() {
    // The key modulus is the ciphertext modulus times a special modulus P,
    // and key switching divides by P.
    let mut rng = StdRng::seed_from_u64(5);
    let par = Parameters::test_parameters(4, 16);
    let sk = SecretKey::generate(&par, &mut rng);
    let pk = PublicKey::from_secret_key(&sk, &mut rng);
    let rk = RelinearizationKey::builder(&sk)
        .ciphertext_level(2)
        .key_level(0)
        .build(&mut rng)
        .unwrap();
    let a = encrypt_at_level(&par, &sk, &pk, 2, true, &mut rng);
    let b = encrypt_at_level(&par, &sk, &pk, 2, true, &mut rng);
    let product = a.multiply(&b).relinearize(&rk);
    product.check(&sk);
    // Dividing by P makes key switching almost free.
    let same_level = RelinearizationKey::builder(&sk)
        .ciphertext_level(2)
        .key_level(2)
        .build(&mut rng)
        .unwrap();
    let unscaled = a.multiply(&b).relinearize(&same_level);
    unscaled.check(&sk);
    assert!(product.bound.infinity_bound() < unscaled.bound.infinity_bound());
}

/// An encryption of `m` with the error and mask chosen to maximize the noise
/// of a product: every error coefficient is 2 * variance and every mask
/// coefficient is close to q / 2. An adversary gets close to such masks by
/// adding selected encryptions of zero.
fn skewed_encryption(par: &Parameters, sk: &SecretKey, m: &[u64]) -> Ciphertext {
    let ctx = par.context_at_level(0).unwrap();
    let q = ctx.modulus();
    let half: BigUint = q >> 1usize;
    let mask = Poly::<PowerBasis>::from_biguint_coefficients(&vec![half; par.degree()], ctx)
        .unwrap()
        .into_ntt();
    let e = vec![2 * par.noise_variance() as i64; par.degree()];
    let error = Poly::<PowerBasis>::from_signed_coefficients(&e, ctx)
        .unwrap()
        .into_ntt();
    let s = Poly::<PowerBasis>::from_signed_coefficients(&sk.coeffs, ctx)
        .unwrap()
        .into_ntt();
    let pt = Plaintext::encode(par, m, Encoding::Polynomial).unwrap();
    let mut c0 = error;
    c0 -= &(&mask * &s);
    c0 += &pt.to_poly();
    Ciphertext::from_components(vec![c0, mask], par).unwrap()
}

#[test]
fn squaring_skewed_masks_stays_below_the_bound() {
    // Choe, Kang and Stehlé skew ciphertext masks with selected encryptions
    // of zero, then square, so that the rounding terms of the tensor product
    // add up instead of cancelling.
    let mut rng = StdRng::seed_from_u64(6);
    let par = Parameters::test_parameters(4, 1024);
    let n = par.degree();
    let t = t_of(&par);
    let sk = SecretKey::generate(&par, &mut rng);
    let rk = RelinearizationKey::new(&sk, &mut rng).unwrap();
    let m = vec![t - 1; n];
    let mut x = Tracked {
        ct: skewed_encryption(&par, &sk, &m),
        m,
        bound: NoiseBound::fresh_secret_key(&par, 0).unwrap(),
    };
    x.check(&sk);
    let fresh = exact_noise(&sk, &x.ct, &x.m);
    for _ in 0..2 {
        x = x.square();
        x.check(&sk);
        x = x.relinearize(&rk);
        x.check(&sk);
    }
    // The noise grew by much more than a random-noise model predicts.
    let noise = exact_noise(&sk, &x.ct, &x.m);
    assert!(noise > fresh * BigUint::from(n as u64));
}

#[test]
fn rotations_stay_below_the_bound() {
    // Keys at the ciphertext level, a key at a lower level with a special
    // modulus, and a single modulus, whose keys use a bit decomposition.
    for (moduli, ciphertext_level, key_level) in [(3usize, 0usize, 0usize), (3, 1, 0), (1, 0, 0)] {
        let mut rng = StdRng::seed_from_u64(7);
        let par = Parameters::test_parameters(moduli, 16);
        let sk = SecretKey::generate(&par, &mut rng);
        let pk = PublicKey::from_secret_key(&sk, &mut rng);
        let ek = EvaluationKey::builder(&sk)
            .ciphertext_level(ciphertext_level)
            .key_level(key_level)
            .enable_inner_sum()
            .enable_row_rotation()
            .enable_column_rotation(3)
            .build(&mut rng)
            .unwrap();
        let a = encrypt_at_level(&par, &sk, &pk, ciphertext_level, true, &mut rng);
        a.rotate_rows(&ek).check(&sk);
        a.rotate_columns(&ek, 1).check(&sk);
        a.rotate_columns(&ek, 3).rotate_columns(&ek, 3).check(&sk);
        a.inner_sum(&ek).check(&sk);
    }
}

#[test]
fn public_key_encryption_at_higher_levels() {
    let mut rng = StdRng::seed_from_u64(8);
    let par = Parameters::test_parameters(4, 1024);
    let sk = SecretKey::generate(&par, &mut rng);
    let pk = PublicKey::from_secret_key(&sk, &mut rng);
    for level in 0..=par.max_level() {
        let a = encrypt_at_level(&par, &sk, &pk, level, true, &mut rng);
        assert_eq!(a.bound.level(), level);
        a.check(&sk);
    }
}

#[test]
fn multiplication_plans() {
    let mut rng = StdRng::seed_from_u64(9);
    let par = Parameters::test_parameters(4, 16);
    let sk = SecretKey::generate(&par, &mut rng);
    let pk = PublicKey::from_secret_key(&sk, &mut rng);
    let rk = RelinearizationKey::new(&sk, &mut rng).unwrap();
    let a = encrypt_at_level(&par, &sk, &pk, 0, true, &mut rng);
    let b = encrypt_at_level(&par, &sk, &pk, 0, false, &mut rng);
    let plan = MultiplicationPlan::builder(&par)
        .relinearization(&rk)
        .modulus_switching(true)
        .build()
        .unwrap();
    let product = Tracked {
        ct: plan.multiply(&a.ct, &b.ct).unwrap(),
        m: mul_messages(&a.m, &b.m, t_of(&par)),
        bound: a.bound.multiply_with_plan(&b.bound, &plan).unwrap(),
    };
    assert_eq!(product.bound.level(), 1);
    assert_eq!(product.bound.parts(), 2);
    product.check(&sk);
    let squared = Tracked {
        ct: plan.square(&a.ct).unwrap(),
        m: mul_messages(&a.m, &a.m, t_of(&par)),
        bound: a.bound.multiply_with_plan(&a.bound, &plan).unwrap(),
    };
    squared.check(&sk);

    let custom = MultiplicationPlan::builder(&par)
        .scaling(MultiplicationScaling {
            left: ScalingFactor::one(),
            right: ScalingFactor::one(),
            product: ScalingFactor::new(
                par.plaintext_modulus(),
                par.context_at_level(0).unwrap().modulus(),
            ),
        })
        .build()
        .unwrap();
    assert_eq!(
        a.bound.multiply_with_plan(&b.bound, &custom),
        Err(Error::NoiseBound(
            NoiseBoundError::UnsupportedMultiplicationPlan
        ))
    );
    let other_level = MultiplicationPlan::builder(&par).level(1).build().unwrap();
    assert!(a.bound.multiply_with_plan(&b.bound, &other_level).is_err());
}

#[test]
fn rejects_unsupported_operations() {
    let mut rng = StdRng::seed_from_u64(10);
    let par = Parameters::test_parameters(3, 16);
    let sk = SecretKey::generate(&par, &mut rng);
    let rk = RelinearizationKey::new(&sk, &mut rng).unwrap();
    let ek = EvaluationKey::builder(&sk)
        .enable_row_rotation()
        .build(&mut rng)
        .unwrap();
    let fresh = NoiseBound::fresh_secret_key(&par, 0).unwrap();
    let product = fresh.square().unwrap();
    let parts = |expected, actual| {
        Err(Error::NoiseBound(NoiseBoundError::PartCount {
            expected,
            actual,
        }))
    };
    assert_eq!(product.add(&fresh), parts(2, 3));
    assert_eq!(fresh.add(&product), parts(2, 3));
    assert_eq!(product.negate(), parts(2, 3));
    assert_eq!(product.add_plaintext(), parts(2, 3));
    assert_eq!(product.multiply_secret_plaintext(), parts(2, 3));
    assert_eq!(product.square(), parts(2, 3));
    assert_eq!(product.switch_down(), parts(2, 3));
    assert_eq!(product.rotate_rows(&ek), parts(2, 3));
    assert_eq!(fresh.relinearize(&rk), parts(3, 2));
    let pt = Plaintext::zero(&par, 0).unwrap();
    assert_eq!(product.multiply_plaintext(&pt), parts(2, 3));

    // Galois keys of several parties are not covered.
    let collective = NoiseBound::fresh_public_key(&par, 0, 2).unwrap();
    assert_eq!(
        collective.rotate_rows(&ek),
        Err(Error::NoiseBound(NoiseBoundError::MultipartyKeySwitching))
    );
    assert!(collective.add(&fresh).is_err());

    // Missing keys, wrong levels and the last level.
    assert!(fresh.rotate_columns(&ek, 1).is_err());
    assert!(fresh.inner_sum(&ek).is_err());
    let lower = NoiseBound::fresh_secret_key(&par, 1).unwrap();
    assert!(lower.rotate_rows(&ek).is_err());
    assert!(lower.square().unwrap().relinearize(&rk).is_err());
    let last = NoiseBound::fresh_secret_key(&par, par.max_level()).unwrap();
    assert!(last.switch_down().is_err());
    assert_eq!(last.switch_to_level(par.max_level()), Ok(last.clone()));
    assert!(fresh.switch_to_level(par.max_level() + 1).is_err());
    assert!(lower.switch_to_level(0).is_err());
    let other = Parameters::test_parameters(2, 16);
    let other_sk = SecretKey::generate(&other, &mut rng);
    let other_rk = RelinearizationKey::new(&other_sk, &mut rng).unwrap();
    assert!(product.relinearize(&other_rk).is_err());

    // Products need decryptable inputs.
    let mut noisy = fresh.clone();
    while noisy.is_decryptable().unwrap() {
        noisy = noisy.multiply_secret_plaintext().unwrap();
    }
    assert!(matches!(
        noisy.multiply(&fresh),
        Err(Error::NoiseBound(NoiseBoundError::NotDecryptable { .. }))
    ));
}

/// The bits of the bound along squarings with relinearization, until it is
/// not decryptable, with the expansion factor N of the proved bounds replaced
/// by `delta`.
fn squaring_bounds(par: &Parameters, rk: &RelinearizationKey, delta: u64) -> Vec<u64> {
    let mut b = NoiseBound::fresh_secret_key(par, 0).unwrap();
    let t = from_biguint(par.plaintext_modulus()).unwrap();
    let key = b.key_bound().unwrap();
    let mut out = vec![];
    while b.is_decryptable().unwrap() {
        out.push(b.infinity_bound().bits());
        let product =
            super::bound::multiplication(t, UpperBound::from_u64(delta), key, b.bound, b.bound)
                .unwrap();
        // Key switching noise is linear in the expansion factor.
        let mut three = b.square().unwrap();
        three.bound = UpperBound::from_u64(0);
        let switching = three.relinearize(rk).unwrap().infinity_bound();
        let switching = switching * delta / par.degree() as u64 + 1u32;
        b.bound = from_biguint(&(to_biguint(product) + switching)).unwrap();
    }
    out.push(b.infinity_bound().bits());
    out
}

/// Prints, for the 128-bit profiles, the bits of the proved bound, of the
/// measured noise and of the same bounds with expansion factor 2 sqrt(N),
/// along repeated squarings with relinearization. Run with
/// `cargo test --release -p fhe depth_table -- --ignored --nocapture`.
#[test]
#[ignore = "measurement, run manually"]
fn depth_table() {
    for plaintext_bits in [17usize, 40] {
        for profile in Parameters::profiles_128(plaintext_bits).unwrap() {
            let par = profile.build().unwrap();
            if par.moduli().len() < 2 {
                // Relinearization keys need two moduli.
                continue;
            }
            let mut rng = StdRng::seed_from_u64(11);
            let sk = SecretKey::generate(&par, &mut rng);
            let rk = RelinearizationKey::new(&sk, &mut rng).unwrap();
            let q = par.context_at_level(0).unwrap().modulus();
            // Decryption needs 2 t (B + 1) <= q.
            let limit = (q / (par.plaintext_modulus() * 2u32)).bits() - 1;
            let n = par.degree();
            let delta = (2.0 * (n as f64).sqrt()).ceil() as u64;
            let depth = 12;
            let proved = squaring_bounds(&par, &rk, n as u64);
            let estimated = squaring_bounds(&par, &rk, delta);
            // With delta = N, the same computation is the bound of the API.
            let mut api = NoiseBound::fresh_secret_key(&par, 0).unwrap();
            for &bits in &proved[..proved.len() - 1] {
                assert_eq!(api.infinity_bound().bits(), bits);
                api = api.square().unwrap().relinearize(&rk).unwrap();
            }
            let mut x = encrypt_fresh(
                &par,
                &sk,
                &PublicKey::from_secret_key(&sk, &mut rng),
                false,
                &mut rng,
            );
            let mut measured = vec![];
            for _ in 0..depth {
                let noise = exact_noise(&sk, &x.ct, &x.m).bits();
                measured.push(noise);
                if noise >= limit {
                    break;
                }
                let t = t_of(&par);
                let mut ct = x.ct.square().unwrap();
                rk.relinearize(&mut ct).unwrap();
                x = Tracked {
                    ct,
                    m: mul_messages(&x.m, &x.m, t),
                    bound: x.bound.clone(),
                };
            }
            let depth_of = |bits: &[u64]| {
                bits.iter()
                    .take_while(|&&b| b < limit)
                    .count()
                    .saturating_sub(1)
            };
            println!(
                "N={n} log q={} t={plaintext_bits} bits: limit {limit}, proved depth {} {:?}, estimated depth {} {:?}, measured depth {} {:?}",
                q.bits(),
                depth_of(&proved),
                proved,
                depth_of(&estimated),
                estimated,
                depth_of(&measured),
                measured
            );
        }
    }
}

/// The messages of `EvaluationKey::expand`, computed like the expansion.
fn expand_messages(m: &[u64], size: usize, t: u64) -> Vec<Vec<u64>> {
    let n = m.len();
    let mut out = vec![m.to_vec()];
    let levels = size.next_power_of_two().ilog2() as usize;
    for l in 0..levels {
        let k = (n >> l) + 1;
        let mut monomial = vec![0u64; n];
        monomial[n - (1 << l)] = t - 1;
        let step = out.len();
        for i in 0..step {
            let sub = substitute_message(&out[i], k, t);
            if step + i < size {
                let diff: Vec<u64> = out[i]
                    .iter()
                    .zip(&sub)
                    .map(|(x, y)| (x + t - y) % t)
                    .collect();
                out.push(mul_messages(&monomial, &diff, t));
            }
            out[i] = add_messages(&out[i], &sub, t);
        }
    }
    out.truncate(size);
    out
}

#[test]
fn expansion_stays_below_the_bound() {
    for (moduli, ciphertext_level, key_level) in [(3usize, 0usize, 0usize), (3, 1, 0)] {
        let mut rng = StdRng::seed_from_u64(12);
        let par = Parameters::test_parameters(moduli, 16);
        let sk = SecretKey::generate(&par, &mut rng);
        let pk = PublicKey::from_secret_key(&sk, &mut rng);
        let ek = EvaluationKey::builder(&sk)
            .ciphertext_level(ciphertext_level)
            .key_level(key_level)
            .enable_expansion(4)
            .build(&mut rng)
            .unwrap();
        let a = encrypt_at_level(&par, &sk, &pk, ciphertext_level, true, &mut rng);
        for size in [1usize, 3, 16] {
            let bound = a.bound.expand(&ek, size).unwrap();
            let cts = ek.expand(&a.ct, size).unwrap();
            let messages = expand_messages(&a.m, size, t_of(&par));
            for (ct, m) in cts.into_iter().zip(messages) {
                Tracked {
                    ct,
                    m,
                    bound: bound.clone(),
                }
                .check(&sk);
            }
        }
        assert!(a.bound.expand(&ek, 0).is_err());
        assert!(a.bound.expand(&ek, 17).is_err());
        assert_eq!(a.bound.expand(&ek, 1), Ok(a.bound.clone()));
    }
}

#[test]
fn rgsw_products_stay_below_the_bound() {
    for level in [0usize, 1] {
        let mut rng = StdRng::seed_from_u64(13);
        let par = Parameters::test_parameters(3, 16);
        let t = t_of(&par);
        let sk = SecretKey::generate(&par, &mut rng);
        let pk = PublicKey::from_secret_key(&sk, &mut rng);
        let a = encrypt_at_level(&par, &sk, &pk, level, true, &mut rng);
        // The largest plaintext, and a random one.
        for p in [vec![t - 1; par.degree()], random_message(&par, &mut rng)] {
            let pt = Plaintext::encode_at_level(&par, &p, Encoding::Polynomial, level).unwrap();
            let rgsw = sk.encrypt_rgsw(&pt, &mut rng).unwrap();
            let product = Tracked {
                ct: a.ct.multiply_rgsw(&rgsw).unwrap(),
                m: mul_messages(&p, &a.m, t),
                bound: a.bound.multiply_rgsw(&rgsw).unwrap(),
            };
            product.check(&sk);
        }
        let pt = Plaintext::zero(&par, 0).unwrap();
        let rgsw = sk.encrypt_rgsw(&pt, &mut rng).unwrap();
        if level != 0 {
            assert!(a.bound.multiply_rgsw(&rgsw).is_err());
        }
        assert!(a.bound.square().unwrap().multiply_rgsw(&rgsw).is_err());
    }
}

#[test]
fn dot_products_stay_below_the_bound() {
    let mut rng = StdRng::seed_from_u64(14);
    let par = Parameters::test_parameters(3, 16);
    let t = t_of(&par);
    let sk = SecretKey::generate(&par, &mut rng);
    let pk = PublicKey::from_secret_key(&sk, &mut rng);
    let inputs: Vec<Tracked> = (0..5)
        .map(|i| encrypt_at_level(&par, &sk, &pk, 0, i % 2 == 0, &mut rng))
        .collect();
    let messages: Vec<Vec<u64>> = (0..5).map(|_| random_message(&par, &mut rng)).collect();
    let pts: Vec<Plaintext> = messages
        .iter()
        .map(|p| Plaintext::encode(&par, p, Encoding::Polynomial).unwrap())
        .collect();
    let cts: Vec<Ciphertext> = inputs.iter().map(|x| x.ct.clone()).collect();
    let bounds: Vec<NoiseBound> = inputs.iter().map(|x| x.bound.clone()).collect();
    let mut m = vec![0u64; par.degree()];
    for (x, p) in inputs.iter().zip(&messages) {
        m = add_messages(&m, &mul_messages(p, &x.m, t), t);
    }
    Tracked {
        ct: crate::bfv::evaluation::dot_product_scalar(&cts, &pts).unwrap(),
        m,
        bound: NoiseBound::dot_product_scalar(&bounds, &pts).unwrap(),
    }
    .check(&sk);
    assert!(matches!(
        NoiseBound::dot_product_scalar(&[], &[]),
        Err(Error::DotProduct(_))
    ));
    assert!(matches!(
        NoiseBound::dot_product_scalar(&bounds, &pts[..2]),
        Err(Error::DotProduct(_))
    ));
}

#[test]
fn supported_depth_follows_the_bound() {
    let mut rng = StdRng::seed_from_u64(15);
    for (moduli, degree) in [(1usize, 16usize), (2, 16), (4, 1024), (6, 1024)] {
        let par = Parameters::test_parameters(moduli, degree);
        let depth = par.supported_depth().unwrap();
        if moduli == 1 {
            assert_eq!(depth, 0);
            continue;
        }
        let sk = SecretKey::generate(&par, &mut rng);
        let rk = RelinearizationKey::new(&sk, &mut rng).unwrap();
        let mut bound = NoiseBound::fresh_public_key(&par, 0, 1).unwrap();
        for _ in 0..depth {
            bound = bound.square().unwrap().relinearize(&rk).unwrap();
            assert!(bound.is_decryptable().unwrap());
        }
        let next = bound.square().and_then(|b| b.relinearize(&rk));
        assert!(next.map_or(true, |b| !b.is_decryptable().unwrap()));
    }
}

#[test]
fn accumulator_rejects_too_many_products() {
    let limit = BigUint::from(3u32);
    assert!(check_product_count(3, &limit).is_ok());
    assert!(matches!(
        check_product_count(4, &limit),
        Err(Error::DotProduct(
            crate::error::DotProductError::TooManyProducts { maximum: 3 }
        ))
    ));
}

#[test]
fn accumulated_products_stay_below_the_bound() {
    for degree in [16usize, 1024] {
        let mut rng = StdRng::seed_from_u64(16);
        let par = Parameters::test_parameters(4, degree);
        let t = t_of(&par);
        let sk = SecretKey::generate(&par, &mut rng);
        let pk = PublicKey::from_secret_key(&sk, &mut rng);
        let rk = RelinearizationKey::new(&sk, &mut rng).unwrap();
        let pairs: Vec<(Tracked, Tracked)> = (0..4)
            .map(|i| {
                (
                    encrypt_at_level(&par, &sk, &pk, 0, i % 2 == 0, &mut rng),
                    encrypt_at_level(&par, &sk, &pk, 0, true, &mut rng),
                )
            })
            .collect();
        let mut acc = CiphertextProductAccumulator::new(&par, 0).unwrap();
        let mut m = vec![0u64; degree];
        for (a, b) in &pairs {
            acc.add_product(&a.ct, &b.ct).unwrap();
            m = add_messages(&m, &mul_messages(&a.m, &b.m, t), t);
        }
        let bounds: Vec<(NoiseBound, NoiseBound)> = pairs
            .iter()
            .map(|(a, b)| (a.bound.clone(), b.bound.clone()))
            .collect();
        let sum = Tracked {
            ct: acc.finish().unwrap(),
            m,
            bound: NoiseBound::accumulate_products(&bounds).unwrap(),
        };
        assert_eq!(sum.bound.parts(), 3);
        sum.check(&sk);
        sum.relinearize(&rk).check(&sk);
        // One product is at least the bound of a single multiplication.
        let single = NoiseBound::accumulate_products(&bounds[..1]).unwrap();
        assert!(
            single.infinity_bound() > bounds[0].0.multiply(&bounds[0].1).unwrap().infinity_bound()
        );
    }
    let par = Parameters::test_parameters(4, 16);
    assert!(matches!(
        NoiseBound::accumulate_products(&[]),
        Err(Error::DotProduct(_))
    ));
    let fresh = NoiseBound::fresh_secret_key(&par, 0).unwrap();
    let other = NoiseBound::fresh_secret_key(&par, 1).unwrap();
    assert!(
        NoiseBound::accumulate_products(&[(fresh.clone(), fresh), (other.clone(), other)]).is_err()
    );
}
