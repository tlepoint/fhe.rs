#![warn(missing_docs, unused_imports)]
// Expect indexing in this performance-critical RNS scaler implementation
#![expect(
    clippy::indexing_slicing,
    reason = "performance or example code relies on validated indices"
)]

//! RNS scaler inspired from Remark 3.2 of <https://eprint.iacr.org/2021/204.pdf>.

use super::RnsContext;
use itertools::{Itertools, izip};
use ndarray::{ArrayView1, ArrayViewMut1};
use num_bigint::BigUint;
use num_traits::{One, ToPrimitive, Zero};
use std::{cmp::min, sync::Arc};

mod accuracy;
mod kernel;
mod wide;

use kernel::{Correction, Fraction, RoundingTerm};

/// Scaling factor when performing a RNS scaling.
///
/// Construct this value explicitly; there is no uninitialized default.
/// ```compile_fail
/// let invalid = fhe_math::rns::ScalingFactor::default();
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ScalingFactor {
    numerator: BigUint,
    denominator: BigUint,
    pub(crate) is_one: bool,
}

impl ScalingFactor {
    /// Create a new scaling factor. Aborts if the denominator is 0.
    #[must_use]
    pub fn new(numerator: &BigUint, denominator: &BigUint) -> Self {
        assert_ne!(denominator, &BigUint::zero());
        Self {
            numerator: numerator.clone(),
            denominator: denominator.clone(),
            is_one: numerator == denominator,
        }
    }

    /// Returns the identity element of `Self`.
    #[must_use]
    pub fn one() -> Self {
        Self {
            numerator: BigUint::one(),
            denominator: BigUint::one(),
            is_one: true,
        }
    }
}

/// Scaler for a RNS context.
/// This is a helper struct to perform RNS scaling.
///
/// Fractional corrections use fixed-point approximations. For large contexts,
/// results extremely close to centering or rounding boundaries can differ from
/// exact rational arithmetic.
///
/// Construct this value explicitly; there is no uninitialized default.
/// ```compile_fail
/// let invalid = fhe_math::rns::RnsScaler::default();
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RnsScaler {
    from: Arc<RnsContext>,
    to: Arc<RnsContext>,
    scaling_factor: ScalingFactor,

    gamma: Box<[u64]>,
    gamma_shoup: Box<[u64]>,
    theta_gamma: Fraction,

    omega: Box<[Box<[u64]>]>,
    omega_shoup: Box<[Box<[u64]>]>,
    theta_omega: Box<[RoundingTerm]>,

    theta_garner: Box<[u128]>,
    theta_garner_shift: u32,
}

impl RnsScaler {
    /// Create a RNS scaler by numerator / denominator.
    ///
    /// Aborts if denominator is equal to 0.
    #[must_use]
    pub fn new(
        from: &Arc<RnsContext>,
        to: &Arc<RnsContext>,
        scaling_factor: ScalingFactor,
    ) -> Self {
        assert!(from.moduli.len() <= kernel::MAX_MODULI);

        // Let's define gamma = round(numerator * from.product / denominator)
        let (gamma, theta_gamma) = Self::extract_projection_and_theta(
            to,
            &from.product,
            &scaling_factor.numerator,
            &scaling_factor.denominator,
            false,
        );
        let gamma_shoup = izip!(&gamma, &to.moduli)
            .map(|(wi, q)| q.shoup(*wi))
            .collect_vec();

        // Let's define omega_i = round(from.garner_i * numerator / denominator)
        let mut omega = vec![vec![0u64; from.moduli.len()].into_boxed_slice(); to.moduli.len()];
        let mut omega_shoup =
            vec![vec![0u64; from.moduli.len()].into_boxed_slice(); to.moduli.len()];
        let (omegas_i, thetas_i): (Vec<Vec<u64>>, Vec<Fraction>) = from
            .garner
            .iter()
            .map(|garner_i| {
                Self::extract_projection_and_theta(
                    to,
                    garner_i,
                    &scaling_factor.numerator,
                    &scaling_factor.denominator,
                    true,
                )
            })
            .unzip();

        for (i, omega_i) in omegas_i.iter().enumerate() {
            for j in 0..to.moduli.len() {
                let qj = &to.moduli[j];
                omega[j][i] = qj.reduce(omega_i[j]);
                omega_shoup[j][i] = qj.shoup(omega[j][i]);
            }
        }

        // Determine the shift so that the sum of the scaled theta_garner fit on an U192
        // (shift + 1) + log(q * n) <= 192
        let theta_garner_shift = min(
            from.moduli_u64
                .iter()
                .map(|qi| {
                    192 - 1
                        - ((*qi as u128) * (from.moduli_u64.len() as u128))
                            .next_power_of_two()
                            .ilog2()
                })
                .min()
                .unwrap(),
            127,
        );
        // Finally, define theta_garner_i = from.garner_i / product, also scaled by
        // 2^127.
        let theta_garner = from
            .garner
            .iter()
            .map(|garner_i| {
                let theta: BigUint =
                    ((garner_i << theta_garner_shift) + (&from.product >> 1)) / &from.product;
                theta.to_u128().unwrap()
            })
            .collect();

        // Integral projections need no rounding correction. In particular,
        // when BFV scales from Q*P by t/Q, the extra P residues have integral
        // Garner projections. Their zero terms can be omitted for every
        // coefficient. This schedule depends only on the public contexts and
        // scaling factor, never on the residues being scaled.
        let theta_omega = thetas_i
            .into_iter()
            .enumerate()
            .filter(|(_, theta)| theta.magnitude != 0)
            .map(|(index, theta)| RoundingTerm { index, theta })
            .collect();

        Self {
            from: from.clone(),
            to: to.clone(),
            scaling_factor,
            gamma: gamma.into_boxed_slice(),
            gamma_shoup: gamma_shoup.into_boxed_slice(),
            theta_gamma,
            omega: omega.into_boxed_slice(),
            omega_shoup: omega_shoup.into_boxed_slice(),
            theta_omega,
            theta_garner,
            theta_garner_shift,
        }
    }

    // Let's define gamma = round(numerator * input / denominator)
    // and theta_gamma such that theta_gamma = numerator * input / denominator -
    // gamma. This function projects gamma in the RNS context, and scales
    // theta_gamma by 2**127 and rounds. It outputs the projection of gamma in the
    // RNS context, and theta_gamma as a sign and a magnitude.
    fn extract_projection_and_theta(
        ctx: &RnsContext,
        input: &BigUint,
        numerator: &BigUint,
        denominator: &BigUint,
        round_up: bool,
    ) -> (Vec<u64>, Fraction) {
        let gamma = (numerator * input + (denominator >> 1)) / denominator;
        let projected = ctx.project(&gamma);

        let mut theta = (numerator * input) % denominator;
        let mut theta_sign = false;
        if denominator > &BigUint::one() {
            // If denominator is odd, flip theta if theta > (denominator >> 1)
            if denominator & BigUint::one() == BigUint::one() {
                if theta > (denominator >> 1) {
                    theta_sign = true;
                    theta = denominator - theta;
                }
            } else {
                // denominator is even, flip if theta >= (denominator >> 1)
                if theta >= (denominator >> 1) {
                    theta_sign = true;
                    theta = denominator - theta;
                }
            }
        }
        // theta = ((theta << 127) + (denominator >> 1)) / denominator;
        if round_up {
            if theta_sign {
                theta = (theta << 127) / denominator;
            } else {
                theta = ((theta << 127) + denominator - BigUint::one()) / denominator;
            }
        } else if theta_sign {
            theta = ((theta << 127) + denominator - BigUint::one()) / denominator;
        } else {
            theta = (theta << 127) / denominator;
        }
        let theta = Fraction {
            magnitude: theta.to_u128().unwrap(),
            negative: theta_sign,
        };
        (projected, theta)
    }

    /// Output the RNS representation of the rests scaled by numerator *
    /// denominator, and either rounded or floored.
    ///
    /// Panics if the input length differs from the source modulus count, or
    /// `size` is zero or exceeds the destination modulus count.
    #[must_use]
    pub fn scale_new(&self, rests: ArrayView1<u64>, size: usize) -> Vec<u64> {
        assert_eq!(rests.len(), self.from.moduli_u64.len());
        assert!(size > 0 && size <= self.to.moduli_u64.len());
        let mut out = vec![0; size];
        self.scale(rests, (&mut out).into(), 0);
        out
    }

    /// Compute the RNS representation of the rests scaled by numerator *
    /// denominator, and either rounded or floored, and store the result in
    /// `out`.
    ///
    /// Panics if the input length differs from the source modulus count, or
    /// the nonempty output range lies outside the destination moduli.
    pub fn scale(&self, rests: ArrayView1<u64>, out: ArrayViewMut1<u64>, starting_index: usize) {
        assert_eq!(rests.len(), self.from.moduli_u64.len());
        assert!(!out.is_empty());
        assert!(starting_index <= self.to.moduli_u64.len());
        assert!(out.len() <= self.to.moduli_u64.len() - starting_index);

        // Specialize once on the public scaling factor, so basis conversion
        // does not carry the fractional-correction branches and scratch.
        if self.scaling_factor.is_one {
            self.scale_inner::<true>(rests, out, starting_index);
        } else {
            self.scale_inner::<false>(rests, out, starting_index);
        }
    }

    fn scale_inner<const IDENTITY: bool>(
        &self,
        rests: ArrayView1<u64>,
        mut out: ArrayViewMut1<u64>,
        starting_index: usize,
    ) {
        // The number of source moduli is checked by the constructor and by
        // `scale`. The kernel's other preconditions hold for the constants
        // computed by the constructor.
        let v = kernel::garner_quotient(&rests, &self.theta_garner, self.theta_garner_shift);
        let w = if IDENTITY {
            Correction::ZERO
        } else {
            kernel::rounding_correction(&rests, &self.theta_omega, self.theta_gamma, v)
        };

        for (i, out_i) in (starting_index..).zip(out.iter_mut()) {
            *out_i = kernel::scaled_residue::<_, IDENTITY>(
                &self.to.moduli[i],
                &rests,
                &self.omega[i],
                &self.omega_shoup[i],
                self.gamma[i],
                self.gamma_shoup[i],
                v,
                w,
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use std::{error::Error, panic::catch_unwind, sync::Arc};

    use super::RnsScaler;
    use crate::rns::{RnsContext, scaler::ScalingFactor};
    use ndarray::ArrayView1;
    use num_bigint::BigUint;
    use num_traits::{ToPrimitive, Zero};
    use rand::{Rng as RngCore, rng};

    #[test]
    fn rejects_invalid_dimensions_in_all_profiles() -> Result<(), Box<dyn Error>> {
        let ctx = Arc::new(RnsContext::new(&[17])?);
        let scaler = RnsScaler::new(&ctx, &ctx, ScalingFactor::one());
        for rests in [vec![], vec![1, 2]] {
            assert!(catch_unwind(|| scaler.scale_new(rests.as_slice().into(), 1)).is_err());
        }
        for size in [0, 2, usize::MAX] {
            assert!(catch_unwind(|| scaler.scale_new((&[1u64][..]).into(), size)).is_err());
        }
        for start in [1, 2, usize::MAX] {
            assert!(
                catch_unwind(|| {
                    let mut out = [0u64];
                    scaler.scale((&[1u64][..]).into(), (&mut out[..]).into(), start);
                })
                .is_err()
            );
        }
        Ok(())
    }

    #[test]
    fn signed_rounding_matches_integer_reference() -> Result<(), Box<dyn Error>> {
        // Exhaust both signs and rounding ties, with odd and even source products.
        for moduli in [&[17u64, 19][..], &[4u64, 17][..]] {
            let from = Arc::new(RnsContext::new(moduli)?);
            let to = Arc::new(RnsContext::new(&[37, 41])?);
            let modulus = from.modulus().to_i64().unwrap();
            for (num, den) in [(1i64, 2i64), (2, 3), (5, 7), (17, modulus)] {
                let scaler = RnsScaler::new(
                    &from,
                    &to,
                    ScalingFactor::new(&BigUint::from(num as u64), &BigUint::from(den as u64)),
                );
                for x in 0..modulus {
                    let centered = if x >= (modulus + 1) / 2 {
                        x - modulus
                    } else {
                        x
                    };
                    let product = centered * num;
                    let rounded = if product < 0 {
                        -((-product + (den - 1) / 2) / den)
                    } else {
                        (product + den / 2) / den
                    };
                    let rests = from.project(&BigUint::from(x as u64));
                    let actual = scaler.scale_new(rests.as_slice().into(), 2);
                    assert_eq!(
                        actual,
                        vec![rounded.rem_euclid(37) as u64, rounded.rem_euclid(41) as u64],
                        "x={x}, factor={num}/{den}"
                    );
                    let mut suffix = [0u64];
                    scaler.scale(rests.as_slice().into(), (&mut suffix[..]).into(), 1);
                    assert_eq!(suffix[0], actual[1]);
                }
            }
        }
        Ok(())
    }

    fn exact_scaled_residues(
        x: &BigUint,
        from: &RnsContext,
        to: &RnsContext,
        numerator: &BigUint,
        denominator: &BigUint,
    ) -> Vec<u64> {
        let negative = x >= &((from.modulus() + 1u64) >> 1usize);
        let magnitude = if negative {
            from.modulus() - x
        } else {
            x.clone()
        };
        // Signed ties round toward positive infinity.
        let bias = if negative {
            (denominator - 1u64) >> 1usize
        } else {
            denominator >> 1usize
        };
        let rounded = ((magnitude * numerator + bias) / denominator) % to.modulus();
        let reduced = if negative && !rounded.is_zero() {
            to.modulus() - rounded
        } else {
            rounded
        };
        to.project(&reduced)
    }

    #[test]
    fn sparse_rounding_matches_exact_arithmetic_with_strided_views() -> Result<(), Box<dyn Error>> {
        use ndarray::s;

        let to = Arc::new(RnsContext::new(&[37, 41, 43])?);
        for (moduli, denominator, indices) in [
            ([5u64, 7, 11], 35u64, [0, 1]),
            ([11, 5, 7], 35, [1, 2]),
            ([4, 9, 5], 36, [0, 1]),
        ] {
            let from = Arc::new(RnsContext::new(&moduli)?);
            for (num, den) in [(0u64, 1u64), (2, 1), (2, 2), (3, denominator), (7, 13)] {
                let numerator = BigUint::from(num);
                let denominator = BigUint::from(den);
                let scaler =
                    RnsScaler::new(&from, &to, ScalingFactor::new(&numerator, &denominator));
                if num == 3 {
                    assert_eq!(
                        scaler
                            .theta_omega
                            .iter()
                            .map(|term| term.index)
                            .collect::<Vec<_>>(),
                        indices
                    );
                    assert_eq!(scaler.theta_gamma.magnitude, 0);
                } else if num == 7 {
                    assert_eq!(scaler.theta_omega.len(), moduli.len());
                    assert_ne!(scaler.theta_gamma.magnitude, 0);
                } else {
                    assert!(scaler.theta_omega.is_empty());
                }
                for x in 0..from.modulus().to_u64().unwrap() {
                    let x = BigUint::from(x);
                    let expected = exact_scaled_residues(&x, &from, &to, &numerator, &denominator);
                    let rests = from.project(&x);
                    assert_eq!(scaler.scale_new(rests.as_slice().into(), 3), expected);

                    let interleaved: Vec<_> = rests.iter().flat_map(|r| [*r, u64::MAX]).collect();
                    let input = ArrayView1::from(&interleaved);
                    let mut output = [u64::MAX; 4];
                    scaler.scale(
                        input.slice(s![..;2]),
                        ndarray::ArrayViewMut1::from(&mut output[..]).slice_move(s![1..;2]),
                        1,
                    );
                    assert_eq!(output, [u64::MAX, expected[1], u64::MAX, expected[2]]);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn bfv_sparse_rounding_preserves_dense_boundaries_and_exact_random_results()
    -> Result<(), Box<dyn Error>> {
        use rand::SeedableRng;
        use rand_chacha::ChaCha8Rng;

        let moduli = [
            562949954093057u64,
            4611686018326724609,
            4611686018309947393,
            4611686018282684417,
            4611686018257518593,
        ];
        let from = Arc::new(RnsContext::new(&moduli)?);
        let to = Arc::new(RnsContext::new(&moduli[..2])?);
        let denominator = to.modulus();
        let mut rng = ChaCha8Rng::seed_from_u64(42);
        let mut inputs = vec![
            BigUint::from(0u64),
            BigUint::from(1u64),
            from.modulus() - 1u64,
        ];
        let mut boundaries = Vec::new();
        for center in [from.modulus() >> 1usize, denominator >> 1usize] {
            for x in [&center - 1u64, center.clone(), &center + 1u64] {
                boundaries.push(from.modulus() - &x);
                boundaries.push(x);
            }
        }
        for _ in 0..128 {
            let residues: Vec<_> = moduli.iter().map(|q| rng.next_u64() % q).collect();
            inputs.push(from.lift(residues.as_slice().into()));
        }
        for num in [1u64, 2, 2056193] {
            let numerator = BigUint::from(num);
            let scaler = RnsScaler::new(&from, &to, ScalingFactor::new(&numerator, denominator));
            assert_eq!(scaler.theta_omega.len(), 2);
            assert_eq!(scaler.theta_gamma.magnitude, 0);
            // Reconstruct the original dense schedule, including zero terms.
            // For large contexts the existing fixed-point approximation can
            // disagree with exact arithmetic extremely close to centering or
            // rounding ties. Preserve its behavior at those boundaries; this
            // optimization changes only the work performed, not the precision.
            let mut dense = scaler.clone();
            dense.theta_omega = from
                .garner
                .iter()
                .enumerate()
                .map(|(index, garner)| {
                    let (_, theta) = RnsScaler::extract_projection_and_theta(
                        &to,
                        garner,
                        &numerator,
                        denominator,
                        true,
                    );
                    super::RoundingTerm { index, theta }
                })
                .collect();
            for x in inputs.iter().chain(&boundaries) {
                let residues = from.project(x);
                assert_eq!(
                    scaler.scale_new(residues.as_slice().into(), 2),
                    dense.scale_new(residues.as_slice().into(), 2)
                );
            }
            for x in &inputs {
                let residues = from.project(x);
                assert_eq!(
                    scaler.scale_new(residues.as_slice().into(), 2),
                    exact_scaled_residues(x, &from, &to, &numerator, denominator),
                    "num={num}, x={x}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn rounding_correction_keeps_its_sign_for_many_large_moduli() -> Result<(), Box<dyn Error>> {
        use rand::{RngExt, SeedableRng};

        // With at least nine 62-bit moduli, the scaled rounding correction can
        // exceed 2^191. It must not be mistaken for a negative value.
        let mut primes = vec![];
        let mut upper_bound = 1 << 62;
        while primes.len() < 28 {
            upper_bound = crate::zq::primes::generate_prime(62, 16, upper_bound).unwrap();
            primes.push(upper_bound);
        }
        let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(0);

        for count in [8, 9, 10, 28] {
            let ctx = Arc::new(RnsContext::new(&primes[..count])?);
            let q = ctx.modulus();
            for positive in [true, false] {
                // Choose the numerator so that every garner_i * numerator / q
                // has a fractional part next to 1/2, all with the same sign.
                let numerator_rests: Vec<u64> = primes[..count]
                    .iter()
                    .map(|qi| {
                        let half = if positive { qi / 2 } else { qi / 2 + 1 };
                        ((q / qi) % qi * half % qi).to_u64().unwrap()
                    })
                    .collect();
                let numerator = ctx.lift(numerator_rests.as_slice().into());
                let scaler = RnsScaler::new(&ctx, &ctx, ScalingFactor::new(&numerator, q));
                assert_eq!(scaler.theta_omega.len(), count);
                assert!(
                    scaler
                        .theta_omega
                        .iter()
                        .all(|t| t.theta.negative != positive)
                );

                let mut inputs = vec![
                    primes[..count].iter().map(|qi| qi - 1).collect::<Vec<_>>(),
                    primes[..count].iter().map(|qi| qi - qi / 10).collect(),
                ];
                inputs.extend((0..100).map(|_| {
                    primes[..count]
                        .iter()
                        .map(|qi| rng.random_range(0..*qi))
                        .collect()
                }));
                for rests in inputs {
                    let x = ctx.lift(rests.as_slice().into());
                    assert_eq!(
                        scaler.scale_new(rests.as_slice().into(), count),
                        exact_scaled_residues(&x, &ctx, &ctx, &numerator, q),
                        "moduli={count}, positive={positive}"
                    );
                }
            }
        }
        Ok(())
    }

    /// The proofs in `kernel` and `accuracy` assume these properties of the
    /// precomputed constants, whose construction uses big integers.
    #[test]
    fn constants_satisfy_the_proof_assumptions() -> Result<(), Box<dyn Error>> {
        use num_bigint::BigInt;

        let primes = [
            4611686018326724609u64,
            4611686018309947393,
            4611686018282684417,
            4611686018257518593,
            4611686018232352769,
        ];
        let to = Arc::new(RnsContext::new(&[2, 37, 1153, primes[4]])?);
        for moduli in [&[2u64][..], &[17], &[4, 15, 1153], &primes[..4]] {
            let from = Arc::new(RnsContext::new(moduli)?);
            let q = BigInt::from(from.product.clone());
            let small = |x: u64| BigUint::from(x);
            for (num, den) in [
                (small(1), small(1)),
                (small(0), small(3)),
                (small(1), small(2)),
                (small(2), small(3)),
                (small(65537), from.product.clone()),
                (from.product.clone() + 1u64, small(46116860181065)),
                (to.product.clone(), from.product.clone()),
                (from.product.clone(), to.product.clone()),
            ] {
                let scaler = RnsScaler::new(&from, &to, ScalingFactor::new(&num, &den));
                let shift = scaler.theta_garner_shift;
                assert!((2..=127).contains(&shift));
                assert_eq!(scaler.theta_garner.len(), moduli.len());
                assert_eq!(scaler.omega.len(), to.moduli.len());
                assert_eq!(scaler.gamma.len(), to.moduli.len());

                // theta_garner_i = round(2^shift * garner_i / q) <= 2^shift
                for (theta, garner) in scaler.theta_garner.iter().zip(&from.garner) {
                    assert!(*theta <= 1u128 << shift);
                    let error: BigInt =
                        &q * BigInt::from(*theta) - (BigInt::from(garner.clone()) << shift);
                    assert!(error.magnitude() * 2u32 <= from.product);
                }

                // Rounded constants, and fractional parts up to 2^-127.
                let round = |x: &BigUint| -> BigUint { (&num * x + (&den >> 1)) / &den };
                let check = |theta: super::Fraction, input: &BigUint| {
                    assert!(theta.magnitude <= 1u128 << 126);
                    let mut signed = BigInt::from(theta.magnitude);
                    if theta.negative {
                        signed = -signed;
                    }
                    let remainder = BigInt::from(&num * input) - BigInt::from(&den * round(input));
                    let error: BigInt = BigInt::from(den.clone()) * signed - (remainder << 127);
                    assert!(error.magnitude() <= &den, "{num}/{den}");
                };
                check(scaler.theta_gamma, &from.product);
                // Strictly increasing indices list exactly the nonzero terms.
                assert!(scaler.theta_omega.is_sorted_by(|a, b| a.index < b.index));
                for (i, garner) in from.garner.iter().enumerate() {
                    let theta = scaler.theta_omega.iter().find(|term| term.index == i);
                    let zero = super::Fraction {
                        magnitude: 0,
                        negative: false,
                    };
                    check(theta.map_or(zero, |term| term.theta), garner);
                }

                for (j, qj) in to.moduli_u64.iter().enumerate() {
                    let residue = |x: &BigUint| (round(x) % qj).to_u64().unwrap();
                    let shoup = |x: u64| ((u128::from(x) << 64) / u128::from(*qj)) as u64;
                    assert_eq!(scaler.gamma[j], residue(&from.product));
                    assert_eq!(scaler.gamma_shoup[j], shoup(scaler.gamma[j]));
                    assert_eq!(scaler.omega[j].len(), moduli.len());
                    assert_eq!(scaler.omega_shoup[j].len(), moduli.len());
                    for (i, garner) in from.garner.iter().enumerate() {
                        assert_eq!(scaler.omega[j][i], residue(garner));
                        assert_eq!(scaler.omega_shoup[j][i], shoup(scaler.omega[j][i]));
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn constructor() -> Result<(), Box<dyn Error>> {
        let q = Arc::new(RnsContext::new(&[4, 4611686018326724609, 1153])?);

        let scaler = RnsScaler::new(&q, &q, ScalingFactor::one());
        assert_eq!(scaler.from, q);

        assert!(
            catch_unwind(|| ScalingFactor::new(&BigUint::from(1u64), &BigUint::zero())).is_err()
        );
        Ok(())
    }

    #[test]
    fn scale_same_context() -> Result<(), Box<dyn Error>> {
        let ntests = 1000;
        let q = Arc::new(RnsContext::new(&[4u64, 4611686018326724609, 1153])?);
        let mut rng = rng();

        for numerator in &[1u64, 2, 3, 100, 1000, 4611686018326724610] {
            for denominator in &[1u64, 2, 3, 4, 100, 101, 1000, 1001, 4611686018326724610] {
                let n = BigUint::from(*numerator);
                let d = BigUint::from(*denominator);
                let scaler = RnsScaler::new(&q, &q, ScalingFactor::new(&n, &d));

                for _ in 0..ntests {
                    let x = vec![
                        rng.next_u64() % q.moduli_u64[0],
                        rng.next_u64() % q.moduli_u64[1],
                        rng.next_u64() % q.moduli_u64[2],
                    ];
                    let mut x_lift = q.lift(ArrayView1::from(&x));
                    let x_sign = x_lift >= (q.modulus() >> 1);
                    if x_sign {
                        x_lift = q.modulus() - x_lift;
                    }

                    let z = scaler.scale_new((&x).into(), x.len());
                    let x_scaled_round = if x_sign {
                        if d.to_u64().unwrap() % 2 == 0 {
                            q.modulus()
                                - (&(&x_lift * &n + ((&d >> 1usize) - 1u64)) / &d) % q.modulus()
                        } else {
                            q.modulus() - (&(&x_lift * &n + (&d >> 1)) / &d) % q.modulus()
                        }
                    } else {
                        &(&x_lift * &n + (&d >> 1)) / &d
                    };
                    assert_eq!(z, q.project(&x_scaled_round));
                }
            }
        }
        Ok(())
    }

    #[test]
    fn scale_different_contexts() -> Result<(), Box<dyn Error>> {
        let ntests = 100;
        let q = Arc::new(RnsContext::new(&[4u64, 4611686018326724609, 1153])?);
        let r = Arc::new(RnsContext::new(&[
            4u64,
            4611686018326724609,
            1153,
            4611686018309947393,
            4611686018282684417,
            4611686018257518593,
            4611686018232352769,
            4611686018171535361,
            4611686018106523649,
            4611686018058289153,
        ])?);
        let mut rng = rng();

        for numerator in &[1u64, 2, 3, 100, 1000, 4611686018326724610] {
            for denominator in &[1u64, 2, 3, 4, 100, 101, 1000, 1001, 4611686018326724610] {
                let n = BigUint::from(*numerator);
                let d = BigUint::from(*denominator);
                let scaler = RnsScaler::new(&q, &r, ScalingFactor::new(&n, &d));
                for _ in 0..ntests {
                    let x = vec![
                        rng.next_u64() % q.moduli_u64[0],
                        rng.next_u64() % q.moduli_u64[1],
                        rng.next_u64() % q.moduli_u64[2],
                    ];

                    let mut x_lift = q.lift(ArrayView1::from(&x));
                    let x_sign = x_lift >= (q.modulus() >> 1);
                    if x_sign {
                        x_lift = q.modulus() - x_lift;
                    }

                    let y = scaler.scale_new((&x).into(), r.moduli.len());
                    let x_scaled_round = if x_sign {
                        if d.to_u64().unwrap() % 2 == 0 {
                            r.modulus()
                                - (&(&x_lift * &n + ((&d >> 1usize) - 1u64)) / &d) % r.modulus()
                        } else {
                            r.modulus() - (&(&x_lift * &n + (&d >> 1)) / &d) % r.modulus()
                        }
                    } else {
                        &(&x_lift * &n + (&d >> 1)) / &d
                    };
                    assert_eq!(y, r.project(&x_scaled_round));
                }
            }
        }
        Ok(())
    }
}
