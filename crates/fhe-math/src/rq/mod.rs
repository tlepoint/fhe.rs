#![warn(missing_docs, unused_imports)]
// Expect indexing/slicing in this performance-critical polynomial arithmetic module.
// This code heavily uses RNS representation and requires fast array access.
#![expect(
    clippy::indexing_slicing,
    reason = "performance or example code relies on validated indices"
)]

//! Polynomials in R_q\[x\] = (ZZ_q1 x ... x ZZ_qn)\[x\] where the qi's are
//! prime moduli in zq.

mod context;
mod convert;
mod dot_product;
mod modulus_switch;
mod ops;
mod rns_component;
mod serialize;

pub mod scaler;
pub mod switcher;
mod wire;
use self::{scaler::Scaler, switcher::Switcher};
use crate::{Error, Result, zq::Modulus};
pub use context::Context;
pub use dot_product::{DotProductWorkspace, dot_product, dot_product_iter};
use fhe_util::sample_vec_cbd;
use itertools::{Itertools, izip};
use ndarray::{Array2, ArrayView2, Axis, s};
use rand::{CryptoRng, Rng as RngCore, SeedableRng};
use rand_chacha::ChaCha8Rng;
use sha2::{Digest, Sha256};
use std::marker::PhantomData;
use std::sync::Arc;
use zeroize::{Zeroize, Zeroizing};

/// Possible representations of the underlying polynomial.
#[derive(Default, Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Representation {
    /// This is the list of coefficients ci, such that the polynomial is c0 + c1
    /// * x + ... + c_(degree - 1) * x^(degree - 1)
    #[default]
    PowerBasis,
    /// This is the NTT representation of the PowerBasis representation.
    Ntt,
    /// This is a "Shoup" representation of the Ntt representation used for
    /// faster multiplication.
    NttShoup,
}

/// Marker type for PowerBasis representation.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct PowerBasis;

/// Marker type for Ntt representation.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Ntt;

/// Marker type for NttShoup representation.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct NttShoup;

/// Sealed trait implemented by the three supported representation markers.
///
/// ```compile_fail
/// use fhe_math::rq::{Representation, RepresentationTag};
/// #[derive(Default, Clone, Copy)]
/// struct Custom;
/// impl RepresentationTag for Custom {
///     const REPRESENTATION: Representation = Representation::Ntt;
/// }
/// ```
pub trait RepresentationTag: sealed::Representation + Default + Copy + 'static {
    /// Associated runtime representation.
    const REPRESENTATION: Representation;
}

impl RepresentationTag for PowerBasis {
    const REPRESENTATION: Representation = Representation::PowerBasis;
}

impl RepresentationTag for Ntt {
    const REPRESENTATION: Representation = Representation::Ntt;
}

impl RepresentationTag for NttShoup {
    const REPRESENTATION: Representation = Representation::NttShoup;
}

/// Marker trait for representations that can be scaled/switched without
/// requiring Shoup coefficients. Sealed to the supported transitions.
///
/// ```compile_fail
/// use fhe_math::rq::{NttShoup, ScaleRepresentation};
/// fn scalable<T: ScaleRepresentation>() {}
/// scalable::<NttShoup>();
/// ```
pub trait ScaleRepresentation: RepresentationTag + sealed::Scalable {}

mod sealed {
    pub trait Representation {}
    pub trait Scalable {}
    impl Representation for super::PowerBasis {}
    impl Representation for super::Ntt {}
    impl Representation for super::NttShoup {}
    impl Scalable for super::PowerBasis {}
    impl Scalable for super::Ntt {}
}

impl ScaleRepresentation for PowerBasis {}
impl ScaleRepresentation for Ntt {}

/// An exponent for a substitution.
///
/// The exponent and its cached permutation cannot be changed independently.
/// ```compile_fail
/// use fhe_math::rq::SubstitutionExponent;
/// fn invalidate(exponent: &mut SubstitutionExponent) {
///     exponent.exponent = 2;
/// }
/// ```
#[derive(Debug, PartialEq, Eq)]
pub struct SubstitutionExponent {
    /// The value of the exponent.
    exponent: usize,

    ctx: Arc<Context>,
    power_bitrev: Vec<usize>,
}

impl SubstitutionExponent {
    /// Return the validated exponent modulo twice the polynomial degree.
    #[must_use]
    pub const fn exponent(&self) -> usize {
        self.exponent
    }

    /// Creates a substitution element from an exponent.
    /// Returns an error if the exponent is even modulo 2 * degree.
    pub fn new(ctx: &Arc<Context>, exponent: usize) -> Result<Self> {
        let exponent = exponent % (2 * ctx.degree);
        if exponent & 1 == 0 {
            return Err(Error::InvalidSubstitutionExponent {
                exponent,
                degree: ctx.degree,
            });
        }
        let mut power = (exponent - 1) / 2;
        let mask = ctx.degree - 1;
        let power_bitrev = (0..ctx.degree)
            .map(|_| {
                let r = (power & mask).reverse_bits() >> (ctx.degree.leading_zeros() + 1);
                power += exponent;
                r
            })
            .collect_vec();
        Ok(Self {
            ctx: ctx.clone(),
            exponent,
            power_bitrev,
        })
    }
}

/// Struct that holds a polynomial for a specific context.
#[derive(Clone)]
pub struct Poly<R: RepresentationTag> {
    ctx: Arc<Context>,
    has_lazy_coefficients: bool,
    allow_variable_time_computations: bool,
    coefficients: Array2<u64>,
    coefficients_shoup: Option<Array2<u64>>,
    _repr: PhantomData<R>,
}

impl<R: RepresentationTag> std::fmt::Debug for Poly<R> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Poly")
            .field("context", &self.ctx)
            .field("representation", &R::REPRESENTATION)
            .finish_non_exhaustive()
    }
}

impl<R: RepresentationTag> PartialEq for Poly<R> {
    fn eq(&self, other: &Self) -> bool {
        // Variable-time permission is local execution policy, not part of the
        // polynomial's mathematical value.
        self.ctx == other.ctx
            && self.has_lazy_coefficients == other.has_lazy_coefficients
            && self.coefficients == other.coefficients
            && self.coefficients_shoup == other.coefficients_shoup
    }
}

impl<R: RepresentationTag> Eq for Poly<R> {}

// Implements zeroization of polynomials
impl<R: RepresentationTag> Zeroize for Poly<R> {
    fn zeroize(&mut self) {
        if let Some(coeffs) = self.coefficients.as_slice_mut() {
            coeffs.zeroize()
        }
        self.zeroize_shoup()
    }
}

impl<R: RepresentationTag> AsRef<Poly<R>> for Poly<R> {
    fn as_ref(&self) -> &Poly<R> {
        self
    }
}

impl<R: RepresentationTag> AsMut<Poly<R>> for Poly<R> {
    fn as_mut(&mut self) -> &mut Poly<R> {
        self
    }
}

impl<R: RepresentationTag> Poly<R> {
    /// Whether the residues are reduced to the canonical range for each
    /// modulus.
    #[must_use]
    pub const fn is_canonical(&self) -> bool {
        !self.has_lazy_coefficients
    }

    /// Lazy coefficients can reach four times the modulus. Only
    /// multiplication by an NttShoup polynomial accepts that range; elsewhere
    /// they would silently give wrong results.
    fn assert_canonical(&self) {
        assert!(
            !self.has_lazy_coefficients,
            "lazy coefficients can only be multiplied by an NttShoup polynomial"
        );
    }

    /// Creates a polynomial holding the constant 0.
    #[must_use]
    pub fn zero(ctx: &Arc<Context>) -> Self {
        let representation = R::REPRESENTATION;
        let coefficients_shoup = if representation == Representation::NttShoup {
            Some(Array2::zeros((ctx.q.len(), ctx.degree)))
        } else {
            None
        };
        Self {
            ctx: ctx.clone(),
            allow_variable_time_computations: false,
            has_lazy_coefficients: false,
            coefficients: Array2::zeros((ctx.q.len(), ctx.degree)),
            coefficients_shoup,
            _repr: PhantomData,
        }
    }

    /// Enable variable-time computations for this public polynomial.
    ///
    /// Passing [`fhe_util::VariableTime`] asserts that every coefficient is
    /// public. Classifying secret coefficients as public may expose them
    /// through timing.
    pub fn allow_variable_time_computations(&mut self, _variable_time: fhe_util::VariableTime) {
        self.allow_variable_time_computations = true
    }

    /// Return whether this polynomial permits variable-time computations.
    #[must_use]
    pub const fn allows_variable_time_computations(&self) -> bool {
        self.allow_variable_time_computations
    }

    /// Disable variable time computations when this polynomial is involved.
    pub fn disallow_variable_time_computations(&mut self) {
        self.allow_variable_time_computations = false
    }

    /// Current representation of the polynomial.
    #[must_use]
    pub const fn representation(&self) -> Representation {
        R::REPRESENTATION
    }

    /// Zeroize the shoup coefficients
    fn zeroize_shoup(&mut self) {
        if let Some(coeffs_shoup) = self
            .coefficients_shoup
            .as_mut()
            .and_then(|f| f.as_slice_mut())
        {
            coeffs_shoup.zeroize()
        }
    }

    /// Compute the Shoup representation of the coefficients.
    fn compute_coefficients_shoup(&mut self) {
        let coefficients_shoup = self
            .coefficients_shoup
            .get_or_insert_with(|| Array2::zeros((self.ctx.q.len(), self.ctx.degree)));
        izip!(
            coefficients_shoup.outer_iter_mut(),
            self.coefficients.outer_iter(),
            self.ctx.q.iter()
        )
        .for_each(|(mut v_shoup, v, qi)| {
            qi.shoup_into(v.as_slice().unwrap(), v_shoup.as_slice_mut().unwrap());
        });
    }

    /// Generate a random polynomial.
    pub fn random<T: RngCore + CryptoRng>(ctx: &Arc<Context>, rng: &mut T) -> Self {
        let mut p = Poly::zero(ctx);
        izip!(p.coefficients.outer_iter_mut(), ctx.q.iter())
            .for_each(|(mut v, qi)| qi.random_into(v.as_slice_mut().unwrap(), rng));
        if R::REPRESENTATION == Representation::NttShoup {
            p.compute_coefficients_shoup();
        }
        p
    }

    /// Generate a random polynomial deterministically from a seed.
    #[must_use]
    pub fn random_from_seed(ctx: &Arc<Context>, seed: <ChaCha8Rng as SeedableRng>::Seed) -> Self {
        // Let's hash the seed into a ChaCha8Rng seed.
        let mut hasher = Sha256::new();
        hasher.update(seed);
        let mut prng =
            ChaCha8Rng::from_seed(<ChaCha8Rng as SeedableRng>::Seed::from(hasher.finalize()));
        Self::random(ctx, &mut prng)
    }

    /// Generate a small polynomial and convert into the specified
    /// representation.
    ///
    /// Returns an error if the variance does not belong to [1, ..., 32].
    pub fn small<T: RngCore + CryptoRng>(
        ctx: &Arc<Context>,
        variance: usize,
        rng: &mut T,
    ) -> Result<Self> {
        if !(1..=32).contains(&variance) {
            return Err(Error::InvalidVariance {
                variance,
                minimum: 1,
                maximum: 32,
            });
        }

        let coeffs = Zeroizing::new(sample_vec_cbd(ctx.degree, variance, rng).map_err(|_| {
            Error::InvalidVariance {
                variance,
                minimum: 1,
                maximum: 32,
            }
        })?);
        let p = Poly::<PowerBasis>::from_signed_coefficients(coeffs.as_ref() as &[i64], ctx)?;
        if R::REPRESENTATION == Representation::PowerBasis {
            Ok(Poly::from_parts(p))
        } else if R::REPRESENTATION == Representation::Ntt {
            Ok(Poly::from_parts(p.into_ntt()))
        } else {
            Ok(Poly::from_parts(p.into_ntt_shoup()))
        }
    }

    /// Access the polynomial coefficients in RNS representation.
    #[must_use]
    pub fn coefficients(&self) -> ArrayView2<'_, u64> {
        self.coefficients.view()
    }

    /// Computes the forward Ntt on the coefficients
    fn ntt_forward(&mut self) {
        if self.allow_variable_time_computations {
            izip!(self.coefficients.outer_iter_mut(), self.ctx.ops.iter())
                .for_each(|(mut v, op)| unsafe { op.forward_vt(v.as_mut_ptr()) });
        } else {
            izip!(self.coefficients.outer_iter_mut(), self.ctx.ops.iter())
                .for_each(|(mut v, op)| op.forward(v.as_slice_mut().unwrap()));
        }
    }

    /// Computes the backward Ntt on the coefficients
    fn ntt_backward(&mut self) {
        if self.allow_variable_time_computations {
            izip!(self.coefficients.outer_iter_mut(), self.ctx.ops.iter())
                .for_each(|(mut v, op)| unsafe { op.backward_vt(v.as_mut_ptr()) });
        } else {
            izip!(self.coefficients.outer_iter_mut(), self.ctx.ops.iter())
                .for_each(|(mut v, op)| op.backward(v.as_slice_mut().unwrap()));
        }
    }

    /// Substitute x by x^i in a polynomial.
    /// In PowerBasis representation, i can be any integer that is not a
    /// multiple of 2 * degree. In Ntt and NttShoup representation, i can be any
    /// odd integer that is not a multiple of 2 * degree.
    ///
    /// # Panics
    /// Panics if the coefficients are lazy.
    pub fn substitute(&self, i: &SubstitutionExponent) -> Result<Poly<R>> {
        if self.ctx != i.ctx {
            return Err(Error::PolynomialContextMismatch);
        }
        self.assert_canonical();
        let mut q = Poly::<R>::zero(&self.ctx);
        if self.allow_variable_time_computations {
            q.allow_variable_time_computations(fhe_util::VariableTime::new(
                fhe_util::PublicData::assert_public(),
            ));
        }
        match R::REPRESENTATION {
            Representation::Ntt | Representation::NttShoup => {
                izip!(
                    q.coefficients.outer_iter_mut(),
                    self.coefficients.outer_iter()
                )
                .for_each(|(mut q_row, p_row)| {
                    for (j, k) in izip!(self.ctx.bitrev.iter(), i.power_bitrev.iter()) {
                        q_row[*j] = p_row[*k]
                    }
                });
                if R::REPRESENTATION == Representation::NttShoup {
                    izip!(
                        q.coefficients_shoup.as_mut().unwrap().outer_iter_mut(),
                        self.coefficients_shoup.as_ref().unwrap().outer_iter()
                    )
                    .for_each(|(mut q_row, p_row)| {
                        for (j, k) in izip!(self.ctx.bitrev.iter(), i.power_bitrev.iter()) {
                            q_row[*j] = p_row[*k]
                        }
                    });
                }
            }
            Representation::PowerBasis => {
                let mut power = 0usize;
                let mask = self.ctx.degree - 1;
                for j in 0..self.ctx.degree {
                    izip!(
                        self.ctx.q.iter(),
                        q.coefficients.slice_mut(s![.., power & mask]),
                        self.coefficients.slice(s![.., j])
                    )
                    .for_each(|(qi, qij, pij)| {
                        if power & self.ctx.degree != 0 {
                            *qij = qi.sub(*qij, *pij)
                        } else {
                            *qij = qi.add(*qij, *pij)
                        }
                    });
                    power += i.exponent
                }
            }
        }

        Ok(q)
    }

    /// Returns the context of the underlying polynomial
    #[must_use]
    pub fn ctx(&self) -> &Arc<Context> {
        &self.ctx
    }
}

impl Poly<PowerBasis> {
    /// Borrowed conversion to PowerBasis (clone).
    #[must_use]
    pub fn to_power_basis(&self) -> Poly<PowerBasis> {
        self.clone()
    }

    /// Modulus switch down the polynomial by dividing and rounding each
    /// coefficient by the last modulus in the chain, then drops the last
    /// modulus, as described in Algorithm 2 of <https://eprint.iacr.org/2018/931.pdf>.
    ///
    /// Returns an error if there is no next context.
    pub fn switch_down(&mut self) -> Result<()> {
        if self.ctx.next_context.is_none() {
            return Err(Error::NoMoreContext);
        }

        // Unwrap the next_context.
        let next_context = self.ctx.next_context.as_ref().unwrap();

        let q_len = self.ctx.q.len();
        let q_last = self.ctx.q.last().unwrap();
        let q_last_div_2 = (**q_last) / 2;

        // Add (q_last - 1) / 2 to change from flooring to rounding
        let (mut q_new_polys, mut q_last_poly) =
            self.coefficients.view_mut().split_at(Axis(0), q_len - 1);

        let add: fn(&Modulus, u64, u64) -> u64 = if self.allow_variable_time_computations {
            |qi, a, b| unsafe { qi.add_vt(a, b) }
        } else {
            |qi, a, b| qi.add(a, b)
        };
        let reduce: unsafe fn(&Modulus, u64) -> u64 = if self.allow_variable_time_computations {
            |qi, a| unsafe { qi.reduce_vt(a) }
        } else {
            |qi, a| qi.reduce(a)
        };

        q_last_poly
            .iter_mut()
            .for_each(|coeff| *coeff = add(q_last, *coeff, q_last_div_2));
        izip!(
            q_new_polys.outer_iter_mut(),
            self.ctx.q.iter(),
            self.ctx.inv_last_qi_mod_qj.iter(),
            self.ctx.inv_last_qi_mod_qj_shoup.iter(),
        )
        .for_each(|(coeffs, qi, inv, inv_shoup)| {
            let q_last_div_2_mod_qi = **qi - unsafe { reduce(qi, q_last_div_2) }; // Up to qi.modulus()
            for (coeff, q_last_coeff) in izip!(coeffs, q_last_poly.iter()) {
                // (x mod q_last - q_L/2) mod q_i
                let tmp = qi.lazy_reduce(*q_last_coeff) + q_last_div_2_mod_qi; // Up to 3 * qi.modulus()

                // ((x mod q_i) - (x mod q_last) + (q_L/2 mod q_i)) mod q_i
                // = (x - x mod q_last + q_L/2) mod q_i
                *coeff += 3 * (**qi) - tmp; // Up to 4 * qi.modulus()

                // q_last^{-1} * (x - x mod q_last) mod q_i
                *coeff = qi.mul_shoup(*coeff, *inv, *inv_shoup);
            }
        });

        // Remove the last row, and update the context.
        if !self.allow_variable_time_computations {
            q_last_poly.as_slice_mut().unwrap().zeroize();
        }
        self.coefficients.remove_index(Axis(0), q_len - 1);
        self.ctx = next_context.clone();

        Ok(())
    }

    /// Modulo switch down to a smaller context.
    ///
    /// Returns an error if there is the provided context is not a child of the
    /// current context.
    pub fn switch_down_to(&mut self, context: &Arc<Context>) -> Result<()> {
        let niterations = self.ctx.niterations_to(context)?;
        for _ in 0..niterations {
            self.switch_down()?;
        }
        if &self.ctx != context {
            return Err(Error::ContextNotReachable);
        }
        Ok(())
    }

    /// Multiplies a polynomial in PowerBasis representation by x^(-power).
    pub fn multiply_inverse_power_of_x(&mut self, power: usize) -> Result<()> {
        let period = self.ctx.degree << 1;
        let shift = (period - power % period) % period;
        let mask = self.ctx.degree - 1;
        let mut new_coefficients = Array2::zeros((self.ctx.q.len(), self.ctx.degree));
        izip!(
            new_coefficients.outer_iter_mut(),
            self.coefficients.outer_iter(),
            self.ctx.q.iter()
        )
        .for_each(|(mut new_coeffs, orig_coeffs, qi)| {
            for k in 0..self.ctx.degree {
                let index = shift + k;
                if index & self.ctx.degree == 0 {
                    new_coeffs[index & mask] = orig_coeffs[k];
                } else {
                    new_coeffs[index & mask] = qi.neg(orig_coeffs[k]);
                }
            }
        });
        self.coefficients = new_coefficients;
        Ok(())
    }

    /// Convert into Ntt representation.
    #[must_use]
    pub fn into_ntt(mut self) -> Poly<Ntt> {
        self.ntt_forward();
        Poly::from_parts(self)
    }

    /// Convert into NttShoup representation.
    #[must_use]
    pub fn into_ntt_shoup(mut self) -> Poly<NttShoup> {
        self.ntt_forward();
        self.compute_coefficients_shoup();
        Poly::from_parts(self)
    }
}

impl Poly<Ntt> {
    /// Borrowed conversion to PowerBasis.
    ///
    /// # Panics
    /// Panics if the coefficients are lazy.
    #[must_use]
    pub fn to_power_basis(&self) -> Poly<PowerBasis> {
        self.clone().into_power_basis()
    }

    /// Create a polynomial which can only be multiplied by a polynomial in
    /// NttShoup representation. Other operations and conversions panic or
    /// return an error.
    ///
    /// Passing [`fhe_util::VariableTime`] asserts that the coefficients are
    /// public. Classifying secret coefficients as public may expose them
    /// through timing.
    #[must_use]
    pub fn create_constant_ntt_polynomial_with_lazy_coefficients_and_variable_time(
        power_basis_coefficients: &[u64],
        ctx: &Arc<Context>,
        _variable_time: fhe_util::VariableTime,
    ) -> Poly<Ntt> {
        let mut coefficients = Array2::zeros((ctx.q.len(), ctx.degree));
        izip!(coefficients.outer_iter_mut(), ctx.q.iter(), ctx.ops.iter()).for_each(
            |(mut p, qi, op)| {
                p.as_slice_mut()
                    .unwrap()
                    .clone_from_slice(power_basis_coefficients);
                qi.lazy_reduce_vec(p.as_slice_mut().unwrap());
                unsafe { op.forward_vt_lazy(p.as_mut_ptr()) };
            },
        );
        Poly {
            ctx: ctx.clone(),
            allow_variable_time_computations: true,
            coefficients,
            coefficients_shoup: None,
            has_lazy_coefficients: true,
            _repr: PhantomData,
        }
    }

    /// Convert into PowerBasis representation.
    ///
    /// # Panics
    /// Panics if the coefficients are lazy.
    #[must_use]
    pub fn into_power_basis(mut self) -> Poly<PowerBasis> {
        self.assert_canonical();
        self.ntt_backward();
        Poly::from_parts(self)
    }

    /// Convert into NttShoup representation.
    ///
    /// # Panics
    /// Panics if the coefficients are lazy.
    #[must_use]
    pub fn into_ntt_shoup(mut self) -> Poly<NttShoup> {
        self.assert_canonical();
        self.compute_coefficients_shoup();
        Poly::from_parts(self)
    }
}

impl Poly<NttShoup> {
    /// Borrowed conversion to PowerBasis.
    #[must_use]
    pub fn to_power_basis(&self) -> Poly<PowerBasis> {
        self.clone().into_power_basis()
    }

    /// Convert into Ntt representation.
    #[must_use]
    pub fn into_ntt(mut self) -> Poly<Ntt> {
        self.zeroize_shoup();
        self.coefficients_shoup = None;
        Poly::from_parts(self)
    }

    /// Convert into PowerBasis representation.
    #[must_use]
    pub fn into_power_basis(mut self) -> Poly<PowerBasis> {
        self.zeroize_shoup();
        self.coefficients_shoup = None;
        self.ntt_backward();
        Poly::from_parts(self)
    }
}

impl<R: RepresentationTag> Poly<R> {
    #[must_use]
    fn from_parts<T: RepresentationTag>(mut other: Poly<T>) -> Poly<R> {
        let coefficients_shoup = if R::REPRESENTATION == Representation::NttShoup {
            if other.coefficients_shoup.is_none() {
                other.compute_coefficients_shoup();
            }
            other.coefficients_shoup
        } else {
            if other.coefficients_shoup.is_some() {
                other.zeroize_shoup();
            }
            None
        };
        let Poly {
            ctx,
            has_lazy_coefficients,
            allow_variable_time_computations,
            coefficients,
            coefficients_shoup: _,
            _repr: _,
        } = other;
        Poly {
            ctx,
            has_lazy_coefficients,
            allow_variable_time_computations,
            coefficients,
            coefficients_shoup,
            _repr: PhantomData,
        }
    }
}

impl<R: ScaleRepresentation> Poly<R> {
    /// Modulo switch to another context. The target context needs not to be
    /// related to the current context.
    pub fn switch(&self, switcher: &Switcher) -> Result<Poly<R>> {
        switcher.switch(self)
    }

    /// Scale a polynomial using a scaler.
    ///
    /// # Panics
    /// Panics if the coefficients are lazy.
    pub fn scale(&self, scaler: &Scaler) -> Result<Poly<R>> {
        scaler.scale(self)
    }
}

#[cfg(test)]
mod tests {
    use super::{Context, Ntt, Poly, PowerBasis, Representation, switcher::Switcher};
    use crate::{rq::SubstitutionExponent, zq::Modulus};
    use fhe_util::variance;
    use itertools::Itertools;
    use num_bigint::BigUint;
    use num_traits::{One, Zero};
    use rand::{RngExt, SeedableRng};
    use rand_chacha::ChaCha8Rng;
    use std::{error::Error, sync::Arc};

    // Moduli to be used in tests.
    const MODULI: &[u64; 5] = &[
        1153,
        4611686018326724609,
        4611686018309947393,
        4611686018232352769,
        4611686018171535361,
    ];

    #[test]
    fn direct_sampling_preserves_stream_and_reuses_shoup_storage() -> Result<(), Box<dyn Error>> {
        use super::NttShoup;
        use rand::{Rng as _, SeedableRng};
        use rand_chacha::ChaCha8Rng;
        use sha2::{Digest, Sha256};
        let ctx = Context::new_arc(MODULI, 16)?;
        let seed = [7u8; 32];
        let hashed: [u8; 32] = Sha256::digest(seed).into();
        let mut reference_rng = ChaCha8Rng::from_seed(hashed);
        let expected: Vec<u64> = ctx
            .q
            .iter()
            .flat_map(|qi| qi.random_vec(ctx.degree, &mut reference_rng))
            .collect();
        let mut actual_rng = ChaCha8Rng::from_seed(hashed);
        let mut actual = Poly::<NttShoup>::random(&ctx, &mut actual_rng);
        assert_eq!(actual.coefficients.as_slice().unwrap(), expected);
        assert_eq!(actual_rng.next_u64(), reference_rng.next_u64());
        assert_eq!(actual, Poly::<NttShoup>::random_from_seed(&ctx, seed));
        let pointer = actual.coefficients_shoup.as_ref().unwrap().as_ptr();
        actual.compute_coefficients_shoup();
        assert_eq!(
            pointer,
            actual.coefficients_shoup.as_ref().unwrap().as_ptr()
        );
        for ((row, shoup), qi) in actual
            .coefficients
            .outer_iter()
            .zip(actual.coefficients_shoup.as_ref().unwrap().outer_iter())
            .zip(ctx.q.iter())
        {
            for (value, cached) in row.iter().zip(shoup.iter()) {
                assert_eq!(*cached, qi.shoup(*value));
            }
        }
        Ok(())
    }

    #[test]
    fn poly_zero() -> Result<(), Box<dyn Error>> {
        let reference = &[
            BigUint::zero(),
            BigUint::zero(),
            BigUint::zero(),
            BigUint::zero(),
            BigUint::zero(),
            BigUint::zero(),
            BigUint::zero(),
            BigUint::zero(),
            BigUint::zero(),
            BigUint::zero(),
            BigUint::zero(),
            BigUint::zero(),
            BigUint::zero(),
            BigUint::zero(),
            BigUint::zero(),
            BigUint::zero(),
        ];

        for modulus in MODULI {
            let ctx = Arc::new(Context::new(&[*modulus], 16)?);
            let p = Poly::<PowerBasis>::zero(&ctx);
            let q = Poly::<Ntt>::zero(&ctx);
            assert_eq!(p, q.to_power_basis());
            assert_eq!(Vec::<u64>::try_from(&p).unwrap(), &[0; 16]);
            assert_eq!(Vec::<u64>::try_from(&q).unwrap(), &[0; 16]);
        }

        let ctx = Arc::new(Context::new(MODULI, 16)?);
        let p = Poly::<PowerBasis>::zero(&ctx);
        let q = Poly::<Ntt>::zero(&ctx);
        assert_eq!(p, q.to_power_basis());
        assert_eq!(Vec::<u64>::try_from(&p).unwrap(), [0; 16 * MODULI.len()]);
        assert_eq!(Vec::<u64>::try_from(&q).unwrap(), [0; 16 * MODULI.len()]);
        assert_eq!(Vec::<BigUint>::from(&p), reference);
        assert_eq!(Vec::<BigUint>::from(&q), reference);

        Ok(())
    }

    #[test]
    fn ctx() -> Result<(), Box<dyn Error>> {
        for modulus in MODULI {
            let ctx = Arc::new(Context::new(&[*modulus], 16)?);
            let p = Poly::<PowerBasis>::zero(&ctx);
            assert_eq!(p.ctx(), &ctx);
        }

        let ctx = Arc::new(Context::new(MODULI, 16)?);
        let p = Poly::<PowerBasis>::zero(&ctx);
        assert_eq!(p.ctx(), &ctx);

        Ok(())
    }

    #[test]
    fn random() -> Result<(), Box<dyn Error>> {
        let mut rng = rand::rng();
        for _ in 0..100 {
            let mut seed = <ChaCha8Rng as SeedableRng>::Seed::default();
            rand::rng().fill(&mut seed);

            for modulus in MODULI {
                let ctx = Arc::new(Context::new(&[*modulus], 16)?);
                let p = Poly::<Ntt>::random_from_seed(&ctx, seed);
                let q = Poly::<Ntt>::random_from_seed(&ctx, seed);
                assert_eq!(p, q);
            }

            let ctx = Arc::new(Context::new(MODULI, 16)?);
            let p = Poly::<Ntt>::random_from_seed(&ctx, seed);
            let q = Poly::<Ntt>::random_from_seed(&ctx, seed);
            assert_eq!(p, q);

            rand::rng().fill(&mut seed);
            let p = Poly::<Ntt>::random_from_seed(&ctx, seed);
            assert_ne!(p, q);

            let r = Poly::<Ntt>::random(&ctx, &mut rng);
            assert_ne!(p, r);
            assert_ne!(q, r);
        }
        Ok(())
    }

    #[test]
    fn coefficients() -> Result<(), Box<dyn Error>> {
        let mut rng = rand::rng();
        for _ in 0..50 {
            for modulus in MODULI {
                let ctx = Arc::new(Context::new(&[*modulus], 16)?);
                let p = Poly::<Ntt>::random(&ctx, &mut rng);
                let p_coefficients = Vec::<u64>::try_from(&p).unwrap();
                assert_eq!(p_coefficients, p.coefficients().as_slice().unwrap())
            }

            let ctx = Arc::new(Context::new(MODULI, 16)?);
            let p = Poly::<Ntt>::random(&ctx, &mut rng);
            let p_coefficients = Vec::<u64>::try_from(&p).unwrap();
            assert_eq!(p_coefficients, p.coefficients().as_slice().unwrap())
        }
        Ok(())
    }

    #[test]
    fn modulus() -> Result<(), Box<dyn Error>> {
        for modulus in MODULI {
            let modulus_biguint = BigUint::from(*modulus);
            let ctx = Arc::new(Context::new(&[*modulus], 16)?);
            assert_eq!(ctx.modulus(), &modulus_biguint)
        }

        let mut modulus_biguint = BigUint::one();
        MODULI.iter().for_each(|m| modulus_biguint *= *m);
        let ctx = Arc::new(Context::new(MODULI, 16)?);
        assert_eq!(ctx.modulus(), &modulus_biguint);

        Ok(())
    }

    #[test]
    fn allow_variable_time_computations() -> Result<(), Box<dyn Error>> {
        let mut rng = rand::rng();
        let variable_time = fhe_util::VariableTime::new(fhe_util::PublicData::assert_public());
        for modulus in MODULI {
            let ctx = Arc::new(Context::new(&[*modulus], 16)?);
            let mut p = Poly::<PowerBasis>::random(&ctx, &mut rng);
            assert!(!p.allow_variable_time_computations);

            p.allow_variable_time_computations(variable_time);
            assert!(p.allow_variable_time_computations);

            let q = p.clone();
            assert!(q.allow_variable_time_computations);

            p.disallow_variable_time_computations();
            assert!(!p.allow_variable_time_computations);
        }

        let ctx = Arc::new(Context::new(MODULI, 16)?);
        let mut p = Poly::<PowerBasis>::random(&ctx, &mut rng);
        assert!(!p.allow_variable_time_computations);

        p.allow_variable_time_computations(variable_time);
        assert!(p.allow_variable_time_computations);

        let q = p.clone();
        assert!(q.allow_variable_time_computations);

        // Variable-time permission propagates only when every operand permits
        // it. Mixing public and potentially secret data is constant-time.
        let mut p = Poly::<Ntt>::random(&ctx, &mut rng);
        p.allow_variable_time_computations(variable_time);
        let mut q = Poly::<Ntt>::random(&ctx, &mut rng);

        assert!(!q.allow_variable_time_computations);
        q *= &p;
        assert!(!q.allow_variable_time_computations);

        q.allow_variable_time_computations(variable_time);
        q += &p;
        assert!(q.allow_variable_time_computations);

        q.disallow_variable_time_computations();
        q -= &p;
        assert!(!q.allow_variable_time_computations);

        q = -&p;
        assert!(q.allow_variable_time_computations);

        Ok(())
    }

    #[test]
    fn create_constant_ntt_with_lazy_coefficients_and_variable_time() -> Result<(), Box<dyn Error>>
    {
        let modulus = MODULI[0];
        let ctx = Arc::new(Context::new(&[modulus], 16)?);
        let coeffs: Vec<u64> = (0..ctx.degree)
            .map(|i| (i as u64).wrapping_mul(modulus).wrapping_add(i as u64))
            .collect();

        let poly =
            Poly::<Ntt>::create_constant_ntt_polynomial_with_lazy_coefficients_and_variable_time(
                &coeffs,
                &ctx,
                fhe_util::VariableTime::new(fhe_util::PublicData::assert_public()),
            );

        assert_eq!(poly.representation(), Representation::Ntt);
        assert!(poly.allow_variable_time_computations);
        assert!(poly.has_lazy_coefficients);

        let mut expected = coeffs.clone();
        ctx.q[0].lazy_reduce_vec(&mut expected);
        unsafe { ctx.ops[0].forward_vt_lazy(expected.as_mut_ptr()) };
        assert_eq!(poly.coefficients().as_slice().unwrap(), expected);

        Ok(())
    }

    #[test]
    fn lazy_coefficients_only_support_multiplication() -> Result<(), Box<dyn Error>> {
        let ctx = Arc::new(Context::new(&MODULI[..2], 16)?);
        let lazy =
            Poly::<Ntt>::create_constant_ntt_polynomial_with_lazy_coefficients_and_variable_time(
                &[1; 16],
                &ctx,
                fhe_util::VariableTime::new(fhe_util::PublicData::assert_public()),
            );
        let exponent = SubstitutionExponent::new(&ctx, 3)?;
        let scaler = crate::rq::Scaler::new(&ctx, &ctx, crate::rns::ScalingFactor::one())?;

        type Operation<'a> = (&'a str, Box<dyn Fn() + 'a>);
        let operations: [Operation<'_>; 5] = [
            ("power basis", Box::new(|| drop(lazy.to_power_basis()))),
            ("shoup", Box::new(|| drop(lazy.clone().into_ntt_shoup()))),
            ("substitute", Box::new(|| drop(lazy.substitute(&exponent)))),
            ("scale", Box::new(|| drop(lazy.scale(&scaler)))),
            ("switch down", Box::new(|| drop(lazy.clone().switch_down()))),
        ];
        for (name, operation) in operations {
            let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(operation));
            let panic = result.err();
            let message = panic
                .as_ref()
                .and_then(|panic| panic.downcast_ref::<&str>().copied())
                .unwrap_or_default();
            assert!(
                message.starts_with("lazy coefficients"),
                "{name}: {message}"
            );
        }

        // Multiplication reduces them, and the product is canonical.
        let factor = Poly::<PowerBasis>::random(&ctx, &mut rand::rng()).into_ntt_shoup();
        let mut product = lazy.clone();
        product *= &factor;
        assert!(product.is_canonical());
        let _ = product.into_power_basis();
        Ok(())
    }

    #[test]
    fn small() -> Result<(), Box<dyn Error>> {
        let mut rng = rand::rng();
        for modulus in MODULI {
            let ctx = Arc::new(Context::new(&[*modulus], 16)?);
            let q = Modulus::new(*modulus).unwrap();

            let e = Poly::<PowerBasis>::small(&ctx, 0, &mut rng);
            assert_eq!(
                e.unwrap_err(),
                crate::Error::InvalidVariance {
                    variance: 0,
                    minimum: 1,
                    maximum: 32,
                }
            );
            let e = Poly::<PowerBasis>::small(&ctx, 33, &mut rng);
            assert_eq!(
                e.unwrap_err(),
                crate::Error::InvalidVariance {
                    variance: 33,
                    minimum: 1,
                    maximum: 32,
                }
            );

            for i in 1..=32 {
                let p = Poly::<PowerBasis>::small(&ctx, i, &mut rng)?;
                let coefficients = p.coefficients().to_slice().unwrap();
                let v = q.center_vec(coefficients);

                assert!(v.iter().map(|vi| vi.abs()).max().unwrap() <= 2 * i as i64);
            }
        }

        // Generate a very large polynomial to check the variance (here equal to 8).
        let ctx = Arc::new(Context::new(&[4611686018326724609], 1 << 18)?);
        let q = Modulus::new(4611686018326724609).unwrap();
        let mut rng = rand::rng();
        let p = Poly::<PowerBasis>::small(&ctx, 16, &mut rng)?;
        let coefficients = p.coefficients().to_slice().unwrap();
        let v = q.center_vec(coefficients);
        assert!(v.iter().map(|vi| vi.abs()).max().unwrap() <= 32);
        assert_eq!(variance(&v).round(), 16.0);

        Ok(())
    }

    #[test]
    fn substitute() -> Result<(), Box<dyn Error>> {
        let mut rng = rand::rng();
        for modulus in MODULI {
            let ctx = Arc::new(Context::new(&[*modulus], 16)?);
            let p = Poly::<PowerBasis>::random(&ctx, &mut rng);
            let p_ntt = p.clone().into_ntt();
            let p_ntt_shoup = p.clone().into_ntt_shoup();
            let p_coeffs = Vec::<u64>::try_from(&p).unwrap();

            // Substitution by a multiple of 2 * degree, or even numbers, should fail
            assert!(SubstitutionExponent::new(&ctx, 0).is_err());
            assert!(SubstitutionExponent::new(&ctx, 2).is_err());
            assert!(SubstitutionExponent::new(&ctx, 16).is_err());

            // Substitution by 1 leaves the polynomials unchanged
            assert_eq!(p, p.substitute(&SubstitutionExponent::new(&ctx, 1)?)?);
            assert_eq!(
                p_ntt,
                p_ntt.substitute(&SubstitutionExponent::new(&ctx, 1)?)?
            );
            assert_eq!(
                p_ntt_shoup,
                p_ntt_shoup.substitute(&SubstitutionExponent::new(&ctx, 1)?)?
            );

            // Substitution by 3
            let q = p.substitute(&SubstitutionExponent::new(&ctx, 3)?)?;
            let mut v = vec![0u64; 16];
            for i in 0..16 {
                v[(3 * i) % 16] = if ((3 * i) / 16) & 1 == 1 && p_coeffs[i] > 0 {
                    *modulus - p_coeffs[i]
                } else {
                    p_coeffs[i]
                };
            }
            assert_eq!(&Vec::<u64>::try_from(&q).unwrap(), &v);

            let q_ntt = p_ntt.substitute(&SubstitutionExponent::new(&ctx, 3)?)?;
            let q_as_ntt = q.clone().into_ntt();
            assert_eq!(q_as_ntt, q_ntt);

            let q_ntt_shoup = p_ntt_shoup.substitute(&SubstitutionExponent::new(&ctx, 3)?)?;
            let q_as_ntt_shoup = q.clone().into_ntt_shoup();
            assert_eq!(q_as_ntt_shoup, q_ntt_shoup);

            // 11 = 3^(-1) % 16
            assert_eq!(
                p,
                p.substitute(&SubstitutionExponent::new(&ctx, 3)?)?
                    .substitute(&SubstitutionExponent::new(&ctx, 11)?)?
            );
            assert_eq!(
                p_ntt,
                p_ntt
                    .substitute(&SubstitutionExponent::new(&ctx, 3)?)?
                    .substitute(&SubstitutionExponent::new(&ctx, 11)?)?
            );
            assert_eq!(
                p_ntt_shoup,
                p_ntt_shoup
                    .substitute(&SubstitutionExponent::new(&ctx, 3)?)?
                    .substitute(&SubstitutionExponent::new(&ctx, 11)?)?
            );
        }

        let ctx = Arc::new(Context::new(MODULI, 16)?);
        let p = Poly::<PowerBasis>::random(&ctx, &mut rng);
        let p_ntt = p.clone().into_ntt();
        let p_ntt_shoup = p.clone().into_ntt_shoup();

        assert_eq!(
            p,
            p.substitute(&SubstitutionExponent::new(&ctx, 3)?)?
                .substitute(&SubstitutionExponent::new(&ctx, 11)?)?
        );
        assert_eq!(
            p_ntt,
            p_ntt
                .substitute(&SubstitutionExponent::new(&ctx, 3)?)?
                .substitute(&SubstitutionExponent::new(&ctx, 11)?)?
        );
        assert_eq!(
            p_ntt_shoup,
            p_ntt_shoup
                .substitute(&SubstitutionExponent::new(&ctx, 3)?)?
                .substitute(&SubstitutionExponent::new(&ctx, 11)?)?
        );

        Ok(())
    }

    #[test]
    fn switch_down() -> Result<(), Box<dyn Error>> {
        let mut rng = rand::rng();
        let ntests = 100;
        let ctx = Arc::new(Context::new(MODULI, 16)?);

        for _ in 0..ntests {
            // Otherwise, no error happens and the coefficients evolve as expected.
            let mut p = Poly::<PowerBasis>::random(&ctx, &mut rng);
            let mut reference = Vec::<BigUint>::from(&p);
            let mut current_ctx = ctx.clone();
            assert_eq!(p.ctx, current_ctx);
            while current_ctx.next_context.is_some() {
                let denominator = current_ctx.modulus().clone();
                current_ctx = current_ctx.next_context.as_ref().unwrap().clone();
                let numerator = current_ctx.modulus().clone();
                assert!(p.switch_down().is_ok());
                assert_eq!(p.ctx, current_ctx);
                let p_biguint = Vec::<BigUint>::from(&p);
                assert_eq!(
                    p_biguint,
                    reference
                        .iter()
                        .map(
                            |b| (((b * &numerator) + (&denominator >> 1)) / &denominator)
                                % current_ctx.modulus()
                        )
                        .collect_vec()
                );
                reference.clone_from(&p_biguint);
            }
        }
        Ok(())
    }

    #[test]
    fn switch_down_to() -> Result<(), Box<dyn Error>> {
        let mut rng = rand::rng();
        let ntests = 100;
        let ctx1 = Arc::new(Context::new(MODULI, 16)?);
        let ctx2 = Arc::new(Context::new(&MODULI[..2], 16)?);

        for _ in 0..ntests {
            let mut p = Poly::<PowerBasis>::random(&ctx1, &mut rng);
            let reference = Vec::<BigUint>::from(&p);

            p.switch_down_to(&ctx2)?;

            assert_eq!(p.ctx, ctx2);
            assert_eq!(
                Vec::<BigUint>::from(&p),
                reference
                    .iter()
                    .map(|b| ((b * ctx2.modulus()) + (ctx1.modulus() >> 1)) / ctx1.modulus())
                    .collect_vec()
            );
        }

        Ok(())
    }

    #[test]
    fn switch() -> Result<(), Box<dyn Error>> {
        let mut rng = rand::rng();
        let ntests = 100;
        let ctx1 = Arc::new(Context::new(&MODULI[..2], 16)?);
        let ctx2 = Arc::new(Context::new(&MODULI[3..], 16)?);
        let switcher = Switcher::new(&ctx1, &ctx2)?;
        for _ in 0..ntests {
            let p = Poly::<PowerBasis>::random(&ctx1, &mut rng);
            let reference = Vec::<BigUint>::from(&p);

            let q = p.switch(&switcher)?;

            assert_eq!(q.ctx, ctx2);
            assert_eq!(
                Vec::<BigUint>::from(&q),
                reference
                    .iter()
                    .map(|b| ((b * ctx2.modulus()) + (ctx1.modulus() >> 1)) / ctx1.modulus())
                    .collect_vec()
            );
        }
        Ok(())
    }

    #[test]
    fn mul_x_power() -> Result<(), Box<dyn Error>> {
        let mut rng = rand::rng();
        let ctx = Arc::new(Context::new(MODULI, 16)?);
        let mut p = Poly::<PowerBasis>::random(&ctx, &mut rng);
        let q = p.clone();

        p.multiply_inverse_power_of_x(0)?;
        assert_eq!(p, q);

        p.multiply_inverse_power_of_x(1)?;
        assert_ne!(p, q);

        p.multiply_inverse_power_of_x(2 * ctx.degree - 1)?;
        assert_eq!(p, q);

        p.multiply_inverse_power_of_x(ctx.degree)?;
        assert_eq!(
            Vec::<BigUint>::from(&p)
                .iter()
                .map(|c| ctx.modulus() - c)
                .collect_vec(),
            Vec::<BigUint>::from(&q)
        );

        Ok(())
    }

    #[test]
    fn substitution_rejects_foreign_contexts() -> Result<(), Box<dyn Error>> {
        let ctx = Context::new_arc(&[1153], 16)?;
        let mut rng = rand::rng();
        let pb = Poly::<PowerBasis>::random(&ctx, &mut rng);
        for other in [
            Context::new_arc(&[1153], 8)?,
            Context::new_arc(&[1153], 32)?,
            Context::new_arc(&[2017], 16)?,
        ] {
            let exponent = super::SubstitutionExponent::new(&other, 3)?;
            assert_eq!(
                pb.substitute(&exponent).unwrap_err(),
                crate::Error::PolynomialContextMismatch
            );
            assert_eq!(
                pb.clone().into_ntt().substitute(&exponent).unwrap_err(),
                crate::Error::PolynomialContextMismatch
            );
            assert_eq!(
                pb.clone()
                    .into_ntt_shoup()
                    .substitute(&exponent)
                    .unwrap_err(),
                crate::Error::PolynomialContextMismatch
            );
        }
        let equal = Context::new_arc(&[1153], 16)?;
        let identity = super::SubstitutionExponent::new(&equal, 1)?;
        assert_eq!(pb.substitute(&identity)?, pb);
        Ok(())
    }

    #[test]
    fn inverse_monomial_powers_are_periodic() -> Result<(), Box<dyn Error>> {
        let ctx = Context::new_arc(&[1153], 16)?;
        let original = Poly::<PowerBasis>::random(&ctx, &mut rand::rng());
        for power in [0usize, 16, 32, 33, 65, usize::MAX] {
            let mut actual = original.clone();
            actual.multiply_inverse_power_of_x(power)?;
            let mut expected = original.clone();
            expected.multiply_inverse_power_of_x(power % 32)?;
            assert_eq!(actual, expected);
            actual.multiply_inverse_power_of_x((32 - power % 32) % 32)?;
            assert_eq!(actual, original);
        }
        Ok(())
    }
}
