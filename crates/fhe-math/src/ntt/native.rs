// Verus checks every index in the transform loops.
#![expect(
    clippy::indexing_slicing,
    reason = "performance or example code relies on validated indices"
)]

#[cfg(verus_keep_ghost)]
use super::predicates::{ntt_supported, primitive_root};
use crate::zq::Modulus;
#[cfg(verus_keep_ghost)]
use crate::zq::verified::valid_shoup;
#[cfg(verus_keep_ghost)]
use algebra::evaluations;
#[cfg(verus_keep_ghost)]
use construction::twiddle_table;
#[cfg(verus_keep_ghost)]
use transform::below;

use vstd::prelude::*;

#[cfg(verus_keep_ghost)]
mod algebra;
mod butterflies;
mod construction;
mod transform;

verus! {

/// Number-Theoretic Transform operator.
#[derive(Debug, PartialEq, Eq)]
pub struct NttOperator {
    p: Modulus,
    p_twice: u64,
    size: usize,
    omegas: Vec<u64>,
    omegas_shoup: Vec<u64>,
    zetas_inv: Vec<u64>,
    zetas_inv_shoup: Vec<u64>,
    size_inv: u64,
    size_inv_shoup: u64,
}

impl Clone for NttOperator {
    fn clone(&self) -> (r: Self)
        ensures
            r.spec_modulus() == self.spec_modulus(),
            r.spec_size() == self.spec_size(),
            r.root() == self.root(),
    {
        proof {
            use_type_invariant(self);
        }
        Self {
            p: self.p.clone(),
            p_twice: self.p_twice,
            size: self.size,
            omegas: self.omegas.clone(),
            omegas_shoup: self.omegas_shoup.clone(),
            zetas_inv: self.zetas_inv.clone(),
            zetas_inv_shoup: self.zetas_inv_shoup.clone(),
            size_inv: self.size_inv,
            size_inv_shoup: self.size_inv_shoup,
        }
    }
}

impl NttOperator {
    /// The modulus of the transform, for specifications.
    pub closed spec fn spec_modulus(&self) -> u64 {
        self.p.value()
    }

    /// The number of coefficients of the transform, for specifications.
    pub closed spec fn spec_size(&self) -> usize {
        self.size
    }

    /// The primitive 2n-th root of unity generating the forward twiddles.
    pub closed spec fn root(&self) -> int {
        self.omegas@[self.size as int / 2] as int
    }

    /// The inverse of the root, generating the inverse twiddles.
    pub closed spec fn root_inv(&self) -> int {
        self.zetas_inv@[0] as int
    }

    /// Everything the constructor establishes about an operator. As a type
    /// invariant, it holds for every operator that verified code can obtain.
    ///
    /// With psi = `root()` and n = `spec_size()`, entry i of the forward table
    /// is psi^bit_reverse(i) and entry i of the inverse table is
    /// psi^-(bit_reverse(i) + 1), reversing the log2(n) low bits of i. Each
    /// entry is canonical and paired with its exact Shoup word.
    #[verifier::type_invariant]
    pub closed spec fn valid(&self) -> bool {
        let p = self.p.value();
        let n = self.size as nat;
        &&& ntt_supported(p, self.size)
        &&& self.p_twice == 2 * p
        &&& self.omegas@.len() == n
        &&& self.zetas_inv@.len() == n
        &&& primitive_root(self.root(), 2 * n, p as int)
        &&& (self.root() * self.root_inv()) % (p as int) == 1
        &&& twiddle_table(self.omegas@, self.omegas_shoup@, self.root(), 0, p)
        &&& twiddle_table(self.zetas_inv@, self.zetas_inv_shoup@, self.root_inv(), 1, p)
        &&& (n * self.size_inv) % (p as int) == 1
        &&& valid_shoup(self.size_inv, p, self.size_inv_shoup)
    }

    /// Number of coefficients transformed by this operator.
    #[must_use]
    #[cfg(not(feature = "tfhe-ntt"))]
    pub const fn size(&self) -> (r: usize)
        ensures r == self.spec_size(),
    {
        self.size
    }

    /// Prime modulus of the transform.
    #[must_use]
    #[cfg(not(feature = "tfhe-ntt"))]
    pub const fn modulus(&self) -> (r: u64)
        ensures r == self.spec_modulus(),
    {
        self.p.as_u64()
    }

    /// Compute the forward NTT in place.
    /// Aborts if a is not of the size handled by the operator.
    pub fn forward(&self, a: &mut [u64])
        requires
            old(a)@.len() == self.spec_size(),
            below(old(a)@, 4 * self.spec_modulus()),
        ensures
            below(final(a)@, self.spec_modulus() as int),
            evaluations(old(a)@, final(a)@, self.root(), self.spec_modulus() as int),
    {
        assert!(a.len() == self.size, "NTT input length mismatch");
        self.forward_loops::<false, true>(a);
    }

    /// Compute the backward NTT in place.
    /// Aborts if a is not of the size handled by the operator.
    pub fn backward(&self, a: &mut [u64])
        requires
            old(a)@.len() == self.spec_size(),
            below(old(a)@, 2 * self.spec_modulus()),
        ensures
            below(final(a)@, self.spec_modulus() as int),
            evaluations(final(a)@, old(a)@, self.root(), self.spec_modulus() as int),
    {
        assert!(a.len() == self.size, "NTT input length mismatch");
        self.backward_loops::<false>(a);
    }
}

}

// Trusted boundary: the callers' pointers become the slices that the verified
// loops transform.
impl NttOperator {
    /// Compute the forward NTT in place in variable time in a lazily fashion.
    /// This means that the output coefficients may be up to 4 times the
    /// modulus.
    ///
    /// # Safety
    /// This function assumes that a_ptr points to at least `size` elements.
    /// This function is not constant time and its timing may reveal information
    /// about the value being reduced.
    pub(crate) unsafe fn forward_vt_lazy(&self, a_ptr: *mut u64) {
        // SAFETY: the caller guarantees `size` elements.
        let a = unsafe { std::slice::from_raw_parts_mut(a_ptr, self.size) };
        self.forward_loops::<true, false>(a);
    }

    /// Compute the forward NTT in place in variable time.
    ///
    /// # Safety
    /// This function assumes that a_ptr points to at least `size` elements.
    /// This function is not constant time and its timing may reveal information
    /// about the value being reduced.
    pub unsafe fn forward_vt(&self, a_ptr: *mut u64) {
        // SAFETY: the caller guarantees `size` elements.
        let a = unsafe { std::slice::from_raw_parts_mut(a_ptr, self.size) };
        self.forward_loops::<true, true>(a);
    }

    /// Compute the backward NTT in place in variable time.
    ///
    /// # Safety
    /// This function assumes that a_ptr points to at least `size` elements.
    /// This function is not constant time and its timing may reveal information
    /// about the value being reduced.
    pub unsafe fn backward_vt(&self, a_ptr: *mut u64) {
        // SAFETY: the caller guarantees `size` elements.
        let a = unsafe { std::slice::from_raw_parts_mut(a_ptr, self.size) };
        self.backward_loops::<true>(a);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{RngExt, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    // Butterfly arithmetic needs no roots of unity or prime modulus. Empty
    // transform tables let these tests cover every supported modulus shape.
    fn butterfly_operator(p: u64) -> NttOperator {
        NttOperator {
            p: Modulus::new(p).unwrap(),
            p_twice: 2 * p,
            size: 0,
            omegas: Vec::new(),
            omegas_shoup: Vec::new(),
            zetas_inv: Vec::new(),
            zetas_inv_shoup: Vec::new(),
            size_inv: 0,
            size_inv_shoup: 0,
        }
    }

    fn check_butterfly(op: &NttOperator, a: u64, b: u64, w: u64, inverse: bool) {
        let p = op.p.as_u64();
        let shoup = (((w as u128) << 64) / p as u128) as u64;
        let (mut x, mut y) = (a, b);
        let (mut x_vt, mut y_vt) = (a, b);
        let (expected_x, expected_y, bound) = if inverse {
            op.inv_butterfly(&mut x, &mut y, w, shoup);
            unsafe { op.inv_butterfly_vt(&mut x_vt, &mut y_vt, w, shoup) };
            (
                a as i128 + b as i128,
                (a as i128 - b as i128) * w as i128,
                2 * p,
            )
        } else {
            op.butterfly(&mut x, &mut y, w, shoup);
            unsafe { op.butterfly_vt(&mut x_vt, &mut y_vt, w, shoup) };
            (
                a as i128 + b as i128 * w as i128,
                a as i128 - b as i128 * w as i128,
                4 * p,
            )
        };
        assert!(x < bound && y < bound);
        assert_eq!(x % p, expected_x.rem_euclid(p as i128) as u64);
        assert_eq!(y % p, expected_y.rem_euclid(p as i128) as u64);
        assert_eq!((x, y), (x_vt, y_vt));
    }

    #[test]
    fn butterflies_exhaust_small_moduli() {
        for p in 2..=13 {
            let op = butterfly_operator(p);
            for a in 0..4 * p {
                for b in 0..4 * p {
                    for w in 0..p {
                        check_butterfly(&op, a, b, w, false);
                        if a < 2 * p && b < 2 * p {
                            check_butterfly(&op, a, b, w, true);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn butterflies_cover_lazy_boundaries_and_full_width_moduli() {
        let limit = crate::zq::verified::MODULUS_LIMIT;
        for p in [2, 3, 4, 17, 1 << 31, (1 << 61) + 1, limit - 2, limit - 1] {
            let op = butterfly_operator(p);
            let operands = [
                0,
                1,
                p - 1,
                p,
                p + 1,
                2 * p - 1,
                2 * p,
                2 * p + 1,
                3 * p - 1,
                3 * p,
                3 * p + 1,
                4 * p - 1,
            ];
            for a in operands {
                for b in operands {
                    for w in [0, 1, p / 2, p - 1] {
                        check_butterfly(&op, a, b, w, false);
                        if a < 2 * p && b < 2 * p {
                            check_butterfly(&op, a, b, w, true);
                        }
                    }
                }
            }
        }

        let mut rng = ChaCha8Rng::seed_from_u64(0);
        for _ in 0..1000 {
            let p = rng.random_range(2..limit);
            let op = butterfly_operator(p);
            let w = rng.random_range(0..p);
            for inverse in [false, true] {
                let bound = if inverse { 2 * p } else { 4 * p };
                let a = rng.random_range(0..bound);
                let b = rng.random_range(0..bound);
                check_butterfly(&op, a, b, w, inverse);
            }
        }
    }

    #[test]
    #[cfg(debug_assertions)]
    fn butterflies_reject_invalid_operands_and_shoup_words() {
        type Butterfly = unsafe fn(&NttOperator, &mut u64, &mut u64, u64, u64);
        let p = 17;
        let op = butterfly_operator(p);
        for (butterfly, bound) in [
            (NttOperator::butterfly as Butterfly, 4 * p),
            (NttOperator::butterfly_vt as Butterfly, 4 * p),
            (NttOperator::inv_butterfly as Butterfly, 2 * p),
            (NttOperator::inv_butterfly_vt as Butterfly, 2 * p),
        ] {
            for (a, b, w, shoup) in [
                (bound, 0, 0, 0),
                (0, bound, 0, 0),
                (0, 0, p, 0),
                (0, 0, 1, 0),
            ] {
                assert!(
                    std::panic::catch_unwind(|| {
                        let (mut x, mut y) = (a, b);
                        unsafe { butterfly(&op, &mut x, &mut y, w, shoup) };
                    })
                    .is_err()
                );
            }
        }
    }

    #[test]
    fn reduce3_covers_small_inputs_and_boundaries() {
        for p in [17, 97, 65537, 2013265921, 4611686018326724609] {
            let op = NttOperator::new(&Modulus::new(p).unwrap(), 8).unwrap();
            let mut inputs = vec![
                0,
                1,
                p - 1,
                p,
                p + 1,
                2 * p - 1,
                2 * p,
                2 * p + 1,
                3 * p - 1,
                3 * p,
                3 * p + 1,
                4 * p - 1,
            ];
            if p < 100 {
                inputs.extend(0..4 * p);
            }
            for a in inputs {
                assert_eq!(op.reduce3(a), a % p);
                assert_eq!(unsafe { op.reduce3_vt(a) }, a % p);
            }
            #[cfg(debug_assertions)]
            {
                assert!(std::panic::catch_unwind(|| op.reduce3(4 * p)).is_err());
                assert!(std::panic::catch_unwind(|| unsafe { op.reduce3_vt(4 * p) }).is_err());
            }
        }
    }

    // Test the native implementation even when the TFHE backend is enabled.
    #[test]
    fn final_pass_ranges_and_round_trips() {
        let mut rng = ChaCha8Rng::seed_from_u64(10);
        for n in [8, 16, 32, 128, 1024, 8192, 16384] {
            for modulus in [65537, 2013265921, 4611686018326724609] {
                let p = Modulus::new(modulus).unwrap();
                let op = NttOperator::new(&p, n).unwrap();
                let boundaries = [
                    0,
                    1,
                    modulus - 1,
                    modulus,
                    2 * modulus - 1,
                    2 * modulus,
                    4 * modulus - 1,
                ];
                let inputs = [
                    vec![0; n],
                    vec![modulus - 1; n],
                    vec![4 * modulus - 1; n],
                    (0..n).map(|i| boundaries[i % boundaries.len()]).collect(),
                    p.random_vec(n, &mut rng),
                ];
                for input in inputs {
                    let canonical: Vec<_> = input.iter().map(|x| x % modulus).collect();
                    let mut expected = canonical.clone();
                    op.forward(&mut expected);
                    let mut ct = input.clone();
                    let mut vt = input.clone();
                    let mut lazy = input;
                    op.forward(&mut ct);
                    unsafe {
                        op.forward_vt(vt.as_mut_ptr());
                        op.forward_vt_lazy(lazy.as_mut_ptr());
                    }
                    assert_eq!(ct, expected);
                    assert_eq!(vt, expected);
                    assert!(vt.iter().all(|&x| x < modulus));
                    assert!(lazy.iter().all(|&x| x < 4 * modulus));
                    assert!(lazy.iter().zip(&expected).all(|(&x, &y)| x % modulus == y));
                    // Inverse inputs can be lazy in [0, 2p), but not [0, 4p).
                    for x in &mut vt {
                        *x += modulus;
                    }
                    op.backward(&mut ct);
                    unsafe {
                        op.backward_vt(vt.as_mut_ptr());
                    }
                    assert_eq!(ct, canonical);
                    assert_eq!(vt, canonical);
                }
                let mut inverse = vec![2 * modulus - 1; n];
                let mut inverse_vt = inverse.clone();
                op.backward(&mut inverse);
                unsafe {
                    op.backward_vt(inverse_vt.as_mut_ptr());
                }
                assert_eq!(inverse, inverse_vt);
                assert!(inverse.iter().all(|&x| x < modulus));
                op.forward(&mut inverse);
                assert_eq!(inverse, vec![modulus - 1; n]);
            }
        }
    }

    #[test]
    fn final_pass_matches_reference_ring_product() {
        let mut rng = ChaCha8Rng::seed_from_u64(11);
        for n in [8, 32, 128, 1024, 8192] {
            for modulus in [65537, 2013265921, 4611686018326724609] {
                let p = Modulus::new(modulus).unwrap();
                let op = NttOperator::new(&p, n).unwrap();
                let a = p.random_vec(n, &mut rng);
                let mut b = p.random_vec(n, &mut rng);
                // Dense schoolbook products at small sizes, sparse at large
                // sizes to check wraparound without quadratic test cost.
                if n > 128 {
                    b.fill(0);
                    b[0] = modulus - 1;
                    b[n / 2] = modulus - 1;
                    b[n - 1] = modulus - 1;
                }
                let mut expected = vec![0u64; n];
                for (j, &y) in b.iter().enumerate().filter(|(_, y)| **y != 0) {
                    for (i, &x) in a.iter().enumerate() {
                        let product = (u128::from(x) * u128::from(y)) % u128::from(modulus);
                        let k = (i + j) % n;
                        let term = if i + j >= n {
                            u128::from(modulus) - product
                        } else {
                            product
                        };
                        expected[k] =
                            ((u128::from(expected[k]) + term) % u128::from(modulus)) as u64;
                    }
                }
                for variable_time in [false, true] {
                    let mut lhs = a.clone();
                    let mut rhs = b.clone();
                    if variable_time {
                        unsafe {
                            op.forward_vt(lhs.as_mut_ptr());
                            op.forward_vt(rhs.as_mut_ptr());
                        }
                    } else {
                        op.forward(&mut lhs);
                        op.forward(&mut rhs);
                    }
                    for (x, y) in lhs.iter_mut().zip(rhs) {
                        *x = p.mul(*x, y);
                    }
                    if variable_time {
                        unsafe {
                            op.backward_vt(lhs.as_mut_ptr());
                        }
                    } else {
                        op.backward(&mut lhs);
                    }
                    assert_eq!(lhs, expected, "degree={n}, modulus={modulus}");
                }
            }
        }
    }
}
