//! The integer kernel of the RNS scaler, verified for the precomputed constants
//! described by its preconditions. `accuracy.rs` relates its result to exact
//! rational scaling.

#![cfg_attr(verus_keep_ghost, allow(unused_imports))]

use super::wide::Wide;
use crate::zq::Modulus;
use crate::zq::verified::const_time_cond_select;
#[cfg(verus_keep_ghost)]
use crate::zq::verified::valid_shoup;
use ndarray::ArrayView1;
#[cfg(verus_keep_ghost)]
use vstd::arithmetic::div_mod::{
    lemma_add_mod_noop, lemma_div_denominator, lemma_div_plus_one, lemma_fundamental_div_mod,
    lemma_fundamental_div_mod_converse, lemma_mod_multiples_vanish, lemma_mul_mod_noop_left,
    lemma_sub_mod_noop,
};
#[cfg(verus_keep_ghost)]
use vstd::arithmetic::power2::{lemma_pow2_adds, lemma_pow2_pos, lemma2_to64, pow2};
use vstd::prelude::*;

verus! {

/// Largest supported number of source moduli. It keeps every
/// intermediate value far from overflowing its machine type.
pub(super) const MAX_MODULI: usize = 0xffff_ffff;

/// Read access to the residues of one integer, stored with any stride.
pub(super) trait Residues {
    spec fn view(&self) -> Seq<u64>;

    /// The residue at index `i`.
    ///
    /// # Safety
    /// `i` must be in bounds, which Verus checks at every verified call.
    unsafe fn at(&self, i: usize) -> (r: u64)
        requires i < self.view().len(),
        ensures r == self.view()[i as int];
}

/// Trusted boundary: indexing of an `ndarray` view.
#[verifier::external]
impl Residues for ArrayView1<'_, u64> {
    // Required by Cargo's ghost-enabled Rust check; Verus uses the contracts.
    spec fn view(&self) -> Seq<u64> { arbitrary() }

    #[inline(always)]
    unsafe fn at(&self, i: usize) -> u64 { unsafe { *self.uget(i) } }
}

/// A signed multiple of 2^-127, with absolute value at most one half.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Fraction {
    pub magnitude: u128,
    pub negative: bool,
}

impl Fraction {
    pub(super) open spec fn signed(self) -> int {
        if self.negative { -(self.magnitude as int) } else { self.magnitude as int }
    }

    pub(super) open spec fn valid(self) -> bool {
        self.magnitude <= 0x4000_0000_0000_0000_0000_0000_0000_0000
    }
}

/// The nonzero fractional part attached to the residue at `index`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct RoundingTerm {
    pub index: usize,
    pub theta: Fraction,
}

/// The integer correction `w`, as a sign and a magnitude.
#[derive(Clone, Copy)]
pub(super) struct Correction {
    pub magnitude: u128,
    pub negative: bool,
}

impl Correction {
    pub(super) const ZERO: Correction = Correction { magnitude: 0, negative: false };

    pub(super) open spec fn signed(self) -> int {
        if self.negative { -(self.magnitude as int) } else { self.magnitude as int }
    }
}

/// The inner product of the first n residues with integer coefficients.
pub(super) open spec fn dot(rests: Seq<u64>, c: Seq<int>, n: nat) -> int
    decreases n,
{
    if n == 0 { 0 } else { dot(rests, c, (n - 1) as nat) + rests[n - 1] * c[n - 1] }
}

pub(super) open spec fn wide_ints(s: Seq<u128>) -> Seq<int> {
    Seq::new(s.len(), |i: int| s[i] as int)
}

pub(super) open spec fn ints(s: Seq<u64>) -> Seq<int> {
    Seq::new(s.len(), |i: int| s[i] as int)
}

/// The sum of the first n rounding terms, in units of 2^-127.
pub(super) open spec fn term_sum(rests: Seq<u64>, terms: Seq<RoundingTerm>, n: nat) -> int
    decreases n,
{
    if n == 0 {
        0
    } else {
        term_sum(rests, terms, (n - 1) as nat)
            + rests[terms[n - 1].index as int] * terms[n - 1].theta.signed()
    }
}

/// Rounding x / 2^k to the nearest integer, with ties toward plus infinity.
pub(super) open spec fn round_shift(x: int, k: nat) -> int {
    (x + pow2((k - 1) as nat)) / (pow2(k) as int)
}

/// The kernel computes round_shift by a shift that keeps one extra bit.
proof fn round_from_floor(x: int, k: nat)
    requires 0 <= x, k >= 1,
    ensures (x / (pow2((k - 1) as nat) as int) + 1) / 2 == round_shift(x, k),
{
    let h = pow2((k - 1) as nat) as int;
    lemma_pow2_pos((k - 1) as nat);
    lemma_pow2_adds((k - 1) as nat, 1);
    lemma2_to64();
    lemma_div_plus_one(x, h);
    lemma_div_denominator(x + h, h, 2);
}

/// Rounding -m - 1 is the opposite of rounding m, including at ties.
proof fn round_complement(m: int, k: nat)
    requires 0 <= m, k >= 1,
    ensures round_shift(-m - 1, k) == -round_shift(m, k),
{
    let h = pow2((k - 1) as nat) as int;
    let d = pow2(k) as int;
    lemma_pow2_pos((k - 1) as nat);
    lemma_pow2_adds((k - 1) as nat, 1);
    lemma2_to64();
    lemma_fundamental_div_mod(m + h, d);
    let (q, r) = ((m + h) / d, (m + h) % d);
    assert(d * q == -((-q) * d)) by (nonlinear_arith);
    lemma_fundamental_div_mod_converse(-m - 1 + h, d, -q, d - 1 - r);
}

proof fn half_up(x: u128)
    ensures (x >> 1) + (x & 1) == (x + 1) / 2,
{
    assert((x >> 1) == x / 2) by (bit_vector);
    assert((x & 1) == x % 2) by (bit_vector);
}

proof fn powers()
    ensures
        pow2(126) == 0x4000_0000_0000_0000_0000_0000_0000_0000,
        pow2(127) == 0x8000_0000_0000_0000_0000_0000_0000_0000,
{
    lemma2_to64();
    vstd::arithmetic::power2::lemma2_to64_rest();
    lemma_pow2_adds(63, 63);
    lemma_pow2_adds(63, 64);
}

/// The number of multiples of the source product to remove:
/// v = round(sum_i rests_i * theta_i / 2^shift).
#[inline(always)]
pub(super) fn garner_quotient<R: Residues>(rests: &R, theta: &[u128], shift: u32) -> (v: u128)
    requires
        rests.view().len() == theta@.len() <= MAX_MODULI,
        2 <= shift <= 127,
        forall|i: int| 0 <= i < theta@.len() ==> #[trigger] theta@[i] <= pow2(shift as nat),
    ensures
        v == round_shift(dot(rests.view(), wide_ints(theta@), theta@.len()), shift as nat),
        v <= 0x1_0000_0000_0000_0000_0000_0000,
{
    let ghost r = rests.view();
    let ghost c = wide_ints(theta@);
    let ghost p = pow2(shift as nat) as int;
    let ghost b = 0x1_0000_0000_0000_0000 * p;
    let ghost h = pow2((shift - 1) as nat) as int;
    proof {
        powers();
        lemma_pow2_pos((shift - 1) as nat);
        lemma_pow2_adds((shift - 1) as nat, 1);
        lemma2_to64();
        if shift < 127 {
            vstd::arithmetic::power2::lemma_pow2_strictly_increases(shift as nat, 127);
        }
    }
    let mut sum = Wide::ZERO;
    let mut i = 0;
    while i < theta.len()
        invariant
            r == rests.view(),
            c == wide_ints(theta@),
            r.len() == theta@.len() <= MAX_MODULI,
            0 < p <= 0x8000_0000_0000_0000_0000_0000_0000_0000,
            b == 0x1_0000_0000_0000_0000 * p,
            p == pow2(shift as nat),
            forall|j: int| 0 <= j < theta@.len() ==> #[trigger] theta@[j] <= pow2(shift as nat),
            0 <= i <= theta@.len(),
            sum.val() == dot(r, c, i as nat),
            0 <= sum.val() <= i * b,
        decreases theta.len() - i,
    {
        let term = Wide::mul(unsafe { rests.at(i) } as u128, theta[i]);
        proof {
            let (x, t) = (r[i as int] as int, theta@[i as int] as int);
            assert(0 <= x * t <= b) by (nonlinear_arith)
                requires 0 <= x < 0x1_0000_0000_0000_0000, 0 <= t <= p,
                    b == 0x1_0000_0000_0000_0000 * p;
            assert((i + 1) * b == i * b + b) by (nonlinear_arith);
            assert((i + 1) * b <= 0x1_0000_0000 * b) by (nonlinear_arith)
                requires i + 1 <= 0x1_0000_0000, 0 <= b;
        }
        sum = sum.wrapping_add(term);
        i += 1;
    }
    proof {
        assert(i * b <= 0x1_0000_0000 * b) by (nonlinear_arith)
            requires i <= 0x1_0000_0000, 0 <= b;
        // The quotient by 2^(shift - 1) is at most 2^97.
        let top = 0x2_0000_0000_0000_0000_0000_0000int;
        assert(sum.val() <= top * h);
        lemma_fundamental_div_mod(sum.val(), h);
        assert(sum.val() / h <= top) by (nonlinear_arith)
            requires
                sum.val() == h * (sum.val() / h) + sum.val() % h,
                0 <= sum.val() % h, sum.val() <= top * h, 0 < h;
        round_from_floor(sum.val(), shift as nat);
    }
    let twice = sum.shr_low(shift - 1);
    proof { half_up(twice); }
    (twice >> 1) + (twice & 1)
}

/// The rounded sum of the fractional parts:
/// w = round((sum_i rests_i * theta_i - v * theta_gamma) / 2^127).
///
/// Neither branches nor memory accesses depend on the residues.
#[inline(always)]
pub(super) fn rounding_correction<R: Residues>(
    rests: &R, terms: &[RoundingTerm], gamma: Fraction, v: u128,
) -> (w: Correction)
    requires
        terms@.len() <= MAX_MODULI,
        gamma.valid(),
        v <= 0x1_0000_0000_0000_0000_0000_0000,
        forall|k: int| 0 <= k < terms@.len() ==>
            (#[trigger] terms@[k]).index < rests.view().len() && terms@[k].theta.valid(),
    ensures
        w.signed() == round_shift(
            term_sum(rests.view(), terms@, terms@.len()) - v * gamma.signed(), 127),
{
    let ghost r = rests.view();
    let ghost mut s = 0int;
    // 2^64 * 2^126, the largest magnitude of one term.
    let ghost b = 0x1_0000_0000_0000_0000 * 0x4000_0000_0000_0000_0000_0000_0000_0000int;
    let mut sum = Wide::ZERO;
    let mut k = 0;
    while k < terms.len()
        invariant
            r == rests.view(),
            b == 0x1_0000_0000_0000_0000 * 0x4000_0000_0000_0000_0000_0000_0000_0000int,
            terms@.len() <= MAX_MODULI,
            forall|j: int| 0 <= j < terms@.len() ==>
                (#[trigger] terms@[j]).index < r.len() && terms@[j].theta.valid(),
            0 <= k <= terms@.len(),
            s == term_sum(r, terms@, k as nat),
            sum.signed() == s,
            -(k * b) <= s <= k * b,
        decreases terms.len() - k,
    {
        let term = &terms[k];
        let product = Wide::mul(unsafe { rests.at(term.index) } as u128, term.theta.magnitude);
        proof {
            let (x, t) = (r[term.index as int] as int, term.theta.magnitude as int);
            assert(terms@[k as int].theta.valid());
            assert(0 <= x * t <= b) by (nonlinear_arith)
                requires 0 <= x < 0x1_0000_0000_0000_0000,
                    0 <= t <= 0x4000_0000_0000_0000_0000_0000_0000_0000int,
                    b == 0x1_0000_0000_0000_0000 * 0x4000_0000_0000_0000_0000_0000_0000_0000int;
            assert(x * (-t) == -(x * t)) by (nonlinear_arith);
            assert((k + 1) * b == k * b + b) by (nonlinear_arith);
            assert((k + 1) * b <= 0x1_0000_0000 * b) by (nonlinear_arith)
                requires k + 1 <= 0x1_0000_0000, 0 <= b;
            s = s + x * term.theta.signed();
        }
        // The sign is a public constant.
        sum = if term.theta.negative { sum.wrapping_sub(product) } else { sum.wrapping_add(product) };
        k += 1;
    }
    proof {
        assert(k * b <= 0x1_0000_0000 * b) by (nonlinear_arith)
            requires k <= 0x1_0000_0000, 0 <= b;
    }
    // This correction vanishes for BFV's t/Q scaling from Q*P, since t*P is
    // integral.
    if gamma.magnitude != 0 {
        let product = Wide::mul(v, gamma.magnitude);
        proof {
            let (x, t) = (v as int, gamma.magnitude as int);
            let c = 0x1_0000_0000_0000_0000_0000_0000 * 0x4000_0000_0000_0000_0000_0000_0000_0000int;
            assert(0 <= x * t <= c) by (nonlinear_arith)
                requires 0 <= x <= 0x1_0000_0000_0000_0000_0000_0000,
                    0 <= t <= 0x4000_0000_0000_0000_0000_0000_0000_0000int,
                    c == 0x1_0000_0000_0000_0000_0000_0000
                        * 0x4000_0000_0000_0000_0000_0000_0000_0000int;
            assert(x * (-t) == -(x * t)) by (nonlinear_arith);
            s = s - x * gamma.signed();
        }
        sum = if gamma.negative { sum.wrapping_add(product) } else { sum.wrapping_sub(product) };
    } else {
        proof { assert(v * gamma.signed() == 0) by (nonlinear_arith) requires gamma.signed() == 0; }
    }

    let negative = sum.is_negative();
    // Both candidates are computed, and the unused one discarded, without
    // branching on the secret-dependent sign.
    let positive_twice = sum.shr_low(126);
    let opposite = sum.not();
    let negative_twice = opposite.shr_low(126);
    proof {
        powers();
        half_up(positive_twice);
        half_up(negative_twice);
        if s >= 0 {
            round_from_floor(s, 127);
        } else {
            assert(opposite.val() == -s - 1);
            round_from_floor(-s - 1, 127);
            round_complement(-s - 1, 127);
        }
    }
    let positive = (positive_twice >> 1) + (positive_twice & 1);
    let opposite = (negative_twice >> 1) + (negative_twice & 1);
    Correction { magnitude: select(opposite, positive, negative), negative }
}

/// `on_true` when `cond` is true and `on_false` otherwise, without a branch.
#[inline(always)]
fn select(on_true: u128, on_false: u128, cond: bool) -> (r: u128)
    ensures r == if cond { on_true } else { on_false },
{
    let mask = 0u128.wrapping_sub(cond as u128);
    let r = on_false ^ ((on_false ^ on_true) & mask);
    proof {
        assert(cond ==> on_false ^ ((on_false ^ on_true) & u128::MAX) == on_true) by (bit_vector);
        assert(on_false ^ ((on_false ^ on_true) & 0) == on_false) by (bit_vector);
    }
    r
}

/// The residue modulo q of sum_i rests_i * omega_i - v * gamma + w.
#[inline(always)]
#[expect(clippy::too_many_arguments, reason = "one destination row of the precomputed constants")]
pub(super) fn scaled_residue<R: Residues, const IDENTITY: bool>(
    q: &Modulus,
    rests: &R,
    omega: &[u64],
    omega_shoup: &[u64],
    gamma: u64,
    gamma_shoup: u64,
    v: u128,
    w: Correction,
) -> (r: u64)
    requires
        rests.view().len() == omega@.len() == omega_shoup@.len(),
        omega@.len() <= MAX_MODULI,
        valid_shoup(gamma, q.value(), gamma_shoup),
        forall|i: int| 0 <= i < omega@.len() ==>
            valid_shoup(#[trigger] omega@[i], q.value(), omega_shoup@[i]),
        IDENTITY ==> w.signed() == 0,
    ensures
        r < q.value(),
        r as int == (dot(rests.view(), ints(omega@), omega@.len()) - v * gamma + w.signed())
            % (q.value() as int),
{
    let ghost m = q.value() as int;
    let ghost x = rests.view();
    let ghost c = ints(omega@);
    let twice = 2 * q.as_u64();
    let v_gamma = q.lazy_mul_shoup(q.reduce_u128(v), gamma, gamma_shoup);
    let mut y = (twice - v_gamma) as u128;
    let ghost mut exact = -(v * gamma);
    proof {
        lemma_mul_mod_noop_left(v as int, gamma as int, m);
        opposite_residue(v_gamma as int, v * gamma, m);
    }

    if !IDENTITY {
        let magnitude = q.lazy_reduce_u128(w.magnitude);
        let signed = const_time_cond_select(twice - magnitude, magnitude, w.negative);
        proof {
            opposite_residue(magnitude as int, w.magnitude as int, m);
            add_residues(y as int, exact, signed as int, w.signed(), m);
            exact = exact + w.signed();
        }
        y += signed as u128;
    }

    let mut i = 0;
    while i < omega.len() && i < omega_shoup.len()
        invariant
            m == q.value(),
            2 <= m < 0x4000_0000_0000_0000,
            x == rests.view(),
            c == ints(omega@),
            x.len() == omega@.len() == omega_shoup@.len(),
            omega@.len() <= MAX_MODULI,
            forall|j: int| 0 <= j < omega@.len() ==>
                valid_shoup(#[trigger] omega@[j], q.value(), omega_shoup@[j]),
            0 <= i <= omega@.len(),
            exact == dot(x, c, i as nat) - v * gamma + w.signed(),
            y as int % m == exact % m,
            y <= (i + 2) * 0x8000_0000_0000_0000,
        decreases omega.len() - i,
    {
        let xi = unsafe { rests.at(i) };
        let term = q.lazy_mul_shoup(xi, omega[i], omega_shoup[i]);
        proof {
            add_residues(y as int, exact, term as int, xi * omega@[i as int], m);
            exact = exact + xi * omega@[i as int];
        }
        y += term as u128;
        i += 1;
    }
    q.reduce_u128(y)
}

proof fn add_residues(a: int, x: int, b: int, y: int, m: int)
    requires m > 0, a % m == x % m, b % m == y % m,
    ensures (a + b) % m == (x + y) % m,
{
    lemma_add_mod_noop(a, b, m);
    lemma_add_mod_noop(x, y, m);
}

proof fn opposite_residue(a: int, x: int, m: int)
    requires m > 0, a % m == x % m,
    ensures (2 * m - a) % m == (-x) % m,
{
    lemma_mod_multiples_vanish(2, -a, m);
    lemma_sub_mod_noop(0, a, m);
    lemma_sub_mod_noop(0, x, m);
}

}
