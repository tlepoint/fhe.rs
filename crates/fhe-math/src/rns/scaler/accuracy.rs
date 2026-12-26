//! How far the integer kernel's result can be from exact rational scaling.
//!
//! This module only contains proofs. It is separate from the kernel because it
//! depends on what the precomputed constants mean, not on machine arithmetic.

#![cfg(verus_keep_ghost)]
// Cargo Verus also checks an erased Rust view, where proof imports are unused.
#![allow(unused_imports)]

use super::kernel::{RoundingTerm, dot, ints, round_shift, term_sum};
use vstd::arithmetic::div_mod::{
    lemma_add_mod_noop, lemma_fundamental_div_mod, lemma_mul_mod_noop_right, lemma_sub_mod_noop,
};
use vstd::arithmetic::power2::{lemma_pow2_adds, lemma_pow2_pos, lemma2_to64, pow2};
use vstd::prelude::*;

verus! {

/// The sum of the first n residues.
pub(super) open spec fn total(rests: Seq<u64>, n: nat) -> int
    decreases n,
{
    if n == 0 { 0 } else { total(rests, (n - 1) as nat) + rests[n - 1] }
}

/// The constants of a scaler by num / den, before reduction modulo the
/// destination moduli. `garner` and `q` are the source context's Garner
/// coefficients and product.
pub(super) struct Constants {
    pub garner: Seq<int>,
    pub q: int,
    pub num: int,
    pub den: int,
    pub omega: Seq<int>,
    pub gamma: int,
    pub theta_garner: Seq<int>,
    pub shift: nat,
    pub theta: Seq<int>,
    pub theta_gamma: int,
}

/// `theta` / 2^127 approximates (num * input - den * rounded) / den, with an
/// error of at most 2^-127.
pub(super) open spec fn fraction_of(
    theta: int, input: int, rounded: int, num: int, den: int,
) -> bool {
    let error = den * theta - pow2(127) * (num * input - den * rounded);
    -den <= error <= den
}

impl Constants {
    pub(super) open spec fn valid(self) -> bool {
        let n = self.garner.len();
        &&& self.q > 0
        &&& self.den > 0
        &&& self.shift >= 1
        &&& self.omega.len() == n
        &&& self.theta_garner.len() == n
        &&& self.theta.len() == n
        // theta_garner_i = round(2^shift * garner_i / q)
        &&& forall|i: int| 0 <= i < n ==> {
            let error = self.q * #[trigger] self.theta_garner[i]
                - pow2(self.shift) * self.garner[i];
            -self.q <= 2 * error <= self.q
        }
        &&& forall|i: int| 0 <= i < n ==> fraction_of(
            #[trigger] self.theta[i], self.garner[i], self.omega[i], self.num, self.den)
        &&& fraction_of(self.theta_gamma, self.q, self.gamma, self.num, self.den)
    }

    /// The integer represented by the residues, congruent modulo q to their
    /// Garner lift.
    pub(super) open spec fn lifted(self, rests: Seq<u64>, v: int) -> int {
        dot(rests, self.garner, rests.len()) - v * self.q
    }

    /// The integer whose residues the kernel outputs.
    pub(super) open spec fn scaled(self, rests: Seq<u64>, v: int, w: int) -> int {
        dot(rests, self.omega, rests.len()) - v * self.gamma + w
    }
}

/// If |d * x_i - p * y_i| <= e for all i, the inner products satisfy
/// |d * dot(x) - p * dot(y)| <= e * total(rests). The bound is scaled by k.
proof fn dot_error(
    rests: Seq<u64>, x: Seq<int>, y: Seq<int>, k: int, d: int, p: int, e: int, n: nat,
)
    requires
        n <= rests.len(),
        forall|i: int| 0 <= i < n ==> -e <= k * (d * #[trigger] x[i] - p * y[i]) <= e,
    ensures
        -(e * total(rests, n)) <= k * (d * dot(rests, x, n) - p * dot(rests, y, n))
            <= e * total(rests, n),
    decreases n,
{
    if n > 0 {
        let m = (n - 1) as nat;
        dot_error(rests, x, y, k, d, p, e, m);
        let (r, a, b) = (rests[n - 1] as int, x[n - 1], y[n - 1]);
        let (da, db) = (dot(rests, x, m), dot(rests, y, m));
        let t = k * (d * a - p * b);
        assert(d * (da + r * a) == d * da + r * (d * a)) by (nonlinear_arith);
        assert(p * (db + r * b) == p * db + r * (p * b)) by (nonlinear_arith);
        let (u, h) = (d * da - p * db, d * a - p * b);
        assert(r * (d * a) - r * (p * b) == r * h) by (nonlinear_arith)
            requires h == d * a - p * b;
        assert(k * (u + r * h) == k * u + r * (k * h)) by (nonlinear_arith);
        assert(-(e * r) <= r * t <= e * r) by (nonlinear_arith)
            requires -e <= t <= e, 0 <= r;
        assert(e * (total(rests, m) + r) == e * total(rests, m) + e * r) by (nonlinear_arith);
    } else {
        assert(k * (d * 0 - p * 0) == 0) by (nonlinear_arith);
        assert(e * 0 == 0);
    }
}

/// The inner product with the exact remainders num * garner_i - den * omega_i.
proof fn dot_remainders(rests: Seq<u64>, c: Constants, a: Seq<int>, n: nat)
    requires
        n <= rests.len(),
        n <= a.len(),
        forall|i: int| 0 <= i < n ==>
            #[trigger] a[i] == c.num * c.garner[i] - c.den * c.omega[i],
    ensures
        dot(rests, a, n)
            == c.num * dot(rests, c.garner, n) - c.den * dot(rests, c.omega, n),
    decreases n,
{
    if n > 0 {
        let m = (n - 1) as nat;
        dot_remainders(rests, c, a, m);
        let (r, g, o) = (rests[n - 1] as int, c.garner[n - 1], c.omega[n - 1]);
        let (dg, d_o) = (dot(rests, c.garner, m), dot(rests, c.omega, m));
        let (num, den) = (c.num, c.den);
        assert(a[n - 1] == num * g - den * o);
        assert(num * dg - den * d_o + r * (num * g - den * o)
            == num * (dg + r * g) - den * (d_o + r * o)) by (nonlinear_arith);
    } else {
        assert(c.num * 0 - c.den * 0 == 0) by (nonlinear_arith);
    }
}

/// Rounding moves a value by at most half a unit.
proof fn round_shift_error(x: int, k: nat)
    requires k >= 1,
    ensures -pow2(k) <= 2 * (pow2(k) * round_shift(x, k) - x) <= pow2(k),
{
    lemma_pow2_pos(k);
    lemma_pow2_adds((k - 1) as nat, 1);
    lemma2_to64();
    lemma_fundamental_div_mod(x + pow2((k - 1) as nat), pow2(k) as int);
}

/// The main accuracy theorem.
///
/// Let x be the lifted input and y the scaled output. Then
/// |x| <= q * (1/2 + sum_i rests_i / 2^(shift + 1)), so x is the centered
/// representative up to a relative error, and
/// |y - x * num / den| <= 1/2 + (sum_i rests_i + v) / 2^127,
/// so y is the nearest integer unless x * num / den is that close to a tie.
/// Both inequalities are stated without divisions.
pub(super) proof fn scaling_accuracy(c: Constants, rests: Seq<u64>, v: int, w: int)
    requires
        c.valid(),
        rests.len() == c.garner.len(),
        v >= 0,
        v == round_shift(dot(rests, c.theta_garner, rests.len()), c.shift),
        w == round_shift(dot(rests, c.theta, rests.len()) - v * c.theta_gamma, 127),
    ensures ({
        let x = c.lifted(rests, v);
        let y = c.scaled(rests, v, w);
        let r = total(rests, rests.len());
        let centered = c.q * (pow2(c.shift) + r);
        let bound = c.den * (pow2(127) + 2 * (r + v));
        &&& -centered <= 2 * (pow2(c.shift) * x) <= centered
        &&& -bound <= 2 * (pow2(127) * (c.den * y - c.num * x)) <= bound
    }),
{
    let n = rests.len();
    let r = total(rests, n);
    let g = dot(rests, c.garner, n);

    // The multiple v leaves a centered representative.
    let t = dot(rests, c.theta_garner, n);
    let ps = pow2(c.shift) as int;
    dot_error(rests, c.theta_garner, c.garner, 2, c.q, ps, c.q, n);
    round_shift_error(t, c.shift);
    let ev = ps * v - t;
    centered_bound(c.q, ps, g, t, v, r, ev);

    // The fractional parts account for the rounded constants.
    let p = pow2(127) as int;
    let a = Seq::new(n, |i: int| c.num * c.garner[i] - c.den * c.omega[i]);
    let ag = c.num * c.q - c.den * c.gamma;
    dot_remainders(rests, c, a, n);
    assert forall|i: int| 0 <= i < n implies
        -c.den <= 1 * (c.den * #[trigger] c.theta[i] - p * a[i]) <= c.den by {
        assert(fraction_of(c.theta[i], c.garner[i], c.omega[i], c.num, c.den));
    }
    dot_error(rests, c.theta, a, 1, c.den, p, c.den, n);
    let s = dot(rests, c.theta, n) - v * c.theta_gamma;
    round_shift_error(s, 127);
    scaled_bound(c, p, g, dot(rests, c.omega, n), dot(rests, a, n),
        dot(rests, c.theta, n), ag, v, w, r);
}

proof fn centered_bound(q: int, p: int, g: int, t: int, v: int, r: int, ev: int)
    requires
        q > 0,
        -(q * r) <= 2 * (q * t - p * g) <= q * r,
        ev == p * v - t,
        -p <= 2 * ev <= p,
    ensures
        -(q * (p + r)) <= 2 * (p * (g - v * q)) <= q * (p + r),
{
    assert(p * (g - v * q) == -(q * t - p * g) - q * ev) by (nonlinear_arith)
        requires ev == p * v - t;
    assert(-(q * p) <= 2 * (q * ev) <= q * p) by (nonlinear_arith)
        requires -p <= 2 * ev <= p, q > 0;
    assert(q * (p + r) == q * p + q * r) by (nonlinear_arith);
}

proof fn scaled_bound(
    c: Constants, p: int, g: int, o: int, da: int, dt: int, ag: int, v: int, w: int, r: int,
)
    requires
        c.den > 0,
        v >= 0,
        da == c.num * g - c.den * o,
        ag == c.num * c.q - c.den * c.gamma,
        -(c.den * r) <= 1 * (c.den * dt - p * da) <= c.den * r,
        -c.den <= c.den * c.theta_gamma - p * ag <= c.den,
        -p <= 2 * (p * w - (dt - v * c.theta_gamma)) <= p,
    ensures ({
        let bound = c.den * (p + 2 * (r + v));
        -bound <= 2 * (p * (c.den * (o - v * c.gamma + w) - c.num * (g - v * c.q))) <= bound
    }),
{
    let (d, num, tg) = (c.den, c.num, c.theta_gamma);
    let ew = p * w - (dt - v * tg);
    let eg = d * tg - p * ag;
    let d_y = d * (o - v * c.gamma + w) - num * (g - v * c.q);
    assert(d_y == -da + v * ag + d * w) by (nonlinear_arith)
        requires
            d_y == d * (o - v * c.gamma + w) - num * (g - v * c.q),
            da == num * g - d * o,
            ag == num * c.q - d * c.gamma;
    assert(p * d_y == d * ew + (d * dt - p * da) - v * eg) by (nonlinear_arith)
        requires
            d_y == -da + v * ag + d * w,
            ew == p * w - (dt - v * tg),
            eg == d * tg - p * ag;
    assert(-(d * p) <= 2 * (d * ew) <= d * p) by (nonlinear_arith)
        requires -p <= 2 * ew <= p, d > 0;
    assert(-(d * v) <= v * eg <= d * v) by (nonlinear_arith)
        requires -d <= eg <= d, v >= 0;
    assert(d * (p + 2 * (r + v)) == d * p + 2 * (d * r) + 2 * (d * v)) by (nonlinear_arith);
}

/// The first k terms list, in index order, the nonzero entries among the first
/// n of a dense sequence.
pub(super) open spec fn lists_nonzero(
    terms: Seq<RoundingTerm>, k: nat, theta: Seq<int>, n: nat,
) -> bool
    decreases n,
{
    if n == 0 {
        k == 0
    } else if k > 0 && terms[k - 1].index == n - 1 {
        terms[k - 1].theta.signed() == theta[n - 1]
            && lists_nonzero(terms, (k - 1) as nat, theta, (n - 1) as nat)
    } else {
        theta[n - 1] == 0 && lists_nonzero(terms, k, theta, (n - 1) as nat)
    }
}

/// Omitting zero terms does not change the kernel's sum.
pub(super) proof fn sparse_sum(
    rests: Seq<u64>, terms: Seq<RoundingTerm>, k: nat, theta: Seq<int>, n: nat,
)
    requires lists_nonzero(terms, k, theta, n),
    ensures term_sum(rests, terms, k) == dot(rests, theta, n),
    decreases n,
{
    if n > 0 {
        if k > 0 && terms[k - 1].index == n - 1 {
            sparse_sum(rests, terms, (k - 1) as nat, theta, (n - 1) as nat);
        } else {
            sparse_sum(rests, terms, k, theta, (n - 1) as nat);
            assert(rests[n - 1] * 0 == 0);
        }
    }
}

/// The kernel works with residues of the constants modulo a destination
/// modulus m, and so outputs the residue of the scaled integer.
pub(super) proof fn residue_of_scaled(
    c: Constants, rests: Seq<u64>, omega: Seq<u64>, gamma: u64, v: int, w: int, m: int,
)
    requires
        m > 0,
        rests.len() == omega.len() == c.omega.len(),
        forall|i: int| 0 <= i < omega.len() ==> #[trigger] omega[i] == c.omega[i] % m,
        gamma == c.gamma % m,
    ensures
        (dot(rests, ints(omega), omega.len()) - v * gamma + w) % m == c.scaled(rests, v, w) % m,
{
    let n = rests.len();
    dot_residue(rests, ints(omega), c.omega, m, n);
    lemma_mul_mod_noop_right(v, c.gamma, m);
    let (a, b) = (dot(rests, ints(omega), n), dot(rests, c.omega, n));
    lemma_sub_mod_noop(a, v * gamma, m);
    lemma_sub_mod_noop(b, v * c.gamma, m);
    lemma_add_mod_noop(a - v * gamma, w, m);
    lemma_add_mod_noop(b - v * c.gamma, w, m);
}

proof fn dot_residue(rests: Seq<u64>, x: Seq<int>, y: Seq<int>, m: int, n: nat)
    requires m > 0, forall|i: int| 0 <= i < n ==> #[trigger] x[i] == y[i] % m,
    ensures dot(rests, x, n) % m == dot(rests, y, n) % m,
    decreases n,
{
    if n > 0 {
        let k = (n - 1) as nat;
        dot_residue(rests, x, y, m, k);
        let r = rests[n - 1] as int;
        lemma_mul_mod_noop_right(r, y[n - 1], m);
        lemma_add_mod_noop(dot(rests, x, k), r * x[n - 1], m);
        lemma_add_mod_noop(dot(rests, y, k), r * y[n - 1], m);
    }
}

}
