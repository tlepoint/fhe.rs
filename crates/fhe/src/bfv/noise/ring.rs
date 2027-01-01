//! The ring Z[X]/(X^n + 1) over the integers: finite sums, the negacyclic
//! product and its algebraic laws, and bounds on the infinity and l1 norms.
//!
//! This module only contains proofs.

#![cfg(verus_keep_ghost)]
// Cargo Verus also checks an erased Rust view, where proof imports are unused.
#![allow(unused_imports)]

use vstd::prelude::*;

verus! {

// ---------------------------------------------------------------------------
// Finite sums
// ---------------------------------------------------------------------------

/// The sum of f(i) for lo <= i < hi.
pub open spec fn sum(f: spec_fn(int) -> int, lo: int, hi: int) -> int
    decreases hi - lo,
{
    if hi <= lo { 0 } else { sum(f, lo, hi - 1) + f(hi - 1) }
}

pub proof fn sum_ext(f: spec_fn(int) -> int, g: spec_fn(int) -> int, lo: int, hi: int)
    requires forall|i: int| lo <= i < hi ==> #[trigger] f(i) == g(i),
    ensures sum(f, lo, hi) == sum(g, lo, hi),
    decreases hi - lo,
{
    if hi > lo { sum_ext(f, g, lo, hi - 1); }
}

pub proof fn sum_add(f: spec_fn(int) -> int, g: spec_fn(int) -> int, h: spec_fn(int) -> int, lo: int, hi: int)
    requires forall|i: int| lo <= i < hi ==> #[trigger] h(i) == f(i) + g(i),
    ensures sum(h, lo, hi) == sum(f, lo, hi) + sum(g, lo, hi),
    decreases hi - lo,
{
    if hi > lo { sum_add(f, g, h, lo, hi - 1); }
}

pub proof fn sum_scale(f: spec_fn(int) -> int, g: spec_fn(int) -> int, c: int, lo: int, hi: int)
    requires forall|i: int| lo <= i < hi ==> #[trigger] g(i) == c * f(i),
    ensures sum(g, lo, hi) == c * sum(f, lo, hi),
    decreases hi - lo,
{
    if hi > lo {
        sum_scale(f, g, c, lo, hi - 1);
        assert(c * sum(f, lo, hi - 1) + c * f(hi - 1) == c * (sum(f, lo, hi - 1) + f(hi - 1)))
            by (nonlinear_arith);
    } else {
        assert(c * 0 == 0);
    }
}

pub proof fn sum_split(f: spec_fn(int) -> int, lo: int, mid: int, hi: int)
    requires lo <= mid <= hi,
    ensures sum(f, lo, hi) == sum(f, lo, mid) + sum(f, mid, hi),
    decreases hi - mid,
{
    if hi > mid { sum_split(f, lo, mid, hi - 1); }
}

/// Removing the first term.
pub proof fn sum_first(f: spec_fn(int) -> int, lo: int, hi: int)
    requires lo < hi,
    ensures sum(f, lo, hi) == f(lo) + sum(f, lo + 1, hi),
{
    sum_split(f, lo, lo + 1, hi);
    assert(sum(f, lo, lo) == 0);
    assert(sum(f, lo, lo + 1) == f(lo));
}

/// Reindexing by a translation: g(i) = f(i + d).
pub proof fn sum_shift(f: spec_fn(int) -> int, g: spec_fn(int) -> int, d: int, lo: int, hi: int)
    requires forall|i: int| lo <= i < hi ==> #[trigger] g(i) == f(i + d),
    ensures sum(g, lo, hi) == sum(f, lo + d, hi + d),
    decreases hi - lo,
{
    if hi > lo { sum_shift(f, g, d, lo, hi - 1); }
}

/// Reindexing by a reflection: g(i) = f(c - i).
pub proof fn sum_reflect(f: spec_fn(int) -> int, g: spec_fn(int) -> int, c: int, lo: int, hi: int)
    requires forall|i: int| lo <= i < hi ==> #[trigger] g(i) == f(c - i),
    ensures sum(g, lo, hi) == sum(f, c - hi + 1, c - lo + 1),
    decreases hi - lo,
{
    if hi > lo {
        sum_reflect(f, g, c, lo + 1, hi);
        sum_first(g, lo, hi);
        sum_split(f, c - hi + 1, c - lo, c - lo + 1);
        assert(sum(f, c - lo, c - lo) == 0);
        assert(sum(f, c - lo, c - lo + 1) == f(c - lo));
    }
}

/// A window of length n of an n-periodic function sums to the same value
/// wherever it starts.
pub proof fn sum_periodic_window(f: spec_fn(int) -> int, n: int, r: int)
    requires n > 0, forall|i: int| #[trigger] f(i) == f(i + n),
    ensures sum(f, r, r + n) == sum(f, 0, n),
    decreases (if r >= 0 { r } else { -r }),
{
    if r > 0 {
        sum_periodic_window(f, n, r - 1);
        sum_first(f, r - 1, r - 1 + n);
        assert(f(r - 1) == f(r - 1 + n));
    } else if r < 0 {
        sum_periodic_window(f, n, r + 1);
        sum_first(f, r, r + n);
        assert(f(r) == f(r + n));
    }
}

pub proof fn sum_zero(f: spec_fn(int) -> int, lo: int, hi: int)
    requires forall|i: int| lo <= i < hi ==> #[trigger] f(i) == 0,
    ensures sum(f, lo, hi) == 0,
    decreases hi - lo,
{
    if hi > lo { sum_zero(f, lo, hi - 1); }
}

/// The sum of row i of a two-argument function.
pub open spec fn row(g: spec_fn(int, int) -> int, i: int, m: int) -> int {
    sum(|j: int| g(i, j), 0, m)
}

/// The sum of column j of a two-argument function.
pub open spec fn col(g: spec_fn(int, int) -> int, j: int, n: int) -> int {
    sum(|i: int| g(i, j), 0, n)
}

/// Exchanging the order of a double sum over a rectangle.
pub proof fn sum_swap(g: spec_fn(int, int) -> int, n: int, m: int)
    requires n >= 0, m >= 0,
    ensures sum(|i: int| row(g, i, m), 0, n) == sum(|j: int| col(g, j, n), 0, m),
    decreases n,
{
    let rows = |i: int| row(g, i, m);
    let cols = |j: int| col(g, j, n);
    if n > 0 {
        sum_swap(g, n - 1, m);
        let cols1 = |j: int| col(g, j, n - 1);
        let last = |j: int| g(n - 1, j);
        assert(sum(rows, 0, n) == sum(rows, 0, n - 1) + row(g, n - 1, m));
        sum_ext(last, |j: int| g(n - 1, j), 0, m);
        // The new row i = n - 1 adds g(n - 1, j) to every column sum.
        sum_add(cols1, last, cols, 0, m);
    } else {
        sum_zero(cols, 0, m);
    }
}

/// |sum f| <= sum |f|, and bounds pass through sums.
pub open spec fn abs(x: int) -> int { if x >= 0 { x } else { -x } }

pub proof fn sum_bound(f: spec_fn(int) -> int, g: spec_fn(int) -> int, lo: int, hi: int)
    requires forall|i: int| lo <= i < hi ==> abs(#[trigger] f(i)) <= g(i),
    ensures abs(sum(f, lo, hi)) <= sum(g, lo, hi),
    decreases hi - lo,
{
    if hi > lo { sum_bound(f, g, lo, hi - 1); }
}

pub proof fn sum_le(f: spec_fn(int) -> int, g: spec_fn(int) -> int, lo: int, hi: int)
    requires forall|i: int| lo <= i < hi ==> #[trigger] f(i) <= g(i),
    ensures sum(f, lo, hi) <= sum(g, lo, hi),
    decreases hi - lo,
{
    if hi > lo { sum_le(f, g, lo, hi - 1); }
}

pub proof fn sum_const(c: int, lo: int, hi: int)
    requires lo <= hi,
    ensures sum(|i: int| c, lo, hi) == c * (hi - lo),
    decreases hi - lo,
{
    if hi > lo {
        sum_const(c, lo, hi - 1);
        assert(sum(|i: int| c, lo, hi) == sum(|i: int| c, lo, hi - 1) + c);
        assert(c * (hi - 1 - lo) + c == c * (hi - lo)) by (nonlinear_arith);
    } else {
        assert(c * (hi - lo) == 0) by (nonlinear_arith) requires hi == lo;
    }
}

// ---------------------------------------------------------------------------
// The ring Z[X]/(X^n + 1)
// ---------------------------------------------------------------------------

/// A polynomial of Z[X]/(X^n + 1), coefficients of degree 0 to n - 1.
pub open spec fn is_poly(a: Seq<int>, n: int) -> bool { n > 0 && a.len() == n }

/// The coefficient of X^e for any integer e, using X^n = -1. As a function of
/// e it is anti-periodic: ext(a, n, e + n) == -ext(a, n, e).
pub open spec fn ext(a: Seq<int>, n: int, e: int) -> int {
    if (e / n) % 2 == 0 { a[e % n] } else { -a[e % n] }
}

pub proof fn ext_antiperiodic(a: Seq<int>, n: int, e: int)
    requires n > 0,
    ensures ext(a, n, e + n) == -ext(a, n, e),
{
    vstd::arithmetic::div_mod::lemma_fundamental_div_mod(e, n);
    vstd::arithmetic::div_mod::lemma_mod_bound(e, n);
    assert(e + n == (e / n + 1) * n + e % n) by (nonlinear_arith)
        requires e == n * (e / n) + e % n;
    vstd::arithmetic::div_mod::lemma_fundamental_div_mod_converse(e + n, n, e / n + 1, e % n);
    assert((e / n + 1) % 2 == 0 <==> (e / n) % 2 != 0);
}

pub proof fn ext_in_range(a: Seq<int>, n: int, e: int)
    requires n > 0, 0 <= e < n,
    ensures ext(a, n, e) == a[e],
{
    vstd::arithmetic::div_mod::lemma_small_mod(e as nat, n as nat);
    vstd::arithmetic::div_mod::lemma_basic_div(e, n);
}

/// Any anti-periodic function is the extension of its first n values.
#[verifier::rlimit(30)]
pub proof fn ext_of_antiperiodic(p: spec_fn(int) -> int, n: int, e: int)
    requires n > 0, forall|i: int| #[trigger] p(i) == -p(i + n),
    ensures ext(Seq::new(n as nat, |k: int| p(k)), n, e) == p(e),
    decreases (if e >= 0 { e } else { n - e }),
{
    let a = Seq::new(n as nat, |k: int| p(k));
    if 0 <= e < n {
        ext_in_range(a, n, e);
    } else if e >= n {
        ext_of_antiperiodic(p, n, e - n);
        ext_antiperiodic(a, n, e - n);
        assert(p(e - n + n) == -p(e - n));
    } else {
        ext_of_antiperiodic(p, n, e + n);
        ext_antiperiodic(a, n, e);
        assert(p(e + n) == -p(e));
    }
}

/// Coefficient e of the product a * b, for any integer e.
pub open spec fn prod_coeff(a: Seq<int>, b: Seq<int>, n: int, e: int) -> int {
    sum(|i: int| ext(a, n, i) * ext(b, n, e - i), 0, n)
}

pub open spec fn poly_mul(a: Seq<int>, b: Seq<int>, n: int) -> Seq<int> {
    Seq::new(n as nat, |k: int| prod_coeff(a, b, n, k))
}

pub open spec fn poly_add(a: Seq<int>, b: Seq<int>, n: int) -> Seq<int> {
    Seq::new(n as nat, |k: int| a[k] + b[k])
}

pub open spec fn poly_scale(c: int, a: Seq<int>, n: int) -> Seq<int> {
    Seq::new(n as nat, |k: int| c * a[k])
}

pub proof fn prod_coeff_antiperiodic(a: Seq<int>, b: Seq<int>, n: int, e: int)
    requires n > 0,
    ensures prod_coeff(a, b, n, e + n) == -prod_coeff(a, b, n, e),
{
    let f = |i: int| ext(a, n, i) * ext(b, n, e - i);
    let g = |i: int| ext(a, n, i) * ext(b, n, e + n - i);
    assert forall|i: int| 0 <= i < n implies #[trigger] g(i) == -1 * f(i) by {
        ext_antiperiodic(b, n, e - i);
        assert(e + n - i == (e - i) + n);
        assert(ext(a, n, i) * (-ext(b, n, e - i)) == -1 * (ext(a, n, i) * ext(b, n, e - i)))
            by (nonlinear_arith);
    }
    sum_scale(f, g, -1, 0, n);
}

pub proof fn ext_mul(a: Seq<int>, b: Seq<int>, n: int, e: int)
    requires n > 0,
    ensures ext(poly_mul(a, b, n), n, e) == prod_coeff(a, b, n, e),
{
    let p = |k: int| prod_coeff(a, b, n, k);
    assert forall|i: int| #[trigger] p(i) == -p(i + n) by {
        prod_coeff_antiperiodic(a, b, n, i);
    }
    ext_of_antiperiodic(p, n, e);
    assert(poly_mul(a, b, n) == Seq::new(n as nat, |k: int| p(k)));
}

pub proof fn ext_add(a: Seq<int>, b: Seq<int>, n: int, e: int)
    requires is_poly(a, n), is_poly(b, n),
    ensures ext(poly_add(a, b, n), n, e) == ext(a, n, e) + ext(b, n, e),
{
    vstd::arithmetic::div_mod::lemma_mod_bound(e, n);
}

pub proof fn ext_scale(c: int, a: Seq<int>, n: int, e: int)
    requires is_poly(a, n),
    ensures ext(poly_scale(c, a, n), n, e) == c * ext(a, n, e),
{
    vstd::arithmetic::div_mod::lemma_mod_bound(e, n);
    assert(c * (-a[e % n]) == -(c * a[e % n])) by (nonlinear_arith);
}

/// The periodic summand of a product coefficient: X^i and X^(e - i) both
/// change sign when i moves by n.
pub proof fn term_periodic(a: Seq<int>, b: Seq<int>, n: int, e: int, i: int)
    requires n > 0,
    ensures ext(a, n, i + n) * ext(b, n, e - (i + n)) == ext(a, n, i) * ext(b, n, e - i),
{
    let x = e - (i + n);
    ext_antiperiodic(a, n, i);
    ext_antiperiodic(b, n, x);
    assert(x + n == e - i);
    let (p, q) = (ext(a, n, i), ext(b, n, x));
    assert((-p) * q == p * (-q)) by (nonlinear_arith);
}

/// Coefficient e of a * b sums any n consecutive terms.
pub proof fn prod_coeff_window(a: Seq<int>, b: Seq<int>, n: int, e: int, r: int, f: spec_fn(int) -> int)
    requires n > 0, forall|i: int| #[trigger] f(i) == ext(a, n, i) * ext(b, n, e - i),
    ensures sum(f, r, r + n) == prod_coeff(a, b, n, e),
{
    assert forall|i: int| #[trigger] f(i) == f(i + n) by {
        term_periodic(a, b, n, e, i);
    }
    sum_periodic_window(f, n, r);
    sum_ext(f, |i: int| ext(a, n, i) * ext(b, n, e - i), 0, n);
}

/// The product is commutative.
pub proof fn mul_commutative(a: Seq<int>, b: Seq<int>, n: int)
    requires n > 0,
    ensures poly_mul(a, b, n) == poly_mul(b, a, n),
{
    assert forall|e: int| 0 <= e < n implies
        #[trigger] prod_coeff(a, b, n, e) == prod_coeff(b, a, n, e) by {
        let f = |j: int| ext(b, n, j) * ext(a, n, e - j);
        let g = |i: int| ext(a, n, i) * ext(b, n, e - i);
        // sum_i a(i) b(e - i) = sum_j b(j) a(e - j) over j in (e - n, e].
        assert forall|i: int| 0 <= i < n implies #[trigger] g(i) == f(e - i) by {
            assert(e - (e - i) == i);
            let (p, q) = (ext(a, n, i), ext(b, n, e - i));
            assert(p * q == q * p) by (nonlinear_arith);
        }
        sum_reflect(f, g, e, 0, n);
        prod_coeff_window(b, a, n, e, e - n + 1, f);
        assert(e - n + 1 + n == e + 1);
    }
    assert(poly_mul(a, b, n) =~= poly_mul(b, a, n));
}

/// The summand of both sides of associativity.
pub open spec fn triple(a: Seq<int>, b: Seq<int>, c: Seq<int>, n: int, e: int, m: int, i: int) -> int {
    ext(a, n, i) * ext(b, n, m - i) * ext(c, n, e - m)
}

/// ((a b) c)_e = sum_m sum_i a(i) b(m - i) c(e - m).
proof fn assoc_left(a: Seq<int>, b: Seq<int>, c: Seq<int>, n: int, e: int, g: spec_fn(int, int) -> int)
    requires n > 0, forall|m: int, i: int| #[trigger] g(m, i) == triple(a, b, c, n, e, m, i),
    ensures prod_coeff(poly_mul(a, b, n), c, n, e) == sum(|m: int| row(g, m, n), 0, n),
{
    let lhs = |m: int| ext(poly_mul(a, b, n), n, m) * ext(c, n, e - m);
    let rows = |m: int| row(g, m, n);
    assert forall|m: int| 0 <= m < n implies #[trigger] lhs(m) == rows(m) by {
        ext_mul(a, b, n, m);
        let k = ext(c, n, e - m);
        let f = |i: int| ext(a, n, i) * ext(b, n, m - i);
        let gm = |i: int| g(m, i);
        assert forall|i: int| 0 <= i < n implies #[trigger] gm(i) == k * f(i) by {
            let (p, q) = (ext(a, n, i), ext(b, n, m - i));
            assert(p * q * k == k * (p * q)) by (nonlinear_arith);
        }
        sum_scale(f, gm, k, 0, n);
        assert(lhs(m) == prod_coeff(a, b, n, m) * k);
        assert(prod_coeff(a, b, n, m) * k == k * prod_coeff(a, b, n, m)) by (nonlinear_arith);
    }
    sum_ext(lhs, rows, 0, n);
}

/// (a (b c))_e = sum_i sum_m a(i) b(m - i) c(e - m).
proof fn assoc_right(a: Seq<int>, b: Seq<int>, c: Seq<int>, n: int, e: int, g: spec_fn(int, int) -> int)
    requires n > 0, forall|m: int, i: int| #[trigger] g(m, i) == triple(a, b, c, n, e, m, i),
    ensures prod_coeff(a, poly_mul(b, c, n), n, e) == sum(|i: int| col(g, i, n), 0, n),
{
    let rhs = |i: int| ext(a, n, i) * ext(poly_mul(b, c, n), n, e - i);
    let cols = |i: int| col(g, i, n);
    assert forall|i: int| 0 <= i < n implies #[trigger] cols(i) == rhs(i) by {
        ext_mul(b, c, n, e - i);
        let k = ext(a, n, i);
        let h = |j: int| ext(b, n, j) * ext(c, n, (e - i) - j);
        let hs = |m: int| h(m + -i);
        let gi = |m: int| g(m, i);
        assert forall|m: int| 0 <= m < n implies #[trigger] gi(m) == k * hs(m) by {
            assert(m + -i == m - i);
            assert((e - i) - (m - i) == e - m);
            let (q, r) = (ext(b, n, m - i), ext(c, n, e - m));
            assert(k * q * r == k * (q * r)) by (nonlinear_arith);
        }
        sum_scale(hs, gi, k, 0, n);
        // Substituting m = j + i runs j over [-i, n - i), a window of length n.
        sum_shift(h, hs, -i, 0, n);
        prod_coeff_window(b, c, n, e - i, -i, h);
        assert(-i + n == n + -i);
    }
    sum_ext(cols, rhs, 0, n);
}

/// The product is associative.
pub proof fn mul_associative(a: Seq<int>, b: Seq<int>, c: Seq<int>, n: int)
    requires n > 0,
    ensures poly_mul(poly_mul(a, b, n), c, n) == poly_mul(a, poly_mul(b, c, n), n),
{
    assert forall|e: int| 0 <= e < n implies
        #[trigger] prod_coeff(poly_mul(a, b, n), c, n, e) == prod_coeff(a, poly_mul(b, c, n), n, e) by {
        let g = |m: int, i: int| triple(a, b, c, n, e, m, i);
        assoc_left(a, b, c, n, e, g);
        assoc_right(a, b, c, n, e, g);
        sum_swap(g, n, n);
    }
    assert(poly_mul(poly_mul(a, b, n), c, n) =~= poly_mul(a, poly_mul(b, c, n), n));
}

/// The product distributes over addition.
pub proof fn mul_distributive(a: Seq<int>, b: Seq<int>, c: Seq<int>, n: int)
    requires is_poly(a, n), is_poly(b, n), is_poly(c, n),
    ensures poly_mul(a, poly_add(b, c, n), n) == poly_add(poly_mul(a, b, n), poly_mul(a, c, n), n),
{
    assert forall|e: int| 0 <= e < n implies
        prod_coeff(a, poly_add(b, c, n), n, e) == prod_coeff(a, b, n, e) + prod_coeff(a, c, n, e) by {
        let f = |i: int| ext(a, n, i) * ext(b, n, e - i);
        let g = |i: int| ext(a, n, i) * ext(c, n, e - i);
        let h = |i: int| ext(a, n, i) * ext(poly_add(b, c, n), n, e - i);
        assert forall|i: int| 0 <= i < n implies #[trigger] h(i) == f(i) + g(i) by {
            ext_add(b, c, n, e - i);
            assert(ext(a, n, i) * (ext(b, n, e - i) + ext(c, n, e - i))
                == ext(a, n, i) * ext(b, n, e - i) + ext(a, n, i) * ext(c, n, e - i))
                by (nonlinear_arith);
        }
        sum_add(f, g, h, 0, n);
    }
    assert(poly_mul(a, poly_add(b, c, n), n) =~= poly_add(poly_mul(a, b, n), poly_mul(a, c, n), n));
}

/// Scalars move out of products.
pub proof fn mul_scale(a: Seq<int>, k: int, b: Seq<int>, n: int)
    requires is_poly(a, n), is_poly(b, n),
    ensures poly_mul(a, poly_scale(k, b, n), n) == poly_scale(k, poly_mul(a, b, n), n),
{
    assert forall|e: int| 0 <= e < n implies
        prod_coeff(a, poly_scale(k, b, n), n, e) == k * prod_coeff(a, b, n, e) by {
        let f = |i: int| ext(a, n, i) * ext(b, n, e - i);
        let h = |i: int| ext(a, n, i) * ext(poly_scale(k, b, n), n, e - i);
        assert forall|i: int| 0 <= i < n implies #[trigger] h(i) == k * f(i) by {
            ext_scale(k, b, n, e - i);
            assert(ext(a, n, i) * (k * ext(b, n, e - i)) == k * (ext(a, n, i) * ext(b, n, e - i)))
                by (nonlinear_arith);
        }
        sum_scale(f, h, k, 0, n);
    }
    assert(poly_mul(a, poly_scale(k, b, n), n) =~= poly_scale(k, poly_mul(a, b, n), n));
}

// ---------------------------------------------------------------------------
// Norms
// ---------------------------------------------------------------------------

/// Every coefficient has absolute value at most bound.
pub open spec fn bounded(a: Seq<int>, n: int, bound: int) -> bool {
    forall|i: int| 0 <= i < n ==> abs(#[trigger] a[i]) <= bound
}

/// The l1 norm.
pub open spec fn l1(a: Seq<int>, n: int) -> int {
    sum(|i: int| abs(a[i]), 0, n)
}

pub proof fn ext_bounded(a: Seq<int>, n: int, bound: int, e: int)
    requires is_poly(a, n), bounded(a, n, bound),
    ensures abs(ext(a, n, e)) <= bound,
{
    vstd::arithmetic::div_mod::lemma_mod_bound(e, n);
    assert(abs(a[e % n]) <= bound);
}

/// ||a * b||_inf <= ||a||_1 ||b||_inf.
pub proof fn mul_bound_l1(a: Seq<int>, b: Seq<int>, n: int, bb: int)
    requires is_poly(a, n), is_poly(b, n), bounded(b, n, bb),
    ensures bounded(poly_mul(a, b, n), n, l1(a, n) * bb),
{
    assert forall|e: int| 0 <= e < n implies abs(#[trigger] poly_mul(a, b, n)[e]) <= l1(a, n) * bb by {
        let f = |i: int| ext(a, n, i) * ext(b, n, e - i);
        let g = |i: int| bb * abs(a[i]);
        assert forall|i: int| 0 <= i < n implies abs(#[trigger] f(i)) <= g(i) by {
            ext_in_range(a, n, i);
            ext_bounded(b, n, bb, e - i);
            let (x, y) = (a[i], ext(b, n, e - i));
            assert(abs(x * y) <= bb * abs(x)) by (nonlinear_arith)
                requires abs(y) <= bb;
        }
        sum_bound(f, g, 0, n);
        let h = |i: int| abs(a[i]);
        sum_scale(h, g, bb, 0, n);
        assert(poly_mul(a, b, n)[e] == sum(f, 0, n));
        assert(l1(a, n) == sum(h, 0, n));
        assert(l1(a, n) * bb == bb * l1(a, n)) by (nonlinear_arith);
    }
}

/// ||a||_1 <= n ||a||_inf.
pub proof fn l1_bound(a: Seq<int>, n: int, ab: int)
    requires is_poly(a, n), bounded(a, n, ab),
    ensures l1(a, n) <= n * ab, 0 <= l1(a, n),
{
    sum_le(|i: int| abs(a[i]), |i: int| ab, 0, n);
    sum_const(ab, 0, n);
    sum_le(|i: int| 0, |i: int| abs(a[i]), 0, n);
    sum_const(0, 0, n);
    assert(ab * (n - 0) == n * ab) by (nonlinear_arith);
}

/// ||a * b||_inf <= n ||a||_inf ||b||_inf.
pub proof fn mul_bound(a: Seq<int>, b: Seq<int>, n: int, ab: int, bb: int)
    requires is_poly(a, n), is_poly(b, n), bounded(a, n, ab), bounded(b, n, bb), bb >= 0,
    ensures bounded(poly_mul(a, b, n), n, n * ab * bb),
{
    mul_bound_l1(a, b, n, bb);
    l1_bound(a, n, ab);
    assert(l1(a, n) * bb <= n * ab * bb) by (nonlinear_arith)
        requires l1(a, n) <= n * ab, bb >= 0;
}

} // verus!
