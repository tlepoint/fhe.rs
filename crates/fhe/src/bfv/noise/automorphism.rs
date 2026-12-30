//! Galois automorphisms X -> X^k: they keep the infinity norm and map the
//! encoding of m to the encoding of the image of m up to one. Rotations are
//! an automorphism followed by key switching.
//!
//! This module only contains proofs.

#![cfg(verus_keep_ghost)]
// Cargo Verus also checks an erased Rust view, where proof imports are unused.
#![allow(unused_imports)]
use super::mul::*;
use super::ring::*;
use super::rules::*;
use vstd::arithmetic::div_mod::{
    lemma_fundamental_div_mod, lemma_fundamental_div_mod_converse, lemma_mod_bound,
};
use vstd::prelude::*;

verus! {

// ---------------------------------------------------------------------------
// Sums over a permutation
// ---------------------------------------------------------------------------

/// Changing one term of a sum.
proof fn sum_update(f: spec_fn(int) -> int, g: spec_fn(int) -> int, j: int, m: int)
    requires 0 <= j < m, forall|l: int| 0 <= l < m && l != j ==> #[trigger] f(l) == g(l),
    ensures sum(g, 0, m) == sum(f, 0, m) - f(j) + g(j),
{
    sum_split(f, 0, j, m);
    sum_split(g, 0, j, m);
    sum_first(f, j, m);
    sum_first(g, j, m);
    sum_ext(f, g, 0, j);
    sum_ext(f, g, j + 1, m);
}

/// A sum is invariant under a permutation p of [0, m) with inverse q.
pub(crate) proof fn sum_perm(f: spec_fn(int) -> int, p: spec_fn(int) -> int, q: spec_fn(int) -> int, m: int)
    requires
        m >= 0,
        forall|l: int| 0 <= l < m ==> 0 <= #[trigger] p(l) < m && q(p(l)) == l,
        forall|i: int| 0 <= i < m ==> 0 <= #[trigger] q(i) < m && p(q(i)) == i,
    ensures sum(|l: int| f(p(l)), 0, m) == sum(f, 0, m),
    decreases m,
{
    if m > 0 {
        let j = q(m - 1);
        let last = p(m - 1);
        let p2 = |l: int| if l == j { last } else { p(l) };
        let q2 = |i: int| if i == last { j } else { q(i) };
        assert forall|l: int| 0 <= l < m - 1 implies 0 <= #[trigger] p2(l) < m - 1 && q2(p2(l)) == l by {
            if l == j {
                assert(last != m - 1);
            } else {
                assert(p(l) != m - 1);
                assert(p(l) != last);
            }
        }
        assert forall|i: int| 0 <= i < m - 1 implies 0 <= #[trigger] q2(i) < m - 1 && p2(q2(i)) == i by {
            if i == last {
                assert(j != m - 1);
            } else {
                assert(q(i) != m - 1);
                assert(q(i) != j);
            }
        }
        sum_perm(f, p2, q2, m - 1);
        let fp = |l: int| f(p(l));
        let fp2 = |l: int| f(p2(l));
        // sum_{l < m} f(p l) = sum_{l < m - 1} f(p l) + f(last)
        if j == m - 1 {
            sum_ext(fp, fp2, 0, m - 1);
        } else {
            sum_update(fp, fp2, j, m - 1);
            assert(fp(j) == f(m - 1));
        }
    }
}

// ---------------------------------------------------------------------------
// Automorphisms X -> X^k of Z[X]/(X^n + 1)
// ---------------------------------------------------------------------------

/// The automorphism X -> X^k, given u = k^-1 modulo 2n: coefficient j of the
/// image is coefficient j u of a.
pub(crate) open spec fn auto(a: Seq<int>, u: int, n: int) -> Seq<int> {
    Seq::new(n as nat, |j: int| ext(a, n, j * u))
}

/// k u = 1 modulo 2n, with u odd.
pub(crate) open spec fn galois(k: int, u: int, n: int) -> bool {
    n > 0 && u % 2 == 1 && (k * u) % (2 * n) == 1
}

/// ext is periodic with period 2n.
pub(crate) proof fn ext_period(a: Seq<int>, n: int, x: int, j: int)
    requires n > 0,
    ensures ext(a, n, x + 2 * n * j) == ext(a, n, x),
{
    lemma_fundamental_div_mod(x, n);
    lemma_mod_bound(x, n);
    assert(x + 2 * n * j == n * (x / n + 2 * j) + x % n) by (nonlinear_arith)
        requires x == n * (x / n) + x % n;
    lemma_fundamental_div_mod_converse(x + 2 * n * j, n, x / n + 2 * j, x % n);
    let h = x / n;
    lemma_fundamental_div_mod(h, 2);
    lemma_mod_bound(h, 2);
    assert(h + 2 * j == 2 * (h / 2 + j) + h % 2) by (nonlinear_arith) requires h == 2 * (h / 2) + h % 2;
    lemma_fundamental_div_mod_converse(h + 2 * j, 2, h / 2 + j, h % 2);
}

proof fn ext_period_mod(a: Seq<int>, n: int, x: int)
    requires n > 0,
    ensures ext(a, n, x % (2 * n)) == ext(a, n, x),
{
    lemma_fundamental_div_mod(x, 2 * n);
    ext_period(a, n, x % (2 * n), x / (2 * n));
    assert(x % (2 * n) + 2 * n * (x / (2 * n)) == x) by (nonlinear_arith)
        requires x == (2 * n) * (x / (2 * n)) + x % (2 * n);
}

/// The coefficients of auto(a) at any exponent.
pub(crate) proof fn auto_ext(a: Seq<int>, u: int, n: int, e: int)
    requires n > 0, u % 2 == 1,
    ensures ext(auto(a, u, n), n, e) == ext(a, n, e * u),
{
    let f = |j: int| ext(a, n, j * u);
    assert forall|j: int| #[trigger] f(j) == -f(j + n) by {
        // (j + n) u = j u + n + 2 n (u / 2)
        lemma_fundamental_div_mod(u, 2);
        assert((j + n) * u == (j * u + n) + 2 * n * (u / 2)) by (nonlinear_arith)
            requires u == 2 * (u / 2) + 1;
        ext_period(a, n, j * u + n, u / 2);
        ext_antiperiodic(a, n, j * u);
    }
    ext_of_antiperiodic(f, n, e);
    assert(auto(a, u, n) =~= Seq::new(n as nat, |k: int| f(k)));
}

pub(crate) proof fn auto_add(a: Seq<int>, b: Seq<int>, u: int, n: int)
    requires is_poly(a, n), is_poly(b, n),
    ensures auto(poly_add(a, b, n), u, n) == poly_add(auto(a, u, n), auto(b, u, n), n),
{
    assert forall|j: int| 0 <= j < n implies #[trigger] auto(poly_add(a, b, n), u, n)[j]
        == poly_add(auto(a, u, n), auto(b, u, n), n)[j] by {
        ext_add(a, b, n, j * u);
    }
    assert(auto(poly_add(a, b, n), u, n) =~= poly_add(auto(a, u, n), auto(b, u, n), n));
}

pub(crate) proof fn auto_scale(c: int, a: Seq<int>, u: int, n: int)
    requires is_poly(a, n),
    ensures auto(poly_scale(c, a, n), u, n) == poly_scale(c, auto(a, u, n), n),
{
    assert forall|j: int| 0 <= j < n implies #[trigger] auto(poly_scale(c, a, n), u, n)[j]
        == poly_scale(c, auto(a, u, n), n)[j] by {
        ext_scale(c, a, n, j * u);
    }
    assert(auto(poly_scale(c, a, n), u, n) =~= poly_scale(c, auto(a, u, n), n));
}

pub(crate) proof fn auto_bounded(a: Seq<int>, u: int, n: int, b: int)
    requires is_poly(a, n), bounded(a, n, b),
    ensures bounded(auto(a, u, n), n, b),
{
    assert forall|j: int| 0 <= j < n implies abs(#[trigger] auto(a, u, n)[j]) <= b by {
        ext_bounded(a, n, b, j * u);
    }
}

/// A function with period n also has period n m.
proof fn periodic_multiple(f: spec_fn(int) -> int, n: int, x: int, m: int)
    requires forall|i: int| #[trigger] f(i) == f(i + n),
    ensures f(x + n * m) == f(x),
    decreases (if m >= 0 { m } else { -m }),
{
    if m > 0 {
        periodic_multiple(f, n, x, m - 1);
        assert(x + n * m == (x + n * (m - 1)) + n) by (nonlinear_arith);
        assert(f(x + n * (m - 1)) == f(x + n * (m - 1) + n));
    } else if m < 0 {
        periodic_multiple(f, n, x, m + 1);
        assert(x + n * (m + 1) == (x + n * m) + n) by (nonlinear_arith);
        assert(f(x + n * m) == f(x + n * m + n));
    } else {
        assert(x + n * m == x) by (nonlinear_arith) requires m == 0;
    }
}

/// For a function with period n, sum over [0, 2n) is twice the sum over [0, n).
proof fn sum_double(f: spec_fn(int) -> int, n: int)
    requires n > 0, forall|i: int| #[trigger] f(i) == f(i + n),
    ensures sum(f, 0, 2 * n) == 2 * sum(f, 0, n),
{
    sum_split(f, 0, n, 2 * n);
    sum_periodic_window(f, n, n);
}

proof fn perm_mul(u: int, k: int, n: int)
    requires galois(k, u, n),
    ensures ({
        let m = 2 * n;
        &&& forall|l: int| 0 <= l < m ==> 0 <= #[trigger] ((l * u) % m) < m && (((l * u) % m) * k) % m == l
        &&& forall|i: int| 0 <= i < m ==> 0 <= #[trigger] ((i * k) % m) < m && (((i * k) % m) * u) % m == i
    }),
{
    let m = 2 * n;
    assert forall|l: int| 0 <= l < m implies 0 <= #[trigger] ((l * u) % m) < m && (((l * u) % m) * k) % m == l by {
        lemma_mod_bound(l * u, m);
        mod_mul_inverse(l, u, k, m);
    }
    assert forall|i: int| 0 <= i < m implies 0 <= #[trigger] ((i * k) % m) < m && (((i * k) % m) * u) % m == i by {
        lemma_mod_bound(i * k, m);
        assert((u * k) % m == 1) by { assert(u * k == k * u) by (nonlinear_arith); }
        mod_mul_inverse(i, k, u, m);
    }
}

/// For g with period n: sum_{l < n} g(l u) = sum_{i < n} g(i).
proof fn sum_mul_perm(g: spec_fn(int) -> int, u: int, k: int, n: int)
    requires galois(k, u, n), forall|i: int| #[trigger] g(i) == g(i + n),
    ensures sum(|l: int| g(l * u), 0, n) == sum(g, 0, n),
{
    let m = 2 * n;
    let gu = |l: int| g(l * u);
    let gm = |l: int| g((l * u) % m);
    assert forall|l: int| #[trigger] gu(l) == gu(l + n) by {
        assert((l + n) * u == l * u + n * u) by (nonlinear_arith);
        periodic_multiple(g, n, l * u, u);
    }
    assert forall|l: int| #[trigger] gu(l) == gm(l) by {
        lemma_fundamental_div_mod(l * u, m);
        assert((l * u) % m + n * (2 * ((l * u) / m)) == l * u) by (nonlinear_arith)
            requires l * u == m * ((l * u) / m) + (l * u) % m, m == 2 * n;
        periodic_multiple(g, n, (l * u) % m, 2 * ((l * u) / m));
    }
    sum_double(g, n);
    sum_double(gu, n);
    sum_ext(gu, gm, 0, m);
    let p = |l: int| (l * u) % m;
    let pinv = |i: int| (i * k) % m;
    perm_mul(u, k, n);
    assert forall|l: int| 0 <= l < m implies 0 <= #[trigger] p(l) < m && pinv(p(l)) == l by {}
    assert forall|i: int| 0 <= i < m implies 0 <= #[trigger] pinv(i) < m && p(pinv(i)) == i by {}
    sum_perm(g, p, pinv, m);
    sum_ext(|l: int| g(p(l)), gm, 0, m);
}

proof fn auto_mul_coeff(a: Seq<int>, b: Seq<int>, k: int, u: int, n: int, j: int)
    requires is_poly(a, n), is_poly(b, n), galois(k, u, n), 0 <= j < n,
    ensures auto(poly_mul(a, b, n), u, n)[j] == poly_mul(auto(a, u, n), auto(b, u, n), n)[j],
{
    let (au, bu) = (auto(a, u, n), auto(b, u, n));
    let g = |i: int| ext(a, n, i) * ext(b, n, j * u - i);
    let h = |l: int| ext(au, n, l) * ext(bu, n, j - l);
    let gu = |l: int| g(l * u);
    ext_mul(a, b, n, j * u);
    assert(auto(poly_mul(a, b, n), u, n)[j] == ext(poly_mul(a, b, n), n, j * u));
    assert(poly_mul(au, bu, n)[j] == sum(h, 0, n));
    assert forall|l: int| #[trigger] h(l) == gu(l) by {
        auto_ext(a, u, n, l);
        auto_ext(b, u, n, j - l);
        assert((j - l) * u == j * u - l * u) by (nonlinear_arith);
    }
    sum_ext(h, gu, 0, n);
    assert forall|i: int| #[trigger] g(i) == g(i + n) by {
        term_periodic(a, b, n, j * u, i);
    }
    sum_mul_perm(g, u, k, n);
}

/// The automorphism is multiplicative.
pub(crate) proof fn auto_mul(a: Seq<int>, b: Seq<int>, k: int, u: int, n: int)
    requires is_poly(a, n), is_poly(b, n), galois(k, u, n),
    ensures auto(poly_mul(a, b, n), u, n) == poly_mul(auto(a, u, n), auto(b, u, n), n),
{
    assert forall|j: int| 0 <= j < n implies #[trigger] auto(poly_mul(a, b, n), u, n)[j]
        == poly_mul(auto(a, u, n), auto(b, u, n), n)[j] by {
        auto_mul_coeff(a, b, k, u, n, j);
    }
    assert(auto(poly_mul(a, b, n), u, n) =~= poly_mul(auto(a, u, n), auto(b, u, n), n));
}

/// ((l u mod m) k) mod m = l for 0 <= l < m when u k = 1 modulo m.
proof fn mod_mul_inverse(l: int, u: int, k: int, m: int)
    requires m > 1, 0 <= l < m, (k * u) % m == 1,
    ensures (((l * u) % m) * k) % m == l,
{
    vstd::arithmetic::div_mod::lemma_mul_mod_noop_left(l * u, k, m);
    assert((l * u) * k == l * (k * u)) by (nonlinear_arith);
    vstd::arithmetic::div_mod::lemma_mul_mod_noop_right(l, k * u, m);
    vstd::arithmetic::div_mod::lemma_small_mod(1, m as nat);
    vstd::arithmetic::div_mod::lemma_small_mod(l as nat, m as nat);
}

// ---------------------------------------------------------------------------
// Rotations
// ---------------------------------------------------------------------------

/// The message after the automorphism, reduced to [0, t).
pub(crate) open spec fn auto_message(m: Seq<int>, u: int, t: int, n: int) -> Seq<int> {
    Seq::new(n as nat, |j: int| ext(m, n, j * u) % t)
}

pub(crate) open spec fn neg_h(x: int) -> int { if x == 0 { 0 } else { 1 } }

pub(crate) open spec fn neg_d(q: int, t: int, x: int) -> int {
    if x == 0 || (q * x) % t == 0 { 0 } else { -1 }
}

/// encode(-x mod t) + encode(x) = q h + d with d in {-1, 0}.
proof fn encode_neg(q: int, t: int, x: int)
    requires q > 0, t > 0, 0 <= x < t,
    ensures (q * ((-x) % t)) / t + (q * x) / t == q * neg_h(x) + neg_d(q, t, x),
{
    let y = q * x;
    lemma_fundamental_div_mod(y, t);
    lemma_mod_bound(y, t);
    if x == 0 {
        vstd::arithmetic::div_mod::lemma_small_mod(0, t as nat);
    } else {
        lemma_fundamental_div_mod_converse(-x, t, -1, t - x);
        let z = q * (t - x);
        assert(z == t * q - y) by (nonlinear_arith) requires z == q * (t - x), y == q * x;
        if y % t == 0 {
            assert(z == t * (q - y / t) + 0) by (nonlinear_arith)
                requires z == t * q - y, y == t * (y / t) + y % t, y % t == 0;
            lemma_fundamental_div_mod_converse(z, t, q - y / t, 0);
        } else {
            assert(z == t * (q - y / t - 1) + (t - y % t)) by (nonlinear_arith)
                requires z == t * q - y, y == t * (y / t) + y % t;
            lemma_fundamental_div_mod_converse(z, t, q - y / t - 1, t - y % t);
        }
    }
}

pub(crate) open spec fn auto_h(m: Seq<int>, u: int, n: int, j: int) -> int {
    if ((j * u) / n) % 2 == 0 { 0 } else { neg_h(m[(j * u) % n]) }
}

pub(crate) open spec fn auto_d(m: Seq<int>, u: int, q: int, t: int, n: int, j: int) -> int {
    if ((j * u) / n) % 2 == 0 { 0 } else { neg_d(q, t, m[(j * u) % n]) }
}

/// The encoding commutes with the automorphism up to 1.
proof fn encode_auto(m: Seq<int>, u: int, q: int, t: int, n: int, j: int)
    requires params(q, t, n), is_message(m, n, t), 0 <= j < n,
    ensures
        encode(auto_message(m, u, t, n), q, t, n)[j] - auto(encode(m, q, t, n), u, n)[j]
            == q * auto_h(m, u, n, j) + auto_d(m, u, q, t, n, j),
        -1 <= auto_d(m, u, q, t, n, j) <= 0,
{
    let e = encode(m, q, t, n);
    let am = auto_message(m, u, t, n);
    let x = j * u;
    lemma_mod_bound(x, n);
    let r = x % n;
    assert(0 <= m[r] < t);
    if (x / n) % 2 == 0 {
        vstd::arithmetic::div_mod::lemma_small_mod(m[r] as nat, t as nat);
        assert(am[j] == m[r]);
    } else {
        assert(am[j] == (-m[r]) % t);
        encode_neg(q, t, m[r]);
    }
}

/// Applying the automorphism to both parts: the result encrypts the rotated
/// message under auto(s), with noise at most b + 1.
pub(crate) proof fn rule_automorphism(
    c0: Seq<int>, c1: Seq<int>, m: Seq<int>, b: int, s: Seq<int>,
    k: int, u: int, q: int, t: int, n: int,
)
    requires params(q, t, n), galois(k, u, n), is_poly(c0, n), is_poly(c1, n), is_poly(s, n),
        encrypts(phase(c0, c1, s, n), m, q, t, n, b),
    ensures
        phase(auto(c0, u, n), auto(c1, u, n), auto(s, u, n), n) == auto(phase(c0, c1, s, n), u, n),
        encrypts(auto(phase(c0, c1, s, n), u, n), auto_message(m, u, t, n), q, t, n, b + 1),
{
    let ph = phase(c0, c1, s, n);
    auto_mul(c1, s, k, u, n);
    auto_add(c0, poly_mul(c1, s, n), u, n);
    noise_witness(ph, m, q, t, n);
    let v = noise(ph, m, q, t, n);
    let e = encode(m, q, t, n);
    let am = auto_message(m, u, t, n);
    assert forall|j: int| 0 <= j < n implies 0 <= #[trigger] am[j] < t by {
        lemma_mod_bound(ext(m, n, j * u), t);
    }
    // ph = e + v + q kk
    let kk = Seq::new(n as nat, |i: int| (ph[i] - (e[i] + v[i])) / q);
    assert forall|i: int| 0 <= i < n implies #[trigger] ph[i] == poly_add(poly_add(e, v, n), poly_scale(q, kk, n), n)[i] by {
        assert(cong(ph[i], poly_add(e, v, n)[i], q));
        cong_witness(ph[i], e[i] + v[i], q);
    }
    assert(ph =~= poly_add(poly_add(e, v, n), poly_scale(q, kk, n), n));
    auto_add(poly_add(e, v, n), poly_scale(q, kk, n), u, n);
    auto_add(e, v, u, n);
    auto_scale(q, kk, u, n);
    let av = auto(v, u, n);
    auto_bounded(v, u, n, b);
    let ap = auto(ph, u, n);
    let ea = encode(am, q, t, n);
    let w = Seq::new(n as nat, |j: int| ap[j] - ea[j] - q * (auto(kk, u, n)[j] - auto_h(m, u, n, j)));
    assert forall|j: int| 0 <= j < n implies abs(#[trigger] w[j]) <= b + 1 by {
        encode_auto(m, u, q, t, n, j);
        assert(ap[j] == auto(e, u, n)[j] + av[j] + q * auto(kk, u, n)[j]);
        assert(abs(av[j]) <= b);
        let (h, dd, ak) = (auto_h(m, u, n, j), auto_d(m, u, q, t, n, j), auto(kk, u, n)[j]);
        assert(w[j] == av[j] - dd) by (nonlinear_arith)
            requires
                w[j] == ap[j] - ea[j] - q * (ak - h),
                ap[j] == auto(e, u, n)[j] + av[j] + q * ak,
                ea[j] - auto(e, u, n)[j] == q * h + dd;
    }
    assert forall|j: int| 0 <= j < n implies cong(#[trigger] ap[j], poly_add(ea, w, n)[j], q) by {
        cong_from_witness(ap[j], ea[j] + w[j], q, auto(kk, u, n)[j] - auto_h(m, u, n, j));
    }
    encrypts_from_witness(ap, am, w, q, t, n, b + 1);
}

/// A rotation: the automorphism, then key switching auto(c1) from auto(s) to
/// s, with result (v0, v1), added to (auto(c0), 0) modulo q.
pub(crate) proof fn rule_rotate(
    c0: Seq<int>, c1: Seq<int>, m: Seq<int>, b: int, s: Seq<int>, k: int, u: int,
    v0: Seq<int>, v1: Seq<int>, r: Seq<int>, rb: int, r0: Seq<int>, r1: Seq<int>,
    q: int, t: int, n: int,
)
    requires
        params(q, t, n), galois(k, u, n),
        is_poly(c0, n), is_poly(c1, n), is_poly(s, n), is_poly(v0, n), is_poly(v1, n),
        is_poly(r, n), is_poly(r0, n), is_poly(r1, n),
        encrypts(phase(c0, c1, s, n), m, q, t, n, b),
        bounded(r, n, rb),
        cong_poly(phase(v0, v1, s, n), poly_add(poly_mul(auto(c1, u, n), auto(s, u, n), n), r, n), q, n),
        cong_poly(r0, poly_add(auto(c0, u, n), v0, n), q, n), cong_poly(r1, v1, q, n),
    ensures encrypts(phase(r0, r1, s, n), auto_message(m, u, t, n), q, t, n, b + 1 + rb),
{
    rule_automorphism(c0, c1, m, b, s, k, u, q, t, n);
    let ap = auto(phase(c0, c1, s, n), u, n);
    let am = auto_message(m, u, t, n);
    noise_witness(ap, am, q, t, n);
    let v = noise(ap, am, q, t, n);
    let en = encode(am, q, t, n);
    let ac0 = auto(c0, u, n);
    let prod = poly_mul(auto(c1, u, n), auto(s, u, n), n);
    let pr = phase(r0, r1, s, n);
    let pv = phase(v0, v1, s, n);
    phase_cong(r0, r1, poly_add(ac0, v0, n), v1, s, q, n);
    assert forall|i: int| 0 <= i < n implies cong(#[trigger] pr[i], poly_add(en, poly_add(v, r, n), n)[i], q) by {
        assert(cong(pr[i], phase(poly_add(ac0, v0, n), v1, s, n)[i], q));
        assert(phase(poly_add(ac0, v0, n), v1, s, n)[i] == ac0[i] + pv[i]);
        assert(cong(pv[i], prod[i] + r[i], q));
        assert(ap[i] == ac0[i] + prod[i]);
        assert(cong(ap[i], en[i] + v[i], q));
        cong_witness(pr[i], ac0[i] + pv[i], q);
        cong_witness(pv[i], prod[i] + r[i], q);
        cong_witness(ap[i], en[i] + v[i], q);
        let (j1, j2, j3) = ((pr[i] - (ac0[i] + pv[i])) / q, (pv[i] - (prod[i] + r[i])) / q,
            (ap[i] - (en[i] + v[i])) / q);
        assert(pr[i] == en[i] + (v[i] + r[i]) + q * (j1 + j2 + j3)) by (nonlinear_arith)
            requires
                pr[i] == ac0[i] + pv[i] + q * j1,
                pv[i] == prod[i] + r[i] + q * j2,
                ap[i] == en[i] + v[i] + q * j3,
                ap[i] == ac0[i] + prod[i];
        cong_from_witness(pr[i], en[i] + (v[i] + r[i]), q, j1 + j2 + j3);
    }
    bounded_add(v, r, n, b + 1, rb);
    encrypts_from_witness(pr, am, poly_add(v, r, n), q, t, n, b + 1 + rb);
}

} // verus!
