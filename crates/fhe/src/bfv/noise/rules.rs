//! A model of BFV over the integers and one theorem per homomorphic operation:
//! if the inputs encrypt their messages with noise at most the given bounds,
//! the output encrypts the resulting message with noise at most the stated
//! bound. Bounds are worst case: they hold for every plaintext, every
//! ciphertext mask and every order of operations.
//!
//! This module only contains proofs.

#![cfg(verus_keep_ghost)]
// Cargo Verus also checks an erased Rust view, where proof imports are unused.
#![allow(unused_imports)]

use super::ring::*;
use vstd::arithmetic::div_mod::{
    lemma_fundamental_div_mod, lemma_fundamental_div_mod_converse, lemma_mod_bound,
};
use vstd::prelude::*;

verus! {

// ---------------------------------------------------------------------------
// Integers modulo q
// ---------------------------------------------------------------------------

/// The representative of x modulo q in (-q/2, q/2].
pub open spec fn center(x: int, q: int) -> int {
    let r = x % q;
    if 2 * r > q { r - q } else { r }
}

/// x and y are congruent modulo q.
pub open spec fn cong(x: int, y: int, q: int) -> bool { (x - y) % q == 0 }

pub(crate) proof fn cong_witness(x: int, y: int, q: int)
    requires q > 0, cong(x, y, q),
    ensures x == y + q * ((x - y) / q),
{
    lemma_fundamental_div_mod(x - y, q);
}

pub(crate) proof fn cong_from_witness(x: int, y: int, q: int, k: int)
    requires q > 0, x == y + q * k,
    ensures cong(x, y, q),
{
    assert(x - y == k * q + 0) by (nonlinear_arith) requires x == y + q * k;
    lemma_fundamental_div_mod_converse(x - y, q, k, 0);
}

/// The centered representative is congruent to x and is the smallest one.
pub proof fn center_minimal(x: int, y: int, q: int)
    requires q > 0, cong(x, y, q),
    ensures cong(center(x, q), x, q), abs(center(x, q)) <= abs(y),
{
    lemma_fundamental_div_mod(x, q);
    lemma_mod_bound(x, q);
    lemma_fundamental_div_mod(y, q);
    lemma_mod_bound(y, q);
    cong_witness(x, y, q);
    let r = x % q;
    // x and y have the same remainder.
    let k = (x - y) / q;
    assert(y == q * (x / q - k) + r) by (nonlinear_arith)
        requires x == q * (x / q) + r, x == y + q * k;
    lemma_fundamental_div_mod_converse(y, q, x / q - k, r);
    let yq = y / q;
    assert(y == q * yq + r);
    if 2 * r > q {
        assert(center(x, q) == x + q * (-(x / q) - 1)) by (nonlinear_arith)
            requires center(x, q) == r - q, x == q * (x / q) + r;
        cong_from_witness(center(x, q), x, q, -(x / q) - 1);
        if yq >= 0 {
            assert(q * yq >= 0) by (nonlinear_arith) requires q > 0, yq >= 0;
        } else {
            assert(q * yq <= -q) by (nonlinear_arith) requires q > 0, yq < 0;
        }
    } else {
        assert(center(x, q) == x + q * (-(x / q))) by (nonlinear_arith)
            requires center(x, q) == r, x == q * (x / q) + r;
        cong_from_witness(center(x, q), x, q, -(x / q));
        if yq >= 0 {
            assert(q * yq >= 0) by (nonlinear_arith) requires q > 0, yq >= 0;
        } else {
            assert(q * yq <= -q) by (nonlinear_arith) requires q > 0, yq < 0;
        }
    }
}

// ---------------------------------------------------------------------------
// Polynomials modulo q
// ---------------------------------------------------------------------------

/// a and b are congruent modulo q, coefficient by coefficient.
pub open spec fn cong_poly(a: Seq<int>, b: Seq<int>, q: int, n: int) -> bool {
    forall|i: int| 0 <= i < n ==> cong(#[trigger] a[i], b[i], q)
}

pub open spec fn poly_neg(a: Seq<int>, n: int) -> Seq<int> { poly_scale(-1, a, n) }

pub open spec fn poly_sub(a: Seq<int>, b: Seq<int>, n: int) -> Seq<int> { poly_add(a, poly_neg(b, n), n) }

pub proof fn cong_poly_refl(a: Seq<int>, q: int, n: int)
    requires q > 0,
    ensures cong_poly(a, a, q, n),
{
    assert forall|i: int| 0 <= i < n implies cong(#[trigger] a[i], a[i], q) by {
        cong_from_witness(a[i], a[i], q, 0);
    }
}

pub proof fn cong_poly_trans(a: Seq<int>, b: Seq<int>, c: Seq<int>, q: int, n: int)
    requires q > 0, cong_poly(a, b, q, n), cong_poly(b, c, q, n),
    ensures cong_poly(a, c, q, n),
{
    assert forall|i: int| 0 <= i < n implies cong(#[trigger] a[i], c[i], q) by {
        cong_witness(a[i], b[i], q);
        cong_witness(b[i], c[i], q);
        let (k1, k2) = ((a[i] - b[i]) / q, (b[i] - c[i]) / q);
        assert(a[i] == c[i] + q * (k1 + k2)) by (nonlinear_arith)
            requires a[i] == b[i] + q * k1, b[i] == c[i] + q * k2;
        cong_from_witness(a[i], c[i], q, k1 + k2);
    }
}

pub proof fn cong_poly_add(a: Seq<int>, b: Seq<int>, c: Seq<int>, d: Seq<int>, q: int, n: int)
    requires q > 0, is_poly(a, n), is_poly(b, n), is_poly(c, n), is_poly(d, n),
        cong_poly(a, b, q, n), cong_poly(c, d, q, n),
    ensures cong_poly(poly_add(a, c, n), poly_add(b, d, n), q, n),
{
    assert forall|i: int| 0 <= i < n implies cong(#[trigger] poly_add(a, c, n)[i], poly_add(b, d, n)[i], q) by {
        cong_witness(a[i], b[i], q);
        cong_witness(c[i], d[i], q);
        let (k1, k2) = ((a[i] - b[i]) / q, (c[i] - d[i]) / q);
        assert(a[i] + c[i] == b[i] + d[i] + q * (k1 + k2)) by (nonlinear_arith)
            requires a[i] == b[i] + q * k1, c[i] == d[i] + q * k2;
        cong_from_witness(a[i] + c[i], b[i] + d[i], q, k1 + k2);
    }
}

pub proof fn cong_poly_scale(k: int, a: Seq<int>, b: Seq<int>, q: int, n: int)
    requires q > 0, is_poly(a, n), is_poly(b, n), cong_poly(a, b, q, n),
    ensures cong_poly(poly_scale(k, a, n), poly_scale(k, b, n), q, n),
{
    assert forall|i: int| 0 <= i < n implies cong(#[trigger] poly_scale(k, a, n)[i], poly_scale(k, b, n)[i], q) by {
        cong_witness(a[i], b[i], q);
        let j = (a[i] - b[i]) / q;
        assert(k * a[i] == k * b[i] + q * (k * j)) by (nonlinear_arith) requires a[i] == b[i] + q * j;
        cong_from_witness(k * a[i], k * b[i], q, k * j);
    }
}

/// Multiplying congruent polynomials by the same polynomial.
pub proof fn cong_poly_mul(a: Seq<int>, b: Seq<int>, c: Seq<int>, q: int, n: int)
    requires q > 0, is_poly(a, n), is_poly(b, n), is_poly(c, n), cong_poly(a, b, q, n),
    ensures cong_poly(poly_mul(c, a, n), poly_mul(c, b, n), q, n),
{
    // a = b + q d exactly.
    let d = Seq::new(n as nat, |i: int| (a[i] - b[i]) / q);
    assert forall|i: int| 0 <= i < n implies #[trigger] a[i] == poly_add(b, poly_scale(q, d, n), n)[i] by {
        cong_witness(a[i], b[i], q);
    }
    assert(a =~= poly_add(b, poly_scale(q, d, n), n));
    mul_distributive(c, b, poly_scale(q, d, n), n);
    mul_scale(c, q, d, n);
    assert forall|i: int| 0 <= i < n implies cong(#[trigger] poly_mul(c, a, n)[i], poly_mul(c, b, n)[i], q) by {
        cong_from_witness(poly_mul(c, a, n)[i], poly_mul(c, b, n)[i], q, poly_mul(c, d, n)[i]);
    }
}

// ---------------------------------------------------------------------------
// BFV
// ---------------------------------------------------------------------------

/// A plaintext: coefficients in [0, t).
pub open spec fn is_message(m: Seq<int>, n: int, t: int) -> bool {
    is_poly(m, n) && forall|i: int| 0 <= i < n ==> 0 <= #[trigger] m[i] < t
}

/// The encoding floor(q m / t) of a message.
pub open spec fn encode(m: Seq<int>, q: int, t: int, n: int) -> Seq<int> {
    Seq::new(n as nat, |i: int| (q * m[i]) / t)
}

/// The phase c0 + c1 s of a two-part ciphertext.
pub open spec fn phase(c0: Seq<int>, c1: Seq<int>, s: Seq<int>, n: int) -> Seq<int> {
    poly_add(c0, poly_mul(c1, s, n), n)
}

/// The noise: phase minus encoding, centered modulo q.
pub open spec fn noise(ph: Seq<int>, m: Seq<int>, q: int, t: int, n: int) -> Seq<int> {
    Seq::new(n as nat, |i: int| center(ph[i] - encode(m, q, t, n)[i], q))
}

/// A ciphertext with phase ph encrypts m with noise at most bound.
pub open spec fn encrypts(ph: Seq<int>, m: Seq<int>, q: int, t: int, n: int, bound: int) -> bool {
    &&& is_poly(ph, n)
    &&& is_message(m, n, t)
    &&& bounded(noise(ph, m, q, t, n), n, bound)
}

pub open spec fn params(q: int, t: int, n: int) -> bool { n > 0 && t >= 2 && q > t }

/// Any representation ph = encode(m) + v (mod q) bounds the noise by |v|.
pub proof fn encrypts_from_witness(ph: Seq<int>, m: Seq<int>, v: Seq<int>, q: int, t: int, n: int, bound: int)
    requires params(q, t, n), is_poly(ph, n), is_message(m, n, t), is_poly(v, n),
        bounded(v, n, bound),
        cong_poly(ph, poly_add(encode(m, q, t, n), v, n), q, n),
    ensures encrypts(ph, m, q, t, n, bound),
{
    assert forall|i: int| 0 <= i < n implies abs(#[trigger] noise(ph, m, q, t, n)[i]) <= bound by {
        let e = encode(m, q, t, n)[i];
        assert(cong(ph[i], poly_add(encode(m, q, t, n), v, n)[i], q));
        cong_witness(ph[i], e + v[i], q);
        cong_from_witness(ph[i] - e, v[i], q, (ph[i] - (e + v[i])) / q);
        center_minimal(ph[i] - e, v[i], q);
    }
}

/// The noise is a witness: ph = encode(m) + noise (mod q).
pub proof fn noise_witness(ph: Seq<int>, m: Seq<int>, q: int, t: int, n: int)
    requires params(q, t, n), is_poly(ph, n),
    ensures
        is_poly(noise(ph, m, q, t, n), n),
        cong_poly(ph, poly_add(encode(m, q, t, n), noise(ph, m, q, t, n), n), q, n),
{
    let v = noise(ph, m, q, t, n);
    assert forall|i: int| 0 <= i < n implies
        cong(#[trigger] ph[i], poly_add(encode(m, q, t, n), v, n)[i], q) by {
        let e = encode(m, q, t, n)[i];
        cong_from_witness(ph[i] - e, ph[i] - e, q, 0);
        center_minimal(ph[i] - e, ph[i] - e, q);
        cong_witness(center(ph[i] - e, q), ph[i] - e, q);
        let k = (center(ph[i] - e, q) - (ph[i] - e)) / q;
        assert(v[i] == center(ph[i] - e, q));
        assert(ph[i] == e + v[i] + q * (-k)) by (nonlinear_arith)
            requires v[i] == ph[i] - e + q * k;
        cong_from_witness(ph[i], e + v[i], q, -k);
    }
}

pub(crate) proof fn bounded_add(a: Seq<int>, b: Seq<int>, n: int, x: int, y: int)
    requires is_poly(a, n), is_poly(b, n), bounded(a, n, x), bounded(b, n, y),
    ensures bounded(poly_add(a, b, n), n, x + y),
{
    assert forall|i: int| 0 <= i < n implies abs(#[trigger] poly_add(a, b, n)[i]) <= x + y by {
        assert(abs(a[i]) <= x && abs(b[i]) <= y);
    }
}

pub(crate) proof fn bounded_scale(k: int, a: Seq<int>, n: int, x: int)
    requires is_poly(a, n), bounded(a, n, x), k == 1 || k == -1,
    ensures bounded(poly_scale(k, a, n), n, x),
{
    assert forall|i: int| 0 <= i < n implies abs(#[trigger] poly_scale(k, a, n)[i]) <= x by {
        assert(abs(a[i]) <= x);
    }
}

// ---------------------------------------------------------------------------
// Floors
// ---------------------------------------------------------------------------

proof fn floor_shift(x: int, k: int, t: int)
    requires t > 0,
    ensures (x + k * t) / t == x / t + k,
{
    lemma_fundamental_div_mod(x, t);
    lemma_mod_bound(x, t);
    assert(x + k * t == (x / t + k) * t + x % t) by (nonlinear_arith)
        requires x == t * (x / t) + x % t;
    lemma_fundamental_div_mod_converse(x + k * t, t, x / t + k, x % t);
}

/// floor(x / t) + floor(y / t) is floor((x + y) / t) or one less.
proof fn floor_add(x: int, y: int, t: int)
    requires t > 0,
    ensures -1 <= x / t + y / t - (x + y) / t <= 0,
{
    lemma_fundamental_div_mod(x, t);
    lemma_mod_bound(x, t);
    lemma_fundamental_div_mod(y, t);
    lemma_mod_bound(y, t);
    let (r, s) = (x % t, y % t);
    if r + s < t {
        assert(x + y == (x / t + y / t) * t + (r + s)) by (nonlinear_arith)
            requires x == t * (x / t) + r, y == t * (y / t) + s;
        lemma_fundamental_div_mod_converse(x + y, t, x / t + y / t, r + s);
    } else {
        assert(x + y == (x / t + y / t + 1) * t + (r + s - t)) by (nonlinear_arith)
            requires x == t * (x / t) + r, y == t * (y / t) + s;
        lemma_fundamental_div_mod_converse(x + y, t, x / t + y / t + 1, r + s - t);
    }
}

/// floor(x / t) - floor(y / t) is floor((x - y) / t) or one more.
proof fn floor_sub(x: int, y: int, t: int)
    requires t > 0,
    ensures 0 <= x / t - y / t - (x - y) / t <= 1,
{
    lemma_fundamental_div_mod(x, t);
    lemma_mod_bound(x, t);
    lemma_fundamental_div_mod(y, t);
    lemma_mod_bound(y, t);
    let (r, s) = (x % t, y % t);
    if r >= s {
        assert(x - y == (x / t - y / t) * t + (r - s)) by (nonlinear_arith)
            requires x == t * (x / t) + r, y == t * (y / t) + s;
        lemma_fundamental_div_mod_converse(x - y, t, x / t - y / t, r - s);
    } else {
        assert(x - y == (x / t - y / t - 1) * t + (r - s + t)) by (nonlinear_arith)
            requires x == t * (x / t) + r, y == t * (y / t) + s;
        lemma_fundamental_div_mod_converse(x - y, t, x / t - y / t - 1, r - s + t);
    }
}

/// floor(-x / t) is -floor(x / t) or one less.
proof fn floor_neg(x: int, t: int)
    requires t > 0,
    ensures -1 <= (-x) / t + x / t <= 0,
{
    floor_add(x, -x, t);
    assert((x + -x) / t == 0);
}

/// encode(a) + encode(b) = encode((a + b) mod t) + q j - w with w in {0, 1}.
proof fn encode_add(q: int, t: int, a: int, b: int)
    requires q > 0, t > 0, 0 <= a < t, 0 <= b < t,
    ensures ({
        let c = (a + b) % t;
        let d = (q * a) / t + (q * b) / t - (q * c) / t;
        -1 <= d - q * ((a + b) / t) <= 0
    }),
{
    floor_add(q * a, q * b, t);
    let c = (a + b) % t;
    lemma_fundamental_div_mod(a + b, t);
    lemma_mod_bound(a + b, t);
    let k = (a + b) / t;
    assert(q * a + q * b == q * c + (q * k) * t) by (nonlinear_arith)
        requires a + b == t * k + c;
    floor_shift(q * c, q * k, t);
}

/// encode(a) - encode(b) = encode((a - b) mod t) + q j + w with w in {0, 1}.
proof fn encode_sub(q: int, t: int, a: int, b: int)
    requires q > 0, t > 0, 0 <= a < t, 0 <= b < t,
    ensures ({
        let c = (a - b) % t;
        let d = (q * a) / t - (q * b) / t - (q * c) / t;
        0 <= d - q * ((a - b) / t) <= 1
    }),
{
    floor_sub(q * a, q * b, t);
    let c = (a - b) % t;
    lemma_fundamental_div_mod(a - b, t);
    lemma_mod_bound(a - b, t);
    let k = (a - b) / t;
    assert(q * a - q * b == q * c + (q * k) * t) by (nonlinear_arith)
        requires a - b == t * k + c;
    floor_shift(q * c, q * k, t);
}

// ---------------------------------------------------------------------------
// Homomorphic operations
// ---------------------------------------------------------------------------

pub open spec fn add_messages(m1: Seq<int>, m2: Seq<int>, t: int, n: int) -> Seq<int> {
    Seq::new(n as nat, |i: int| (m1[i] + m2[i]) % t)
}

pub open spec fn sub_messages(m1: Seq<int>, m2: Seq<int>, t: int, n: int) -> Seq<int> {
    Seq::new(n as nat, |i: int| (m1[i] - m2[i]) % t)
}

/// Adding phases adds noise bounds, plus one for the rounding of the encoding.
pub proof fn rule_add_phases(
    ph1: Seq<int>, m1: Seq<int>, b1: int,
    ph2: Seq<int>, m2: Seq<int>, b2: int,
    ph: Seq<int>, q: int, t: int, n: int,
)
    requires
        params(q, t, n),
        encrypts(ph1, m1, q, t, n, b1),
        encrypts(ph2, m2, q, t, n, b2),
        is_poly(ph, n),
        cong_poly(ph, poly_add(ph1, ph2, n), q, n),
    ensures encrypts(ph, add_messages(m1, m2, t, n), q, t, n, b1 + b2 + 1),
{
    let m = add_messages(m1, m2, t, n);
    let (v1, v2) = (noise(ph1, m1, q, t, n), noise(ph2, m2, q, t, n));
    noise_witness(ph1, m1, q, t, n);
    noise_witness(ph2, m2, q, t, n);
    let (e1, e2, e) = (encode(m1, q, t, n), encode(m2, q, t, n), encode(m, q, t, n));
    // The rounding term w = e1 + e2 - e - q j, in [-1, 0].
    let w = Seq::new(n as nat, |i: int| e1[i] + e2[i] - e[i] - q * ((m1[i] + m2[i]) / t));
    let v = poly_add(poly_add(v1, v2, n), w, n);
    assert forall|i: int| 0 <= i < n implies abs(#[trigger] w[i]) <= 1 by {
        encode_add(q, t, m1[i], m2[i]);
    }
    assert forall|i: int| 0 <= i < n implies 0 <= #[trigger] m[i] < t by {
        lemma_mod_bound(m1[i] + m2[i], t);
    }
    bounded_add(v1, v2, n, b1, b2);
    bounded_add(poly_add(v1, v2, n), w, n, b1 + b2, 1);
    assert forall|i: int| 0 <= i < n implies
        cong(#[trigger] ph[i], poly_add(e, v, n)[i], q) by {
        assert(cong(ph[i], ph1[i] + ph2[i], q));
        assert(cong(ph1[i], e1[i] + v1[i], q));
        assert(cong(ph2[i], e2[i] + v2[i], q));
        cong_witness(ph[i], ph1[i] + ph2[i], q);
        cong_witness(ph1[i], e1[i] + v1[i], q);
        cong_witness(ph2[i], e2[i] + v2[i], q);
        let k = (ph[i] - (ph1[i] + ph2[i])) / q + (ph1[i] - (e1[i] + v1[i])) / q
            + (ph2[i] - (e2[i] + v2[i])) / q + (m1[i] + m2[i]) / t;
        assert(ph[i] == e[i] + v[i] + q * k) by (nonlinear_arith)
            requires
                ph[i] == ph1[i] + ph2[i] + q * ((ph[i] - (ph1[i] + ph2[i])) / q),
                ph1[i] == e1[i] + v1[i] + q * ((ph1[i] - (e1[i] + v1[i])) / q),
                ph2[i] == e2[i] + v2[i] + q * ((ph2[i] - (e2[i] + v2[i])) / q),
                v[i] == v1[i] + v2[i] + w[i],
                w[i] == e1[i] + e2[i] - e[i] - q * ((m1[i] + m2[i]) / t),
                k == (ph[i] - (ph1[i] + ph2[i])) / q + (ph1[i] - (e1[i] + v1[i])) / q
                    + (ph2[i] - (e2[i] + v2[i])) / q + (m1[i] + m2[i]) / t;
        cong_from_witness(ph[i], poly_add(e, v, n)[i], q, k);
    }
    encrypts_from_witness(ph, m, v, q, t, n, b1 + b2 + 1);
}

/// Subtracting phases adds noise bounds, plus one for the rounding of the
/// encoding.
pub proof fn rule_sub_phases(
    ph1: Seq<int>, m1: Seq<int>, b1: int,
    ph2: Seq<int>, m2: Seq<int>, b2: int,
    ph: Seq<int>, q: int, t: int, n: int,
)
    requires
        params(q, t, n),
        encrypts(ph1, m1, q, t, n, b1),
        encrypts(ph2, m2, q, t, n, b2),
        is_poly(ph, n),
        cong_poly(ph, poly_sub(ph1, ph2, n), q, n),
    ensures encrypts(ph, sub_messages(m1, m2, t, n), q, t, n, b1 + b2 + 1),
{
    let m = sub_messages(m1, m2, t, n);
    let (v1, v2) = (noise(ph1, m1, q, t, n), noise(ph2, m2, q, t, n));
    noise_witness(ph1, m1, q, t, n);
    noise_witness(ph2, m2, q, t, n);
    let (e1, e2, e) = (encode(m1, q, t, n), encode(m2, q, t, n), encode(m, q, t, n));
    let w = Seq::new(n as nat, |i: int| e1[i] - e2[i] - e[i] - q * ((m1[i] - m2[i]) / t));
    let v = poly_add(poly_sub(v1, v2, n), w, n);
    assert forall|i: int| 0 <= i < n implies abs(#[trigger] w[i]) <= 1 by {
        encode_sub(q, t, m1[i], m2[i]);
    }
    assert forall|i: int| 0 <= i < n implies 0 <= #[trigger] m[i] < t by {
        lemma_mod_bound(m1[i] - m2[i], t);
    }
    bounded_scale(-1, v2, n, b2);
    bounded_add(v1, poly_neg(v2, n), n, b1, b2);
    bounded_add(poly_sub(v1, v2, n), w, n, b1 + b2, 1);
    assert forall|i: int| 0 <= i < n implies
        cong(#[trigger] ph[i], poly_add(e, v, n)[i], q) by {
        assert(cong(ph[i], poly_sub(ph1, ph2, n)[i], q));
        assert(cong(ph1[i], e1[i] + v1[i], q));
        assert(cong(ph2[i], e2[i] + v2[i], q));
        cong_witness(ph[i], ph1[i] - ph2[i], q);
        cong_witness(ph1[i], e1[i] + v1[i], q);
        cong_witness(ph2[i], e2[i] + v2[i], q);
        let k = (ph[i] - (ph1[i] - ph2[i])) / q + (ph1[i] - (e1[i] + v1[i])) / q
            - (ph2[i] - (e2[i] + v2[i])) / q + (m1[i] - m2[i]) / t;
        assert(ph[i] == e[i] + v[i] + q * k) by (nonlinear_arith)
            requires
                ph[i] == ph1[i] - ph2[i] + q * ((ph[i] - (ph1[i] - ph2[i])) / q),
                ph1[i] == e1[i] + v1[i] + q * ((ph1[i] - (e1[i] + v1[i])) / q),
                ph2[i] == e2[i] + v2[i] + q * ((ph2[i] - (e2[i] + v2[i])) / q),
                v[i] == v1[i] - v2[i] + w[i],
                w[i] == e1[i] - e2[i] - e[i] - q * ((m1[i] - m2[i]) / t),
                k == (ph[i] - (ph1[i] - ph2[i])) / q + (ph1[i] - (e1[i] + v1[i])) / q
                    - (ph2[i] - (e2[i] + v2[i])) / q + (m1[i] - m2[i]) / t;
        cong_from_witness(ph[i], poly_add(e, v, n)[i], q, k);
    }
    encrypts_from_witness(ph, m, v, q, t, n, b1 + b2 + 1);
}

/// The phase is linear in the ciphertext.
pub proof fn phase_add(
    a0: Seq<int>, a1: Seq<int>, b0: Seq<int>, b1: Seq<int>, s: Seq<int>, n: int,
)
    requires is_poly(a0, n), is_poly(a1, n), is_poly(b0, n), is_poly(b1, n), is_poly(s, n),
    ensures phase(poly_add(a0, b0, n), poly_add(a1, b1, n), s, n)
        == poly_add(phase(a0, a1, s, n), phase(b0, b1, s, n), n),
{
    mul_commutative(poly_add(a1, b1, n), s, n);
    mul_distributive(s, a1, b1, n);
    mul_commutative(s, a1, n);
    mul_commutative(s, b1, n);
    assert(phase(poly_add(a0, b0, n), poly_add(a1, b1, n), s, n)
        =~= poly_add(phase(a0, a1, s, n), phase(b0, b1, s, n), n));
}

pub proof fn phase_scale(k: int, a0: Seq<int>, a1: Seq<int>, s: Seq<int>, n: int)
    requires is_poly(a0, n), is_poly(a1, n), is_poly(s, n),
    ensures phase(poly_scale(k, a0, n), poly_scale(k, a1, n), s, n) == poly_scale(k, phase(a0, a1, s, n), n),
{
    mul_commutative(poly_scale(k, a1, n), s, n);
    mul_scale(s, k, a1, n);
    mul_commutative(s, a1, n);
    assert forall|i: int| 0 <= i < n implies
        #[trigger] phase(poly_scale(k, a0, n), poly_scale(k, a1, n), s, n)[i]
            == poly_scale(k, phase(a0, a1, s, n), n)[i] by {
        assert(k * a0[i] + k * poly_mul(a1, s, n)[i] == k * (a0[i] + poly_mul(a1, s, n)[i]))
            by (nonlinear_arith);
    }
    assert(phase(poly_scale(k, a0, n), poly_scale(k, a1, n), s, n) =~= poly_scale(k, phase(a0, a1, s, n), n));
}

/// The phase of a ciphertext reduced modulo q is congruent to the phase of
/// the unreduced one.
pub proof fn phase_cong(
    a0: Seq<int>, a1: Seq<int>, b0: Seq<int>, b1: Seq<int>, s: Seq<int>, q: int, n: int,
)
    requires q > 0, is_poly(a0, n), is_poly(a1, n), is_poly(b0, n), is_poly(b1, n),
        is_poly(s, n), cong_poly(a0, b0, q, n), cong_poly(a1, b1, q, n),
    ensures cong_poly(phase(a0, a1, s, n), phase(b0, b1, s, n), q, n),
{
    cong_poly_mul(a1, b1, s, q, n);
    mul_commutative(s, a1, n);
    mul_commutative(s, b1, n);
    cong_poly_add(a0, b0, poly_mul(a1, s, n), poly_mul(b1, s, n), q, n);
}

/// Homomorphic addition: (a0 + b0, a1 + b1) reduced modulo q.
pub proof fn rule_add(
    a0: Seq<int>, a1: Seq<int>, m1: Seq<int>, b1: int,
    c0: Seq<int>, c1: Seq<int>, m2: Seq<int>, b2: int,
    r0: Seq<int>, r1: Seq<int>, s: Seq<int>, q: int, t: int, n: int,
)
    requires
        params(q, t, n),
        is_poly(a0, n), is_poly(a1, n), is_poly(c0, n), is_poly(c1, n),
        is_poly(r0, n), is_poly(r1, n), is_poly(s, n),
        encrypts(phase(a0, a1, s, n), m1, q, t, n, b1),
        encrypts(phase(c0, c1, s, n), m2, q, t, n, b2),
        cong_poly(r0, poly_add(a0, c0, n), q, n),
        cong_poly(r1, poly_add(a1, c1, n), q, n),
    ensures encrypts(phase(r0, r1, s, n), add_messages(m1, m2, t, n), q, t, n, b1 + b2 + 1),
{
    phase_cong(r0, r1, poly_add(a0, c0, n), poly_add(a1, c1, n), s, q, n);
    phase_add(a0, a1, c0, c1, s, n);
    rule_add_phases(phase(a0, a1, s, n), m1, b1, phase(c0, c1, s, n), m2, b2,
        phase(r0, r1, s, n), q, t, n);
}

/// Homomorphic subtraction: (a0 - b0, a1 - b1) reduced modulo q.
pub proof fn rule_sub(
    a0: Seq<int>, a1: Seq<int>, m1: Seq<int>, b1: int,
    c0: Seq<int>, c1: Seq<int>, m2: Seq<int>, b2: int,
    r0: Seq<int>, r1: Seq<int>, s: Seq<int>, q: int, t: int, n: int,
)
    requires
        params(q, t, n),
        is_poly(a0, n), is_poly(a1, n), is_poly(c0, n), is_poly(c1, n),
        is_poly(r0, n), is_poly(r1, n), is_poly(s, n),
        encrypts(phase(a0, a1, s, n), m1, q, t, n, b1),
        encrypts(phase(c0, c1, s, n), m2, q, t, n, b2),
        cong_poly(r0, poly_sub(a0, c0, n), q, n),
        cong_poly(r1, poly_sub(a1, c1, n), q, n),
    ensures encrypts(phase(r0, r1, s, n), sub_messages(m1, m2, t, n), q, t, n, b1 + b2 + 1),
{
    phase_cong(r0, r1, poly_sub(a0, c0, n), poly_sub(a1, c1, n), s, q, n);
    phase_scale(-1, c0, c1, s, n);
    phase_add(a0, a1, poly_neg(c0, n), poly_neg(c1, n), s, n);
    rule_sub_phases(phase(a0, a1, s, n), m1, b1, phase(c0, c1, s, n), m2, b2,
        phase(r0, r1, s, n), q, t, n);
}

/// The zero message.
pub open spec fn zero(n: int) -> Seq<int> { Seq::new(n as nat, |i: int| 0) }

/// Homomorphic negation: (-a0, -a1) reduced modulo q. Negation is
/// subtraction from the noiseless encryption (0, 0) of zero.
pub proof fn rule_neg(
    a0: Seq<int>, a1: Seq<int>, m1: Seq<int>, b1: int,
    r0: Seq<int>, r1: Seq<int>, s: Seq<int>, q: int, t: int, n: int,
)
    requires
        params(q, t, n),
        is_poly(a0, n), is_poly(a1, n), is_poly(r0, n), is_poly(r1, n), is_poly(s, n),
        encrypts(phase(a0, a1, s, n), m1, q, t, n, b1),
        cong_poly(r0, poly_neg(a0, n), q, n),
        cong_poly(r1, poly_neg(a1, n), q, n),
    ensures encrypts(phase(r0, r1, s, n), sub_messages(zero(n), m1, t, n), q, t, n, b1 + 1),
{
    let z = zero(n);
    // (0, 0) encrypts 0 with no noise.
    assert forall|i: int| 0 <= i < n implies #[trigger] poly_mul(z, s, n)[i] == 0 by {
        mul_bound_l1(s, z, n, 0);
        mul_commutative(z, s, n);
        assert(abs(poly_mul(s, z, n)[i]) <= l1(s, n) * 0);
    }
    assert forall|i: int| 0 <= i < n implies abs(#[trigger] noise(phase(z, z, s, n), z, q, t, n)[i]) <= 0 by {
        assert(phase(z, z, s, n)[i] == 0);
        assert((q * 0) / t == 0);
        assert(0int % q == 0);
    }
    assert forall|i: int| 0 <= i < n implies cong(#[trigger] r0[i], poly_sub(z, a0, n)[i], q) by {
        assert(cong(r0[i], poly_neg(a0, n)[i], q));
    }
    assert forall|i: int| 0 <= i < n implies cong(#[trigger] r1[i], poly_sub(z, a1, n)[i], q) by {
        assert(cong(r1[i], poly_neg(a1, n)[i], q));
    }
    rule_sub(z, z, z, 0, a0, a1, m1, b1, r0, r1, s, q, t, n);
}

/// Adding a plaintext p: (a0 + encode(p), a1).
pub proof fn rule_add_plaintext(
    a0: Seq<int>, a1: Seq<int>, m1: Seq<int>, b1: int, p: Seq<int>,
    r0: Seq<int>, r1: Seq<int>, s: Seq<int>, q: int, t: int, n: int,
)
    requires
        params(q, t, n), is_message(p, n, t),
        is_poly(a0, n), is_poly(a1, n), is_poly(r0, n), is_poly(r1, n), is_poly(s, n),
        encrypts(phase(a0, a1, s, n), m1, q, t, n, b1),
        cong_poly(r0, poly_add(a0, encode(p, q, t, n), n), q, n),
        cong_poly(r1, a1, q, n),
    ensures encrypts(phase(r0, r1, s, n), add_messages(m1, p, t, n), q, t, n, b1 + 1),
{
    let z = zero(n);
    let ep = encode(p, q, t, n);
    assert forall|i: int| 0 <= i < n implies #[trigger] poly_mul(z, s, n)[i] == 0 by {
        mul_bound_l1(s, z, n, 0);
        mul_commutative(z, s, n);
        assert(abs(poly_mul(s, z, n)[i]) <= l1(s, n) * 0);
    }
    assert(phase(ep, z, s, n) =~= ep);
    assert forall|i: int| 0 <= i < n implies abs(#[trigger] noise(phase(ep, z, s, n), p, q, t, n)[i]) <= 0 by {
        assert(phase(ep, z, s, n)[i] - ep[i] == 0);
        assert(0int % q == 0);
    }
    assert forall|i: int| 0 <= i < n implies cong(#[trigger] r1[i], poly_add(a1, z, n)[i], q) by {
        assert(cong(r1[i], a1[i], q));
    }
    rule_add(a0, a1, m1, b1, ep, z, p, 0, r0, r1, s, q, t, n);
}


pub open spec fn mul_messages(p: Seq<int>, m: Seq<int>, t: int, n: int) -> Seq<int> {
    Seq::new(n as nat, |i: int| poly_mul(p, m, n)[i] % t)
}

/// The remainders r = q m mod t, so that t encode(m) = q m - r.
pub open spec fn encode_rest(m: Seq<int>, q: int, t: int, n: int) -> Seq<int> {
    Seq::new(n as nat, |i: int| (q * m[i]) % t)
}

pub(crate) proof fn encode_exact(m: Seq<int>, q: int, t: int, n: int)
    requires params(q, t, n), is_poly(m, n),
    ensures
        poly_scale(t, encode(m, q, t, n), n)
            == poly_add(poly_scale(q, m, n), poly_neg(encode_rest(m, q, t, n), n), n),
        bounded(encode_rest(m, q, t, n), n, t - 1),
{
    assert forall|i: int| 0 <= i < n implies
        #[trigger] poly_scale(t, encode(m, q, t, n), n)[i]
            == poly_add(poly_scale(q, m, n), poly_neg(encode_rest(m, q, t, n), n), n)[i] by {
        lemma_fundamental_div_mod(q * m[i], t);
    }
    assert(poly_scale(t, encode(m, q, t, n), n)
        =~= poly_add(poly_scale(q, m, n), poly_neg(encode_rest(m, q, t, n), n), n));
    assert forall|i: int| 0 <= i < n implies abs(#[trigger] encode_rest(m, q, t, n)[i]) <= t - 1 by {
        lemma_mod_bound(q * m[i], t);
    }
}

pub(crate) proof fn l1_nonneg(a: Seq<int>, n: int)
    requires is_poly(a, n),
    ensures l1(a, n) >= 0,
{
    sum_le(|i: int| 0, |i: int| abs(a[i]), 0, n);
    sum_zero(|i: int| 0, 0, n);
}

/// Multiplying the encoding of m by p: p encode(m) = encode(p m mod t) + q j + w
/// with |w| <= ||p||_1.
proof fn encode_mul(p: Seq<int>, m: Seq<int>, q: int, t: int, n: int)
    requires params(q, t, n), is_poly(p, n), is_message(m, n, t),
    ensures ({
        let pm = poly_mul(p, m, n);
        let w = Seq::new(n as nat, |i: int|
            poly_mul(p, encode(m, q, t, n), n)[i] - encode(mul_messages(p, m, t, n), q, t, n)[i]
                - q * (pm[i] / t));
        bounded(w, n, l1(p, n))
    }),
{
    let (e, r) = (encode(m, q, t, n), encode_rest(m, q, t, n));
    let pm = poly_mul(p, m, n);
    let m2 = mul_messages(p, m, t, n);
    let (e2, r2) = (encode(m2, q, t, n), encode_rest(m2, q, t, n));
    let l = l1(p, n);
    encode_exact(m, q, t, n);
    assert(is_poly(m2, n));
    encode_exact(m2, q, t, n);
    // t p e = q p m - p r.
    mul_scale(p, t, e, n);
    mul_distributive(p, poly_scale(q, m, n), poly_neg(r, n), n);
    mul_scale(p, q, m, n);
    mul_scale(p, -1, r, n);
    mul_bound_l1(p, r, n, t - 1);
    l1_nonneg(p, n);
    let w = Seq::new(n as nat, |i: int| poly_mul(p, e, n)[i] - e2[i] - q * (pm[i] / t));
    assert forall|i: int| 0 <= i < n implies abs(#[trigger] w[i]) <= l by {
        assert(t * poly_mul(p, e, n)[i] == q * pm[i] - poly_mul(p, r, n)[i]) by {
            assert(poly_scale(t, poly_mul(p, e, n), n)[i] == poly_mul(p, poly_scale(t, e, n), n)[i]);
        }
        lemma_fundamental_div_mod(pm[i], t);
        assert(t * e2[i] == q * m2[i] - r2[i]) by {
            assert(poly_scale(t, e2, n)[i] == poly_add(poly_scale(q, m2, n), poly_neg(r2, n), n)[i]);
        }
        let (j, pr) = (pm[i] / t, poly_mul(p, r, n)[i]);
        assert(t * w[i] == r2[i] - pr) by (nonlinear_arith)
            requires
                w[i] == poly_mul(p, e, n)[i] - e2[i] - q * j,
                t * poly_mul(p, e, n)[i] == q * pm[i] - pr,
                t * e2[i] == q * m2[i] - r2[i],
                pm[i] == t * j + m2[i];
        assert(abs(r2[i]) <= t - 1);
        assert(abs(pr) <= l * (t - 1));
        assert(abs(w[i]) <= l) by (nonlinear_arith)
            requires t * w[i] == r2[i] - pr, abs(r2[i]) <= t - 1, abs(pr) <= l * (t - 1),
                t > 0, l >= 0;
    }
}

/// Multiplying by a plaintext p: (p a0, p a1) reduced modulo q.
pub proof fn rule_mul_plaintext(
    a0: Seq<int>, a1: Seq<int>, m1: Seq<int>, b1: int, p: Seq<int>,
    r0: Seq<int>, r1: Seq<int>, s: Seq<int>, q: int, t: int, n: int,
)
    requires
        params(q, t, n), is_poly(p, n), b1 >= 0,
        is_poly(a0, n), is_poly(a1, n), is_poly(r0, n), is_poly(r1, n), is_poly(s, n),
        encrypts(phase(a0, a1, s, n), m1, q, t, n, b1),
        cong_poly(r0, poly_mul(p, a0, n), q, n),
        cong_poly(r1, poly_mul(p, a1, n), q, n),
    ensures encrypts(phase(r0, r1, s, n), mul_messages(p, m1, t, n), q, t, n, l1(p, n) * (b1 + 1)),
{
    let ph = phase(a0, a1, s, n);
    let (e, v) = (encode(m1, q, t, n), noise(ph, m1, q, t, n));
    let m2 = mul_messages(p, m1, t, n);
    let e2 = encode(m2, q, t, n);
    let pm = poly_mul(p, m1, n);
    let l = l1(p, n);
    // phase(p a0, p a1) = p phase(a0, a1).
    mul_associative(p, a1, s, n);
    mul_distributive(p, a0, poly_mul(a1, s, n), n);
    assert(phase(poly_mul(p, a0, n), poly_mul(p, a1, n), s, n) == poly_mul(p, ph, n));
    phase_cong(r0, r1, poly_mul(p, a0, n), poly_mul(p, a1, n), s, q, n);
    // p phase = p e + p v (mod q).
    noise_witness(ph, m1, q, t, n);
    cong_poly_mul(ph, poly_add(e, v, n), p, q, n);
    mul_distributive(p, e, v, n);
    encode_mul(p, m1, q, t, n);
    let w = Seq::new(n as nat, |i: int| poly_mul(p, e, n)[i] - e2[i] - q * (pm[i] / t));
    mul_bound_l1(p, v, n, b1);
    l1_nonneg(p, n);
    let v2 = poly_add(poly_mul(p, v, n), w, n);
    bounded_add(poly_mul(p, v, n), w, n, l * b1, l);
    assert(l * b1 + l == l * (b1 + 1)) by (nonlinear_arith);
    assert forall|i: int| 0 <= i < n implies 0 <= #[trigger] m2[i] < t by {
        lemma_mod_bound(pm[i], t);
    }
    let rp = phase(r0, r1, s, n);
    assert forall|i: int| 0 <= i < n implies cong(#[trigger] rp[i], poly_add(e2, v2, n)[i], q) by {
        assert(cong(rp[i], poly_mul(p, ph, n)[i], q));
        assert(cong(poly_mul(p, ph, n)[i], poly_mul(p, poly_add(e, v, n), n)[i], q));
        cong_witness(rp[i], poly_mul(p, ph, n)[i], q);
        cong_witness(poly_mul(p, ph, n)[i], poly_mul(p, poly_add(e, v, n), n)[i], q);
        let k1 = (rp[i] - poly_mul(p, ph, n)[i]) / q;
        let k2 = (poly_mul(p, ph, n)[i] - poly_mul(p, poly_add(e, v, n), n)[i]) / q;
        let j = pm[i] / t;
        assert(rp[i] == e2[i] + v2[i] + q * (k1 + k2 + j)) by (nonlinear_arith)
            requires
                rp[i] == poly_mul(p, ph, n)[i] + q * k1,
                poly_mul(p, ph, n)[i] == poly_mul(p, poly_add(e, v, n), n)[i] + q * k2,
                poly_mul(p, poly_add(e, v, n), n)[i] == poly_mul(p, e, n)[i] + poly_mul(p, v, n)[i],
                w[i] == poly_mul(p, e, n)[i] - e2[i] - q * j,
                v2[i] == poly_mul(p, v, n)[i] + w[i];
        cong_from_witness(rp[i], poly_add(e2, v2, n)[i], q, k1 + k2 + j);
    }
    encrypts_from_witness(rp, m2, v2, q, t, n, l * (b1 + 1));
}

/// Secret-key encryption: (e - a s + encode(m), a).
pub proof fn rule_encrypt_secret_key(
    a: Seq<int>, e: Seq<int>, be: int, m: Seq<int>,
    r0: Seq<int>, s: Seq<int>, q: int, t: int, n: int,
)
    requires
        params(q, t, n), is_message(m, n, t),
        is_poly(a, n), is_poly(e, n), is_poly(r0, n), is_poly(s, n), bounded(e, n, be),
        cong_poly(r0, poly_add(poly_sub(e, poly_mul(a, s, n), n), encode(m, q, t, n), n), q, n),
    ensures encrypts(phase(r0, a, s, n), m, q, t, n, be),
{
    let ph = phase(r0, a, s, n);
    let en = encode(m, q, t, n);
    assert forall|i: int| 0 <= i < n implies cong(#[trigger] ph[i], poly_add(en, e, n)[i], q) by {
        let x = poly_add(poly_sub(e, poly_mul(a, s, n), n), en, n)[i];
        assert(cong(r0[i], x, q));
        cong_witness(r0[i], x, q);
        let k = (r0[i] - x) / q;
        assert(ph[i] == poly_add(en, e, n)[i] + q * k);
        cong_from_witness(ph[i], poly_add(en, e, n)[i], q, k);
    }
    encrypts_from_witness(ph, m, e, q, t, n, be);
}

/// Public-key encryption with a key (p0, p1) that encrypts zero:
/// (u p0 + e1 + encode(m), u p1 + e2).
pub proof fn rule_encrypt_public_key(
    p0: Seq<int>, p1: Seq<int>, bp: int,
    u: Seq<int>, bu: int, e1: Seq<int>, be1: int, e2: Seq<int>, be2: int, bs: int,
    m: Seq<int>, r0: Seq<int>, r1: Seq<int>, s: Seq<int>, q: int, t: int, n: int,
)
    requires
        params(q, t, n), is_message(m, n, t), bp >= 0, bu >= 0, be2 >= 0, bs >= 0,
        is_poly(p0, n), is_poly(p1, n), is_poly(u, n), is_poly(e1, n), is_poly(e2, n),
        is_poly(r0, n), is_poly(r1, n), is_poly(s, n),
        bounded(u, n, bu), bounded(e1, n, be1), bounded(e2, n, be2), bounded(s, n, bs),
        encrypts(phase(p0, p1, s, n), zero(n), q, t, n, bp),
        cong_poly(r0, poly_add(poly_add(poly_mul(u, p0, n), e1, n), encode(m, q, t, n), n), q, n),
        cong_poly(r1, poly_add(poly_mul(u, p1, n), e2, n), q, n),
    ensures encrypts(phase(r0, r1, s, n), m, q, t, n, n * bu * bp + be1 + n * be2 * bs),
{
    let ph = phase(r0, r1, s, n);
    let pk = phase(p0, p1, s, n);
    let en = encode(m, q, t, n);
    let vp = noise(pk, zero(n), q, t, n);
    noise_witness(pk, zero(n), q, t, n);
    assert(encode(zero(n), q, t, n) =~= zero(n));
    // u (p0 + p1 s) = u p0 + (u p1) s.
    mul_distributive(u, p0, poly_mul(p1, s, n), n);
    mul_associative(u, p1, s, n);
    // (u p1 + e2) s = (u p1) s + e2 s.
    mul_commutative(poly_add(poly_mul(u, p1, n), e2, n), s, n);
    mul_distributive(s, poly_mul(u, p1, n), e2, n);
    mul_commutative(s, poly_mul(u, p1, n), n);
    mul_commutative(s, e2, n);
    // u pk = u vp (mod q).
    cong_poly_mul(pk, poly_add(zero(n), vp, n), u, q, n);
    assert(poly_add(zero(n), vp, n) =~= vp);
    phase_cong(r0, r1, poly_add(poly_add(poly_mul(u, p0, n), e1, n), en, n), poly_add(poly_mul(u, p1, n), e2, n), s, q, n);
    mul_bound(u, vp, n, bu, bp);
    mul_bound(e2, s, n, be2, bs);
    let v = poly_add(poly_add(poly_mul(u, vp, n), e1, n), poly_mul(e2, s, n), n);
    bounded_add(poly_mul(u, vp, n), e1, n, n * bu * bp, be1);
    bounded_add(poly_add(poly_mul(u, vp, n), e1, n), poly_mul(e2, s, n), n, n * bu * bp + be1, n * be2 * bs);
    let unred = phase(poly_add(poly_add(poly_mul(u, p0, n), e1, n), en, n), poly_add(poly_mul(u, p1, n), e2, n), s, n);
    assert forall|i: int| 0 <= i < n implies cong(#[trigger] ph[i], poly_add(en, v, n)[i], q) by {
        assert(cong(ph[i], unred[i], q));
        assert(unred[i] == poly_mul(u, pk, n)[i] + e1[i] + en[i] + poly_mul(e2, s, n)[i]);
        assert(cong(poly_mul(u, pk, n)[i], poly_mul(u, vp, n)[i], q));
        cong_witness(ph[i], unred[i], q);
        cong_witness(poly_mul(u, pk, n)[i], poly_mul(u, vp, n)[i], q);
        let k = (ph[i] - unred[i]) / q + (poly_mul(u, pk, n)[i] - poly_mul(u, vp, n)[i]) / q;
        assert(ph[i] == poly_add(en, v, n)[i] + q * k) by (nonlinear_arith)
            requires
                ph[i] == unred[i] + q * ((ph[i] - unred[i]) / q),
                poly_mul(u, pk, n)[i] == poly_mul(u, vp, n)[i] + q * ((poly_mul(u, pk, n)[i] - poly_mul(u, vp, n)[i]) / q),
                unred[i] == poly_mul(u, pk, n)[i] + e1[i] + en[i] + poly_mul(e2, s, n)[i],
                poly_add(en, v, n)[i] == en[i] + poly_mul(u, vp, n)[i] + e1[i] + poly_mul(e2, s, n)[i],
                k == (ph[i] - unred[i]) / q + (poly_mul(u, pk, n)[i] - poly_mul(u, vp, n)[i]) / q;
        cong_from_witness(ph[i], poly_add(en, v, n)[i], q, k);
    }
    encrypts_from_witness(ph, m, v, q, t, n, n * bu * bp + be1 + n * be2 * bs);
}

/// Decryption rounds t x / q for the phase x reduced to [0, q). It returns the
/// message when 2 t (bound + 1) <= q.
pub open spec fn decrypt_coeff(x: int, q: int, t: int) -> int {
    ((2 * t * (x % q) + q) / (2 * q)) % t
}

pub proof fn rule_decrypt(ph: Seq<int>, m: Seq<int>, bound: int, q: int, t: int, n: int)
    requires params(q, t, n), encrypts(ph, m, q, t, n, bound), 2 * t * (bound + 1) <= q,
    ensures forall|i: int| 0 <= i < n ==> #[trigger] decrypt_coeff(ph[i], q, t) == m[i],
{
    noise_witness(ph, m, q, t, n);
    let (e, v) = (encode(m, q, t, n), noise(ph, m, q, t, n));
    assert forall|i: int| 0 <= i < n implies #[trigger] decrypt_coeff(ph[i], q, t) == m[i] by {
        let x = ph[i] % q;
        lemma_fundamental_div_mod(ph[i], q);
        lemma_mod_bound(ph[i], q);
        assert(cong(ph[i], e[i] + v[i], q));
        cong_witness(ph[i], e[i] + v[i], q);
        let k = (ph[i] - (e[i] + v[i])) / q - ph[i] / q;
        assert(x == e[i] + v[i] + q * k) by (nonlinear_arith)
            requires
                ph[i] == q * (ph[i] / q) + x,
                ph[i] == e[i] + v[i] + q * ((ph[i] - (e[i] + v[i])) / q),
                k == (ph[i] - (e[i] + v[i])) / q - ph[i] / q;
        lemma_fundamental_div_mod(q * m[i], t);
        lemma_mod_bound(q * m[i], t);
        let r = (q * m[i]) % t;
        assert(t * e[i] == q * m[i] - r);
        assert(abs(v[i]) <= bound);
        let y = m[i] + t * k;
        let z = q + 2 * t * v[i] - 2 * r;
        assert(2 * t * x + q == y * (2 * q) + z) by (nonlinear_arith)
            requires x == e[i] + v[i] + q * k, t * e[i] == q * m[i] - r, y == m[i] + t * k,
                z == q + 2 * t * v[i] - 2 * r;
        assert(0 <= z < 2 * q) by (nonlinear_arith)
            requires z == q + 2 * t * v[i] - 2 * r, 0 <= r < t, abs(v[i]) <= bound,
                2 * t * (bound + 1) <= q, t > 0;
        lemma_fundamental_div_mod_converse(2 * t * x + q, 2 * q, y, z);
        assert(y == k * t + m[i]) by (nonlinear_arith) requires y == m[i] + t * k;
        lemma_fundamental_div_mod_converse(y, t, k, m[i]);
    }
}

/// A larger bound also holds.
pub proof fn encrypts_weaken(ph: Seq<int>, m: Seq<int>, q: int, t: int, n: int, b1: int, b2: int)
    requires encrypts(ph, m, q, t, n, b1), b1 <= b2,
    ensures encrypts(ph, m, q, t, n, b2),
{
    assert forall|i: int| 0 <= i < n implies abs(#[trigger] noise(ph, m, q, t, n)[i]) <= b2 by {
        assert(abs(noise(ph, m, q, t, n)[i]) <= b1);
    }
}

/// A plaintext with coefficients in [0, t) has l1 norm at most n (t - 1).
pub proof fn message_l1(p: Seq<int>, t: int, n: int)
    requires n > 0, t >= 1, is_message(p, n, t),
    ensures l1(p, n) <= n * (t - 1),
{
    assert forall|i: int| 0 <= i < n implies abs(#[trigger] p[i]) <= t - 1 by {}
    l1_bound(p, n, t - 1);
}

/// The library encodes m as delta [m (q mod t)]_t, where delta = (-t)^-1 mod q.
/// This is congruent to floor(q m / t).
pub proof fn library_encoding(m: int, q: int, t: int, delta: int)
    requires q > 0, t > 0, 0 <= m < t, cong(delta * t, -1, q),
    ensures cong(delta * ((m * (q % t)) % t), (q * m) / t, q),
{
    vstd::arithmetic::div_mod::lemma_mul_mod_noop_right(m, q, t);
    assert((m * (q % t)) % t == (q * m) % t) by {
        assert(m * q == q * m) by (nonlinear_arith);
    }
    let r = (q * m) % t;
    let w = (q * m) / t;
    lemma_fundamental_div_mod(q * m, t);
    cong_witness(delta * t, -1, q);
    let h = (delta * t + 1) / q;
    assert(delta * r == w + q * (delta * m - h * w)) by (nonlinear_arith)
        requires q * m == t * w + r, delta * t == -1 + q * h;
    cong_from_witness(delta * r, w, q, delta * m - h * w);
}
} // verus!
