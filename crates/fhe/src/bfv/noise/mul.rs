//! Ciphertext multiplication and squaring: the tensor product of two
//! ciphertexts, scaled by t / q and rounded, encrypts the product of the
//! messages. The closed form `mul_bound_formula` is the bound computed by
//! `bound::multiplication`.
//!
//! This module only contains proofs.

#![cfg(verus_keep_ghost)]
// Cargo Verus also checks an erased Rust view, where proof imports are unused.
#![allow(unused_imports)]
use super::ring::*;
use super::rules::*;
use vstd::arithmetic::div_mod::{lemma_fundamental_div_mod, lemma_mod_bound};
use vstd::prelude::*;

verus! {

// ---------------------------------------------------------------------------
// Three-part ciphertexts
// ---------------------------------------------------------------------------

/// The phase c0 + c1 s + c2 s^2 of a three-part ciphertext.
pub(crate) open spec fn phase3(c0: Seq<int>, c1: Seq<int>, c2: Seq<int>, s: Seq<int>, n: int) -> Seq<int> {
    poly_add(phase(c0, c1, s, n), poly_mul(c2, poly_mul(s, s, n), n), n)
}

proof fn poly_add_len(a: Seq<int>, b: Seq<int>, n: int)
    requires n > 0,
    ensures is_poly(poly_add(a, b, n), n),
{}

proof fn poly_mul_len(a: Seq<int>, b: Seq<int>, n: int)
    requires n > 0,
    ensures is_poly(poly_mul(a, b, n), n),
{}

/// (b a) c = (a b) c and the other rearrangements used below.
proof fn mul_swap_left(a: Seq<int>, b: Seq<int>, c: Seq<int>, n: int)
    requires n > 0,
    ensures poly_mul(a, poly_mul(b, c, n), n) == poly_mul(poly_mul(a, b, n), c, n),
{
    mul_associative(a, b, c, n);
}

/// (a0 + a1 s)(b0 + b1 s) = a0 b0 + (a0 b1 + a1 b0) s + a1 b1 s^2.
pub(crate) proof fn tensor_phase(a0: Seq<int>, a1: Seq<int>, b0: Seq<int>, b1: Seq<int>, s: Seq<int>, n: int)
    requires is_poly(a0, n), is_poly(a1, n), is_poly(b0, n), is_poly(b1, n), is_poly(s, n),
    ensures
        poly_mul(phase(a0, a1, s, n), phase(b0, b1, s, n), n) == phase3(
            poly_mul(a0, b0, n),
            poly_add(poly_mul(a0, b1, n), poly_mul(a1, b0, n), n),
            poly_mul(a1, b1, n), s, n),
{
    let pa = phase(a0, a1, s, n);
    let a1s = poly_mul(a1, s, n);
    let b1s = poly_mul(b1, s, n);
    let ss = poly_mul(s, s, n);
    // pa (b0 + b1 s) = pa b0 + pa (b1 s)
    mul_distributive(pa, b0, b1s, n);
    // pa b0 = b0 a0 + b0 (a1 s)
    mul_commutative(pa, b0, n);
    mul_distributive(b0, a0, a1s, n);
    // pa (b1 s) = (b1 s) a0 + (b1 s)(a1 s)
    mul_commutative(pa, b1s, n);
    mul_distributive(b1s, a0, a1s, n);
    // b0 a0 = a0 b0
    mul_commutative(b0, a0, n);
    // b0 (a1 s) = (a1 b0) s
    mul_associative(b0, a1, s, n);
    mul_commutative(b0, a1, n);
    // (b1 s) a0 = (a0 b1) s
    mul_commutative(b1s, a0, n);
    mul_associative(a0, b1, s, n);
    // (b1 s)(a1 s) = (a1 b1)(s s)
    mul_associative(b1, s, a1s, n);
    mul_associative(s, a1, s, n);
    mul_commutative(s, a1, n);
    mul_associative(a1, s, s, n);
    mul_associative(b1, a1, ss, n);
    mul_commutative(b1, a1, n);
    // (a0 b1 + a1 b0) s = (a0 b1) s + (a1 b0) s
    let d1 = poly_add(poly_mul(a0, b1, n), poly_mul(a1, b0, n), n);
    mul_commutative(d1, s, n);
    mul_distributive(s, poly_mul(a0, b1, n), poly_mul(a1, b0, n), n);
    mul_commutative(s, poly_mul(a0, b1, n), n);
    mul_commutative(s, poly_mul(a1, b0, n), n);
    assert(poly_mul(pa, phase(b0, b1, s, n), n) =~= phase3(
        poly_mul(a0, b0, n), d1, poly_mul(a1, b1, n), s, n));
}

/// The phase of a three-part ciphertext is linear.
pub(crate) proof fn phase3_add(
    a0: Seq<int>, a1: Seq<int>, a2: Seq<int>, b0: Seq<int>, b1: Seq<int>, b2: Seq<int>,
    s: Seq<int>, n: int,
)
    requires is_poly(a0, n), is_poly(a1, n), is_poly(a2, n), is_poly(b0, n), is_poly(b1, n),
        is_poly(b2, n), is_poly(s, n),
    ensures phase3(poly_add(a0, b0, n), poly_add(a1, b1, n), poly_add(a2, b2, n), s, n)
        == poly_add(phase3(a0, a1, a2, s, n), phase3(b0, b1, b2, s, n), n),
{
    phase_add(a0, a1, b0, b1, s, n);
    let ss = poly_mul(s, s, n);
    mul_commutative(poly_add(a2, b2, n), ss, n);
    mul_distributive(ss, a2, b2, n);
    mul_commutative(ss, a2, n);
    mul_commutative(ss, b2, n);
    assert(phase3(poly_add(a0, b0, n), poly_add(a1, b1, n), poly_add(a2, b2, n), s, n)
        =~= poly_add(phase3(a0, a1, a2, s, n), phase3(b0, b1, b2, s, n), n));
}

pub(crate) proof fn phase3_scale(k: int, a0: Seq<int>, a1: Seq<int>, a2: Seq<int>, s: Seq<int>, n: int)
    requires is_poly(a0, n), is_poly(a1, n), is_poly(a2, n), is_poly(s, n),
    ensures phase3(poly_scale(k, a0, n), poly_scale(k, a1, n), poly_scale(k, a2, n), s, n)
        == poly_scale(k, phase3(a0, a1, a2, s, n), n),
{
    phase_scale(k, a0, a1, s, n);
    let ss = poly_mul(s, s, n);
    mul_commutative(poly_scale(k, a2, n), ss, n);
    mul_scale(ss, k, a2, n);
    mul_commutative(ss, a2, n);
    let p = phase(a0, a1, s, n);
    let r = poly_mul(a2, ss, n);
    assert forall|i: int| 0 <= i < n implies
        #[trigger] phase3(poly_scale(k, a0, n), poly_scale(k, a1, n), poly_scale(k, a2, n), s, n)[i]
            == poly_scale(k, phase3(a0, a1, a2, s, n), n)[i] by {
        assert(k * p[i] + k * r[i] == k * (p[i] + r[i])) by (nonlinear_arith);
    }
    assert(phase3(poly_scale(k, a0, n), poly_scale(k, a1, n), poly_scale(k, a2, n), s, n)
        =~= poly_scale(k, phase3(a0, a1, a2, s, n), n));
}

/// Reducing each part modulo q reduces the phase modulo q.
pub(crate) proof fn phase3_cong(
    a0: Seq<int>, a1: Seq<int>, a2: Seq<int>, b0: Seq<int>, b1: Seq<int>, b2: Seq<int>,
    s: Seq<int>, q: int, n: int,
)
    requires q > 0, is_poly(a0, n), is_poly(a1, n), is_poly(a2, n), is_poly(b0, n),
        is_poly(b1, n), is_poly(b2, n), is_poly(s, n),
        cong_poly(a0, b0, q, n), cong_poly(a1, b1, q, n), cong_poly(a2, b2, q, n),
    ensures cong_poly(phase3(a0, a1, a2, s, n), phase3(b0, b1, b2, s, n), q, n),
{
    phase_cong(a0, a1, b0, b1, s, q, n);
    let ss = poly_mul(s, s, n);
    cong_poly_mul(a2, b2, ss, q, n);
    mul_commutative(ss, a2, n);
    mul_commutative(ss, b2, n);
    cong_poly_add(phase(a0, a1, s, n), phase(b0, b1, s, n), poly_mul(a2, ss, n), poly_mul(b2, ss, n), q, n);
}

// ---------------------------------------------------------------------------
// The noise only depends on the phase modulo q.
// ---------------------------------------------------------------------------

pub(crate) proof fn encrypts_cong(ph1: Seq<int>, ph2: Seq<int>, m: Seq<int>, q: int, t: int, n: int, b: int)
    requires params(q, t, n), is_poly(ph1, n), cong_poly(ph1, ph2, q, n), encrypts(ph2, m, q, t, n, b),
    ensures encrypts(ph1, m, q, t, n, b),
{
    noise_witness(ph2, m, q, t, n);
    let v = noise(ph2, m, q, t, n);
    cong_poly_trans(ph1, ph2, poly_add(encode(m, q, t, n), v, n), q, n);
    encrypts_from_witness(ph1, m, v, q, t, n, b);
}

// ---------------------------------------------------------------------------
// Scaled noise: t ph = q M + w exactly, with M = m modulo t.
// ---------------------------------------------------------------------------

/// t ph == q big_m + w, coefficient by coefficient.
pub(crate) open spec fn scaled(ph: Seq<int>, big_m: Seq<int>, w: Seq<int>, q: int, t: int, n: int) -> bool {
    &&& is_poly(ph, n) &&& is_poly(big_m, n) &&& is_poly(w, n)
    &&& forall|i: int| 0 <= i < n ==> t * #[trigger] ph[i] == q * big_m[i] + w[i]
}

/// The message of big_m: its coefficients modulo t.
pub(crate) open spec fn reduce(big_m: Seq<int>, t: int, n: int) -> Seq<int> {
    Seq::new(n as nat, |i: int| big_m[i] % t)
}

/// From an encryption with noise at most b to the scaled form with
/// |w| <= t b + t - 1.
pub(crate) proof fn to_scaled(ph: Seq<int>, m: Seq<int>, q: int, t: int, n: int, b: int)
    requires params(q, t, n), encrypts(ph, m, q, t, n, b),
    ensures exists|big_m: Seq<int>, w: Seq<int>|
        scaled(ph, big_m, w, q, t, n) && bounded(w, n, t * b + t - 1) && reduce(big_m, t, n) == m,
{
    noise_witness(ph, m, q, t, n);
    let v = noise(ph, m, q, t, n);
    let e = encode(m, q, t, n);
    encode_exact(m, q, t, n);
    let r = encode_rest(m, q, t, n);
    // ph = e + v + q k
    let k = Seq::new(n as nat, |i: int| (ph[i] - (e[i] + v[i])) / q);
    let big_m = Seq::new(n as nat, |i: int| m[i] + t * k[i]);
    let w = Seq::new(n as nat, |i: int| t * v[i] - r[i]);
    assert forall|i: int| 0 <= i < n implies t * #[trigger] ph[i] == q * big_m[i] + w[i] by {
        assert(cong(ph[i], poly_add(e, v, n)[i], q));
        cong_witness(ph[i], e[i] + v[i], q);
        assert(poly_scale(t, e, n)[i] == poly_add(poly_scale(q, m, n), poly_neg(r, n), n)[i]);
        assert(t * e[i] == q * m[i] - r[i]);
        assert(t * ph[i] == q * (m[i] + t * k[i]) + (t * v[i] - r[i])) by (nonlinear_arith)
            requires ph[i] == e[i] + v[i] + q * k[i], t * e[i] == q * m[i] - r[i];
    }
    assert forall|i: int| 0 <= i < n implies abs(#[trigger] w[i]) <= t * b + t - 1 by {
        assert(abs(v[i]) <= b);
        assert(abs(r[i]) <= t - 1);
        assert(abs(t * v[i]) <= t * b) by (nonlinear_arith) requires abs(v[i]) <= b, t > 0;
    }
    assert forall|i: int| 0 <= i < n implies #[trigger] reduce(big_m, t, n)[i] == m[i] by {
        lemma_fundamental_div_mod(big_m[i], t);
        lemma_mod_bound(big_m[i], t);
        assert(0 <= m[i] < t);
        vstd::arithmetic::div_mod::lemma_fundamental_div_mod_converse(big_m[i], t, k[i], m[i]);
    }
    assert(reduce(big_m, t, n) =~= m);
    assert(scaled(ph, big_m, w, q, t, n));
}

/// From the scaled form back to an encryption of big_m mod t.
pub(crate) proof fn from_scaled(ph: Seq<int>, big_m: Seq<int>, w: Seq<int>, q: int, t: int, n: int, wb: int, b: int)
    requires params(q, t, n), scaled(ph, big_m, w, q, t, n), bounded(w, n, wb), t * b >= wb + t - 1,
    ensures encrypts(ph, reduce(big_m, t, n), q, t, n, b),
{
    let m = reduce(big_m, t, n);
    assert forall|i: int| 0 <= i < n implies 0 <= #[trigger] m[i] < t by {
        lemma_mod_bound(big_m[i], t);
    }
    let e = encode(m, q, t, n);
    encode_exact(m, q, t, n);
    let r = encode_rest(m, q, t, n);
    let v = Seq::new(n as nat, |i: int| ph[i] - e[i] - q * (big_m[i] / t));
    assert forall|i: int| 0 <= i < n implies abs(#[trigger] v[i]) <= b by {
        lemma_fundamental_div_mod(big_m[i], t);
        let j = big_m[i] / t;
        assert(poly_scale(t, e, n)[i] == poly_add(poly_scale(q, m, n), poly_neg(r, n), n)[i]);
        assert(t * e[i] == q * m[i] - r[i]);
        assert(t * v[i] == w[i] + r[i]) by (nonlinear_arith)
            requires
                v[i] == ph[i] - e[i] - q * j,
                t * ph[i] == q * big_m[i] + w[i],
                big_m[i] == t * j + m[i],
                t * e[i] == q * m[i] - r[i];
        assert(abs(w[i]) <= wb);
        assert(abs(r[i]) <= t - 1);
        assert(abs(v[i]) <= b) by (nonlinear_arith)
            requires t * v[i] == w[i] + r[i], abs(w[i]) <= wb, abs(r[i]) <= t - 1,
                t * b >= wb + t - 1, t > 0;
    }
    assert forall|i: int| 0 <= i < n implies
        cong(#[trigger] ph[i], poly_add(e, v, n)[i], q) by {
        cong_from_witness(ph[i], e[i] + v[i], q, big_m[i] / t);
    }
    encrypts_from_witness(ph, m, v, q, t, n, b);
}


// ---------------------------------------------------------------------------
// Ciphertext multiplication
// ---------------------------------------------------------------------------

proof fn reduce_cong(big_m: Seq<int>, m: Seq<int>, t: int, n: int)
    requires t > 0, is_poly(big_m, n), is_poly(m, n), reduce(big_m, t, n) == m,
    ensures cong_poly(big_m, m, t, n),
{
    assert forall|i: int| 0 <= i < n implies cong(#[trigger] big_m[i], m[i], t) by {
        lemma_fundamental_div_mod(big_m[i], t);
        assert(m[i] == reduce(big_m, t, n)[i]);
        cong_from_witness(big_m[i], m[i], t, big_m[i] / t);
    }
}

proof fn cong_same_rest(x: int, y: int, t: int)
    requires t > 0, cong(x, y, t),
    ensures x % t == y % t,
{
    cong_witness(x, y, t);
    let k = (x - y) / t;
    lemma_fundamental_div_mod(y, t);
    lemma_mod_bound(y, t);
    assert(x == t * (y / t + k) + y % t) by (nonlinear_arith)
        requires x == y + t * k, y == t * (y / t) + y % t;
    vstd::arithmetic::div_mod::lemma_fundamental_div_mod_converse(x, t, y / t + k, y % t);
}

/// The product of the big messages reduces to the product of the messages.
proof fn reduce_product(m1b: Seq<int>, m1: Seq<int>, m2b: Seq<int>, m2: Seq<int>, t: int, n: int)
    requires t > 0, is_poly(m1b, n), is_poly(m1, n), is_poly(m2b, n), is_poly(m2, n),
        reduce(m1b, t, n) == m1, reduce(m2b, t, n) == m2,
    ensures reduce(poly_mul(m1b, m2b, n), t, n) == mul_messages(m1, m2, t, n),
{
    reduce_cong(m1b, m1, t, n);
    reduce_cong(m2b, m2, t, n);
    // m1b m2b = m2b m1b ~ m2b m1 = m1 m2b ~ m1 m2
    cong_poly_mul(m1b, m1, m2b, t, n);
    mul_commutative(m2b, m1b, n);
    mul_commutative(m2b, m1, n);
    cong_poly_mul(m2b, m2, m1, t, n);
    cong_poly_trans(poly_mul(m1b, m2b, n), poly_mul(m1, m2b, n), poly_mul(m1, m2, n), t, n);
    let p = poly_mul(m1b, m2b, n);
    assert forall|i: int| 0 <= i < n implies
        #[trigger] reduce(p, t, n)[i] == mul_messages(m1, m2, t, n)[i] by {
        cong_same_rest(p[i], poly_mul(m1, m2, n)[i], t);
    }
    assert(reduce(p, t, n) =~= mul_messages(m1, m2, t, n));
}

/// |a0 + a1 s| <= A (1 + n S).
pub(crate) proof fn phase_bound(a0: Seq<int>, a1: Seq<int>, s: Seq<int>, n: int, a: int, sb: int)
    requires is_poly(a0, n), is_poly(a1, n), is_poly(s, n), bounded(a0, n, a), bounded(a1, n, a),
        bounded(s, n, sb), a >= 0, sb >= 0,
    ensures bounded(phase(a0, a1, s, n), n, a * (1 + n * sb)),
{
    mul_bound(a1, s, n, a, sb);
    bounded_add(a0, poly_mul(a1, s, n), n, a, n * a * sb);
    assert(a + n * a * sb == a * (1 + n * sb)) by (nonlinear_arith);
}

/// The big message of a ciphertext whose parts are at most A.
proof fn big_message_bound(ph: Seq<int>, big_m: Seq<int>, w: Seq<int>, q: int, t: int, n: int,
    pb: int, wb: int)
    requires q > 0, t > 0, scaled(ph, big_m, w, q, t, n), bounded(ph, n, pb), bounded(w, n, wb),
    ensures bounded(big_m, n, (t * pb + wb) / q), q * ((t * pb + wb) / q) <= t * pb + wb,
        (t * pb + wb) / q >= 0 || t * pb + wb < 0,
{
    let mb = (t * pb + wb) / q;
    lemma_fundamental_div_mod(t * pb + wb, q);
    lemma_mod_bound(t * pb + wb, q);
    assert forall|i: int| 0 <= i < n implies abs(#[trigger] big_m[i]) <= mb by {
        assert(abs(ph[i]) <= pb && abs(w[i]) <= wb);
        assert(q * abs(big_m[i]) <= t * pb + wb) by (nonlinear_arith)
            requires t * ph[i] == q * big_m[i] + w[i], abs(ph[i]) <= pb, abs(w[i]) <= wb,
                t > 0, q > 0;
        vstd::arithmetic::div_mod::lemma_div_is_ordered(q * abs(big_m[i]), t * pb + wb, q);
        vstd::arithmetic::div_mod::lemma_div_multiples_vanish(abs(big_m[i]), q);
    }
}

/// The parameters of a ciphertext multiplication, for its noise bound.
pub(crate) open spec fn mul_noise_ok(q: int, t: int, n: int, a: int, sb: int, b1: int, b2: int, wb: int) -> bool {
    let (w1, w2) = (t * b1 + t - 1, t * b2 + t - 1);
    let k = 1 + n * sb;
    let k2 = 1 + n * sb + n * (n * sb * sb);
    q * wb >= n * w2 * (t * a * k + w1) + n * w1 * (t * a * k + w2) + n * w1 * w2 + t * q * k2
}

/// The rounded product t d / q of d = (d0, d1, d2): z with |t d - q z| <= q.
pub(crate) open spec fn rounds(d: Seq<int>, z: Seq<int>, q: int, t: int, n: int) -> bool {
    &&& is_poly(z, n)
    &&& forall|i: int| 0 <= i < n ==> abs(t * #[trigger] d[i] - q * z[i]) <= q
}

proof fn rounding_error(d: Seq<int>, z: Seq<int>, q: int, t: int, n: int)
    requires q > 0, is_poly(d, n), rounds(d, z, q, t, n),
    ensures ({
        let e = poly_sub(poly_scale(t, d, n), poly_scale(q, z, n), n);
        &&& is_poly(e, n)
        &&& bounded(e, n, q)
        &&& poly_scale(t, d, n) == poly_add(poly_scale(q, z, n), e, n)
    }),
{
    let e = poly_sub(poly_scale(t, d, n), poly_scale(q, z, n), n);
    assert forall|i: int| 0 <= i < n implies abs(#[trigger] e[i]) <= q by {
        assert(e[i] == t * d[i] - q * z[i]);
    }
    assert(poly_scale(t, d, n) =~= poly_add(poly_scale(q, z, n), e, n));
}

/// Ciphertext multiplication: extend (a0, a1) and (b0, b1) to integers of
/// absolute value at most A, take their tensor product (d0, d1, d2), round
/// t d / q to z, and reduce modulo q to y.
pub(crate) proof fn rule_mul(
    a0: Seq<int>, a1: Seq<int>, m1: Seq<int>, b1: int,
    c0: Seq<int>, c1: Seq<int>, m2: Seq<int>, b2: int,
    z0: Seq<int>, z1: Seq<int>, z2: Seq<int>, y0: Seq<int>, y1: Seq<int>, y2: Seq<int>,
    s: Seq<int>, q: int, t: int, n: int, a: int, sb: int, wb: int, b: int,
)
    requires
        params(q, t, n), a >= 0, sb >= 0, b1 >= 0, b2 >= 0,
        is_poly(a0, n), is_poly(a1, n), is_poly(c0, n), is_poly(c1, n), is_poly(s, n),
        is_poly(y0, n), is_poly(y1, n), is_poly(y2, n),
        bounded(a0, n, a), bounded(a1, n, a), bounded(c0, n, a), bounded(c1, n, a),
        bounded(s, n, sb),
        encrypts(phase(a0, a1, s, n), m1, q, t, n, b1),
        encrypts(phase(c0, c1, s, n), m2, q, t, n, b2),
        rounds(poly_mul(a0, c0, n), z0, q, t, n),
        rounds(poly_add(poly_mul(a0, c1, n), poly_mul(a1, c0, n), n), z1, q, t, n),
        rounds(poly_mul(a1, c1, n), z2, q, t, n),
        cong_poly(y0, z0, q, n), cong_poly(y1, z1, q, n), cong_poly(y2, z2, q, n),
        mul_noise_ok(q, t, n, a, sb, b1, b2, wb),
        t * b >= wb + t - 1,
    ensures encrypts(phase3(y0, y1, y2, s, n), mul_messages(m1, m2, t, n), q, t, n, b),
{
    let pa = phase(a0, a1, s, n);
    let pc = phase(c0, c1, s, n);
    let (w1b, w2b) = (t * b1 + t - 1, t * b2 + t - 1);
    to_scaled(pa, m1, q, t, n, b1);
    let (bm1, w1) = choose|x: Seq<int>, y: Seq<int>|
        scaled(pa, x, y, q, t, n) && bounded(y, n, w1b) && reduce(x, t, n) == m1;
    to_scaled(pc, m2, q, t, n, b2);
    let (bm2, w2) = choose|x: Seq<int>, y: Seq<int>|
        scaled(pc, x, y, q, t, n) && bounded(y, n, w2b) && reduce(x, t, n) == m2;
    let d0 = poly_mul(a0, c0, n);
    let d1 = poly_add(poly_mul(a0, c1, n), poly_mul(a1, c0, n), n);
    let d2 = poly_mul(a1, c1, n);
    tensor_phase(a0, a1, c0, c1, s, n);
    let dd = poly_mul(pa, pc, n);
    assert(dd == phase3(d0, d1, d2, s, n));
    let zz = phase3(z0, z1, z2, s, n);
    // t D = q Z + E
    rounding_error(d0, z0, q, t, n);
    rounding_error(d1, z1, q, t, n);
    rounding_error(d2, z2, q, t, n);
    let e0 = poly_sub(poly_scale(t, d0, n), poly_scale(q, z0, n), n);
    let e1 = poly_sub(poly_scale(t, d1, n), poly_scale(q, z1, n), n);
    let e2 = poly_sub(poly_scale(t, d2, n), poly_scale(q, z2, n), n);
    let ee = phase3(e0, e1, e2, s, n);
    phase3_scale(t, d0, d1, d2, s, n);
    phase3_scale(q, z0, z1, z2, s, n);
    phase3_add(poly_scale(q, z0, n), poly_scale(q, z1, n), poly_scale(q, z2, n), e0, e1, e2, s, n);
    assert(poly_scale(t, dd, n) == poly_add(poly_scale(q, zz, n), ee, n));
    // |E| <= q K2
    let ss = poly_mul(s, s, n);
    mul_bound(s, s, n, sb, sb);
    mul_bound(e1, s, n, q, sb);
    mul_bound(e2, ss, n, q, n * sb * sb);
    let k2 = 1 + n * sb + n * (n * sb * sb);
    assert forall|i: int| 0 <= i < n implies abs(#[trigger] ee[i]) <= q * k2 by {
        assert(abs(e0[i]) <= q);
        assert(abs(poly_mul(e1, s, n)[i]) <= n * q * sb);
        assert(abs(poly_mul(e2, ss, n)[i]) <= n * q * (n * sb * sb));
        assert(ee[i] == e0[i] + poly_mul(e1, s, n)[i] + poly_mul(e2, ss, n)[i]);
        assert(q + n * q * sb + n * q * (n * sb * sb) == q * k2) by (nonlinear_arith)
            requires k2 == 1 + n * sb + n * (n * sb * sb);
    }
    // (t pa)(t pc) = (q M1 + w1)(q M2 + w2)
    let qm1 = poly_scale(q, bm1, n);
    let qm2 = poly_scale(q, bm2, n);
    assert(poly_scale(t, pa, n) =~= poly_add(qm1, w1, n));
    assert(poly_scale(t, pc, n) =~= poly_add(qm2, w2, n));
    mul_scale(poly_scale(t, pa, n), t, pc, n);
    mul_commutative(poly_scale(t, pa, n), pc, n);
    mul_scale(pc, t, pa, n);
    mul_commutative(pc, pa, n);
    let xx = poly_mul(poly_add(qm1, w1, n), poly_add(qm2, w2, n), n);
    // xx = t (t D)
    assert forall|i: int| 0 <= i < n implies #[trigger] xx[i] == t * (t * dd[i]) by {
        assert(poly_mul(poly_scale(t, pa, n), poly_scale(t, pc, n), n)[i]
            == t * poly_mul(poly_scale(t, pa, n), pc, n)[i]);
        assert(poly_mul(poly_scale(t, pa, n), pc, n)[i] == poly_mul(pc, poly_scale(t, pa, n), n)[i]);
        assert(poly_mul(pc, poly_scale(t, pa, n), n)[i] == t * poly_mul(pc, pa, n)[i]);
    }
    // Expand xx.
    let a_ = poly_add(qm1, w1, n);
    mul_distributive(a_, qm2, w2, n);
    mul_commutative(a_, qm2, n);
    mul_distributive(qm2, qm1, w1, n);
    mul_commutative(a_, w2, n);
    mul_distributive(w2, qm1, w1, n);
    let mm = poly_mul(bm1, bm2, n);
    let m1w2 = poly_mul(bm1, w2, n);
    let m2w1 = poly_mul(bm2, w1, n);
    let w1w2 = poly_mul(w1, w2, n);
    // qm2 qm1 = q (q M1 M2)
    mul_scale(qm2, q, bm1, n);
    mul_commutative(qm2, bm1, n);
    mul_scale(bm1, q, bm2, n);
    // qm2 w1 = q (M2 w1)
    mul_commutative(qm2, w1, n);
    mul_scale(w1, q, bm2, n);
    mul_commutative(w1, bm2, n);
    // w2 qm1 = q (M1 w2)
    mul_scale(w2, q, bm1, n);
    mul_commutative(w2, bm1, n);
    mul_commutative(w2, w1, n);
    assert forall|i: int| 0 <= i < n implies
        #[trigger] xx[i] == q * (q * mm[i]) + q * m2w1[i] + q * m1w2[i] + w1w2[i] by {
        assert(xx[i] == poly_mul(qm2, a_, n)[i] + poly_mul(w2, a_, n)[i]);
        assert(poly_mul(qm2, a_, n)[i] == poly_mul(qm2, qm1, n)[i] + poly_mul(qm2, w1, n)[i]);
        assert(poly_mul(w2, a_, n)[i] == poly_mul(w2, qm1, n)[i] + poly_mul(w2, w1, n)[i]);
        assert(poly_mul(qm2, qm1, n)[i] == q * poly_mul(qm2, bm1, n)[i]);
        assert(poly_mul(qm2, bm1, n)[i] == poly_mul(bm1, qm2, n)[i]);
        assert(poly_mul(bm1, qm2, n)[i] == q * mm[i]);
        assert(poly_mul(qm2, w1, n)[i] == poly_mul(w1, qm2, n)[i]);
        assert(poly_mul(w1, qm2, n)[i] == q * poly_mul(w1, bm2, n)[i]);
        assert(poly_mul(w1, bm2, n)[i] == m2w1[i]);
        assert(poly_mul(w2, qm1, n)[i] == q * poly_mul(w2, bm1, n)[i]);
        assert(poly_mul(w2, bm1, n)[i] == m1w2[i]);
        assert(poly_mul(w2, w1, n)[i] == w1w2[i]);
    }
    // Bounds on the products.
    phase_bound(a0, a1, s, n, a, sb);
    phase_bound(c0, c1, s, n, a, sb);
    let kk = 1 + n * sb;
    assert(a * kk >= 0) by (nonlinear_arith) requires a >= 0, kk >= 1;
    assert(t * b1 + t - 1 >= 0 && t * b2 + t - 1 >= 0) by (nonlinear_arith)
        requires t >= 2, b1 >= 0, b2 >= 0;
    big_message_bound(pa, bm1, w1, q, t, n, a * kk, w1b);
    big_message_bound(pc, bm2, w2, q, t, n, a * kk, w2b);
    let mb1 = (t * (a * kk) + w1b) / q;
    let mb2 = (t * (a * kk) + w2b) / q;
    assert(t * (a * kk) + w1b >= 0) by (nonlinear_arith) requires t >= 2, a * kk >= 0, w1b >= 0;
    assert(t * (a * kk) + w2b >= 0) by (nonlinear_arith) requires t >= 2, a * kk >= 0, w2b >= 0;
    vstd::arithmetic::div_mod::lemma_div_pos_is_pos(t * (a * kk) + w1b, q);
    vstd::arithmetic::div_mod::lemma_div_pos_is_pos(t * (a * kk) + w2b, q);
    mul_bound(bm1, w2, n, mb1, w2b);
    mul_bound(bm2, w1, n, mb2, w1b);
    mul_bound(w1, w2, n, w1b, w2b);
    // The new scaled noise.
    let wn = Seq::new(n as nat, |i: int| t * zz[i] - q * mm[i]);
    assert forall|i: int| 0 <= i < n implies abs(#[trigger] wn[i]) <= wb by {
        let (x1, x2, x3, x4) = (m1w2[i], m2w1[i], w1w2[i], ee[i]);
        assert(t * dd[i] == q * zz[i] + ee[i]) by {
            assert(poly_scale(t, dd, n)[i] == poly_add(poly_scale(q, zz, n), ee, n)[i]);
        }
        assert(xx[i] == t * (t * dd[i]));
        assert(xx[i] == q * (q * mm[i]) + q * m2w1[i] + q * m1w2[i] + w1w2[i]);
        assert(q * wn[i] == q * x1 + q * x2 + x3 - t * x4) by (nonlinear_arith)
            requires
                wn[i] == t * zz[i] - q * mm[i],
                t * dd[i] == q * zz[i] + x4,
                t * (t * dd[i]) == q * (q * mm[i]) + q * x2 + q * x1 + x3;
        assert(abs(x1) <= n * mb1 * w2b);
        assert(abs(x2) <= n * mb2 * w1b);
        assert(abs(x3) <= n * w1b * w2b);
        assert(abs(x4) <= q * k2);
        assert(q * (n * mb1 * w2b) <= n * w2b * (t * a * kk + w1b)) by (nonlinear_arith)
            requires q * mb1 <= t * (a * kk) + w1b, n > 0, w2b >= 0;
        assert(q * (n * mb2 * w1b) <= n * w1b * (t * a * kk + w2b)) by (nonlinear_arith)
            requires q * mb2 <= t * (a * kk) + w2b, n > 0, w1b >= 0;
        assert(mul_noise_ok(q, t, n, a, sb, b1, b2, wb));
        assert(q * wb >= n * w2b * (t * a * kk + w1b) + n * w1b * (t * a * kk + w2b)
            + n * w1b * w2b + t * q * k2);
        assert(abs(t * x4) <= t * (q * k2)) by (nonlinear_arith) requires abs(x4) <= q * k2, t > 0;
        assert(q * abs(x1) <= q * (n * mb1 * w2b)) by (nonlinear_arith)
            requires abs(x1) <= n * mb1 * w2b, q > 0;
        assert(q * abs(x2) <= q * (n * mb2 * w1b)) by (nonlinear_arith)
            requires abs(x2) <= n * mb2 * w1b, q > 0;
        assert(q * abs(wn[i]) <= q * wb) by (nonlinear_arith)
            requires
                q * wn[i] == q * x1 + q * x2 + x3 - t * x4,
                q * abs(x1) <= n * w2b * (t * a * kk + w1b),
                q * abs(x2) <= n * w1b * (t * a * kk + w2b),
                abs(x3) <= n * w1b * w2b,
                abs(t * x4) <= t * (q * k2),
                q * wb >= n * w2b * (t * a * kk + w1b) + n * w1b * (t * a * kk + w2b)
                    + n * w1b * w2b + t * q * k2,
                q > 0;
        assert(abs(wn[i]) <= wb) by (nonlinear_arith) requires q * abs(wn[i]) <= q * wb, q > 0;
    }
    assert(scaled(zz, mm, wn, q, t, n));
    from_scaled(zz, mm, wn, q, t, n, wb, b);
    reduce_product(bm1, m1, bm2, m2, t, n);
    phase3_cong(y0, y1, y2, z0, z1, z2, s, q, n);
    encrypts_cong(phase3(y0, y1, y2, s, n), zz, mul_messages(m1, m2, t, n), q, t, n, b);
}

/// The bound used by `NoiseBound::multiply`, before relinearization:
/// 2^33 (b - 1 - K2) >= n (b1 + b2 + 2) (t K (2^32 + 1) + 3 * 2^31), where
/// K = 1 + n S and K2 = 1 + n S + n^2 S^2.
pub(crate) open spec fn mul_bound_formula(t: int, n: int, sb: int, b1: int, b2: int, b: int) -> bool {
    super::bound::mul_formula(t, n, sb, b1, b2, b)
}

/// The extended parts are at most q (1/2 + 2^-33), and both inputs decrypt
/// correctly.
pub(crate) proof fn mul_bound_suffices(q: int, t: int, n: int, a: int, sb: int, b1: int, b2: int, b: int)
    requires
        params(q, t, n), a >= 0, sb >= 0, b1 >= 0, b2 >= 0,
        8589934592 * a <= 4294967297 * q,
        2 * t * (b1 + 1) <= q, 2 * t * (b2 + 1) <= q,
        mul_bound_formula(t, n, sb, b1, b2, b),
    ensures mul_noise_ok(q, t, n, a, sb, b1, b2, t * b - t + 1), t * b >= (t * b - t + 1) + t - 1,
{
    let (w1, w2) = (t * b1 + t - 1, t * b2 + t - 1);
    let k = 1 + n * sb;
    let k2 = 1 + n * sb + n * (n * sb * sb);
    let s1 = b1 + b2 + 2;
    let t_a_k = t * a * k;
    let p12 = w1 * w2;
    assert(n * sb >= 0) by (nonlinear_arith) requires n > 0, sb >= 0;
    assert(n * (n * sb * sb) >= 0) by (nonlinear_arith) requires n > 0, sb >= 0;
    assert(t * b1 >= 0 && t * b2 >= 0) by (nonlinear_arith) requires t > 0, b1 >= 0, b2 >= 0;
    assert(2 * w1 <= q && 2 * w2 <= q) by (nonlinear_arith)
        requires w1 == t * b1 + t - 1, w2 == t * b2 + t - 1, 2 * t * (b1 + 1) <= q, 2 * t * (b2 + 1) <= q;
    assert(w1 + w2 <= t * s1) by (nonlinear_arith)
        requires w1 == t * b1 + t - 1, w2 == t * b2 + t - 1, s1 == b1 + b2 + 2;
    // The terms of the requirement.
    let rhs = n * w2 * (t_a_k + w1) + n * w1 * (t_a_k + w2) + n * w1 * w2 + t * q * k2;
    let x = n * (w1 + w2) * t_a_k;
    assert(rhs == x + 3 * (n * p12) + t * q * k2) by (nonlinear_arith)
        requires rhs == n * w2 * (t_a_k + w1) + n * w1 * (t_a_k + w2) + n * w1 * w2 + t * q * k2,
            x == n * (w1 + w2) * t_a_k, p12 == w1 * w2;
    // 2^33 x <= q t (n s1 t k (2^32 + 1))
    let u = n * (w1 + w2) * (t * k);
    assert(x == u * a) by (nonlinear_arith)
        requires x == n * (w1 + w2) * t_a_k, t_a_k == t * a * k, u == n * (w1 + w2) * (t * k);
    assert(u >= 0) by (nonlinear_arith)
        requires u == n * (w1 + w2) * (t * k), n > 0, w1 >= 0, w2 >= 0, t > 0, k >= 1;
    assert(8589934592 * x <= 4294967297 * (u * q)) by (nonlinear_arith)
        requires x == u * a, 8589934592 * a <= 4294967297 * q, u >= 0;
    let v = n * s1 * (t * k);
    assert(u <= t * v) by (nonlinear_arith)
        requires u == n * (w1 + w2) * (t * k), v == n * s1 * (t * k), w1 + w2 <= t * s1,
            n > 0, t > 0, k >= 1;
    assert(u * q <= q * t * v) by (nonlinear_arith) requires u <= t * v, q > 0;
    // 4 w1 w2 <= q (w1 + w2) <= q t s1
    assert(4 * p12 <= q * (w1 + w2)) by (nonlinear_arith)
        requires p12 == w1 * w2, 2 * w1 <= q, 2 * w2 <= q, w1 >= 0, w2 >= 0;
    assert(q * (w1 + w2) <= q * (t * s1)) by (nonlinear_arith) requires w1 + w2 <= t * s1, q > 0;
    let z = n * s1;
    assert(4 * (n * p12) <= q * t * z) by (nonlinear_arith)
        requires 4 * p12 <= q * (t * s1), z == n * s1, n > 0;
    // Combine: 2^33 rhs <= q t (z (t k (2^32+1) + 3 2^31) + 2^33 k2)
    let y = z * (t * k * 4294967297 + 6442450944);
    assert(y == 4294967297 * v + 6442450944 * z) by (nonlinear_arith)
        requires y == z * (t * k * 4294967297 + 6442450944), v == n * s1 * (t * k), z == n * s1;
    assert(8589934592 * rhs <= q * t * y + 8589934592 * (t * q * k2)) by (nonlinear_arith)
        requires
            rhs == x + 3 * (n * p12) + t * q * k2,
            8589934592 * x <= 4294967297 * (q * t * v),
            4 * (n * p12) <= q * t * z,
            y == 4294967297 * v + 6442450944 * z;
    assert(y == n * (b1 + b2 + 2) * (t * k * 4294967297 + 6442450944)) by (nonlinear_arith)
        requires y == z * (t * k * 4294967297 + 6442450944), z == n * s1, s1 == b1 + b2 + 2;
    assert(y <= 8589934592 * (b - 1 - k2));
    assert(q * t * y <= q * t * (8589934592 * (b - 1 - k2))) by (nonlinear_arith)
        requires y <= 8589934592 * (b - 1 - k2), q > 0, t > 0;
    assert(q * (t * b - t + 1) >= rhs) by (nonlinear_arith)
        requires
            8589934592 * rhs <= q * t * y + 8589934592 * (t * q * k2),
            q * t * y <= q * t * (8589934592 * (b - 1 - k2)),
            q > 0, t > 0;
}

} // verus!
