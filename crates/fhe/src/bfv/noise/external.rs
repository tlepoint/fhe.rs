//! RGSW external products and monomial multiplication, used by expansion.
//!
//! This module only contains proofs.

#![cfg(verus_keep_ghost)]
// Cargo Verus also checks an erased Rust view, where proof imports are unused.
#![allow(unused_imports)]

use super::ring::*;
use super::rules::*;
use vstd::prelude::*;

verus! {

/// The polynomial sign * X^k.
pub(crate) open spec fn monomial(k: int, sign: int, n: int) -> Seq<int> {
    Seq::new(n as nat, |i: int| if i == k { sign } else { 0 })
}

/// A monomial with coefficient 1 or -1 has l1 norm 1, so multiplying by it
/// costs B -> B + 1 (by `rule_mul_plaintext`).
pub(crate) proof fn l1_monomial(k: int, sign: int, n: int)
    requires 0 <= k < n, sign == 1 || sign == -1,
    ensures is_poly(monomial(k, sign, n), n), l1(monomial(k, sign, n), n) == 1,
{
    let p = monomial(k, sign, n);
    let f = |i: int| abs(p[i]);
    sum_split(f, 0, k, n);
    sum_zero(f, 0, k);
    sum_first(f, k, n);
    sum_zero(f, k + 1, n);
    assert(f(k) == 1);
}

/// The RGSW external product: the ciphertext parts c0 and c1 are key
/// switched with keys for p and p s, whose key switching add noise r and r'
/// (by `rule_key_switch`), and the results are added. The output encrypts
/// p m with noise at most |p|_1 (b + 1) + rb + rb'.
pub(crate) proof fn rule_external_product(
    c0: Seq<int>, c1: Seq<int>, m: Seq<int>, b: int, p: Seq<int>, s: Seq<int>,
    v0: Seq<int>, v1: Seq<int>, r: Seq<int>, rb: int,
    w0: Seq<int>, w1: Seq<int>, r2: Seq<int>, rb2: int,
    o0: Seq<int>, o1: Seq<int>, q: int, t: int, n: int,
)
    requires
        params(q, t, n), b >= 0,
        is_poly(c0, n), is_poly(c1, n), is_poly(p, n), is_poly(s, n),
        is_poly(v0, n), is_poly(v1, n), is_poly(w0, n), is_poly(w1, n),
        is_poly(r, n), is_poly(r2, n), is_poly(o0, n), is_poly(o1, n),
        encrypts(phase(c0, c1, s, n), m, q, t, n, b),
        bounded(r, n, rb), bounded(r2, n, rb2),
        cong_poly(phase(v0, v1, s, n), poly_add(poly_mul(c0, p, n), r, n), q, n),
        cong_poly(phase(w0, w1, s, n), poly_add(poly_mul(c1, poly_mul(p, s, n), n), r2, n), q, n),
        cong_poly(o0, poly_add(v0, w0, n), q, n), cong_poly(o1, poly_add(v1, w1, n), q, n),
    ensures
        encrypts(phase(o0, o1, s, n), mul_messages(p, m, t, n), q, t, n,
            l1(p, n) * (b + 1) + rb + rb2),
{
    let x0 = poly_mul(p, c0, n);
    let x1 = poly_mul(p, c1, n);
    cong_poly_refl(x0, q, n);
    cong_poly_refl(x1, q, n);
    rule_mul_plaintext(c0, c1, m, b, p, x0, x1, s, q, t, n);
    let mm = mul_messages(p, m, t, n);
    let lb = l1(p, n) * (b + 1);
    let px = phase(x0, x1, s, n);
    noise_witness(px, mm, q, t, n);
    let v = noise(px, mm, q, t, n);
    let en = encode(mm, q, t, n);
    // x1 s = (p c1) s = (c1 p) s = c1 (p s), and x0 = c0 p.
    mul_commutative(p, c1, n);
    mul_associative(c1, p, s, n);
    mul_commutative(p, c0, n);
    assert(poly_mul(x1, s, n) == poly_mul(c1, poly_mul(p, s, n), n));
    let c1ps = poly_mul(c1, poly_mul(p, s, n), n);
    let c0p = poly_mul(c0, p, n);
    phase_add(v0, v1, w0, w1, s, n);
    phase_cong(o0, o1, poly_add(v0, w0, n), poly_add(v1, w1, n), s, q, n);
    let po = phase(o0, o1, s, n);
    let pv = phase(v0, v1, s, n);
    let pw = phase(w0, w1, s, n);
    let rr = poly_add(r, r2, n);
    assert forall|i: int| 0 <= i < n implies
        cong(#[trigger] po[i], poly_add(en, poly_add(v, rr, n), n)[i], q) by {
        assert(cong(po[i], phase(poly_add(v0, w0, n), poly_add(v1, w1, n), s, n)[i], q));
        assert(phase(poly_add(v0, w0, n), poly_add(v1, w1, n), s, n)[i] == pv[i] + pw[i]);
        assert(cong(pv[i], c0p[i] + r[i], q));
        assert(cong(pw[i], c1ps[i] + r2[i], q));
        assert(cong(px[i], en[i] + v[i], q));
        assert(px[i] == c0p[i] + c1ps[i]);
        cong_witness(po[i], pv[i] + pw[i], q);
        cong_witness(pv[i], c0p[i] + r[i], q);
        cong_witness(pw[i], c1ps[i] + r2[i], q);
        cong_witness(px[i], en[i] + v[i], q);
        let (j1, j2, j3, j4) = ((po[i] - (pv[i] + pw[i])) / q, (pv[i] - (c0p[i] + r[i])) / q,
            (pw[i] - (c1ps[i] + r2[i])) / q, (px[i] - (en[i] + v[i])) / q);
        assert(po[i] == en[i] + (v[i] + (r[i] + r2[i])) + q * (j1 + j2 + j3 + j4))
            by (nonlinear_arith)
            requires
                po[i] == pv[i] + pw[i] + q * j1,
                pv[i] == c0p[i] + r[i] + q * j2,
                pw[i] == c1ps[i] + r2[i] + q * j3,
                px[i] == en[i] + v[i] + q * j4,
                px[i] == c0p[i] + c1ps[i];
        cong_from_witness(po[i], en[i] + (v[i] + (r[i] + r2[i])), q, j1 + j2 + j3 + j4);
    }
    bounded_add(r, r2, n, rb, rb2);
    bounded_add(v, rr, n, lb, rb + rb2);
    encrypts_from_witness(po, mm, poly_add(v, rr, n), q, t, n, lb + (rb + rb2));
}

} // verus!
