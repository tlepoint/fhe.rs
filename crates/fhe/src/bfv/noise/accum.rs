//! The product accumulator: a sum of tensor products, scaled by t / q and
//! rounded once.
//!
//! This module only contains proofs.

#![cfg(verus_keep_ghost)]
// Cargo Verus also checks an erased Rust view, where proof imports are unused.
#![allow(unused_imports)]

use super::mul::*;
use super::ring::*;
use super::rules::*;
use vstd::arithmetic::div_mod::{lemma_fundamental_div_mod, lemma_mod_bound};
use vstd::prelude::*;

verus! {

/// Each coefficient of q z is within c q of t d.
pub(crate) open spec fn approx_rounds(d: Seq<int>, z: Seq<int>, q: int, t: int, n: int, c: int) -> bool {
    &&& is_poly(z, n)
    &&& forall|i: int| 0 <= i < n ==> abs(t * #[trigger] d[i] - q * z[i]) <= c * q
}

/// The rounding of t d / q to the nearest integer.
pub(crate) open spec fn round_poly(d: Seq<int>, q: int, t: int, n: int) -> Seq<int> {
    Seq::new(n as nat, |i: int| (2 * t * d[i] + q) / (2 * q))
}

/// `round_poly` rounds, so each product has an exact rounding that
/// `rule_mul` applies to.
pub(crate) proof fn round_poly_rounds(d: Seq<int>, q: int, t: int, n: int)
    requires q > 0, n > 0, is_poly(d, n),
    ensures rounds(d, round_poly(d, q, t, n), q, t, n),
        approx_rounds(d, round_poly(d, q, t, n), q, t, n, 1),
{
    let z = round_poly(d, q, t, n);
    assert forall|i: int| 0 <= i < n implies abs(t * #[trigger] d[i] - q * z[i]) <= q by {
        let x = 2 * t * d[i] + q;
        lemma_fundamental_div_mod(x, 2 * q);
        lemma_mod_bound(x, 2 * q);
        let r = x % (2 * q);
        assert(x == 2 * q * z[i] + r);
        assert(abs(t * d[i] - q * z[i]) <= q) by (nonlinear_arith)
            requires x == 2 * q * z[i] + r, 0 <= r < 2 * q, x == 2 * t * d[i] + q, q > 0;
    }
    assert(approx_rounds(d, z, q, t, n, 1)) by {
        assert forall|i: int| 0 <= i < n implies abs(t * #[trigger] d[i] - q * z[i]) <= 1 * q by {}
    }
}

/// Adding a product rounded exactly adds one to the rounding error.
pub(crate) proof fn approx_rounds_add(
    da: Seq<int>, za: Seq<int>, ca: int, db: Seq<int>, zb: Seq<int>, q: int, t: int, n: int,
)
    requires n > 0, is_poly(da, n), is_poly(db, n), is_poly(za, n),
        approx_rounds(da, za, q, t, n, ca), rounds(db, zb, q, t, n),
    ensures approx_rounds(poly_add(da, db, n), poly_add(za, zb, n), q, t, n, ca + 1),
{
    let d = poly_add(da, db, n);
    let z = poly_add(za, zb, n);
    assert forall|i: int| 0 <= i < n implies abs(t * #[trigger] d[i] - q * z[i]) <= (ca + 1) * q by {
        assert(abs(t * da[i] - q * za[i]) <= ca * q);
        assert(abs(t * db[i] - q * zb[i]) <= q);
        assert(t * d[i] - q * z[i] == (t * da[i] - q * za[i]) + (t * db[i] - q * zb[i]))
            by (nonlinear_arith) requires d[i] == da[i] + db[i], z[i] == za[i] + zb[i];
        assert((ca + 1) * q == ca * q + q) by (nonlinear_arith);
    }
}

/// Adding a bounded polynomial to a phase adds its bound to the noise.
pub(crate) proof fn encrypts_add_noise(ph: Seq<int>, r: Seq<int>, m: Seq<int>, q: int, t: int, n: int, b: int, rb: int)
    requires params(q, t, n), is_poly(ph, n), is_poly(r, n), bounded(r, n, rb),
        encrypts(ph, m, q, t, n, b),
    ensures encrypts(poly_add(ph, r, n), m, q, t, n, b + rb),
{
    noise_witness(ph, m, q, t, n);
    let v = noise(ph, m, q, t, n);
    let en = encode(m, q, t, n);
    let ph2 = poly_add(ph, r, n);
    assert forall|i: int| 0 <= i < n implies
        cong(#[trigger] ph2[i], poly_add(en, poly_add(v, r, n), n)[i], q) by {
        assert(cong(ph[i], en[i] + v[i], q));
        cong_witness(ph[i], en[i] + v[i], q);
        let j = (ph[i] - (en[i] + v[i])) / q;
        assert(ph2[i] == en[i] + (v[i] + r[i]) + q * j) by (nonlinear_arith)
            requires ph[i] == en[i] + v[i] + q * j, ph2[i] == ph[i] + r[i];
        cong_from_witness(ph2[i], en[i] + (v[i] + r[i]), q, j);
    }
    bounded_add(v, r, n, b, rb);
    encrypts_from_witness(ph2, m, poly_add(v, r, n), q, t, n, b + rb);
}

/// The phase of a three-part ciphertext with parts of at most a.
pub(crate) proof fn phase3_bound(a0: Seq<int>, a1: Seq<int>, a2: Seq<int>, s: Seq<int>, n: int, a: int, sb: int)
    requires is_poly(a0, n), is_poly(a1, n), is_poly(a2, n), is_poly(s, n),
        bounded(a0, n, a), bounded(a1, n, a), bounded(a2, n, a), bounded(s, n, sb), a >= 0, sb >= 0,
    ensures bounded(phase3(a0, a1, a2, s, n), n, a * (1 + n * sb + n * (n * sb * sb))),
{
    phase_bound(a0, a1, s, n, a, sb);
    mul_bound(s, s, n, sb, sb);
    assert(n * sb * sb >= 0) by (nonlinear_arith) requires n > 0, sb >= 0;
    mul_bound(a2, poly_mul(s, s, n), n, a, n * sb * sb);
    bounded_add(phase(a0, a1, s, n), poly_mul(a2, poly_mul(s, s, n), n), n,
        a * (1 + n * sb), n * a * (n * sb * sb));
    assert(a * (1 + n * sb) + n * a * (n * sb * sb) == a * (1 + n * sb + n * (n * sb * sb)))
        by (nonlinear_arith);
}

/// The accumulator rounds the sum d once to z. If z' is within c q of t d and
/// its phase encrypts m with noise at most b, the phase of z encrypts m with
/// noise at most b + (c + 1) K2, with K2 = 1 + n S + n^2 S^2.
pub(crate) proof fn rule_accumulate(
    d0: Seq<int>, d1: Seq<int>, d2: Seq<int>,
    y0: Seq<int>, y1: Seq<int>, y2: Seq<int>,
    z0: Seq<int>, z1: Seq<int>, z2: Seq<int>,
    m: Seq<int>, b: int, c: int, s: Seq<int>, q: int, t: int, n: int, sb: int,
)
    requires
        params(q, t, n), c >= 0, sb >= 0,
        is_poly(d0, n), is_poly(d1, n), is_poly(d2, n), is_poly(s, n), bounded(s, n, sb),
        approx_rounds(d0, y0, q, t, n, c), approx_rounds(d1, y1, q, t, n, c),
        approx_rounds(d2, y2, q, t, n, c),
        rounds(d0, z0, q, t, n), rounds(d1, z1, q, t, n), rounds(d2, z2, q, t, n),
        encrypts(phase3(y0, y1, y2, s, n), m, q, t, n, b),
    ensures
        encrypts(phase3(z0, z1, z2, s, n), m, q, t, n, b + (c + 1) * (1 + n * sb + n * (n * sb * sb))),
{
    let e0 = poly_sub(z0, y0, n);
    let e1 = poly_sub(z1, y1, n);
    let e2 = poly_sub(z2, y2, n);
    assert forall|d: Seq<int>, y: Seq<int>, z: Seq<int>|
        #![trigger approx_rounds(d, y, q, t, n, c), rounds(d, z, q, t, n)]
        is_poly(d, n) && approx_rounds(d, y, q, t, n, c) && rounds(d, z, q, t, n)
        implies bounded(poly_sub(z, y, n), n, c + 1) && is_poly(poly_sub(z, y, n), n) by {
        let e = poly_sub(z, y, n);
        assert forall|i: int| 0 <= i < n implies abs(#[trigger] e[i]) <= c + 1 by {
            assert(abs(t * d[i] - q * y[i]) <= c * q);
            assert(abs(t * d[i] - q * z[i]) <= q);
            assert(e[i] == z[i] + -1 * y[i]);
            assert(abs(q * e[i]) <= (c + 1) * q) by (nonlinear_arith)
                requires abs(t * d[i] - q * y[i]) <= c * q, abs(t * d[i] - q * z[i]) <= q,
                    e[i] == z[i] + -1 * y[i];
            assert(abs(e[i]) <= c + 1) by (nonlinear_arith)
                requires abs(q * e[i]) <= (c + 1) * q, q > 0;
        }
    }
    let k2 = 1 + n * sb + n * (n * sb * sb);
    phase3_bound(e0, e1, e2, s, n, c + 1, sb);
    encrypts_add_noise(phase3(y0, y1, y2, s, n), phase3(e0, e1, e2, s, n), m, q, t, n, b, (c + 1) * k2);
    phase3_add(y0, y1, y2, e0, e1, e2, s, n);
    assert(poly_add(y0, e0, n) == z0);
    assert(poly_add(y1, e1, n) == z1);
    assert(poly_add(y2, e2, n) == z2);
}

} // verus!
