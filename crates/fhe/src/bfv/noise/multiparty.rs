//! The aggregation of multiparty key switching and decryption shares.
//!
//! This module only contains proofs.

#![cfg(verus_keep_ghost)]
// Cargo Verus also checks an erased Rust view, where proof imports are unused.
#![allow(unused_imports)]

use super::accum::*;
use super::mul::*;
use super::ring::*;
use super::rules::*;
use vstd::prelude::*;

verus! {

/// The sum of the first k polynomials of es.
pub(crate) open spec fn poly_sum(es: Seq<Seq<int>>, k: int, n: int) -> Seq<int>
    decreases k,
{
    if k <= 0 { zero(n) } else { poly_add(poly_sum(es, k - 1, n), es[k - 1], n) }
}

/// A sum of k polynomials of at most f is at most k f.
pub(crate) proof fn poly_sum_bound(es: Seq<Seq<int>>, k: int, n: int, f: int)
    requires n > 0, k >= 0, f >= 0,
        forall|i: int| 0 <= i < k ==> is_poly(#[trigger] es[i], n) && bounded(es[i], n, f),
    ensures is_poly(poly_sum(es, k, n), n), bounded(poly_sum(es, k, n), n, k * f),
    decreases k,
{
    if k == 0 {
        assert forall|i: int| 0 <= i < n implies abs(#[trigger] zero(n)[i]) <= 0 * f by {}
    } else {
        poly_sum_bound(es, k - 1, n, f);
        assert(is_poly(es[k - 1], n) && bounded(es[k - 1], n, f));
        bounded_add(poly_sum(es, k - 1, n), es[k - 1], n, (k - 1) * f, f);
        assert((k - 1) * f + f == k * f) by (nonlinear_arith);
    }
}

/// Adding an encryption of zero adds its noise, without the rounding of a
/// general addition.
pub(crate) proof fn rule_add_zero(
    ph1: Seq<int>, m: Seq<int>, b1: int, ph2: Seq<int>, b2: int, ph: Seq<int>, q: int, t: int, n: int,
)
    requires params(q, t, n), is_poly(ph, n),
        encrypts(ph1, m, q, t, n, b1), encrypts(ph2, zero(n), q, t, n, b2),
        cong_poly(ph, poly_add(ph1, ph2, n), q, n),
    ensures encrypts(ph, m, q, t, n, b1 + b2),
{
    noise_witness(ph2, zero(n), q, t, n);
    let v2 = noise(ph2, zero(n), q, t, n);
    let en0 = encode(zero(n), q, t, n);
    assert forall|i: int| 0 <= i < n implies #[trigger] en0[i] == 0 by {
        assert(q * zero(n)[i] == 0);
        assert(0int / t == 0);
    }
    let sum = poly_add(ph1, v2, n);
    encrypts_add_noise(ph1, v2, m, q, t, n, b1, b2);
    assert forall|i: int| 0 <= i < n implies cong(#[trigger] ph[i], sum[i], q) by {
        assert(cong(ph[i], ph1[i] + ph2[i], q));
        assert(cong(ph2[i], en0[i] + v2[i], q));
        cong_witness(ph[i], ph1[i] + ph2[i], q);
        cong_witness(ph2[i], en0[i] + v2[i], q);
        let (j1, j2) = ((ph[i] - (ph1[i] + ph2[i])) / q, (ph2[i] - (en0[i] + v2[i])) / q);
        assert(ph[i] == ph1[i] + v2[i] + q * (j1 + j2)) by (nonlinear_arith)
            requires ph[i] == ph1[i] + ph2[i] + q * j1, ph2[i] == en0[i] + v2[i] + q * j2, en0[i] == 0;
        cong_from_witness(ph[i], sum[i], q, j1 + j2);
    }
    encrypts_cong(ph, sum, m, q, t, n, b1 + b2);
}

/// Secret key switching from s to s2, and decryption with s2 = 0: the
/// aggregated share h is c1 (s - s2) plus the parties' noise e, and the
/// output is (c0 + h, c1).
pub(crate) proof fn rule_secret_key_switch(
    c0: Seq<int>, c1: Seq<int>, m: Seq<int>, b: int, s: Seq<int>, s2: Seq<int>,
    h: Seq<int>, e: Seq<int>, eb: int, o0: Seq<int>, q: int, t: int, n: int,
)
    requires params(q, t, n),
        is_poly(c0, n), is_poly(c1, n), is_poly(s, n), is_poly(s2, n), is_poly(h, n),
        is_poly(e, n), is_poly(o0, n), bounded(e, n, eb),
        encrypts(phase(c0, c1, s, n), m, q, t, n, b),
        cong_poly(h, poly_add(poly_mul(c1, poly_sub(s, s2, n), n), e, n), q, n),
        cong_poly(o0, poly_add(c0, h, n), q, n),
    ensures encrypts(phase(o0, c1, s2, n), m, q, t, n, b + eb),
{
    let ph = phase(c0, c1, s, n);
    let target = poly_add(ph, e, n);
    encrypts_add_noise(ph, e, m, q, t, n, b, eb);
    let d = poly_sub(s, s2, n);
    mul_distributive(c1, d, s2, n);
    assert(poly_add(d, s2, n) =~= s);
    let out = phase(o0, c1, s2, n);
    let c1d = poly_mul(c1, d, n);
    let c1s2 = poly_mul(c1, s2, n);
    let c1s = poly_mul(c1, s, n);
    assert forall|i: int| 0 <= i < n implies cong(#[trigger] out[i], target[i], q) by {
        assert(cong(h[i], c1d[i] + e[i], q));
        assert(cong(o0[i], c0[i] + h[i], q));
        assert(c1s[i] == c1d[i] + c1s2[i]);
        cong_witness(h[i], c1d[i] + e[i], q);
        cong_witness(o0[i], c0[i] + h[i], q);
        let (j1, j2) = ((h[i] - (c1d[i] + e[i])) / q, (o0[i] - (c0[i] + h[i])) / q);
        assert(out[i] == target[i] + q * (j1 + j2)) by (nonlinear_arith)
            requires h[i] == c1d[i] + e[i] + q * j1, o0[i] == c0[i] + h[i] + q * j2,
                out[i] == o0[i] + c1s2[i], target[i] == c0[i] + c1s[i] + e[i],
                c1s[i] == c1d[i] + c1s2[i];
        cong_from_witness(out[i], target[i], q, j1 + j2);
    }
    encrypts_cong(out, target, m, q, t, n, b + eb);
}

/// Public key switching to the key s2 of a public key (p0, p1): the
/// aggregated shares are c1 s plus an encryption (z0, z1) of zero under s2,
/// and the output is (c0 + c1 s + z0, z1). The bound of (z0, z1) follows from
/// `rule_encrypt_public_key` with the sums of the parties' u, e0 and e1.
pub(crate) proof fn rule_public_key_switch(
    c0: Seq<int>, c1: Seq<int>, m: Seq<int>, b: int, s: Seq<int>, s2: Seq<int>,
    z0: Seq<int>, z1: Seq<int>, zb: int, o0: Seq<int>, o1: Seq<int>, q: int, t: int, n: int,
)
    requires params(q, t, n),
        is_poly(c0, n), is_poly(c1, n), is_poly(s, n), is_poly(s2, n), is_poly(z0, n),
        is_poly(z1, n), is_poly(o0, n), is_poly(o1, n),
        encrypts(phase(c0, c1, s, n), m, q, t, n, b),
        encrypts(phase(z0, z1, s2, n), zero(n), q, t, n, zb),
        cong_poly(o0, poly_add(phase(c0, c1, s, n), z0, n), q, n),
        cong_poly(o1, z1, q, n),
    ensures encrypts(phase(o0, o1, s2, n), m, q, t, n, b + zb),
{
    let ph1 = phase(c0, c1, s, n);
    let ph2 = phase(z0, z1, s2, n);
    let out = phase(o0, o1, s2, n);
    cong_poly_mul(o1, z1, s2, q, n);
    mul_commutative(s2, o1, n);
    mul_commutative(s2, z1, n);
    let o1s = poly_mul(o1, s2, n);
    let z1s = poly_mul(z1, s2, n);
    assert forall|i: int| 0 <= i < n implies cong(#[trigger] out[i], poly_add(ph1, ph2, n)[i], q) by {
        assert(cong(o0[i], ph1[i] + z0[i], q));
        assert(cong(o1s[i], z1s[i], q));
        cong_witness(o0[i], ph1[i] + z0[i], q);
        cong_witness(o1s[i], z1s[i], q);
        let (j1, j2) = ((o0[i] - (ph1[i] + z0[i])) / q, (o1s[i] - z1s[i]) / q);
        assert(out[i] == ph1[i] + ph2[i] + q * (j1 + j2)) by (nonlinear_arith)
            requires o0[i] == ph1[i] + z0[i] + q * j1, o1s[i] == z1s[i] + q * j2,
                out[i] == o0[i] + o1s[i], ph2[i] == z0[i] + z1s[i];
        cong_from_witness(out[i], poly_add(ph1, ph2, n)[i], q, j1 + j2);
    }
    rule_add_zero(ph1, m, b, ph2, zb, out, q, t, n);
}

} // verus!

verus! {

/// The collective relinearization key of the multiparty protocol: with the
/// sums S, U of the parties' secret and ephemeral keys and E0, ..., E3 of
/// their errors, round one aggregates h0 = -U a + g S + E0 and
/// h1 = S a + E1, and the key component is (S h0 + E2 + (U - S) h1 + E3, h1).
/// Its phase under S is g S^2 plus S E0 + U E1 + E2 + E3.
pub(crate) proof fn rule_collective_key(
    s: Seq<int>, u: Seq<int>, a: Seq<int>, g: int,
    e0: Seq<int>, e1: Seq<int>, e2: Seq<int>, e3: Seq<int>, n: int,
)
    requires n > 0, is_poly(s, n), is_poly(u, n), is_poly(a, n),
        is_poly(e0, n), is_poly(e1, n), is_poly(e2, n), is_poly(e3, n),
    ensures ({
        let h0 = poly_add(poly_add(poly_neg(poly_mul(u, a, n), n), poly_scale(g, s, n), n), e0, n);
        let h1 = poly_add(poly_mul(s, a, n), e1, n);
        let c0 = poly_add(poly_add(poly_add(poly_mul(s, h0, n), e2, n),
            poly_mul(poly_sub(u, s, n), h1, n), n), e3, n);
        let e = poly_add(poly_add(poly_add(poly_mul(s, e0, n), poly_mul(u, e1, n), n), e2, n), e3, n);
        phase(c0, h1, s, n) == poly_add(poly_scale(g, poly_mul(s, s, n), n), e, n)
    }),
{
    let ua = poly_mul(u, a, n);
    let sa = poly_mul(s, a, n);
    let h0 = poly_add(poly_add(poly_neg(ua, n), poly_scale(g, s, n), n), e0, n);
    let h1 = poly_add(sa, e1, n);
    let d = poly_sub(u, s, n);
    let c0 = poly_add(poly_add(poly_add(poly_mul(s, h0, n), e2, n), poly_mul(d, h1, n), n), e3, n);
    let e = poly_add(poly_add(poly_add(poly_mul(s, e0, n), poly_mul(u, e1, n), n), e2, n), e3, n);
    // s h0 = -(s (u a)) + g (s s) + s e0.
    mul_distributive(s, poly_add(poly_neg(ua, n), poly_scale(g, s, n), n), e0, n);
    mul_distributive(s, poly_neg(ua, n), poly_scale(g, s, n), n);
    mul_scale(s, -1, ua, n);
    mul_scale(s, g, s, n);
    // d h1 + h1 s = h1 (d + s) = h1 u = u h1 = u (s a) + u e1.
    mul_commutative(d, h1, n);
    mul_commutative(h1, s, n);
    mul_distributive(h1, d, s, n);
    assert(poly_add(d, s, n) =~= u);
    mul_commutative(h1, u, n);
    mul_distributive(u, sa, e1, n);
    // s (u a) = (s u) a = (u s) a = u (s a).
    mul_associative(s, u, a, n);
    mul_commutative(s, u, n);
    mul_associative(u, s, a, n);
    let x = poly_mul(s, ua, n);
    assert(poly_mul(u, sa, n) == x);
    let sh0 = poly_mul(s, h0, n);
    let dh1 = poly_mul(d, h1, n);
    let h1s = poly_mul(h1, s, n);
    let uh1 = poly_mul(u, h1, n);
    let ss = poly_mul(s, s, n);
    let se0 = poly_mul(s, e0, n);
    let u_e1 = poly_mul(u, e1, n);
    assert forall|i: int| 0 <= i < n implies #[trigger] phase(c0, h1, s, n)[i]
        == poly_add(poly_scale(g, ss, n), e, n)[i] by {
        assert(sh0[i] == -x[i] + g * ss[i] + se0[i]);
        assert(dh1[i] + h1s[i] == uh1[i]);
        assert(uh1[i] == x[i] + u_e1[i]);
    }
    assert(phase(c0, h1, s, n) =~= poly_add(poly_scale(g, ss, n), e, n));
}

/// The error of the collective key is at most n S E0 + n U E1 + E2 + E3.
pub(crate) proof fn collective_key_error(
    s: Seq<int>, u: Seq<int>, e0: Seq<int>, e1: Seq<int>, e2: Seq<int>, e3: Seq<int>, n: int,
    sb: int, ub: int, eb: int,
)
    requires n > 0, sb >= 0, ub >= 0, eb >= 0,
        is_poly(s, n), is_poly(u, n), is_poly(e0, n), is_poly(e1, n), is_poly(e2, n), is_poly(e3, n),
        bounded(s, n, sb), bounded(u, n, ub),
        bounded(e0, n, eb), bounded(e1, n, eb), bounded(e2, n, eb), bounded(e3, n, eb),
    ensures bounded(poly_add(poly_add(poly_add(poly_mul(s, e0, n), poly_mul(u, e1, n), n), e2, n), e3, n),
        n, n * sb * eb + n * ub * eb + eb + eb),
{
    mul_bound(s, e0, n, sb, eb);
    mul_bound(u, e1, n, ub, eb);
    bounded_add(poly_mul(s, e0, n), poly_mul(u, e1, n), n, n * sb * eb, n * ub * eb);
    bounded_add(poly_add(poly_mul(s, e0, n), poly_mul(u, e1, n), n), e2, n, n * sb * eb + n * ub * eb, eb);
    bounded_add(poly_add(poly_add(poly_mul(s, e0, n), poly_mul(u, e1, n), n), e2, n), e3, n,
        n * sb * eb + n * ub * eb + eb, eb);
}

} // verus!
