//! Key switching with a digit decomposition, relinearization and modulus
//! switching. Key switching covers both RNS digits and the bit decomposition
//! used for a single modulus, with a key at a higher level than the
//! ciphertext.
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

// ---------------------------------------------------------------------------
// Sums of polynomials
// ---------------------------------------------------------------------------

/// sum_{i < k} d_i c_i.
pub(crate) open spec fn dot(d: Seq<Seq<int>>, c: Seq<Seq<int>>, k: int, n: int) -> Seq<int>
    decreases k,
{
    if k <= 0 { zero(n) } else { poly_add(dot(d, c, k - 1, n), poly_mul(d[k - 1], c[k - 1], n), n) }
}

/// sum_{i < k} g_i d_i, for integers g_i.
pub(crate) open spec fn combine(g: Seq<int>, d: Seq<Seq<int>>, k: int, n: int) -> Seq<int>
    decreases k,
{
    if k <= 0 { zero(n) } else { poly_add(combine(g, d, k - 1, n), poly_scale(g[k - 1], d[k - 1], n), n) }
}

pub(crate) open spec fn all_polys(d: Seq<Seq<int>>, k: int, n: int) -> bool {
    d.len() >= k && forall|i: int| 0 <= i < k ==> is_poly(#[trigger] d[i], n)
}

pub(crate) open spec fn all_bounded(d: Seq<Seq<int>>, k: int, n: int, b: int) -> bool {
    forall|i: int| 0 <= i < k ==> bounded(#[trigger] d[i], n, b)
}

proof fn dot_len(d: Seq<Seq<int>>, c: Seq<Seq<int>>, k: int, n: int)
    requires n > 0,
    ensures is_poly(dot(d, c, k, n), n),
    decreases k,
{
    if k > 0 { dot_len(d, c, k - 1, n); }
}

proof fn combine_len(g: Seq<int>, d: Seq<Seq<int>>, k: int, n: int)
    requires n > 0,
    ensures is_poly(combine(g, d, k, n), n),
    decreases k,
{
    if k > 0 { combine_len(g, d, k - 1, n); }
}

/// The phases of the dot products are the dot product of the phases.
proof fn dot_phase(d: Seq<Seq<int>>, k0: Seq<Seq<int>>, k1: Seq<Seq<int>>, s: Seq<int>, k: int, n: int)
    requires n > 0, k >= 0, is_poly(s, n), all_polys(d, k, n), all_polys(k0, k, n), all_polys(k1, k, n),
    ensures phase(dot(d, k0, k, n), dot(d, k1, k, n), s, n)
        == dot(d, Seq::new(k as nat, |i: int| phase(k0[i], k1[i], s, n)), k, n),
    decreases k,
{
    let ph = Seq::new(k as nat, |i: int| phase(k0[i], k1[i], s, n));
    if k == 0 {
        mul_commutative(zero(n), s, n);
        mul_bound_l1(s, zero(n), n, 0);
        assert forall|j: int| 0 <= j < n implies #[trigger] poly_mul(zero(n), s, n)[j] == 0 by {
            assert(abs(poly_mul(s, zero(n), n)[j]) <= l1(s, n) * 0);
        }
        assert(phase(zero(n), zero(n), s, n) =~= zero(n));
    } else {
        dot_phase(d, k0, k1, s, k - 1, n);
        let ph1 = Seq::new((k - 1) as nat, |i: int| phase(k0[i], k1[i], s, n));
        // dot over the first k - 1 phases does not depend on the sequence's length.
        dot_prefix(d, ph1, ph, k - 1, n);
        dot_len(d, k0, k - 1, n);
        dot_len(d, k1, k - 1, n);
        let (di, a, b) = (d[k - 1], k0[k - 1], k1[k - 1]);
        phase_add(dot(d, k0, k - 1, n), dot(d, k1, k - 1, n), poly_mul(di, a, n), poly_mul(di, b, n), s, n);
        // d a + (d b) s = d (a + b s)
        mul_associative(di, b, s, n);
        mul_distributive(di, a, poly_mul(b, s, n), n);
        assert(ph[k - 1] == phase(a, b, s, n));
    }
}

/// dot only reads the first k entries.
proof fn dot_prefix(d: Seq<Seq<int>>, c1: Seq<Seq<int>>, c2: Seq<Seq<int>>, k: int, n: int)
    requires forall|i: int| 0 <= i < k ==> #[trigger] c1[i] == c2[i],
    ensures dot(d, c1, k, n) == dot(d, c2, k, n),
    decreases k,
{
    if k > 0 { dot_prefix(d, c1, c2, k - 1, n); }
}

/// Congruent factors give congruent dot products.
proof fn dot_cong(d: Seq<Seq<int>>, c1: Seq<Seq<int>>, c2: Seq<Seq<int>>, k: int, q: int, n: int)
    requires n > 0, q > 0, k >= 0, all_polys(d, k, n), all_polys(c1, k, n), all_polys(c2, k, n),
        forall|i: int| 0 <= i < k ==> cong_poly(#[trigger] c1[i], c2[i], q, n),
    ensures cong_poly(dot(d, c1, k, n), dot(d, c2, k, n), q, n),
    decreases k,
{
    if k == 0 {
        cong_poly_refl(zero(n), q, n);
    } else {
        dot_cong(d, c1, c2, k - 1, q, n);
        dot_len(d, c1, k - 1, n);
        dot_len(d, c2, k - 1, n);
        assert(cong_poly(c1[k - 1], c2[k - 1], q, n));
        cong_poly_mul(c1[k - 1], c2[k - 1], d[k - 1], q, n);
        cong_poly_add(dot(d, c1, k - 1, n), dot(d, c2, k - 1, n),
            poly_mul(d[k - 1], c1[k - 1], n), poly_mul(d[k - 1], c2[k - 1], n), q, n);
    }
}

/// |sum d_i e_i| <= k n D B.
proof fn dot_bound(d: Seq<Seq<int>>, e: Seq<Seq<int>>, k: int, n: int, db: int, be: int)
    requires n > 0, k >= 0, db >= 0, be >= 0, all_polys(d, k, n), all_polys(e, k, n),
        all_bounded(d, k, n, db), all_bounded(e, k, n, be),
    ensures bounded(dot(d, e, k, n), n, k * (n * db * be)),
    decreases k,
{
    if k == 0 {
        assert(bounded(zero(n), n, 0));
    } else {
        dot_bound(d, e, k - 1, n, db, be);
        dot_len(d, e, k - 1, n);
        assert(bounded(d[k - 1], n, db) && bounded(e[k - 1], n, be));
        mul_bound(d[k - 1], e[k - 1], n, db, be);
        bounded_add(dot(d, e, k - 1, n), poly_mul(d[k - 1], e[k - 1], n), n,
            (k - 1) * (n * db * be), n * db * be);
        assert((k - 1) * (n * db * be) + n * db * be == k * (n * db * be)) by (nonlinear_arith);
    }
}

/// sum_i d_i (e_i + g_i p f) = sum_i d_i e_i + p f sum_i g_i d_i.
proof fn dot_key(d: Seq<Seq<int>>, e: Seq<Seq<int>>, g: Seq<int>, p: int, f: Seq<int>, k: int, n: int)
    requires n > 0, k >= 0, is_poly(f, n), all_polys(d, k, n), all_polys(e, k, n), g.len() >= k,
    ensures dot(d, Seq::new(k as nat, |i: int| poly_add(e[i], poly_scale(g[i] * p, f, n), n)), k, n)
        == poly_add(dot(d, e, k, n), poly_scale(p, poly_mul(f, combine(g, d, k, n), n), n), n),
    decreases k,
{
    let x = Seq::new(k as nat, |i: int| poly_add(e[i], poly_scale(g[i] * p, f, n), n));
    if k == 0 {
        mul_bound_l1(f, zero(n), n, 0);
        assert forall|j: int| 0 <= j < n implies #[trigger] poly_mul(f, zero(n), n)[j] == 0 by {
            assert(abs(poly_mul(f, zero(n), n)[j]) <= l1(f, n) * 0);
        }
        assert(poly_add(zero(n), poly_scale(p, poly_mul(f, zero(n), n), n), n) =~= zero(n));
    } else {
        dot_key(d, e, g, p, f, k - 1, n);
        let x1 = Seq::new((k - 1) as nat, |i: int| poly_add(e[i], poly_scale(g[i] * p, f, n), n));
        dot_prefix(d, x1, x, k - 1, n);
        let (di, ei, gi) = (d[k - 1], e[k - 1], g[k - 1]);
        let cb = combine(g, d, k - 1, n);
        combine_len(g, d, k - 1, n);
        dot_len(d, e, k - 1, n);
        // d (e + g p f) = d e + d (g p f)
        mul_distributive(di, ei, poly_scale(gi * p, f, n), n);
        mul_scale(di, gi * p, f, n);
        // f (cb + g d) = f cb + f (g d) = f cb + g (f d)
        mul_distributive(f, cb, poly_scale(gi, di, n), n);
        mul_scale(f, gi, di, n);
        mul_commutative(f, di, n);
        let fd = poly_mul(f, di, n);
        let fcb = poly_mul(f, cb, n);
        assert(dot(d, x, k, n) =~= poly_add(dot(d, e, k, n),
            poly_scale(p, poly_mul(f, combine(g, d, k, n), n), n), n)) by {
            assert forall|j: int| 0 <= j < n implies #[trigger] dot(d, x, k, n)[j]
                == poly_add(dot(d, e, k, n), poly_scale(p, poly_mul(f, combine(g, d, k, n), n), n), n)[j] by {
                assert(x[k - 1] == poly_add(ei, poly_scale(gi * p, f, n), n));
                assert(poly_mul(di, x[k - 1], n)[j] == poly_mul(di, ei, n)[j] + (gi * p) * fd[j]);
                assert(poly_mul(f, combine(g, d, k, n), n)[j] == fcb[j] + gi * fd[j]);
                assert(p * (fcb[j] + gi * fd[j]) == p * fcb[j] + (gi * p) * fd[j]) by (nonlinear_arith);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Key switching
// ---------------------------------------------------------------------------

/// Key switching c from f to s. The digits d_i of c satisfy
/// sum_i g_i d_i = c (mod qc). Key component i encrypts g_i p f under s modulo
/// qk = p qc with error e_i. The result (u0, u1) = sum_i d_i (k0_i, k1_i)
/// modulo qk is divided by p and rounded to (v0, v1).
pub(crate) proof fn rule_key_switch(
    c: Seq<int>, f: Seq<int>, s: Seq<int>, d: Seq<Seq<int>>, g: Seq<int>,
    k0: Seq<Seq<int>>, k1: Seq<Seq<int>>, e: Seq<Seq<int>>,
    u0: Seq<int>, u1: Seq<int>, v0: Seq<int>, v1: Seq<int>,
    k: int, n: int, qc: int, p: int, sb: int, db: int, be: int, rb: int,
)
    requires
        n > 0, qc > 0, p >= 1, k >= 0, sb >= 0, db >= 0, be >= 0,
        is_poly(c, n), is_poly(f, n), is_poly(s, n), bounded(s, n, sb),
        all_polys(d, k, n), all_bounded(d, k, n, db), g.len() >= k,
        cong_poly(combine(g, d, k, n), c, qc, n),
        all_polys(k0, k, n), all_polys(k1, k, n), all_polys(e, k, n), all_bounded(e, k, n, be),
        forall|i: int| 0 <= i < k ==> cong_poly(#[trigger] phase(k0[i], k1[i], s, n),
            poly_add(e[i], poly_scale(g[i] * p, f, n), n), p * qc, n),
        is_poly(u0, n), is_poly(u1, n), is_poly(v0, n), is_poly(v1, n),
        cong_poly(u0, dot(d, k0, k, n), p * qc, n), cong_poly(u1, dot(d, k1, k, n), p * qc, n),
        bounded(poly_sub(poly_scale(p, v0, n), u0, n), n, p),
        bounded(poly_sub(poly_scale(p, v1, n), u1, n), n, p),
        p * rb >= k * (n * db * be) + p * (1 + n * sb),
    ensures exists|r: Seq<int>| is_poly(r, n) && bounded(r, n, rb)
        && cong_poly(phase(v0, v1, s, n), poly_add(poly_mul(c, f, n), r, n), qc, n),
{
    let qk = p * qc;
    assert(qk > 0) by (nonlinear_arith) requires qk == p * qc, p >= 1, qc > 0;
    let ph = Seq::new(k as nat, |i: int| phase(k0[i], k1[i], s, n));
    let x = Seq::new(k as nat, |i: int| poly_add(e[i], poly_scale(g[i] * p, f, n), n));
    // phase(u) = phase(dot k0, dot k1) = dot(d, ph) = dot(d, x) = E + p f combine (mod qk)
    dot_len(d, k0, k, n);
    dot_len(d, k1, k, n);
    phase_cong(u0, u1, dot(d, k0, k, n), dot(d, k1, k, n), s, qk, n);
    dot_phase(d, k0, k1, s, k, n);
    assert forall|i: int| 0 <= i < k implies cong_poly(#[trigger] ph[i], x[i], qk, n) by {
        assert(cong_poly(phase(k0[i], k1[i], s, n), poly_add(e[i], poly_scale(g[i] * p, f, n), n), qk, n));
    }
    assert(all_polys(ph, k, n));
    assert(all_polys(x, k, n));
    dot_cong(d, ph, x, k, qk, n);
    dot_key(d, e, g, p, f, k, n);
    let ee = dot(d, e, k, n);
    let cb = combine(g, d, k, n);
    combine_len(g, d, k, n);
    dot_len(d, e, k, n);
    let pu = phase(u0, u1, s, n);
    cong_poly_trans(pu, dot(d, ph, k, n), dot(d, x, k, n), qk, n);
    // combine = c + qc w
    let w = Seq::new(n as nat, |j: int| (cb[j] - c[j]) / qc);
    assert forall|j: int| 0 <= j < n implies #[trigger] cb[j] == c[j] + qc * w[j] by {
        assert(cong(cb[j], c[j], qc));
        cong_witness(cb[j], c[j], qc);
    }
    assert(cb =~= poly_add(c, poly_scale(qc, w, n), n));
    mul_distributive(f, c, poly_scale(qc, w, n), n);
    mul_scale(f, qc, w, n);
    mul_commutative(f, c, n);
    let fc = poly_mul(c, f, n);
    let fw = poly_mul(f, w, n);
    // p phase(v) = phase(u) + delta
    let dl0 = poly_sub(poly_scale(p, v0, n), u0, n);
    let dl1 = poly_sub(poly_scale(p, v1, n), u1, n);
    assert(poly_scale(p, v0, n) =~= poly_add(u0, dl0, n));
    assert(poly_scale(p, v1, n) =~= poly_add(u1, dl1, n));
    phase_scale(p, v0, v1, s, n);
    phase_add(u0, u1, dl0, dl1, s, n);
    let pd = phase(dl0, dl1, s, n);
    phase_bound(dl0, dl1, s, n, p, sb);
    dot_bound(d, e, k, n, db, be);
    let pv = phase(v0, v1, s, n);
    // pu = ee + p f cb + qk j
    let jj = Seq::new(n as nat, |i: int| (pu[i] - dot(d, x, k, n)[i]) / qk);
    let r = Seq::new(n as nat, |i: int| pv[i] - fc[i] - qc * (jj[i] + fw[i]));
    assert forall|i: int| 0 <= i < n implies abs(#[trigger] r[i]) <= rb by {
        assert(cong(pu[i], dot(d, x, k, n)[i], qk));
        cong_witness(pu[i], dot(d, x, k, n)[i], qk);
        assert(dot(d, x, k, n)[i] == ee[i] + p * poly_mul(f, cb, n)[i]);
        assert(poly_mul(f, cb, n)[i] == fc[i] + qc * fw[i]);
        assert(p * pv[i] == pu[i] + pd[i]) by {
            assert(poly_scale(p, pv, n)[i] == phase(poly_scale(p, v0, n), poly_scale(p, v1, n), s, n)[i]);
        }
        assert(p * r[i] == ee[i] + pd[i]) by (nonlinear_arith)
            requires
                r[i] == pv[i] - fc[i] - qc * (jj[i] + fw[i]),
                p * pv[i] == pu[i] + pd[i],
                pu[i] == dot(d, x, k, n)[i] + qk * jj[i],
                dot(d, x, k, n)[i] == ee[i] + p * (fc[i] + qc * fw[i]),
                qk == p * qc;
        assert(abs(ee[i]) <= k * (n * db * be));
        assert(abs(pd[i]) <= p * (1 + n * sb));
        assert(abs(r[i]) <= rb) by (nonlinear_arith)
            requires p * r[i] == ee[i] + pd[i], abs(ee[i]) <= k * (n * db * be),
                abs(pd[i]) <= p * (1 + n * sb), p * rb >= k * (n * db * be) + p * (1 + n * sb), p >= 1;
    }
    assert forall|i: int| 0 <= i < n implies cong(#[trigger] pv[i], poly_add(fc, r, n)[i], qc) by {
        cong_from_witness(pv[i], fc[i] + r[i], qc, jj[i] + fw[i]);
    }
    assert(is_poly(r, n) && bounded(r, n, rb) && cong_poly(pv, poly_add(fc, r, n), qc, n));
}

/// Relinearization: key switching c2 from s^2 to s, with result (v0, v1), and
/// adding it to (c0, c1) modulo q.
pub(crate) proof fn rule_relinearize(
    c0: Seq<int>, c1: Seq<int>, c2: Seq<int>, m: Seq<int>, b: int,
    v0: Seq<int>, v1: Seq<int>, r: Seq<int>, rb: int,
    r0: Seq<int>, r1: Seq<int>, s: Seq<int>, q: int, t: int, n: int,
)
    requires
        params(q, t, n),
        is_poly(c0, n), is_poly(c1, n), is_poly(c2, n), is_poly(v0, n), is_poly(v1, n),
        is_poly(r0, n), is_poly(r1, n), is_poly(s, n), is_poly(r, n),
        encrypts(phase3(c0, c1, c2, s, n), m, q, t, n, b),
        bounded(r, n, rb),
        cong_poly(phase(v0, v1, s, n), poly_add(poly_mul(c2, poly_mul(s, s, n), n), r, n), q, n),
        cong_poly(r0, poly_add(c0, v0, n), q, n), cong_poly(r1, poly_add(c1, v1, n), q, n),
    ensures encrypts(phase(r0, r1, s, n), m, q, t, n, b + rb),
{
    let p3 = phase3(c0, c1, c2, s, n);
    noise_witness(p3, m, q, t, n);
    let v = noise(p3, m, q, t, n);
    let en = encode(m, q, t, n);
    phase_add(c0, c1, v0, v1, s, n);
    phase_cong(r0, r1, poly_add(c0, v0, n), poly_add(c1, v1, n), s, q, n);
    let pr = phase(r0, r1, s, n);
    let pc = phase(c0, c1, s, n);
    let pv = phase(v0, v1, s, n);
    let c2s = poly_mul(c2, poly_mul(s, s, n), n);
    assert forall|i: int| 0 <= i < n implies
        cong(#[trigger] pr[i], poly_add(en, poly_add(v, r, n), n)[i], q) by {
        assert(cong(pr[i], phase(poly_add(c0, v0, n), poly_add(c1, v1, n), s, n)[i], q));
        assert(phase(poly_add(c0, v0, n), poly_add(c1, v1, n), s, n)[i] == pc[i] + pv[i]);
        assert(cong(pv[i], c2s[i] + r[i], q));
        assert(cong(p3[i], en[i] + v[i], q));
        assert(p3[i] == pc[i] + c2s[i]);
        cong_witness(pr[i], pc[i] + pv[i], q);
        cong_witness(pv[i], c2s[i] + r[i], q);
        cong_witness(p3[i], en[i] + v[i], q);
        let (j1, j2, j3) = ((pr[i] - (pc[i] + pv[i])) / q, (pv[i] - (c2s[i] + r[i])) / q,
            (p3[i] - (en[i] + v[i])) / q);
        assert(pr[i] == en[i] + (v[i] + r[i]) + q * (j1 + j2 + j3)) by (nonlinear_arith)
            requires
                pr[i] == pc[i] + pv[i] + q * j1,
                pv[i] == c2s[i] + r[i] + q * j2,
                p3[i] == en[i] + v[i] + q * j3,
                p3[i] == pc[i] + c2s[i];
        cong_from_witness(pr[i], en[i] + (v[i] + r[i]), q, j1 + j2 + j3);
    }
    bounded_add(v, r, n, b, rb);
    encrypts_from_witness(pr, m, poly_add(v, r, n), q, t, n, b + rb);
}

// ---------------------------------------------------------------------------
// Modulus switching
// ---------------------------------------------------------------------------

/// Modulus switching from q to q' = q / ql: each part c_j becomes c'_j with
/// |ql c'_j - c_j| <= ql / 2. The noise becomes at most b' with
/// 2 ql b' >= 2 b + 2 (ql - 1) + ql (1 + n S).
pub(crate) proof fn rule_switch_down(
    c0: Seq<int>, c1: Seq<int>, m: Seq<int>, b: int, d0: Seq<int>, d1: Seq<int>,
    s: Seq<int>, q2: int, ql: int, t: int, n: int, sb: int, b2: int,
)
    requires
        params(q2 * ql, t, n), params(q2, t, n), ql >= 1, sb >= 0,
        is_poly(c0, n), is_poly(c1, n), is_poly(d0, n), is_poly(d1, n), is_poly(s, n),
        bounded(s, n, sb),
        encrypts(phase(c0, c1, s, n), m, q2 * ql, t, n, b),
        forall|i: int| 0 <= i < n ==> 2 * abs(ql * #[trigger] d0[i] - c0[i]) <= ql,
        forall|i: int| 0 <= i < n ==> 2 * abs(ql * #[trigger] d1[i] - c1[i]) <= ql,
        2 * ql * b2 >= 2 * b + 2 * (ql - 1) + ql * (1 + n * sb),
    ensures encrypts(phase(d0, d1, s, n), m, q2, t, n, b2),
{
    let q = q2 * ql;
    let pc = phase(c0, c1, s, n);
    let pd = phase(d0, d1, s, n);
    noise_witness(pc, m, q, t, n);
    let v = noise(pc, m, q, t, n);
    let e = encode(m, q, t, n);
    let e2 = encode(m, q2, t, n);
    // delta_j = ql d_j - c_j
    let dl0 = poly_sub(poly_scale(ql, d0, n), c0, n);
    let dl1 = poly_sub(poly_scale(ql, d1, n), c1, n);
    assert(poly_scale(ql, d0, n) =~= poly_add(c0, dl0, n));
    assert(poly_scale(ql, d1, n) =~= poly_add(c1, dl1, n));
    phase_scale(ql, d0, d1, s, n);
    phase_add(c0, c1, dl0, dl1, s, n);
    let pdl = phase(dl0, dl1, s, n);
    mul_bound(dl1, s, n, ql / 2, sb);
    assert(bounded(dl1, n, ql / 2)) by {
        assert forall|i: int| 0 <= i < n implies abs(#[trigger] dl1[i]) <= ql / 2 by {
            assert(2 * abs(ql * d1[i] - c1[i]) <= ql);
        }
    }
    mul_bound(dl1, s, n, ql / 2, sb);
    let w = Seq::new(n as nat, |i: int| pd[i] - e2[i] - q2 * ((pc[i] - (e[i] + v[i])) / q));
    assert forall|i: int| 0 <= i < n implies abs(#[trigger] w[i]) <= b2 by {
        assert(cong(pc[i], e[i] + v[i], q));
        cong_witness(pc[i], e[i] + v[i], q);
        let j = (pc[i] - (e[i] + v[i])) / q;
        // ql pd = pc + pdl
        assert(ql * pd[i] == pc[i] + pdl[i]) by {
            assert(poly_scale(ql, pd, n)[i] == phase(poly_scale(ql, d0, n), poly_scale(ql, d1, n), s, n)[i]);
        }
        assert(pdl[i] == dl0[i] + poly_mul(dl1, s, n)[i]);
        assert(2 * abs(dl0[i]) <= ql) by { assert(2 * abs(ql * d0[i] - c0[i]) <= ql); }
        assert(abs(poly_mul(dl1, s, n)[i]) <= n * (ql / 2) * sb);
        assert(2 * (n * (ql / 2) * sb) <= ql * (n * sb)) by (nonlinear_arith)
            requires ql >= 1, n > 0, sb >= 0;
        assert(2 * abs(pdl[i]) <= ql * (1 + n * sb)) by (nonlinear_arith)
            requires pdl[i] == dl0[i] + poly_mul(dl1, s, n)[i], 2 * abs(dl0[i]) <= ql,
                abs(poly_mul(dl1, s, n)[i]) <= n * (ql / 2) * sb,
                2 * (n * (ql / 2) * sb) <= ql * (n * sb);
        // e = ql e2 + rho with |rho| < ql
        lemma_fundamental_div_mod(q * m[i], t);
        lemma_mod_bound(q * m[i], t);
        lemma_fundamental_div_mod(q2 * m[i], t);
        lemma_mod_bound(q2 * m[i], t);
        let (r1, r2) = ((q * m[i]) % t, (q2 * m[i]) % t);
        assert(t * e[i] == q * m[i] - r1);
        assert(t * e2[i] == q2 * m[i] - r2);
        let rho = e[i] - ql * e2[i];
        assert(t * rho == ql * r2 - r1) by (nonlinear_arith)
            requires rho == e[i] - ql * e2[i], t * e[i] == q * m[i] - r1, t * e2[i] == q2 * m[i] - r2,
                q == q2 * ql;
        assert(abs(rho) <= ql - 1) by (nonlinear_arith)
            requires t * rho == ql * r2 - r1, 0 <= r1 < t, 0 <= r2 < t, t > 0, ql >= 1;
        assert(abs(v[i]) <= b);
        assert(ql * w[i] == v[i] + rho + pdl[i]) by (nonlinear_arith)
            requires
                w[i] == pd[i] - e2[i] - q2 * j,
                ql * pd[i] == pc[i] + pdl[i],
                pc[i] == e[i] + v[i] + q * j,
                rho == e[i] - ql * e2[i],
                q == q2 * ql;
        assert(abs(w[i]) <= b2) by (nonlinear_arith)
            requires ql * w[i] == v[i] + rho + pdl[i], abs(v[i]) <= b, abs(rho) <= ql - 1,
                2 * abs(pdl[i]) <= ql * (1 + n * sb),
                2 * ql * b2 >= 2 * b + 2 * (ql - 1) + ql * (1 + n * sb), ql >= 1;
    }
    assert forall|i: int| 0 <= i < n implies cong(#[trigger] pd[i], poly_add(e2, w, n)[i], q2) by {
        cong_from_witness(pd[i], e2[i] + w[i], q2, (pc[i] - (e[i] + v[i])) / q);
    }
    encrypts_from_witness(pd, m, w, q2, t, n, b2);
}

} // verus!

verus! {

/// The bound computed by `bound::key_switching` with a special modulus
/// p >= 2^pe satisfies the hypothesis of `rule_key_switch`.
pub(crate) proof fn key_switch_bound_suffices(k: int, n: int, sb: int, db: int, be: int, rb: int, p: int, pp: int)
    requires
        k >= 0, n >= 0, db >= 0, be >= 0, pp > 0, p >= pp,
        pp * (rb - 1 - n * sb) >= k * (n * db * be),
    ensures p * rb >= k * (n * db * be) + p * (1 + n * sb),
{
    assert(n * db * be >= 0) by (nonlinear_arith) requires n >= 0, db >= 0, be >= 0;
    assert(k * (n * db * be) >= 0) by (nonlinear_arith) requires k >= 0, n * db * be >= 0;
    assert(rb - 1 - n * sb >= 0) by (nonlinear_arith)
        requires pp * (rb - 1 - n * sb) >= 0, pp > 0;
    assert(p * (rb - 1 - n * sb) >= pp * (rb - 1 - n * sb)) by (nonlinear_arith)
        requires p >= pp, rb - 1 - n * sb >= 0;
    assert(p * rb == p * (rb - 1 - n * sb) + p * (1 + n * sb)) by (nonlinear_arith);
}

} // verus!
