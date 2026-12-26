//! The algebra behind the native NTT loops: what the transforms compute, why
//! one stage of butterflies preserves it, and what it implies for round trips
//! and negacyclic products. Everything here is ghost code.

use super::construction::{bit_reverse, bit_reverse_bound, twiddle_table};
use crate::ntt::predicates::primitive_root;
use crate::ntt::roots::{eval, leading_coefficient_vanishes, zero_product};
use crate::zq::verified::prime;
use vstd::arithmetic::div_mod::{
    lemma_add_mod_noop, lemma_fundamental_div_mod, lemma_fundamental_div_mod_converse,
    lemma_mod_bound, lemma_mod_twice, lemma_mul_mod_noop_general, lemma_small_mod,
    lemma_sub_mod_noop,
};
use vstd::arithmetic::power::{
    lemma_pow_adds, lemma_pow_mod_noop, lemma_pow_multiplies, lemma_pow0, lemma_pow1, lemma1_pow,
    pow,
};
use vstd::arithmetic::power2::is_pow2;
use vstd::prelude::*;

verus! {

/// Congruence modulo p.
pub open spec fn cong(a: int, b: int, p: int) -> bool {
    a % p == b % p
}

proof fn cong_add(a: int, b: int, c: int, d: int, p: int)
    requires p > 0, cong(a, b, p), cong(c, d, p),
    ensures cong(a + c, b + d, p), cong(a - c, b - d, p),
{
    lemma_add_mod_noop(a, c, p);
    lemma_add_mod_noop(b, d, p);
    lemma_sub_mod_noop(a, c, p);
    lemma_sub_mod_noop(b, d, p);
}

proof fn cong_mul(a: int, b: int, c: int, d: int, p: int)
    requires p > 0, cong(a, b, p), cong(c, d, p),
    ensures cong(a * c, b * d, p),
{
    lemma_mul_mod_noop_general(a, c, p);
    lemma_mul_mod_noop_general(b, d, p);
}

/// The value at x of the polynomial with coefficients c, constant term first.
pub open spec fn poly(c: Seq<int>, x: int) -> int
    decreases c.len(),
{
    if c.len() == 0 { 0 } else { c[0] + x * poly(c.drop_first(), x) }
}

/// The machine words of a transform as integers.
pub open spec fn ints(a: Seq<u64>) -> Seq<int> {
    Seq::new(a.len(), |i: int| a[i] as int)
}

/// The evaluation point of output i: root^(2 bit_reverse(i) + 1). As i varies
/// these are the n roots of X^n + 1.
pub open spec fn point(root: int, i: int, n: nat) -> int {
    pow(root, 2 * bit_reverse(i as nat, n) + 1)
}

/// `values` are the evaluations of the polynomial `coefficients` at the roots
/// of X^n + 1, modulo p and in bit-reversed order. This is the relation
/// between the two sides of both transforms.
pub open spec fn evaluations(
    coefficients: Seq<u64>, values: Seq<u64>, root: int, p: int,
) -> bool {
    &&& coefficients.len() == values.len()
    &&& forall|i: int| 0 <= i < values.len() ==>
        cong(
            #[trigger] values[i] as int,
            poly(ints(coefficients), point(root, i, values.len())),
            p,
        )
}

/// Coefficient k of a * b modulo X^n + 1, restricted to the first `terms`
/// coefficients of a: products of total degree n + k wrap around negated.
pub(crate) open spec fn negacyclic(a: Seq<u64>, b: Seq<u64>, k: int, terms: nat) -> int
    decreases terms,
{
    if terms == 0 {
        0
    } else {
        let i = terms - 1;
        negacyclic(a, b, k, i as nat)
            + a[i] * (if i <= k { b[k - i] as int } else { -(b[b.len() + k - i] as int) })
    }
}

// Polynomial evaluation.

proof fn poly_split(a: Seq<int>, b: Seq<int>, x: int)
    ensures poly(a + b, x) == poly(a, x) + pow(x, a.len()) * poly(b, x),
    decreases a.len(),
{
    lemma_pow0(x);
    if a.len() == 0 {
        assert(a + b =~= b);
    } else {
        poly_split(a.drop_first(), b, x);
        assert((a + b).drop_first() =~= a.drop_first() + b);
        lemma_pow1(x);
        lemma_pow_adds(x, 1, (a.len() - 1) as nat);
        let (h, t, e) = (poly(b, x), poly(a.drop_first(), x), pow(x, (a.len() - 1) as nat));
        assert(x * (t + e * h) == x * t + (x * e) * h) by (nonlinear_arith);
    }
}

/// Evaluation is linear, also modulo p.
proof fn poly_linear(c: Seq<int>, a: Seq<int>, b: Seq<int>, u: int, v: int, x: int, p: int)
    requires
        p > 0,
        a.len() == c.len(),
        b.len() == c.len(),
        forall|j: int| 0 <= j < c.len() ==> cong(#[trigger] c[j], u * a[j] + v * b[j], p),
    ensures cong(poly(c, x), u * poly(a, x) + v * poly(b, x), p),
    decreases c.len(),
{
    if c.len() == 0 {
        assert(u * 0 + v * 0 == 0) by (nonlinear_arith);
    } else {
        let (c1, a1, b1) = (c.drop_first(), a.drop_first(), b.drop_first());
        assert forall|j: int| 0 <= j < c1.len() implies
            cong(#[trigger] c1[j], u * a1[j] + v * b1[j], p) by {
            assert(c1[j] == c[j + 1]);
        }
        poly_linear(c1, a1, b1, u, v, x, p);
        let (s, t) = (poly(a1, x), poly(b1, x));
        cong_mul(x, x, poly(c1, x), u * s + v * t, p);
        cong_add(c[0], u * a[0] + v * b[0], x * poly(c1, x), x * (u * s + v * t), p);
        assert(u * a[0] + v * b[0] + x * (u * s + v * t)
            == u * (a[0] + x * s) + v * (b[0] + x * t)) by (nonlinear_arith);
    }
}

/// Evaluation at congruent points gives congruent values.
proof fn poly_point(c: Seq<int>, x: int, y: int, p: int)
    requires p > 0, cong(x, y, p),
    ensures cong(poly(c, x), poly(c, y), p),
    decreases c.len(),
{
    if c.len() > 0 {
        poly_point(c.drop_first(), x, y, p);
        cong_mul(x, y, poly(c.drop_first(), x), poly(c.drop_first(), y), p);
        cong_add(c[0], c[0], x * poly(c.drop_first(), x), y * poly(c.drop_first(), y), p);
    }
}

// Bit reversal.

proof fn pow2_factors(a: nat, b: nat)
    requires is_pow2(a as int), is_pow2(b as int),
    ensures is_pow2((a * b) as int),
    decreases a,
{
    reveal(is_pow2);
    if a == 1 {
        assert(a * b == b) by (nonlinear_arith) requires a == 1;
    } else {
        let h = a / 2;
        assert(a == 2 * h);
        pow2_factors(h, b);
        assert(a * b == 2 * (h * b)) by (nonlinear_arith) requires a == 2 * h;
        assert(h * b > 0) by (nonlinear_arith) requires h > 0, b > 0;
    }
}

proof fn pow2_positive(a: nat)
    requires is_pow2(a as int),
    ensures a >= 1, a == 1 || a % 2 == 0 && is_pow2(a as int / 2),
{
    reveal(is_pow2);
}

/// Reversing the index low + a * high reverses the two bit fields separately
/// and exchanges their positions.
proof fn bit_reverse_split(low: nat, high: nat, a: nat, b: nat)
    requires is_pow2(a as int), is_pow2(b as int), low < a, high < b,
    ensures bit_reverse(low + a * high, a * b) == b * bit_reverse(low, a) + bit_reverse(high, b),
    decreases a,
{
    pow2_positive(a);
    pow2_positive(b);
    if a == 1 {
        assert(low + a * high == high && a * b == b) by (nonlinear_arith)
            requires low == 0, a == 1;
        assert(b * bit_reverse(low, a) == 0) by (nonlinear_arith)
            requires bit_reverse(low, a) == 0;
    } else {
        let h = a / 2;
        assert(a == 2 * h);
        bit_reverse_split(low / 2, high, h, b);
        assert(a * b == 2 * (h * b)) by (nonlinear_arith) requires a == 2 * h;
        assert(a * high == 2 * (h * high)) by (nonlinear_arith) requires a == 2 * h;
        assert(h * b >= 1) by (nonlinear_arith) requires h >= 1, b >= 1;
        let i = low + a * high;
        assert(i % 2 == low % 2 && i / 2 == low / 2 + h * high);
        assert((a * b) / 2 == h * b);
        let r = bit_reverse(low / 2, h);
        assert(b * (h + r) == h * b + b * r) by (nonlinear_arith);
        assert(b * (0 + r) == b * r);
    }
}

proof fn bit_reverse_ones(size: nat)
    requires is_pow2(size as int),
    ensures bit_reverse((size - 1) as nat, size) == size - 1,
    decreases size,
{
    pow2_positive(size);
    if size > 1 {
        assert((size - 1) as nat / 2 == size / 2 - 1);
        bit_reverse_ones(size / 2);
    }
}

proof fn bit_reverse_injective(i: nat, j: nat, size: nat)
    requires
        is_pow2(size as int), i < size, j < size,
        bit_reverse(i, size) == bit_reverse(j, size),
    ensures i == j,
    decreases size,
{
    pow2_positive(size);
    if size > 1 {
        bit_reverse_bound(i / 2, size / 2);
        bit_reverse_bound(j / 2, size / 2);
        bit_reverse_injective(i / 2, j / 2, size / 2);
    }
}

/// The exponents of the twiddles of block i among m blocks of 2l elements,
/// and of the evaluation points it contains.
proof fn stage_exponents(n: nat, m: nat, l: nat, i: nat)
    requires is_pow2(m as int), is_pow2(l as int), n == 2 * l * m, i < m,
    ensures
        bit_reverse(m + i, n) == l * (2 * bit_reverse(i, m) + 1),
        bit_reverse((n - 2 * m + i) as nat, n) + 1 == l * (2 * bit_reverse(i, m) + 1),
{
    reveal(is_pow2);
    pow2_positive(l);
    let r = bit_reverse(i, m);
    assert(is_pow2(1) && is_pow2(2));
    assert(is_pow2(2 * m as int));
    assert(n == (2 * m) * l && m * 2 == 2 * m) by (nonlinear_arith) requires n == 2 * l * m;
    assert(bit_reverse(1, 2) == 1 && bit_reverse(0, 2) == 0) by {
        assert(bit_reverse(0, 1) == 0);
    }
    bit_reverse_split(i, 1, m, 2);
    bit_reverse_split(i, 0, m, 2);
    bit_reverse_split(m + i, 0, 2 * m, l);
    bit_reverse_split(i, (l - 1) as nat, 2 * m, l);
    bit_reverse_ones(l);
    super::construction::bit_reverse_zero(l);
    assert(m * 0 == 0 && (2 * m) * 0 == 0);
    assert(i + (2 * m) * (l - 1) == n - 2 * m + i) by (nonlinear_arith) requires n == (2 * m) * l;
    assert(l * (2 * r) + l == l * (2 * r + 1)) by (nonlinear_arith);
}

/// The position of an evaluation point: t = 2l i + l s + r.
proof fn point_exponent(n: nat, m: nat, l: nat, i: nat, s: nat, r: nat)
    requires is_pow2(m as int), is_pow2(l as int), n == 2 * l * m, i < m, s < 2, r < l,
    ensures
        ({
            let t = r + l * (s + 2 * i);
            &&& t < n
            &&& l * (2 * bit_reverse(t, n) + 1)
                == l * (2 * bit_reverse(i, m) + 1) + n * s + (2 * n) * bit_reverse(r, l)
        }),
{
    reveal(is_pow2);
    pow2_positive(l);
    assert(is_pow2(2 * m as int));
    assert(is_pow2(1) && is_pow2(2));
    assert(n == l * (2 * m)) by (nonlinear_arith) requires n == 2 * l * m;
    let t = r + l * (s + 2 * i);
    assert(t < n) by (nonlinear_arith)
        requires t == r + l * (s + 2 * i), r < l, s + 2 * i <= 2 * m - 1, n == l * (2 * m);
    bit_reverse_split(r, s + 2 * i, l, 2 * m);
    bit_reverse_split(s, i, 2, m);
    assert(bit_reverse(s, 2) == s) by {
        assert(bit_reverse(s / 2, 1) == 0);
    }
    let (x, y) = (bit_reverse(r, l), bit_reverse(i, m));
    assert(l * (2 * ((2 * m) * x + (m * s + y)) + 1)
        == l * (2 * y + 1) + n * s + (2 * n) * x) by (nonlinear_arith)
        requires n == l * (2 * m);
}

// Roots of unity.

/// A primitive 2n-th root of unity modulo a prime has n-th power -1.
proof fn half_power(root: int, n: nat, p: int)
    requires prime(p), n >= 1, primitive_root(root, 2 * n, p),
    ensures cong(pow(root, n), -1, p),
{
    let h = pow(root, n);
    let a = h % p;
    lemma_mod_bound(h, p);
    lemma_mod_twice(h, p);
    lemma_small_mod(1, p as nat);
    lemma_small_mod(0, p as nat);
    lemma_pow_adds(root, n, n);
    assert(a != 1);
    cong_mul(a, h, a, h, p);
    cong_add(a * a, 1, 1, 1, p);
    assert((a - 1) * (a + 1) == a * a - 1) by (nonlinear_arith);
    zero_product(a - 1, a + 1, p);
    cong_add(a + 1, 0, 1, 1, p);
}

proof fn power_of_one(x: int, k: nat, p: int)
    requires p > 1, cong(x, 1, p),
    ensures cong(pow(x, k), 1, p),
{
    lemma_pow_mod_noop(x, k, p);
    lemma_pow_mod_noop(1, k, p);
    lemma1_pow(k);
}

/// At an evaluation point in half s of block i, X^l takes the value +w or -w,
/// where w is the block's forward twiddle.
proof fn point_power(root: int, p: int, n: nat, m: nat, l: nat, i: nat, s: nat, r: nat)
    requires
        prime(p), primitive_root(root, 2 * n, p),
        is_pow2(m as int), is_pow2(l as int), n == 2 * l * m, i < m, s < 2, r < l,
    ensures
        cong(
            pow(point(root, (r + l * (s + 2 * i)) as int, n), l),
            (1 - 2 * s) * pow(root, bit_reverse(m + i, n)),
            p,
        ),
{
    pow2_positive(l);
    pow2_positive(m);
    assert(n >= 1) by (nonlinear_arith) requires n == 2 * l * m, l >= 1, m >= 1;
    stage_exponents(n, m, l, i);
    point_exponent(n, m, l, i, s, r);
    let t = r + l * (s + 2 * i);
    let e = l * (2 * bit_reverse(i, m) + 1);
    let k = bit_reverse(r, l);
    let f = 2 * bit_reverse(t, n) + 1;
    lemma_pow_multiplies(root, f, l);
    assert(f * l == l * f) by (nonlinear_arith);
    assert(n * s + (2 * n) * k >= 0 && n * s >= 0 && (2 * n) * k >= 0 && e >= 0)
        by (nonlinear_arith) requires e == l * (2 * bit_reverse(i, m) + 1);
    let (ns, nk) = ((n * s) as nat, ((2 * n) * k) as nat);
    lemma_pow_adds(root, e + ns, nk);
    lemma_pow_adds(root, e, ns);
    lemma_pow_multiplies(root, 2 * n, k);
    lemma_small_mod(1, p as nat);
    power_of_one(pow(root, 2 * n), k, p);
    half_power(root, n, p);
    lemma_pow0(root);
    assert(ns == (if s == 0 { 0 } else { n })) by (nonlinear_arith)
        requires ns == n * s, s == 0 || s == 1;
    let sign = 1 - 2 * s;
    assert(cong(pow(root, ns), sign, p));
    cong_mul(pow(root, e), pow(root, e), pow(root, ns), sign, p);
    cong_mul(pow(root, e) * pow(root, ns), pow(root, e) * sign, pow(root, nk), 1, p);
    assert(pow(root, e) * sign * 1 == sign * pow(root, e)) by (nonlinear_arith);
}

/// The twiddles the two transforms use for the same block are inverse.
proof fn inverse_twiddle(root: int, root_inv: int, p: int, n: nat, m: nat, l: nat, i: nat)
    requires
        p > 1, cong(root * root_inv, 1, p),
        is_pow2(m as int), is_pow2(l as int), n == 2 * l * m, i < m,
    ensures
        cong(
            pow(root, bit_reverse(m + i, n)) * pow(root_inv, bit_reverse((n - 2 * m + i) as nat, n) + 1),
            1, p,
        ),
{
    stage_exponents(n, m, l, i);
    let e = bit_reverse(m + i, n);
    vstd::arithmetic::power::lemma_pow_distributes(root, root_inv, e);
    power_of_one(root * root_inv, e, p);
}

// Stages.

/// Block i of length l.
pub(crate) open spec fn block(a: Seq<u64>, i: int, l: int) -> Seq<u64> {
    a.subrange(i * l, i * l + l)
}

/// Blocks lie inside the array and do not overlap.
pub(crate) proof fn block_range(i: int, j: int, m: int, l: int)
    requires 0 <= i < j <= m, l >= 0,
    ensures 0 <= i * l, i * l + l <= j * l, j * l <= m * l,
{
    assert(0 <= i * l && i * l + l <= j * l && j * l <= m * l) by (nonlinear_arith)
        requires 0 <= i < j <= m, l >= 0;
}

/// Halving a block gives two consecutive blocks of half the length.
proof fn block_halves(a: Seq<u64>, i: int, m: int, l: int)
    requires 0 <= i < m, l >= 0, a.len() == m * (2 * l),
    ensures
        block(a, 2 * i, l) == block(a, i, 2 * l).take(l),
        block(a, 2 * i + 1, l) == block(a, i, 2 * l).skip(l),
        block(a, i, 2 * l).len() == 2 * l,
{
    block_range(i, i + 1, m, 2 * l);
    assert((2 * i) * l == i * (2 * l) && (2 * i + 1) * l == i * (2 * l) + l) by (nonlinear_arith);
    assert(block(a, 2 * i, l) =~= block(a, i, 2 * l).take(l));
    assert(block(a, 2 * i + 1, l) =~= block(a, i, 2 * l).skip(l));
}

/// Forward butterflies with twiddle w applied to one block.
pub(crate) open spec fn forward_block(pre: Seq<u64>, post: Seq<u64>, w: int, p: int) -> bool {
    let l = pre.len() as int / 2;
    &&& post.len() == pre.len()
    &&& forall|j: int| 0 <= j < l ==> cong(#[trigger] post[j] as int, pre[j] + pre[l + j] * w, p)
    &&& forall|j: int| 0 <= j < l ==>
        cong(#[trigger] post[l + j] as int, pre[j] - pre[l + j] * w, p)
}

/// Inverse butterflies with twiddle z applied to one block.
pub(crate) open spec fn backward_block(pre: Seq<u64>, post: Seq<u64>, z: int, p: int) -> bool {
    let l = pre.len() as int / 2;
    &&& post.len() == pre.len()
    &&& forall|j: int| 0 <= j < l ==> cong(#[trigger] post[j] as int, pre[j] + pre[l + j], p)
    &&& forall|j: int| 0 <= j < l ==>
        cong(#[trigger] post[l + j] as int, (pre[j] - pre[l + j]) * z, p)
}

/// The invariant of both transforms: at each evaluation point, the block of
/// length l around it, seen as a polynomial, takes `scale` times the
/// corresponding value.
pub(crate) open spec fn blocks_evaluate(
    a: Seq<u64>, values: Seq<int>, scale: int, l: int, root: int, p: int,
) -> bool {
    forall|t: int| 0 <= t < a.len() ==>
        cong(
            poly(ints(block(a, t / l, l)), point(root, t, a.len())),
            scale * #[trigger] values[t],
            p,
        )
}

/// One block of 2l is the polynomial lo + X^l hi.
proof fn block_value(a: Seq<u64>, l: int, x: int)
    requires a.len() == 2 * l, l >= 0,
    ensures
        poly(ints(a), x)
            == poly(ints(a.take(l)), x) + pow(x, l as nat) * poly(ints(a.skip(l)), x),
{
    assert(ints(a) =~= ints(a.take(l)) + ints(a.skip(l)));
    poly_split(ints(a.take(l)), ints(a.skip(l)), x);
}

/// Reduction modulo X^l - w and X^l + w preserves evaluation at their roots.
proof fn forward_value(pre: Seq<u64>, post: Seq<u64>, w: int, l: int, s: int, x: int, p: int)
    requires
        p > 0, l >= 1, pre.len() == 2 * l, s == 0 || s == 1,
        forward_block(pre, post, w, p),
        cong(pow(x, l as nat), (1 - 2 * s) * w, p),
    ensures
        cong(
            poly(ints(if s == 0 { post.take(l) } else { post.skip(l) }), x),
            poly(ints(pre), x),
            p,
        ),
{
    let half = if s == 0 { post.take(l) } else { post.skip(l) };
    let (lo, hi) = (ints(pre.take(l)), ints(pre.skip(l)));
    let v = (1 - 2 * s) * w;
    assert forall|j: int| 0 <= j < l implies
        cong(#[trigger] ints(half)[j], 1 * lo[j] + v * hi[j], p) by {
        assert(half[j] == post[s * l + j]);
        assert(post[j] == post[j] && post[l + j] == post[l + j]);
        let (a, b) = (pre[j] as int, pre[l + j] as int);
        assert(a + b * w == 1 * a + (1 - 2 * 0) * w * b) by (nonlinear_arith);
        assert(a - b * w == 1 * a + (1 - 2 * 1) * w * b) by (nonlinear_arith);
    }
    poly_linear(ints(half), lo, hi, 1, v, x, p);
    block_value(pre, l, x);
    let (f, g) = (poly(lo, x), poly(hi, x));
    cong_mul(v, pow(x, l as nat), g, g, p);
    cong_add(f, f, v * g, pow(x, l as nat) * g, p);
}

/// Inverse butterflies recombine the two halves: the result takes twice the
/// value of either half at that half's evaluation points.
proof fn backward_value(
    pre: Seq<u64>, post: Seq<u64>, w: int, z: int, l: int, s: int, x: int, p: int,
)
    requires
        p > 0, l >= 1, pre.len() == 2 * l, s == 0 || s == 1,
        backward_block(pre, post, z, p),
        cong(w * z, 1, p),
        cong(pow(x, l as nat), (1 - 2 * s) * w, p),
    ensures
        cong(
            poly(ints(post), x),
            2 * poly(ints(if s == 0 { pre.take(l) } else { pre.skip(l) }), x),
            p,
        ),
{
    let (lo, hi) = (ints(pre.take(l)), ints(pre.skip(l)));
    let (f, g) = (poly(lo, x), poly(hi, x));
    let (u, v) = (ints(post.take(l)), ints(post.skip(l)));
    assert forall|j: int| 0 <= j < l implies cong(#[trigger] u[j], 1 * lo[j] + 1 * hi[j], p) by {
        assert(u[j] == post[j]);
    }
    assert forall|j: int| 0 <= j < l implies
        cong(#[trigger] v[j], z * lo[j] + (-z) * hi[j], p) by {
        assert(v[j] == post[l + j]);
        assert((lo[j] - hi[j]) * z == z * lo[j] + (-z) * hi[j]) by (nonlinear_arith);
    }
    poly_linear(u, lo, hi, 1, 1, x, p);
    poly_linear(v, lo, hi, z, -z, x, p);
    block_value(post, l, x);
    let e = pow(x, l as nat);
    let sign = 1 - 2 * s;
    // x^l * (z f - z g) = sign * w * z * (f - g) = sign * (f - g)
    cong_mul(e, sign * w, poly(v, x), z * f + (-z) * g, p);
    cong_mul(w * z, 1, sign * (f - g), sign * (f - g), p);
    assert((sign * w) * (z * f + (-z) * g) == (w * z) * (sign * (f - g))) by (nonlinear_arith);
    cong_add(poly(u, x), f + g, e * poly(v, x), sign * (f - g), p);
    assert(f + g + (1 - 2 * 0) * (f - g) == 2 * f) by (nonlinear_arith);
    assert(f + g + (1 - 2 * 1) * (f - g) == 2 * g) by (nonlinear_arith);
}

/// Write a position as t = 2l i + l s + r.
proof fn position(t: int, m: int, l: int) -> (d: (int, int, int))
    requires 0 <= t < m * (2 * l), l >= 1, m >= 1,
    ensures
        ({
            let (i, s, r) = d;
            &&& 0 <= i < m && 0 <= s < 2 && 0 <= r < l
            &&& t == r + l * (s + 2 * i)
            &&& t / l == 2 * i + s
            &&& t / (2 * l) == i
        }),
{
    let q = t / l;
    let r = t % l;
    lemma_fundamental_div_mod(t, l);
    lemma_mod_bound(t, l);
    let (i, s) = (q / 2, q % 2);
    assert(q >= 0) by (nonlinear_arith) requires t >= 0, t == l * q + r, r < l, l >= 1;
    assert(l * q == (2 * l) * i + l * s) by (nonlinear_arith) requires q == 2 * i + s;
    assert(0 <= l * s + r < 2 * l) by (nonlinear_arith) requires 0 <= s <= 1, 0 <= r < l;
    lemma_fundamental_div_mod_converse(t, 2 * l, i, l * s + r);
    assert(i < m) by (nonlinear_arith)
        requires (2 * l) * i <= t, t < m * (2 * l), l >= 1;
    (i, s, r)
}

/// One stage of forward butterflies halves the block length.
pub(crate) proof fn forward_stage(
    pre: Seq<u64>, post: Seq<u64>, values: Seq<int>, omegas: Seq<u64>, omegas_shoup: Seq<u64>,
    root: int, p: u64, m: int, l: int,
)
    requires
        prime(p as int), primitive_root(root, 2 * pre.len(), p as int),
        m >= 1, l >= 1, is_pow2(m), is_pow2(l), pre.len() == m * (2 * l),
        post.len() == pre.len(), values.len() == pre.len(), omegas.len() == pre.len(),
        twiddle_table(omegas, omegas_shoup, root, 0, p),
        blocks_evaluate(pre, values, 1, 2 * l, root, p as int),
        forall|i: int| 0 <= i < m ==>
            #[trigger] forward_block(block(pre, i, 2 * l), block(post, i, 2 * l), omegas[m + i] as int, p as int),
    ensures blocks_evaluate(post, values, 1, l, root, p as int),
{
    let n = pre.len();
    let q = p as int;
    assert(n == 2 * l * m) by (nonlinear_arith) requires n == m * (2 * l);
    assert(2 * m <= n) by (nonlinear_arith) requires n == m * (2 * l), l >= 1, m >= 1;
    assert forall|t: int| 0 <= t < n implies
        cong(poly(ints(block(post, t / l, l)), point(root, t, n)), 1 * #[trigger] values[t], q) by {
        let (i, s, r) = position(t, m, l);
        let x = point(root, t, n);
        let w = omegas[m + i] as int;
        point_power(root, q, n, m as nat, l as nat, i as nat, s as nat, r as nat);
        let e = pow(root, bit_reverse((m + i) as nat, n));
        lemma_mod_twice(e, q);
        cong_mul(1 - 2 * s, 1 - 2 * s, e, w, q);
        block_halves(pre, i, m, l);
        block_halves(post, i, m, l);
        assert(forward_block(block(pre, i, 2 * l), block(post, i, 2 * l), w, q));
        forward_value(block(pre, i, 2 * l), block(post, i, 2 * l), w, l, s, x, q);
        assert(block(pre, t / (2 * l), 2 * l) == block(pre, i, 2 * l));
    }
}

/// One stage of inverse butterflies doubles the block length and the scale.
pub(crate) proof fn backward_stage(
    pre: Seq<u64>, post: Seq<u64>, values: Seq<int>,
    zetas: Seq<u64>, zetas_shoup: Seq<u64>, root: int, root_inv: int, p: u64, m: int, l: int,
)
    requires
        prime(p as int), primitive_root(root, 2 * pre.len(), p as int),
        cong(root * root_inv, 1, p as int),
        m >= 1, l >= 1, is_pow2(m), is_pow2(l), pre.len() == m * (2 * l),
        post.len() == pre.len(), values.len() == pre.len(), zetas.len() == pre.len(),
        twiddle_table(zetas, zetas_shoup, root_inv, 1, p),
        blocks_evaluate(pre, values, l, l, root, p as int),
        forall|i: int| 0 <= i < m ==>
            #[trigger] backward_block(
                block(pre, i, 2 * l), block(post, i, 2 * l),
                zetas[pre.len() - 2 * m + i] as int, p as int,
            ),
    ensures blocks_evaluate(post, values, 2 * l, 2 * l, root, p as int),
{
    let n = pre.len();
    let q = p as int;
    assert(n == 2 * l * m) by (nonlinear_arith) requires n == m * (2 * l);
    assert(2 * m <= n) by (nonlinear_arith) requires n == m * (2 * l), l >= 1, m >= 1;
    assert forall|t: int| 0 <= t < n implies
        cong(
            poly(ints(block(post, t / (2 * l), 2 * l)), point(root, t, n)),
            (2 * l) * #[trigger] values[t], q,
        ) by {
        let (i, s, r) = position(t, m, l);
        let x = point(root, t, n);
        let k = n - 2 * m + i;
        let z = zetas[k] as int;
        let w = pow(root, bit_reverse((m + i) as nat, n));
        let e = pow(root_inv, bit_reverse(k as nat, n) + 1);
        point_power(root, q, n, m as nat, l as nat, i as nat, s as nat, r as nat);
        inverse_twiddle(root, root_inv, q, n, m as nat, l as nat, i as nat);
        lemma_mod_twice(e, q);
        cong_mul(w, w, z, e, q);
        block_halves(pre, i, m, l);
        block_halves(post, i, m, l);
        let (a, b) = (block(pre, i, 2 * l), block(post, i, 2 * l));
        assert(backward_block(a, b, z, q));
        backward_value(a, b, w, z, l, s, x, q);
        let half = poly(ints(block(pre, t / l, l)), x);
        cong_mul(2, 2, half, l * values[t], q);
        assert(2 * (l * values[t]) == (2 * l) * values[t]) by (nonlinear_arith);
    }
}

/// Before the first forward stage there is one block, the input itself.
pub(crate) proof fn single_block(a: Seq<u64>, root: int, p: int) -> (values: Seq<int>)
    requires p > 0, a.len() >= 1,
    ensures
        values == Seq::new(a.len(), |i: int| poly(ints(a), point(root, i, a.len()))),
        blocks_evaluate(a, values, 1, a.len() as int, root, p),
{
    let n = a.len() as int;
    let values = Seq::new(a.len(), |i: int| poly(ints(a), point(root, i, a.len())));
    assert forall|t: int| 0 <= t < n implies
        cong(poly(ints(block(a, t / n, n)), point(root, t, a.len())), 1 * #[trigger] values[t], p)
        by {
        lemma_fundamental_div_mod_converse(t, n, 0, t);
        assert(0 * n == 0);
        assert(block(a, 0, n) =~= a);
    }
    values
}

/// After the last forward stage every block is a single value.
pub(crate) proof fn unit_blocks(a: Seq<u64>, input: Seq<u64>, values: Seq<int>, root: int, p: int)
    requires
        p > 0, input.len() == a.len(),
        values == Seq::new(a.len(), |i: int| poly(ints(input), point(root, i, a.len()))),
        blocks_evaluate(a, values, 1, 1, root, p),
    ensures evaluations(input, a, root, p),
{
    assert forall|t: int| 0 <= t < a.len() implies
        cong(#[trigger] a[t] as int, poly(ints(input), point(root, t, a.len())), p) by {
        assert(values[t] == poly(ints(input), point(root, t, a.len())));
        unit_value(a, t, point(root, t, a.len()));
    }
}

proof fn unit_value(a: Seq<u64>, t: int, x: int)
    requires 0 <= t < a.len(),
    ensures poly(ints(block(a, t / 1, 1)), x) == a[t],
{
    assert(t / 1 == t && t * 1 == t);
    let c = ints(block(a, t, 1));
    assert(c.len() == 1 && c[0] == a[t]);
    assert(poly(c.drop_first(), x) == 0);
    assert(x * 0 == 0);
}

/// Before the first inverse stage every block is a single value.
pub(crate) proof fn initial_blocks(a: Seq<u64>, root: int, p: int)
    requires p > 0,
    ensures blocks_evaluate(a, ints(a), 1, 1, root, p),
{
    assert forall|t: int| 0 <= t < a.len() implies
        cong(
            poly(ints(block(a, t / 1, 1)), point(root, t, a.len())), 1 * #[trigger] ints(a)[t], p,
        ) by {
        unit_value(a, t, point(root, t, a.len()));
    }
}

/// Multiplying by the inverse of n removes the scale left by the inverse
/// stages.
pub(crate) proof fn unscaled(
    a: Seq<u64>, out: Seq<u64>, input: Seq<u64>, size_inv: int, root: int, p: int,
)
    requires
        p > 0, a.len() >= 1, out.len() == a.len(), input.len() == a.len(),
        blocks_evaluate(a, ints(input), a.len() as int, a.len() as int, root, p),
        cong(a.len() * size_inv, 1, p),
        forall|i: int| 0 <= i < a.len() ==> cong(#[trigger] out[i] as int, a[i] * size_inv, p),
    ensures evaluations(out, input, root, p),
{
    let n = a.len() as int;
    assert forall|t: int| 0 <= t < n implies
        cong(#[trigger] input[t] as int, poly(ints(out), point(root, t, a.len())), p) by {
        let x = point(root, t, a.len());
        lemma_fundamental_div_mod_converse(t, n, 0, t);
        assert(0 * n == 0);
        assert(block(a, 0, n) =~= a);
        let v = ints(input)[t];
        let f = poly(ints(a), x);
        assert forall|j: int| 0 <= j < n implies
            cong(#[trigger] ints(out)[j], size_inv * ints(a)[j] + 0 * ints(a)[j], p) by {
            assert(out[j] == ints(out)[j]);
            assert(a[j] * size_inv == size_inv * a[j] + 0 * a[j]) by (nonlinear_arith);
        }
        poly_linear(ints(out), ints(a), ints(a), size_inv, 0, x, p);
        cong_mul(size_inv, size_inv, f, n * v, p);
        cong_mul(n * size_inv, 1, v, v, p);
        assert(size_inv * (n * v) == (n * size_inv) * v) by (nonlinear_arith);
        assert(size_inv * f + 0 * f == size_inv * f) by (nonlinear_arith);
    }
}

// Consequences.

/// The evaluation points are pairwise distinct modulo p.
proof fn distinct_points(root: int, i: int, j: int, n: nat, p: int)
    requires
        p > 1, n >= 1, is_pow2(n as int), primitive_root(root, 2 * n, p),
        0 <= i < n, 0 <= j < n, cong(point(root, i, n), point(root, j, n), p),
    ensures i == j,
{
    let (a, b) = (bit_reverse(i as nat, n), bit_reverse(j as nat, n));
    bit_reverse_bound(i as nat, n);
    bit_reverse_bound(j as nat, n);
    if a < b {
        distinct_exponents(root, 2 * a + 1, 2 * b + 1, 2 * n, p);
    } else if b < a {
        distinct_exponents(root, 2 * b + 1, 2 * a + 1, 2 * n, p);
    }
    bit_reverse_injective(i as nat, j as nat, n);
}

proof fn distinct_exponents(root: int, a: nat, b: nat, n: nat, p: int)
    requires primitive_root(root, n, p), a < b < n, cong(pow(root, a), pow(root, b), p),
    ensures false,
{
    let c = (n - a) as nat;
    let d = (b - a) as nat;
    lemma_small_mod(1, p as nat);
    cong_mul(pow(root, a), pow(root, b), pow(root, c), pow(root, c), p);
    lemma_pow_adds(root, a, c);
    lemma_pow_adds(root, b, c);
    lemma_pow_adds(root, n, d);
    assert(a + c == n && b + c == n + d);
    cong_mul(pow(root, n), 1, pow(root, d), pow(root, d), p);
    assert(1 * pow(root, d) == pow(root, d));
    assert(pow(root, d) % p == 1);
}

proof fn eval_reverse(c: Seq<int>, x: int)
    ensures eval(c.reverse(), x) == poly(c, x),
    decreases c.len(),
{
    if c.len() > 0 {
        eval_reverse(c.drop_first(), x);
        assert(c.reverse().drop_last() =~= c.drop_first().reverse());
        assert(c.reverse().last() == c[0]);
        let e = poly(c.drop_first(), x);
        assert(e * x == x * e) by (nonlinear_arith);
    }
}

/// A polynomial with at least as many distinct roots as coefficients is zero.
proof fn coefficients_vanish(c: Seq<int>, roots: Seq<int>, p: int)
    requires
        prime(p), c.len() <= roots.len(),
        forall|i: int| 0 <= i < roots.len() ==> 0 <= #[trigger] roots[i] < p,
        forall|i: int, j: int| 0 <= i < j < roots.len() ==> roots[i] != roots[j],
        forall|i: int| 0 <= i < roots.len() ==> cong(poly(c, #[trigger] roots[i]), 0, p),
    ensures forall|k: int| 0 <= k < c.len() ==> cong(#[trigger] c[k], 0, p),
    decreases c.len(),
{
    if c.len() > 0 {
        lemma_small_mod(0, p as nat);
        let top = roots.take(c.len() as int);
        assert forall|i: int| 0 <= i < top.len() implies
            eval(c.reverse(), #[trigger] top[i]) % p == 0 by {
            assert(top[i] == roots[i]);
            eval_reverse(c, roots[i]);
        }
        leading_coefficient_vanishes(c.reverse(), top, p);
        assert(c.reverse()[0] == c.last());
        let d = c.drop_last();
        assert forall|i: int| 0 <= i < roots.len() implies
            cong(poly(d, #[trigger] roots[i]), 0, p) by {
            let x = roots[i];
            let one = seq![c.last()];
            assert(d + one =~= c);
            poly_split(d, one, x);
            assert(poly(one.drop_first(), x) == 0);
            assert(x * 0 == 0);
            assert(poly(one, x) == c.last());
            let e = pow(x, d.len());
            cong_mul(e, e, c.last(), 0, p);
            assert(e * 0 == 0);
            cong_add(poly(c, x), 0, e * c.last(), 0, p);
        }
        coefficients_vanish(d, roots, p);
        assert forall|k: int| 0 <= k < c.len() implies cong(#[trigger] c[k], 0, p) by {
            if k < d.len() {
                assert(d[k] == c[k]);
            }
        }
    }
}

/// Coefficients with the same evaluations are congruent.
proof fn interpolation(a: Seq<int>, b: Seq<int>, root: int, p: int)
    requires
        prime(p), a.len() == b.len(), a.len() >= 1, is_pow2(a.len() as int),
        primitive_root(root, 2 * a.len(), p),
        forall|i: int| 0 <= i < a.len() ==>
            cong(poly(a, #[trigger] point(root, i, a.len())), poly(b, point(root, i, a.len())), p),
    ensures forall|k: int| 0 <= k < a.len() ==> cong(#[trigger] a[k], b[k], p),
{
    let n = a.len();
    let c = Seq::new(n, |k: int| a[k] - b[k]);
    let roots = Seq::new(n, |i: int| point(root, i, n) % p);
    assert forall|i: int| 0 <= i < n implies cong(poly(c, #[trigger] roots[i]), 0, p) by {
        let x = point(root, i, n);
        lemma_mod_twice(x, p);
        poly_point(c, roots[i], x, p);
        assert forall|k: int| 0 <= k < n implies
            cong(#[trigger] c[k], 1 * a[k] + (-1) * b[k], p) by {}
        poly_linear(c, a, b, 1, -1, x, p);
        cong_add(poly(a, x), poly(b, x), poly(b, x), poly(b, x), p);
    }
    assert forall|i: int, j: int| 0 <= i < j < n implies roots[i] != roots[j] by {
        if roots[i] == roots[j] {
            distinct_points(root, i, j, n, p);
        }
    }
    assert forall|i: int| 0 <= i < n implies 0 <= #[trigger] roots[i] < p by {
        lemma_mod_bound(point(root, i, n), p);
    }
    coefficients_vanish(c, roots, p);
    assert forall|k: int| 0 <= k < n implies cong(#[trigger] a[k], b[k], p) by {
        assert(c[k] == a[k] - b[k]);
        cong_add(c[k], 0, b[k], b[k], p);
    }
}

/// Evaluations determine the coefficients modulo p. Both round trips follow:
/// each transform relates its input and output by `evaluations`.
pub(crate) proof fn evaluations_injective(
    a: Seq<u64>, b: Seq<u64>, u: Seq<u64>, v: Seq<u64>, root: int, p: int,
)
    requires
        prime(p), a.len() >= 1, is_pow2(a.len() as int), primitive_root(root, 2 * a.len(), p),
        b.len() == a.len(),
        evaluations(a, u, root, p), evaluations(b, v, root, p),
        forall|i: int| 0 <= i < u.len() ==> cong(#[trigger] u[i] as int, v[i] as int, p),
    ensures forall|k: int| 0 <= k < a.len() ==> cong(#[trigger] a[k] as int, b[k] as int, p),
{
    let n = a.len();
    assert forall|i: int| 0 <= i < n implies
        cong(
            poly(ints(a), #[trigger] point(root, i, n)), poly(ints(b), point(root, i, n)), p,
        ) by {
        assert(cong(u[i] as int, v[i] as int, p));
    }
    interpolation(ints(a), ints(b), root, p);
    assert forall|k: int| 0 <= k < n implies cong(#[trigger] a[k] as int, b[k] as int, p) by {
        assert(ints(a)[k] == a[k]);
    }
}

/// b multiplied by X^i modulo X^n + 1.
spec fn shifted(b: Seq<u64>, i: int) -> Seq<int> {
    Seq::new(b.len(), |k: int| if i <= k { b[k - i] as int } else { -(b[b.len() + k - i] as int) })
}

proof fn shifted_value(b: Seq<u64>, i: int, x: int, p: int)
    requires p > 0, 0 <= i < b.len(), cong(pow(x, b.len()), -1, p),
    ensures cong(poly(shifted(b, i), x), pow(x, i as nat) * poly(ints(b), x), p),
{
    let n = b.len() as int;
    let (lo, hi) = (ints(b.take(n - i)), ints(b.skip(n - i)));
    let minus = Seq::new(i as nat, |k: int| -hi[k]);
    assert(shifted(b, i) =~= minus + lo);
    assert(ints(b) =~= lo + hi);
    poly_split(minus, lo, x);
    poly_split(lo, hi, x);
    assert forall|k: int| 0 <= k < minus.len() implies
        cong(#[trigger] minus[k], (-1) * hi[k] + 0 * hi[k], p) by {}
    poly_linear(minus, hi, hi, -1, 0, x, p);
    let (f, g) = (poly(lo, x), poly(hi, x));
    let e = pow(x, i as nat);
    let d = pow(x, (n - i) as nat);
    lemma_pow_adds(x, i as nat, (n - i) as nat);
    // x^i (f + x^(n-i) g) = x^i f + x^n g = x^i f - g
    cong_mul(e * d, -1, g, g, p);
    assert(e * (f + d * g) == e * f + (e * d) * g) by (nonlinear_arith);
    cong_add(e * f, e * f, (e * d) * g, -1 * g, p);
    cong_add(poly(minus, x), -1 * g + 0 * g, e * f, e * f, p);
}

proof fn negacyclic_value(a: Seq<u64>, b: Seq<u64>, terms: nat, x: int, p: int)
    requires p > 0, terms <= a.len(), a.len() == b.len(), cong(pow(x, b.len()), -1, p),
    ensures
        cong(
            poly(Seq::new(b.len(), |k: int| negacyclic(a, b, k, terms)), x),
            poly(ints(a.take(terms as int)), x) * poly(ints(b), x),
            p,
        ),
    decreases terms,
{
    let c = Seq::new(b.len(), |k: int| negacyclic(a, b, k, terms));
    let g = poly(ints(b), x);
    if terms == 0 {
        assert forall|k: int| 0 <= k < c.len() implies
            cong(#[trigger] c[k], 0 * c[k] + 0 * c[k], p) by {
            assert(0 * c[k] == 0);
        }
        poly_linear(c, c, c, 0, 0, x, p);
        assert(0 * poly(c, x) == 0 && 0 * g == 0);
        assert(ints(a.take(0)).len() == 0);
    } else {
        let i = terms - 1;
        negacyclic_value(a, b, i as nat, x, p);
        shifted_value(b, i, x, p);
        let prev = Seq::new(b.len(), |k: int| negacyclic(a, b, k, i as nat));
        let ai = a[i] as int;
        assert forall|k: int| 0 <= k < c.len() implies
            cong(#[trigger] c[k], 1 * prev[k] + ai * shifted(b, i)[k], p) by {}
        poly_linear(c, prev, shifted(b, i), 1, ai, x, p);
        let head = ints(a.take(i));
        let one = seq![ai];
        assert(ints(a.take(terms as int)) =~= head + one);
        poly_split(head, one, x);
        assert(poly(one.drop_first(), x) == 0);
        assert(x * 0 == 0);
        let e = pow(x, i as nat);
        cong_mul(ai, ai, poly(shifted(b, i), x), e * g, p);
        cong_add(poly(prev, x), poly(head, x) * g, ai * poly(shifted(b, i), x), ai * (e * g), p);
        assert((poly(head, x) + e * ai) * g == poly(head, x) * g + ai * (e * g))
            by (nonlinear_arith);
    }
}

/// The convolution theorem: coefficients whose evaluations are the products of
/// those of a and b are the product of a and b modulo X^n + 1 and p.
pub(crate) proof fn evaluations_multiply(
    a: Seq<u64>, b: Seq<u64>, c: Seq<u64>, u: Seq<u64>, v: Seq<u64>, w: Seq<u64>, root: int, p: int,
)
    requires
        prime(p), a.len() >= 1, is_pow2(a.len() as int), primitive_root(root, 2 * a.len(), p),
        b.len() == a.len(), c.len() == a.len(),
        evaluations(a, u, root, p), evaluations(b, v, root, p), evaluations(c, w, root, p),
        forall|i: int| 0 <= i < w.len() ==> cong(#[trigger] w[i] as int, u[i] * v[i], p),
    ensures
        forall|k: int| 0 <= k < c.len() ==>
            cong(#[trigger] c[k] as int, negacyclic(a, b, k, a.len()), p),
{
    let n = a.len();
    let product = Seq::new(n, |k: int| negacyclic(a, b, k, n));
    assert forall|i: int| 0 <= i < n implies
        cong(poly(ints(c), #[trigger] point(root, i, n)), poly(product, point(root, i, n)), p) by {
        let x = point(root, i, n);
        let k = bit_reverse(i as nat, n);
        // x^n = (root^n)^(2k + 1) = -1
        half_power(root, n, p);
        lemma_pow_multiplies(root, 2 * k + 1, n);
        lemma_pow_adds(root, (2 * n) * k, n);
        lemma_pow_multiplies(root, 2 * n, k);
        lemma_small_mod(1, p as nat);
        power_of_one(pow(root, 2 * n), k, p);
        assert((2 * k + 1) * n == (2 * n) * k + n) by (nonlinear_arith);
        cong_mul(pow(root, (2 * n) * k), 1, pow(root, n), -1, p);
        negacyclic_value(a, b, n, x, p);
        assert(a.take(n as int) =~= a);
        assert(cong(w[i] as int, u[i] * v[i], p));
        cong_mul(u[i] as int, poly(ints(a), x), v[i] as int, poly(ints(b), x), p);
    }
    interpolation(ints(c), product, root, p);
    assert forall|k: int| 0 <= k < c.len() implies
        cong(#[trigger] c[k] as int, negacyclic(a, b, k, n), p) by {
        assert(ints(c)[k] == c[k]);
    }
}

}
