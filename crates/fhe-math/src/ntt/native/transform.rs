//! The native transform loops, verified from the constructor's guarantees: the
//! forward transform evaluates its input at the roots of X^n + 1, and the
//! backward transform recovers the coefficients from such evaluations.

#![cfg_attr(verus_keep_ghost, allow(unused_imports))]

use super::NttOperator;
#[cfg(verus_keep_ghost)]
use super::algebra::{
    backward_block, backward_stage, block, block_range, blocks_evaluate, cong, evaluations,
    evaluations_injective, evaluations_multiply, forward_block, forward_stage, initial_blocks,
    ints, negacyclic, single_block, unit_blocks, unscaled,
};
#[cfg(verus_keep_ghost)]
use crate::zq::verified::valid_shoup;
#[cfg(verus_keep_ghost)]
use vstd::arithmetic::div_mod::lemma_mod_twice;
#[cfg(verus_keep_ghost)]
use vstd::arithmetic::power2::is_pow2;
use vstd::prelude::*;

verus! {

/// Every element is below the bound.
pub open spec fn below(a: Seq<u64>, bound: int) -> bool {
    forall|k: int| 0 <= k < a.len() ==> #[trigger] a[k] < bound
}

/// Outside one block, a write to that block changes nothing.
proof fn other_blocks(before: Seq<u64>, after: Seq<u64>, m: int, size: int, i: int)
    requires
        0 <= i < m, size >= 0, before.len() == m * size, after.len() == before.len(),
        forall|k: int| 0 <= k < before.len() && !(i * size <= k < i * size + size) ==>
            #[trigger] after[k] == before[k],
    ensures
        forall|j: int| 0 <= j < m && j != i ==> #[trigger] block(after, j, size) == block(before, j, size),
{
    assert forall|j: int| 0 <= j < m && j != i implies
        #[trigger] block(after, j, size) == block(before, j, size) by {
        block_range(j, j + 1, m, size);
        if j < i {
            block_range(j, i, m, size);
        } else {
            block_range(i, j, m, size);
        }
        assert(block(after, j, size) =~= block(before, j, size));
    }
}

/// Halving the number of blocks or their length.
proof fn halved(x: usize)
    requires is_pow2(x as int),
    ensures
        x >= 1,
        x >= 2 ==> x == 2 * (x >> 1) && is_pow2((x >> 1) as int),
        x < 2 ==> x >> 1 == 0,
{
    reveal(is_pow2);
    assert(x >> 1 == x / 2) by (bit_vector);
}

proof fn doubled(x: usize)
    requires is_pow2(x as int),
    ensures is_pow2(2 * x as int),
{
    reveal(is_pow2);
    assert(is_pow2((2 * x) as int / 2));
}

impl NttOperator {
    /// Butterflies between the two halves of a block. The last stage of a
    /// canonical transform also reduces its outputs.
    #[inline(always)]
    fn forward_butterflies<const VARIABLE_TIME: bool, const REDUCE: bool>(
        &self, chunk: &mut [u64], l: usize, omega: u64, omega_shoup: u64,
    )
        requires
            self.p_twice == 2 * self.p.value(),
            old(chunk)@.len() == 2 * l,
            below(old(chunk)@, 4 * self.p.value()),
            valid_shoup(omega, self.p.value(), omega_shoup),
        ensures
            below(final(chunk)@, if REDUCE { self.p.value() as int } else { 4 * self.p.value() }),
            forward_block(old(chunk)@, final(chunk)@, omega as int, self.p.value() as int),
    {
        let ghost pre = chunk@;
        let ghost p = self.p.value() as int;
        let ghost bound = if REDUCE { p } else { 4 * p };
        let (left, right) = chunk.split_at_mut(l);
        let mut j = 0;
        while j < left.len() && j < right.len()
            invariant
                self.p_twice == 2 * self.p.value(),
                p == self.p.value(),
                bound == if REDUCE { p } else { 4 * p },
                valid_shoup(omega, self.p.value(), omega_shoup),
                pre.len() == 2 * l,
                left@.len() == l,
                right@.len() == l,
                0 <= j <= l,
                forall|k: int| 0 <= k < j ==> #[trigger] left@[k] < bound
                    && cong(left@[k] as int, pre[k] + pre[l + k] * omega, p),
                forall|k: int| 0 <= k < j ==> #[trigger] right@[k] < bound
                    && cong(right@[k] as int, pre[k] - pre[l + k] * omega, p),
                forall|k: int| j <= k < l ==> #[trigger] left@[k] == pre[k] && left@[k] < 4 * p,
                forall|k: int| j <= k < l ==>
                    #[trigger] right@[k] == pre[l + k] && right@[k] < 4 * p,
            decreases l - j,
        {
            let x = &mut left[j];
            let y = &mut right[j];
            if VARIABLE_TIME {
                unsafe { self.butterfly_vt(x, y, omega, omega_shoup) };
            } else {
                self.butterfly(x, y, omega, omega_shoup);
            }
            if REDUCE {
                proof {
                    lemma_mod_twice(*x as int, p);
                    lemma_mod_twice(*y as int, p);
                }
                if VARIABLE_TIME {
                    *x = unsafe { self.reduce3_vt(*x) };
                    *y = unsafe { self.reduce3_vt(*y) };
                } else {
                    *x = self.reduce3(*x);
                    *y = self.reduce3(*y);
                }
            }
            j += 1;
        }
    }

    /// Inverse butterflies between the two halves of a block.
    #[inline(always)]
    fn backward_butterflies<const VARIABLE_TIME: bool>(
        &self, chunk: &mut [u64], l: usize, zeta_inv: u64, zeta_inv_shoup: u64,
    )
        requires
            self.p_twice == 2 * self.p.value(),
            old(chunk)@.len() == 2 * l,
            below(old(chunk)@, 2 * self.p.value()),
            valid_shoup(zeta_inv, self.p.value(), zeta_inv_shoup),
        ensures
            below(final(chunk)@, 2 * self.p.value()),
            backward_block(old(chunk)@, final(chunk)@, zeta_inv as int, self.p.value() as int),
    {
        let ghost pre = chunk@;
        let ghost p = self.p.value() as int;
        let mut j = 0;
        while j < l
            invariant
                self.p_twice == 2 * self.p.value(),
                p == self.p.value(),
                valid_shoup(zeta_inv, self.p.value(), zeta_inv_shoup),
                pre.len() == 2 * l,
                chunk@.len() == 2 * l,
                0 <= j <= l,
                below(chunk@, 2 * p),
                forall|k: int| 0 <= k < j ==>
                    cong(#[trigger] chunk@[k] as int, pre[k] + pre[l + k], p),
                forall|k: int| 0 <= k < j ==>
                    cong(#[trigger] chunk@[l + k] as int, (pre[k] - pre[l + k]) * zeta_inv, p),
                forall|k: int| j <= k < l ==> #[trigger] chunk@[k] == pre[k],
                forall|k: int| j <= k < l ==> #[trigger] chunk@[l + k] == pre[l + k],
            decreases l - j,
        {
            // Working on copies lets the compiler assume they do not alias.
            let (mut x, mut y) = (chunk[j], chunk[j + l]);
            proof { assert(chunk@[l + j] == pre[l + j]); }
            if VARIABLE_TIME {
                unsafe { self.inv_butterfly_vt(&mut x, &mut y, zeta_inv, zeta_inv_shoup) };
            } else {
                self.inv_butterfly(&mut x, &mut y, zeta_inv, zeta_inv_shoup);
            }
            chunk[j] = x;
            chunk[j + l] = y;
            j += 1;
        }
    }

    /// One forward stage: m blocks of 2l elements.
    #[inline(always)]
    fn forward_level<const VARIABLE_TIME: bool, const REDUCE: bool>(
        &self, a: &mut [u64], m: usize, l: usize,
    )
        requires
            old(a)@.len() == self.spec_size(),
            m >= 1, l >= 1, is_pow2(m as int), is_pow2(l as int),
            self.spec_size() == m * (2 * l),
            below(old(a)@, 4 * self.spec_modulus()),
        ensures
            final(a)@.len() == old(a)@.len(),
            below(final(a)@, if REDUCE { self.spec_modulus() as int } else { 4 * self.spec_modulus() }),
            forall|values: Seq<int>| values.len() == old(a)@.len()
                && #[trigger] blocks_evaluate(
                    old(a)@, values, 1, 2 * l, self.root(), self.spec_modulus() as int)
                ==> blocks_evaluate(final(a)@, values, 1, l as int, self.root(), self.spec_modulus() as int),
    {
        proof { use_type_invariant(self); }
        let ghost pre = a@;
        let ghost p = self.p.value() as int;
        let ghost n = self.size as int;
        let ghost bound = if REDUCE { p } else { 4 * p };
        let ghost size = 2 * l;
        proof {
            assert(size <= n && 2 * m <= n) by (nonlinear_arith)
                requires n == m * size, size == 2 * l, m >= 1, l >= 1;
        }
        let mut i = 0;
        while i < m
            invariant
                self.valid(),
                p == self.p.value(),
                n == self.size,
                bound == if REDUCE { p } else { 4 * p },
                m >= 1, l >= 1, size == 2 * l, n == m * size, size <= n, 2 * m <= n,
                pre.len() == n,
                a@.len() == n,
                0 <= i <= m,
                below(pre, 4 * p),
                forall|k: int| 0 <= k < i * size ==> #[trigger] a@[k] < bound,
                forall|j: int| i <= j < m ==> #[trigger] block(a@, j, size) == block(pre, j, size),
                forall|j: int| 0 <= j < i ==> #[trigger] forward_block(
                    block(pre, j, size), block(a@, j, size), self.omegas@[m + j] as int, p),
            decreases m - i,
        {
            proof {
                block_range(i as int, i + 1, m as int, size);
                assert(2 * i * l == i * size && (i + 1) * size == i * size + size)
                    by (nonlinear_arith) requires size == 2 * l;
                assert(2 * i <= n && 0 <= 2 * i * l) by (nonlinear_arith)
                    requires 0 <= i < m, 2 * m <= n, l >= 1;
            }
            let ghost before = a@;
            let omega = self.omegas[m + i];
            let omega_shoup = self.omegas_shoup[m + i];
            let s = 2 * i * l;
            let chunk = &mut a[s..s + 2 * l];
            proof {
                assert(chunk@ =~= block(before, i as int, size));
                assert(chunk@ == block(pre, i as int, size));
                assert forall|k: int| 0 <= k < chunk@.len() implies #[trigger] chunk@[k] < 4 * p by {
                    assert(chunk@[k] == pre[i * size + k]);
                }
            }
            self.forward_butterflies::<VARIABLE_TIME, REDUCE>(chunk, l, omega, omega_shoup);
            proof {
                other_blocks(before, a@, m as int, size, i as int);
                let written = block(a@, i as int, size);
                assert(forward_block(block(pre, i as int, size), written, omega as int, p));
                assert forall|k: int| 0 <= k < (i + 1) * size implies #[trigger] a@[k] < bound by {
                    if k >= i * size {
                        assert(a@[k] == written[k - i * size]);
                    }
                }
            }
            i += 1;
        }
        proof {
            assert forall|values: Seq<int>| values.len() == n
                && #[trigger] blocks_evaluate(pre, values, 1, 2 * l, self.root(), p)
                implies blocks_evaluate(a@, values, 1, l as int, self.root(), p) by {
                forward_stage(
                    pre, a@, values, self.omegas@, self.omegas_shoup@, self.root(), self.p.value(),
                    m as int, l as int,
                );
            }
        }
    }

    /// One inverse stage: m blocks of 2l elements.
    #[inline(always)]
    fn backward_level<const VARIABLE_TIME: bool>(&self, a: &mut [u64], m: usize, l: usize)
        requires
            old(a)@.len() == self.spec_size(),
            m >= 1, l >= 1, is_pow2(m as int), is_pow2(l as int),
            self.spec_size() == m * (2 * l),
            below(old(a)@, 2 * self.spec_modulus()),
        ensures
            final(a)@.len() == old(a)@.len(),
            below(final(a)@, 2 * self.spec_modulus()),
            forall|values: Seq<int>| values.len() == old(a)@.len()
                && #[trigger] blocks_evaluate(
                    old(a)@, values, l as int, l as int, self.root(), self.spec_modulus() as int)
                ==> blocks_evaluate(
                    final(a)@, values, 2 * l, 2 * l, self.root(), self.spec_modulus() as int),
    {
        proof { use_type_invariant(self); }
        let ghost pre = a@;
        let ghost p = self.p.value() as int;
        let ghost n = self.size as int;
        let ghost size = 2 * l;
        proof {
            assert(size <= n && 2 * m <= n) by (nonlinear_arith)
                requires n == m * size, size == 2 * l, m >= 1, l >= 1;
        }
        // The twiddles of this stage follow those of all larger values of m.
        let first = self.size - 2 * m;
        let mut i = 0;
        while i < m
            invariant
                self.valid(),
                p == self.p.value(),
                n == self.size,
                first == n - 2 * m,
                m >= 1, l >= 1, size == 2 * l, n == m * size, size <= n, 2 * m <= n,
                pre.len() == n,
                a@.len() == n,
                0 <= i <= m,
                below(a@, 2 * p),
                forall|j: int| i <= j < m ==> #[trigger] block(a@, j, size) == block(pre, j, size),
                forall|j: int| 0 <= j < i ==> #[trigger] backward_block(
                    block(pre, j, size), block(a@, j, size),
                    self.zetas_inv@[n - 2 * m + j] as int, p),
            decreases m - i,
        {
            proof {
                block_range(i as int, i + 1, m as int, size);
                assert(2 * i * l == i * size) by (nonlinear_arith) requires size == 2 * l;
                assert(2 * i <= n && 0 <= 2 * i * l) by (nonlinear_arith)
                    requires 0 <= i < m, 2 * m <= n, l >= 1;
            }
            let ghost before = a@;
            let zeta_inv = self.zetas_inv[first + i];
            let zeta_inv_shoup = self.zetas_inv_shoup[first + i];
            let s = 2 * i * l;
            let chunk = &mut a[s..s + 2 * l];
            proof {
                assert(chunk@ =~= block(before, i as int, size));
                assert(chunk@ == block(pre, i as int, size));
                assert forall|k: int| 0 <= k < chunk@.len() implies #[trigger] chunk@[k] < 2 * p by {
                    assert(chunk@[k] == before[i * size + k]);
                }
            }
            self.backward_butterflies::<VARIABLE_TIME>(chunk, l, zeta_inv, zeta_inv_shoup);
            proof {
                other_blocks(before, a@, m as int, size, i as int);
                let written = block(a@, i as int, size);
                assert(backward_block(block(pre, i as int, size), written, zeta_inv as int, p));
                assert forall|k: int| 0 <= k < n implies #[trigger] a@[k] < 2 * p by {
                    if i * size <= k < i * size + size {
                        assert(a@[k] == written[k - i * size]);
                    } else {
                        assert(a@[k] == before[k]);
                    }
                }
            }
            i += 1;
        }
        proof {
            assert forall|values: Seq<int>| values.len() == n
                && #[trigger] blocks_evaluate(pre, values, l as int, l as int, self.root(), p)
                implies blocks_evaluate(a@, values, 2 * l, 2 * l, self.root(), p) by {
                vstd::arithmetic::div_mod::lemma_small_mod(1, p as nat);
                backward_stage(
                    pre, a@, values, self.zetas_inv@, self.zetas_inv_shoup@,
                    self.root(), self.root_inv(), self.p.value(), m as int, l as int,
                );
            }
        }
    }

    /// The forward transform. Inputs may be lazy, below 4p. Outputs are
    /// canonical if `CANONICAL`, and otherwise below 4p.
    pub(super) fn forward_loops<const VARIABLE_TIME: bool, const CANONICAL: bool>(&self, a: &mut [u64])
        requires
            old(a)@.len() == self.spec_size(),
            below(old(a)@, 4 * self.spec_modulus()),
        ensures
            below(final(a)@, if CANONICAL { self.spec_modulus() as int } else { 4 * self.spec_modulus() }),
            evaluations(old(a)@, final(a)@, self.root(), self.spec_modulus() as int),
    {
        proof { use_type_invariant(self); }
        let ghost p = self.p.value() as int;
        let ghost n = self.size as int;
        let ghost values = single_block(a@, self.root(), p);
        proof {
            halved(self.size);
            reveal(is_pow2);
        }
        let mut l = self.size >> 1;
        let mut m = 1;
        while l > 1
            invariant
                self.valid(),
                p == self.p.value(),
                n == self.size,
                a@.len() == n,
                values.len() == n,
                m >= 1, l >= 1, is_pow2(m as int), is_pow2(l as int), n == m * (2 * l),
                below(a@, 4 * p),
                blocks_evaluate(a@, values, 1, 2 * l, self.root(), p),
            decreases l,
        {
            self.forward_level::<VARIABLE_TIME, false>(a, m, l);
            proof {
                halved(l);
                let h = l >> 1;
                assert(2 * m <= n && n == (2 * m) * (2 * h)) by (nonlinear_arith)
                    requires n == m * (2 * l), l == 2 * h, l >= 1, m >= 1;
                doubled(m);
            }
            l >>= 1;
            m *= 2;
        }
        self.forward_level::<VARIABLE_TIME, CANONICAL>(a, m, 1);
        proof { unit_blocks(a@, old(a)@, values, self.root(), p); }
    }

    /// The backward transform. Inputs may be lazy, below 2p. Outputs are
    /// canonical.
    pub(super) fn backward_loops<const VARIABLE_TIME: bool>(&self, a: &mut [u64])
        requires
            old(a)@.len() == self.spec_size(),
            below(old(a)@, 2 * self.spec_modulus()),
        ensures
            below(final(a)@, self.spec_modulus() as int),
            evaluations(final(a)@, old(a)@, self.root(), self.spec_modulus() as int),
    {
        proof { use_type_invariant(self); }
        let ghost p = self.p.value() as int;
        let ghost n = self.size as int;
        let ghost values = ints(a@);
        proof {
            initial_blocks(a@, self.root(), p);
            halved(self.size);
            reveal(is_pow2);
            let h = self.size >> 1;
            assert(h * (2 * 1) == 2 * h) by (nonlinear_arith);
        }
        let mut l = 1;
        let mut m = self.size >> 1;
        while m > 0
            invariant
                self.valid(),
                p == self.p.value(),
                n == self.size,
                a@.len() == n,
                values.len() == n,
                l >= 1, is_pow2(l as int),
                m > 0 ==> is_pow2(m as int) && n == m * (2 * l),
                m == 0 ==> l == n,
                below(a@, 2 * p),
                blocks_evaluate(a@, values, l as int, l as int, self.root(), p),
            decreases m,
        {
            self.backward_level::<VARIABLE_TIME>(a, m, l);
            proof {
                halved(m);
                let h = m >> 1;
                assert(2 * l <= n) by (nonlinear_arith) requires n == m * (2 * l), m >= 1, l >= 1;
                doubled(l);
                if m >= 2 {
                    assert(n == h * (2 * (2 * l))) by (nonlinear_arith)
                        requires n == m * (2 * l), m == 2 * h;
                } else {
                    assert(n == 2 * l) by (nonlinear_arith) requires n == m * (2 * l), m == 1;
                }
            }
            l *= 2;
            m >>= 1;
        }

        let ghost unscaled_values = a@;
        let mut i = 0;
        while i < a.len()
            invariant
                self.valid(),
                p == self.p.value(),
                a@.len() == unscaled_values.len(),
                0 <= i <= a.len(),
                forall|k: int| 0 <= k < i ==> #[trigger] a@[k] < p
                    && a@[k] == (unscaled_values[k] * self.size_inv) % p,
                forall|k: int| i <= k < a.len() ==> #[trigger] a@[k] == unscaled_values[k],
            decreases a.len() - i,
        {
            a[i] = self.p.mul_shoup(a[i], self.size_inv, self.size_inv_shoup);
            i += 1;
        }
        proof {
            vstd::arithmetic::div_mod::lemma_small_mod(1, p as nat);
            assert forall|k: int| 0 <= k < n implies
                cong(#[trigger] a@[k] as int, unscaled_values[k] * self.size_inv, p) by {
                lemma_mod_twice(unscaled_values[k] * self.size_inv, p);
            }
            unscaled(unscaled_values, a@, old(a)@, self.size_inv as int, self.root(), p);
        }
    }

    /// The backward transform undoes the forward transform, even from lazy
    /// intermediate values, and returns the canonical residues of the input.
    proof fn backward_after_forward(&self, a: Seq<u64>, v: Seq<u64>, w: Seq<u64>, b: Seq<u64>)
        requires
            self.valid(), a.len() == self.spec_size(), b.len() == a.len(),
            evaluations(a, v, self.root(), self.spec_modulus() as int),
            w.len() == v.len(),
            forall|i: int| 0 <= i < v.len() ==>
                cong(#[trigger] v[i] as int, w[i] as int, self.spec_modulus() as int),
            evaluations(b, w, self.root(), self.spec_modulus() as int),
            below(b, self.spec_modulus() as int),
        ensures
            forall|k: int| 0 <= k < a.len() ==> #[trigger] b[k] == a[k] as int % self.spec_modulus() as int,
    {
        let p = self.p.value() as int;
        evaluations_injective(a, b, v, w, self.root(), p);
        assert forall|k: int| 0 <= k < a.len() implies #[trigger] b[k] == a[k] as int % p by {
            assert(cong(a[k] as int, b[k] as int, p));
            vstd::arithmetic::div_mod::lemma_small_mod(b[k] as nat, p as nat);
        }
    }

    /// The forward transform undoes the backward transform: both sides are the
    /// evaluations of the same coefficients.
    proof fn forward_after_backward(&self, a: Seq<u64>, c: Seq<u64>, b: Seq<u64>)
        requires
            self.valid(), a.len() == self.spec_size(),
            evaluations(c, a, self.root(), self.spec_modulus() as int),
            evaluations(c, b, self.root(), self.spec_modulus() as int),
            below(b, self.spec_modulus() as int),
        ensures
            b.len() == a.len(),
            forall|k: int| 0 <= k < a.len() ==> #[trigger] b[k] == a[k] as int % self.spec_modulus() as int,
    {
        let p = self.p.value() as int;
        assert forall|k: int| 0 <= k < a.len() implies #[trigger] b[k] == a[k] as int % p by {
            assert(cong(a[k] as int, b[k] as int, p));
            vstd::arithmetic::div_mod::lemma_small_mod(b[k] as nat, p as nat);
        }
    }

    /// Transforming a and b, multiplying pointwise, and transforming back
    /// computes a * b modulo X^n + 1.
    proof fn product_of_transforms(
        &self, a: Seq<u64>, b: Seq<u64>, u: Seq<u64>, v: Seq<u64>, w: Seq<u64>, c: Seq<u64>,
    )
        requires
            self.valid(), a.len() == self.spec_size(), b.len() == a.len(), c.len() == a.len(),
            evaluations(a, u, self.root(), self.spec_modulus() as int),
            evaluations(b, v, self.root(), self.spec_modulus() as int),
            w.len() == a.len(),
            forall|i: int| 0 <= i < w.len() ==>
                cong(#[trigger] w[i] as int, u[i] * v[i], self.spec_modulus() as int),
            evaluations(c, w, self.root(), self.spec_modulus() as int),
            below(c, self.spec_modulus() as int),
        ensures
            forall|k: int| 0 <= k < c.len() ==>
                #[trigger] c[k] == negacyclic(a, b, k, a.len()) % self.spec_modulus() as int,
    {
        let p = self.p.value() as int;
        evaluations_multiply(a, b, c, u, v, w, self.root(), p);
        assert forall|k: int| 0 <= k < c.len() implies
            #[trigger] c[k] == negacyclic(a, b, k, a.len()) % p by {
            assert(cong(c[k] as int, negacyclic(a, b, k, a.len()), p));
            vstd::arithmetic::div_mod::lemma_small_mod(c[k] as nat, p as nat);
        }
    }
}

/// Composition check on the executable transforms: a round trip in each
/// direction and a polynomial product, for any operator from the constructor.
#[cfg(verus_keep_ghost)]
fn clients(p: &crate::zq::Modulus, size: usize, a: &mut [u64], b: &mut [u64])
    requires
        old(a)@.len() == size, old(b)@.len() == size,
        below(old(a)@, 4 * p.value()), below(old(b)@, 4 * p.value()),
    ensures
        crate::ntt::predicates::ntt_supported(p.value(), size) ==> {
            &&& final(a)@.len() == size
            &&& final(b)@.len() == size
            &&& forall|k: int| 0 <= k < size ==> #[trigger] final(a)@[k]
                == negacyclic(old(a)@, old(b)@, k, size as nat) % p.value() as int
            &&& forall|k: int| 0 <= k < size ==> #[trigger] final(b)@[k]
                == old(b)@[k] as int % p.value() as int
        },
{
    if let Some(op) = NttOperator::new(p, size) {
        proof { use_type_invariant(&op); }
        let ghost (a0, b0) = (a@, b@);
        op.forward(a);
        op.forward_loops::<true, true>(b);
        let ghost (u, v) = (a@, b@);
        p.mul_vec(a, b);
        let ghost w = a@;
        proof {
            assert forall|i: int| 0 <= i < w.len() implies
                cong(#[trigger] w[i] as int, u[i] * v[i], p.value() as int) by {
                lemma_mod_twice(u[i] * v[i], p.value() as int);
            }
        }
        op.backward(a);
        op.backward_loops::<true>(b);
        proof {
            op.product_of_transforms(a0, b0, u, v, w, a@);
            op.backward_after_forward(b0, v, v, b@);
        }
        let ghost c = b@;
        op.forward(b);
        proof { op.forward_after_backward(v, c, b@); }
        let ghost d = b@;
        op.backward(b);
        proof {
            op.backward_after_forward(c, d, d, b@);
            assert forall|k: int| 0 <= k < size implies
                #[trigger] b@[k] == b0[k] as int % p.value() as int by {
                assert(b@[k] == c[k] as int % p.value() as int);
                lemma_mod_twice(b0[k] as int, p.value() as int);
            }
        }
    }
}

}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::zq::Modulus;

    fn mul(a: u64, b: u64, p: u64) -> u64 {
        (u128::from(a) * u128::from(b) % u128::from(p)) as u64
    }

    /// Check the proved relation with a direct evaluation: output i is the
    /// input polynomial at root^(2 bit_reverse(i) + 1).
    #[test]
    fn transforms_match_direct_evaluation() {
        let mut rng = rand::rng();
        for n in [8usize, 16, 64, 256] {
            for modulus in [7681, 65537, 4611686018326724609] {
                let p = Modulus::new(modulus).unwrap();
                let op = NttOperator::new(&p, n).unwrap().clone();
                let root = op.omegas[n / 2];
                let input = p.random_vec(n, &mut rng);
                let expected: Vec<u64> = (0..n)
                    .map(|i| {
                        let reversed = i.reverse_bits() >> (n.leading_zeros() + 1);
                        let x = p.pow(root, 2 * reversed as u64 + 1);
                        input.iter().rev().fold(0, |sum, &c| {
                            ((u128::from(mul(sum, x, modulus)) + u128::from(c))
                                % u128::from(modulus)) as u64
                        })
                    })
                    .collect();

                let mut lazy = input.clone();
                op.forward_loops::<true, false>(&mut lazy);
                assert!(lazy.iter().all(|&v| v < 4 * modulus));
                assert!(lazy.iter().zip(&expected).all(|(v, e)| v % modulus == *e));

                let (mut ct, mut vt) = (input.clone(), input.clone());
                op.forward_loops::<false, true>(&mut ct);
                op.forward_loops::<true, true>(&mut vt);
                assert_eq!(ct, expected, "n={n}, p={modulus}");
                assert_eq!(vt, expected, "n={n}, p={modulus}");
                op.backward_loops::<false>(&mut ct);
                op.backward_loops::<true>(&mut vt);
                assert_eq!(ct, input, "n={n}, p={modulus}");
                assert_eq!(vt, input, "n={n}, p={modulus}");
            }
        }
    }

    #[test]
    #[should_panic(expected = "NTT input length mismatch")]
    fn forward_rejects_other_lengths() {
        let op = NttOperator::new(&Modulus::new(7681).unwrap(), 16).unwrap();
        op.forward(&mut [0; 8]);
    }

    #[test]
    #[should_panic(expected = "NTT input length mismatch")]
    fn backward_rejects_other_lengths() {
        let op = NttOperator::new(&Modulus::new(7681).unwrap(), 16).unwrap();
        op.backward(&mut [0; 32]);
    }
}
