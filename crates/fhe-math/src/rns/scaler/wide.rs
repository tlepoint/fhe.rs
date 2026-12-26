//! The 256-bit accumulator of the RNS scaler, verified against its
//! mathematical value.

#![cfg_attr(verus_keep_ghost, allow(unused_imports))]

#[cfg(verus_keep_ghost)]
use vstd::arithmetic::div_mod::{lemma_fundamental_div_mod, lemma_fundamental_div_mod_converse};
#[cfg(verus_keep_ghost)]
use vstd::arithmetic::mul::{
    lemma_mul_is_distributive_add, lemma_mul_is_distributive_add_other_way,
};
#[cfg(verus_keep_ghost)]
use vstd::arithmetic::power2::{lemma_pow2_adds, lemma_pow2_pos, lemma2_to64, pow2};
#[cfg(verus_keep_ghost)]
use vstd::bits::{lemma_u128_pow2_no_overflow, lemma_u128_shl_is_mul, lemma_u128_shr_is_div};
use vstd::prelude::*;

verus! {

/// 2^128, the weight of the high word.
#[verifier::inline]
pub(super) open spec fn word() -> int { 0x1_0000_0000_0000_0000int * 0x1_0000_0000_0000_0000 }

/// 2^256, the modulus of the wrapping operations.
#[verifier::inline]
pub(super) open spec fn range() -> int {
    0x1_0000_0000_0000_0000int * 0x1_0000_0000_0000_0000 * 0x1_0000_0000_0000_0000 * 0x1_0000_0000_0000_0000
}

/// An unsigned 256-bit integer, also used in two's complement.
#[derive(Clone, Copy)]
pub(super) struct Wide {
    pub hi: u128,
    pub lo: u128,
}

proof fn split(x: u128)
    ensures
        x as int == (x >> 64) as int * 0x1_0000_0000_0000_0000 + (x as u64) as int,
        (x >> 64) < 0x1_0000_0000_0000_0000,
{
    assert(x == (x >> 64) * 0x1_0000_0000_0000_0000 + (x as u64) as u128) by (bit_vector);
    assert((x >> 64) < 0x1_0000_0000_0000_0000) by (bit_vector);
}

/// Schoolbook multiplication of two-digit numbers in base 2^64.
proof fn schoolbook(a1: int, a0: int, b1: int, b0: int, p00: int, p01: int, p10: int, p11: int)
    requires
        p00 == a0 * b0,
        p01 == a0 * b1,
        p10 == a1 * b0,
        p11 == a1 * b1,
    ensures ({
        let b = 0x1_0000_0000_0000_0000int;
        (a1 * b + a0) * (b1 * b + b0) == p11 * 0x1_0000_0000_0000_0000 * 0x1_0000_0000_0000_0000 + (p01 + p10) * 0x1_0000_0000_0000_0000 + p00
    }),
{
    let b = 0x1_0000_0000_0000_0000int;
    let (l, r) = (a1 * b + a0, b1 * b + b0);
    lemma_mul_is_distributive_add(l, b1 * b, b0);
    lemma_mul_is_distributive_add_other_way(b1 * b, a1 * b, a0);
    lemma_mul_is_distributive_add_other_way(b0, a1 * b, a0);
    assert((a1 * b) * (b1 * b) == (a1 * b1) * b * b) by (nonlinear_arith);
    assert(a0 * (b1 * b) == (a0 * b1) * b) by (nonlinear_arith);
    assert((a1 * b) * b0 == (a1 * b0) * b) by (nonlinear_arith);
}

proof fn digit_product(a: u64, b: u64)
    ensures 0 <= a * b <= 0xffff_ffff_ffff_ffff * 0xffff_ffff_ffff_ffff,
{
    assert(0 <= a * b <= 0xffff_ffff_ffff_ffff * 0xffff_ffff_ffff_ffff) by (nonlinear_arith)
        requires 0 <= a <= 0xffff_ffff_ffff_ffff, 0 <= b <= 0xffff_ffff_ffff_ffff;
}

impl Wide {
    pub(super) open spec fn val(self) -> int { self.hi * 0x1_0000_0000_0000_0000 * 0x1_0000_0000_0000_0000 + self.lo }

    /// The two's complement reading of a value.
    pub(super) open spec fn signed(self) -> int {
        if self.val() < range() / 2 { self.val() } else { self.val() - range() }
    }

    pub(super) const ZERO: Wide = Wide { hi: 0, lo: 0 };

    /// The exact product of two 128-bit integers.
    #[inline(always)]
    pub(super) fn mul(a: u128, b: u128) -> (r: Wide)
        ensures r.val() == a * b,
    {
        let (a1, a0) = ((a >> 64) as u64, a as u64);
        let (b1, b0) = ((b >> 64) as u64, b as u64);
        proof {
            split(a);
            split(b);
            digit_product(a0, b0);
            digit_product(a0, b1);
            digit_product(a1, b0);
            digit_product(a1, b1);
        }
        let p00 = a0 as u128 * b0 as u128;
        let p01 = a0 as u128 * b1 as u128;
        let p10 = a1 as u128 * b0 as u128;
        let p11 = a1 as u128 * b1 as u128;
        proof {
            split(p00);
            split(p01);
            split(p10);
        }
        let mid = (p00 >> 64) + (p01 as u64) as u128 + (p10 as u64) as u128;
        let mid_lo = mid as u64;
        let p00_lo = p00 as u64;
        proof {
            split(mid);
            assert(mid >> 64 <= 2) by (bit_vector)
                requires mid < 0x3_0000_0000_0000_0000;
            assert((mid_lo as u128) << 64 | (p00_lo as u128)
                == mid_lo * 0x1_0000_0000_0000_0000 + p00_lo) by (bit_vector);
            schoolbook(a1 as int, a0 as int, b1 as int, b0 as int,
                p00 as int, p01 as int, p10 as int, p11 as int);
        }
        Wide {
            hi: p11 + (p01 >> 64) + (p10 >> 64) + (mid >> 64),
            lo: (mid_lo as u128) << 64 | p00_lo as u128,
        }
    }

    #[inline(always)]
    pub(super) fn wrapping_add(self, b: Wide) -> (r: Wide)
        ensures
            r.val() == if self.val() + b.val() < range() { self.val() + b.val() }
                else { self.val() + b.val() - range() },
    {
        let lo = self.lo.wrapping_add(b.lo);
        let carry = (lo < self.lo) as u128;
        Wide { hi: self.hi.wrapping_add(b.hi).wrapping_add(carry), lo }
    }

    #[inline(always)]
    pub(super) fn wrapping_sub(self, b: Wide) -> (r: Wide)
        ensures
            r.val() == if self.val() >= b.val() { self.val() - b.val() }
                else { self.val() - b.val() + range() },
    {
        let borrow = (self.lo < b.lo) as u128;
        Wide {
            hi: self.hi.wrapping_sub(b.hi).wrapping_sub(borrow),
            lo: self.lo.wrapping_sub(b.lo),
        }
    }

    /// The bitwise complement, which is `-x - 1` in two's complement.
    #[inline(always)]
    pub(super) fn not(self) -> (r: Wide)
        ensures r.val() == range() - 1 - self.val(),
    {
        let (hi, lo) = (self.hi, self.lo);
        proof {
            assert(!hi == u128::MAX - hi) by (bit_vector);
            assert(!lo == u128::MAX - lo) by (bit_vector);
        }
        Wide { hi: !hi, lo: !lo }
    }

    /// Whether the two's complement reading is negative.
    #[inline(always)]
    pub(super) fn is_negative(self) -> (r: bool)
        ensures r == (self.signed() < 0),
    {
        let hi = self.hi;
        proof {
            assert((hi >> 127 != 0) == (hi >= 0x8000_0000_0000_0000_0000_0000_0000_0000u128))
                by (bit_vector);
        }
        hi >> 127 != 0
    }

    /// The low word of the value shifted right by `k` bits, which is the whole
    /// quotient whenever that quotient fits in 128 bits.
    #[inline(always)]
    pub(super) fn shr_low(self, k: u32) -> (r: u128)
        requires 1 <= k <= 127,
        ensures self.hi < pow2(k as nat) ==> r == self.val() / pow2(k as nat) as int,
    {
        let (hi, lo) = (self.hi, self.lo);
        proof {
            if hi < pow2(k as nat) {
                shift_right(hi, lo, k);
            }
        }
        hi << (128 - k) | lo >> k
    }
}

proof fn shift_right(hi: u128, lo: u128, k: u32)
    requires 1 <= k <= 127, hi < pow2(k as nat),
    ensures (hi << ((128 - k) as u32) | lo >> k) as int
        == (hi * 0x1_0000_0000_0000_0000 * 0x1_0000_0000_0000_0000 + lo) / pow2(k as nat) as int,
{
    let up = (128 - k) as u32;
    let (d, u) = (pow2(k as nat) as int, pow2(up as nat) as int);
    lemma_pow2_pos(k as nat);
    lemma_pow2_pos(up as nat);
    lemma_pow2_adds(k as nat, up as nat);
    lemma_pow2_adds(64, 64);
    lemma2_to64();
    assert(d * u == word());
    assert((hi + 1) * u <= d * u) by (nonlinear_arith) requires hi + 1 <= d, 0 < u;
    assert((hi + 1) * u == hi * u + u) by (nonlinear_arith);
    lemma_u128_pow2_no_overflow(up as nat);
    lemma_u128_shl_is_mul(hi, up as u128);
    lemma_u128_shr_is_div(lo, k as u128);
    assert(hi << up == hi << (up as u128)) by (bit_vector) requires up < 128;
    assert(lo >> k == lo >> (k as u128)) by (bit_vector) requires k < 128;
    let (a, b) = (hi << up, lo >> k);
    assert(a | b == add(a, b)) by (bit_vector)
        requires a == hi << up, b == lo >> k, up == sub(128, k), 1 <= k <= 127;
    lemma_fundamental_div_mod(lo as int, d);
    let (q, r) = (lo as int / d, lo as int % d);
    assert(0 <= q < u) by (nonlinear_arith)
        requires lo as int == d * q + r, 0 <= r < d, 0 <= lo < d * u, 0 < d, 0 < u;
    assert(hi * (d * u) + (d * q + r) == (hi * u + q) * d + r) by (nonlinear_arith);
    lemma_fundamental_div_mod_converse(hi * 0x1_0000_0000_0000_0000 * 0x1_0000_0000_0000_0000 + lo, d, hi * u + q, r);
}

}
