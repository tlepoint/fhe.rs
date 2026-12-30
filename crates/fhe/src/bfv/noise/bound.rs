//! Upper bounds stored as mantissa * 2^exponent, and the bound computed by
//! each operation of `NoiseBound`. Every function is verified to never
//! underestimate the exact value.

#![cfg_attr(verus_keep_ghost, allow(unused_imports))]

#[cfg(verus_keep_ghost)]
use vstd::arithmetic::power2::{lemma_pow2_adds, lemma_pow2_pos, lemma2_to64, pow2};
#[cfg(verus_keep_ghost)]
use vstd::bits::{lemma_u128_pow2_no_overflow, lemma_u128_shl_is_mul};
use vstd::prelude::*;

verus! {

/// A nonnegative number mantissa * 2^exponent, used as an upper bound. Every
/// operation rounds up, so results never underestimate the exact value.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct UpperBound {
    pub(crate) mantissa: u64,
    pub(crate) exponent: u32,
}

impl UpperBound {
    /// The exact value.
    pub(crate) open spec fn value(self) -> int {
        self.mantissa * pow2(self.exponent as nat)
    }

    /// The exact value x.
    pub(crate) fn from_u64(x: u64) -> (res: Self)
        ensures res.value() == x,
    {
        proof {
            vstd::arithmetic::power2::lemma2_to64();
            assert(x as int * pow2(0) == x) by (nonlinear_arith) requires pow2(0) == 1;
        }
        UpperBound { mantissa: x, exponent: 0 }
    }

    /// An upper bound on every number below (top + 1) * 2^shift: the bound on
    /// a large integer whose quotient by 2^shift is top.
    pub(crate) fn above_shifted(top: u64, shift: u32) -> (res: Option<Self>)
        ensures res matches Some(r) ==> r.value() >= (top + 1) * pow2(shift as nat),
    {
        Self::normalize(top as u128 + 1, shift as u64)
    }

    /// Round p * 2^e up to a mantissa that fits in 64 bits.
    fn normalize(p: u128, e: u64) -> (res: Option<Self>)
        ensures res matches Some(r) ==> r.value() >= p * pow2(e as nat),
    {
        let mut p = p;
        let mut e = e;
        let ghost target = p * pow2(e as nat);
        while p > u64::MAX as u128
            invariant p * pow2(e as nat) >= target,
            decreases p,
        {
            if e == u64::MAX {
                return None;
            }
            proof {
                lemma_pow2_adds(e as nat, 1);
                vstd::arithmetic::power2::lemma2_to64();
                let (h, w) = (p / 2, pow2(e as nat) as int);
                lemma_pow2_pos(e as nat);
                assert((h + 1) * (w * 2) >= p * w) by (nonlinear_arith)
                    requires h == p / 2, w > 0;
                assert(pow2((e + 1) as nat) == w * 2);
            }
            p = p / 2 + 1;
            e += 1;
        }
        if e > u32::MAX as u64 {
            return None;
        }
        Some(UpperBound { mantissa: p as u64, exponent: e as u32 })
    }

    /// An upper bound on self + other, or None if it does not fit.
    pub(crate) fn add(self, other: Self) -> (res: Option<Self>)
        ensures res matches Some(r) ==> r.value() >= self.value() + other.value(),
    {
        let (big, small) = if self.exponent >= other.exponent { (self, other) } else { (other, self) };
        let d = big.exponent - small.exponent;
        let ghost bv = big.value();
        let ghost sv = small.value();
        if d < 64 {
            // Exact at the smaller exponent: big.mantissa * 2^d < 2^127.
            proof {
                lemma_u128_pow2_no_overflow(d as nat);
                vstd::arithmetic::power2::lemma2_to64();
                lemma_pow2_pos(d as nat);
                vstd::arithmetic::power2::lemma2_to64_rest();
                if d < 63 {
                    vstd::arithmetic::power2::lemma_pow2_strictly_increases(d as nat, 63);
                }
                assert(big.mantissa * pow2(d as nat) < 0x1_0000_0000_0000_0000 * 0x8000_0000_0000_0000)
                    by (nonlinear_arith)
                    requires big.mantissa < 0x1_0000_0000_0000_0000, pow2(d as nat) <= 0x8000_0000_0000_0000,
                        pow2(d as nat) > 0;
                lemma_u128_shl_is_mul(big.mantissa as u128, d as u128);
            }
            let shifted = (big.mantissa as u128) << (d as u128);
            let p = shifted + small.mantissa as u128;
            proof {
                lemma_pow2_adds(d as nat, small.exponent as nat);
                assert(big.exponent as nat == d as nat + small.exponent as nat);
                assert(p * pow2(small.exponent as nat) == bv + sv) by (nonlinear_arith)
                    requires
                        p == big.mantissa * pow2(d as nat) + small.mantissa,
                        bv == big.mantissa * pow2(big.exponent as nat),
                        sv == small.mantissa * pow2(small.exponent as nat),
                        pow2(big.exponent as nat) == pow2(d as nat) * pow2(small.exponent as nat);
            }
            Self::normalize(p, small.exponent as u64)
        } else {
            // small < 2^64 * 2^small.exponent <= 2^big.exponent.
            proof {
                vstd::arithmetic::power2::lemma2_to64();
                lemma_pow2_adds(64, small.exponent as nat);
                if 64 + small.exponent < big.exponent {
                    vstd::arithmetic::power2::lemma_pow2_strictly_increases(
                        (64 + small.exponent) as nat, big.exponent as nat);
                } else {
                    assert((64 + small.exponent) as nat == big.exponent as nat);
                }
                assert(pow2(64) == 0x1_0000_0000_0000_0000);
                lemma_pow2_pos(small.exponent as nat);
                assert(sv <= pow2(big.exponent as nat)) by (nonlinear_arith)
                    requires
                        sv == small.mantissa * pow2(small.exponent as nat),
                        small.mantissa < 0x1_0000_0000_0000_0000,
                        0x1_0000_0000_0000_0000 * pow2(small.exponent as nat) <= pow2(big.exponent as nat),
                        pow2(small.exponent as nat) > 0;
                assert((big.mantissa + 1) * pow2(big.exponent as nat) == bv + pow2(big.exponent as nat))
                    by (nonlinear_arith) requires bv == big.mantissa * pow2(big.exponent as nat);
            }
            Self::normalize(big.mantissa as u128 + 1, big.exponent as u64)
        }
    }

    /// An upper bound on self * other, or None if it does not fit.
    pub(crate) fn mul(self, other: Self) -> (res: Option<Self>)
        ensures res matches Some(r) ==> r.value() >= self.value() * other.value(),
    {
        proof {
            assert(self.mantissa * other.mantissa <= 0xffff_ffff_ffff_ffff * 0xffff_ffff_ffff_ffff)
                by (nonlinear_arith)
                requires self.mantissa <= 0xffff_ffff_ffff_ffff, other.mantissa <= 0xffff_ffff_ffff_ffff,
                    self.mantissa >= 0, other.mantissa >= 0;
        }
        let p = self.mantissa as u128 * other.mantissa as u128;
        let e = self.exponent as u64 + other.exponent as u64;
        proof {
            lemma_pow2_adds(self.exponent as nat, other.exponent as nat);
            assert(p * pow2(e as nat) == self.value() * other.value()) by (nonlinear_arith)
                requires
                    p == self.mantissa * other.mantissa,
                    pow2(e as nat) == pow2(self.exponent as nat) * pow2(other.exponent as nat);
        }
        Self::normalize(p, e)
    }
}


proof fn value_nonneg(x: UpperBound)
    ensures x.value() >= 0,
{
    assert(x.mantissa * pow2(x.exponent as nat) >= 0) by (nonlinear_arith)
        requires x.mantissa >= 0, pow2(x.exponent as nat) >= 0;
}

/// The bound after adding or subtracting ciphertexts: b1 + b2 + 1.
pub(crate) fn sum_plus_one(b1: UpperBound, b2: UpperBound) -> (res: Option<UpperBound>)
    ensures res matches Some(r) ==> r.value() >= b1.value() + b2.value() + 1,
{
    match b1.add(b2) {
        Some(s) => s.add(UpperBound::from_u64(1)),
        None => None,
    }
}

/// The bound after negating, or adding or subtracting a plaintext: b + 1.
pub(crate) fn plus_one(b: UpperBound) -> (res: Option<UpperBound>)
    ensures res matches Some(r) ==> r.value() >= b.value() + 1,
{
    b.add(UpperBound::from_u64(1))
}

/// The bound after multiplying by a plaintext of l1 norm at most l: l (b + 1).
pub(crate) fn times_plus_one(l: UpperBound, b: UpperBound) -> (res: Option<UpperBound>)
    ensures res matches Some(r) ==> r.value() >= l.value() * (b.value() + 1),
{
    match plus_one(b) {
        Some(c) => {
            let res = l.mul(c);
            proof {
                value_nonneg(l);
                assert(l.value() * c.value() >= l.value() * (b.value() + 1)) by (nonlinear_arith)
                    requires l.value() >= 0, c.value() >= b.value() + 1;
            }
            res
        }
        None => None,
    }
}

/// The bound of a fresh public-key encryption: n bu bp + be1 + n be2 bs.
pub(crate) fn public_key_encryption(
    n: UpperBound, bu: UpperBound, bp: UpperBound, be1: UpperBound, be2: UpperBound, bs: UpperBound,
) -> (res: Option<UpperBound>)
    ensures res matches Some(r) ==>
        r.value() >= n.value() * bu.value() * bp.value() + be1.value()
            + n.value() * be2.value() * bs.value(),
{
    let nu = match n.mul(bu) { Some(v) => v, None => { return None; } };
    let x = match nu.mul(bp) { Some(v) => v, None => { return None; } };
    let ne = match n.mul(be2) { Some(v) => v, None => { return None; } };
    let y = match ne.mul(bs) { Some(v) => v, None => { return None; } };
    let z = match x.add(be1) { Some(v) => v, None => { return None; } };
    proof {
        value_nonneg(n); value_nonneg(bu); value_nonneg(bp); value_nonneg(be2); value_nonneg(bs);
        let (nv, uv, pv, ev, sv) = (n.value(), bu.value(), bp.value(), be2.value(), bs.value());
        assert(x.value() >= nv * uv * pv) by (nonlinear_arith)
            requires x.value() >= nu.value() * pv, nu.value() >= nv * uv, pv >= 0;
        assert(y.value() >= nv * ev * sv) by (nonlinear_arith)
            requires y.value() >= ne.value() * sv, ne.value() >= nv * ev, sv >= 0;
    }
    z.add(y)
}
} // verus!
