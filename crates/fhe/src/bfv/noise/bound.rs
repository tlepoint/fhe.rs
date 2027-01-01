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

    /// An upper bound on self / 2^k.
    // Verus specifies the arithmetic operators, not div_ceil.
    #[allow(clippy::manual_div_ceil)]
    pub(crate) fn div_pow2_ceil(self, k: u32) -> (res: Option<Self>)
        ensures res matches Some(r) ==> r.value() * pow2(k as nat) >= self.value(),
    {
        if self.exponent >= k {
            let r = UpperBound { mantissa: self.mantissa, exponent: self.exponent - k };
            proof {
                lemma_pow2_adds((self.exponent - k) as nat, k as nat);
                assert(r.value() * pow2(k as nat) == self.value()) by (nonlinear_arith)
                    requires
                        r.value() == self.mantissa * pow2((self.exponent - k) as nat),
                        self.value() == self.mantissa * pow2(self.exponent as nat),
                        pow2(self.exponent as nat) == pow2((self.exponent - k) as nat) * pow2(k as nat);
            }
            return Some(r);
        }
        let d = k - self.exponent;
        proof {
            lemma_pow2_adds(d as nat, self.exponent as nat);
            lemma_pow2_pos(self.exponent as nat);
            lemma_pow2_pos(d as nat);
        }
        if d >= 64 {
            // self < 2^64 2^e <= 2^k
            let r = UpperBound::from_u64(1);
            proof {
                lemma2_to64();
                if d > 64 {
                    vstd::arithmetic::power2::lemma_pow2_strictly_increases(64, d as nat);
                }
                assert(self.mantissa < pow2(d as nat));
                assert(self.value() <= pow2(k as nat)) by (nonlinear_arith)
                    requires
                        self.value() == self.mantissa * pow2(self.exponent as nat),
                        self.mantissa < pow2(d as nat),
                        pow2(k as nat) == pow2(d as nat) * pow2(self.exponent as nat),
                        pow2(self.exponent as nat) > 0;
                assert(r.value() == 1);
                assert(r.value() * pow2(k as nat) == pow2(k as nat));
            }
            return Some(r);
        }
        proof {
            lemma_u128_pow2_no_overflow(d as nat);
            lemma_u128_shl_is_mul(1, d as u128);
            lemma2_to64();
            vstd::arithmetic::power2::lemma2_to64_rest();
            if d < 63 {
                vstd::arithmetic::power2::lemma_pow2_strictly_increases(d as nat, 63);
            }
        }
        let pw: u128 = 1u128 << (d as u128);
        let r = (self.mantissa as u128 + (pw - 1)) / pw;
        proof {
            let x = self.mantissa as u128 + (pw - 1);
            vstd::arithmetic::div_mod::lemma_fundamental_div_mod(x as int, pw as int);
            vstd::arithmetic::div_mod::lemma_mod_bound(x as int, pw as int);
            assert(r * pw >= self.mantissa) by (nonlinear_arith)
                requires x as int == pw * r + (x as int) % (pw as int), (x as int) % (pw as int) < pw, x == self.mantissa + pw - 1;
            assert(r <= self.mantissa) by (nonlinear_arith)
                requires r * pw <= x, x == self.mantissa + pw - 1, pw >= 2, r >= 0;
        }
        let res = UpperBound::from_u64(r as u64);
        proof {
            assert(res.value() * pow2(k as nat) >= self.value()) by (nonlinear_arith)
                requires
                    res.value() == r,
                    r * pw >= self.mantissa,
                    pw == pow2(d as nat),
                    self.value() == self.mantissa * pow2(self.exponent as nat),
                    pow2(k as nat) == pow2(d as nat) * pow2(self.exponent as nat),
                    pow2(self.exponent as nat) > 0;
        }
        Some(res)
    }

    /// An upper bound on self / d.
    // Verus specifies the arithmetic operators, not is_multiple_of.
    #[allow(clippy::manual_is_multiple_of)]
    pub(crate) fn div_ceil(self, d: u64) -> (res: Option<Self>)
        requires d >= 1,
        ensures res matches Some(r) ==> d * r.value() >= self.value(),
    {
        let s: u32 = if self.exponent < 63 { self.exponent } else { 63 };
        proof {
            lemma_u128_pow2_no_overflow(s as nat);
            lemma2_to64();
            vstd::arithmetic::power2::lemma2_to64_rest();
            if s < 63 {
                vstd::arithmetic::power2::lemma_pow2_strictly_increases(s as nat, 63);
            }
            lemma_pow2_pos(s as nat);
            assert(self.mantissa * pow2(s as nat) < 0x1_0000_0000_0000_0000 * 0x8000_0000_0000_0000)
                by (nonlinear_arith)
                requires self.mantissa < 0x1_0000_0000_0000_0000, pow2(s as nat) <= 0x8000_0000_0000_0000,
                    pow2(s as nat) > 0;
            lemma_u128_shl_is_mul(self.mantissa as u128, s as u128);
        }
        let x: u128 = (self.mantissa as u128) << (s as u128);
        let dd = d as u128;
        let q = x / dd;
        let r = if x % dd == 0 { q } else { q + 1 };
        let e = (self.exponent - s) as u64;
        proof {
            vstd::arithmetic::div_mod::lemma_fundamental_div_mod(x as int, dd as int);
            vstd::arithmetic::div_mod::lemma_mod_bound(x as int, dd as int);
            assert(dd * r >= x) by (nonlinear_arith)
                requires x as int == dd * q + (x as int) % (dd as int), 0 <= (x as int) % (dd as int) < dd, r == (if x % dd == 0 { q as int } else { q + 1 });
        }
        let res = Self::normalize(r, e);
        proof {
            lemma_pow2_adds(e as nat, s as nat);
            if let Some(v) = res {
                assert(d * v.value() >= self.value()) by (nonlinear_arith)
                    requires
                        v.value() >= r * pow2(e as nat),
                        d * r >= x,
                        x == self.mantissa * pow2(s as nat),
                        self.value() == self.mantissa * pow2(self.exponent as nat),
                        pow2(self.exponent as nat) == pow2(e as nat) * pow2(s as nat),
                        pow2(e as nat) >= 0, d >= 1;
            }
        }
        res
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

/// The bound after a ciphertext multiplication, before relinearization:
/// 2^33 (b - 1 - K2) >= n (b1 + b2 + 2) (t K (2^32 + 1) + 3 * 2^31), with
/// K = 1 + n S and K2 = 1 + n S + n^2 S^2.
pub(crate) open spec fn mul_formula(t: int, n: int, sb: int, b1: int, b2: int, b: int) -> bool {
    let k = 1 + n * sb;
    let k2 = 1 + n * sb + n * (n * sb * sb);
    8589934592 * (b - 1 - k2) >= n * (b1 + b2 + 2) * (t * k * 4294967297 + 6442450944)
}

macro_rules! try_some {
    ($e:expr) => { match $e { Some(v) => v, None => { return None; } } };
}

pub(crate) fn multiplication(t: UpperBound, n: UpperBound, sb: UpperBound, b1: UpperBound, b2: UpperBound)
    -> (res: Option<UpperBound>)
    ensures res matches Some(r) ==> mul_formula(t.value(), n.value(), sb.value(), b1.value(), b2.value(), r.value()),
{
    let one = UpperBound::from_u64(1);
    let ns = try_some!(n.mul(sb));
    let k = try_some!(one.add(ns));
    let nss = try_some!(ns.mul(sb));
    let nnss = try_some!(n.mul(nss));
    let k2 = try_some!(k.add(nnss));
    let s1 = try_some!(b1.add(b2));
    let s1 = try_some!(s1.add(UpperBound::from_u64(2)));
    let tk = try_some!(t.mul(k));
    let tkc = try_some!(tk.mul(UpperBound::from_u64(4294967297)));
    let inner = try_some!(tkc.add(UpperBound::from_u64(6442450944)));
    let ns1 = try_some!(n.mul(s1));
    let y = try_some!(ns1.mul(inner));
    let z = try_some!(y.div_pow2_ceil(33));
    let z1 = try_some!(z.add(one));
    let res = z1.add(k2);
    proof {
        value_nonneg(n); value_nonneg(sb); value_nonneg(t); value_nonneg(b1); value_nonneg(b2);
        value_nonneg(ns); value_nonneg(nss); value_nonneg(k); value_nonneg(s1); value_nonneg(tk);
        value_nonneg(tkc); value_nonneg(ns1); value_nonneg(inner); value_nonneg(z);
        let (nv, sv, tv) = (n.value(), sb.value(), t.value());
        let kv = 1 + nv * sv;
        let k2v = 1 + nv * sv + nv * (nv * sv * sv);
        assert(k.value() >= kv);
        assert(nss.value() >= nv * sv * sv) by (nonlinear_arith)
            requires nss.value() >= ns.value() * sv, ns.value() >= nv * sv, sv >= 0;
        assert(nnss.value() >= nv * (nv * sv * sv)) by (nonlinear_arith)
            requires nnss.value() >= nv * nss.value(), nss.value() >= nv * sv * sv, nv >= 0;
        assert(k2.value() >= k2v);
        assert(tk.value() >= tv * kv) by (nonlinear_arith)
            requires tk.value() >= tv * k.value(), k.value() >= kv, tv >= 0;
        assert(inner.value() >= tv * kv * 4294967297 + 6442450944) by (nonlinear_arith)
            requires inner.value() >= tkc.value() + 6442450944, tkc.value() >= tk.value() * 4294967297,
                tk.value() >= tv * kv;
        let sv1 = b1.value() + b2.value() + 2;
        assert(ns1.value() >= nv * sv1) by (nonlinear_arith)
            requires ns1.value() >= nv * s1.value(), s1.value() >= sv1, nv >= 0;
        assert(tv * kv * 4294967297 + 6442450944 >= 0) by (nonlinear_arith) requires tv >= 0, kv >= 1;
        assert(nv * sv1 >= 0) by (nonlinear_arith) requires nv >= 0, sv1 >= 0;
        assert(y.value() >= nv * sv1 * (tv * kv * 4294967297 + 6442450944)) by (nonlinear_arith)
            requires y.value() >= ns1.value() * inner.value(), ns1.value() >= nv * sv1,
                inner.value() >= tv * kv * 4294967297 + 6442450944, nv * sv1 >= 0,
                tv * kv * 4294967297 + 6442450944 >= 0;
        vstd::arithmetic::power2::lemma2_to64_rest();
        assert(pow2(33) == 8589934592) by { vstd::arithmetic::power2::lemma2_to64(); }
        if let Some(r) = res {
            assert(r.value() >= z.value() + 1 + k2v);
            assert(8589934592 * (r.value() - 1 - k2v) >= nv * sv1 * (tv * kv * 4294967297 + 6442450944))
                by (nonlinear_arith)
                requires r.value() - 1 - k2v >= z.value(), z.value() * 8589934592 >= y.value(),
                    y.value() >= nv * sv1 * (tv * kv * 4294967297 + 6442450944);
        }
    }
    res
}

/// The noise added by key switching with k digits of at most db, key errors
/// of at most be, a secret of at most sb, and a special modulus p >= 2^pe:
/// 2^pe (r - 1 - n S) >= k (n db be).
pub(crate) fn key_switching(k: UpperBound, n: UpperBound, db: UpperBound, be: UpperBound, sb: UpperBound, pe: u32)
    -> (res: Option<UpperBound>)
    ensures res matches Some(r) ==>
        pow2(pe as nat) * (r.value() - 1 - n.value() * sb.value())
            >= k.value() * (n.value() * db.value() * be.value()),
{
    let n_d = try_some!(n.mul(db));
    let ndb = try_some!(n_d.mul(be));
    let x = try_some!(k.mul(ndb));
    let y = try_some!(x.div_pow2_ceil(pe));
    let ns = try_some!(n.mul(sb));
    let z = try_some!(y.add(UpperBound::from_u64(1)));
    let res = z.add(ns);
    proof {
        value_nonneg(n); value_nonneg(db); value_nonneg(be); value_nonneg(k); value_nonneg(n_d);
        value_nonneg(ndb);
        let (kv, nv, dv, ev) = (k.value(), n.value(), db.value(), be.value());
        assert(ndb.value() >= nv * dv * ev) by (nonlinear_arith)
            requires ndb.value() >= n_d.value() * ev, n_d.value() >= nv * dv, ev >= 0;
        assert(x.value() >= kv * (nv * dv * ev)) by (nonlinear_arith)
            requires x.value() >= kv * ndb.value(), ndb.value() >= nv * dv * ev, kv >= 0;
        lemma_pow2_pos(pe as nat);
        if let Some(r) = res {
            assert(pow2(pe as nat) * (r.value() - 1 - nv * sb.value()) >= kv * (nv * dv * ev))
                by (nonlinear_arith)
                requires r.value() >= y.value() + 1 + ns.value(), ns.value() >= nv * sb.value(),
                    y.value() * pow2(pe as nat) >= x.value(), x.value() >= kv * (nv * dv * ev),
                    pow2(pe as nat) > 0;
        }
    }
    res
}

/// The bound after switching down by the modulus ql:
/// 2 ql r >= 2 b + 2 (ql - 1) + ql (1 + n S).
pub(crate) fn switch_down(b: UpperBound, ql: u64, n: UpperBound, sb: UpperBound) -> (res: Option<UpperBound>)
    requires ql >= 1,
    ensures res matches Some(r) ==>
        2 * ql * r.value() >= 2 * b.value() + 2 * (ql - 1) + ql * (1 + n.value() * sb.value()),
{
    let c1 = try_some!(b.div_ceil(ql));
    let ns = try_some!(n.mul(sb));
    let k = try_some!(ns.add(UpperBound::from_u64(1)));
    let c2 = try_some!(k.div_pow2_ceil(1));
    let c = try_some!(c1.add(c2));
    let res = c.add(UpperBound::from_u64(1));
    proof {
        assert(pow2(1) == 2) by { vstd::arithmetic::power2::lemma2_to64(); }
        if let Some(r) = res {
            let nsv = n.value() * sb.value();
            assert(2 * ql * r.value() >= 2 * b.value() + 2 * (ql - 1) + ql * (1 + nsv)) by (nonlinear_arith)
                requires r.value() >= c1.value() + c2.value() + 1, ql * c1.value() >= b.value(),
                    c2.value() * 2 >= k.value(), k.value() >= nsv + 1, ql >= 1;
        }
    }
    res
}

/// The rounding noise of the product accumulator after k products:
/// (k + 1) K2, with K2 = 1 + n S + n^2 S^2.
pub(crate) fn accumulation_rounding(k: UpperBound, n: UpperBound, sb: UpperBound) -> (res: Option<UpperBound>)
    ensures res matches Some(r) ==>
        r.value() >= (k.value() + 1) * (1 + n.value() * sb.value() + n.value() * (n.value() * sb.value() * sb.value())),
{
    let one = UpperBound::from_u64(1);
    let ns = try_some!(n.mul(sb));
    let nss = try_some!(ns.mul(sb));
    let nnss = try_some!(n.mul(nss));
    let k2 = try_some!(one.add(ns));
    let k2 = try_some!(k2.add(nnss));
    let k1 = try_some!(k.add(one));
    let res = k1.mul(k2);
    proof {
        value_nonneg(n); value_nonneg(sb); value_nonneg(k); value_nonneg(ns); value_nonneg(nss);
        let (nv, sv) = (n.value(), sb.value());
        assert(nss.value() >= nv * sv * sv) by (nonlinear_arith)
            requires nss.value() >= ns.value() * sv, ns.value() >= nv * sv, sv >= 0;
        assert(nnss.value() >= nv * (nv * sv * sv)) by (nonlinear_arith)
            requires nnss.value() >= nv * nss.value(), nss.value() >= nv * sv * sv, nv >= 0;
        let k2v = 1 + nv * sv + nv * (nv * sv * sv);
        assert(k2.value() >= k2v);
        assert(nv * sv >= 0) by (nonlinear_arith) requires nv >= 0, sv >= 0;
        assert(nv * (nv * sv * sv) >= 0) by (nonlinear_arith) requires nv >= 0, sv >= 0;
        if let Some(r) = res {
            assert(r.value() >= (k.value() + 1) * k2v) by (nonlinear_arith)
                requires r.value() >= k1.value() * k2.value(), k1.value() >= k.value() + 1,
                    k2.value() >= k2v, k2v >= 1, k.value() >= 0;
        }
    }
    res
}

/// The error of a collective relinearization key:
/// n sb eb + n ub eb + eb + eb.
pub(crate) fn collective_key_error(n: UpperBound, sb: UpperBound, ub: UpperBound, eb: UpperBound) -> (res: Option<UpperBound>)
    ensures res matches Some(r) ==>
        r.value() >= n.value() * sb.value() * eb.value() + n.value() * ub.value() * eb.value() + eb.value() + eb.value(),
{
    let ns = try_some!(n.mul(sb));
    let x = try_some!(ns.mul(eb));
    let nu = try_some!(n.mul(ub));
    let y = try_some!(nu.mul(eb));
    let z = try_some!(x.add(y));
    let z = try_some!(z.add(eb));
    let res = z.add(eb);
    proof {
        value_nonneg(n); value_nonneg(sb); value_nonneg(ub); value_nonneg(eb);
        value_nonneg(ns); value_nonneg(nu);
        assert(x.value() >= n.value() * sb.value() * eb.value()) by (nonlinear_arith)
            requires x.value() >= ns.value() * eb.value(), ns.value() >= n.value() * sb.value(), eb.value() >= 0;
        assert(y.value() >= n.value() * ub.value() * eb.value()) by (nonlinear_arith)
            requires y.value() >= nu.value() * eb.value(), nu.value() >= n.value() * ub.value(), eb.value() >= 0;
    }
    res
}
} // verus!
