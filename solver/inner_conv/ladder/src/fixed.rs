//! Signed fixed point of F fraction words and I integer words, two's complement. Sums wrap. A sum of products is one call
//! that takes all its terms: it adds a column of word products over every term, keeping the low and high halves apart, and
//! carries once a column. The columns below F - 1 are left out, so the result is at or below the exact sum, by less than
//! 1 + (F - 1) terms units of the last place.

use multidouble::big::Big;
use std::ops::{Add, Mul, Neg, Sub};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
#[repr(C)]
pub struct Fixed<const F: usize, const I: usize> {
    frac: [u64; F],
    int: [u64; I],
}

/// column C of the products a b over the terms, plus the carry from the column below
#[inline(always)]
fn column<'a, const F: usize, const I: usize, const C: usize>(
    terms: impl Iterator<Item = (&'a Fixed<F, I>, &'a Fixed<F, I>)>,
    carry: &mut i128,
    r: &mut Fixed<F, I>,
) {
    let n = F + I;
    if C + 1 < F || C >= n + F || C > 2 * n - 2 {
        return;
    }
    let (i0, i1) = if C < n { (0, C) } else { (C - n + 1, n - 1) };
    let (mut lo, mut hi) = (0u128, 0i128);
    // a plain loop: through `for_each` the body was not inlined
    for (a, b) in terms {
        let (a, b) = (a.words(), b.words());
        for i in i0..i1 + 1 {
            let j = C - i;
            // the top words carry the signs
            if i == n - 1 || j == n - 1 {
                let x = if i == n - 1 {
                    a[i] as i64 as i128
                } else {
                    a[i] as i128
                };
                let y = if j == n - 1 {
                    b[j] as i64 as i128
                } else {
                    b[j] as i128
                };
                let p = x.wrapping_mul(y);
                lo += p as u64 as u128;
                hi += (p >> 64) as i64 as i128;
            } else {
                let p = a[i] as u128 * b[j] as u128;
                lo += p as u64 as u128;
                hi += (p >> 64) as i128;
            }
        }
    }
    let lo = (lo as i128) + *carry;
    if C >= F {
        r.words_mut()[C - F] = lo as u64;
    }
    *carry = (lo >> 64) + hi;
}

impl<const F: usize, const I: usize> Fixed<F, I> {
    pub const ZERO: Self = Fixed {
        frac: [0; F],
        int: [0; I],
    };
    pub const ONE: Self = {
        let mut int = [0; I];
        int[0] = 1;
        Fixed { frac: [0; F], int }
    };

    #[inline(always)]
    pub fn words(&self) -> &[u64] {
        // SAFETY: repr(C) puts the two u64 arrays one after the other with no padding
        unsafe { std::slice::from_raw_parts((self as *const Self).cast(), F + I) }
    }

    #[inline(always)]
    fn words_mut(&mut self) -> &mut [u64] {
        // SAFETY: as in `words`
        unsafe { std::slice::from_raw_parts_mut((self as *mut Self).cast(), F + I) }
    }

    /// the sum of a b over the terms
    #[inline(always)]
    pub fn dot<'a>(terms: impl Iterator<Item = (&'a Self, &'a Self)> + Clone) -> Self {
        const {
            assert!(
                I >= 1 && 2 * F + I <= 32,
                "columns 0 to 31 are written out below"
            )
        }
        let mut carry = 0;
        let mut r = Self::ZERO;
        macro_rules! columns {
            ($($c:literal)+) => {
                $(column::<F, I, $c>(terms.clone(), &mut carry, &mut r);)+
            };
        }
        #[cfg(not(feature = "mutate_column"))]
        columns!(0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31);
        // the control leaves out the lowest column that is kept
        #[cfg(feature = "mutate_column")]
        {
            macro_rules! kept {
                ($($c:literal)+) => {
                    $(if $c + 1 != F {
                        column::<F, I, $c>(terms.clone(), &mut carry, &mut r);
                    })+
                };
            }
            kept!(0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31);
        }
        r
    }

    #[inline(always)]
    pub fn is_negative(&self) -> bool {
        self.int[I - 1] >> 63 != 0
    }

    /// times an integer
    #[inline]
    pub fn mul_int(self, k: i64) -> Self {
        let mut r = Self::ZERO;
        let m = k.unsigned_abs() as u128;
        let negative = self.is_negative();
        let a = if negative { -self } else { self };
        let mut c = 0u128;
        for (r, &a) in r.words_mut().iter_mut().zip(a.words()) {
            c += a as u128 * m;
            *r = c as u64;
            c >>= 64;
        }
        if negative != (k < 0) {
            -r
        } else {
            r
        }
    }

    /// divided by an integer, toward zero
    #[inline]
    pub fn div_int(self, k: u64) -> Self {
        let mut r = Self::ZERO;
        let negative = self.is_negative();
        let a = if negative { -self } else { self };
        let mut c = 0u128;
        for (r, &a) in r.words_mut().iter_mut().zip(a.words()).rev() {
            c = (c << 64) | a as u128;
            *r = (c / k as u128) as u64;
            c %= k as u128;
        }
        if negative {
            -r
        } else {
            r
        }
    }

    /// within [-units, units) of zero, in units of the last place, for units up to 2^63
    #[inline(always)]
    pub fn within(&self, units: u64) -> bool {
        let sign = if self.is_negative() { u64::MAX } else { 0 };
        let w = self.words();
        w[1..].iter().all(|&x| x == sign) && (w[0] ^ sign) < units
    }

    /// x rounded to the nearest last place, ties to even; None when it does not fit
    pub fn from_big<const L: usize>(x: Big<L>) -> Option<Self> {
        let mut r = Self::ZERO;
        if x.is_zero() {
            return Some(r);
        }
        // |x| = m 2^s units of the last place
        let s = x.exponent() + 64 * (F as i64 - L as i64);
        if x.exponent() + 64 * F as i64 > 64 * (F + I) as i64 - 1 {
            return None;
        }
        let m = x.limbs();
        let bit = |i: i64| i >= 0 && i < 64 * L as i64 && m[i as usize / 64] >> (i % 64) & 1 != 0;
        let word = |from: i64| (0..64).fold(0u64, |w, i| w | u64::from(bit(from + i)) << i);
        for (k, w) in r.words_mut().iter_mut().enumerate() {
            *w = word(64 * k as i64 - s);
        }
        let below = -s - 1; // the place of the first bit that is dropped
        if below >= 0 && bit(below) && ((0..below.min(64 * L as i64)).any(bit) || bit(below + 1)) {
            for w in r.words_mut() {
                let (sum, carry) = w.overflowing_add(1);
                *w = sum;
                if !carry {
                    break;
                }
            }
            if r.is_negative() {
                return None;
            }
        }
        Some(if x.is_negative() { -r } else { r })
    }

    /// exact where L >= F + I
    pub fn to_big<const L: usize>(self) -> Big<L> {
        let negative = self.is_negative();
        let a = if negative { -self } else { self };
        Big::from_limbs(negative, a.words(), -64 * F as i64)
    }

    /// rounded to 64 bits and then to f64
    pub fn to_f64(self) -> f64 {
        let negative = self.is_negative();
        let a = if negative { -self } else { self };
        let w = a.words();
        let Some(top) = w.iter().rposition(|&x| x != 0) else {
            return 0.0;
        };
        let lz = w[top].leading_zeros();
        // the 64 bits from the leading one down, then whether a half or more was dropped
        let next = if top > 0 { w[top - 1] } else { 0 };
        let mut m = if lz == 0 {
            w[top]
        } else {
            w[top] << lz | next >> (64 - lz)
        };
        let rest = next << lz;
        let sticky = top > 1 && w[..top - 1].iter().any(|&x| x != 0);
        let mut e = 64 * (top as i32 - F as i32) - lz as i32;
        if rest >> 63 != 0 && (rest << 1 != 0 || sticky || m & 1 != 0) {
            let (up, carry) = m.overflowing_add(1);
            m = if carry { 1 << 63 } else { up };
            e += i32::from(carry);
        }
        let x = m as f64 * 2f64.powi(e);
        if negative {
            -x
        } else {
            x
        }
    }
}

impl<const F: usize, const I: usize> Add for Fixed<F, I> {
    type Output = Self;
    #[inline(always)]
    fn add(self, o: Self) -> Self {
        let mut r = Self::ZERO;
        let mut c = false;
        for ((r, &a), &b) in r.words_mut().iter_mut().zip(self.words()).zip(o.words()) {
            let (s, c1) = a.overflowing_add(b);
            let (s, c2) = s.overflowing_add(u64::from(c));
            *r = s;
            c = c1 | c2;
        }
        r
    }
}

impl<const F: usize, const I: usize> Sub for Fixed<F, I> {
    type Output = Self;
    #[inline(always)]
    fn sub(self, o: Self) -> Self {
        let mut r = Self::ZERO;
        let mut borrow = false;
        for ((r, &a), &b) in r.words_mut().iter_mut().zip(self.words()).zip(o.words()) {
            let (d, b1) = a.overflowing_sub(b);
            let (d, b2) = d.overflowing_sub(u64::from(borrow));
            *r = d;
            borrow = b1 | b2;
        }
        r
    }
}

impl<const F: usize, const I: usize> Neg for Fixed<F, I> {
    type Output = Self;
    #[inline(always)]
    fn neg(self) -> Self {
        Self::ZERO - self
    }
}

impl<const F: usize, const I: usize> Mul for Fixed<F, I> {
    type Output = Self;
    #[inline(always)]
    fn mul(self, o: Self) -> Self {
        Self::dot(std::iter::once((&self, &o)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// xorshift
    fn next(s: &mut u64) -> u64 {
        *s ^= *s << 13;
        *s ^= *s >> 7;
        *s ^= *s << 17;
        *s
    }

    /// a number below 2^bits in size, of either sign, its words all random or all ones
    fn draw<const F: usize, const I: usize>(s: &mut u64, bits: u64) -> Fixed<F, I> {
        let mut x = Fixed::<F, I>::ZERO;
        let ones = next(s) % 8 == 0;
        for w in &mut x.words_mut()[..F] {
            *w = if ones { u64::MAX } else { next(s) };
        }
        x.words_mut()[F] = next(s) % (1 << bits);
        if next(s) % 2 == 0 {
            -x
        } else {
            x
        }
    }

    /// what the columns below F - 1 of one product hold
    fn left_out<const F: usize, const I: usize>(a: &Fixed<F, I>, b: &Fixed<F, I>) -> Big<15> {
        let mut sum = Big::<15>::ZERO;
        for c in 0..F - 1 {
            for i in 0..=c {
                let p = a.words()[i] as u128 * b.words()[c - i] as u128;
                let limbs = [p as u64, (p >> 64) as u64];
                sum = sum + Big::from_limbs(false, &limbs, 64 * (c as i64 - 2 * F as i64));
            }
        }
        sum
    }

    /// the dot of `x` and `y` against the same sum in Big<15>, which holds every product exactly
    fn compare<const F: usize, const I: usize>(x: &[Fixed<F, I>], y: &[Fixed<F, I>]) {
        let got = Fixed::dot(x.iter().zip(y)).to_big::<15>();
        let (mut exact, mut out) = (Big::<15>::ZERO, Big::<15>::ZERO);
        for (a, b) in x.iter().zip(y) {
            exact = exact + a.to_big::<15>() * b.to_big::<15>();
            out = out + left_out(a, b);
        }
        // the last place is cut off, nothing else
        let cut = exact - out - got;
        let unit = Big::<15>::pow2(-64 * F as i64);
        assert!(
            !cut.is_negative() && (unit - cut).to_f64() > 0.0,
            "{F}+{I} words, {} terms: {} units from the columns that are kept",
            x.len(),
            cut.ldexp(64 * F as i64).to_f64()
        );
    }

    fn check<const F: usize, const I: usize>(len: usize, seed: u64) {
        let mut s = seed;
        for _ in 0..100 {
            let x: Vec<Fixed<F, I>> = (0..len)
                .map(|_| {
                    let bits = 1 + next(&mut s) % 20;
                    draw(&mut s, bits)
                })
                .collect();
            let y: Vec<Fixed<F, I>> = (0..len)
                .map(|_| {
                    let bits = 1 + next(&mut s) % 20;
                    draw(&mut s, bits)
                })
                .collect();
            compare(&x, &y);
            // a large integer times a number below 2^-8, to reach the upper words
            let x: Vec<Fixed<F, I>> = (0..len)
                .map(|_| {
                    let mut a = Fixed::<F, I>::ZERO;
                    for w in &mut a.words_mut()[F..] {
                        *w = next(&mut s);
                    }
                    a.words_mut()[F + I - 1] >>= 2;
                    if next(&mut s) % 2 == 0 {
                        -a
                    } else {
                        a
                    }
                })
                .collect();
            let y: Vec<Fixed<F, I>> = (0..len)
                .map(|_| {
                    let mut b = Fixed::<F, I>::ZERO;
                    for w in &mut b.words_mut()[..F] {
                        *w = next(&mut s);
                    }
                    b.words_mut()[F - 1] >>= 8;
                    if next(&mut s) % 2 == 0 {
                        -b
                    } else {
                        b
                    }
                })
                .collect();
            compare(&x, &y);
        }
    }

    #[test]
    fn dot_is_the_exact_sum_less_the_low_columns() {
        for len in [1, 2, 7, 160] {
            check::<4, 2>(len, 1);
            check::<4, 3>(len, 2);
            check::<6, 4>(len, 3);
            check::<8, 4>(len, 4);
            check::<10, 4>(len, 5);
            check::<11, 3>(len, 6);
            check::<5, 8>(len, 7);
            check::<6, 8>(len, 8);
            check::<8, 5>(len, 9);
            check::<9, 6>(len, 10);
            check::<10, 7>(len, 11);
        }
    }

    #[test]
    fn big_round_trip_and_rounding() {
        let mut s = 5;
        for _ in 0..2000 {
            let x: Fixed<4, 2> = draw(&mut s, 60);
            assert_eq!(Fixed::from_big(x.to_big::<6>()), Some(x));
            let exact = x.to_big::<6>().to_f64();
            assert!(
                (x.to_f64() - exact).abs() <= exact.abs() * f64::EPSILON,
                "{x:?}"
            );
        }
        let unit = Big::<6>::pow2(-256);
        let half = unit.ldexp(-1);
        let at = |x: Big<6>| Fixed::<4, 2>::from_big(x).unwrap().to_big::<6>();
        assert_eq!(at(half), Big::ZERO);
        assert_eq!(at(unit + half), unit + unit);
        assert_eq!(at(-(unit + half)), -(unit + unit));
        assert_eq!(at(half + half.ldexp(-20)), unit);
        assert!(Fixed::<4, 2>::from_big(Big::<6>::pow2(127)).is_none());
        assert!(Fixed::<4, 2>::from_big(Big::<6>::pow2(126)).is_some());
        // rounded twice: 64 bits first, where the last term is lost and a tie is left
        let p = |e| Big::<6>::pow2(e);
        let x = Fixed::<4, 2>::from_big(p(0) + p(-53) + p(-70)).unwrap();
        assert_eq!(x.to_f64(), 1.0);
    }

    #[test]
    fn integers() {
        let x = Fixed::<4, 2>::from_big(Big::<6>::from_i64(-7)).unwrap();
        assert_eq!(x.mul_int(-3).to_f64(), 21.0);
        assert_eq!(x.div_int(2).to_f64(), -3.5);
        assert_eq!((x * x).to_f64(), 49.0);
        assert!(Fixed::<4, 2>::ZERO.within(1) && !x.within(256));
        assert!((Fixed::<4, 2>::ZERO - Fixed::from_big(Big::<6>::pow2(-249)).unwrap()).within(256));
    }
}
