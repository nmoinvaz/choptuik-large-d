//! The solver's number types: a scalar, and eight of them side by side, stored part by part.

use crate::fixed::Fixed;
use multidouble::big::{Big, BigAcc};
use multidouble::dd::DD;
use multidouble::dv::{DDotAcc, DV};
use multidouble::od::OD;
use multidouble::ov::{ODotAcc, OV};
use multidouble::qd::QD;
use multidouble::real::Real;
use multidouble::simd::Simd;
use multidouble::v8::V8;
use std::marker::PhantomData;
use std::ops::Div;

pub const W: usize = 8;

/// the rows whose products a float64 part sums together, see `kern::gather`
pub const ROWS: usize = 32;

pub trait Num: Copy + Send + Sync + 'static {
    type T: crate::scalar::Scalar;
    /// the arithmetic of the constants and of the small systems
    type Wide: crate::scalar::Scalar + Div<Output = Self::Wide>;
    /// eight numbers as stored
    type Block: Copy + Send + Sync + 'static;
    /// eight numbers in registers
    type V<S: Simd>: Copy;
    /// eight running sums of products
    type Acc<S: Simd>: Copy;
    /// eight factors of a product, or one for all eight
    type F<'a, S: Simd>: Copy + Into<Self::V<S>>;
    const ZERO: Self::Block;
    /// the parts are combined when a row of theirs passes 2^TOP
    const TOP: i32;
    /// whether a part's products of the rows below a block of `ROWS` rows are summed once for the block
    const GATHER: bool = false;
    /// whether float64 parts may take the first steps
    const ROUGH: bool = false;
    /// digits written
    const DIGITS: usize;
    /// a solve counts as solved below this residual
    const SOLVED: f64;
    /// a sum is cut off at the last place, not rounded, so the order of the operations is part of the result
    const TRUNCATES: bool = false;
    /// the bits above the point, where numbers have a largest size
    const INTEGER_BITS: Option<i32> = None;

    fn parse(s: &str) -> Option<Self::Wide>;
    fn widen(x: Self::T) -> Self::Wide;
    fn narrow(x: Self::Wide) -> Self::T;
    /// whether `narrow` can take x
    fn fits(_x: Self::Wide) -> bool {
        true
    }
    /// |x| > |y|, as the choice of a pivot sees it
    fn larger(x: Self::Wide, y: Self::Wide) -> bool {
        crate::scalar::Scalar::to_f64(x).abs() > crate::scalar::Scalar::to_f64(y).abs()
    }
    /// x / k, with recip = 1/k
    #[inline(always)]
    fn over(x: Self::T, _k: usize, recip: Self::T) -> Self::T {
        x * recip
    }
    /// cos and sin of pi p / q
    fn cos_sin(p: u64, q: u64) -> (Self::Wide, Self::Wide);
    fn text(x: Self::T) -> String;
    /// negligible, taken as zero
    fn small(x: Self::T) -> bool;

    fn get(b: &Self::Block, j: usize) -> Self::T;
    fn set(b: &mut Self::Block, j: usize, x: Self::T);
    fn load<S: Simd>(b: &Self::Block) -> Self::V<S>;
    fn store<S: Simd>(v: Self::V<S>, b: &mut Self::Block);
    fn splat<S: Simd>(x: Self::T) -> Self::V<S>;
    fn zero<S: Simd>() -> Self::Acc<S>;
    /// a + x y
    fn add_prod<S: Simd>(a: &mut Self::Acc<S>, x: Self::V<S>, y: Self::V<S>);
    fn finish<S: Simd>(a: Self::Acc<S>) -> Self::V<S>;
    fn factor<S: Simd>(b: &Self::Block) -> Self::F<'_, S>;
    fn single<S: Simd>(x: &Self::T) -> Self::F<'_, S>;
    /// a whole sum: `before`, x y over the products, `after`; the two outer terms are added as they are. From lane
    /// `lanes` on every term is zero.
    #[inline(always)]
    fn sum<'a, S: Simd>(
        before: Option<Self::V<S>>,
        products: impl Iterator<Item = (Self::F<'a, S>, Self::F<'a, S>)> + Clone,
        after: Option<Self::V<S>>,
        _lanes: usize,
    ) -> Self::V<S> {
        let one = Self::splat::<S>(<Self::T as crate::scalar::Scalar>::ONE);
        let mut a = Self::zero::<S>();
        if let Some(x) = before {
            Self::add_prod::<S>(&mut a, one, x);
        }
        products.for_each(|(x, y)| Self::add_prod::<S>(&mut a, x.into(), y.into()));
        if let Some(x) = after {
            Self::add_prod::<S>(&mut a, one, x);
        }
        Self::finish::<S>(a)
    }
}

fn qd_cos_sin(p: u64, q: u64) -> (QD, QD) {
    let (s, c) = (QD::PI.mul_f(p as f64) / QD::from_f64(q as f64)).sin_cos();
    (c, s)
}

fn od_pi() -> OD {
    let mut pi = OD::from_dd(QD::PI.to_dd());
    // each step triples the digits of a start near pi
    for _ in 0..2 {
        pi = pi + pi.sin_cos().0;
    }
    pi
}

fn od_cos_sin(p: u64, q: u64) -> (OD, OD) {
    let pi = od_pi();
    let (s, c) = (pi.mul_f(p as f64) / OD::from_f64(q as f64)).sin_cos();
    (c, s)
}

/// cos and sin by their series, for |x| below 8
fn series<const N: usize>(x: Big<N>) -> (Big<N>, Big<N>) {
    let (mut c, mut s, mut t) = (Big::ZERO, Big::ZERO, Big::ONE);
    let mut k = 0;
    while !t.is_zero() && t.exponent() > -64 * N as i64 {
        match k % 4 {
            0 => c = c + t,
            1 => s = s + t,
            2 => c = c - t,
            _ => s = s - t,
        }
        k += 1;
        t = (t * x).div_u64(k);
    }
    (c, s)
}

fn big_cos_sin<const N: usize>(p: u64, q: u64) -> (Big<N>, Big<N>) {
    let mut pi = Big::<N>::from_od(od_pi());
    // as in `od_cos_sin`: one more step passes the 960 bits of the largest size
    if !cfg!(feature = "mutate_pi") {
        pi = pi + series(pi).1;
    }
    series((pi * Big::from_u64(p)).div_u64(q))
}

#[inline(always)]
fn small_at(x: f64, bits: u64) -> bool {
    x.abs() < f64::from_bits((1023 - bits) << 52)
}

#[derive(Clone, Copy)]
pub struct Double;

impl Num for Double {
    type T = f64;
    type Wide = QD;
    type Block = [f64; W];
    type V<S: Simd> = V8<S>;
    type Acc<S: Simd> = V8<S>;
    type F<'a, S: Simd> = V8<S>;
    const ZERO: Self::Block = [0.0; W];
    const TOP: i32 = 10; // at 24 the digits lost between two eliminations are missed
    const GATHER: bool = true;
    const DIGITS: usize = 17;
    const SOLVED: f64 = 1e-12;

    fn parse(s: &str) -> Option<QD> {
        <QD as Real>::parse(s).ok()
    }
    fn widen(x: f64) -> QD {
        QD::from_f64(x)
    }
    fn narrow(x: QD) -> f64 {
        x.to_f64()
    }
    fn cos_sin(p: u64, q: u64) -> (QD, QD) {
        qd_cos_sin(p, q)
    }
    fn text(x: f64) -> String {
        Real::to_sci(x, Self::DIGITS)
    }
    #[inline(always)]
    fn small(x: f64) -> bool {
        small_at(x, 110)
    }

    #[inline(always)]
    fn get(b: &Self::Block, j: usize) -> f64 {
        b[j]
    }
    #[inline(always)]
    fn set(b: &mut Self::Block, j: usize, x: f64) {
        b[j] = x;
    }
    #[inline(always)]
    fn load<S: Simd>(b: &Self::Block) -> V8<S> {
        V8::load(b)
    }
    #[inline(always)]
    fn store<S: Simd>(v: V8<S>, b: &mut Self::Block) {
        v.store(b);
    }
    #[inline(always)]
    fn splat<S: Simd>(x: f64) -> V8<S> {
        V8::splat(x)
    }
    #[inline(always)]
    fn zero<S: Simd>() -> V8<S> {
        V8::zero()
    }
    #[inline(always)]
    fn add_prod<S: Simd>(a: &mut V8<S>, x: V8<S>, y: V8<S>) {
        *a = x.fma(y, *a);
    }
    #[inline(always)]
    fn finish<S: Simd>(a: V8<S>) -> V8<S> {
        a
    }
    #[inline(always)]
    fn factor<S: Simd>(b: &Self::Block) -> V8<S> {
        Self::load::<S>(b)
    }
    #[inline(always)]
    fn single<S: Simd>(x: &f64) -> V8<S> {
        Self::splat::<S>(*x)
    }
}

#[derive(Clone, Copy)]
pub struct DoubleDouble;

impl Num for DoubleDouble {
    type T = DD;
    type Wide = QD;
    type Block = [[f64; W]; 2];
    type V<S: Simd> = DV<S>;
    type Acc<S: Simd> = DDotAcc<S>;
    type F<'a, S: Simd> = DV<S>;
    const ZERO: Self::Block = [[0.0; W]; 2];
    const TOP: i32 = 24;
    const ROUGH: bool = true;
    const DIGITS: usize = 36;
    const SOLVED: f64 = 1e-12;

    fn parse(s: &str) -> Option<QD> {
        <QD as Real>::parse(s).ok()
    }
    fn widen(x: DD) -> QD {
        QD::from_dd(x)
    }
    fn narrow(x: QD) -> DD {
        x.to_dd()
    }
    fn cos_sin(p: u64, q: u64) -> (QD, QD) {
        qd_cos_sin(p, q)
    }
    fn text(x: DD) -> String {
        OD::from_dd(x).to_sci(Self::DIGITS)
    }
    #[inline(always)]
    fn small(x: DD) -> bool {
        small_at(x.hi, 110)
    }

    #[inline(always)]
    fn get(b: &Self::Block, j: usize) -> DD {
        DD {
            hi: b[0][j],
            lo: b[1][j],
        }
    }
    #[inline(always)]
    fn set(b: &mut Self::Block, j: usize, x: DD) {
        b[0][j] = x.hi;
        b[1][j] = x.lo;
    }
    #[inline(always)]
    fn load<S: Simd>(b: &Self::Block) -> DV<S> {
        DV::load(&b[0], &b[1])
    }
    #[inline(always)]
    fn store<S: Simd>(v: DV<S>, b: &mut Self::Block) {
        let [hi, lo] = b;
        v.store(hi, lo);
    }
    #[inline(always)]
    fn splat<S: Simd>(x: DD) -> DV<S> {
        DV::splat(x)
    }
    #[inline(always)]
    fn zero<S: Simd>() -> DDotAcc<S> {
        DDotAcc::zero()
    }
    #[inline(always)]
    fn add_prod<S: Simd>(a: &mut DDotAcc<S>, x: DV<S>, y: DV<S>) {
        *a = a.add_prod(x, y);
    }
    #[inline(always)]
    fn finish<S: Simd>(mut a: DDotAcc<S>) -> DV<S> {
        if cfg!(feature = "mutate_sum") {
            a.e = V8::zero();
        }
        a.finish()
    }
    #[inline(always)]
    fn factor<S: Simd>(b: &Self::Block) -> DV<S> {
        Self::load::<S>(b)
    }
    #[inline(always)]
    fn single<S: Simd>(x: &DD) -> DV<S> {
        Self::splat::<S>(*x)
    }
}

#[derive(Clone, Copy)]
pub struct OctoDouble;

impl Num for OctoDouble {
    type T = OD;
    type Wide = OD;
    type Block = [[f64; W]; 8];
    type V<S: Simd> = OV<S>;
    type Acc<S: Simd> = ODotAcc<S>;
    type F<'a, S: Simd> = OV<S>;
    const ZERO: Self::Block = [[0.0; W]; 8];
    const TOP: i32 = 60;
    const DIGITS: usize = 80;
    const SOLVED: f64 = 1e-20;

    fn parse(s: &str) -> Option<OD> {
        <OD as Real>::parse(s).ok()
    }
    fn widen(x: OD) -> OD {
        x
    }
    fn narrow(x: OD) -> OD {
        x
    }
    fn cos_sin(p: u64, q: u64) -> (OD, OD) {
        od_cos_sin(p, q)
    }
    fn text(x: OD) -> String {
        x.to_sci(Self::DIGITS)
    }
    #[inline(always)]
    fn small(x: OD) -> bool {
        small_at(x.x[0], 248)
    }

    #[inline(always)]
    fn get(b: &Self::Block, j: usize) -> OD {
        OD {
            x: std::array::from_fn(|p| b[p][j]),
        }
    }
    #[inline(always)]
    fn set(b: &mut Self::Block, j: usize, x: OD) {
        for p in 0..8 {
            b[p][j] = x.x[p];
        }
    }
    #[inline(always)]
    fn load<S: Simd>(b: &Self::Block) -> OV<S> {
        OV::load(std::array::from_fn(|p| &b[p][..]))
    }
    #[inline(always)]
    fn store<S: Simd>(v: OV<S>, b: &mut Self::Block) {
        v.store(b.each_mut().map(|p| &mut p[..]));
    }
    #[inline(always)]
    fn splat<S: Simd>(x: OD) -> OV<S> {
        OV::splat(x)
    }
    #[inline(always)]
    fn zero<S: Simd>() -> ODotAcc<S> {
        ODotAcc::zero()
    }
    #[inline(always)]
    fn add_prod<S: Simd>(a: &mut ODotAcc<S>, x: OV<S>, y: OV<S>) {
        a.add_prod_mut(&x, &y);
    }
    #[inline(always)]
    fn finish<S: Simd>(a: ODotAcc<S>) -> OV<S> {
        a.finish()
    }
    #[inline(always)]
    fn factor<S: Simd>(b: &Self::Block) -> OV<S> {
        Self::load::<S>(b)
    }
    #[inline(always)]
    fn single<S: Simd>(x: &OD) -> OV<S> {
        Self::splat::<S>(*x)
    }
}

/// binary floating point of L 64-bit limbs, eight numbers one after another: it has no lane arithmetic
#[derive(Clone, Copy)]
pub struct Binary<const L: usize>;

impl<const L: usize> Num for Binary<L> {
    type T = Big<L>;
    type Wide = Big<L>;
    type Block = [Big<L>; W];
    type V<S: Simd> = [Big<L>; W];
    type Acc<S: Simd> = [BigAcc<L>; W];
    type F<'a, S: Simd> = [Big<L>; W];
    const ZERO: Self::Block = [Big::ZERO; W];
    const TOP: i32 = 60;
    const DIGITS: usize = 80;
    const SOLVED: f64 = 1e-20;

    fn parse(s: &str) -> Option<Big<L>> {
        <Big<L> as Real>::parse(s).ok()
    }
    fn widen(x: Big<L>) -> Big<L> {
        x
    }
    fn narrow(x: Big<L>) -> Big<L> {
        x
    }
    fn cos_sin(p: u64, q: u64) -> (Big<L>, Big<L>) {
        const { assert!(64 * L <= 384, "the tables are rounded from octo-double") }
        let (c, s) = od_cos_sin(p, q);
        (Big::from_od(c), Big::from_od(s))
    }
    fn text(x: Big<L>) -> String {
        x.to_sci(Self::DIGITS)
    }
    #[inline(always)]
    fn small(x: Big<L>) -> bool {
        x.is_zero() || x.exponent() <= -256
    }

    #[inline(always)]
    fn get(b: &[Big<L>; W], j: usize) -> Big<L> {
        b[j]
    }
    #[inline(always)]
    fn set(b: &mut [Big<L>; W], j: usize, x: Big<L>) {
        b[j] = x;
    }
    #[inline(always)]
    fn load<S: Simd>(b: &[Big<L>; W]) -> [Big<L>; W] {
        *b
    }
    #[inline(always)]
    fn store<S: Simd>(v: [Big<L>; W], b: &mut [Big<L>; W]) {
        *b = v;
    }
    #[inline(always)]
    fn splat<S: Simd>(x: Big<L>) -> [Big<L>; W] {
        [x; W]
    }
    #[inline(always)]
    fn zero<S: Simd>() -> [BigAcc<L>; W] {
        [BigAcc::new(); W]
    }
    #[inline(always)]
    fn add_prod<S: Simd>(a: &mut [BigAcc<L>; W], x: [Big<L>; W], y: [Big<L>; W]) {
        for j in 0..W {
            a[j].add_prod(&x[j], &y[j]);
        }
    }
    #[inline(always)]
    fn finish<S: Simd>(a: [BigAcc<L>; W]) -> [Big<L>; W] {
        std::array::from_fn(|j| a[j].finish())
    }
    #[inline(always)]
    fn factor<S: Simd>(b: &[Big<L>; W]) -> [Big<L>; W] {
        Self::load::<S>(b)
    }
    #[inline(always)]
    fn single<S: Simd>(x: &Big<L>) -> [Big<L>; W] {
        Self::splat::<S>(*x)
    }
}

/// eight factors of a product in fixed point, one a lane: eight numbers side by side, or one number for all lanes
#[derive(Clone, Copy)]
pub struct Lanes<'a, T> {
    first: *const T,
    step: usize,
    life: PhantomData<&'a T>,
}

impl<'a, T: Copy> Lanes<'a, T> {
    fn block(b: &'a [T; W]) -> Self {
        Lanes {
            first: b.as_ptr(),
            step: 1,
            life: PhantomData,
        }
    }
    fn one(x: &'a T) -> Self {
        Lanes {
            first: x,
            step: 0,
            life: PhantomData,
        }
    }
    #[inline(always)]
    fn lane(self, j: usize) -> &'a T {
        assert!(j < W);
        // SAFETY: `first` is the start of W numbers when the step is 1, and the one number when it is 0
        unsafe { &*self.first.add(j * self.step) }
    }
}

impl<const F: usize, const I: usize> From<Lanes<'_, Fixed<F, I>>> for [Fixed<F, I>; W] {
    fn from(x: Lanes<'_, Fixed<F, I>>) -> Self {
        std::array::from_fn(|j| *x.lane(j))
    }
}

/// fixed point of F fraction and I integer words, eight numbers one after another; the constants and the small systems
/// take binary floating point of the same N = F + I words
#[derive(Clone, Copy)]
pub struct Fix<const F: usize, const I: usize, const N: usize>;

impl<const F: usize, const I: usize, const N: usize> Num for Fix<F, I, N> {
    type T = Fixed<F, I>;
    type Wide = Big<N>;
    type Block = [Fixed<F, I>; W];
    type V<S: Simd> = [Fixed<F, I>; W];
    type Acc<S: Simd> = [Fixed<F, I>; W];
    type F<'a, S: Simd> = Lanes<'a, Fixed<F, I>>;
    const ZERO: Self::Block = [Fixed::ZERO; W];
    // the growth between two eliminations comes off the fraction words, so more than 4 integer words serve only a large step
    const TOP: i32 = 64 * (if I < 4 { I } else { 4 }) as i32 - 68;
    const DIGITS: usize = 19 * F + 4;
    const SOLVED: f64 = 1e-20;
    const TRUNCATES: bool = true;
    const INTEGER_BITS: Option<i32> = Some(64 * I as i32);

    fn parse(s: &str) -> Option<Big<N>> {
        const { assert!(N == F + I) }
        <Big<N> as Real>::parse(s).ok()
    }
    fn widen(x: Fixed<F, I>) -> Big<N> {
        x.to_big()
    }
    fn narrow(x: Big<N>) -> Fixed<F, I> {
        Fixed::from_big(x).expect("a number that fits")
    }
    fn fits(x: Big<N>) -> bool {
        Fixed::<F, I>::from_big(x).is_some()
    }
    fn larger(x: Big<N>, y: Big<N>) -> bool {
        let d = x.abs() - y.abs();
        !d.is_negative() && !d.is_zero()
    }
    #[inline(always)]
    fn over(x: Fixed<F, I>, k: usize, _recip: Fixed<F, I>) -> Fixed<F, I> {
        x.div_int(k as u64)
    }
    fn cos_sin(p: u64, q: u64) -> (Big<N>, Big<N>) {
        // octo-double holds the tables of up to 6 fraction words
        if F > 6 {
            return big_cos_sin(p, q);
        }
        let (c, s) = od_cos_sin(p, q);
        (Big::from_od(c), Big::from_od(s))
    }
    fn text(x: Fixed<F, I>) -> String {
        x.to_big::<N>().to_sci(Self::DIGITS)
    }
    #[inline(always)]
    fn small(x: Fixed<F, I>) -> bool {
        x.within(256)
    }

    #[inline(always)]
    fn get(b: &Self::Block, j: usize) -> Fixed<F, I> {
        b[j]
    }
    #[inline(always)]
    fn set(b: &mut Self::Block, j: usize, x: Fixed<F, I>) {
        b[j] = x;
    }
    #[inline(always)]
    fn load<S: Simd>(b: &Self::Block) -> Self::Block {
        *b
    }
    #[inline(always)]
    fn store<S: Simd>(v: Self::Block, b: &mut Self::Block) {
        *b = v;
    }
    #[inline(always)]
    fn splat<S: Simd>(x: Fixed<F, I>) -> Self::Block {
        [x; W]
    }
    #[inline(always)]
    fn zero<S: Simd>() -> Self::Block {
        [Fixed::ZERO; W]
    }
    #[inline(always)]
    fn add_prod<S: Simd>(a: &mut Self::Block, x: Self::Block, y: Self::Block) {
        for j in 0..W {
            a[j] = a[j] + x[j] * y[j];
        }
    }
    #[inline(always)]
    fn finish<S: Simd>(a: Self::Block) -> Self::Block {
        a
    }
    #[inline(always)]
    fn factor<S: Simd>(b: &Self::Block) -> Lanes<'_, Fixed<F, I>> {
        Lanes::block(b)
    }
    #[inline(always)]
    fn single<S: Simd>(x: &Fixed<F, I>) -> Lanes<'_, Fixed<F, I>> {
        Lanes::one(x)
    }
    #[inline(always)]
    fn sum<'a, S: Simd>(
        before: Option<Self::Block>,
        products: impl Iterator<Item = (Lanes<'a, Fixed<F, I>>, Lanes<'a, Fixed<F, I>>)> + Clone,
        after: Option<Self::Block>,
        lanes: usize,
    ) -> Self::Block {
        let lane = |j: usize| {
            // no vector does the spare lanes for free
            if j >= lanes {
                return Fixed::ZERO;
            }
            let mut s = Fixed::dot(products.clone().map(|(x, y)| (x.lane(j), y.lane(j))));
            if let Some(x) = &before {
                s = s + x[j];
            }
            if let Some(x) = &after {
                s = s + x[j];
            }
            s
        };
        // written out so that each lane's place is known when compiled
        [
            lane(0),
            lane(1),
            lane(2),
            lane(3),
            lane(4),
            lane(5),
            lane(6),
            lane(7),
        ]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cos_sin_by_the_series() {
        let near = |x: Big<15>, bits: i64| x.is_zero() || x.exponent() <= -bits;
        for (p, q) in [(1, 3), (5, 7), (100, 182), (363, 182), (0, 9)] {
            let (c, s) = big_cos_sin::<15>(p, q);
            assert!(near(c * c + s * s - Big::ONE, 940), "{p}/{q}");
            let (oc, os) = od_cos_sin(p, q);
            assert!(near(c - Big::from_od(oc), 400), "{p}/{q}");
            assert!(near(s - Big::from_od(os), 400), "{p}/{q}");
        }
        // pi/3 has a cosine of one half, to every bit only when pi holds them
        let half = Big::<15>::pow2(-1);
        assert!(near(big_cos_sin::<15>(1, 3).0 - half, 940));
    }
}
