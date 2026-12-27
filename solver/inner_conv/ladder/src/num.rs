//! The solver's number types: a scalar, and eight of them side by side, stored part by part.

use multidouble::dd::DD;
use multidouble::dv::{DDotAcc, DV};
use multidouble::od::OD;
use multidouble::ov::{ODotAcc, OV};
use multidouble::qd::QD;
use multidouble::real::Real;
use multidouble::simd::Simd;
use multidouble::v8::V8;
use std::marker::PhantomData;

pub const W: usize = 8;

/// the rows whose products a float64 part sums together, see `kern::gather`
pub const ROWS: usize = 32;

pub trait Num: Copy + Send + Sync + 'static {
    type T: Real;
    /// the arithmetic of the constants and of the small systems
    type Wide: Real;
    /// eight numbers as stored
    type Block: Copy + Send + Sync + 'static;
    /// eight numbers in registers
    type V<S: Simd>: Copy;
    /// eight running sums of products
    type Acc<S: Simd>: Copy;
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

    fn widen(x: Self::T) -> Self::Wide;
    fn narrow(x: Self::Wide) -> Self::T;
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
}

fn qd_cos_sin(p: u64, q: u64) -> (QD, QD) {
    let (s, c) = (QD::PI.mul_f(p as f64) / QD::from_f64(q as f64)).sin_cos();
    (c, s)
}

fn od_cos_sin(p: u64, q: u64) -> (OD, OD) {
    let mut pi = OD::from_dd(QD::PI.to_dd());
    // each step triples the digits of a start near pi
    for _ in 0..2 {
        pi = pi + pi.sin_cos().0;
    }
    let (s, c) = (pi.mul_f(p as f64) / OD::from_f64(q as f64)).sin_cos();
    (c, s)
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
    const ZERO: Self::Block = [0.0; W];
    const TOP: i32 = 10; // at 24 the digits lost between two eliminations are missed
    const GATHER: bool = true;
    const DIGITS: usize = 17;
    const SOLVED: f64 = 1e-12;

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
}

#[derive(Clone, Copy)]
pub struct DoubleDouble;

impl Num for DoubleDouble {
    type T = DD;
    type Wide = QD;
    type Block = [[f64; W]; 2];
    type V<S: Simd> = DV<S>;
    type Acc<S: Simd> = DDotAcc<S>;
    const ZERO: Self::Block = [[0.0; W]; 2];
    const TOP: i32 = 24;
    const ROUGH: bool = true;
    const DIGITS: usize = 36;
    const SOLVED: f64 = 1e-12;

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
}

#[derive(Clone, Copy)]
pub struct OctoDouble;

impl Num for OctoDouble {
    type T = OD;
    type Wide = OD;
    type Block = [[f64; W]; 8];
    type V<S: Simd> = OV<S>;
    type Acc<S: Simd> = ODotAcc<S>;
    const ZERO: Self::Block = [[0.0; W]; 8];
    const TOP: i32 = 60;
    const DIGITS: usize = 80;
    const SOLVED: f64 = 1e-20;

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
}

/// a scalar with the trigonometry the tables need
pub trait Scalar: Real {
    fn cos_sin(p: u64, q: u64) -> (Self, Self);
}

impl Scalar for OD {
    fn cos_sin(p: u64, q: u64) -> (OD, OD) {
        od_cos_sin(p, q)
    }
}

/// eight of any scalar, one after another, for a type with no lane arithmetic of its own
pub struct Each<T>(PhantomData<T>);

impl<T> Clone for Each<T> {
    fn clone(&self) -> Self {
        *self
    }
}
impl<T> Copy for Each<T> {}

impl<T: Scalar> Num for Each<T> {
    type T = T;
    type Wide = T;
    type Block = [T; W];
    type V<S: Simd> = [T; W];
    type Acc<S: Simd> = [T::Acc; W];
    const ZERO: Self::Block = [T::ZERO; W];
    const TOP: i32 = 60;
    const DIGITS: usize = 80;
    const SOLVED: f64 = 1e-20;

    fn widen(x: T) -> T {
        x
    }
    fn narrow(x: T) -> T {
        x
    }
    fn cos_sin(p: u64, q: u64) -> (T, T) {
        T::cos_sin(p, q)
    }
    fn text(x: T) -> String {
        x.to_sci(Self::DIGITS)
    }
    #[inline(always)]
    fn small(x: T) -> bool {
        small_at(x.to_f64(), 248)
    }

    #[inline(always)]
    fn get(b: &[T; W], j: usize) -> T {
        b[j]
    }
    #[inline(always)]
    fn set(b: &mut [T; W], j: usize, x: T) {
        b[j] = x;
    }
    #[inline(always)]
    fn load<S: Simd>(b: &[T; W]) -> [T; W] {
        *b
    }
    #[inline(always)]
    fn store<S: Simd>(v: [T; W], b: &mut [T; W]) {
        *b = v;
    }
    #[inline(always)]
    fn splat<S: Simd>(x: T) -> [T; W] {
        [x; W]
    }
    #[inline(always)]
    fn zero<S: Simd>() -> [T::Acc; W] {
        [T::acc_zero(); W]
    }
    #[inline(always)]
    fn add_prod<S: Simd>(a: &mut [T::Acc; W], x: [T; W], y: [T; W]) {
        for j in 0..W {
            a[j] = T::acc_add_prod(a[j], x[j], y[j]);
        }
    }
    #[inline(always)]
    fn finish<S: Simd>(a: [T::Acc; W]) -> [T; W] {
        std::array::from_fn(|j| T::acc_finish(a[j]))
    }
}
