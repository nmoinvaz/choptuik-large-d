//! The solver's number types: a scalar, and eight of them side by side, stored part by part.

use multidouble::dd::DD;
use multidouble::dv::{DDotAcc, DV};
use multidouble::real::Real;
use multidouble::simd::Simd;
use multidouble::v8::V8;
use std::marker::PhantomData;

pub const W: usize = 8;

pub trait Num: Copy + Send + Sync + 'static {
    type T: Real;
    /// eight numbers as stored
    type Block: Copy + Send + Sync + 'static;
    /// eight numbers in registers
    type V<S: Simd>: Copy;
    /// eight running sums of products
    type Acc<S: Simd>: Copy;
    const ZERO: Self::Block;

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

#[derive(Clone, Copy)]
pub struct Double;

impl Num for Double {
    type T = f64;
    type Block = [f64; W];
    type V<S: Simd> = V8<S>;
    type Acc<S: Simd> = V8<S>;
    const ZERO: Self::Block = [0.0; W];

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
    type Block = [[f64; W]; 2];
    type V<S: Simd> = DV<S>;
    type Acc<S: Simd> = DDotAcc<S>;
    const ZERO: Self::Block = [[0.0; W]; 2];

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
    fn finish<S: Simd>(a: DDotAcc<S>) -> DV<S> {
        a.finish()
    }
}

/// eight of any scalar, one after another: for a type with no lane arithmetic of its own
pub struct Each<T>(PhantomData<T>);

impl<T> Clone for Each<T> {
    fn clone(&self) -> Self {
        *self
    }
}
impl<T> Copy for Each<T> {}

impl<T: Real> Num for Each<T> {
    type T = T;
    type Block = [T; W];
    type V<S: Simd> = [T; W];
    type Acc<S: Simd> = [T::Acc; W];
    const ZERO: Self::Block = [T::ZERO; W];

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
        let mut v = [T::ZERO; W];
        for j in 0..W {
            v[j] = T::acc_finish(a[j]);
        }
        v
    }
}
