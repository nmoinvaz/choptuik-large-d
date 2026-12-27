//! The loops the solver spends its time in. A field is stored grid block by grid block, each block's powers one after
//! another, so that a Cauchy sum reads both factors straight through, one forward and one backward, and every lane
//! keeps the sum of its own grid point.

use crate::num::Num;
use multidouble::simd::{self, Kernel, Simd};

struct Conv<'a, N: Num> {
    out: &'a mut [N::Block],
    x: &'a [N::Block],
    y: &'a [N::Block],
    stride: usize,
    lo: usize,
    k: usize,
}

impl<N: Num> Kernel for Conv<'_, N> {
    type Output = ();
    #[inline(always)]
    fn run<S: Simd>(self) {
        let Conv { out, x, y, stride, lo, k } = self;
        for (b, o) in out.iter_mut().enumerate() {
            let x = &x[b * stride..][..k + 1];
            let y = &y[b * stride..][..k + 1];
            let mut a = N::zero::<S>();
            for l in lo..=k {
                N::add_prod::<S>(&mut a, N::load(&x[l]), N::load(&y[k - l]));
            }
            N::store::<S>(N::finish::<S>(a), o);
        }
    }
}

/// out[b] = sum of x[b*stride + l] y[b*stride + k - l] over lo <= l <= k, zero when lo > k
pub fn conv<N: Num>(out: &mut [N::Block], x: &[N::Block], y: &[N::Block], stride: usize, lo: usize, k: usize) {
    if lo > k {
        out.fill(N::ZERO);
        return;
    }
    simd::dispatch(Conv::<N> {
        out,
        x,
        y,
        stride,
        lo,
        k,
    });
}

struct Apply<'a, N: Num> {
    out: &'a mut [N::Block],
    x: &'a [N::T],
    a: &'a [N::Block],
}

impl<N: Num> Kernel for Apply<'_, N> {
    type Output = ();
    #[inline(always)]
    fn run<S: Simd>(self) {
        let Apply { out, x, a } = self;
        let nb = out.len();
        for (b, o) in out.iter_mut().enumerate() {
            let mut s = N::zero::<S>();
            for (m, &xm) in x.iter().enumerate() {
                N::add_prod::<S>(&mut s, N::splat(xm), N::load(&a[m * nb + b]));
            }
            N::store::<S>(N::finish::<S>(s), o);
        }
    }
}

/// out = sum over m of x[m] times column m of a, the columns out.len() blocks each
pub fn apply<N: Num>(out: &mut [N::Block], x: &[N::T], a: &[N::Block]) {
    assert!(a.len() >= x.len() * out.len());
    simd::dispatch(Apply::<N> { out, x, a });
}
