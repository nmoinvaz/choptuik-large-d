//! The loops the solver spends its time in. A field is stored grid block by grid block, each block's powers one after
//! another, so that a Cauchy sum reads both factors straight through, one forward and one backward, and every lane
//! keeps the sum of its own grid point.

use crate::num::{Num, ROWS, W};
use multidouble::real::Real;
use multidouble::simd::{self, Kernel, Simd};

/// two factors and the lowest power of the first that is taken
pub type Pair<'a, N> = (&'a [<N as Num>::Block], &'a [<N as Num>::Block], usize);

struct Conv<'a, 'p, N: Num> {
    out: &'a mut [N::Block],
    stride: usize,
    k: usize,
    pairs: &'a [Pair<'p, N>],
}

impl<N: Num> Kernel for Conv<'_, '_, N> {
    type Output = ();
    #[inline(always)]
    fn run<S: Simd>(self) {
        let Conv {
            out,
            stride,
            k,
            pairs,
        } = self;
        for (b, o) in out.iter_mut().enumerate() {
            let mut a = N::zero::<S>();
            for &(x, y, lo) in pairs {
                let x = &x[b * stride..][..k + 1];
                let y = &y[b * stride..][..k + 1];
                for l in lo..=k {
                    N::add_prod::<S>(&mut a, N::load(&x[l]), N::load(&y[k - l]));
                }
            }
            N::store::<S>(N::finish::<S>(a), o);
        }
    }
}

/// out[b] = sum of x[b*stride + l] y[b*stride + k - l] over lo <= l <= k and over the pairs (x, y, lo)
pub fn conv<N: Num>(out: &mut [N::Block], stride: usize, k: usize, pairs: &[Pair<'_, N>]) {
    simd::dispatch(Conv::<N> {
        out,
        stride,
        k,
        pairs,
    });
}

struct Apply<'a, N: Num, X: Fn(usize) -> N::T> {
    out: &'a mut [N::Block],
    n: usize,
    x: X,
    a: &'a [N::Block],
}

impl<N: Num, X: Fn(usize) -> N::T> Kernel for Apply<'_, N, X> {
    type Output = ();
    #[inline(always)]
    fn run<S: Simd>(self) {
        let Apply { out, n, x, a } = self;
        let nb = out.len();
        for (b, o) in out.iter_mut().enumerate() {
            let mut s = N::zero::<S>();
            for m in 0..n {
                N::add_prod::<S>(&mut s, N::splat(x(m)), N::load(&a[m * nb + b]));
            }
            N::store::<S>(N::finish::<S>(s), o);
        }
    }
}

/// out = sum over m < n of x(m) times column m of a, the columns out.len() blocks each
pub fn apply<N: Num>(out: &mut [N::Block], n: usize, x: impl Fn(usize) -> N::T, a: &[N::Block]) {
    assert!(a.len() >= n * out.len());
    simd::dispatch(Apply::<N, _> { out, n, x, a });
}

/// a coefficient, the blocks it takes and their step from one output block to the next
pub type Term<'a, N> = (<N as Num>::T, &'a [<N as Num>::Block], usize);

struct Lin<'a, 't, N: Num> {
    out: &'a mut [N::Block],
    step: usize,
    n: usize,
    keep: bool,
    terms: &'a [Term<'t, N>],
}

impl<N: Num> Kernel for Lin<'_, '_, N> {
    type Output = ();
    #[inline(always)]
    fn run<S: Simd>(self) {
        let Lin {
            out,
            step,
            n,
            keep,
            terms,
        } = self;
        let one = N::splat::<S>(N::T::ONE);
        for b in 0..n {
            let mut s = N::zero::<S>();
            if keep {
                N::add_prod::<S>(&mut s, one, N::load(&out[b * step]));
            }
            for &(c, x, xs) in terms {
                N::add_prod::<S>(&mut s, N::splat(c), N::load(&x[b * xs]));
            }
            N::store::<S>(N::finish::<S>(s), &mut out[b * step]);
        }
    }
}

/// out[b*step] = sum of c x[b*xs] over the terms (c, x, xs), for b < n, added to what out holds when `keep`
pub fn lin<N: Num>(out: &mut [N::Block], step: usize, n: usize, keep: bool, terms: &[Term<'_, N>]) {
    simd::dispatch(Lin::<N> {
        out,
        step,
        n,
        keep,
        terms,
    });
}

/// rows taken together by `gather`, so that each load of the first factor serves all of them
const GROUP: usize = 4;

struct Gather<'a, N: Num> {
    out: &'a mut [N::Block],
    t: &'a [N::Block],
    f: &'a [N::Block],
    lo: usize,
    k: usize,
}

impl<N: Num> Kernel for Gather<'_, N> {
    type Output = ();
    #[inline(always)]
    fn run<S: Simd>(self) {
        let Gather { out, t, f, lo, k } = self;
        let f = &f[..k + ROWS];
        let one = N::splat::<S>(N::T::ONE);
        for (g, out) in out[..ROWS].chunks_exact_mut(GROUP).enumerate() {
            let mut a: [N::Acc<S>; GROUP] = [N::zero::<S>(); GROUP];
            for r in 0..GROUP {
                N::add_prod::<S>(&mut a[r], one, N::load(&out[r]));
            }
            for l in lo..k {
                let x = N::load::<S>(&t[l]);
                let f = &f[k + g * GROUP - l..][..GROUP];
                for r in 0..GROUP {
                    N::add_prod::<S>(&mut a[r], x, N::load(&f[r]));
                }
            }
            for r in 0..GROUP {
                N::store::<S>(N::finish::<S>(a[r]), &mut out[r]);
            }
        }
    }
}

/// out[r] += sum of t[l] f[k + r - l] over lo <= l < k, for r < ROWS; f holds k + ROWS blocks
pub fn gather<N: Num>(out: &mut [N::Block], t: &[N::Block], f: &[N::Block], lo: usize, k: usize) {
    simd::dispatch(Gather::<N> { out, t, f, lo, k });
}

/// the combinations an elimination makes of the parts: new part q is the sum over p of coefs[q][p] times pivot p, plus
/// itself when it was no pivot
pub struct Mixing<N: Num> {
    /// the parts that were pivots, in the pivots' order
    pub order: Vec<usize>,
    pub used: Vec<bool>,
    /// for a pivot part, the place of its pivot in that order
    pub depth: Vec<usize>,
    pub coefs: Vec<Vec<N::T>>,
}

impl<N: Num> Mixing<N> {
    /// the number of pivots that new part q takes
    #[inline(always)]
    pub fn terms(&self, q: usize) -> usize {
        if self.used[q] {
            self.depth[q] + 1
        } else {
            self.order.len()
        }
    }
}

struct Mix<'a, 'p, N: Num> {
    mixing: &'a Mixing<N>,
    parts: &'a mut [&'p mut [N::Block]],
    first: &'a [usize],
    from: usize,
    to: usize,
    low: Option<&'a mut [usize]>,
}

impl<N: Num> Kernel for Mix<'_, '_, N> {
    type Output = ();
    #[inline(always)]
    fn run<S: Simd>(self) {
        let Mix {
            mixing,
            parts,
            first,
            from,
            to,
            mut low,
        } = self;
        let one = N::splat::<S>(N::T::ONE);
        let mut pivot: Vec<N::V<S>> = Vec::with_capacity(mixing.order.len());
        for l in from..to {
            pivot.clear();
            for &p in &mixing.order {
                pivot.push(N::load(&parts[p][l]));
            }
            for (q, part) in parts.iter_mut().enumerate() {
                if low.is_some() && l < first[q] {
                    continue;
                }
                let n = mixing.terms(q);
                let mut s = N::zero::<S>();
                for (&c, &x) in mixing.coefs[q][..n].iter().zip(&pivot) {
                    N::add_prod::<S>(&mut s, N::splat(c), x);
                }
                if !mixing.used[q] {
                    N::add_prod::<S>(&mut s, one, N::load(&part[l]));
                }
                let block = &mut part[l];
                N::store::<S>(N::finish::<S>(s), block);
                let mut any = false;
                for j in 0..W {
                    if N::small(N::get(block, j)) {
                        N::set(block, j, N::T::ZERO);
                    } else {
                        any = true;
                    }
                }
                if let Some(low) = low.as_deref_mut() {
                    if any {
                        low[q] = low[q].min(l);
                    }
                }
            }
        }
    }
}

/// combine the parts' blocks from..to, one slice a part. Where `low` is given the blocks are powers: part q is skipped
/// below first[q], and low[q] is lowered to the first of its powers that stays.
pub fn mix<N: Num>(
    mixing: &Mixing<N>,
    parts: &mut [&mut [N::Block]],
    first: &[usize],
    from: usize,
    to: usize,
    low: Option<&mut [usize]>,
) {
    simd::dispatch(Mix::<N> {
        mixing,
        parts,
        first,
        from,
        to,
        low,
    });
}
