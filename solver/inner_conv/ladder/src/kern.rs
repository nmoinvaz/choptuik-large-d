//! The loops the solver spends its time in. A field is stored grid block by grid block, each block's powers one after
//! another, so that a Cauchy sum reads both factors straight through, one forward and one backward, and every lane
//! keeps the sum of its own grid point.

use crate::num::{Num, ROWS, W};
use crate::scalar::Scalar;
use multidouble::simd::{self, Kernel, Simd};

/// two factors and the lowest power of the first that is taken
pub type Pair<'a, N> = (&'a [<N as Num>::Block], &'a [<N as Num>::Block], usize);

/// the products of one pair's Cauchy sum to order k, of the block whose series start at `at`
#[inline(always)]
fn along<'a, N: Num, S: Simd>(
    &(x, y, lo): &Pair<'a, N>,
    at: usize,
    k: usize,
) -> impl Iterator<Item = (N::F<'a, S>, N::F<'a, S>)> + Clone {
    let terms = (k + 1).saturating_sub(lo);
    let x = &x[at..][..k + 1][k + 1 - terms..];
    let y = &y[at..][..terms];
    // SAFETY: x and y hold `terms` numbers each. By index the loop takes fewer instructions than through `zip`.
    (0..terms).map(move |l| unsafe {
        (
            N::factor::<S>(x.get_unchecked(l)),
            N::factor::<S>(y.get_unchecked(terms - 1 - l)),
        )
    })
}

struct Conv<'a, 'p, N: Num> {
    out: &'a mut [N::Block],
    stride: usize,
    k: usize,
    pairs: &'a [Pair<'p, N>],
    points: usize,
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
            points,
        } = self;
        for (b, o) in out.iter_mut().enumerate() {
            let lanes = points.saturating_sub(b * W).min(W);
            let s = if N::TRUNCATES {
                // each pair's sum is cut off by itself
                let mut s = None;
                for pair in pairs {
                    s = Some(N::sum::<S>(
                        s,
                        along::<N, S>(pair, b * stride, k),
                        None,
                        lanes,
                    ));
                }
                s.expect("a pair")
            } else {
                N::sum::<S>(
                    None,
                    pairs
                        .iter()
                        .flat_map(move |p| along::<N, S>(p, b * stride, k)),
                    None,
                    lanes,
                )
            };
            N::store::<S>(s, o);
        }
    }
}

/// out[b] = sum of x[b*stride + l] y[b*stride + k - l] over lo <= l <= k and over the pairs (x, y, lo), at the first
/// `points` lanes of out
pub fn conv<N: Num>(
    out: &mut [N::Block],
    stride: usize,
    k: usize,
    pairs: &[Pair<'_, N>],
    points: usize,
) {
    simd::dispatch(Conv::<N> {
        out,
        stride,
        k,
        pairs,
        points,
    });
}

struct Apply<'a, N: Num, X: Fn(usize) -> N::T> {
    out: &'a mut [N::Block],
    n: usize,
    x: X,
    a: &'a [N::Block],
    points: usize,
}

impl<N: Num, X: Fn(usize) -> N::T> Kernel for Apply<'_, N, X> {
    type Output = ();
    #[inline(always)]
    fn run<S: Simd>(self) {
        let Apply {
            out,
            n,
            x,
            a,
            points,
        } = self;
        let x: Vec<N::T> = (0..n).map(x).collect();
        for (b, o) in out.iter_mut().enumerate() {
            let a = &a[b * n..][..n];
            // SAFETY: x and a hold n each
            let products = (0..n).map(|m| unsafe {
                (
                    N::single::<S>(x.get_unchecked(m)),
                    N::factor::<S>(a.get_unchecked(m)),
                )
            });
            let lanes = points.saturating_sub(b * W).min(W);
            N::store::<S>(N::sum::<S>(None, products, None, lanes), o);
        }
    }
}

/// out[b] = sum of x(m) a[b*n + m] over m < n, at the first `points` lanes. The table goes by output block, so that a sum
/// reads it straight through.
pub fn apply<N: Num>(
    out: &mut [N::Block],
    n: usize,
    x: impl Fn(usize) -> N::T,
    a: &[N::Block],
    points: usize,
) {
    assert_eq!(a.len(), n * out.len());
    simd::dispatch(Apply::<N, _> {
        out,
        n,
        x,
        a,
        points,
    });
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
        for b in 0..n {
            let before = keep.then(|| N::load::<S>(&out[b * step]));
            let products = terms
                .iter()
                .map(|(c, x, xs)| (N::single::<S>(c), N::factor::<S>(&x[b * xs])));
            let s = N::sum::<S>(before, products, None, W);
            N::store::<S>(s, &mut out[b * step]);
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

struct AddTo<'a, N: Num> {
    out: &'a mut [N::Block],
    step: usize,
    n: usize,
    x: &'a [N::Block],
    xs: usize,
}

impl<N: Num> Kernel for AddTo<'_, N> {
    type Output = ();
    #[inline(always)]
    fn run<S: Simd>(self) {
        let AddTo {
            out,
            step,
            n,
            x,
            xs,
        } = self;
        for b in 0..n {
            let before = Some(N::load::<S>(&out[b * step]));
            let after = Some(N::load::<S>(&x[b * xs]));
            let s = N::sum::<S>(before, std::iter::empty(), after, W);
            N::store::<S>(s, &mut out[b * step]);
        }
    }
}

/// out[b*step] += x[b*xs] for b < n
pub fn add<N: Num>(out: &mut [N::Block], step: usize, n: usize, x: &[N::Block], xs: usize) {
    simd::dispatch(AddTo::<N> {
        out,
        step,
        n,
        x,
        xs,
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
    lanes: usize,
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
            lanes,
        } = self;
        let mut pivot: Vec<N::Block> = Vec::with_capacity(mixing.order.len());
        for l in from..to {
            pivot.clear();
            for &p in &mixing.order {
                pivot.push(parts[p][l]);
            }
            for (q, part) in parts.iter_mut().enumerate() {
                if low.is_some() && l < first[q] {
                    continue;
                }
                let n = mixing.terms(q);
                let products = mixing.coefs[q][..n]
                    .iter()
                    .zip(&pivot)
                    .map(|(c, x)| (N::single::<S>(c), N::factor::<S>(x)));
                let own = (!mixing.used[q]).then(|| N::load::<S>(&part[l]));
                let s = N::sum::<S>(None, products, own, lanes);
                let block = &mut part[l];
                N::store::<S>(s, block);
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

/// combine the parts' blocks from..to, one slice a part, at the first `lanes` lanes. Where `low` is given the blocks are powers: part q is skipped
/// below first[q], and low[q] is lowered to the first of its powers that stays.
pub fn mix<N: Num>(
    mixing: &Mixing<N>,
    parts: &mut [&mut [N::Block]],
    first: &[usize],
    from: usize,
    to: usize,
    low: Option<&mut [usize]>,
    lanes: usize,
) {
    simd::dispatch(Mix::<N> {
        mixing,
        parts,
        first,
        from,
        to,
        low,
        lanes,
    });
}
