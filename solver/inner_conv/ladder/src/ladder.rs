//! The recursion in the powers, the elimination that keeps its growing parts bounded, and Newton's step.
//!
//! The equations are those of conv_v.py with e = 1/n and e1 = e/(1 - e), n = D - 2, cut at the harmonics M (odd) and M + 1 (even) and at
//! the power J with Y_(J+1) = 0. n = 0 stands for infinity. At finite n, E_k holds Z below power k only, Z_k comes from the first equation
//! over 1 + e (1 + 2k), and Y_(k+1) from the second.

use crate::kern::{self, Mixing};
use crate::num::{Num, ROWS, W};
use crate::scalar::Scalar;
use std::sync::Mutex;

/// the field order: Y, Z, B, E, c, and at finite n also W (the first equation's right side), X = Q/2 - E and U = u E
const Y: usize = 0;
const Z: usize = 1;
const B: usize = 2;
const E: usize = 3;
const C: usize = 4;
const RHS: usize = 5;
const X: usize = 6;
const U: usize = 7;

/// controls that put one error into the solve
#[derive(Clone, Copy, PartialEq)]
pub enum Fault {
    None,
    /// an error in one product, for conv_v.py to find
    Product,
    /// omega's weights left out of the elimination
    Elimination,
    /// a step with float64 parts may end the run
    Accept,
    /// one product left out of the float64 parts' rows below a block
    Gather,
}

pub struct Problem {
    pub m: usize,
    pub j: usize,
    pub a: f64,
    /// n = D - 2 as given; None at infinity
    pub n: Option<String>,
}

pub struct Tables<N: Num> {
    pub j: usize,
    /// odd and even harmonics
    pub k: usize,
    ke: usize,
    /// grid points on half a period, and their blocks
    g: usize,
    nb: usize,
    pub finite: bool,
    pub fault: Fault,
    /// cos and -sin of mu theta_i over G at [b*G + i], lane j of it the projected value 8b + j; odd and even mu
    to_modes: [Vec<N::Block>; 2],
    /// what mode value m adds to grid block b at [b*values + m], the real part's mean once
    to_grid: [Vec<N::Block>; 2],
    half_a: N::T,
    two_a: N::T,
    e: N::T,
    e1: N::T,
    a: N::T,
    inv_g: N::T,
    /// 1/(1 + e (1 + 2k)) and 1/(1 + 2 e1 (1 + k))
    iz: Vec<N::T>,
    iee: Vec<N::T>,
    recip: Vec<N::T>,
}

/// k x
fn times<N: Num>(x: N::T, k: usize) -> N::T {
    x.mul_f(k as f64)
}

fn mag<N: Num>(x: N::T) -> f64 {
    x.to_f64().abs()
}

/// the larger of the two, keeping a NaN, so that a state that blew up does not count as solved
pub fn top_of(a: f64, x: f64) -> f64 {
    if cfg!(feature = "mutate_nan") {
        return if a < x { x } else { a };
    }
    if x > a || x.is_nan() {
        x
    } else {
        a
    }
}

impl<N: Num> Tables<N> {
    /// None when n is no number
    pub fn new(p: &Problem, fault: Fault) -> Option<Self> {
        let k = p.m.div_ceil(2);
        let (ke, g) = (k + 1, (3 * p.m + 5) / 2);
        let nb = g.div_ceil(W);
        let w = |x: f64| N::Wide::from_f64(x);
        let narrow = N::narrow;
        let inv_g = w(1.0) / w(g as f64);
        let half_a = w(p.a) / w(2.0);
        let mut t = Tables {
            j: p.j,
            k,
            ke,
            g,
            nb,
            finite: p.n.is_some(),
            fault,
            to_modes: [Vec::new(), Vec::new()],
            to_grid: [Vec::new(), Vec::new()],
            half_a: narrow(half_a),
            two_a: narrow(w(1.0) / half_a),
            e: N::T::ZERO,
            e1: N::T::ZERO,
            a: narrow(w(p.a)),
            inv_g: narrow(inv_g),
            iz: Vec::new(),
            iee: Vec::new(),
            recip: (0..p.j + 2)
                .map(|k| narrow(w(1.0) / w(k.max(1) as f64)))
                .collect(),
        };
        for (even, (m, m0)) in [(k, 1usize), (ke, 0)].into_iter().enumerate() {
            let hb = (2 * m).div_ceil(W);
            let mut modes = vec![N::ZERO; g * hb];
            let mut grid = vec![N::ZERO; 2 * m * nb];
            for h in 0..m {
                for i in 0..g {
                    let turn = (m0 + 2 * h) * i % (2 * g);
                    let (c, s) = N::cos_sin(turn as u64, g as u64);
                    for (part, v) in [c, -s].into_iter().enumerate() {
                        let col = 2 * h + part;
                        // where sums are cut off, 1/G, the doubling and the mean come after the sum
                        let scaled = if N::TRUNCATES { v } else { v * inv_g };
                        N::set(&mut modes[col / W * g + i], col % W, narrow(scaled));
                        let v = match (even, h, part) {
                            (1, 0, 0) if !N::TRUNCATES => w(1.0),
                            (1, 0, _) => w(0.0),
                            _ if N::TRUNCATES => v,
                            _ => v + v,
                        };
                        N::set(&mut grid[i / W * 2 * m + col], i % W, narrow(v));
                    }
                }
            }
            t.to_modes[even] = modes;
            t.to_grid[even] = grid;
        }
        if let Some(n) = &p.n {
            let e = w(1.0) / N::parse(n)?;
            let e1 = e / (w(1.0) - e);
            t.e = narrow(e);
            t.e1 = narrow(e1);
            for k in 0..=p.j {
                t.iz.push(narrow(w(1.0) / (e * w((1 + 2 * k) as f64) + w(1.0))));
                t.iee
                    .push(narrow(w(1.0) / (e1 * w((2 * (1 + k)) as f64) + w(1.0))));
            }
        }
        Some(t)
    }

    /// the projections h (real and imaginary by turns) of the grid function f on the odd or even harmonics
    fn project(&self, f: &[N::Block], odd: bool) -> Vec<N::T> {
        let m = if odd { self.k } else { self.ke };
        let mut out = vec![N::ZERO; (2 * m).div_ceil(W)];
        let table = &self.to_modes[usize::from(!odd)];
        let x = |i: usize| N::get(&f[i / W], i % W);
        kern::apply::<N>(&mut out, self.g, x, table, 2 * m);
        let h = (0..2 * m).map(|i| N::get(&out[i / W], i % W));
        if N::TRUNCATES {
            h.map(|x| x * self.inv_g).collect()
        } else {
            h.collect()
        }
    }

    /// 2 Re sum h_mu e^(i mu theta) on the grid, the mean once
    fn grid(&self, h: &[N::T], odd: bool) -> Vec<N::Block> {
        let mut f = vec![N::ZERO; self.nb];
        let table = &self.to_grid[usize::from(!odd)];
        kern::apply::<N>(&mut f, h.len(), |m| h[m], table, self.g);
        if N::TRUNCATES {
            for i in 0..self.g {
                let x = N::get(&f[i / W], i % W);
                let x = if odd { x + x } else { x + x + h[0] };
                N::set(&mut f[i / W], i % W, x);
            }
        }
        f
    }
}

#[derive(Clone)]
pub struct Field<N: Num> {
    /// block b of the grid holds the powers [b * s ..][.. s]
    pub g: Vec<N::Block>,
    s: usize,
}

impl<N: Num> Field<N> {
    fn empty() -> Self {
        Field {
            g: Vec::new(),
            s: 0,
        }
    }
    fn init(&mut self, nb: usize, j: usize) {
        self.s = j + 3;
        self.g.clear();
        self.g.resize(nb * self.s, N::ZERO);
    }
    fn put(&mut self, k: usize, f: &[N::Block]) {
        for (b, v) in f.iter().enumerate() {
            self.g[b * self.s + k] = *v;
        }
    }
    fn add(&mut self, k: usize, f: &[N::Block]) {
        kern::add::<N>(&mut self.g[k..], self.s, f.len(), f, 1);
    }
}

/// the iterate with its products, or one solution of the equations linearized about it
pub struct Run<N: Num> {
    f: [Field<N>; 8],
    pub y: Vec<Vec<N::T>>,
    pub z: Vec<Vec<N::T>>,
    eh: Vec<Vec<N::T>>,
    cum_e: Vec<N::T>,
    cum_zz: Vec<N::T>,
    /// the rows below it are zero
    first: usize,
    /// the products of the rows below it are in `pend`, for the rows base .. base + ROWS - 1
    base: usize,
    /// [(product * nb + b) * ROWS + row - base]
    pend: Vec<N::Block>,
    /// the weights of omega's column and of the residual that drive this part
    dw: N::T,
    dr: N::T,
}

impl<N: Num> Run<N> {
    pub fn new() -> Self {
        Run {
            f: std::array::from_fn(|_| Field::empty()),
            y: Vec::new(),
            z: Vec::new(),
            eh: Vec::new(),
            cum_e: Vec::new(),
            cum_zz: Vec::new(),
            first: 0,
            base: 0,
            pend: Vec::new(),
            dw: N::T::ZERO,
            dr: N::T::ZERO,
        }
    }

    fn init(&mut self, t: &Tables<N>) {
        let fields = if t.finite { 8 } else { 5 };
        for f in &mut self.f[..fields] {
            f.init(t.nb, t.j);
        }
        if t.finite {
            self.eh = vec![Vec::new(); t.j + 3];
            self.cum_e = vec![N::T::ZERO; 2 * t.ke];
            self.cum_zz = vec![N::T::ZERO; 2 * t.ke];
        }
        self.y = vec![Vec::new(); t.j + 3];
        self.z = vec![Vec::new(); t.j + 3];
    }

    /// the iterate v from its harmonics y and z
    pub fn of(t: &Tables<N>, y: &[Vec<N::T>], z: &[Vec<N::T>]) -> Self {
        let mut v = Run::new();
        v.init(t);
        v.y = y.to_vec();
        v.z = z.to_vec();
        v
    }

    /// the same iterate in another number type, with no products
    pub fn cast<M: Num>(&self, to: impl Fn(N::T) -> M::T + Copy) -> Run<M> {
        let modes = |a: &[Vec<N::T>]| -> Vec<Vec<M::T>> {
            a.iter()
                .map(|x| x.iter().map(|&x| to(x)).collect())
                .collect()
        };
        let mut r = Run::<M>::new();
        for (from, into) in self.f.iter().zip(&mut r.f) {
            into.s = from.s;
            into.g = from
                .g
                .iter()
                .map(|b| {
                    let mut c = M::ZERO;
                    for j in 0..W {
                        M::set(&mut c, j, to(N::get(b, j)));
                    }
                    c
                })
                .collect();
        }
        r.y = modes(&self.y);
        r.z = modes(&self.z);
        r
    }

    fn low(&self) -> usize {
        self.first.max(self.base)
    }

    /// the largest magnitude among the grid values of all fields
    pub fn largest(&self) -> f64 {
        let mut most = 0.0;
        for f in &self.f {
            for b in &f.g {
                for j in 0..W {
                    most = top_of(most, mag::<N>(N::get(b, j)));
                }
            }
        }
        most
    }

    /// f += the part of product p's row k that the rows below the block make
    fn late(&self, t: &Tables<N>, p: usize, k: usize, f: &mut [N::Block]) {
        if !self.pend.is_empty() {
            let rows = &self.pend[p * t.nb * ROWS + (k - self.base)..];
            kern::add::<N>(f, 1, t.nb, rows, ROWS);
        }
    }
}

/// the grid function of row k of the Cauchy sums of the pairs (a, b, lowest power of a)
fn cauchy<N: Num>(
    t: &Tables<N>,
    k: usize,
    pairs: &[(&Field<N>, &Field<N>, usize)],
) -> Vec<N::Block> {
    let mut f = vec![N::ZERO; t.nb];
    let s = t.j + 3;
    match *pairs {
        [(a, b, lo)] => kern::conv::<N>(&mut f, s, k, &[(&a.g, &b.g, lo)], t.g),
        [(a, b, lo), (c, d, l1)] => {
            let pairs = [(&a.g[..], &b.g[..], lo), (&c.g[..], &d.g[..], l1)];
            kern::conv::<N>(&mut f, s, k, &pairs, t.g)
        }
        _ => unreachable!(),
    }
    f
}

/// row k of the product a b of the values v, or of a db + da b for the tangent r, projected
fn product<N: Num>(
    t: &Tables<N>,
    r: &Run<N>,
    v: Option<&Run<N>>,
    a: usize,
    b: usize,
    k: usize,
    odd: bool,
    late: usize,
) -> Vec<N::T> {
    let f = match v {
        None => cauchy(t, k, &[(&r.f[a], &r.f[b], 0)]),
        Some(v) => {
            let mut f = cauchy(
                t,
                k,
                &[(&r.f[b], &v.f[a], r.low()), (&r.f[a], &v.f[b], r.low())],
            );
            r.late(t, late, k, &mut f);
            f
        }
    };
    t.project(&f, odd)
}

fn rhs<N: Num>(t: &Tables<N>) -> usize {
    if t.finite {
        RHS
    } else {
        Z
    }
}

/// row k of E = P(Y^2/2) and row k + 1 of c, of the values r, or of the tangent r about the values v
fn metric<N: Num>(t: &Tables<N>, k: usize, r: &mut Run<N>, v: Option<&Run<N>>) {
    let tangent = v.is_some();
    let mut h = match v {
        None => {
            let mut f = cauchy(t, k, &[(&r.f[Y], &r.f[Y], 0)]);
            if N::TRUNCATES {
                for b in &mut f {
                    for j in 0..W {
                        let x = N::get(b, j).mul_f(0.5);
                        N::set(b, j, x);
                    }
                }
                t.project(&f, false)
            } else {
                let mut h = t.project(&f, false);
                for x in &mut h {
                    *x = x.mul_f(0.5);
                }
                h
            }
        }
        Some(v) => {
            let mut f = cauchy(t, k, &[(&r.f[Y], &v.f[Y], r.low())]);
            r.late(t, 0, k, &mut f);
            t.project(&f, false)
        }
    };
    if t.fault == Fault::Product && !tangent && k == 3 {
        h[2] = h[2] + h[2] * N::T::from_f64(1e-6);
    }
    if t.finite {
        // cum_zz holds u Z Z, or u Z dZ
        let half = if tangent { 1.0 } else { 0.5 };
        for (h, &zz) in h.iter_mut().zip(&r.cum_zz) {
            *h = *h + (t.e * zz).mul_f(half);
        }
        let mut q = h.clone();
        if k > 0 {
            let g = product(t, r, v, U, X, k, false, 1);
            for j in 0..2 * t.ke {
                h[j] = h[j] + t.e1 * g[j];
                h[j] = h[j] + times::<N>(t.e1 * r.eh[k - 1][j], 2 * (k - 1));
            }
        }
        for j in 0..2 * t.ke {
            h[j] = t.iee[k] * h[j];
            q[j] = q[j] - h[j];
            r.cum_e[j] = r.cum_e[j] + h[j];
        }
        r.eh[k] = h.clone();
        if k > 0 {
            r.eh[k - 1] = Vec::new();
        }
        let f = t.grid(&q, false);
        r.f[X].put(k, &f);
        let u: Vec<N::T> = r.cum_e.iter().map(|&c| t.a * c).collect();
        let f = t.grid(&u, false);
        r.f[U].put(k + 1, &f);
    }
    let f = t.grid(&h, false);
    r.f[E].put(k, &f);
    let f = match v {
        None => cauchy(t, k, &[(&r.f[E], &r.f[C], r.low())]),
        Some(v) => {
            let mut f = cauchy(
                t,
                k,
                &[(&r.f[E], &v.f[C], r.low()), (&r.f[C], &v.f[E], r.low())],
            );
            r.late(t, 2, k, &mut f);
            f
        }
    };
    let f = t.grid(&t.project(&f, false), false);
    let (inv, s) = (t.recip[k + 1], r.f[C].s);
    let mut next = vec![N::ZERO; t.nb];
    let c = &r.f[C].g;
    if N::TRUNCATES {
        // the division comes last, as in `linear`
        kern::lin::<N>(&mut next, 1, t.nb, false, &[(t.half_a, &f[..], 1)]);
        for i in 0..t.g {
            let (b, lane) = (i / W, i % W);
            let mut x = N::get(&next[b], lane) + times::<N>(N::get(&c[b * s + k], lane), 2 * k);
            if k > 0 {
                x = x - times::<N>(N::get(&c[b * s + k - 1], lane), k - 1);
            }
            N::set(&mut next[b], lane, N::over(x, k + 1, inv));
        }
    } else {
        let mut terms = vec![
            (t.half_a * inv, &f[..], 1),
            (times::<N>(inv, 2 * k), &c[k..], s),
        ];
        if k > 0 {
            terms.push((-times::<N>(inv, k - 1), &c[k - 1..], s));
        }
        kern::lin::<N>(&mut next, 1, t.nb, false, &terms);
    }
    r.f[C].put(k + 1, &next);
}

/// add u Z_k Z (of the values r, or u Z dZ of the tangent r) to the running sum, which E at the powers above k reads
fn zz<N: Num>(t: &Tables<N>, k: usize, r: &mut Run<N>, v: Option<&Run<N>>) {
    let f = match v {
        None => cauchy(t, k, &[(&r.f[Z], &r.f[Z], 0)]),
        Some(v) => {
            let mut f = cauchy(t, k, &[(&r.f[Z], &v.f[Z], r.low())]);
            r.late(t, 3, k, &mut f);
            f
        }
    };
    let h = t.project(&f, false);
    for (sum, h) in r.cum_zz.iter_mut().zip(h) {
        *sum = *sum + t.a * h;
    }
}

/// e [u E Z (l >= 1) - 2 (k - 1) Z_(k-1)], the part of W_k below Z_k (1 + e (1 + 2k))
fn below<N: Num>(t: &Tables<N>, k: usize, r: &Run<N>, v: Option<&Run<N>>) -> Vec<N::T> {
    if k == 0 {
        return vec![N::T::ZERO; 2 * t.k];
    }
    let mut g = product(t, r, v, U, Z, k, true, 4);
    for (g, &z) in g.iter_mut().zip(&r.z[k - 1]) {
        let p = times::<N>(z, 2 * (k - 1));
        // the control flips one 1/n term
        *g = if cfg!(feature = "mutate_equation") {
            *g + p
        } else {
            *g - p
        };
        *g = t.e * *g;
    }
    g
}

/// (s + 2k + i mu w) a_k - 2 (k - 1) a_(k-1), and i mu weight b_k more when b is given
fn lhs<N: Num>(
    a: &[Vec<N::T>],
    k: usize,
    s: usize,
    w: N::T,
    b: Option<(&[Vec<N::T>], N::T)>,
) -> Vec<N::T> {
    let mut q = vec![N::T::ZERO; a[k].len()];
    for (j, q) in q.chunks_exact_mut(2).enumerate() {
        let mu = 2 * j + 1;
        let (x, y) = (a[k][2 * j], a[k][2 * j + 1]);
        let mut re = times::<N>(x, s + 2 * k) - times::<N>(w * y, mu);
        let mut im = times::<N>(y, s + 2 * k) + times::<N>(w * x, mu);
        if let Some((b, weight)) = b {
            re = re - times::<N>(weight * b[k][2 * j + 1], mu);
            im = im + times::<N>(weight * b[k][2 * j], mu);
        }
        if k > 0 {
            re = re - times::<N>(a[k - 1][2 * j], 2 * (k - 1));
            im = im - times::<N>(a[k - 1][2 * j + 1], 2 * (k - 1));
        }
        q[0] = re;
        q[1] = im;
    }
    q
}

/// all products of the iterate v, and its residuals
pub fn values<N: Num>(t: &Tables<N>, v: &mut Run<N>, w: N::T) -> (Vec<Vec<N::T>>, Vec<Vec<N::T>>) {
    let j = t.j;
    let mut one = vec![N::ZERO; t.nb];
    for i in 0..t.g {
        N::set(&mut one[i / W], i % W, N::T::ONE);
    }
    v.f[C].put(0, &one);
    for k in 0..=j {
        let f = t.grid(&v.y[k], true);
        v.f[Y].put(k, &f);
        let f = t.grid(&v.z[k], true);
        v.f[Z].put(k, &f);
    }
    for k in 0..=j {
        metric(t, k, v, None);
        if t.finite {
            zz(t, k, v, None);
        }
    }
    if t.finite {
        for k in 0..=j {
            let mut g = below(t, k, v, None);
            for (g, &z) in g.iter_mut().zip(&v.z[k]) {
                *g = *g + times::<N>(t.e * z, 1 + 2 * k);
                *g = *g + z;
            }
            let f = t.grid(&g, true);
            v.f[RHS].put(k, &f);
        }
    }
    let (mut r1, mut r2) = (Vec::with_capacity(j + 1), Vec::with_capacity(j + 1));
    for k in 0..=j {
        let mut b = product(t, v, None, E, Y, k, true, 7);
        for (i, b) in b.iter_mut().enumerate() {
            let mut x = times::<N>(v.y[k + 1][i], k + 1) - times::<N>(v.y[k][i], 2 * k);
            if k > 0 {
                x = x + times::<N>(v.y[k - 1][i], k - 1);
            }
            *b = *b + t.two_a * x;
        }
        let f = t.grid(&b, true);
        v.f[B].put(k, &f);
        let mut q1 = lhs::<N>(&v.y, k, 1, w, None);
        let mut q2 = lhs::<N>(&v.z, k, 2, w, None);
        let h1 = product(t, v, None, C, rhs(t), k, true, 5);
        let h2 = product(t, v, None, C, B, k, true, 6);
        for i in 0..2 * t.k {
            q1[i] = q1[i] - h1[i];
            q2[i] = q2[i] - h2[i];
        }
        r1.push(q1);
        r2.push(q2);
    }
    (r1, r2)
}

/// the part of the rows k .. k + ROWS - 1 of all products that the rows of r below k make
fn gather<N: Num>(t: &Tables<N>, v: &Run<N>, r: &mut Run<N>, k: usize) {
    // by product: the tangent's factor, the value's factor
    let by: [&[(usize, usize)]; 8] = [
        &[(Y, Y)],
        &[(U, X), (X, U)],
        &[(E, C), (C, E)],
        &[(Z, Z)],
        &[(U, Z), (Z, U)],
        &[(C, rhs(t)), (rhs(t), C)],
        &[(C, B), (B, C)],
        &[(E, Y), (Y, E)],
    ];
    r.base = k;
    r.pend.clear();
    r.pend.resize(8 * t.nb * ROWS, N::ZERO);
    let s = t.j + 3;
    let mut end = vec![N::ZERO; k + ROWS]; // a factor whose rows end below k + ROWS
    for b in 0..t.nb {
        for (p, pairs) in by.iter().enumerate() {
            if (!t.finite && (p == 1 || p == 4)) || (t.fault == Fault::Gather && p == 6) {
                continue;
            }
            for &(tangent, value) in *pairs {
                let mut f = &v.f[value].g[b * s..][..s];
                if s < k + ROWS {
                    end[..s].copy_from_slice(f);
                    f = &end;
                }
                let out = &mut r.pend[(p * t.nb + b) * ROWS..][..ROWS];
                kern::gather::<N>(out, &r.f[tangent].g[b * s..][..s], f, r.first, k);
            }
        }
    }
}

/// row k of the solution r of the equations linearized about v, and its Y_(k+1)
fn linear<N: Num>(
    t: &Tables<N>,
    v: &Run<N>,
    r: &mut Run<N>,
    k: usize,
    w: N::T,
    r1: &[Vec<N::T>],
    r2: &[Vec<N::T>],
) {
    if N::GATHER && k % ROWS == 0 {
        gather(t, v, r, k);
    }
    let n = 2 * t.k;
    metric(t, k, r, Some(v));
    if t.finite {
        let f = t.grid(&below(t, k, r, Some(v)), true);
        r.f[RHS].put(k, &f);
    }
    let mut q = lhs::<N>(&r.y, k, 1, w, Some((&v.y, r.dw)));
    let h = product(t, r, Some(v), C, rhs(t), k, true, 5); // r's Z_k is still 0 here, so c_0 dZ_k stays out
    for j in 0..n {
        q[j] = q[j] - h[j];
        q[j] = q[j] + r.dr * r1[k][j];
    }
    if t.finite {
        // q is dW_k beyond the part already there
        let f = t.grid(&q, true);
        r.f[RHS].add(k, &f);
        for q in &mut q {
            *q = t.iz[k] * *q;
        }
    }
    let f = t.grid(&q, true);
    r.f[Z].put(k, &f);
    r.z[k] = q;
    if t.finite {
        zz(t, k, r, Some(v));
    }
    let mut q = lhs::<N>(&r.z, k, 2, w, Some((&v.z, r.dw)));
    let h = product(t, r, Some(v), C, B, k, true, 6);
    for j in 0..n {
        q[j] = q[j] - h[j];
        q[j] = q[j] + r.dr * r2[k][j];
    }
    let f = t.grid(&q, true);
    r.f[B].put(k, &f);
    let h = product(t, r, Some(v), E, Y, k, true, 7);
    let inv = t.recip[k + 1];
    let next: Vec<N::T> = (0..n)
        .map(|j| {
            let mut x = t.half_a * (q[j] - h[j]) + times::<N>(r.y[k][j], 2 * k);
            if k > 0 {
                x = x - times::<N>(r.y[k - 1][j], k - 1);
            }
            N::over(x, k + 1, inv)
        })
        .collect();
    let f = t.grid(&next, true);
    r.f[Y].put(k + 1, &f);
    r.y[k + 1] = next;
    if k > 1 {
        r.y[k - 2] = Vec::new();
        r.z[k - 2] = Vec::new();
    }
}

/// f of every job, each thread taking the next one as it gets free; the caller is one of the threads
fn parallel<T: Send>(threads: usize, jobs: &mut [T], f: impl Fn(&mut T) + Sync) {
    if threads < 2 || jobs.len() < 2 {
        jobs.iter_mut().for_each(f);
        return;
    }
    let next = Mutex::new(jobs.iter_mut());
    let run = || loop {
        let job = next.lock().expect("no job panicked").next();
        match job {
            Some(job) => f(job),
            None => break,
        }
    };
    std::thread::scope(|s| {
        for _ in 1..threads {
            s.spawn(run);
        }
        run();
    });
}

/// one part's share of a mixing job
struct Job<'a, N: Num> {
    parts: Vec<&'a mut [N::Block]>,
    to: usize,
    powers: bool,
    low: Vec<usize>,
    lanes: usize,
}

const REGROWN: f64 = if cfg!(feature = "mutate_regrown_0") {
    0.0
} else if cfg!(feature = "mutate_regrown_max") {
    1e300
} else {
    65536.0
};

/// Combine the parts after row k by elimination on Y_(k+1), pivots from the harmonics r0 up while they exceed 1. The
/// last part is the particular one: it takes multiples of the others and never serves as a pivot.
fn eliminate<N: Num>(
    t: &Tables<N>,
    parts: &mut [Run<N>],
    k: usize,
    r0: usize,
    threads: usize,
) -> Result<(), TooLarge> {
    let (n, m) = (2 * t.k, parts.len());
    let zero = N::Wide::ZERO;
    let mut w: Vec<Vec<N::Wide>> = (0..n)
        .map(|r| parts.iter().map(|p| N::widen(p.y[k + 1][r])).collect())
        .collect();
    // c[p][q]: part p in new q
    let mut c = vec![vec![zero; m]; m];
    for (q, row) in c.iter_mut().enumerate() {
        row[q] = N::Wide::ONE;
    }
    let mut order: Vec<usize> = Vec::new();
    let (mut row, mut used) = (vec![false; n], vec![false; m]);
    loop {
        let mut best: Option<(usize, usize)> = None;
        let mut size = zero;
        for r in r0..n {
            for q in 0..m - 1 {
                let x = w[r][q];
                if !row[r] && !used[q] && N::larger(x, size) {
                    best = Some((r, q));
                    size = x;
                }
            }
        }
        let Some((pr, pq)) = best else { break };
        if !N::larger(size, N::Wide::ONE) {
            break;
        }
        row[pr] = true;
        used[pq] = true;
        order.push(pq);
        let u = N::Wide::ONE / w[pr][pq];
        for r in &mut w {
            r[pq] = r[pq] * u;
        }
        for &p in &order {
            c[p][pq] = c[p][pq] * u;
        }
        for q in 0..m {
            if used[q] {
                continue;
            }
            let u = w[pr][q];
            for r in &mut w {
                r[q] = r[q] - u * r[pq];
            }
            for &p in &order {
                c[p][q] = c[p][q] - u * c[p][pq];
            }
        }
    }
    let s = order.len();
    let mut depth = vec![s; m];
    for (i, &p) in order.iter().enumerate() {
        depth[p] = i;
    }
    let mut first: Vec<usize> = parts.iter().map(|p| p.first).collect();
    let fits = |q: usize| (0..depth[q]).all(|i| N::fits(c[order[i]][q])) && N::fits(c[q][q]);
    if !(0..m).all(fits) {
        return Err(TooLarge("overflow".into()));
    }
    let coefs: Vec<Vec<N::T>> = (0..m)
        .map(|q| {
            let mut coefs = vec![N::T::ZERO; s + 1];
            for i in 0..depth[q] {
                coefs[i] = N::narrow(c[order[i]][q]);
                first[q] = first[q].min(parts[order[i]].first);
            }
            coefs[depth[q]] = N::narrow(c[q][q]); // 1 for a part that is no pivot
            coefs
        })
        .collect();
    let mixing = Mixing::<N> {
        order,
        used,
        depth,
        coefs,
    };
    // one number of every part
    let mix = |x: &mut [N::T]| {
        let input: Vec<N::T> = mixing.order.iter().map(|&p| x[p]).collect();
        for (q, x) in x.iter_mut().enumerate() {
            let products = mixing.coefs[q][..mixing.terms(q)].iter().zip(&input);
            let own = (!mixing.used[q]).then_some(&*x);
            *x = N::T::sum(products, own);
        }
    };
    let mut x = vec![N::T::ZERO; m];
    macro_rules! mix {
        ($($place:tt)+) => {{
            for (x, p) in x.iter_mut().zip(parts.iter()) {
                *x = p.$($place)+;
            }
            mix(&mut x);
            for (&x, p) in x.iter().zip(parts.iter_mut()) {
                p.$($place)+ = x;
            }
        }};
    }
    for j in 0..n {
        mix!(y[k + 1][j]);
        mix!(y[k][j]);
        mix!(z[k][j]);
    }
    if t.fault != Fault::Elimination {
        mix!(dw);
    }
    if t.finite {
        for j in 0..2 * t.ke {
            mix!(eh[k][j]);
            mix!(cum_e[j]);
            mix!(cum_zz[j]);
        }
    }

    let (fields, size) = (if t.finite { 8 } else { 5 }, t.j + 3);
    let pends = if N::GATHER { 8 } else { 0 };
    let mut jobs: Vec<Job<N>> = (0..(fields + pends) * t.nb)
        .map(|i| {
            let powers = i < fields * t.nb;
            Job {
                parts: Vec::with_capacity(m),
                to: if powers { k + 2 } else { ROWS },
                powers,
                low: vec![k + 2; m],
                lanes: if powers {
                    (t.g - i % t.nb * W).min(W)
                } else {
                    W
                },
            }
        })
        .collect();
    for p in parts.iter_mut() {
        let (powers, sums) = jobs.split_at_mut(fields * t.nb);
        let blocks = p.f[..fields].iter_mut().flat_map(|f| f.g.chunks_mut(size));
        for (job, block) in powers.iter_mut().zip(blocks) {
            job.parts.push(block);
        }
        for (job, block) in sums.iter_mut().zip(p.pend.chunks_mut(ROWS)) {
            job.parts.push(block);
        }
    }
    let l0 = first.iter().copied().min().unwrap_or(0);
    parallel(threads, &mut jobs, |job| {
        let from = if job.powers { l0 } else { 0 };
        let low = job.powers.then_some(&mut job.low[..]);
        kern::mix::<N>(
            &mixing,
            &mut job.parts,
            &first,
            from,
            job.to,
            low,
            job.lanes,
        );
    });
    let lows: Vec<usize> = (0..m)
        .map(|q| jobs.iter().map(|j| j.low[q]).min().unwrap_or(k + 2))
        .collect();
    drop(jobs);
    for (p, low) in parts.iter_mut().zip(lows) {
        p.first = low;
    }
    Ok(())
}

/// what Newton's step adds to the iterate
pub struct Step<T> {
    pub y: Vec<Vec<T>>,
    pub z: Vec<Vec<T>>,
    /// of omega, and the two rows of Y_(J+1) that a held solve leaves
    pub dw: T,
    pub g: [T; 2],
    /// eliminations, and the decades that they took out
    pub count: usize,
    pub grown: f64,
}

/// a number passed the largest size of its type: what did
pub struct TooLarge(pub String);

/// Newton's step about v: the parts that start from the harmonics o, o + 1, ... and the particular one, and their sum
/// with Y_(J+1) = 0
pub fn newton_step<N: Num>(
    t: &Tables<N>,
    v: &Run<N>,
    parts: &mut [Run<N>],
    o: usize,
    threads: usize,
    w: N::T,
    r1: &[Vec<N::T>],
    r2: &[Vec<N::T>],
) -> Result<Step<N::T>, TooLarge> {
    let (m, n, j) = (parts.len() - 1, 2 * t.k, t.j);
    for (p, r) in parts.iter_mut().enumerate() {
        r.init(t);
        r.first = 0;
        r.dw = N::T::ZERO;
        r.dr = N::T::ZERO;
        r.y[0] = vec![N::T::ZERO; n];
        if p == m {
            r.dr = N::T::ONE;
        } else if p + o == 1 {
            r.dw = N::T::ONE;
        } else {
            r.y[0][p + o] = N::T::ONE;
        }
        let f = t.grid(&r.y[0], true);
        r.f[Y].put(0, &f);
    }
    let (mut count, mut grown) = (0, 0.0);
    // the particular part's size after the last elimination
    let mut left = 0.0;
    for k in 0..=j {
        parallel(threads, parts, |r| linear(t, v, r, k, w, r1, r2));
        let largest = |r: &Run<N>| r.y[k + 1].iter().fold(0.0, |a, &x| top_of(a, mag::<N>(x)));
        // the last part carries the step's own size, which no elimination takes away
        let own = largest(&parts[m]);
        let growth = parts[..m].iter().fold(0.0, |a, r| top_of(a, largest(r)));
        let top = top_of(own, growth);
        if let Some(bits) = N::INTEGER_BITS {
            if top > 2f64.powi(bits - 24) {
                return Err(TooLarge(format!(
                    "a part reaches {top:.1e} in one row: too large for {} integer words",
                    bits / 64
                )));
            }
        }
        let room = N::INTEGER_BITS.map_or(N::TOP, |bits| bits - 68);
        // past its room the particular part asks again only once it has grown, or every row would
        let swollen = own > 2f64.powi(room) && own > REGROWN * left;
        if k < j && (growth > 2f64.powi(N::TOP) || swollen) {
            eliminate(t, parts, k, o, threads)?;
            left = largest(&parts[m]);
            count += 1;
            grown += top.log10();
        }
    }
    let mut a: Vec<Vec<N::Wide>> = (0..m)
        .map(|r| {
            let mut row: Vec<N::Wide> = parts.iter().map(|p| N::widen(p.y[j + 1][r + o])).collect();
            row[m] = -row[m];
            row
        })
        .collect();
    for c in 0..m {
        let mut pv = c;
        for r in c..m {
            if a[r][c].to_f64().abs() > a[pv][c].to_f64().abs() {
                pv = r;
            }
        }
        a.swap(c, pv);
        for r in 0..m {
            if r != c {
                let q = a[r][c] / a[c][c];
                for k in c..=m {
                    a[r][k] = a[r][k] - q * a[c][k];
                }
            }
        }
    }
    // the weights of the parts
    let weights: Vec<N::Wide> = (0..m).map(|r| a[r][m] / a[r][r]).collect();
    if !weights.iter().all(|&x| N::fits(x)) {
        return Err(TooLarge("overflow".into()));
    }
    let mut al: Vec<N::T> = weights.into_iter().map(N::narrow).collect();
    al.push(N::T::ONE);

    let mut jobs: Vec<(usize, Vec<N::T>)> = (0..2 * (j + 1)).map(|i| (i, Vec::new())).collect();
    let parts_ref: &[Run<N>] = parts;
    parallel(threads, &mut jobs, |(i, out)| {
        let (k, field) = (*i / 2, if *i % 2 == 0 { Y } else { Z });
        let terms: Vec<kern::Term<N>> = al
            .iter()
            .zip(parts_ref)
            .map(|(&al, p)| (al, &p.f[field].g[k..], p.f[field].s))
            .collect();
        let mut f = vec![N::ZERO; t.nb];
        kern::lin::<N>(&mut f, 1, t.nb, false, &terms);
        *out = t.project(&f, true);
    });
    let (mut y, mut z) = (Vec::with_capacity(j + 1), Vec::with_capacity(j + 1));
    for (i, out) in jobs {
        if i % 2 == 0 {
            y.push(out);
        } else {
            z.push(out);
        }
    }
    let mut dw = N::T::ZERO;
    for (&al, p) in al.iter().zip(parts.iter()) {
        dw = dw + al * p.dw;
    }
    let mut g = [N::T::ZERO; 2];
    if o > 0 {
        for (i, g) in g.iter_mut().enumerate() {
            for (&al, p) in al.iter().zip(parts.iter()) {
                *g = *g + al * p.y[j + 1][i];
            }
        }
    }
    Ok(Step {
        y,
        z,
        dw,
        g,
        count,
        grown,
    })
}
