//! The evolution of family_referee.py `solve`, in f64 or double-double: h = d_r(r phi) on outgoing cones at D = 4 (Christodoulou
//! 1986) in X = r/R, s = -ln R, on Chebyshev domains that follow each other from the center to the light cone, and its
//! linearization. The operators come from Python in double-double. No other crate is used: the double-double arithmetic is here.

use std::ops::{Add, Mul, Neg, Sub};

#[derive(Clone, Copy)]
#[repr(C)]
pub struct Dd {
    h: f64,
    l: f64,
}

#[inline(always)]
fn quick(a: f64, b: f64) -> Dd {
    let s = a + b;
    Dd { h: s, l: b - (s - a) }
}

#[inline(always)]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let v = s - a;
    (s, (a - (s - v)) + (b - v))
}

impl Add for Dd {
    type Output = Dd;
    #[inline(always)]
    fn add(self, y: Dd) -> Dd {
        let (s, e) = two_sum(self.h, y.h);
        let (t, f) = two_sum(self.l, y.l);
        let v = quick(s, e + t);
        quick(v.h, v.l + f)
    }
}

impl Neg for Dd {
    type Output = Dd;
    #[inline(always)]
    fn neg(self) -> Dd {
        Dd { h: -self.h, l: -self.l }
    }
}

impl Sub for Dd {
    type Output = Dd;
    #[inline(always)]
    fn sub(self, y: Dd) -> Dd {
        self + -y
    }
}

impl Mul for Dd {
    type Output = Dd;
    #[inline(always)]
    fn mul(self, y: Dd) -> Dd {
        let p = self.h * y.h;
        let e = self.h.mul_add(y.h, -p) + (self.h * y.l + self.l * y.h);
        quick(p, e)
    }
}

pub trait Num: Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Neg<Output = Self> {
    const ZERO: Self;
    fn of(x: Dd) -> Self;
    fn f(x: f64) -> Self;
    fn recip(self) -> Self;
    fn exp(self) -> Self;
}

impl Num for f64 {
    const ZERO: f64 = 0.0;
    fn of(x: Dd) -> f64 {
        x.h
    }
    fn f(x: f64) -> f64 {
        x
    }
    fn recip(self) -> f64 {
        1.0 / self
    }
    fn exp(self) -> f64 {
        f64::exp(self)
    }
}

impl Num for Dd {
    const ZERO: Dd = Dd { h: 0.0, l: 0.0 };
    fn of(x: Dd) -> Dd {
        x
    }
    fn f(x: f64) -> Dd {
        Dd { h: x, l: 0.0 }
    }
    fn recip(self) -> Dd {
        let q = Dd::f(1.0 / self.h);
        let q = q + q * (Dd::f(1.0) - self * q);
        q + q * (Dd::f(1.0) - self * q)
    }
    fn exp(self) -> Dd {
        const LN2: Dd = Dd { h: 0.693_147_180_559_945_3, l: 2.319_046_813_846_299_6e-17 };
        let k = (self.h / LN2.h).round();
        let r = (self - LN2 * Dd::f(k)) * Dd::f(1.0 / 512.0);
        // exp(r) - 1 by its series, then (1 + e)^2 - 1 = e (2 + e) nine times
        let mut e = Dd::ZERO;
        let mut term = Dd::f(1.0);
        for i in 1..14 {
            term = term * r * Dd::f(i as f64).recip();
            e = e + term;
        }
        for _ in 0..9 {
            e = e * (e + Dd::f(2.0));
        }
        (e + Dd::f(1.0)) * Dd::f(2f64.powi(k as i32))
    }
}

/// One grid: domain d holds points lo[d]..lo[d]+n[d], its matrices are column-major.
struct Grid<N> {
    lo: Vec<usize>,
    n: Vec<usize>,
    t: usize,
    x: Vec<N>,
    rx: Vec<N>,
    der: Vec<Vec<N>>,
    int: Vec<Vec<N>>,
    /// mean over [0, X] in the first domain
    first: Vec<N>,
}

#[inline(always)]
fn apply<N: Num>(m: &[N], u: &[N], out: &mut [N]) {
    let n = u.len();
    out.fill(N::ZERO);
    for (j, &uj) in u.iter().enumerate() {
        for (o, &a) in out.iter_mut().zip(&m[j * n..(j + 1) * n]) {
            *o = *o + a * uj;
        }
    }
}

impl<N: Num> Grid<N> {
    fn deriv(&self, u: &[N], out: &mut [N]) {
        for d in 0..self.n.len() {
            let q = self.lo[d]..self.lo[d] + self.n[d];
            apply(&self.der[d], &u[q.clone()], &mut out[q]);
        }
    }
    /// integral from 0, each domain starting from the end of the one before
    fn integ(&self, u: &[N], out: &mut [N]) {
        for d in 0..self.n.len() {
            let q = self.lo[d]..self.lo[d] + self.n[d];
            apply(&self.int[d], &u[q.clone()], &mut out[q.clone()]);
            if d > 0 {
                let c = out[self.lo[d] - 1];
                for o in &mut out[q] {
                    *o = *o + c;
                }
            }
        }
    }
    fn mean(&self, u: &[N], out: &mut [N]) {
        self.integ(u, out);
        for (o, &r) in out.iter_mut().zip(&self.rx).skip(self.n[0]) {
            *o = *o * r;
        }
        apply(&self.first, &u[..self.n[0]], &mut out[..self.n[0]]);
    }
    fn join(&self, u: &mut [N]) {
        for d in 1..self.n.len() {
            u[self.lo[d] - 1] = u[self.lo[d]];
        }
    }

    /// u holds the field, then the perturbations, each of t values
    fn rhs(&self, u: &[N], out: &mut [N], source: N, w: &mut Work<N>) {
        let t = self.t;
        let Work { a, m, p, g, gm, gp, v, f, dh, b, q, dm, dp, dg } = w;
        let two = N::f(2.0);
        self.mean(&u[..t], m);
        self.deriv(m, p);
        for i in 0..t {
            a[i] = self.x[i] * p[i] * p[i];
        }
        self.integ(a, b);
        for i in 0..t {
            g[i] = (two * b[i]).exp();
        }
        self.mean(g, gm);
        self.deriv(gm, gp);
        let r1 = gm[t - 1].recip();
        for i in 0..t {
            v[i] = self.x[i] - gm[i] * r1;
            f[i] = self.x[i] * gp[i] * p[i] * r1;
        }
        self.deriv(&u[..t], dh);
        for i in 0..t {
            out[i] = -(v[i] * dh[i]) + source * f[i];
        }
        self.join(&mut out[..t]);
        for (col, o) in u[t..].chunks_exact(t).zip(out[t..].chunks_exact_mut(t)) {
            self.mean(col, m);
            self.deriv(m, q);
            for i in 0..t {
                a[i] = self.x[i] * p[i] * q[i];
            }
            self.integ(a, b);
            for i in 0..t {
                dg[i] = N::f(4.0) * g[i] * b[i];
            }
            self.mean(dg, dm);
            self.deriv(dm, dp);
            let dm1 = dm[t - 1];
            self.deriv(col, b);
            for i in 0..t {
                let dv = (gm[i] * dm1 * r1 - dm[i]) * r1;
                let df = self.x[i] * (dp[i] * p[i] + gp[i] * q[i]) * r1 - f[i] * dm1 * r1;
                o[i] = -(v[i] * b[i]) - dv * dh[i] + source * df;
            }
            self.join(o);
        }
    }

    fn evolve(&self, u: &mut [N], h: N, steps: usize, source: N) {
        let mut w = Work::new(self.t);
        let len = u.len();
        let (half, sixth, two) = (h * N::f(0.5), h * N::of(Dd::f(6.0).recip()), N::f(2.0));
        let mut k = [vec![N::ZERO; len], vec![N::ZERO; len], vec![N::ZERO; len], vec![N::ZERO; len]];
        let mut y = vec![N::ZERO; len];
        for _ in 0..steps {
            self.rhs(u, &mut k[0], source, &mut w);
            for (s, c) in [(1, half), (2, half), (3, h)] {
                for i in 0..len {
                    y[i] = u[i] + c * k[s - 1][i];
                }
                self.rhs(&y, &mut k[s], source, &mut w);
            }
            for i in 0..len {
                u[i] = u[i] + sixth * (k[0][i] + two * (k[1][i] + k[2][i]) + k[3][i]);
            }
            for col in u.chunks_exact_mut(self.t) {
                self.join(col);
            }
        }
    }
}

struct Work<N> {
    a: Vec<N>,
    m: Vec<N>,
    p: Vec<N>,
    g: Vec<N>,
    gm: Vec<N>,
    gp: Vec<N>,
    v: Vec<N>,
    f: Vec<N>,
    dh: Vec<N>,
    b: Vec<N>,
    q: Vec<N>,
    dm: Vec<N>,
    dp: Vec<N>,
    dg: Vec<N>,
}

impl<N: Num> Work<N> {
    fn new(t: usize) -> Self {
        let z = || vec![N::ZERO; t];
        Work { a: z(), m: z(), p: z(), g: z(), gm: z(), gp: z(), v: z(), f: z(), dh: z(), b: z(), q: z(), dm: z(), dp: z(), dg: z() }
    }
}

/// x, rx: t values; der, int: the matrices of all domains one after another; first: n[0]^2
unsafe fn grid<N: Num>(k: usize, n: *const u32, x: *const Dd, rx: *const Dd, der: *const Dd, int: *const Dd, first: *const Dd) -> Grid<N> {
    let n: Vec<usize> = std::slice::from_raw_parts(n, k).iter().map(|&v| v as usize).collect();
    let mut lo = vec![0; k];
    for d in 1..k {
        lo[d] = lo[d - 1] + n[d - 1];
    }
    let t = lo[k - 1] + n[k - 1];
    let take = |p: *const Dd, len: usize| -> Vec<N> { std::slice::from_raw_parts(p, len).iter().map(|&v| N::of(v)).collect() };
    let mats = |p: *const Dd| -> Vec<Vec<N>> {
        let mut at = 0;
        n.iter()
            .map(|&m| {
                let out = take(p.add(at), m * m);
                at += m * m;
                out
            })
            .collect()
    };
    let (der, int, first) = (mats(der), mats(int), take(first, n[0] * n[0]));
    Grid { x: take(x, t), rx: take(rx, t), der, int, first, lo, n, t }
}

macro_rules! export {
    ($evolve:ident, $rhs:ident, $num:ty) => {
        /// # Safety
        /// The pointers describe the grid as `grid` reads it; u holds c columns of t values and is replaced by its value a time time later.
        #[no_mangle]
        pub unsafe extern "C" fn $evolve(
            k: usize, n: *const u32, x: *const Dd, rx: *const Dd, der: *const Dd, int: *const Dd, first: *const Dd,
            u: *mut $num, c: usize, time: *const Dd, steps: usize, source: *const Dd,
        ) {
            let g: Grid<$num> = grid(k, n, x, rx, der, int, first);
            let u = std::slice::from_raw_parts_mut(u, c * g.t);
            let h = <$num as Num>::of(*time * Num::recip(Dd::f(steps as f64)));
            g.evolve(u, h, steps, <$num as Num>::of(*source));
        }

        /// # Safety
        /// As for the evolution; out receives the time derivative of u.
        #[no_mangle]
        pub unsafe extern "C" fn $rhs(
            k: usize, n: *const u32, x: *const Dd, rx: *const Dd, der: *const Dd, int: *const Dd, first: *const Dd,
            u: *const $num, c: usize, out: *mut $num, source: *const Dd,
        ) {
            let g: Grid<$num> = grid(k, n, x, rx, der, int, first);
            let u = std::slice::from_raw_parts(u, c * g.t);
            let out = std::slice::from_raw_parts_mut(out, c * g.t);
            g.rhs(u, out, <$num as Num>::of(*source), &mut Work::new(g.t));
        }
    };
}

export!(referee_evolve_f64, referee_rhs_f64, f64);
export!(referee_evolve_dd, referee_rhs_dd, Dd);

/// # Safety
/// a, b, out hold len values each; out receives exp(a) (kind 0), a * b (1), a + b (2) or 1/a (3), for tests.
#[no_mangle]
pub unsafe extern "C" fn referee_op(kind: u32, len: usize, a: *const Dd, b: *const Dd, out: *mut Dd) {
    for i in 0..len {
        let (x, y) = (*a.add(i), *b.add(i));
        *out.add(i) = match kind {
            0 => Num::exp(x),
            1 => x * y,
            2 => x + y,
            _ => Num::recip(x),
        };
    }
}
