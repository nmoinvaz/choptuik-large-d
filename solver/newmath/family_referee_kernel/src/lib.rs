//! The evolution of family_referee.py `solve`, in f64 or double-double: h = d_r(r phi) on outgoing cones at D = 4 (Christodoulou
//! 1986) in X = r/R, s = -ln R, on Chebyshev domains that follow each other from the center to the light cone, and its
//! linearization. The operators come from Python in double-double. No other crate is used: the double-double arithmetic is here.

use std::ops::{Add, Mul, Neg, Sub};

/// one f64, or four side by side
pub trait Lane: Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Neg<Output = Self> {
    const WIDTH: usize;
    fn splat(x: f64) -> Self;
    /// a b - c with one rounding
    fn mul_sub(a: Self, b: Self, c: Self) -> Self;
    /// a b + c with one rounding
    fn fused(a: Self, b: Self, c: Self) -> Self;
    fn get(&self, i: usize) -> f64;
    fn set(&mut self, i: usize, x: f64);
}

impl Lane for f64 {
    const WIDTH: usize = 1;
    #[inline(always)]
    fn splat(x: f64) -> f64 {
        x
    }
    #[inline(always)]
    fn mul_sub(a: f64, b: f64, c: f64) -> f64 {
        a.mul_add(b, -c)
    }
    #[inline(always)]
    fn fused(a: f64, b: f64, c: f64) -> f64 {
        a.mul_add(b, c)
    }
    fn get(&self, _: usize) -> f64 {
        *self
    }
    fn set(&mut self, _: usize, x: f64) {
        *self = x;
    }
}

#[derive(Clone, Copy)]
#[repr(C, align(32))]
pub struct F4([f64; 4]);

macro_rules! f4 {
    ($tr:ident, $f:ident, $op:tt) => {
        impl $tr for F4 {
            type Output = F4;
            #[inline(always)]
            fn $f(self, y: F4) -> F4 {
                F4(std::array::from_fn(|i| self.0[i] $op y.0[i]))
            }
        }
    };
}
f4!(Add, add, +);
f4!(Sub, sub, -);
f4!(Mul, mul, *);

impl Neg for F4 {
    type Output = F4;
    #[inline(always)]
    fn neg(self) -> F4 {
        F4(std::array::from_fn(|i| -self.0[i]))
    }
}

impl Lane for F4 {
    const WIDTH: usize = 4;
    #[inline(always)]
    fn splat(x: f64) -> F4 {
        F4([x; 4])
    }
    #[inline(always)]
    fn mul_sub(a: F4, b: F4, c: F4) -> F4 {
        F4(std::array::from_fn(|i| a.0[i].mul_add(b.0[i], -c.0[i])))
    }
    #[inline(always)]
    fn fused(a: F4, b: F4, c: F4) -> F4 {
        F4(std::array::from_fn(|i| a.0[i].mul_add(b.0[i], c.0[i])))
    }
    fn get(&self, i: usize) -> f64 {
        self.0[i]
    }
    fn set(&mut self, i: usize, x: f64) {
        self.0[i] = x;
    }
}

#[derive(Clone, Copy)]
#[repr(C)]
pub struct Dd<T = f64> {
    h: T,
    l: T,
}

#[inline(always)]
fn quick<T: Lane>(a: T, b: T) -> Dd<T> {
    let s = a + b;
    Dd { h: s, l: b - (s - a) }
}

#[inline(always)]
fn two_sum<T: Lane>(a: T, b: T) -> (T, T) {
    let s = a + b;
    let v = s - a;
    (s, (a - (s - v)) + (b - v))
}

impl<T: Lane> Add for Dd<T> {
    type Output = Dd<T>;
    #[inline(always)]
    fn add(self, y: Dd<T>) -> Dd<T> {
        let (s, e) = two_sum(self.h, y.h);
        let (t, f) = two_sum(self.l, y.l);
        let v = quick(s, e + t);
        quick(v.h, v.l + f)
    }
}

impl<T: Lane> Neg for Dd<T> {
    type Output = Dd<T>;
    #[inline(always)]
    fn neg(self) -> Dd<T> {
        Dd { h: -self.h, l: -self.l }
    }
}

impl<T: Lane> Sub for Dd<T> {
    type Output = Dd<T>;
    #[inline(always)]
    fn sub(self, y: Dd<T>) -> Dd<T> {
        self + -y
    }
}

impl<T: Lane> Mul for Dd<T> {
    type Output = Dd<T>;
    #[inline(always)]
    fn mul(self, y: Dd<T>) -> Dd<T> {
        let p = self.h * y.h;
        let e = T::mul_sub(self.h, y.h, p) + (self.h * y.l + self.l * y.h);
        quick(p, e)
    }
}

/// a value of one precision, alone (the field) or one per lane (perturbations)
pub trait Num: Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Neg<Output = Self> {
    /// the same precision, one lane
    type One: Field;
    const WIDTH: usize;
    fn splat(x: Self::One) -> Self;
    fn get(&self, i: usize) -> Self::One;
    fn set(&mut self, i: usize, x: Self::One);
    /// out = m u, for a square m
    fn apply(m: &Mat<Self::One>, u: &[Self], out: &mut [Self]);
}

/// what the field itself needs
pub trait Field: Num<One = Self> {
    const ZERO: Self;
    fn of(x: Dd) -> Self;
    fn recip(self) -> Self;
    fn exp(self) -> Self;
    fn positive(self) -> bool;
}

macro_rules! plain {
    ($t:ty) => {
        impl Num for $t {
            type One = f64;
            const WIDTH: usize = <$t as Lane>::WIDTH;
            #[inline(always)]
            fn splat(x: f64) -> $t {
                <$t as Lane>::splat(x)
            }
            fn get(&self, i: usize) -> f64 {
                Lane::get(self, i)
            }
            fn set(&mut self, i: usize, x: f64) {
                Lane::set(self, i, x)
            }
            fn apply(m: &Mat<f64>, u: &[$t], out: &mut [$t]) {
                plain_apply(&m.row, u, out)
            }
        }
    };
}
plain!(f64);
plain!(F4);

macro_rules! double {
    ($t:ty, $apply:ident) => {
        impl Num for Dd<$t> {
            type One = Dd<f64>;
            const WIDTH: usize = <$t as Lane>::WIDTH;
            #[inline(always)]
            fn splat(x: Dd) -> Dd<$t> {
                Dd { h: Lane::splat(x.h), l: Lane::splat(x.l) }
            }
            fn get(&self, i: usize) -> Dd {
                Dd { h: Lane::get(&self.h, i), l: Lane::get(&self.l, i) }
            }
            fn set(&mut self, i: usize, x: Dd) {
                Lane::set(&mut self.h, i, x.h);
                Lane::set(&mut self.l, i, x.l);
            }
            fn apply(m: &Mat<Dd>, u: &[Dd<$t>], out: &mut [Dd<$t>]) {
                $apply(m, u, out)
            }
        }
    };
}
double!(f64, field_apply);
double!(F4, tangent_apply);

fn field_apply(m: &Mat<Dd>, u: &[Dd], out: &mut [Dd]) {
    let n = u.len();
    let mut i = 0;
    while i + 12 <= n {
        dd_cols::<3>(m, i, u, out);
        i += 12;
    }
    while i + 4 <= n {
        dd_cols::<1>(m, i, u, out);
        i += 4;
    }
    while i < n {
        let (mut s, mut c) = (0.0, 0.0);
        for (j, uj) in u.iter().enumerate() {
            let a = m.row[i * n + j];
            step(&mut s, &mut c, a.h, a.l, uj.h, uj.l);
        }
        out[i] = quick(s, c);
        i += 1;
    }
}

fn tangent_apply(m: &Mat<Dd>, u: &[Dd<F4>], out: &mut [Dd<F4>]) {
    let n = u.len();
    let mut i = 0;
    while i + 4 <= n {
        dd_rows::<4>(&m.row[i * n..(i + 4) * n], u, &mut out[i..i + 4]);
        i += 4;
    }
    while i < n {
        dd_rows::<1>(&m.row[i * n..(i + 1) * n], u, &mut out[i..i + 1]);
        i += 1;
    }
}

impl Field for f64 {
    const ZERO: f64 = 0.0;
    fn of(x: Dd) -> f64 {
        x.h
    }
    fn recip(self) -> f64 {
        1.0 / self
    }
    fn positive(self) -> bool {
        self > 0.0
    }
    fn exp(self) -> f64 {
        f64::exp(self)
    }
}

fn dd(x: f64) -> Dd {
    Dd { h: x, l: 0.0 }
}

impl Field for Dd {
    const ZERO: Dd = Dd { h: 0.0, l: 0.0 };
    fn of(x: Dd) -> Dd {
        x
    }
    fn recip(self) -> Dd {
        let q = dd(1.0 / self.h);
        let q = q + q * (dd(1.0) - self * q);
        q + q * (dd(1.0) - self * q)
    }
    fn positive(self) -> bool {
        self.h > 0.0
    }
    fn exp(self) -> Dd {
        const LN2: Dd = Dd { h: 0.693_147_180_559_945_3, l: 2.319_046_813_846_299_6e-17 };
        let k = (self.h / LN2.h).round();
        let r = (self - LN2 * dd(k)) * dd(1.0 / 512.0);
        // exp(r) - 1 by its series, then (1 + e)^2 - 1 = e (2 + e) nine times
        let mut e = Dd::ZERO;
        let mut term = dd(1.0);
        for i in 1..14 {
            term = term * r * dd(i as f64).recip();
            e = e + term;
        }
        for _ in 0..9 {
            e = e * (e + dd(2.0));
        }
        (e + dd(1.0)) * dd(2f64.powi(k as i32))
    }
}

/// One grid: domain d holds points lo[d]..lo[d]+n[d], its matrices are row by row.
struct Grid<N> {
    lo: Vec<usize>,
    n: Vec<usize>,
    t: usize,
    x: Vec<N>,
    rx: Vec<N>,
    der: Vec<Mat<N>>,
    int: Vec<Mat<N>>,
    /// mean over [0, X] in the first domain
    first: Mat<N>,
}

/// a matrix row by row, and for the double-double field also column by column with the two parts apart
pub struct Mat<S> {
    row: Vec<S>,
    hi: Vec<f64>,
    lo: Vec<f64>,
}

/// B rows of m times u, with fused multiply-add
#[inline(always)]
fn rows<L: Lane + Num<One = f64>, const B: usize>(m: &[f64], u: &[L], out: &mut [L]) {
    let n = u.len();
    assert!(m.len() == B * n && out.len() == B);
    let mut acc = [<L as Lane>::splat(0.0); B];
    for (j, &uj) in u.iter().enumerate() {
        for (r, a) in acc.iter_mut().enumerate() {
            // r < B and j < n, so r n + j < B n
            *a = L::fused(<L as Lane>::splat(unsafe { *m.get_unchecked(r * n + j) }), uj, *a);
        }
    }
    out.copy_from_slice(&acc);
}

fn plain_apply<L: Lane + Num<One = f64>>(m: &[f64], u: &[L], out: &mut [L]) {
    let n = u.len();
    let mut i = 0;
    while i + 8 <= n {
        rows::<L, 8>(&m[i * n..(i + 8) * n], u, &mut out[i..i + 8]);
        i += 8;
    }
    while i < n {
        rows::<L, 1>(&m[i * n..(i + 1) * n], u, &mut out[i..i + 1]);
        i += 1;
    }
}

/// adds a u to the sum s with the carry c: the product's error and the sum's go into c, which joins s only at the end
#[inline(always)]
fn step<T: Lane>(s: &mut T, c: &mut T, ah: T, al: T, uh: T, ul: T) {
    let p = ah * uh;
    let e = T::fused(al, uh, T::fused(ah, ul, T::mul_sub(ah, uh, p)));
    let (sum, f) = two_sum(*s, p);
    *s = sum;
    *c = *c + (f + e);
}

/// B rows of m times the perturbations u, four to a lane
#[inline(always)]
fn dd_rows<const B: usize>(m: &[Dd], u: &[Dd<F4>], out: &mut [Dd<F4>]) {
    let n = u.len();
    assert!(m.len() == B * n && out.len() == B);
    let zero = <F4 as Lane>::splat(0.0);
    let (mut s, mut c) = ([zero; B], [zero; B]);
    for (j, uj) in u.iter().enumerate() {
        for r in 0..B {
            let a = unsafe { *m.get_unchecked(r * n + j) };
            step(&mut s[r], &mut c[r], <F4 as Lane>::splat(a.h), <F4 as Lane>::splat(a.l), uj.h, uj.l);
        }
    }
    for r in 0..B {
        out[r] = quick(s[r], c[r]);
    }
}

/// 4 B rows of the field's product, four rows to a lane
#[inline(always)]
fn dd_cols<const B: usize>(m: &Mat<Dd>, i: usize, u: &[Dd], out: &mut [Dd]) {
    let n = u.len();
    assert!(i + 4 * B <= n && m.hi.len() == n * n && m.lo.len() == n * n);
    let zero = <F4 as Lane>::splat(0.0);
    let (mut s, mut c) = ([zero; B], [zero; B]);
    for (j, uj) in u.iter().enumerate() {
        let (uh, ul) = (<F4 as Lane>::splat(uj.h), <F4 as Lane>::splat(uj.l));
        for b in 0..B {
            // i + 4 b + 3 < n, so all four entries are in column j
            let at = j * n + i + 4 * b;
            let ah = F4(unsafe { *(m.hi.as_ptr().add(at) as *const [f64; 4]) });
            let al = F4(unsafe { *(m.lo.as_ptr().add(at) as *const [f64; 4]) });
            step(&mut s[b], &mut c[b], ah, al, uh, ul);
        }
    }
    for b in 0..B {
        let v = quick(s[b], c[b]);
        for k in 0..4 {
            out[i + 4 * b + k] = Dd { h: v.h.0[k], l: v.l.0[k] };
        }
    }
}

impl<S: Field> Grid<S> {
    fn deriv<V: Num<One = S>>(&self, u: &[V], out: &mut [V]) {
        for d in 0..self.n.len() {
            let q = self.lo[d]..self.lo[d] + self.n[d];
            V::apply(&self.der[d], &u[q.clone()], &mut out[q]);
        }
    }
    /// integral from 0, each domain starting from the end of the one before
    fn integ<V: Num<One = S>>(&self, u: &[V], out: &mut [V]) {
        for d in 0..self.n.len() {
            let q = self.lo[d]..self.lo[d] + self.n[d];
            V::apply(&self.int[d], &u[q.clone()], &mut out[q.clone()]);
            if d > 0 {
                let c = out[self.lo[d] - 1];
                for o in &mut out[q] {
                    *o = *o + c;
                }
            }
        }
    }
    fn mean<V: Num<One = S>>(&self, u: &[V], out: &mut [V]) {
        self.integ(u, out);
        for (o, &r) in out.iter_mut().zip(&self.rx).skip(self.n[0]) {
            *o = *o * V::splat(r);
        }
        V::apply(&self.first, &u[..self.n[0]], &mut out[..self.n[0]]);
    }
    /// The two points that domains share take one value, that of the side the rays come from: the outer domain's where they move
    /// inward, the inner one's where they move outward (up). Where they stand still the two have one time derivative.
    fn join<V: Copy>(&self, up: &[bool], u: &mut [V]) {
        for d in 1..self.n.len() {
            let i = self.lo[d];
            if up[d] {
                u[i] = u[i - 1];
            } else {
                u[i - 1] = u[i];
            }
        }
    }

    /// the time derivative of the field u; leaves in w what the perturbations need
    fn field(&self, u: &[S], out: &mut [S], source: S, w: &mut Base<S>) {
        let t = self.t;
        let Base { a, m, p, g, gm, gp, v, f, dh, b, r1, up } = w;
        let two = S::of(dd(2.0));
        self.mean(u, m);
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
        *r1 = gm[t - 1].recip();
        for i in 0..t {
            v[i] = self.x[i] - gm[i] * *r1;
            f[i] = self.x[i] * gp[i] * p[i] * *r1;
        }
        self.deriv(u, dh);
        for i in 0..t {
            out[i] = -(v[i] * dh[i]) + source * f[i];
        }
        for d in 1..self.n.len() {
            up[d] = v[self.lo[d] - 1].positive();
        }
        self.join(up, out);
    }

    /// the time derivative of perturbations of the field whose quantities are in w
    fn tangent<V: Num<One = S>>(&self, col: &[V], out: &mut [V], source: S, w: &Base<S>, z: &mut Work<V>) {
        let t = self.t;
        let Work { a, m, q, b, dg, dm, dp } = z;
        let s = V::splat;
        let (r1, four) = (s(w.r1), s(S::of(dd(4.0))));
        self.mean(col, m);
        self.deriv(m, q);
        for i in 0..t {
            a[i] = s(self.x[i] * w.p[i]) * q[i];
        }
        self.integ(a, b);
        for i in 0..t {
            dg[i] = four * s(w.g[i]) * b[i];
        }
        self.mean(dg, dm);
        self.deriv(dm, dp);
        let dm1 = dm[t - 1];
        self.deriv(col, b);
        for i in 0..t {
            let dv = (s(w.gm[i]) * dm1 * r1 - dm[i]) * r1;
            let df = s(self.x[i]) * (dp[i] * s(w.p[i]) + s(w.gp[i]) * q[i]) * r1 - s(w.f[i]) * dm1 * r1;
            out[i] = -(s(w.v[i]) * b[i]) - dv * s(w.dh[i]) + s(source) * df;
        }
        self.join(&w.up, out);
    }

    /// RK4 of the field u and of the perturbations in c (t values each group). The perturbation in column `clock` (from 1; 0 for none)
    /// starts at zero and receives the derivative of these steps with respect to the time they cover.
    fn evolve<V: Num<One = S>>(&self, u: &mut [S], c: &mut [V], h: S, steps: usize, source: S, clock: usize) {
        let t = self.t;
        let (mut w, mut z) = (Base::new(t), Work::new(t));
        let half = h * S::of(dd(0.5));
        let weight = [h * S::of(dd(6.0).recip()), h * S::of(dd(3.0).recip()), h * S::of(dd(3.0).recip()), h * S::of(dd(6.0).recip())];
        let reach = [half, half, h];
        // d(step)/d(time) is 1/steps; the stages move by 1/2, 1/2, 1 of it and the sum weighs 1/6, 1/3, 1/3, 1/6
        let each = S::of(dd(steps as f64).recip());
        let (b, d) = (S::of(dd(6.0).recip()), S::of(dd(3.0).recip()));
        let (lean, take) = ([S::of(dd(0.5)) * each, S::of(dd(0.5)) * each, each], [b * each, d * each, d * each, b * each]);
        let lane = |x: S| {
            let mut v = V::splat(S::ZERO);
            v.set((clock.max(1) - 1) % V::WIDTH, x);
            v
        };
        let at = (clock.max(1) - 1) / V::WIDTH * t;
        let (mut y, mut k, mut sum) = (u.to_vec(), u.to_vec(), u.to_vec());
        let (mut yc, mut kc, mut sumc) = (c.to_vec(), c.to_vec(), c.to_vec());
        for _ in 0..steps {
            y.copy_from_slice(u);
            yc.copy_from_slice(c);
            sum.copy_from_slice(u);
            sumc.copy_from_slice(c);
            for stage in 0..4 {
                self.field(&y, &mut k, source, &mut w);
                for (col, o) in yc.chunks_exact(t).zip(kc.chunks_exact_mut(t)) {
                    self.tangent(col, o, source, &w, &mut z);
                }
                for i in 0..t {
                    sum[i] = sum[i] + weight[stage] * k[i];
                }
                for i in 0..c.len() {
                    sumc[i] = sumc[i] + V::splat(weight[stage]) * kc[i];
                }
                if clock > 0 {
                    for i in 0..t {
                        sumc[at + i] = sumc[at + i] + lane(take[stage] * k[i]);
                    }
                }
                if stage < 3 {
                    for i in 0..t {
                        y[i] = u[i] + reach[stage] * k[i];
                    }
                    for i in 0..c.len() {
                        yc[i] = c[i] + V::splat(reach[stage]) * kc[i];
                    }
                    if clock > 0 {
                        for i in 0..t {
                            yc[at + i] = yc[at + i] + lane(lean[stage] * k[i]);
                        }
                    }
                }
            }
            u.copy_from_slice(&sum);
            c.copy_from_slice(&sumc);
            self.join(&w.up, u);
            for col in c.chunks_exact_mut(t) {
                self.join(&w.up, col);
            }
        }
    }
}

struct Base<S> {
    a: Vec<S>,
    m: Vec<S>,
    p: Vec<S>,
    g: Vec<S>,
    gm: Vec<S>,
    gp: Vec<S>,
    v: Vec<S>,
    f: Vec<S>,
    dh: Vec<S>,
    b: Vec<S>,
    r1: S,
    /// for each domain, whether the rays enter it from the one inside
    up: Vec<bool>,
}

impl<S: Field> Base<S> {
    fn new(t: usize) -> Self {
        let z = || vec![S::ZERO; t];
        Base { a: z(), m: z(), p: z(), g: z(), gm: z(), gp: z(), v: z(), f: z(), dh: z(), b: z(), r1: S::ZERO, up: vec![false; t] }
    }
}

struct Work<V> {
    a: Vec<V>,
    m: Vec<V>,
    q: Vec<V>,
    b: Vec<V>,
    dg: Vec<V>,
    dm: Vec<V>,
    dp: Vec<V>,
}

impl<V: Num> Work<V> {
    fn new(t: usize) -> Self {
        let z = || vec![V::splat(V::One::ZERO); t];
        Work { a: z(), m: z(), q: z(), b: z(), dg: z(), dm: z(), dp: z() }
    }
}

/// columns 1.. of u (c columns of t values) in lanes, the last group filled up with zeros
unsafe fn pack<V: Num>(u: *const V::One, c: usize, t: usize) -> Vec<V> {
    let groups = (c - 1).div_ceil(V::WIDTH);
    let mut out = vec![V::splat(V::One::ZERO); groups * t];
    for col in 1..c {
        let (g, lane) = ((col - 1) / V::WIDTH, (col - 1) % V::WIDTH);
        for i in 0..t {
            out[g * t + i].set(lane, *u.add(col * t + i));
        }
    }
    out
}

unsafe fn unpack<V: Num>(field: &[V::One], lanes: &[V], u: *mut V::One, c: usize) {
    let t = field.len();
    std::slice::from_raw_parts_mut(u, t).copy_from_slice(field);
    for col in 1..c {
        let (g, lane) = ((col - 1) / V::WIDTH, (col - 1) % V::WIDTH);
        for i in 0..t {
            *u.add(col * t + i) = lanes[g * t + i].get(lane);
        }
    }
}

/// x, rx: t values; der, int: the matrices of all domains one after another; first: n[0]^2
unsafe fn grid<N: Field>(k: usize, n: *const u32, x: *const Dd, rx: *const Dd, der: *const Dd, int: *const Dd, first: *const Dd) -> Grid<N> {
    let n: Vec<usize> = std::slice::from_raw_parts(n, k).iter().map(|&v| v as usize).collect();
    let mut lo = vec![0; k];
    for d in 1..k {
        lo[d] = lo[d - 1] + n[d - 1];
    }
    let t = lo[k - 1] + n[k - 1];
    let slice = |p: *const Dd, len: usize| std::slice::from_raw_parts(p, len);
    let take = |p: *const Dd, len: usize| -> Vec<N> { slice(p, len).iter().map(|&v| N::of(v)).collect() };
    let mat = |p: *const Dd, m: usize| {
        let row = slice(p, m * m);
        Mat { row: take(p, m * m), hi: (0..m * m).map(|a| row[a % m * m + a / m].h).collect(), lo: (0..m * m).map(|a| row[a % m * m + a / m].l).collect() }
    };
    let mats = |p: *const Dd| -> Vec<Mat<N>> {
        let mut at = 0;
        n.iter()
            .map(|&m| {
                let out = mat(p.add(at), m);
                at += m * m;
                out
            })
            .collect()
    };
    let (der, int, first) = (mats(der), mats(int), mat(first, n[0]));
    Grid { x: take(x, t), rx: take(rx, t), der, int, first, lo, n, t }
}

macro_rules! export {
    ($evolve:ident, $rhs:ident, $one:ty, $lanes:ty) => {
        /// # Safety
        /// The pointers describe the grid as `grid` reads it; u holds c columns of t values, the field and then perturbations, and is
        /// replaced by its value a time time later.
        #[no_mangle]
        pub unsafe extern "C" fn $evolve(
            k: usize, n: *const u32, x: *const Dd, rx: *const Dd, der: *const Dd, int: *const Dd, first: *const Dd,
            u: *mut $one, c: usize, time: *const Dd, steps: usize, source: *const Dd, clock: usize,
        ) {
            let g: Grid<$one> = grid(k, n, x, rx, der, int, first);
            let mut field = std::slice::from_raw_parts(u, g.t).to_vec();
            let mut lanes: Vec<$lanes> = pack(u, c, g.t);
            let h = <$one as Field>::of(*time * dd(steps as f64).recip());
            g.evolve(&mut field, &mut lanes, h, steps, <$one as Field>::of(*source), clock);
            unpack(&field, &lanes, u, c);
        }

        /// # Safety
        /// As for the evolution; out receives the time derivative of u.
        #[no_mangle]
        pub unsafe extern "C" fn $rhs(
            k: usize, n: *const u32, x: *const Dd, rx: *const Dd, der: *const Dd, int: *const Dd, first: *const Dd,
            u: *const $one, c: usize, out: *mut $one, source: *const Dd,
        ) {
            let g: Grid<$one> = grid(k, n, x, rx, der, int, first);
            let field = std::slice::from_raw_parts(u, g.t);
            let lanes: Vec<$lanes> = pack(u, c, g.t);
            let (mut df, mut dl) = (field.to_vec(), lanes.clone());
            let (mut w, mut z) = (Base::new(g.t), Work::new(g.t));
            let source = <$one as Field>::of(*source);
            g.field(field, &mut df, source, &mut w);
            for (col, o) in lanes.chunks_exact(g.t).zip(dl.chunks_exact_mut(g.t)) {
                g.tangent(col, o, source, &w, &mut z);
            }
            unpack(&df, &dl, out, c);
        }
    };
}

export!(referee_evolve_f64, referee_rhs_f64, f64, F4);
export!(referee_evolve_dd, referee_rhs_dd, Dd, Dd<F4>);

/// # Safety
/// a, b, out hold len values each; out receives exp(a) (kind 0), a * b (1), a + b (2) or 1/a (3), for tests.
#[no_mangle]
pub unsafe extern "C" fn referee_op(kind: u32, len: usize, a: *const Dd, b: *const Dd, out: *mut Dd) {
    for i in 0..len {
        let (x, y) = (*a.add(i), *b.add(i));
        *out.add(i) = match kind {
            0 => Field::exp(x),
            1 => x * y,
            2 => x + y,
            _ => Field::recip(x),
        };
    }
}
