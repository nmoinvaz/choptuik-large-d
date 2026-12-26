//! The Reiterer-Trubowitz (RT) equations of the critical solution (arXiv:1203.3766; in D dimensions Ecker, Ecker and
//! Grumiller, arXiv:2611.07007, Eq. (5)) as a system in xi for the shooting engine `multishoot`.
//!
//! RT's unknowns are mu and omega_1, omega_i^+- (i = 2, 3, 4) on 0 <= xi <= 1, 2 pi periodic in t (omega_4
//! antiperiodic). The centre is xi = 0 and the light cone of the singularity xi = 1. With s_i = omega_i^+ + omega_i^-,
//! d_i = omega_i^+ - omega_i^-, L f = f + f_t / mu, n3 = D - 3 and n2 = D - 2, the equations Omega_i^+- (i = 2, 3, 4)
//! and the part of Omega_1^+- without a t-derivative are
//!
//!   xi (1 - xi^2) s_i' = xi^2 L s_i + xi L d_i - T_i,        d_i' = (xi s_i)' + (s_i)_t / mu,
//!   xi w' = -n2 w - xi R_1 / (8 mu),                         w = omega_1,
//!   T_2 = 2 n3 w + 2 s_2 + xi R_2 / (2 mu),                  R_2 = n3 (w^2 - 2 w s_2) - s_2^2 + n2 d_2^2,
//!   T_3 = -n3 n2 w + n2 xi R_3 / (2 mu),                     R_3 = n3 (s_2 w - w^2 / 2 - d_2^2 / 2) - (s_4^2 - d_4^2) / 2,
//!   T_4 = n2 s_4 - n2 xi R_4 / (2 mu),                       R_4 = s_4 s_2 - d_4 d_2,
//!   R_1 = 2 n3 (w^2 + d_2^2) - 4 n2 w s_2 + 4 (s_3 w + d_3 d_2) - 2 (s_4^2 + d_4^2).
//!
//! `solver/rt/rt_shoot_eqs_check.py` derives them from Omega_i. The divisor xi (1 - xi^2) vanishes at the two ends
//! only, whatever the solution: the lines of constant t never leave the light cone.
//!
//! The rest of Omega_1^+- is the constraint C = w_t + mu xi w' + mu w + (R_c)/8 (`constraint`), which the solution
//! satisfies and the system does not impose.
//!
//! Centre (xi = 0): w and s_i are odd in xi and d_i even; the free data are d_i(t, 0), and every order follows
//! pointwise. Light cone (xi = 1, y = 1 - xi): omega_i^- are regular there and omega_i^+ regular-singular, one periodic
//! solve per order each; the free data are omega_2^+ and omega_i^-, and w follows from the order-0 equation of
//! omega_2^+, a quadratic whose root has (w - s_2) / 2 + mu > 0 (the factor mu + Q of the area radius).
//!
//! With `wvar` the field slot W holds W = eps w, the parameter is eps (n3 = eps^2, n2 = 1 + eps^2) and the equations are the
//! same ones with n3 w -> eps W, n3 w^2 -> W^2, n3 n2 w -> eps n2 W and R_1 -> eps R_1, none of which has a pole at
//! eps = 0 (solver/rt/rt_shoot_weqs_check.py). The light cone's quadratic is W^2 + 2 eps h W + c = 0.
//!
//! t = 2 theta on multishoot's half grid theta_j = pi j / M: the periodic fields are its even ones, omega_4 odd.
use multishoot::multidouble::dual::Param;
use multishoot::multidouble::od::OD;
use multishoot::periodic::{dmat_c, DMatC, Parity};
use multishoot::lane::Lane;
use multishoot::series::{series_lus, series_lus_f64, PeriodicLu};
use multishoot::multidouble::field::{cs_into, cs_sq, cs_sq_into};
use multishoot::{cs, horner, Equations, Fl, LaneConst, Rate, State, Work, DD};
use std::ops::{Add, Div, Mul, Neg, Sub};

pub const W: usize = 0;
pub const S2: usize = 1;
pub const D2: usize = 2;
pub const S3: usize = 3;
pub const D3: usize = 4;
pub const S4: usize = 5;
pub const D4: usize = 6;
pub const NF: usize = 7;

/// Deliberate errors, the controls of the checks
pub const MUT_NONE: u8 = 0;
/// the coefficient n3 n2 of T_3 scaled by 1 + 1e-3
pub const MUT_COEF: u8 = 1;
/// the light cone's omega_2^+ solves without the coupling to w and omega_2^-
pub const MUT_CONE: u8 = 2;
/// in W and eps: the W^2 terms dropped from the quadratic sources
pub const MUT_WSRC: u8 = 3;
/// in W and eps: eps with the wrong sign in the term 2 eps W of T_2
pub const MUT_EPS: u8 = 4;

pub struct Rt<const B: usize> {
    /// the spacetime dimension D
    pub dim: DD,
    /// d/dtheta on the even and the odd half grid
    pub de: DMatC<B>,
    pub od: DMatC<B>,
    /// orders of the series at the centre and at the light cone, and the end nodes they reach
    pub kc: usize,
    pub ks: usize,
    pub first: f64,
    pub last: f64,
    /// whether the light cone's solves have double-double factors, not refined f64 ones
    pub dd_factors: bool,
    pub mutate: u8,
    /// whether the field W holds eps w and `dim` is eps, not D
    pub wvar: bool,
    /// with W and eps < 0: the light cone's root with the sign of eps, which keeps w = W / eps the same root of its quadratic, so
    /// that (eps, W) -> (-eps, -W) maps solutions to solutions; without it the root is the smooth one, W = -eps h + sqrt(...)
    pub sgn_root: bool,
}

/// A constant made of D: `p` the lanes' parameter arithmetic, which carries a jet's derivatives in D but is only
/// double-double on every other lane, and `v` in octo-double. At large D a constant off by 1e-32 moves the centre by that over
/// the smallest singular value, 1e-41 at D = 40 (notes/RT_LARGE_D.md).
#[derive(Clone, Copy)]
pub struct K<P> {
    p: P,
    v: OD,
}

impl<P: Param> K<P> {
    fn var(d: DD) -> Self {
        K { p: P::var(d), v: OD::from_dd(d) }
    }
    fn from_f64(x: f64) -> Self {
        K { p: P::from_f64(x), v: OD::from_f64(x) }
    }
    fn one() -> Self {
        K { p: P::one(), v: OD::ONE }
    }
    fn mul_f(self, s: f64) -> Self {
        K { p: self.p.mul_f(s), v: self.v.mul_f(s) }
    }
}

macro_rules! by_parts {
    ($($t:ident $f:ident),*) => {$(
        impl<P: Param> $t for K<P> {
            type Output = Self;
            fn $f(self, o: Self) -> Self {
                K { p: self.p.$f(o.p), v: self.v.$f(o.v) }
            }
        }
    )*};
}
by_parts!(Add add, Sub sub, Mul mul, Div div);

impl<P: Param> Neg for K<P> {
    type Output = Self;
    fn neg(self) -> Self {
        K { p: -self.p, v: -self.v }
    }
}

trait MulK<P> {
    /// times a constant of D, in the lane's own precision
    fn mulk(self, k: K<P>) -> Self;
}

impl<T: Lane, const B: usize> MulK<T::P> for Fl<T, B> {
    #[inline(always)]
    fn mulk(self, k: K<T::P>) -> Self {
        if T::NJ == 0 && LaneConst::parts::<T>() > 2 {
            LaneConst::new(k.v).mul(self)
        } else {
            self.mulp(k.p)
        }
    }
}

/// The coefficients of the quadratic terms: R_1 = 2 [g a + 2 (wv + k23 d23) - g (uu + vv)], a = kw we + kd dd,
/// R_2 = kw we - ss + n2 dd, R_3 = -(a + uu - vv) / 2 (w and D: g = k23 = 1, kw = kd = n3; W and eps: g = k23 = eps,
/// kw = 1, kd = eps^2, and R_1 is eps R_1)
#[derive(Clone, Copy)]
pub struct Q<P> {
    g: K<P>,
    kw: K<P>,
    kd: K<P>,
    k23: K<P>,
    n2: K<P>,
    wvar: bool,
}

/// The parameter's constants: k3 multiplies w in the linear terms (n3, or eps with W), kt2 the same in T_2, n2, c3 the
/// coefficient of w in T_3 (n3 n2, or eps n2) and ke the factor of s_2 in e (None: 2 s_2 in e = w - 2 s_2)
pub struct Dm<P> {
    pub k3: K<P>,
    pub kt2: K<P>,
    pub n2: K<P>,
    pub c3: K<P>,
    pub q: Q<P>,
    pub ke: Option<K<P>>,
}

/// The factors of the light cone's periodic solves, orders 0..=ks, for omega_2^+, omega_3^+ and omega_4^+
#[derive(Default)]
pub struct Prep {
    pub l2: Vec<PeriodicLu>,
    pub l3: Vec<PeriodicLu>,
    pub l4: Vec<PeriodicLu>,
    pub rate: Rate2,
}

pub struct Rate2(pub Rate);

impl Default for Rate2 {
    fn default() -> Self {
        Rate2(Rate::ZERO)
    }
}

/// the power of two at or above x: the scale of a series summed at x
pub fn scale(x: f64) -> f64 {
    2f64.powi(x.log2().ceil() as i32)
}

fn od_half() -> DD {
    DD::from_f64(0.5)
}

/// The quadratic terms' sums at one order, with e = w - 2 s_2 and v = s_3 - s_2: w e, s_2^2, d_2^2, s_4^2, d_4^2,
/// w v + d_2 d_3 and s_4 s_2 - d_4 d_2
type Sums<T, const B: usize> = [Fl<T, B>; 8];

/// (R_1, R_2, R_3, R_4) from their sums, the sums being w e, s_2^2, d_2^2, s_4^2, d_4^2, w v, d_2 d_3 and R_4
#[inline(always)]
fn quads<T: Lane, const B: usize>(s: &Sums<T, B>, q: &Q<T::P>) -> [Fl<T, B>; 4] {
    let [we, ss, dd, uu, vv, wv, d23, r4] = *s;
    if q.wvar {
        let a = we + dd.mulk(q.kd);
        let cross = wv + d23.mulk(q.k23);
        let r1 = (a.mulk(q.g) + cross.mul_pwr2(2.0) - (uu + vv).mulk(q.g)).mul_pwr2(2.0);
        let r2 = we - ss + dd.mulk(q.n2);
        let r3 = -(a + (uu - vv)).mul_pwr2(0.5);
        return [r1, r2, r3, r4];
    }
    let a = (we + dd).mulk(q.kw);
    let r1 = (a + (wv + d23).mul_pwr2(2.0) - (uu + vv)).mul_pwr2(2.0);
    let r2 = we.mulk(q.kw) - ss + dd.mulk(q.n2);
    let r3 = -(a + (uu - vv)).mul_pwr2(0.5);
    [r1, r2, r3, r4]
}

/// e and v at one order: e = w - 2 s_2, or W - 2 eps s_2 (with W^2's source dropped by the mutation, e = - 2 eps s_2)
#[inline(always)]
fn combined<T: Lane, const B: usize>(w: &Fl<T, B>, s2: &Fl<T, B>, s3: &Fl<T, B>, ke: Option<K<T::P>>, drop_w: bool) -> [Fl<T, B>; 2] {
    let e = match ke {
        None => *w - s2.mul_pwr2(2.0),
        Some(k) => (if drop_w { Fl::<T, B>::zero() } else { *w }) - s2.mulk(k).mul_pwr2(2.0),
    };
    [e, *s3 - *s2]
}

/// the sums of the odd fields w, e, v, s_2, s_4 at order k of their product
#[inline(always)]
fn odd_sums<T: Lane, const B: usize>(f: [&[Fl<T, B>]; 5], k: usize) -> [Fl<T, B>; 5] {
    let [w, e, v, s2, s4] = f;
    [cs(w, e, k), cs_sq(s2, k), cs_sq(s4, k), cs(w, v, k), cs(s4, s2, k)]
}

/// the sums of the even fields d_2, d_3, d_4 at order k of their product
#[inline(always)]
fn even_sums<T: Lane, const B: usize>(f: [&[Fl<T, B>]; 3], k: usize) -> [Fl<T, B>; 4] {
    let [d2, d3, d4] = f;
    [cs_sq(d2, k), cs_sq(d4, k), cs(d2, d3, k), cs(d4, d2, k)]
}

#[inline(always)]
fn join<T: Lane, const B: usize>(o: [Fl<T, B>; 5], e: [Fl<T, B>; 4]) -> Sums<T, B> {
    [o[0], o[1], e[0], o[2], e[1], o[3], e[2], o[4] - e[3]]
}

/// the sums at order k from the series of the fields and of e and v (entries NF and NF + 1)
#[inline(always)]
fn sums<T: Lane, const B: usize>(f: &[&[Fl<T, B>]; NF + 2], k: usize) -> Sums<T, B> {
    let [w, s2, d2, _, d3, s4, d4, e, v] = *f;
    join(odd_sums([w, e, v, s2, s4], k), even_sums([d2, d3, d4], k))
}

/// the terms of the sums' order k with the fields' orders 0 and k, from those orders alone
#[inline(always)]
fn end_sums<T: Lane, const B: usize>(f: &[Vec<Fl<T, B>>; NF + 2], k: usize) -> Sums<T, B> {
    let sq = |a: usize| if k == 0 { f[a][0] * f[a][0] } else { (f[a][0] * f[a][k]).mul_pwr2(2.0) };
    let pr = |a: usize, b: usize| if k == 0 { f[a][0] * f[b][0] } else { f[a][0] * f[b][k] + f[a][k] * f[b][0] };
    let (e, v) = (NF, NF + 1);
    join([pr(W, e), sq(S2), sq(S4), pr(W, v), pr(S4, S2)], [sq(D2), sq(D4), pr(D2, D3), pr(D4, D2)])
}

/// a field's lane vector b, as a field of one
#[inline(always)]
fn at<T: Lane, const B: usize>(f: &Fl<T, B>, b: usize) -> Fl<T, 1> {
    Fl([f.0[b]])
}

impl<const B: usize> Rt<B> {
    pub fn new(dim: DD, kc: usize, ks: usize, first: f64, last: f64) -> Self {
        let (mut de, mut od) = (dmat_c::<B>(Parity::Even), dmat_c::<B>(Parity::Odd));
        // the f64 lanes' products by halves
        let _ = (de.d.use_halves(), od.d.use_halves());
        Rt { dim, de, od, kc, ks, first, last, dd_factors: false, mutate: MUT_NONE, wvar: false, sgn_root: false }
    }

    pub fn dims<T: Lane>(&self) -> Dm<T::P> {
        let d = K::var(self.dim);
        let (one, two) = (K::one(), K::from_f64(2.0));
        if self.wvar {
            // d is eps
            let e2 = d * d;
            let n2 = one + e2;
            let kt2 = if self.mutate == MUT_EPS { -d } else { d };
            let c3 = if self.mutate == MUT_COEF { (d * n2).mul_f(1.0 + 1e-3) } else { d * n2 };
            let q = Q { g: d, kw: one, kd: e2, k23: d, n2, wvar: true };
            return Dm { k3: d, kt2, n2, c3, q, ke: Some(d) };
        }
        let n2 = d - two;
        let n3 = d - K::from_f64(3.0);
        let c3 = if self.mutate == MUT_COEF { (n3 * n2).mul_f(1.0 + 1e-3) } else { n3 * n2 };
        let q = Q { g: one, kw: n3, kd: n3, k23: one, n2, wvar: false };
        Dm { k3: n3, kt2: n3, n2, c3, q, ke: None }
    }

    fn comb<T: Lane>(&self, dm: &Dm<T::P>, w: &Fl<T, B>, s2: &Fl<T, B>, s3: &Fl<T, B>) -> [Fl<T, B>; 2] {
        combined(w, s2, s3, dm.ke, self.mutate == MUT_WSRC)
    }

    /// d/dt of a field, omega_4's parts by the odd matrix
    #[inline(always)]
    pub fn dt<T: Lane>(&self, f: &Fl<T, B>, odd: bool, rate: &Rate) -> Fl<T, B> {
        let g = if odd { self.od.apply(f) } else { self.de.apply(f) };
        rate.shift(f, g.mul_pwr2(0.5))
    }

    /// Orders 0..=kc in xi / scale(first) of the seven fields about the centre from d_i(t, 0)
    pub fn centre<T: Lane>(&self, data: &[Fl<T, B>], mu: T, rate: &Rate) -> [Vec<Fl<T, B>>; NF] {
        let dm = self.dims::<T>();
        let (n2, c3) = (dm.n2, dm.c3);
        let sig = scale(self.first);
        let one = Fl::<T, B>::splat(DD::ONE);
        let imu = (one / one.mul_t(mu)).0[0];
        let z = Fl::<T, B>::zero();
        // entry q is order 2q + 1 of w, s_i, e and v, order 2q of d_i
        let mut h: [Vec<Fl<T, B>>; NF + 2] = std::array::from_fn(|_| Vec::with_capacity(self.kc / 2 + 1));
        h[D2].push(data[0]);
        h[D3].push(data[1]);
        h[D4].push(data[2]);
        for n in 1..=self.kc {
            let q = (n - 1) / 2;
            if n % 2 == 1 {
                let nn = LaneConst::from_f64(n as f64);
                let [r1, r2, r3, r4] = {
                    let [w, s2, d2, _, d3, s4, d4, e, v] = &h;
                    let o = if q > 0 { odd_sums([w, e, v, s2, s4], q - 1) } else { [z; 5] };
                    quads(&join(o, even_sums([d2, d3, d4], q)), &dm.q)
                };
                let lift = |g: &Fl<T, B>, odd: bool| nn.mul(*g) + self.dt(g, odd, rate).mul_t(imu);
                let pn = K::one() / (K::from_f64(n as f64) + n2);
                let w = -(r1.mul_t(imu).mulk(pn)).mul_pwr2(sig * 0.125);
                let s2 = LaneConst::recip(n as u64 + 2)
                    .mul((lift(&h[D2][q], false) - r2.mul_t(imu).mul_pwr2(0.5)).mul_pwr2(sig) - w.mulk(dm.kt2).mul_pwr2(2.0));
                let s3 = LaneConst::recip(n as u64)
                    .mul((lift(&h[D3][q], false) - r3.mul_t(imu).mulk(n2).mul_pwr2(0.5)).mul_pwr2(sig) + w.mulk(c3));
                let s4 = (lift(&h[D4][q], true) + r4.mul_t(imu).mulk(n2).mul_pwr2(0.5)).mul_pwr2(sig).mulk(pn);
                let [e, v] = self.comb::<T>(&dm, &w, &s2, &s3);
                for (i, x) in [(W, w), (S2, s2), (S3, s3), (S4, s4), (NF, e), (NF + 1, v)] {
                    h[i].push(x);
                }
            } else {
                for (s, d, odd) in [(S2, D2, false), (S3, D3, false), (S4, D4, true)] {
                    let g = h[s][q];
                    h[d].push((g + LaneConst::recip(n as u64).mul(self.dt(&g, odd, rate).mul_t(imu))).mul_pwr2(sig));
                }
            }
        }
        std::array::from_fn(|i| {
            let odd = matches!(i, W | S2 | S3 | S4) as usize;
            (0..=self.kc).map(|n| if n % 2 == odd { h[i][n / 2] } else { z }).collect()
        })
    }

    /// omega_1 at the light cone from omega_2^+ = p and omega_2^- = m there
    pub fn cone_w<T: Lane>(&self, p: &Fl<T, B>, m: &Fl<T, B>, mu: T, rate: &Rate) -> Fl<T, B> {
        let dm = self.dims::<T>();
        let mf = Fl::<T, B>::splat(DD::ONE).mul_t(mu);
        let (s, d) = (*p + *m, *p - *m);
        let h = mf.mul_pwr2(2.0) - s;
        let c = (mf * *m - self.dt(p, false, rate)).mul_pwr2(4.0) + (d * d).mulk(dm.n2) - s * s;
        if self.wvar {
            // W^2 + 2 eps h W + c = 0, the root of w = W / eps with (w + h)^2 = h^2 - c / n3
            let r = ((h * h).mulk(dm.k3 * dm.k3) - c).sqrt();
            let r = if self.sgn_root && self.dim.hi < 0.0 { -r } else { r };
            return r - h.mulk(dm.k3);
        }
        (h * h - c.mulk(K::one() / dm.k3)).sqrt() - h
    }

    /// The zeroth-order parts of the solves' diagonals: order k's are kappa + k mu
    fn cone_kappas<T: Lane>(&self, p2: &Fl<T, B>, m2: &Fl<T, B>, w: &Fl<T, B>, mu: T) -> [Fl<T, B>; 3] {
        let dm = self.dims::<T>();
        let (n2, k3) = (dm.n2, dm.k3);
        let n1 = n2 + K::one();
        let mf = Fl::<T, B>::splat(DD::ONE).mul_t(mu);
        // (p2 - w) n3, with W: p2 eps^2 - eps W
        let pw = if self.wvar { p2.mulk(k3 * k3) - w.mulk(k3) } else { (*p2 - *w).mulk(k3) };
        let k2 = if self.mutate == MUT_CONE { Fl::zero() } else { (m2.mulk(n1) - pw).mul_pwr2(0.5) };
        let k4 = mf - (mf - *m2).mulk(n2).mul_pwr2(0.5);
        [k2, mf, k4]
    }

    /// Orders 0..=ks in (1 - xi) / scale(1 - last) of the seven fields about the light cone from
    /// (omega_2^+, omega_2^-, omega_3^-, omega_4^-) there
    pub fn cone<T: Lane>(&self, data: &[Fl<T, B>], mu: T, prep: &Prep) -> [Vec<Fl<T, B>>; NF] {
        let rate = &prep.rate.0;
        let dm = self.dims::<T>();
        let (n2, c3) = (dm.n2, dm.c3);
        let ks = self.ks;
        let sig = scale(1.0 - self.last);
        let one = Fl::<T, B>::splat(DD::ONE);
        let imu = (one / one.mul_t(mu)).0[0];
        let half = T::splat(od_half());
        let z = Fl::<T, B>::zero();
        // the fields, e and v
        let mut f: [Vec<Fl<T, B>>; NF + 2] = std::array::from_fn(|_| vec![z; ks + 1]);
        // omega_i^+ and omega_i^-, i = 2, 3, 4
        let mut p: [Vec<Fl<T, B>>; 3] = std::array::from_fn(|_| vec![z; ks + 1]);
        let mut m: [Vec<Fl<T, B>>; 3] = std::array::from_fn(|_| vec![z; ks + 1]);
        p[0][0] = data[0];
        m[0][0] = data[1];
        m[1][0] = data[2];
        m[2][0] = data[3];
        f[W][0] = self.cone_w(&data[0], &data[1], mu, rate);
        let kap = self.cone_kappas(&data[0], &data[1], &f[W][0], mu);
        let mut g = [z; 3];
        let mut h = [z; 3];
        let mut last = [z; 4];
        for k in 0..=ks {
            let kmu = mu.mulf(k as f64);
            // the quadratic terms of order k - 1, times the scale
            let prev: [Fl<T, B>; 4] = std::array::from_fn(|i| last[i].mul_pwr2(sig));
            let put = |f: &mut [Vec<Fl<T, B>>; NF + 2], p: &[Vec<Fl<T, B>>; 3], i: usize| {
                f[1 + 2 * i][k] = p[i][k] + m[i][k];
                f[2 + 2 * i][k] = p[i][k] - m[i][k];
                let [e, v] = self.comb::<T>(&dm, &f[W][k], &f[S2][k], &f[S3][k]);
                f[NF][k] = e;
                f[NF + 1][k] = v;
            };
            for i in 0..3 {
                put(&mut f, &p, i);
            }
            // the sums of order k, the unknown omega_i^+ of order k entered as they are solved for
            let inner = if k < 2 {
                [z; 8]
            } else {
                let v: [&[Fl<T, B>]; NF + 2] = std::array::from_fn(|i| &f[i][1..k]);
                sums(&v, k - 2)
            };
            let now = |f: &[Vec<Fl<T, B>>; NF + 2]| {
                let ends = end_sums(f, k);
                let s: Sums<T, B> = std::array::from_fn(|i| inner[i] + ends[i]);
                quads(&s, &dm.q)
            };
            let mut r = now(&f);
            // the source S_i of order k
            let src = |f: &[Vec<Fl<T, B>>; NF + 2], r: &[Fl<T, B>; 4], i: usize| -> Fl<T, B> {
                let r = r[i + 1] - prev[i + 1];
                match i {
                    0 => (f[W][k].mulk(dm.kt2) + f[S2][k]).mul_t(mu) + r.mul_pwr2(0.25),
                    1 => (-(f[W][k].mulk(c3).mul_t(mu)) + r.mulk(n2).mul_pwr2(0.5)).mul_pwr2(0.5),
                    _ => (f[S4][k].mul_t(mu) - r.mul_pwr2(0.5)).mulk(n2).mul_pwr2(0.5),
                }
            };
            // omega_2^+ first, then omega_4^+, then omega_3^+, whose source holds the other two
            for i in [0usize, 2, 1] {
                if i == 0 && k == 0 {
                    continue;
                }
                let rhs = g[i].mul_pwr2(sig) + src(&f, &r, i);
                let kappa = kap[i] + one.mul_t(kmu);
                let (lu, d) = match i {
                    0 => (&prep.l2[k], &self.de),
                    1 => (&prep.l3[k], &self.de),
                    _ => (&prep.l4[k], &self.od),
                };
                p[i][k] = lu.solve(d, half, &kappa, &rhs);
                put(&mut f, &p, i);
                r = now(&f);
            }
            let k1 = k as f64 + 1.0;
            for i in 0..3 {
                g[i] = p[i][k].mul_t(mu.mulf(k1)) + self.dt(&p[i][k], i == 2, rate);
                let lm = m[i][k].mul_t(mu.mulf(k1)) + self.dt(&m[i][k], i == 2, rate);
                let hs = h[i].mul_pwr2(sig);
                let sk = src(&f, &r, i);
                if k < ks {
                    m[i][k + 1] = LaneConst::recip(k as u64 + 1).mul((lm + sk - hs).mul_t(imu)).mul_pwr2(0.5 * sig);
                }
                h[i] = hs - sk;
            }
            if k < ks {
                let kn = K::from_f64(k as f64) + n2;
                f[W][k + 1] = LaneConst::recip(k as u64 + 1)
                    .mul(f[W][k].mulk(kn) + (r[0] - prev[0]).mul_t(imu).mul_pwr2(0.125))
                    .mul_pwr2(sig);
            }
            last = r;
        }
        std::array::from_fn(|i| std::mem::take(&mut f[i]))
    }

    pub fn sum<T: Lane>(s: &[Vec<Fl<T, B>>; NF], x: DD, sig: f64) -> State<T, B> {
        let h = x.mul_pwr2(1.0 / sig);
        s.iter().map(|v| horner(v, h)).collect()
    }

    /// The constraint C at a point xi of a state: w_t + mu xi w' + mu w + (R_1^+ - R_1^-) / 8, zero on the solution
    pub fn constraint<T: Lane>(&self, x: f64, s: &State<T, B>, mu: T) -> Fl<T, B> {
        let dm = self.dims::<T>();
        let n2 = dm.n2;
        let mut v: [Vec<Fl<T, B>>; NF + 2] = std::array::from_fn(|i| s.get(i).map_or(Vec::new(), |f| vec![*f]));
        let ev = self.comb::<T>(&dm, &s[W], &s[S2], &s[S3]);
        v[NF].push(ev[0]);
        v[NF + 1].push(ev[1]);
        let r1 = quads(&end_sums(&v, 0), &dm.q)[0];
        let (w, d2, s3, d3, s4, d4) = (s[W], s[D2], s[S3], s[D3], s[S4], s[D4]);
        // mu xi w' = -mu n2 w - xi R_1 / 8
        // with W the constraint is eps C
        let odd = if self.wvar {
            (d3 * w - w * d2 + (s3 * d2 - s4 * d4).mulk(dm.k3)).mul_pwr2(0.5)
        } else {
            (d3 * w + s3 * d2 - w * d2 - s4 * d4).mul_pwr2(0.5)
        };
        let xf = LaneConst::from_f64(x);
        self.dt(&w, false, &Rate::ZERO) + (w - w.mulk(n2)).mul_t(mu) - xf.mul(r1).mul_pwr2(0.125) + odd
    }
}

impl<const B: usize> Equations<B> for Rt<B> {
    const NF: usize = NF;
    const NL: usize = 3;
    const NR: usize = 4;
    const NG: usize = 1;
    const NAUX: usize = 12;
    const REUSE_WORK: bool = true;
    type Prep = Prep;

    fn prepare(&self, zh: &[f64], zl: &[f64]) -> Prep {
        self.try_prepare(zh, zl).expect("rtshoot: the light cone's factors")
    }

    fn try_prepare(&self, zh: &[f64], zl: &[f64]) -> Result<Prep, String> {
        self.try_prepare_rate(zh, zl, Rate::ZERO)
    }

    fn try_prepare_rate(&self, zh: &[f64], zl: &[f64], rate: Rate) -> Result<Prep, String> {
        type V = multishoot::lane::DV;
        let m = 8 * B;
        let og = zh.len() - 1;
        let o = og - 4 * m;
        let mu = DD::new(zh[og], zl[og]);
        let fld = |i: usize| Fl::<V, B>::load(&zh[o + i * m..o + (i + 1) * m], &zl[o + i * m..o + (i + 1) * m]);
        let (p2, m2) = (fld(0), fld(1));
        let w = self.cone_w(&p2, &m2, V::splat(mu), &Rate::ZERO);
        let [k2, k3, k4] = self.cone_kappas(&p2, &m2, &w, V::splat(mu));
        // the orders k >= k0, the lower ones by k0's factors
        let lus = |d: &DMatC<B>, kap: &Fl<V, B>, k0: usize| {
            let kappa = |k: usize| (0..m).map(|i| kap.get(i) + mu.mul_f(k.max(k0) as f64)).collect();
            if self.dd_factors {
                series_lus(&d.d, od_half(), self.ks, kappa, rate, true)
            } else {
                series_lus_f64(&d.d, od_half(), self.ks, kappa, rate, true)
            }
        };
        Ok(Prep {
            // order 0 of omega_2^+ is data, and its operator can be singular
            l2: lus(&self.de, &k2, 1)?,
            l3: lus(&self.de, &k3, 0)?,
            l4: lus(&self.od, &k4, 0)?,
            rate: Rate2(rate),
        })
    }

    fn taylor_coeffs<T: Lane>(&self, x0: f64, g: &[T], w: &mut Work<T, B>) {
        let kt = w.kt;
        let rate = w.rate;
        let dm = self.dims::<T>();
        let (n2, c3) = (dm.n2, dm.c3);
        let one = Fl::<T, B>::splat(DD::ONE);
        let imu = (one / one.mul_t(g[0])).0[0];
        let x = OD::from_f64(x0);
        let x2 = x * x;
        let c0 = x * (OD::ONE - x2);
        let ic0 = LaneConst::new(OD::ONE / c0);
        let ix0 = LaneConst::new(OD::ONE / x);
        let c1 = LaneConst::new(OD::ONE - x2 * OD::from_f64(3.0));
        let c2 = LaneConst::new(-(x * OD::from_f64(3.0)));
        let lx = LaneConst::from_f64(x0);
        let lx2 = LaneConst::new(x2);
        let (c, aux) = (&mut w.c, &mut w.aux);
        let drop_w = self.mutate == MUT_WSRC;
        let mut s = [Fl::<T, B>::zero(); 9];
        let mut dt = [Fl::<T, B>::zero(); 6];
        for k in 0..kt {
            let kf = k as f64;
            for b in 0..B {
                let [e, v] = combined(&at(&c[W][k], b), &at(&c[S2][k], b), &at(&c[S3][k], b), dm.ke, drop_w);
                aux[10][k].0[b] = e.0[0];
                aux[11][k].0[b] = v.0[0];
            }
            for (o, x, y) in [(0, &c[W], &aux[10]), (5, &c[W], &aux[11]), (6, &c[D2], &c[D3]), (7, &c[S4], &c[S2]), (8, &c[D4], &c[D2])] {
                cs_into(&mut s[o], x, y, k);
            }
            for (o, x) in [(1, S2), (2, D2), (3, S4), (4, D4)] {
                cs_sq_into(&mut s[o], &c[x], k);
            }
            for (i, d) in dt.iter_mut().enumerate() {
                *d = self.dt(&c[1 + i][k], i > 3, &rate);
            }
            let rk = LaneConst::recip(k as u64 + 1);
            // the rest point by point, so that no whole field is copied
            for b in 0..B {
                let q = |i: usize| at(&s[i], b);
                let r = quads(&[q(0), q(1), q(2), q(3), q(4), q(5), q(6), q(7) - q(8)], &dm.q);
                // xi R_i, order k
                let xr = |i: usize| if k > 0 { lx.mul(r[i]) + at(&aux[6 + i][k - 1], b) } else { lx.mul(r[i]) };
                let (xr1, xr2, xr3, xr4) = (xr(0), xr(1), xr(2), xr(3));
                let wk = at(&c[W][k], b);
                c[W][k + 1].0[b] = (-ix0.mul(rk.mul(wk.mulk(K::from_f64(kf) + n2) + xr1.mul_t(imu).mul_pwr2(0.125)))).0[0];
                for i in 0..3 {
                    let (si, di) = (1 + 2 * i, 2 + 2 * i);
                    let ts = at(&dt[2 * i], b).mul_t(imu);
                    let td = at(&dt[2 * i + 1], b).mul_t(imu);
                    let sk = at(&c[si][k], b);
                    let (lsk, ldk) = (sk + ts, at(&c[di][k], b) + td);
                    let mut rhs = lx2.mul(lsk) + lx.mul(ldk);
                    if k >= 1 {
                        rhs = rhs + lx.mul(at(&aux[2 * i][k - 1], b)).mul_pwr2(2.0) + at(&aux[2 * i + 1][k - 1], b) - c1.mul(sk.mulf(kf));
                    }
                    if k >= 2 {
                        rhs = rhs + at(&aux[2 * i][k - 2], b) - c2.mul(at(&c[si][k - 1], b).mulf(kf - 1.0));
                    }
                    if k >= 3 {
                        rhs = rhs + at(&c[si][k - 2], b).mulf(kf - 2.0);
                    }
                    let t = match i {
                        0 => (wk.mulk(dm.kt2) + sk).mul_pwr2(2.0) + xr2.mul_t(imu).mul_pwr2(0.5),
                        1 => xr3.mul_t(imu).mulk(n2).mul_pwr2(0.5) - wk.mulk(c3),
                        _ => (sk - xr4.mul_t(imu).mul_pwr2(0.5)).mulk(n2),
                    };
                    let s1 = ic0.mul(rk.mul(rhs - t));
                    c[di][k + 1].0[b] = (lx.mul(s1) + sk + rk.mul(ts)).0[0];
                    c[si][k + 1].0[b] = s1.0[0];
                    aux[2 * i][k].0[b] = lsk.0[0];
                    aux[2 * i + 1][k].0[b] = ldk.0[0];
                }
                for (i, ri) in r.iter().enumerate() {
                    aux[6 + i][k].0[b] = ri.0[0];
                }
            }
        }
    }

    fn left_state<T: Lane>(&self, x: f64, data: &[Fl<T, B>], g: &[T], prep: &Prep) -> State<T, B> {
        let s = self.centre(data, g[0], &prep.rate.0);
        Self::sum(&s, DD::from_f64(x), scale(self.first))
    }

    fn right_state<T: Lane>(&self, x: f64, data: &[Fl<T, B>], g: &[T], prep: &Prep) -> State<T, B> {
        let s = self.cone(data, g[0], prep);
        Self::sum(&s, DD::ONE - DD::from_f64(x), scale(1.0 - self.last))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use multishoot::lane::{BaseLane, QJet, DV, QV};

    /// 1 / (n + D - 2) as the centre's orders use it, times n + D - 2, less 1: in the lane's precision with `K`, and only in
    /// double-double by the parameter alone
    #[test]
    fn constants_of_d_have_the_lanes_precision() {
        type V = QV;
        let d = DD::from_f64(40.020065);
        let k = |n: f64| K::from_f64(n) + K::var(d) - K::from_f64(2.0);
        let one = Fl::<V, 1>::splat(DD::ONE);
        let off = |x: Fl<V, 1>, n: f64| {
            let exact = OD::from_f64(n) + OD::from_dd(d) - OD::from_f64(2.0);
            (OD::from_qd(x.0[0].lane(0)) * exact - OD::ONE).to_f64().abs()
        };
        let (mut worst, mut old) = (0.0f64, 0.0f64);
        for n in 1..=90 {
            let r = K::one() / k(n as f64);
            worst = worst.max(off(one.mulk(r), n as f64));
            old = old.max(off(one.mulp(r.p), n as f64));
        }
        assert!(worst < 1e-60, "{worst:e}");
        assert!(old > 1e-33, "{old:e}");
    }

    /// 1 / (D - 3) on a jet in D: the coefficient of order 1 is -1 / (D - 3)^2
    #[test]
    fn constants_of_d_keep_their_derivative() {
        type J = QJet<2>;
        let r = K::one() / (K::var(DD::from_f64(5.0)) - K::from_f64(3.0));
        let x = Fl::<J, 1>::splat(DD::ONE).mulk(r);
        assert_eq!([0, 1].map(|k| x.0[0].coef(k).lane(0).hi), [0.5, -0.25]);
    }

    /// `taylor_coeffs` in operations on whole fields, its reference
    fn whole_fields<T: Lane, const B: usize>(rt: &Rt<B>, x0: f64, g: &[T], w: &mut Work<T, B>) {
        let kt = w.kt;
        let rate = w.rate;
        let dm = rt.dims::<T>();
        let (n2, c3) = (dm.n2, dm.c3);
        let one = Fl::<T, B>::splat(DD::ONE);
        let imu = (one / one.mul_t(g[0])).0[0];
        let x = OD::from_f64(x0);
        let x2 = x * x;
        let c0 = x * (OD::ONE - x2);
        let ic0 = LaneConst::new(OD::ONE / c0);
        let ix0 = LaneConst::new(OD::ONE / x);
        let c1 = LaneConst::new(OD::ONE - x2 * OD::from_f64(3.0));
        let c2 = LaneConst::new(-(x * OD::from_f64(3.0)));
        let lx = LaneConst::from_f64(x0);
        let lx2 = LaneConst::new(x2);
        let (c, aux) = (&mut w.c, &mut w.aux);
        for k in 0..kt {
            let kf = k as f64;
            let [e, v] = rt.comb::<T>(&dm, &c[W][k], &c[S2][k], &c[S3][k]);
            aux[10][k] = e;
            aux[11][k] = v;
            let r = {
                let v: [&[Fl<T, B>]; NF + 2] = std::array::from_fn(|i| if i < NF { &c[i][..] } else { &aux[3 + i][..] });
                quads(&sums(&v, k), &dm.q)
            };
            for (i, ri) in r.iter().enumerate() {
                aux[6 + i][k] = *ri;
            }
            // xi R_i, order k
            let xr = |i: usize| if k > 0 { lx.mul(aux[6 + i][k]) + aux[6 + i][k - 1] } else { lx.mul(aux[6 + i][k]) };
            let (xr1, xr2, xr3, xr4) = (xr(0), xr(1), xr(2), xr(3));
            let rk = LaneConst::recip(k as u64 + 1);
            let wk = c[W][k];
            c[W][k + 1] = -ix0.mul(rk.mul(wk.mulk(K::from_f64(kf) + n2) + xr1.mul_t(imu).mul_pwr2(0.125)));
            for i in 0..3 {
                let (si, di) = (1 + 2 * i, 2 + 2 * i);
                let ts = rt.dt(&c[si][k], i == 2, &rate).mul_t(imu);
                let td = rt.dt(&c[di][k], i == 2, &rate).mul_t(imu);
                aux[2 * i][k] = c[si][k] + ts;
                aux[2 * i + 1][k] = c[di][k] + td;
                let (ls, ld) = (&aux[2 * i], &aux[2 * i + 1]);
                let mut rhs = lx2.mul(ls[k]) + lx.mul(ld[k]);
                if k >= 1 {
                    rhs = rhs + lx.mul(ls[k - 1]).mul_pwr2(2.0) + ld[k - 1] - c1.mul(c[si][k].mulf(kf));
                }
                if k >= 2 {
                    rhs = rhs + ls[k - 2] - c2.mul(c[si][k - 1].mulf(kf - 1.0));
                }
                if k >= 3 {
                    rhs = rhs + c[si][k - 2].mulf(kf - 2.0);
                }
                let t = match i {
                    0 => (wk.mulk(dm.kt2) + c[S2][k]).mul_pwr2(2.0) + xr2.mul_t(imu).mul_pwr2(0.5),
                    1 => xr3.mul_t(imu).mulk(n2).mul_pwr2(0.5) - wk.mulk(c3),
                    _ => (c[S4][k] - xr4.mul_t(imu).mul_pwr2(0.5)).mulk(n2),
                };
                let s1 = ic0.mul(rk.mul(rhs - t));
                c[di][k + 1] = lx.mul(s1) + c[si][k] + rk.mul(ts);
                c[si][k + 1] = s1;
            }
        }
    }

    /// the numbers of the series, and how many differ between `taylor_coeffs` and its reference, and between it and itself from a
    /// start off by 1e-15
    fn differing<T: Lane, const B: usize>() -> [usize; 3] {
        let rt = Rt::<B>::new(DD::from_f64(8.5), 24, 24, 0.05, 0.9);
        let mut seed = 7u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 52) as f64 - 1.0
        };
        let mut work: [Work<T, B>; 3] = std::array::from_fn(|_| Work::new(NF, 12, 14));
        for i in 0..NF {
            let v = Fl::<DV, B>::from_fn(|_| DD { hi: next(), lo: next() * 1e-18 });
            let mut x = Fl::<T, B>::cst(&v);
            if T::TANGENT {
                x = x + Fl::unit(i).mulf(next()) + Fl::unit(i + 2).mulf(next());
            }
            work.iter_mut().for_each(|w| w.c[i][0] = x);
        }
        let g = [T::splat(DD { hi: 0.73, lo: 1e-18 })];
        let [a, b, off] = &mut work;
        off.c[S3][0] = off.c[S3][0].adds(DD::from_f64(1e-15));
        whole_fields(&rt, 0.31, &g, a);
        rt.taylor_coeffs(0.31, &g, b);
        rt.taylor_coeffs(0.31, &g, off);
        let bits = |w: &Work<T, B>| -> Vec<u64> {
            let all = w.c.iter().chain(&w.aux).flatten();
            // SAFETY: a field is an array of f64 parts and nothing else
            all.flat_map(|x| unsafe { std::slice::from_raw_parts((x as *const Fl<T, B>).cast::<u64>(), size_of::<Fl<T, B>>() / 8) }.to_vec()).collect()
        };
        let (a, b, off) = (bits(a), bits(b), bits(off));
        assert!(a.iter().all(|&x| f64::from_bits(x).is_finite()));
        let count = |x: &[u64], y: &[u64]| x.iter().zip(y).filter(|(x, y)| x != y).count();
        [a.len(), count(&a, &b), count(&b, &off)]
    }

    #[test]
    fn taylor_coefficients_have_the_whole_fields_bits() {
        use multishoot::lane::{Dtn, Du, Fun, Jet, Qu, OV};
        for (name, [all, same, off]) in [
            ("double-double", differing::<DV, 2>()),
            ("double-double, a tangent", differing::<Du, 2>()),
            ("double-double, four float64 tangents", differing::<Dtn<4>, 2>()),
            ("float64, four tangents", differing::<Fun<4>, 2>()),
            ("float64, eight tangents", differing::<Fun<8>, 2>()),
            ("quad-double", differing::<QV, 2>()),
            ("quad-double, a tangent", differing::<Qu, 2>()),
            ("octo-double", differing::<OV, 2>()),
            ("double-double jet", differing::<Jet<3>, 2>()),
            ("quad-double jet", differing::<QJet<3>, 2>()),
        ] {
            assert_eq!(same, 0, "{name}: {same} of {all} differ");
            assert!(off > all / 50, "{name}: a start off by 1e-15 changes {off} of {all}");
        }
    }
}
