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
//! t = 2 theta on multishoot's half grid theta_j = pi j / M: the periodic fields are its even ones, omega_4 odd.
use multishoot::multidouble::dual::Param;
use multishoot::multidouble::od::OD;
use multishoot::periodic::{dmat_c, DMatC, Parity};
use multishoot::lane::Lane;
use multishoot::series::{series_lus, PeriodicLu};
use multishoot::{cs, horner, Equations, Fl, LaneConst, Rate, State, Work, DD};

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
    pub mutate: u8,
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

/// the quadratic terms' order k of (R_1, R_2, R_3, R_4) from the fields' orders 0..=k
#[inline(always)]
pub fn quads<T: Lane, const B: usize>(f: &[&[Fl<T, B>]; NF], k: usize, n3: T::P, n2: T::P) -> [Fl<T, B>; 4] {
    let [w, s2, d2, s3, d3, s4, d4] = *f;
    let ww = cs(w, w, k);
    let ws = cs(w, s2, k);
    let ss = cs(s2, s2, k);
    let dd = cs(d2, d2, k);
    let uu = cs(s4, s4, k);
    let vv = cs(d4, d4, k);
    let cross = cs(s3, w, k) + cs(d3, d2, k);
    let r1 = (ww + dd).mulp(n3).mul_pwr2(2.0) - ws.mulp(n2).mul_pwr2(4.0) + cross.mul_pwr2(4.0) - (uu + vv).mul_pwr2(2.0);
    let r2 = (ww - ws.mul_pwr2(2.0)).mulp(n3) - ss + dd.mulp(n2);
    let r3 = (ws - (ww + dd).mul_pwr2(0.5)).mulp(n3) - (uu - vv).mul_pwr2(0.5);
    let r4 = cs(s4, s2, k) - cs(d4, d2, k);
    [r1, r2, r3, r4]
}

impl<const B: usize> Rt<B> {
    pub fn new(dim: DD, kc: usize, ks: usize, first: f64, last: f64) -> Self {
        Rt { dim, de: dmat_c::<B>(Parity::Even), od: dmat_c::<B>(Parity::Odd), kc, ks, first, last, mutate: MUT_NONE }
    }

    fn dims<T: Lane>(&self) -> (T::P, T::P, T::P) {
        let d = T::P::var(self.dim);
        let n2 = d - T::P::from_f64(2.0);
        let n3 = d - T::P::from_f64(3.0);
        let c3 = if self.mutate == MUT_COEF { (n3 * n2).mul_f(1.0 + 1e-3) } else { n3 * n2 };
        (n3, n2, c3)
    }

    /// d/dt of a field, omega_4's parts by the odd matrix
    #[inline(always)]
    pub fn dt<T: Lane>(&self, f: &Fl<T, B>, odd: bool, rate: &Rate) -> Fl<T, B> {
        let g = if odd { self.od.apply(f) } else { self.de.apply(f) };
        rate.shift(f, g.mul_pwr2(0.5))
    }

    /// Orders 0..=kc in xi / scale(first) of the seven fields about the centre from d_i(t, 0)
    pub fn centre<T: Lane>(&self, data: &[Fl<T, B>], mu: T, rate: &Rate) -> [Vec<Fl<T, B>>; NF] {
        let (n3, n2, c3) = self.dims::<T>();
        let sig = scale(self.first);
        let one = Fl::<T, B>::splat(DD::ONE);
        let imu = (one / one.mul_t(mu)).0[0];
        let z = Fl::<T, B>::zero();
        let mut f: [Vec<Fl<T, B>>; NF] = std::array::from_fn(|_| vec![z; self.kc + 1]);
        f[D2][0] = data[0];
        f[D3][0] = data[1];
        f[D4][0] = data[2];
        for n in 1..=self.kc {
            let j = n - 1;
            let nn = LaneConst::from_f64(n as f64);
            if n % 2 == 1 {
                let [r1, r2, r3, r4] = {
                    let v: [&[Fl<T, B>]; NF] = std::array::from_fn(|i| &f[i][..]);
                    quads(&v, j, n3, n2)
                };
                let lift = |g: &Fl<T, B>, odd: bool| nn.mul(*g) + self.dt(g, odd, rate).mul_t(imu);
                let pn = T::P::one() / (T::P::from_f64(n as f64) + n2);
                let w = -(r1.mul_t(imu).mulp(pn)).mul_pwr2(sig * 0.125);
                let s2 = LaneConst::recip(n as u64 + 2)
                    .mul((lift(&f[D2][j], false) - r2.mul_t(imu).mul_pwr2(0.5)).mul_pwr2(sig) - w.mulp(n3).mul_pwr2(2.0));
                let s3 = LaneConst::recip(n as u64)
                    .mul((lift(&f[D3][j], false) - r3.mul_t(imu).mulp(n2).mul_pwr2(0.5)).mul_pwr2(sig) + w.mulp(c3));
                let s4 = (lift(&f[D4][j], true) + r4.mul_t(imu).mulp(n2).mul_pwr2(0.5)).mul_pwr2(sig).mulp(pn);
                f[W][n] = w;
                f[S2][n] = s2;
                f[S3][n] = s3;
                f[S4][n] = s4;
            } else {
                for (s, d, odd) in [(S2, D2, false), (S3, D3, false), (S4, D4, true)] {
                    let g = f[s][j];
                    f[d][n] = (g + LaneConst::recip(n as u64).mul(self.dt(&g, odd, rate).mul_t(imu))).mul_pwr2(sig);
                }
            }
        }
        f
    }

    /// omega_1 at the light cone from omega_2^+ = p and omega_2^- = m there
    pub fn cone_w<T: Lane>(&self, p: &Fl<T, B>, m: &Fl<T, B>, mu: T, rate: &Rate) -> Fl<T, B> {
        let (n3, n2, _) = self.dims::<T>();
        let mf = Fl::<T, B>::splat(DD::ONE).mul_t(mu);
        let (s, d) = (*p + *m, *p - *m);
        let h = mf.mul_pwr2(2.0) - s;
        let c = (mf * *m - self.dt(p, false, rate)).mul_pwr2(4.0) + (d * d).mulp(n2) - s * s;
        (h * h - c.mulp(T::P::one() / n3)).sqrt() - h
    }

    /// The zeroth-order parts of the solves' diagonals: order k's are kappa + k mu
    fn cone_kappas<T: Lane>(&self, p2: &Fl<T, B>, m2: &Fl<T, B>, w: &Fl<T, B>, mu: T) -> [Fl<T, B>; 3] {
        let (n3, n2, _) = self.dims::<T>();
        let n1 = n2 + T::P::one();
        let mf = Fl::<T, B>::splat(DD::ONE).mul_t(mu);
        let k2 = if self.mutate == MUT_CONE { Fl::zero() } else { (m2.mulp(n1) - (*p2 - *w).mulp(n3)).mul_pwr2(0.5) };
        let k4 = mf - (mf - *m2).mulp(n2).mul_pwr2(0.5);
        [k2, mf, k4]
    }

    /// Orders 0..=ks in (1 - xi) / scale(1 - last) of the seven fields about the light cone from
    /// (omega_2^+, omega_2^-, omega_3^-, omega_4^-) there
    pub fn cone<T: Lane>(&self, data: &[Fl<T, B>], mu: T, prep: &Prep) -> [Vec<Fl<T, B>>; NF] {
        let rate = &prep.rate.0;
        let (n3, n2, c3) = self.dims::<T>();
        let ks = self.ks;
        let sig = scale(1.0 - self.last);
        let one = Fl::<T, B>::splat(DD::ONE);
        let imu = (one / one.mul_t(mu)).0[0];
        let half = T::splat(od_half());
        let z = Fl::<T, B>::zero();
        let mut f: [Vec<Fl<T, B>>; NF] = std::array::from_fn(|_| vec![z; ks + 1]);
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
            // the sources S_i of order k, the unknown omega_i^+ of order k entered as they are solved for; `prev` holds
            // the quadratic terms of order k - 1, times the scale
            let prev: [Fl<T, B>; 4] = std::array::from_fn(|i| last[i].mul_pwr2(sig));
            let set = |f: &mut [Vec<Fl<T, B>>; NF], p: &Fl<T, B>, m: &Fl<T, B>, i: usize| {
                f[1 + 2 * i][k] = *p + *m;
                f[2 + 2 * i][k] = *p - *m;
            };
            for i in 0..3 {
                let (pi, mi) = (p[i][k], m[i][k]);
                set(&mut f, &pi, &mi, i);
            }
            let src = |f: &[Vec<Fl<T, B>>; NF], i: usize| -> Fl<T, B> {
                let v: [&[Fl<T, B>]; NF] = std::array::from_fn(|j| &f[j][..]);
                let r = quads(&v, k, n3, n2)[i + 1] - prev[i + 1];
                match i {
                    0 => (f[W][k].mulp(n3) + f[S2][k]).mul_t(mu) + r.mul_pwr2(0.25),
                    1 => (-(f[W][k].mulp(c3).mul_t(mu)) + r.mulp(n2).mul_pwr2(0.5)).mul_pwr2(0.5),
                    _ => (f[S4][k].mul_t(mu) - r.mul_pwr2(0.5)).mulp(n2).mul_pwr2(0.5),
                }
            };
            // omega_2^+ first, then omega_4^+, then omega_3^+, whose source holds the other two
            for i in [0usize, 2, 1] {
                if !(i == 0 && k == 0) {
                    let rhs = g[i].mul_pwr2(sig) + src(&f, i);
                    let kappa = kap[i] + one.mul_t(kmu);
                    let (lu, d) = match i {
                        0 => (&prep.l2[k], &self.de),
                        1 => (&prep.l3[k], &self.de),
                        _ => (&prep.l4[k], &self.od),
                    };
                    p[i][k] = lu.solve(d, half, &kappa, &rhs);
                    let (pi, mi) = (p[i][k], m[i][k]);
                    set(&mut f, &pi, &mi, i);
                }
            }
            let k1 = k as f64 + 1.0;
            for i in 0..3 {
                g[i] = p[i][k].mul_t(mu.mulf(k1)) + self.dt(&p[i][k], i == 2, rate);
                let lm = m[i][k].mul_t(mu.mulf(k1)) + self.dt(&m[i][k], i == 2, rate);
                let hs = h[i].mul_pwr2(sig);
                let sk = src(&f, i);
                if k < ks {
                    m[i][k + 1] = LaneConst::recip(k as u64 + 1).mul((lm + sk - hs).mul_t(imu)).mul_pwr2(0.5 * sig);
                }
                h[i] = hs - sk;
            }
            let v: [&[Fl<T, B>]; NF] = std::array::from_fn(|j| &f[j][..]);
            let now = quads(&v, k, n3, n2);
            if k < ks {
                let kn = T::P::from_f64(k as f64) + n2;
                f[W][k + 1] = LaneConst::recip(k as u64 + 1)
                    .mul(f[W][k].mulp(kn) + (now[0] - prev[0]).mul_t(imu).mul_pwr2(0.125))
                    .mul_pwr2(sig);
            }
            last = now;
        }
        f
    }

    pub fn sum<T: Lane>(s: &[Vec<Fl<T, B>>; NF], x: DD, sig: f64) -> State<T, B> {
        let h = x.mul_pwr2(1.0 / sig);
        s.iter().map(|v| horner(v, h)).collect()
    }

    /// 1 - last in double-double, exact
    pub fn u0(&self) -> DD {
        DD::ONE - DD::from_f64(self.last)
    }

    /// The constraint C at a point xi of a state: w_t + mu xi w' + mu w + (R_1^+ - R_1^-) / 8, zero on the solution
    pub fn constraint<T: Lane>(&self, x: f64, s: &State<T, B>, mu: T) -> Fl<T, B> {
        let (n3, n2, _) = self.dims::<T>();
        let v: Vec<[Fl<T, B>; 1]> = s.iter().map(|f| [*f]).collect();
        let r: [&[Fl<T, B>]; NF] = std::array::from_fn(|i| &v[i][..]);
        let r1 = quads(&r, 0, n3, n2)[0];
        let (w, s2, d2, s3, d3, s4, d4) = (s[0], s[1], s[2], s[3], s[4], s[5], s[6]);
        let _ = s2;
        // mu xi w' = -mu n2 w - xi R_1 / 8
        let odd = (d3 * w + s3 * d2 - w * d2 - s4 * d4).mul_pwr2(0.5);
        let xf = LaneConst::from_f64(x);
        self.dt(&w, false, &Rate::ZERO) + (w - w.mulp(n2)).mul_t(mu) - xf.mul(r1).mul_pwr2(0.125) + odd
    }
}

impl<const B: usize> Equations<B> for Rt<B> {
    const NF: usize = NF;
    const NL: usize = 3;
    const NR: usize = 4;
    const NG: usize = 1;
    const NAUX: usize = 10;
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
        let lus = |d: &DMatC<B>, kap: &Fl<V, B>| {
            series_lus(&d.d, od_half(), self.ks, |k| (0..m).map(|i| kap.get(i) + mu.mul_f(k as f64)).collect(), rate, true)
        };
        let one = Fl::<V, B>::splat(DD::ONE);
        // order 0 of omega_2^+ is data, and its operator can be singular: order 1's factors stand in for it
        let k2s = |k: usize| -> Vec<DD> { (0..m).map(|i| k2.get(i) + mu.mul_f(k.max(1) as f64)).collect() };
        let _ = one;
        Ok(Prep {
            l2: series_lus(&self.de.d, od_half(), self.ks, k2s, rate, true)?,
            l3: lus(&self.de, &k3)?,
            l4: lus(&self.od, &k4)?,
            rate: Rate2(rate),
        })
    }

    fn taylor_coeffs<T: Lane>(&self, x0: f64, g: &[T], w: &mut Work<T, B>) {
        let kt = w.kt;
        let rate = w.rate;
        let (n3, n2, c3) = self.dims::<T>();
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
            let r = {
                let v: [&[Fl<T, B>]; NF] = std::array::from_fn(|i| &c[i][..]);
                quads(&v, k, n3, n2)
            };
            for (i, ri) in r.iter().enumerate() {
                aux[6 + i][k] = *ri;
            }
            // xi R_i, order k
            let xr = |i: usize| if k > 0 { lx.mul(aux[6 + i][k]) + aux[6 + i][k - 1] } else { lx.mul(aux[6 + i][k]) };
            let (xr1, xr2, xr3, xr4) = (xr(0), xr(1), xr(2), xr(3));
            let rk = LaneConst::recip(k as u64 + 1);
            let wk = c[W][k];
            c[W][k + 1] = -ix0.mul(rk.mul(wk.mulp(T::P::from_f64(kf) + n2) + xr1.mul_t(imu).mul_pwr2(0.125)));
            for i in 0..3 {
                let (si, di) = (1 + 2 * i, 2 + 2 * i);
                let ts = self.dt(&c[si][k], i == 2, &rate).mul_t(imu);
                let td = self.dt(&c[di][k], i == 2, &rate).mul_t(imu);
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
                    0 => (wk.mulp(n3) + c[S2][k]).mul_pwr2(2.0) + xr2.mul_t(imu).mul_pwr2(0.5),
                    1 => xr3.mul_t(imu).mulp(n2).mul_pwr2(0.5) - wk.mulp(c3),
                    _ => (c[S4][k] - xr4.mul_t(imu).mul_pwr2(0.5)).mulp(n2),
                };
                let s1 = ic0.mul(rk.mul(rhs - t));
                c[di][k + 1] = lx.mul(s1) + c[si][k] + rk.mul(ts);
                c[si][k + 1] = s1;
            }
        }
    }

    fn left_state<T: Lane>(&self, _x: f64, data: &[Fl<T, B>], g: &[T], prep: &Prep) -> State<T, B> {
        let s = self.centre(data, g[0], &prep.rate.0);
        Self::sum(&s, DD::from_f64(self.first), scale(self.first))
    }

    fn right_state<T: Lane>(&self, _x: f64, data: &[Fl<T, B>], g: &[T], prep: &Prep) -> State<T, B> {
        let s = self.cone(data, g[0], prep);
        Self::sum(&s, self.u0(), scale(1.0 - self.last))
    }
}
