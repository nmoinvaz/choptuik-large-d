//! The complex-D twin of `model`: the doubled real system, each field a pair (Re, Im), NF 4 -> 8.
//!
//! Unknowns z (length 8M(K+1) + 2): centre data [p1_re, c0_re, p1_im, c0_im]; per node [p, m, a, c] real then
//! imaginary; horizon data [m_h_re, a_h_re, m_h_im, a_h_im]; Delta_re, Delta_im. Residual blocks have 8M rows in the
//! same order, then two phase rows (real, imaginary).
//!
//! Every complex product is four real products (no Gauss trick), a complex sum of Cauchy products is four `cs`, and
//! a reciprocal takes Smith's first branch always, so that with every imaginary part +0 each real part is the real
//! code's operation on the same operands and the imaginary parts are exactly 0 (P1). The real functions are not
//! edited. Stage 1: value lanes at rate zero.
use crate::dd::DD;
use crate::dv::DV;
use crate::field::{cs, cs_range, cs_w, horner, DMat, Fl};
use crate::lane::Lane;
use crate::model::{dim, mul_recip, recip_int, series_scale, Ctx};
use multidouble::dual::Param;
use multidouble::linalg::{ld_for, DDLu};
use multidouble::precision::Double;
use multishoot::{Equations, ExtraRow, Shooting, Work};
use rayon::prelude::*;
use std::ops::{Add, Div, Mul, Neg, Sub};
use std::sync::atomic::{AtomicU64, Ordering};

/// scratch series per part of the Taylor recursion: a2, q2, g, h, pth, mth, ww, vv
const N_AUX: usize = 8;

/// Deliberate errors for the controls of P1 (`DssC::mutate`)
/// one `cs` product of the p equation's coupling term without its cross term g_re p_im
pub const CX_MUT_DROP_IM: u8 = 1;
/// n conjugated in one coupling term of the p and m equations
pub const CX_MUT_CONJ_N: u8 = 2;
/// the real part of one product moved by one ulp
pub const CX_MUT_ULP: u8 = 3;
/// the sign of omega's imaginary part flipped (visible only at complex Delta)
pub const CX_MUT_OMEGA_IM: u8 = 4;
/// the log of the reciprocals' operands reads |im| where it should read |re|
pub const CX_MUT_LOG_IM: u8 = 5;

/// a complex scalar in a lane's parameter arithmetic
#[derive(Clone, Copy, Debug)]
pub struct CP<P: Param> {
    pub re: P,
    pub im: P,
}

impl<P: Param> CP<P> {
    pub fn new(re: P, im: P) -> Self {
        CP { re, im }
    }
    pub fn one() -> Self {
        CP { re: P::one(), im: P::from_f64(0.0) }
    }
    pub fn from_f64(x: f64) -> Self {
        CP { re: P::from_f64(x), im: P::from_f64(0.0) }
    }
    pub fn from_dd(x: DD) -> Self {
        CP { re: P::from_dd(x), im: P::from_f64(0.0) }
    }
    pub fn mul_f(self, s: f64) -> Self {
        CP { re: self.re.mul_f(s), im: self.im.mul_f(s) }
    }
    pub fn conj(self) -> Self {
        CP { re: self.re, im: -self.im }
    }
}

impl<P: Param> Add for CP<P> {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        CP { re: self.re + o.re, im: self.im + o.im }
    }
}

impl<P: Param> Sub for CP<P> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        CP { re: self.re - o.re, im: self.im - o.im }
    }
}

impl<P: Param> Neg for CP<P> {
    type Output = Self;
    fn neg(self) -> Self {
        CP { re: -self.re, im: -self.im }
    }
}

impl<P: Param> Mul for CP<P> {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        CP { re: self.re * o.re - self.im * o.im, im: self.re * o.im + self.im * o.re }
    }
}

/// Smith's first branch always: no per-point branch, as the lanes have no comparison. In den = re + im (im / re) both
/// terms have the sign of re, so den does not cancel at any ratio; the division fails only where re is exactly 0 (or
/// im / re overflows), and loses accuracy as |re| falls toward the rounding of the operands (`MinRe` logs it)
impl<P: Param> Div for CP<P> {
    type Output = Self;
    fn div(self, y: Self) -> Self {
        let r = y.im / y.re;
        let den = y.re + y.im * r;
        CP { re: (self.re + self.im * r) / den, im: (self.im - self.re * r) / den }
    }
}

/// a complex number in lane values (omega, Delta)
#[derive(Clone, Copy)]
pub struct CT<T: Lane> {
    pub re: T,
    pub im: T,
}

/// a complex field
#[derive(Clone, Copy)]
pub struct CF<T: Lane, const B: usize> {
    pub re: Fl<T, B>,
    pub im: Fl<T, B>,
}

impl<T: Lane, const B: usize> CF<T, B> {
    pub fn zero() -> Self {
        CF { re: Fl::zero(), im: Fl::zero() }
    }
    pub fn re_splat(x: DD) -> Self {
        CF { re: Fl::splat(x), im: Fl::zero() }
    }
    pub fn mulf(self, s: f64) -> Self {
        CF { re: self.re.mulf(s), im: self.im.mulf(s) }
    }
    pub fn muls(self, s: DD) -> Self {
        CF { re: self.re.muls(s), im: self.im.muls(s) }
    }
    pub fn mul_pwr2(self, s: f64) -> Self {
        CF { re: self.re.mul_pwr2(s), im: self.im.mul_pwr2(s) }
    }
    /// the real DD s added to the real part
    pub fn adds(self, s: DD) -> Self {
        CF { re: self.re.adds(s), im: self.im }
    }
    /// the complex parameter added
    pub fn addp(self, p: CP<T::P>) -> Self {
        CF { re: self.re.addp(p.re), im: self.im.addp(p.im) }
    }
    /// times a complex parameter
    pub fn mulp(self, p: CP<T::P>) -> Self {
        CF { re: self.re.mulp(p.re) - self.im.mulp(p.im), im: self.re.mulp(p.im) + self.im.mulp(p.re) }
    }
    /// times a complex double-double
    pub fn mulc(self, p: CP<DD>) -> Self {
        CF { re: self.re.muls(p.re) - self.im.muls(p.im), im: self.re.muls(p.im) + self.im.muls(p.re) }
    }
    /// 1/x: r = b/a, den = a + b r, re = 1/den, im = -r/den
    pub fn recip(self) -> Self {
        let r = self.im / self.re;
        let den = self.re + self.im * r;
        CF { re: Fl::splat(DD::ONE) / den, im: (-r) / den }
    }
}

impl<T: Lane, const B: usize> Add for CF<T, B> {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        CF { re: self.re + o.re, im: self.im + o.im }
    }
}

impl<T: Lane, const B: usize> Sub for CF<T, B> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        CF { re: self.re - o.re, im: self.im - o.im }
    }
}

impl<T: Lane, const B: usize> Neg for CF<T, B> {
    type Output = Self;
    fn neg(self) -> Self {
        CF { re: -self.re, im: -self.im }
    }
}

impl<T: Lane, const B: usize> Mul for CF<T, B> {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        CF { re: self.re * o.re - self.im * o.im, im: self.re * o.im + self.im * o.re }
    }
}

/// a series with parts (re, im)
type Pair<'a, T, const B: usize> = (&'a [Fl<T, B>], &'a [Fl<T, B>]);

#[derive(Clone)]
pub struct CS<T: Lane, const B: usize> {
    re: Vec<Fl<T, B>>,
    im: Vec<Fl<T, B>>,
}

impl<T: Lane, const B: usize> CS<T, B> {
    fn zeros(n: usize) -> Self {
        CS { re: vec![Fl::zero(); n], im: vec![Fl::zero(); n] }
    }
    fn at(&self, k: usize) -> CF<T, B> {
        CF { re: self.re[k], im: self.im[k] }
    }
    fn set(&mut self, k: usize, v: CF<T, B>) {
        self.re[k] = v.re;
        self.im[k] = v.im;
    }
    fn v(&self) -> Pair<'_, T, B> {
        (&self.re, &self.im)
    }
    fn truncate(&mut self, n: usize) {
        self.re.truncate(n);
        self.im.truncate(n);
    }
}

/// sum_{j=0..=k} x[j] y[k-j], complex: four real Cauchy products
fn ccs<T: Lane, const B: usize>(x: Pair<'_, T, B>, y: Pair<'_, T, B>, k: usize) -> CF<T, B> {
    CF { re: cs(x.0, y.0, k) - cs(x.1, y.1, k), im: cs(x.0, y.1, k) + cs(x.1, y.0, k) }
}

fn ccs_range<T: Lane, const B: usize>(x: Pair<'_, T, B>, y: Pair<'_, T, B>, k: usize, lo: usize, hi: usize) -> CF<T, B> {
    CF { re: cs_range(x.0, y.0, k, lo, hi) - cs_range(x.1, y.1, k, lo, hi), im: cs_range(x.0, y.1, k, lo, hi) + cs_range(x.1, y.0, k, lo, hi) }
}

fn ccs_w<T: Lane, const B: usize>(x: Pair<'_, T, B>, y: Pair<'_, T, B>, k: usize, lo: usize, hi: usize, w: impl Fn(usize) -> f64 + Sync + Copy) -> CF<T, B> {
    CF { re: cs_w(x.0, y.0, k, lo, hi, w) - cs_w(x.1, y.1, k, lo, hi, w), im: cs_w(x.0, y.1, k, lo, hi, w) + cs_w(x.1, y.0, k, lo, hi, w) }
}

fn horner_c<T: Lane, const B: usize>(s: &CS<T, B>, x: DD) -> CF<T, B> {
    CF { re: horner(&s.re, x), im: horner(&s.im, x) }
}

/// `mul_recip` of both parts
fn mul_recip_c<T: Lane, const B: usize>(ctx: &Ctx<B>, x: CF<T, B>, k: usize) -> CF<T, B> {
    CF { re: mul_recip(ctx, x.re, k), im: mul_recip(ctx, x.im, k) }
}

/// d/dtau = omega D at rate zero, omega complex: (D x_re + i D x_im)(omega_re + i omega_im)
fn dtau_c<T: Lane, const B: usize>(ctx: &Ctx<B>, x: &CF<T, B>, om: &CT<T>) -> CF<T, B> {
    let a = ctx.dapp(&x.re);
    let b = ctx.dapp(&x.im);
    CF { re: a.mul_t(om.re) - b.mul_t(om.im), im: b.mul_t(om.re) + a.mul_t(om.im) }
}

/// omega = 2 pi / Delta, Smith's first branch with the real numerator 2 pi (the real code's `omega_of` for the real
/// part)
fn omega_c<T: Lane, const B: usize>(ctx: &Ctx<B>, g: &[T]) -> CT<T> {
    let r = g[1] / g[0];
    let den = g[0] + g[1] * r;
    let tp = crate::model::omega_of(ctx, T::splat(DD::ONE));
    CT { re: crate::model::omega_of(ctx, den), im: -(tp * r) / den }
}

/// the smallest |re| over the points of each reciprocal's operand (slot 0: w at the first node, 1: v there, 2: z_c at
/// the horizon's series) since `new`; NaN once any operand is
pub struct MinRe([AtomicU64; 3]);

impl MinRe {
    pub fn new() -> Self {
        MinRe(std::array::from_fn(|_| AtomicU64::new(f64::INFINITY.to_bits())))
    }

    fn min(&self, slot: usize, a: f64) {
        let mut cur = self.0[slot].load(Ordering::Relaxed);
        loop {
            let c = f64::from_bits(cur);
            if !(a.is_nan() || (!c.is_nan() && a < c)) {
                return;
            }
            match self.0[slot].compare_exchange_weak(cur, a.to_bits(), Ordering::Relaxed, Ordering::Relaxed) {
                Ok(_) => return,
                Err(x) => cur = x,
            }
        }
    }

    /// |hi| of every point of x into the slot
    pub fn note<T: Lane, const B: usize>(&self, slot: usize, x: &Fl<T, B>) {
        let v = x.val();
        (0..8 * B).for_each(|j| self.min(slot, v.get(j).hi.abs()));
    }

    pub fn get(&self) -> [f64; 3] {
        std::array::from_fn(|i| f64::from_bits(self.0[i].load(Ordering::Relaxed)))
    }
}

impl Default for MinRe {
    fn default() -> Self {
        Self::new()
    }
}

/// hp's equations on the doubled system: the context's constants and controls, n = n_re + i n_im with n_re the
/// context's `n` (the lane's variable) and n_im constant
pub struct DssC<'a, const B: usize> {
    pub ctx: &'a Ctx<B>,
    pub n_im: DD,
    pub mutate: u8,
    pub min_re: MinRe,
}

impl<const B: usize> DssC<'_, B> {
    /// the operand's real part into the log of the reciprocal in the slot
    fn log_re<T: Lane>(&self, slot: usize, x: &CF<T, B>) {
        self.min_re.note(slot, if self.mutate == CX_MUT_LOG_IM { &x.im } else { &x.re });
    }

    fn omega<T: Lane>(&self, g: &[T]) -> CT<T> {
        let om = omega_c(self.ctx, g);
        if self.mutate == CX_MUT_OMEGA_IM {
            CT { re: om.re, im: -om.im }
        } else {
            om
        }
    }

    fn dimc<T: Lane>(&self) -> CP<T::P> {
        CP { re: dim::<T, B>(self.ctx), im: T::P::from_dd(self.n_im) }
    }
}

/// z offsets of the doubled layout
pub struct LayoutC {
    pub m: usize,
    pub k: usize,
}

impl LayoutC {
    pub fn of<const B: usize>(ctx: &Ctx<B>) -> Self {
        LayoutC { m: Ctx::<B>::M, k: ctx.k() }
    }
    pub fn len(&self) -> usize {
        8 * self.m * (self.k + 1) + 2
    }
    pub fn off_node(&self, i: usize) -> usize {
        4 * self.m + 8 * self.m * i
    }
    pub fn off_right(&self) -> usize {
        4 * self.m + 8 * self.m * self.k
    }
    pub fn off_ah_re(&self) -> usize {
        self.off_right() + self.m
    }
    pub fn off_ah_im(&self) -> usize {
        self.off_right() + 3 * self.m
    }
}

/// the Taylor recursion of `taylor_coeffs_fields` on the doubled fields, at rate zero
pub fn taylor_coeffs_c<T: Lane, const B: usize>(d: &DssC<'_, B>, x0: f64, om: &CT<T>, w: &mut Work<T, B>) {
    let ctx = d.ctx;
    assert!(w.rate.is_zero(), "taylor_coeffs_c: rate zero only");
    let kt = w.kt;
    let [pr, mr, ar, cr, pi, mi, ai, ci] = &mut w.c[..] else { unreachable!("eight fields") };
    let [a2r, q2r, gr, hr, pthr, mthr, wwr, vvr, a2i, q2i, gi, hi, pthi, mthi, wwi, vvi] = &mut w.aux[..2 * N_AUX] else {
        unreachable!("sixteen scratch series")
    };
    let n = d.dimc::<T>();
    let n1 = n - CP::one();
    let nh = n.mul_f(0.5);
    let x0d = DD::from_f64(x0);
    let inv_x0 = DD::ONE / x0d;
    let x2 = [x0d * x0d, x0d.mul_f(2.0), DD::ONE];
    let mut iw0 = CF::<T, B>::zero();
    let mut iv0 = CF::<T, B>::zero();
    macro_rules! at {
        ($re:ident, $im:ident, $k:expr) => {
            CF { re: $re[$k], im: $im[$k] }
        };
    }
    macro_rules! set {
        ($re:ident, $im:ident, $k:expr, $v:expr) => {{
            let v: CF<T, B> = $v;
            $re[$k] = v.re;
            $im[$k] = v.im;
        }};
    }
    macro_rules! s {
        ($re:ident, $im:ident) => {
            (&$re[..], &$im[..])
        };
    }
    for k in 0..kt {
        let kf = k as f64;
        set!(a2r, a2i, k, ccs(s!(ar, ai), s!(ar, ai), k));
        set!(q2r, q2i, k, ccs(s!(pr, pi), s!(pr, pi), k) + ccs(s!(mr, mi), s!(mr, mi), k));
        set!(gr, gi, k, (ccs(s!(cr, ci), s!(a2r, a2i), k) - at!(cr, ci, k)).mulp(n1));
        set!(hr, hi, k, ccs(s!(ar, ai), s!(q2r, q2i), k) + (at!(ar, ai, k) - ccs(s!(ar, ai), s!(a2r, a2i), k)).mulp(n1));
        set!(pthr, pthi, k, dtau_c(ctx, &at!(pr, pi, k), om));
        set!(mthr, mthi, k, dtau_c(ctx, &at!(mr, mi, k), om));
        let mut xp = at!(pthr, pthi, k).muls(x0d);
        let mut xm = at!(mthr, mthi, k).muls(x0d);
        if k > 0 {
            xp = xp + at!(pthr, pthi, k - 1);
            xm = xm + at!(mthr, mthi, k - 1);
        }
        let cp = ccs(s!(cr, ci), s!(pr, pi), k);
        let cm = ccs(s!(cr, ci), s!(mr, mi), k);
        let cpm = cp + cm;
        let mut gp = ccs(s!(gr, gi), s!(pr, pi), k);
        if d.mutate == CX_MUT_DROP_IM {
            gp.im = cs(&gr[..], &pi[..], k);
        }
        if d.mutate == CX_MUT_ULP && k == 3 {
            gp.re = gp.re.mulf(1.0 + f64::EPSILON);
        }
        let nhp = if d.mutate == CX_MUT_CONJ_N { nh.conj() } else { nh };
        let rp = ((gp - xp) - cp) + cpm.mulp(nhp);
        let rm = ((cm - xm) - ccs(s!(gr, gi), s!(mr, mi), k)) - cpm.mulp(nh);
        let ik = inv_x0 * recip_int(k + 1);
        set!(cr, ci, k + 1, (at!(gr, gi, k) - at!(cr, ci, k).mulf(kf)).muls(ik));
        set!(ar, ai, k + 1, (at!(hr, hi, k).mulf(0.5) - at!(ar, ai, k).mulf(kf)).muls(ik));
        // W = x (x - c), V = x (x + c)
        let mut xc = at!(cr, ci, k).muls(x0d);
        if k > 0 {
            xc = xc + at!(cr, ci, k - 1);
        }
        if k <= 2 {
            set!(wwr, wwi, k, (-xc).adds(x2[k]));
            set!(vvr, vvi, k, xc.adds(x2[k]));
        } else {
            set!(wwr, wwi, k, -xc);
            set!(vvr, vvi, k, xc);
        }
        if k == 0 {
            let (w0, v0) = (at!(wwr, wwi, 0), at!(vvr, vvi, 0));
            d.log_re(0, &w0);
            d.log_re(1, &v0);
            iw0 = w0.recip();
            iv0 = v0.recip();
        }
        let ik1 = recip_int(k + 1);
        let (sp, sm) = if k >= 1 {
            (
                ccs_w(s!(wwr, wwi), s!(pr, pi), k + 1, 1, k, |j| (k + 1 - j) as f64),
                ccs_w(s!(vvr, vvi), s!(mr, mi), k + 1, 1, k, |j| (k + 1 - j) as f64),
            )
        } else {
            (CF::zero(), CF::zero())
        };
        set!(pr, pi, k + 1, ((rp - sp) * iw0).muls(ik1));
        set!(mr, mi, k + 1, ((rm - sm) * iv0).muls(ik1));
    }
}

/// `centre_series` on the doubled fields (rate zero, no tail): entry k is c_k sigma^k
pub fn centre_series_c<T: Lane, const B: usize>(d: &DssC<'_, B>, p1: &CF<T, B>, c0: &CF<T, B>, om: &CT<T>) -> [CS<T, B>; 4] {
    let ctx = d.ctx;
    let sig = series_scale(ctx.nodes[0]);
    let n = d.dimc::<T>();
    let n1 = n - CP::one();
    let nh = n.mul_f(0.5);
    let kmax = ctx.kc;
    let mut pp = CS::<T, B>::zeros(kmax + 1);
    let mut mm = pp.clone();
    let mut aa = pp.clone();
    let mut cc = pp.clone();
    let mut q2 = pp.clone();
    let mut a2 = pp.clone();
    aa.set(0, CF::re_splat(DD::ONE));
    cc.set(0, *c0);
    pp.set(1, p1.mul_pwr2(sig));
    mm.set(1, -pp.at(1));
    a2.set(0, aa.at(0) * aa.at(0));
    let invc = cc.at(0).recip();
    for k in 2..=kmax {
        let kf = k as f64;
        q2.set(k, ccs(pp.v(), pp.v(), k) + ccs(mm.v(), mm.v(), k));
        a2.set(k, ccs(aa.v(), aa.v(), k)); // aa[k] still 0
        let s = ccs(aa.v(), q2.v(), k);
        let t3 = ccs(aa.v(), a2.v(), k);
        aa.set(k, (s.mulf(0.5) - t3.mulp(n1.mul_f(0.5))).mulp(CP::one() / (CP::from_f64(kf) + n1)));
        a2.set(k, ccs(aa.v(), aa.v(), k));
        cc.set(k, ccs_range(cc.v(), a2.v(), k, 0, k - 1).mulp(n1 * CP::from_dd(recip_int(k))));
        let dp = dtau_c(ctx, &pp.at(k - 1), om).mul_pwr2(sig);
        let dm = dtau_c(ctx, &mm.at(k - 1), om).mul_pwr2(sig);
        let s1p = ccs_w(cc.v(), pp.v(), k, 1, k - 1, |i| (k - i) as f64);
        let s1m = ccs_w(cc.v(), mm.v(), k, 1, k - 1, |i| (k - i) as f64);
        let xpx = pp.at(k - 1).mulf(kf - 1.0).mul_pwr2(sig) - s1p;
        let xmx = mm.at(k - 1).mulf(kf - 1.0).mul_pwr2(sig) + s1m;
        let xcxp = ccs_w(cc.v(), pp.v(), k, 1, k, |j| j as f64);
        let xcxm = ccs_w(cc.v(), mm.v(), k, 1, k, |j| j as f64);
        let cp = ccs(cc.v(), pp.v(), k);
        let cm = ccs(cc.v(), mm.v(), k);
        let cpm = cp + cm;
        let r3 = (((dp + xpx) - xcxp) + cp) - cpm.mulp(nh);
        let r4 = (((dm + xmx) + xcxm) - cm) + cpm.mulp(nh);
        let mu11 = CP::from_f64(1.0 - kf) - nh;
        let mu12 = -nh;
        let mu21 = nh;
        let mu22 = CP::from_f64(kf - 1.0) + nh;
        let idel = CP::one() / (-(CP::from_f64(kf - 1.0) * (CP::from_f64(kf - 1.0) + n)));
        pp.set(k, ((r4.mulp(mu12) - r3.mulp(mu22)) * invc).mulp(idel));
        mm.set(k, ((r3.mulp(mu21) - r4.mulp(mu11)) * invc).mulp(idel));
    }
    [pp, mm, aa, cc]
}

/// The factors of the doubled system [[omega_re D + diag kappa_re, -(omega_im D + diag kappa_im)],
/// [omega_im D + diag kappa_im, omega_re D + diag kappa_re]], kk = 0..=ks, at the double-double values of a_h (re, im),
/// n and Delta. The 2M x 2M dense form is what multishoot's periodic LU will hold at complex omega and kappa.
pub fn horizon_lus_c<const B: usize>(ctx: &Ctx<B>, n: CP<DD>, a0: &CF<DV, B>, delta: CP<DD>, par: bool) -> Result<Vec<DDLu>, String> {
    let m = Ctx::<B>::M;
    let m2 = 2 * m;
    let (ld, ld2) = (ld_for(m), ld_for(m2));
    let omega = CP::from_dd(DD::TWO_PI) / delta;
    let n1 = n - CP::one();
    // c1 = (n - 1)(1 - a_h^2), per point
    let a2 = *a0 * *a0;
    let t = CF::<DV, B> { re: Fl::splat(DD::ONE) - a2.re, im: -a2.im };
    let c1 = t.mulc(n1);
    let c1s: Vec<CP<DD>> = (0..m).map(|i| CP { re: c1.re.get(i), im: c1.im.get(i) }).collect();
    let nh = n.mul_f(0.5);
    let kappa = |kk: usize| -> Vec<CP<DD>> { c1s.iter().map(|&c| (c + CP::one()).mul_f(kk as f64) + c + CP::one() - nh).collect() };
    // omega D (re and im parts), column-major with leading dimension ld, hi and lo
    let part = |s: DD| -> (Vec<f64>, Vec<f64>) {
        let (mut hi, mut lo) = (vec![0.0; ld * m], vec![0.0; ld * m]);
        for (j, c) in ctx.d.cols.iter().enumerate() {
            c.muls(s).store(&mut hi[j * ld..j * ld + m], &mut lo[j * ld..j * ld + m]);
        }
        (hi, lo)
    };
    let (ar, ai) = (part(omega.re), part(omega.im));
    let one_order = |kk: usize| -> Result<DDLu, String> {
        let kap = kappa(kk);
        let (mut h, mut l) = (vec![0.0; ld2 * m2], vec![0.0; ld2 * m2]);
        for j in 0..m {
            for i in 0..m {
                let (xr, xi) = (DD { hi: ar.0[j * ld + i], lo: ar.1[j * ld + i] }, DD { hi: ai.0[j * ld + i], lo: ai.1[j * ld + i] });
                let (yr, yi) = if i == j { (xr + kap[i].re, xi + kap[i].im) } else { (xr, xi) };
                let set = |h: &mut Vec<f64>, l: &mut Vec<f64>, r: usize, c: usize, v: DD| {
                    h[c * ld2 + r] = v.hi;
                    l[c * ld2 + r] = v.lo;
                };
                set(&mut h, &mut l, i, j, yr);
                set(&mut h, &mut l, i + m, j + m, yr);
                set(&mut h, &mut l, i, j + m, -yi);
                set(&mut h, &mut l, i + m, j, yi);
            }
        }
        DDLu::factor(m2, ld2, h, l, false).map_err(|e| format!("horizon_lus_c: order {kk}: {e}"))
    };
    if par {
        let all: Vec<Result<DDLu, String>> = (0..=ctx.ks).into_par_iter().map(one_order).collect();
        all.into_iter().collect()
    } else {
        (0..=ctx.ks).map(one_order).collect()
    }
}

/// the solution (f_re, f_im) of the doubled system by its factors, the right-hand side (re, im) on value lanes
fn solve2<T: Lane, const B: usize>(lu: &DDLu, re: &Fl<T, B>, im: &Fl<T, B>) -> CF<T, B> {
    assert!(!T::TANGENT && T::NJ == 0 && !T::VAL_QD && !T::VAL_OD && !T::VAL_F64 && !T::TAN_F64, "horizon solve of the doubled system: value lanes only");
    let m = 8 * B;
    let (mut hh, mut ll) = (vec![0.0; m], vec![0.0; m]);
    let mut b = vec![DD::ZERO; 2 * m];
    for (part, f) in [re, im].into_iter().enumerate() {
        f.val().store(&mut hh, &mut ll);
        for i in 0..m {
            b[part * m + i] = DD { hi: hh[i], lo: ll[i] };
        }
    }
    lu.solve(&mut b);
    let one = |o: usize| {
        let (h, l): (Vec<f64>, Vec<f64>) = b[o..o + m].iter().map(|v| (v.hi, v.lo)).unzip();
        Fl::<T, B>::from_vt(&Fl::<DV, B>::load(&h, &l), &Fl::zero())
    };
    CF { re: one(0), im: one(m) }
}

/// `horizon_series` on the doubled fields (rate zero, no tail, a in a not alpha): entry kk is c_kk sigma^kk
pub fn horizon_series_c<T: Lane, const B: usize>(d: &DssC<'_, B>, lus: &[DDLu], m0: &CF<T, B>, a0: &CF<T, B>, om: &CT<T>) -> [CS<T, B>; 4] {
    let ctx = d.ctx;
    assert!(ctx.horizon_alpha == 0, "horizon_series_c: horizon_alpha 0 only");
    let sig = series_scale(ctx.u0().hi);
    let isig = 1.0 / sig;
    let n = d.dimc::<T>();
    let n1 = n - CP::one();
    let nh = n.mul_f(0.5);
    let ks = ctx.ks;
    let len = ks + 2;
    let one = CF::<T, B>::re_splat(DD::ONE);
    let mut pp = CS::<T, B>::zeros(len);
    let mut mm = pp.clone();
    let mut aa = pp.clone();
    let mut cc = pp.clone();
    let mut a2 = pp.clone();
    let mut q2 = pp.clone();
    let mut dp = pp.clone();
    let mut dm = pp.clone();
    let mut pm = pp.clone();
    let mut vv = pp.clone();
    let mut ww = pp.clone();
    let mut zc = pp.clone();
    aa.set(0, *a0);
    cc.set(0, one);
    mm.set(0, *m0);
    a2.set(0, aa.at(0) * aa.at(0));
    dm.set(0, dtau_c(ctx, &mm.at(0), om));
    let sone = one.mul_pwr2(sig);
    // the scaled coefficients of w = (1 - u) - c and z = c + (1 - u)
    let wfun = |c: &CS<T, B>, i: usize| -> CF<T, B> {
        match i {
            0 => CF { re: one.re - c.re[0], im: -c.im[0] },
            1 => CF { re: -c.re[1] - sone.re, im: -c.im[1] },
            _ => -c.at(i),
        }
    };
    let zfun = |c: &CS<T, B>, i: usize| -> CF<T, B> {
        match i {
            0 => CF { re: c.re[0] + one.re, im: c.im[0] },
            1 => CF { re: c.re[1] - sone.re, im: c.im[1] },
            _ => c.at(i),
        }
    };
    ww.set(0, wfun(&cc, 0));
    zc.set(0, zfun(&cc, 0));
    let zc0 = zc.at(0);
    d.log_re(2, &zc0);
    let izc0 = zc0.recip();
    let mut last = ks;
    for kk in 0..=ks {
        let kf = kk as f64;
        let ca1 = ccs(cc.v(), a2.v(), kk) - cc.at(kk);
        cc.set(kk + 1, mul_recip_c(ctx, cc.at(kk).mulf(kf) - ca1.mulp(n1), kk + 1).mul_pwr2(sig));
        ww.set(kk + 1, wfun(&cc, kk + 1) - wfun(&cc, kk).mul_pwr2(sig));
        vv.set(kk, cc.at(kk + 1).mulf((kk + 1) as f64).mul_pwr2(isig) - cc.at(kk).mulf(kf));
        zc.set(kk + 1, zfun(&cc, kk + 1) - zfun(&cc, kk).mul_pwr2(sig));
        pm.set(kk, pp.at(kk) + mm.at(kk));
        let wpu = ccs_w(pp.v(), ww.v(), kk + 1, 0, kk, |i| i as f64).mul_pwr2(isig);
        let tau = if kk >= 1 { -dp.at(kk - 1).mul_pwr2(sig) } else { CF::zero() };
        let r = (((tau - wpu) + ccs(vv.v(), pp.v(), kk)) + ccs(cc.v(), pp.v(), kk)) - ccs(cc.v(), pm.v(), kk).mulp(nh);
        // on value lanes the solve is the factors alone, which carry kappa
        let f = solve2::<T, B>(&lus[kk], &(-r).re, &(-r).im);
        pp.set(kk, f);
        dp.set(kk, dtau_c(ctx, &pp.at(kk), om));
        q2.set(kk, ccs(pp.v(), pp.v(), kk) + ccs(mm.v(), mm.v(), kk));
        if kk == ks {
            last = kk;
            break;
        }
        let ag = ccs(aa.v(), q2.v(), kk) + (aa.at(kk) - ccs(aa.v(), a2.v(), kk)).mulp(n1);
        aa.set(kk + 1, mul_recip_c(ctx, aa.at(kk).mulf(kf) - ag.mulf(0.5), kk + 1).mul_pwr2(sig));
        a2.set(kk + 1, ccs(aa.v(), aa.v(), kk + 1));
        let tau = if kk >= 1 { dm.at(kk) - dm.at(kk - 1).mul_pwr2(sig) } else { dm.at(kk) };
        pm.set(kk, pp.at(kk) + mm.at(kk));
        let zmu = ccs_w(mm.v(), zc.v(), kk + 1, 0, kk, |i| i as f64).mul_pwr2(isig);
        let rest = (((tau - zmu) - ccs(vv.v(), mm.v(), kk)) - ccs(cc.v(), mm.v(), kk)) + ccs(cc.v(), pm.v(), kk).mulp(nh);
        mm.set(kk + 1, mul_recip_c(ctx, rest * izc0, kk + 1).mul_pwr2(sig));
        dm.set(kk + 1, dtau_c(ctx, &mm.at(kk + 1), om));
    }
    for s in [&mut pp, &mut mm, &mut aa, &mut cc] {
        s.truncate(last + 1);
    }
    [pp, mm, aa, cc]
}

/// the horizon factors of one evaluation
#[derive(Default)]
pub struct CPrep {
    pub lus: Vec<DDLu>,
}

fn pair_dd(zh: &[f64], zl: &[f64], i: usize) -> DD {
    DD { hi: zh[i], lo: zl[i] }
}

impl<const B: usize> Equations<B> for DssC<'_, B> {
    const NF: usize = 8;
    const NL: usize = 4;
    const NR: usize = 4;
    const NG: usize = 2;
    const NAUX: usize = 2 * N_AUX;
    type Prep = CPrep;

    fn try_prepare(&self, zh: &[f64], zl: &[f64]) -> Result<CPrep, String> {
        let ctx = self.ctx;
        let lay = LayoutC::of(ctx);
        let l = lay.len();
        let ar = ctx.fld(zh, zl, lay.off_ah_re());
        let ai = ctx.fld(zh, zl, lay.off_ah_im());
        let delta = CP { re: pair_dd(zh, zl, l - 2), im: pair_dd(zh, zl, l - 1) };
        let n = CP { re: ctx.n, im: self.n_im };
        Ok(CPrep { lus: horizon_lus_c(ctx, n, &CF { re: ar, im: ai }, delta, true)? })
    }

    fn taylor_coeffs<T: Lane>(&self, x0: f64, g: &[T], w: &mut Work<T, B>) {
        taylor_coeffs_c(self, x0, &self.omega(g), w);
    }

    fn left_state<T: Lane>(&self, _x: f64, data: &[Fl<T, B>], g: &[T], _prep: &CPrep) -> multishoot::State<T, B> {
        let om = self.omega(g);
        let s = centre_series_c(self, &CF { re: data[0], im: data[2] }, &CF { re: data[1], im: data[3] }, &om);
        let x = DD::from_f64(self.ctx.nodes[0]).mul_pwr2(1.0 / series_scale(self.ctx.nodes[0]));
        let v: Vec<CF<T, B>> = s.iter().map(|f| horner_c(f, x)).collect();
        v.iter().map(|f| f.re).chain(v.iter().map(|f| f.im)).collect()
    }

    fn right_state<T: Lane>(&self, _x: f64, data: &[Fl<T, B>], g: &[T], prep: &CPrep) -> multishoot::State<T, B> {
        let om = self.omega(g);
        let s = horizon_series_c(self, &prep.lus, &CF { re: data[0], im: data[2] }, &CF { re: data[1], im: data[3] }, &om);
        let u = self.ctx.u0().mul_pwr2(1.0 / series_scale(self.ctx.u0().hi));
        let v: Vec<CF<T, B>> = s.iter().map(|f| horner_c(f, u)).collect();
        v.iter().map(|f| f.re).chain(v.iter().map(|f| f.im)).collect()
    }
}

impl<const B: usize> Ctx<B> {
    /// the doubled system's problem on this context at n = n + i n_im: the two phase rows (p1's real and imaginary
    /// parts) as its extra rows
    pub fn shooting_c(&self, n_im: DD, mutate: u8) -> Shooting<DssC<'_, B>, B> {
        let mut s = Shooting::new(DssC { ctx: self, n_im, mutate, min_re: MinRe::new() }, self.nodes.clone(), self.kt);
        s.segs = self.segs.clone();
        s.match_node = self.match_node;
        let m = Self::M;
        s.extra = vec![
            ExtraRow { terms: (0..m).map(|i| (i, self.phase.get(i))).collect(), rhs: DD::ZERO },
            ExtraRow { terms: (0..m).map(|i| (2 * m + i, self.phase.get(i))).collect(), rhs: DD::ZERO },
        ];
        s
    }
}

/// The doubled residual (hi, lo), length 8M(K+1) + 2
pub fn residual_c<const B: usize>(ctx: &Ctx<B>, n_im: DD, zh: &[f64], zl: &[f64], par: bool, mutate: u8) -> Result<(Vec<f64>, Vec<f64>), String> {
    let sh = ctx.shooting_c(n_im, mutate);
    let f = sh.residual::<Double>(&[zh, zl], par)?;
    Ok(f.iter().map(|v| (v.hi, v.lo)).unzip())
}

/// `residual_c` and the smallest |re| of the three reciprocals' operands in the evaluation (`MinRe`)
pub fn residual_c_min_re<const B: usize>(
    ctx: &Ctx<B>,
    n_im: DD,
    zh: &[f64],
    zl: &[f64],
    par: bool,
    mutate: u8,
) -> Result<((Vec<f64>, Vec<f64>), [f64; 3]), String> {
    let sh = ctx.shooting_c(n_im, mutate);
    let f = sh.residual::<Double>(&[zh, zl], par)?;
    Ok((f.iter().map(|v| (v.hi, v.lo)).unzip(), sh.eq.min_re.get()))
}

/// the doubled state of a real one: every imaginary entry +0, Delta_im = +0
pub fn lift_state<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let m = Ctx::<B>::M;
    let k = ctx.k();
    let lay = LayoutC::of(ctx);
    let mut out = [vec![0.0; lay.len()], vec![0.0; lay.len()]];
    for (o, z) in out.iter_mut().zip([zh, zl]) {
        // centre p1, c0
        o[..2 * m].copy_from_slice(&z[..2 * m]);
        for i in 0..k {
            let (src, dst) = (ctx.off_node(i), lay.off_node(i));
            o[dst..dst + 4 * m].copy_from_slice(&z[src..src + 4 * m]);
        }
        let (src, dst) = (ctx.off_mh(), lay.off_right());
        o[dst..dst + m].copy_from_slice(&z[src..src + m]);
        o[dst + m..dst + 2 * m].copy_from_slice(&z[src + m..src + 2 * m]);
        o[lay.len() - 2] = z[z.len() - 1];
    }
    (std::mem::take(&mut out[0]), std::mem::take(&mut out[1]))
}

/// the row of the doubled residual that is row i of the real one: (real part, imaginary part)
pub fn row_c(m: usize, nrows_real: usize, i: usize) -> (usize, usize) {
    let kb = (nrows_real - 1) / (4 * m);
    if i == nrows_real - 1 {
        (8 * m * kb, 8 * m * kb + 1)
    } else {
        let (b, r) = (i / (4 * m), i % (4 * m));
        (8 * m * b + r, 8 * m * b + 4 * m + r)
    }
}

#[allow(dead_code)]
fn _unused(_: &DMat<1>) {}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{ctxfile, residual, residual_jet};
    use crate::qd_residual::synth_b;

    /// rows of the doubled residual that differ from the real one: (real parts, imaginary parts nonzero)
    fn p1<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], mutate: u8, tweak: Option<usize>) -> (usize, usize, usize) {
        let m = Ctx::<B>::M;
        let (rh, rl) = residual(ctx, zh, zl, true).unwrap();
        let (mut ch, cl) = lift_state(ctx, zh, zl);
        if let Some(i) = tweak {
            ch[i] = 1e-300;
        }
        let (fh, fl) = residual_c(ctx, DD::ZERO, &ch, &cl, true, mutate).unwrap();
        assert_eq!(fh.len(), 2 * rh.len(), "row count");
        let (mut bad_re, mut bad_im) = (0, 0);
        let mut mark = vec![false; fh.len()];
        for i in 0..rh.len() {
            let (re, im) = row_c(m, rh.len(), i);
            mark[re] = true;
            mark[im] = true;
            if !(fh[re] == rh[i] && fl[re] == rl[i]) {
                bad_re += 1;
            }
            if !(fh[im] == 0.0 && fl[im] == 0.0) {
                bad_im += 1;
            }
        }
        (bad_re, bad_im, mark.iter().filter(|&&b| !b).count())
    }

    /// the worst over the blocks of (max |a_i - g_i|) / (max |g_i|) for the rows of each block of 4M real rows (a block
    /// whose derivative is exactly 0 must have a exactly 0), with the global max |g| for the table
    fn block_rel<const B: usize>(a: &[f64], g: &[f64], tag: &str) -> (f64, f64) {
        let bs = 4 * Ctx::<B>::M;
        let (mut worst, mut gmax) = (0.0f64, 0.0f64);
        let mut row = String::new();
        for (b, (ca, cg)) in a.chunks(bs).zip(g.chunks(bs)).enumerate() {
            let d = ca.iter().zip(cg).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
            let sc = cg.iter().fold(0.0f64, |m, y| m.max(y.abs()));
            let r = if sc > 0.0 { d / sc } else if d == 0.0 { 0.0 } else { f64::INFINITY };
            row += &format!(" {b}:{r:.1e}");
            worst = worst.max(r);
            gmax = gmax.max(sc);
        }
        println!("    {tag} per-block relative error{row}");
        (worst, gmax)
    }

    /// Im F(z, D + i h) / h against dF/dD, per block
    fn cr_d<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], h: f64, mutate: u8, tag: &str) -> (f64, f64) {
        let m = Ctx::<B>::M;
        let zero = vec![0.0; zh.len()];
        let jet = residual_jet::<2, B>(ctx, &[(zh, zl), (&zero, &zero)], true, 2).unwrap();
        let dref = &jet[1];
        let (ch, cl) = lift_state(ctx, zh, zl);
        let (fh, fl) = residual_c(ctx, DD::from_f64(h), &ch, &cl, true, mutate).unwrap();
        let n = dref.0.len();
        let (mut a, mut g) = (Vec::new(), Vec::new());
        for i in 0..n {
            let (_, im) = row_c(m, n, i);
            a.push(fh[im] / h + fl[im] / h);
            g.push(dref.0[i] + dref.1[i]);
        }
        block_rel::<B>(&a, &g, tag)
    }

    /// the same for Delta: Im F(z, Delta + i h) / h against the central difference of the real residual in Delta
    fn cr_delta<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], h: f64, mutate: u8, tag: &str) -> (f64, f64) {
        let m = Ctx::<B>::M;
        let l = zh.len();
        let e = 1e-5;
        let at = |s: f64| {
            let mut z = zh.to_vec();
            z[l - 1] += s;
            let (a, b) = residual(ctx, &z, zl, true).unwrap();
            a.iter().zip(&b).map(|(x, y)| x + y).collect::<Vec<f64>>()
        };
        let (fp, fm) = (at(e), at(-e));
        let (mut ch, cl) = lift_state(ctx, zh, zl);
        let lc = ch.len();
        ch[lc - 1] = h;
        let (fh, fl) = residual_c(ctx, DD::ZERO, &ch, &cl, true, mutate).unwrap();
        let (mut a, mut g) = (Vec::new(), Vec::new());
        for i in 0..l {
            let (_, im) = row_c(m, l, i);
            a.push(fh[im] / h + fl[im] / h);
            g.push((fp[i] - fm[i]) / (2.0 * e));
        }
        block_rel::<B>(&a, &g, tag)
    }

    fn run_p1<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], tag: &str) {
        let m = Ctx::<B>::M;
        let (a, b, unmapped) = p1(ctx, zh, zl, 0, None);
        println!("{tag} P1a bad real rows {a}, P1b nonzero imaginary rows {b}, unmapped rows {unmapped}");
        assert_eq!((a, b, unmapped), (0, 0, 0), "{tag}: P1a/P1b");
        let (a3, _, _) = p1(ctx, zh, zl, CX_MUT_ULP, None);
        println!("{tag} C3 (one product moved by an ulp) bad real rows {a3}");
        assert!(a3 > 0, "{tag}: C3 must fail P1a");
        let (_, b4, _) = p1(ctx, zh, zl, 0, Some(LayoutC::of(ctx).off_node(2) + 6 * m));
        println!("{tag} C4 (an imaginary entry 1e-300) nonzero imaginary rows {b4}");
        assert!(b4 > 0, "{tag}: C4 must fail P1b");
    }

    /// the h pair of the Cauchy-Riemann checks: P1_H and P1_H / 2 (default 1e-3)
    fn hpair() -> (f64, f64) {
        let h: f64 = std::env::var("P1_H").map(|v| v.parse().unwrap()).unwrap_or(1e-3);
        (h, h / 2.0)
    }

    fn run_p1d<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], tag: &str) {
        let (h1, h2) = hpair();
        let (d1, s) = cr_d(ctx, zh, zl, h1, 0, &format!("P1d h={h1:e}"));
        let (d2, _) = cr_d(ctx, zh, zl, h2, 0, &format!("P1d h={h2:e}"));
        println!("{tag} P1d D: max|dF/dD| {s:.3e}, worst block rel h={h1:e} {d1:.3e}, h={h2:e} {d2:.3e}, ratio {:.3}", d1 / d2);
        assert!(d1 / d2 > 3.5 && d1 / d2 < 4.5 && d2 < 1e-5, "{tag}: P1d");
        for (c, name) in [(CX_MUT_DROP_IM, "C1"), (CX_MUT_CONJ_N, "C2")] {
            let (c1, _) = cr_d(ctx, zh, zl, h1, c, name);
            let (c2, _) = cr_d(ctx, zh, zl, h2, c, name);
            println!("{tag} {name}: worst block rel h={h1:e} {c1:.3e}, h={h2:e} {c2:.3e}, ratio {:.3}", c1 / c2);
            assert!(!(c1 / c2 > 3.5 && c1 / c2 < 4.5 && c2 < 1e-5), "{tag}: {name} must fail P1d");
        }
    }

    fn run_p1e<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], tag: &str) {
        let (h1, h2) = hpair();
        let (d1, s) = cr_delta(ctx, zh, zl, h1, 0, &format!("P1e h={h1:e}"));
        let (d2, _) = cr_delta(ctx, zh, zl, h2, 0, &format!("P1e h={h2:e}"));
        println!("{tag} P1e Delta: max|dF/dDelta| {s:.3e}, worst block rel h={h1:e} {d1:.3e}, h={h2:e} {d2:.3e}, ratio {:.3}", d1 / d2);
        assert!(d1 / d2 > 3.5 && d1 / d2 < 4.5 && d2 < 1e-5, "{tag}: P1e");
        let (c1, _) = cr_delta(ctx, zh, zl, h1, CX_MUT_OMEGA_IM, "C5");
        let (c2, _) = cr_delta(ctx, zh, zl, h2, CX_MUT_OMEGA_IM, "C5");
        println!("{tag} C5 (omega's imaginary sign): worst block rel h={h1:e} {c1:.3e}, h={h2:e} {c2:.3e}, ratio {:.3}", c1 / c2);
        assert!(!(c1 / c2 > 3.5 && c1 / c2 < 4.5 && c2 < 1e-5), "{tag}: C5 must fail P1e");
    }

    #[test]
    fn p1_synth() {
        let (ctx, zh, zl) = synth_b::<12>();
        run_p1(&ctx, &zh, &zl, "F1");
    }

    #[test]
    fn p1d_synth() {
        let (ctx, zh, zl) = synth_b::<12>();
        run_p1d(&ctx, &zh, &zl, "F1");
    }

    #[test]
    fn p1e_synth() {
        let (ctx, zh, zl) = synth_b::<12>();
        run_p1e(&ctx, &zh, &zl, "F1");
    }

    /// the dumped real states (P1_CTX: colon-separated ctx.bin paths of hp/dump_ctx.py)
    #[test]
    #[ignore]
    fn p1_dumps() {
        let paths = std::env::var("P1_CTX").expect("P1_CTX");
        for p in paths.split(':') {
            let v = ctxfile::read(p);
            macro_rules! go {
                ($b:literal) => {{
                    let (ctx, zh, zl) = ctxfile::load::<$b>(&v);
                    run_p1(&ctx, &zh, &zl, p);
                    run_p1d(&ctx, &zh, &zl, p);
                    run_p1e(&ctx, &zh, &zl, p);
                }};
            }
            match ctxfile::m_of(&v) {
                96 => go!(12),
                160 => go!(20),
                m => panic!("M {m}"),
            }
        }
    }

    /// FNV-1a of the bytes of a vector's hi and lo parts
    fn fnv(h: &[f64], l: &[f64]) -> u64 {
        h.iter().chain(l).flat_map(|x| x.to_le_bytes()).fold(0xcbf29ce484222325u64, |a, b| (a ^ b as u64).wrapping_mul(0x100000001b3))
    }

    /// the lift of a real state with every imaginary entry moved off 0 (a relative 1e-4 of its real part, signed by
    /// sin of the index) and Delta_im = 1/20
    fn complex_state<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let m = Ctx::<B>::M;
        let lay = LayoutC::of(ctx);
        let (mut ch, cl) = lift_state(ctx, zh, zl);
        let mut blocks = vec![(0, 2 * m)];
        blocks.extend((0..ctx.k()).map(|i| (lay.off_node(i), 4 * m)));
        blocks.push((lay.off_right(), 2 * m));
        for (start, n) in blocks {
            for j in start..start + n {
                ch[j + n] = 1e-4 * ch[j] * ((j + 1) as f64).sin();
            }
        }
        let l = ch.len();
        ch[l - 1] = 0.05;
        (ch, cl)
    }

    /// the hash of `residual_c` at the complex state (P2A_EXPECT: the hash of the previous implementation, which the
    /// rewrite onto multishoot's `PeriodicLuC` must keep); one bit of Delta_im moved must change it
    #[test]
    fn p2a_hash() {
        let (ctx, zh, zl) = synth_b::<12>();
        let (mut ch, cl) = complex_state(&ctx, &zh, &zl);
        let at = |ch: &[f64]| {
            let (fh, fl) = residual_c(&ctx, DD::from_f64(0.25), ch, &cl, true, 0).unwrap();
            fnv(&fh, &fl)
        };
        let a = at(&ch);
        println!("p2a hash {a:016x}");
        if let Ok(e) = std::env::var("P2A_EXPECT") {
            assert_eq!(format!("{a:016x}"), e, "residual_c changed");
        }
        let l = ch.len();
        ch[l - 1] = f64::from_bits(ch[l - 1].to_bits() + 1);
        assert_ne!(at(&ch), a, "control: one ulp of Delta_im must change the hash");
    }

    /// `MinRe` keeps each slot's smallest |hi| over the points, and a NaN once one is seen. Planted: slot 0 sees the
    /// field (3, -0.25, 7, ...), slot 1 two fields of smallest 0.5 and 0.125, slot 2 none (stays +inf), and a NaN point
    /// in slot 0 makes it NaN for good.
    #[test]
    fn min_re_keeps_the_smallest_and_nan() {
        let pts = |f: &dyn Fn(usize) -> f64| -> Fl<DV, 1> {
            let hi: Vec<f64> = (0..8).map(f).collect();
            Fl::<DV, 1>::load(&hi, &[0.0; 8])
        };
        let m = MinRe::new();
        m.note(0, &pts(&|j| [3.0, -0.25, 7.0, 1.0, 2.0, 5.0, 9.0, 4.0][j]));
        m.note(1, &pts(&|j| 0.5 + j as f64));
        m.note(1, &pts(&|j| if j == 5 { -0.125 } else { 8.0 }));
        assert_eq!(m.get(), [0.25, 0.125, f64::INFINITY]);
        m.note(0, &pts(&|j| if j == 3 { f64::NAN } else { 1e-9 }));
        m.note(0, &pts(&|_| 1e-12));
        let g = m.get();
        assert!(g[0].is_nan() && g[1] == 0.125 && g[2] == f64::INFINITY, "{g:?}");
    }

    /// The evaluation's log at the real P1 state (M 96, D 3.5): real parts positive and finite in every slot, equal
    /// with `par` on and off, and the real residual bits unchanged by it (the P1 checks hold the bits). The control
    /// `CX_MUT_LOG_IM` reads |im|, exactly 0 at a real state, so it must differ.
    #[test]
    fn min_re_log_at_the_real_state() {
        let (ctx, zh, zl) = synth_b::<12>();
        let (ch, cl) = lift_state(&ctx, &zh, &zl);
        let (_, a) = residual_c_min_re(&ctx, DD::ZERO, &ch, &cl, true, 0).unwrap();
        let (_, b) = residual_c_min_re(&ctx, DD::ZERO, &ch, &cl, false, 0).unwrap();
        println!("min |re| of iw0, iv0, izc0: {a:?}");
        assert_eq!(a, b);
        assert!(a.iter().all(|x| x.is_finite() && *x > 0.0), "{a:?}");
        let (_, c) = residual_c_min_re(&ctx, DD::ZERO, &ch, &cl, true, CX_MUT_LOG_IM).unwrap();
        assert!(c.iter().all(|x| *x == 0.0), "control: {c:?}");
    }

    /// the real residual's bytes of the fixtures, for the comparison with main's (P1_REF_OUT: output path)
    #[test]
    #[ignore]
    fn p1_ref() {
        let (ctx, zh, zl) = synth_b::<12>();
        let (a, b) = residual(&ctx, &zh, &zl, true).unwrap();
        let bytes: Vec<u8> = a.iter().chain(&b).flat_map(|x| x.to_le_bytes()).collect();
        std::fs::write(std::env::var("P1_REF_OUT").expect("P1_REF_OUT"), bytes).unwrap();
    }
}
