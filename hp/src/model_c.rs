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
use crate::field::{cs, cs_range, cs_sq, cs_w, horner, DMat, Fl};
use crate::lane::Lane;
use crate::linalg::StaircaseLu;
use multidouble::linalg::{ColumnGroup, StaircaseControl};
use multishoot::jacobian::{map_items, Seed};
use crate::model::{dim, mul_recip, recip_int, series_scale, Ctx, DOp, F64_MUT_COUPLING, MUT_LINK, MUT_PIVOT, OD_REFINE, QD_REFINE, QD_MUT_NOREFINE, QD_MUT_REFINE4};
use multidouble::dual::Param;
use multidouble::precision::Double;
use multishoot::series::Refine;
use multishoot::control::Control;
use multishoot::series_c::{series_lus_c, PeriodicLuC};
use multishoot::{Equations, ExtraRow, Shooting, Work};
use std::ops::{Add, Div, Mul, Neg, Sub};
use std::sync::atomic::{AtomicU64, Ordering};

/// scratch series per part of the Taylor recursion: a2, q2, g, h, pth, mth, ww, vv, uq, ps, pd, gs, gd, jp, jm
const N_AUX: usize = 15;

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
/// the horizon solves read omega's imaginary part with its sign flipped (multishoot's `Control::ComplexConjugate`)
pub const CX_MUT_SOLVE_CONJ: u8 = 6;
/// the factors' off-diagonal blocks with their signs swapped (`Control::ComplexBlockSign`)
pub const CX_MUT_FACTOR_SIGN: u8 = 7;
/// the factors without the imaginary kappa (`Control::ComplexKappaImag`)
pub const CX_MUT_FACTOR_KAPPA: u8 = 8;
/// the f64 tangents of the horizon solves without the derivative of their system (`Control::PeriodicCoupling`)
pub const CX_MUT_SOLVE_COUPLING: u8 = 9;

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
/// terms have the sign of re, so den does not cancel, and a value stays accurate at any |re / im|. Order k of a lane
/// (tangent, jet) loses about rho^k ulps, rho = |im| / |re|, as r and den are large and cancel in its derivatives
/// (`Rho` logs rho, `rho_gate` bounds it). The division fails only where re is exactly 0 (or im / re overflows)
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

/// the Cauchy square of a complex series: the real part from half the terms of each square, the imaginary part twice a
/// cross sum
fn ccs_sq<T: Lane, const B: usize>(x: Pair<'_, T, B>, k: usize) -> CF<T, B> {
    CF { re: cs_sq(x.0, k) - cs_sq(x.1, k), im: cs(x.0, x.1, k).mul_pwr2(2.0) }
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

/// the largest |im| / |re| over the points of each reciprocal's operand (the slots of `MinRe`) since `new`; NaN once any
/// operand is 0 / 0. Values stay accurate at any rho, order k of a lane loses about rho^k ulps (`rho_gate`)
pub struct Rho([AtomicU64; 3]);

impl Rho {
    pub fn new() -> Self {
        Rho(std::array::from_fn(|_| AtomicU64::new(0.0f64.to_bits())))
    }

    pub(crate) fn max(&self, slot: usize, a: f64) {
        let mut cur = self.0[slot].load(Ordering::Relaxed);
        loop {
            let c = f64::from_bits(cur);
            if !(a.is_nan() || (!c.is_nan() && a > c)) {
                return;
            }
            match self.0[slot].compare_exchange_weak(cur, a.to_bits(), Ordering::Relaxed, Ordering::Relaxed) {
                Ok(_) => return,
                Err(x) => cur = x,
            }
        }
    }

    /// |im| / |re| of every point (hi parts) of x into the slot
    pub fn note<T: Lane, const B: usize>(&self, slot: usize, re: &Fl<T, B>, im: &Fl<T, B>) {
        let (r, i) = (re.val(), im.val());
        (0..8 * B).for_each(|j| self.max(slot, i.get(j).hi.abs() / r.get(j).hi.abs()));
    }

    pub fn get(&self) -> [f64; 3] {
        std::array::from_fn(|i| f64::from_bits(self.0[i].load(Ordering::Relaxed)))
    }
}

impl Default for Rho {
    fn default() -> Self {
        Self::new()
    }
}

/// The bound on the error of a lane's order-k coefficient through the reciprocals, (max rho)^k * 1e-32, against the
/// tolerance: Ok(bound) when it is below `tol`, an error naming the largest slot otherwise (and on NaN). Order 0 is a
/// value, 1 a Jacobian, N a jet of order N.
pub fn rho_gate(rho: &[f64; 3], order: usize, tol: f64) -> Result<f64, String> {
    let worst = rho.iter().fold(0.0f64, |a, &b| if b.is_nan() || a.is_nan() { f64::NAN } else { a.max(b) });
    let bound = worst.powi(order as i32) * 1e-32;
    if bound < tol {
        Ok(bound)
    } else {
        Err(format!("rho gate: rho {rho:?}, order {order}: bound {bound:e} is not below the tolerance {tol:e}"))
    }
}

/// hp's equations on the doubled system: the context's constants and controls, n = n_re + i n_im with n_re the
/// context's `n` (the lane's variable) and n_im constant
pub struct DssC<'a, const B: usize> {
    pub ctx: &'a Ctx<B>,
    pub n_im: DD,
    pub mutate: u8,
    /// the direction of a jet's D series: 0 real, 1 imaginary (D + i s)
    pub n_dir: u8,
    pub min_re: MinRe,
    pub rho: Rho,
}

impl<const B: usize> DssC<'_, B> {
    /// the operand's real part into the log of the reciprocal in the slot
    fn log_re<T: Lane>(&self, slot: usize, x: &CF<T, B>) {
        self.min_re.note(slot, if self.mutate == CX_MUT_LOG_IM { &x.im } else { &x.re });
        if self.mutate == CX_MUT_LOG_IM {
            self.rho.note(slot, &x.im, &x.re);
        } else {
            self.rho.note(slot, &x.re, &x.im);
        }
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
        let n = dim::<T, B>(self.ctx);
        let im = T::P::from_dd(self.n_im);
        if self.n_dir == 1 {
            let n0 = T::P::from_dd(self.ctx.n);
            CP { re: n0, im: im + (n - n0) }
        } else {
            CP { re: n, im }
        }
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
    let [a2r, q2r, gr, hr, pthr, mthr, wwr, vvr, uqr, psr, pdr, gsr, gdr, jpr, jmr, a2i, q2i, gi, hi, pthi, mthi, wwi, vvi, uqi, psi, pdi, gsi, gdi, jpi, jmi] =
        &mut w.aux[..2 * N_AUX]
    else {
        unreachable!("thirty scratch series")
    };
    let n = d.dimc::<T>();
    let n1 = n - CP::one();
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
        set!(a2r, a2i, k, ccs_sq(s!(ar, ai), k));
        set!(q2r, q2i, k, ccs_sq(s!(pr, pi), k) + ccs_sq(s!(mr, mi), k));
        set!(gr, gi, k, (ccs(s!(cr, ci), s!(a2r, a2i), k) - at!(cr, ci, k)).mulp(n1));
        set!(uqr, uqi, k, at!(q2r, q2i, k) - at!(a2r, a2i, k).mulp(n1));
        set!(hr, hi, k, ccs(s!(ar, ai), s!(uqr, uqi), k) + at!(ar, ai, k).mulp(n1));
        set!(pthr, pthi, k, dtau_c(ctx, &at!(pr, pi, k), om));
        set!(mthr, mthi, k, dtau_c(ctx, &at!(mr, mi, k), om));
        let mut xp = at!(pthr, pthi, k).muls(x0d);
        let mut xm = at!(mthr, mthi, k).muls(x0d);
        if k > 0 {
            xp = xp + at!(pthr, pthi, k - 1);
            xm = xm + at!(mthr, mthi, k - 1);
        }
        let n1g = if d.mutate == CX_MUT_CONJ_N { n1.conj() } else { n1 };
        set!(psr, psi, k, at!(pr, pi, k) + at!(mr, mi, k));
        set!(pdr, pdi, k, at!(pr, pi, k) - at!(mr, mi, k));
        set!(gsr, gsi, k, at!(gr, gi, k) + at!(cr, ci, k).mulp(n1g));
        set!(gdr, gdi, k, at!(gr, gi, k) - at!(cr, ci, k));
        let mut gp = ccs(s!(gsr, gsi), s!(psr, psi), k);
        if d.mutate == CX_MUT_DROP_IM {
            gp.im = cs(&gsr[..], &psi[..], k);
        }
        if d.mutate == CX_MUT_ULP && k == 3 {
            gp.re = gp.re.mulf(1.0 + f64::EPSILON);
        }
        let s = gp - (xp - xm);
        let dd = ccs(s!(gdr, gdi), s!(pdr, pdi), k) - (xp + xm);
        let rp = (dd + s).mul_pwr2(0.5);
        let rm = (dd - s).mul_pwr2(0.5);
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
            (ccs_range(s!(wwr, wwi), s!(jpr, jpi), k + 1, 1, k), ccs_range(s!(vvr, vvi), s!(jmr, jmi), k + 1, 1, k))
        } else {
            (CF::zero(), CF::zero())
        };
        set!(jpr, jpi, k + 1, (rp - sp) * iw0);
        set!(jmr, jmi, k + 1, (rm - sm) * iv0);
        set!(pr, pi, k + 1, at!(jpr, jpi, k + 1).muls(ik1));
        set!(mr, mi, k + 1, at!(jmr, jmi, k + 1).muls(ik1));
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
    let mut uq = pp.clone();
    aa.set(0, CF::re_splat(DD::ONE));
    cc.set(0, *c0);
    pp.set(1, p1.mul_pwr2(sig));
    mm.set(1, -pp.at(1));
    a2.set(0, aa.at(0) * aa.at(0));
    let invc = cc.at(0).recip();
    for k in 2..=kmax {
        let kf = k as f64;
        q2.set(k, ccs_sq(pp.v(), k) + ccs_sq(mm.v(), k)); // pp[k], mm[k] still 0
        a2.set(k, ccs_sq(aa.v(), k)); // aa[k] still 0
        uq.set(k, q2.at(k) - a2.at(k).mulp(n1)); // a2[k] still without a_k
        let s = ccs_range(aa.v(), uq.v(), k, 0, k - 1);
        aa.set(k, s.mul_pwr2(0.5).mulp(CP::one() / (CP::from_f64(kf) + n1)));
        a2.set(k, a2.at(k) + aa.at(k).mul_pwr2(2.0));
        uq.set(k, q2.at(k) - a2.at(k).mulp(n1));
        cc.set(k, ccs_range(cc.v(), a2.v(), k, 0, k - 1).mulp(n1 * CP::from_dd(recip_int(k))));
        let dp = dtau_c(ctx, &pp.at(k - 1), om).mul_pwr2(sig);
        let dm = dtau_c(ctx, &mm.at(k - 1), om).mul_pwr2(sig);
        // p_0 and p_k are zero, so the x p' and x c' p terms are k - 1 times these sums
        let cp = ccs_range(cc.v(), pp.v(), k, 1, k - 1);
        let cm = ccs_range(cc.v(), mm.v(), k, 1, k - 1);
        let xpx = pp.at(k - 1).mulf(kf - 1.0).mul_pwr2(sig);
        let xmx = mm.at(k - 1).mulf(kf - 1.0).mul_pwr2(sig);
        let cpm = cp + cm;
        let r3 = ((dp + xpx) - cp.mulf(kf - 1.0)) - cpm.mulp(nh);
        let r4 = ((dm + xmx) + cm.mulf(kf - 1.0)) + cpm.mulp(nh);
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
/// n and Delta (multishoot's `series_lus_c`); the solves' settings follow the context (`set_solve_c`).
pub fn horizon_lus_c<const B: usize>(ctx: &Ctx<B>, n: CP<DD>, a0: &CF<DV, B>, delta: CP<DD>, par: bool, mutate: u8) -> Result<Vec<PeriodicLuC>, String> {
    let m = Ctx::<B>::M;
    let omega = CP::from_dd(DD::TWO_PI) / delta;
    let n1 = n - CP::one();
    // c1 = (n - 1)(1 - a_h^2), per point
    let a2 = *a0 * *a0;
    let t = CF::<DV, B> { re: Fl::splat(DD::ONE) - a2.re, im: -a2.im };
    let c1 = t.mulc(n1);
    let c1s: Vec<CP<DD>> = (0..m).map(|i| CP { re: c1.re.get(i), im: c1.im.get(i) }).collect();
    let nh = n.mul_f(0.5);
    let kappa = |kk: usize| -> [Vec<DD>; 2] {
        let k: Vec<CP<DD>> = c1s.iter().map(|&c| (c + CP::one()).mul_f(kk as f64) + c + CP::one() - nh).collect();
        [k.iter().map(|c| c.re).collect(), k.iter().map(|c| c.im).collect()]
    };
    let control = match mutate {
        CX_MUT_SOLVE_CONJ => Control::ComplexConjugate,
        CX_MUT_FACTOR_SIGN => Control::ComplexBlockSign,
        CX_MUT_FACTOR_KAPPA => Control::ComplexKappaImag,
        CX_MUT_SOLVE_COUPLING => Control::PeriodicCoupling,
        _ => Control::None,
    };
    let mut lus = if matches!(control, Control::ComplexBlockSign | Control::ComplexKappaImag) {
        // these two act in the factors, which `series_lus_c` forms without a control
        (0..=ctx.ks)
            .map(|kk| {
                let k = kappa(kk);
                PeriodicLuC::factor_controlled(&ctx.d, [omega.re, omega.im], [&k[0], &k[1]], control)
            })
            .collect::<Result<Vec<_>, _>>()?
    } else {
        series_lus_c(&ctx.d, [omega.re, omega.im], ctx.ks, kappa, par)?
    };
    for lu in &mut lus {
        set_solve_c(ctx, lu);
        if control != Control::None && !matches!(control, Control::ComplexBlockSign | Control::ComplexKappaImag) {
            lu.set_control(control);
        }
    }
    Ok(lus)
}

/// The settings of the horizon factors from the context, as `model::set_solve` at rate zero
fn set_solve_c<const B: usize>(ctx: &Ctx<B>, lu: &mut PeriodicLuC) {
    lu.refine = match ctx.mutate {
        QD_MUT_NOREFINE => Refine { qd: 0, od: 0 },
        QD_MUT_REFINE4 => Refine { qd: 4, od: 8 },
        _ => Refine { qd: QD_REFINE, od: OD_REFINE },
    };
    lu.f64_dd = ctx.f64_dd & crate::model::HDD_SOLVE != 0;
}

/// (omega D + diag kappa) f = r by the horizon factors of order kk (`PeriodicLuC::solve`): refined on the quad- and
/// octo-double lanes, a tangent's system differentiated, a jet's orders in turn. Under Ctx::mutate 3 the f64 tangents
/// leave out the derivative of the system (`Control::PeriodicCoupling`).
fn csolve<T: Lane, const B: usize>(ctx: &Ctx<B>, lu: &PeriodicLuC, kappa: &CF<T, B>, rhs: &CF<T, B>, om: &CT<T>) -> CF<T, B> {
    let d = DOp { d: &ctx.d, c: ctx.dc.as_ref(), team: None };
    let f = if T::TAN_F64 && ctx.mutate == F64_MUT_COUPLING {
        let mut lu = lu.clone();
        lu.set_control(Control::PeriodicCoupling);
        lu.solve(&d, [om.re, om.im], &[kappa.re, kappa.im], &[rhs.re, rhs.im])
    } else {
        lu.solve(&d, [om.re, om.im], &[kappa.re, kappa.im], &[rhs.re, rhs.im])
    };
    CF { re: f[0], im: f[1] }
}

/// `horizon_series` on the doubled fields (rate zero, no tail, a in a not alpha): entry kk is c_kk sigma^kk
pub fn horizon_series_c<T: Lane, const B: usize>(d: &DssC<'_, B>, lus: &[PeriodicLuC], m0: &CF<T, B>, a0: &CF<T, B>, om: &CT<T>) -> [CS<T, B>; 4] {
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
    let mut vs = pp.clone();
    let mut vd = pp.clone();
    let mut pd = pp.clone();
    let mut uq = pp.clone();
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
        pd.set(kk, pp.at(kk) - mm.at(kk));
        vs.set(kk, vv.at(kk) + cc.at(kk));
        vd.set(kk, vv.at(kk) - cc.at(kk).mulp(n1));
        let (s, dd) = (ccs(vs.v(), pd.v(), kk), ccs(vd.v(), pm.v(), kk));
        let (rs, ms) = ((s + dd).mul_pwr2(0.5), (s - dd).mul_pwr2(0.5));
        let wpu = ccs_w(pp.v(), ww.v(), kk + 1, 0, kk, |i| i as f64).mul_pwr2(isig);
        let tau = if kk >= 1 { -dp.at(kk - 1).mul_pwr2(sig) } else { CF::zero() };
        let r = (tau - wpu) + rs;
        // kappa takes the unscaled first-order coefficient, as the factors do
        let c1 = cc.at(1).mul_pwr2(isig);
        let kappa = ((c1 + one).mulf(kf) + c1 + one).addp(-nh);
        let f = csolve(ctx, &lus[kk], &kappa, &(-r), om);
        pp.set(kk, f);
        dp.set(kk, dtau_c(ctx, &pp.at(kk), om));
        pm.set(kk, pp.at(kk) + mm.at(kk));
        pd.set(kk, pp.at(kk) - mm.at(kk));
        q2.set(kk, ccs_sq(pp.v(), kk) + ccs_sq(mm.v(), kk));
        if kk == ks {
            last = kk;
            break;
        }
        uq.set(kk, q2.at(kk) - a2.at(kk).mulp(n1));
        let ag = ccs(aa.v(), uq.v(), kk) + aa.at(kk).mulp(n1);
        aa.set(kk + 1, mul_recip_c(ctx, aa.at(kk).mulf(kf) - ag.mulf(0.5), kk + 1).mul_pwr2(sig));
        a2.set(kk + 1, ccs_sq(aa.v(), kk + 1));
        let tau = if kk >= 1 { dm.at(kk) - dm.at(kk - 1).mul_pwr2(sig) } else { dm.at(kk) };
        let zmu = ccs_w(mm.v(), zc.v(), kk + 1, 0, kk, |i| i as f64).mul_pwr2(isig);
        let rest = ((tau - zmu) + ms) + pp.at(kk).mulp(nh);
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
    pub lus: Vec<PeriodicLuC>,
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
        Ok(CPrep { lus: horizon_lus_c(ctx, n, &CF { re: ar, im: ai }, delta, true, self.mutate)? })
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
        self.shooting_cd(n_im, mutate, 0)
    }

    /// `shooting_c` whose jets run in D along the real (n_dir 0) or the imaginary (1) direction
    pub fn shooting_cd(&self, n_im: DD, mutate: u8, n_dir: u8) -> Shooting<DssC<'_, B>, B> {
        let mut s = Shooting::new(DssC { ctx: self, n_im, mutate, n_dir, min_re: MinRe::new(), rho: Rho::new() }, self.nodes.clone(), self.kt);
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

/// The coefficients of orders 0..nout-1 of the doubled residual along a jet in D (real or imaginary direction n_dir)
/// with the state's coefficients zs (each (hi, lo)); an absent z_k is zero, as `model::residual_jet`.
pub fn residual_jet_c<const N: usize, const B: usize>(
    ctx: &Ctx<B>,
    n_im: DD,
    n_dir: u8,
    zs: &[(&[f64], &[f64])],
    par: bool,
    nout: usize,
    mutate: u8,
) -> Result<Vec<(Vec<f64>, Vec<f64>)>, String> {
    let zp: Vec<Vec<&[f64]>> = zs.iter().map(|&(h, l)| vec![h, l]).collect();
    let f = ctx.shooting_cd(n_im, mutate, n_dir).residual_jet::<Double, N>(&zp, par, nout)?;
    Ok(f.iter().map(|v| v.iter().map(|x| (x.hi, x.lo)).unzip()).collect())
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

/// `residual_c`, the smallest |re| and the largest |im| / |re| of the three reciprocals' operands in the evaluation
#[allow(clippy::type_complexity)]
pub fn residual_c_rho<const B: usize>(
    ctx: &Ctx<B>,
    n_im: DD,
    zh: &[f64],
    zl: &[f64],
    par: bool,
    mutate: u8,
) -> Result<((Vec<f64>, Vec<f64>), [f64; 3], [f64; 3]), String> {
    let sh = ctx.shooting_c(n_im, mutate);
    let f = sh.residual::<Double>(&[zh, zl], par)?;
    Ok((f.iter().map(|v| (v.hi, v.lo)).unzip(), sh.eq.min_re.get(), sh.eq.rho.get()))
}

/// The exact Jacobian of the doubled residual by forward-mode duals, column-major with leading dimension ld_for(L):
/// (hi, lo, ld), as `model::jacobian`
pub fn jacobian_c<const B: usize>(ctx: &Ctx<B>, n_im: DD, zh: &[f64], zl: &[f64], par: bool, mutate: u8) -> Result<(Vec<f64>, Vec<f64>, usize), String> {
    let (mut c, ld) = ctx.shooting_c(n_im, mutate).jacobian::<Double>(&[zh, zl], par)?;
    let jl = c.pop().expect("two parts");
    let jh = c.pop().expect("two parts");
    Ok((jh, jl, ld))
}

/// `jacobian_block_c`'s deliberate breakage beyond model's `MUT_PIVOT` and `MUT_LINK`: the second phase row dropped
/// (the system has 2 globals and 1 extra row, which multishoot refuses)
pub const BMUT_DROP_ROW: u8 = 3;
/// the second phase row's terms on the indices M + i of the centre block instead of 2M + i (the staircase side only)
pub const BMUT_PHASE_INDEX: u8 = 4;
/// one row of the middle block scaled by 1 + `fault` in the filled matrix before it is factored (an input fault through
/// multishoot's `row_scale`; the residual and the right-hand sides stay as they are, so the factor is wrong by `fault`)
pub const BMUT_ROW_SCALE: u8 = 5;

/// The f64 Jacobian of the doubled system built and factored in staircase storage (multishoot's `jacobian_staircase`,
/// multidouble's `StaircaseLu`): the two globals (Re Delta, Im Delta) are copied into every block with two link rows
/// per step, and the two phase rows lie on the centre block. Its entries are those of `jacobian_f64`'s dense matrix.
/// mutate: `MUT_PIVOT`, `MUT_LINK`, `BMUT_DROP_ROW`, `BMUT_PHASE_INDEX`, `BMUT_ROW_SCALE` (controls; `fault` is the last one's s).
#[allow(clippy::too_many_arguments)]
pub fn jacobian_block_c<T: Lane, const B: usize>(ctx: &Ctx<B>, n_im: DD, zh: &[f64], zl: &[f64], par: bool, mutate: u8, fault: f64) -> Result<StaircaseLu, String> {
    if ctx.freeze.is_some() {
        return Err("block storage does not support the frozen-harmonics layout (kfreeze)".into());
    }
    if !T::TAN_F64 {
        return Err("block storage is for the f64 Jacobian only".into());
    }
    let mut sh = ctx.shooting_c(n_im, 0);
    sh.set_control(match mutate {
        MUT_PIVOT => Control::StaircasePivot,
        MUT_LINK => Control::StaircaseLink,
        _ => Control::None,
    });
    let m = Ctx::<B>::M;
    match mutate {
        BMUT_DROP_ROW => {
            sh.extra.pop();
        }
        BMUT_PHASE_INDEX => sh.extra[1].terms = (0..m).map(|i| (m + i, ctx.phase.get(i))).collect(),
        BMUT_ROW_SCALE => {
            let r = sh.row_block(sh.k() / 2) + <DssC<'_, B> as Equations<B>>::NF * m / 2;
            sh.row_scale = vec![1.0; sh.len()];
            sh.row_scale[r] = 1.0 + fault;
        }
        _ => {}
    }
    sh.jacobian_staircase::<T>(&[zh, zl], par)
}

/// The doubled staircase layout: the column groups, the number of globals NG, the rows of a block's buffer (NG extra
/// rows, then the block's NF M) and the unknown each column of block b stands for (the parameter copies stand for the
/// global)
struct StairLayout {
    groups: Vec<ColumnGroup>,
    ng: usize,
    og: usize,
    ld: usize,
    nfm: usize,
}

impl StairLayout {
    fn of<const B: usize>(sh: &Shooting<DssC<'_, B>, B>) -> Result<StairLayout, String> {
        let (m, ng) = (Ctx::<B>::M, <DssC<'_, B> as Equations<B>>::NG);
        if !sh.is_square() || ng == 0 || sh.extra.len() != ng {
            return Err("staircase blocks: a square system with as many extra rows as globals".into());
        }
        let nf = <DssC<'_, B> as Equations<B>>::NF;
        let mut groups = vec![ColumnGroup { param: false, zoff: 0, zlen: <DssC<'_, B> as Equations<B>>::NL * m }];
        for t in 0..sh.k() {
            groups.push(ColumnGroup { param: true, zoff: sh.off_node(t), zlen: nf * m });
        }
        groups.push(ColumnGroup { param: true, zoff: sh.off_right(), zlen: <DssC<'_, B> as Equations<B>>::NR * m });
        Ok(StairLayout { groups, ng, og: sh.off_global(), ld: ng + nf * m, nfm: nf * m })
    }

    /// the unknown of each column of block b: group b's columns, then group b + 1's
    fn colz(&self, b: usize) -> Vec<usize> {
        let mut z = Vec::new();
        for g in &self.groups[b..b + 2] {
            if g.param {
                z.extend(self.og..self.og + self.ng);
            }
            z.extend(g.zoff..g.zoff + g.zlen);
        }
        z
    }

    /// the row of the system that row i of block b's buffer is, None for the extra rows' slots of b > 0
    fn row<const B: usize>(&self, sh: &Shooting<DssC<'_, B>, B>, b: usize, i: usize) -> Option<usize> {
        if i >= self.ng {
            Some(sh.row_block(b) + i - self.ng)
        } else if b == 0 {
            Some(sh.row_extra() + i)
        } else {
            None
        }
    }
}

/// The blocks that `jacobian_block_c` hands the staircase LU, before any factorization (the same entries as its fill,
/// without `row_scale`): block b is column-major with NG + NF M rows (the extra rows first, nonzero in block 0 only) by
/// the columns of its two groups, so that one set of columns serves several factorizations (`factor_blocks_c`).
pub fn staircase_blocks_c<T: Lane, const B: usize>(ctx: &Ctx<B>, n_im: DD, zh: &[f64], zl: &[f64], par: bool) -> Result<Vec<Vec<f64>>, String> {
    if ctx.freeze.is_some() {
        return Err("block storage does not support the frozen-harmonics layout (kfreeze)".into());
    }
    if !T::TAN_F64 {
        return Err("block storage is for the f64 Jacobian only".into());
    }
    let sh = ctx.shooting_c(n_im, 0);
    let z: [&[f64]; 2] = [zh, zl];
    sh.check_z::<Double>(&z)?;
    let lay = StairLayout::of(&sh)?;
    let (m, nf) = (Ctx::<B>::M, <DssC<'_, B> as Equations<B>>::NF);
    let (ng, og, ld) = (lay.ng, lay.og, lay.ld);
    let globals = og..og + ng;
    let groups = sh.f64_groups::<T>();
    let g = sh.globals::<Double>(&z);
    let prep = sh.eq.try_prepare(zh, zl)?;
    let cols: Vec<Vec<f64>> = map_items(&groups, par, |gr| sh.jac_columns_f64::<T>(&z, &g, &prep, gr)).into_iter().flatten().collect();
    let tasks: Vec<(usize, Seed)> = groups.into_iter().flatten().collect();
    let mut by_block: Vec<Vec<usize>> = vec![Vec::new(); sh.k() + 1];
    for (i, t) in tasks.iter().enumerate() {
        by_block[t.0].push(i);
    }
    let mut out = Vec::with_capacity(sh.k() + 1);
    for b in 0..sh.k() + 1 {
        let (p, q) = (lay.groups[b], lay.groups[b + 1]);
        let (np, nq) = (p.len_for(ng), q.len_for(ng));
        let pos = |zi: usize| -> Result<usize, String> {
            if globals.contains(&zi) {
                Ok(np + zi - og)
            } else if zi >= p.zoff && zi < p.zoff + p.zlen {
                Ok(np - p.zlen + zi - p.zoff)
            } else if zi >= q.zoff && zi < q.zoff + q.zlen {
                Ok(np + nq - q.zlen + zi - q.zoff)
            } else {
                Err(format!("staircase blocks: block {b}'s unknown {zi} outside its two groups"))
            }
        };
        let mut w = vec![0.0f64; ld * (np + nq)];
        for &i in &by_block[b] {
            let (seed, col) = (tasks[i].1, &cols[i]);
            for (jj, cj) in sh.seed_columns(b, seed).into_iter().enumerate() {
                let c = pos(cj)?;
                let rows: Vec<usize> = if let Seed::Points(_) = seed { (0..nf).map(|q| q * m + jj).collect() } else { (0..nf * m).collect() };
                for r in rows {
                    w[c * ld + ng + r] = col[r];
                }
            }
        }
        let t = sh.block_target(b);
        for r in 0..nf * m {
            w[pos(t + r)? * ld + ng + r] -= 1.0;
        }
        sh.project_f64_block(b, &mut w, ld, ng, np + nq, |zi| pos(zi).ok(), |_| None)?;
        if b == 0 {
            for (j, row) in sh.extra.iter().enumerate() {
                for &(i, wt) in &row.terms {
                    w[pos(i)? * ld + j] += wt.hi;
                }
            }
        }
        out.push(w);
    }
    Ok(out)
}

/// Block b of `staircase_blocks_c`'s matrix in double-double, (hi, lo) planes of the same layout, from one dd tangent
/// per column (`Shooting::jac_column::<Double>`, the evaluation of the dense `jacobian_c`): its entries are the dense
/// matrix's bit for bit. One block at a time, so that a long run can keep each block as it ends.
pub fn staircase_block_dd<const B: usize>(ctx: &Ctx<B>, n_im: DD, zh: &[f64], zl: &[f64], b: usize, par: bool) -> Result<(Vec<f64>, Vec<f64>), String> {
    if ctx.freeze.is_some() {
        return Err("block storage does not support the frozen-harmonics layout (kfreeze)".into());
    }
    let sh = ctx.shooting_c(n_im, 0);
    if !sh.projected.is_empty() {
        return Err("staircase_block_dd: projected rows are not formed in double-double here".into());
    }
    if b > sh.k() {
        return Err(format!("staircase_block_dd: no block {b}"));
    }
    let z: [&[f64]; 2] = [zh, zl];
    sh.check_z::<Double>(&z)?;
    let lay = StairLayout::of(&sh)?;
    let (m, nf) = (Ctx::<B>::M, <DssC<'_, B> as Equations<B>>::NF);
    let (ng, og, ld) = (lay.ng, lay.og, lay.ld);
    let globals = og..og + ng;
    let g = sh.globals::<Double>(&z);
    let prep = sh.eq.try_prepare(zh, zl)?;
    let tasks: Vec<(usize, Seed)> = sh.jac_tasks().into_iter().filter(|t| t.0 == b).collect();
    let cols: Vec<Vec<DD>> = map_items(&tasks, par, |t| sh.jac_column::<Double>(&z, &g, &prep, *t));
    let (p, q) = (lay.groups[b], lay.groups[b + 1]);
    let (np, nq) = (p.len_for(ng), q.len_for(ng));
    let pos = |zi: usize| -> Result<usize, String> {
        if globals.contains(&zi) {
            Ok(np + zi - og)
        } else if zi >= p.zoff && zi < p.zoff + p.zlen {
            Ok(np - p.zlen + zi - p.zoff)
        } else if zi >= q.zoff && zi < q.zoff + q.zlen {
            Ok(np + nq - q.zlen + zi - q.zoff)
        } else {
            Err(format!("staircase block: block {b}'s unknown {zi} outside its two groups"))
        }
    };
    let mut w = vec![DD { hi: 0.0, lo: 0.0 }; ld * (np + nq)];
    for (&(_, seed), col) in tasks.iter().zip(&cols) {
        for (jj, cj) in sh.seed_columns(b, seed).into_iter().enumerate() {
            let c = pos(cj)?;
            let rows: Vec<usize> = if let Seed::Points(_) = seed { (0..nf).map(|q| q * m + jj).collect() } else { (0..nf * m).collect() };
            for r in rows {
                w[c * ld + ng + r] = col[r];
            }
        }
    }
    let t = sh.block_target(b);
    for r in 0..nf * m {
        let e = &mut w[pos(t + r)? * ld + ng + r];
        *e = *e + DD { hi: -1.0, lo: 0.0 };
    }
    if b == 0 {
        for (j, row) in sh.extra.iter().enumerate() {
            for &(i, wt) in &row.terms {
                let e = &mut w[pos(i)? * ld + j];
                *e = *e + wt;
            }
        }
    }
    Ok(w.iter().map(|v| (v.hi, v.lo)).unzip())
}

/// Where each entry of the staircase blocks sits in the dense matrix: per block, the system row of each of its ld rows
/// (-1: none, the extra rows' slots of b > 0) and the unknown of each of its columns (-1: a copy of the globals in the
/// block's first group, whose entries are zero; the entries of the globals are in the second group's copies)
pub fn stair_map_c<const B: usize>(ctx: &Ctx<B>, n_im: DD) -> Result<Vec<(Vec<i64>, Vec<i64>)>, String> {
    let sh = ctx.shooting_c(n_im, 0);
    let lay = StairLayout::of(&sh)?;
    Ok((0..=sh.k())
        .map(|b| {
            let rows = (0..lay.ld).map(|i| lay.row(&sh, b, i).map_or(-1, |r| r as i64)).collect();
            let mut cols: Vec<i64> = lay.colz(b).into_iter().map(|z| z as i64).collect();
            if lay.groups[b].param {
                cols[..lay.ng].fill(-1);
            }
            (rows, cols)
        })
        .collect())
}

/// y = K z in double-double, K the matrix of `staircase_block_dd`'s blocks (hi and lo planes)
pub fn matvec_blocks_dd<const B: usize>(ctx: &Ctx<B>, n_im: DD, bh: &[Vec<f64>], bl: &[Vec<f64>], zh: &[f64], zl: &[f64]) -> Result<(Vec<f64>, Vec<f64>), String> {
    let sh = ctx.shooting_c(n_im, 0);
    let lay = StairLayout::of(&sh)?;
    if bh.len() != sh.k() + 1 || bl.len() != bh.len() || zh.len() != sh.len() || zl.len() != sh.len() {
        return Err("matvec_blocks_dd: the blocks or the vector do not fit the layout".into());
    }
    let mut y = vec![DD { hi: 0.0, lo: 0.0 }; sh.len()];
    for b in 0..bh.len() {
        let zs = lay.colz(b);
        if bh[b].len() != lay.ld * zs.len() || bl[b].len() != bh[b].len() {
            return Err(format!("matvec_blocks_dd: block {b} has {} entries for {} columns", bh[b].len(), zs.len()));
        }
        for (c, &z) in zs.iter().enumerate() {
            let zc = DD { hi: zh[z], lo: zl[z] };
            for i in 0..lay.ld {
                if let Some(r) = lay.row(&sh, b, i) {
                    y[r] = y[r] + DD { hi: bh[b][c * lay.ld + i], lo: bl[b][c * lay.ld + i] } * zc;
                }
            }
        }
    }
    Ok(y.iter().map(|v| (v.hi, v.lo)).unzip())
}

/// Power-of-two row and column scales (Ruiz: each pass divides by the square root of the largest entry, rounded to a
/// power of two, rows then columns) of the staircase blocks: (row scales by system row, column scales by unknown). The
/// scaled entries are the blocks' times these, exactly.
pub fn equilibrate_blocks_c<const B: usize>(ctx: &Ctx<B>, n_im: DD, blocks: &[Vec<f64>], iters: usize) -> Result<(Vec<f64>, Vec<f64>), String> {
    let sh = ctx.shooting_c(n_im, 0);
    let lay = StairLayout::of(&sh)?;
    let n = sh.len();
    let (mut rs, mut cs) = (vec![1.0f64; n], vec![1.0f64; n]);
    let zs: Vec<Vec<usize>> = (0..blocks.len()).map(|b| lay.colz(b)).collect();
    let step = |mx: f64| if mx > 0.0 { 2f64.powi(-((mx.log2() / 2.0).round() as i32)) } else { 1.0 };
    for _ in 0..iters {
        let mut rmax = vec![0.0f64; n];
        for (b, w) in blocks.iter().enumerate() {
            for (c, &z) in zs[b].iter().enumerate() {
                for i in 0..lay.ld {
                    if let Some(r) = lay.row(&sh, b, i) {
                        rmax[r] = rmax[r].max((w[c * lay.ld + i] * rs[r] * cs[z]).abs());
                    }
                }
            }
        }
        for (r, &mx) in rmax.iter().enumerate() {
            rs[r] *= step(mx);
        }
        let mut cmax = vec![0.0f64; n];
        for (b, w) in blocks.iter().enumerate() {
            for (c, &z) in zs[b].iter().enumerate() {
                for i in 0..lay.ld {
                    if let Some(r) = lay.row(&sh, b, i) {
                        cmax[z] = cmax[z].max((w[c * lay.ld + i] * rs[r] * cs[z]).abs());
                    }
                }
            }
        }
        for (z, &mx) in cmax.iter().enumerate() {
            cs[z] *= step(mx);
        }
    }
    Ok((rs, cs))
}

/// The staircase LU of `staircase_blocks_c`'s blocks times the row scales rs and the column scales cs (all ones: the
/// factors of `jacobian_block_c`)
pub fn factor_blocks_c<const B: usize>(ctx: &Ctx<B>, n_im: DD, blocks: &[Vec<f64>], rs: &[f64], cs: &[f64], par: bool) -> Result<StaircaseLu, String> {
    let sh = ctx.shooting_c(n_im, 0);
    let lay = StairLayout::of(&sh)?;
    if blocks.len() != sh.k() + 1 || rs.len() != sh.len() || cs.len() != sh.len() {
        return Err("factor_blocks_c: the blocks or the scales do not fit the layout".into());
    }
    let rblocks: Vec<(usize, usize)> = (0..=sh.k()).map(|b| (sh.row_block(b), lay.nfm)).collect();
    let (ng, og) = (lay.ng, lay.og);
    let zs: Vec<Vec<usize>> = (0..blocks.len()).map(|b| lay.colz(b)).collect();
    let fill = |b: usize, w: &mut [f64], ld: usize, r0: usize| -> Result<(), String> {
        let blk = &blocks[b];
        if blk.len() != lay.ld * zs[b].len() {
            return Err(format!("factor_blocks_c: block {b} has {} entries for {} columns", blk.len(), zs[b].len()));
        }
        for (c, &z) in zs[b].iter().enumerate() {
            for i in (if b == 0 { 0 } else { ng })..lay.ld {
                if let Some(r) = lay.row(&sh, b, i) {
                    w[c * ld + r0 + i - ng] = blk[c * lay.ld + i] * rs[r] * cs[z];
                }
            }
        }
        Ok(())
    };
    let irows0: Vec<usize> = (sh.row_extra()..sh.row_extra() + ng).collect();
    let iparams: Vec<usize> = (og..og + ng).collect();
    StaircaseLu::factor_params(sh.len(), lay.groups.clone(), &rblocks, &irows0, &iparams, fill, par, StaircaseControl::None)
}

/// The staircase LU in double-double of `staircase_block_dd`'s blocks (hi and lo planes). control: 0 none, 1 the middle
/// step's pivot times 1 + 1e-6, 2 the link rows replaced by p_s = 0, 3 the low parts of the factors dropped
pub fn factor_blocks_dd<const B: usize>(ctx: &Ctx<B>, n_im: DD, bh: &[Vec<f64>], bl: &[Vec<f64>], control: u8, par: bool) -> Result<StaircaseLu, String> {
    let sh = ctx.shooting_c(n_im, 0);
    let lay = StairLayout::of(&sh)?;
    if bh.len() != sh.k() + 1 || bl.len() != bh.len() {
        return Err("factor_blocks_dd: the blocks do not fit the layout".into());
    }
    let control = match control {
        0 => StaircaseControl::None,
        1 => StaircaseControl::Pivot,
        2 => StaircaseControl::Link,
        3 => StaircaseControl::Lo,
        c => return Err(format!("factor_blocks_dd: no control {c}")),
    };
    let rblocks: Vec<(usize, usize)> = (0..=sh.k()).map(|b| (sh.row_block(b), lay.nfm)).collect();
    let (ng, og) = (lay.ng, lay.og);
    let zs: Vec<Vec<usize>> = (0..bh.len()).map(|b| lay.colz(b)).collect();
    let fill = |b: usize, w: &mut [f64], wl: &mut [f64], ld: usize, r0: usize| -> Result<(), String> {
        if bh[b].len() != lay.ld * zs[b].len() || bl[b].len() != bh[b].len() {
            return Err(format!("factor_blocks_dd: block {b} has {} entries for {} columns", bh[b].len(), zs[b].len()));
        }
        for c in 0..zs[b].len() {
            for i in (if b == 0 { 0 } else { ng })..lay.ld {
                if lay.row(&sh, b, i).is_some() {
                    w[c * ld + r0 + i - ng] = bh[b][c * lay.ld + i];
                    wl[c * ld + r0 + i - ng] = bl[b][c * lay.ld + i];
                }
            }
        }
        Ok(())
    };
    let irows0: Vec<usize> = (sh.row_extra()..sh.row_extra() + ng).collect();
    let iparams: Vec<usize> = (og..og + ng).collect();
    StaircaseLu::factor_params_dd(sh.len(), lay.groups.clone(), &rblocks, &irows0, &iparams, fill, par, control)
}

/// y = K z in double-double, K the matrix of `staircase_blocks_c`'s blocks (f64 entries, as filled into the factor) and z
/// the unknowns: the product that the f64 factor and its refinement see, to compare with the jet's J z
pub fn matvec_blocks_c<const B: usize>(ctx: &Ctx<B>, n_im: DD, blocks: &[Vec<f64>], zh: &[f64], zl: &[f64]) -> Result<(Vec<f64>, Vec<f64>), String> {
    let sh = ctx.shooting_c(n_im, 0);
    let lay = StairLayout::of(&sh)?;
    if blocks.len() != sh.k() + 1 || zh.len() != sh.len() || zl.len() != sh.len() {
        return Err("matvec_blocks_c: the blocks or the vector do not fit the layout".into());
    }
    let mut y = vec![DD { hi: 0.0, lo: 0.0 }; sh.len()];
    for (b, blk) in blocks.iter().enumerate() {
        let zs = lay.colz(b);
        if blk.len() != lay.ld * zs.len() {
            return Err(format!("matvec_blocks_c: block {b} has {} entries for {} columns", blk.len(), zs.len()));
        }
        for (c, &z) in zs.iter().enumerate() {
            let zc = DD { hi: zh[z], lo: zl[z] };
            for i in 0..lay.ld {
                if let Some(r) = lay.row(&sh, b, i) {
                    y[r] = y[r] + DD { hi: blk[c * lay.ld + i], lo: 0.0 } * zc;
                }
            }
        }
    }
    Ok(y.iter().map(|v| (v.hi, v.lo)).unzip())
}

/// The Newton step of the doubled system, dz = -J^-1 F: (dz hi, dz lo, F hi, F lo), as `model::newton_in` at `Double`
#[allow(clippy::type_complexity)]
pub fn newton_c<const B: usize>(ctx: &Ctx<B>, n_im: DD, zh: &[f64], zl: &[f64], par: bool, mutate: u8) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>), String> {
    let st = ctx.shooting_c(n_im, mutate).newton_step::<Double>(&[zh, zl], par)?;
    let (mut dz, f) = (st.dz, st.f);
    let dl = dz.pop().expect("two parts");
    let dh = dz.pop().expect("two parts");
    Ok((dh, dl, f.iter().map(|v| v.hi).collect(), f.iter().map(|v| v.lo).collect()))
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
    use crate::lane::Fu;
    use crate::qd_residual::synth_b;
    use multidouble::jet::{OSeries, Series};
    use multidouble::native::Dtn;
    use multidouble::od::OD;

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

    /// the worst over the 8M-row blocks of the doubled residual (the two phase rows left out) of max|a - g| / max|g|,
    /// the difference formed in double-double (hi and lo separately) so that a 1e-25 bound can be read
    fn cblock_rel<const B: usize>(a: &(Vec<f64>, Vec<f64>), g: &(Vec<f64>, Vec<f64>)) -> f64 {
        let bs = 8 * Ctx::<B>::M;
        let nb = (a.0.len() - 2) / bs;
        let mut worst = 0.0f64;
        for b in 0..nb {
            let r = b * bs..(b + 1) * bs;
            let d = r.clone().map(|i| ((a.0[i] - g.0[i]) + (a.1[i] - g.1[i])).abs()).fold(0.0, f64::max);
            let sc = r.map(|i| g.0[i].abs()).fold(0.0, f64::max);
            worst = worst.max(if sc > 0.0 { d / sc } else if d == 0.0 { 0.0 } else { f64::INFINITY });
        }
        worst
    }

    /// i times a doubled residual vector: (re, im) -> (-im, re) in each 8M block
    fn times_i<const B: usize>(f: &(Vec<f64>, Vec<f64>)) -> (Vec<f64>, Vec<f64>) {
        let (m, l) = (Ctx::<B>::M, f.0.len());
        let (mut h, mut lo) = (f.0.clone(), f.1.clone());
        for b in 0..(l - 2) / (8 * m) {
            for r in 0..4 * m {
                let (re, im) = (8 * m * b + r, 8 * m * b + 4 * m + r);
                (h[re], lo[re]) = (-f.0[im], -f.1[im]);
                (h[im], lo[im]) = (f.0[re], f.1[re]);
            }
        }
        (h, lo)
    }

    /// order 1 of the doubled residual along the jet in D, real and imaginary direction: the imaginary one must be i
    /// times the real one (Cauchy-Riemann), by the exact jets
    fn p2b<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], mutate: u8) -> f64 {
        let (ch, cl) = complex_state(ctx, zh, zl);
        let zero = vec![0.0; ch.len()];
        let n_im = DD::from_f64(0.25);
        let jr = residual_jet_c::<2, B>(ctx, n_im, 0, &[(&ch, &cl), (&zero, &zero)], true, 2, mutate).unwrap();
        let ji = residual_jet_c::<2, B>(ctx, n_im, 1, &[(&ch, &cl), (&zero, &zero)], true, 2, mutate).unwrap();
        cblock_rel::<B>(&ji[1], &times_i::<B>(&jr[1]))
    }

    /// a - b of two double-double vectors with the error term kept: subtracting hi and lo apart leaves the f64 floor
    fn pair_minus(a: &(Vec<f64>, Vec<f64>), b: &(Vec<f64>, Vec<f64>)) -> (Vec<f64>, Vec<f64>) {
        let (mut h, mut l) = (a.0.clone(), a.1.clone());
        for i in 0..h.len() {
            let (x, y) = (a.0[i], -b.0[i]);
            let sm = x + y;
            let bb = sm - x;
            let e = (x - (sm - bb)) + (y - bb) + (a.1[i] - b.1[i]);
            h[i] = sm + e;
            l[i] = e - (h[i] - sm);
        }
        (h, l)
    }

    /// the Delta part of order 1 of the doubled residual along the jet in D: z_1 = the unit vector of Delta_im against that of Delta_re,
    /// where omega carries its series; the Delta_im response must be i times the Delta_re one
    fn p2d<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], mutate: u8) -> f64 {
        let (ch, cl) = complex_state(ctx, zh, zl);
        let l = ch.len();
        let (mut er, mut ei) = (vec![0.0; l], vec![0.0; l]);
        er[l - 2] = 1.0;
        ei[l - 1] = 1.0;
        let zero = vec![0.0; l];
        let n_im = DD::from_f64(0.25);
        let j0 = residual_jet_c::<2, B>(ctx, n_im, 0, &[(&ch, &cl), (&zero, &zero)], true, 2, mutate).unwrap();
        let jr = residual_jet_c::<2, B>(ctx, n_im, 0, &[(&ch, &cl), (&er, &zero)], true, 2, mutate).unwrap();
        let ji = residual_jet_c::<2, B>(ctx, n_im, 0, &[(&ch, &cl), (&ei, &zero)], true, 2, mutate).unwrap();
        // the jet runs in D too, so order 1 is J z_1 + dF/dD; the zero-seed jet is the second term
        let minus = |a: &(Vec<f64>, Vec<f64>)| pair_minus(a, &j0[1]);
        cblock_rel::<B>(&minus(&ji[1]), &times_i::<B>(&minus(&jr[1])))
    }

    /// the Delta_re part of order 1 of the doubled residual along the jet, against the central difference of `residual_c`
    /// in Delta_re (the value route re-forms the horizon factors at Delta +- h, the jet differentiates through omega):
    /// the worst block relative defect
    fn p2e<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], h: f64, mutate: u8) -> f64 {
        let (ch, cl) = complex_state(ctx, zh, zl);
        let l = ch.len();
        let (mut er, zero) = (vec![0.0; l], vec![0.0; l]);
        er[l - 2] = 1.0;
        let n_im = DD::from_f64(0.25);
        let j0 = residual_jet_c::<2, B>(ctx, n_im, 0, &[(&ch, &cl), (&zero, &zero)], true, 2, mutate).unwrap();
        let jr = residual_jet_c::<2, B>(ctx, n_im, 0, &[(&ch, &cl), (&er, &zero)], true, 2, mutate).unwrap();
        let jet = pair_minus(&jr[1], &j0[1]);
        // the step is exactly h in double-double: two-sum of the hi part, the error into lo
        let at = |s: f64| {
            let (mut zh2, mut zl2) = (ch.clone(), cl.clone());
            let (x, sm) = (zh2[l - 2], zh2[l - 2] + s);
            let bb = sm - x;
            let e = (x - (sm - bb)) + (s - bb) + zl2[l - 2];
            zh2[l - 2] = sm + e;
            zl2[l - 2] = e - (zh2[l - 2] - sm);
            residual_c(ctx, n_im, &zh2, &zl2, true, mutate).unwrap()
        };
        let d = pair_minus(&at(h), &at(-h));
        let fd = (d.0.iter().map(|x| x / (2.0 * h)).collect(), d.1.iter().map(|x| x / (2.0 * h)).collect());
        cblock_rel::<B>(&jet, &fd)
    }

    /// per 8M block, the largest |hi + lo| of a doubled vector
    fn block_max<const B: usize>(v: &(Vec<f64>, Vec<f64>)) -> Vec<f64> {
        let bs = 8 * Ctx::<B>::M;
        (0..(v.0.len() - 2) / bs)
            .map(|b| (b * bs..(b + 1) * bs).map(|i| (v.0[i] + v.1[i]).abs()).fold(0.0, f64::max))
            .collect()
    }

    fn fmt_blocks(v: &[f64]) -> String {
        v.iter().enumerate().map(|(b, x)| format!(" {b}:{x:.1e}")).collect()
    }

    /// what P2d combines, per mutation: the norms of the pieces and their change against the clean run, the defect
    /// I - i R, and R against the central difference of the residual in Delta_re (diagnostic of D1, not a check)
    #[test]
    #[ignore]
    fn p2d_pieces() {
        let (ctx, zh, zl) = synth_b::<12>();
        let (ch, cl) = complex_state(&ctx, &zh, &zl);
        let l = ch.len();
        let (mut er, mut ei) = (vec![0.0; l], vec![0.0; l]);
        er[l - 2] = 1.0;
        ei[l - 1] = 1.0;
        let zero = vec![0.0; l];
        let n_im = DD::from_f64(0.25);
        let pieces = |mu: u8| {
            let j0 = residual_jet_c::<2, 12>(&ctx, n_im, 0, &[(&ch, &cl), (&zero, &zero)], true, 2, mu).unwrap();
            let jr = residual_jet_c::<2, 12>(&ctx, n_im, 0, &[(&ch, &cl), (&er, &zero)], true, 2, mu).unwrap();
            let ji = residual_jet_c::<2, 12>(&ctx, n_im, 0, &[(&ch, &cl), (&ei, &zero)], true, 2, mu).unwrap();
            (j0[1].clone(), pair_minus(&jr[1], &j0[1]), pair_minus(&ji[1], &j0[1]))
        };
        let (c0, cr, ci) = pieces(0);
        println!("D1 clean |P0|{}", fmt_blocks(&block_max::<12>(&c0)));
        println!("D1 clean |R |{}", fmt_blocks(&block_max::<12>(&cr)));
        println!("D1 clean |I |{}", fmt_blocks(&block_max::<12>(&ci)));
        let rel = |a: &(Vec<f64>, Vec<f64>), c: &(Vec<f64>, Vec<f64>)| {
            let (d, n) = (block_max::<12>(&pair_minus(a, c)), block_max::<12>(c));
            d.iter().zip(&n).map(|(d, n)| if *n > 0.0 { d / n } else if *d == 0.0 { 0.0 } else { f64::INFINITY }).collect::<Vec<f64>>()
        };
        for (mu, name) in [
            (0, "clean"),
            (CX_MUT_SOLVE_CONJ, "ComplexConjugate"),
            (CX_MUT_FACTOR_SIGN, "ComplexBlockSign"),
            (CX_MUT_FACTOR_KAPPA, "ComplexKappaImag"),
            (CX_MUT_SOLVE_COUPLING, "PeriodicCoupling"),
        ] {
            let (p0, r, i) = pieces(mu);
            println!("D1 {name}: change of P0{}", fmt_blocks(&rel(&p0, &c0)));
            println!("D1 {name}: change of R {}", fmt_blocks(&rel(&r, &cr)));
            println!("D1 {name}: change of I {}", fmt_blocks(&rel(&i, &ci)));
            let defect = pair_minus(&i, &times_i::<12>(&r));
            let (d, n) = (block_max::<12>(&defect), block_max::<12>(&r));
            let e: Vec<f64> = d.iter().zip(&n).map(|(d, n)| if *n > 0.0 { d / n } else { 0.0 }).collect();
            println!("D1 {name}: defect I - iR rel to |R|{}", fmt_blocks(&e));
            let fd = |h: f64| {
                let at = |s: f64| {
                    let mut w = ch.clone();
                    w[l - 2] += s;
                    residual_c(&ctx, n_im, &w, &cl, true, mu).unwrap()
                };
                let (fp, fm) = (at(h), at(-h));
                let mut d = pair_minus(&fp, &fm);
                for v in d.0.iter_mut().chain(d.1.iter_mut()) {
                    *v /= 2.0 * h;
                }
                let e = block_max::<12>(&pair_minus(&r, &d));
                let n = block_max::<12>(&r);
                e.iter().zip(&n).map(|(e, n)| if *n > 0.0 { e / n } else { 0.0 }).collect::<Vec<f64>>()
            };
            println!("D1 {name}: R vs central difference in Re Delta, h 1e-4{}", fmt_blocks(&fd(1e-4)));
            println!("D1 {name}: R vs central difference in Re Delta, h 5e-5{}", fmt_blocks(&fd(5e-5)));
        }
    }

    /// the complex jet along Delta_re at the lifted real state, against the real code's jet (the real parts must agree
    /// bit for bit, the imaginary parts be 0)
    #[test]
    #[ignore]
    fn p2d_real_limit() {
        let (ctx, zh, zl) = synth_b::<12>();
        let m = Ctx::<12>::M;
        let (ch, cl) = lift_state(&ctx, &zh, &zl);
        let (l, lc) = (zh.len(), ch.len());
        let (mut u, mut uc) = (vec![0.0; l], vec![0.0; lc]);
        u[l - 1] = 1.0;
        uc[lc - 2] = 1.0;
        let (z, zc) = (vec![0.0; l], vec![0.0; lc]);
        let jr = crate::model::residual_jet::<2, 12>(&ctx, &[(&zh, &zl), (&u, &z)], true, 2).unwrap();
        let jc = residual_jet_c::<2, 12>(&ctx, DD::ZERO, 0, &[(&ch, &cl), (&uc, &zc)], true, 2, 0).unwrap();
        let mut row = String::new();
        let (mut worst_re, mut worst_im, mut norm) = (0.0f64, 0.0f64, 0.0f64);
        for i in 0..l {
            let (re, im) = row_c(m, l, i);
            let d = (jc[1].0[re] - jr[1].0[i]).abs() + (jc[1].1[re] - jr[1].1[i]).abs();
            worst_re = worst_re.max(d);
            worst_im = worst_im.max(jc[1].0[im].abs());
            norm = norm.max(jr[1].0[i].abs());
            if i % (4 * m) == 4 * m - 1 {
                row += &format!(" {}:{:.1e}", i / (4 * m), worst_re / norm.max(1e-300));
            }
        }
        println!("P2d real limit: |jet| max {norm:.3e}, worst |re diff| {worst_re:.3e}, worst |im| {worst_im:.3e}; running re diff per block{row}");
    }

    #[test]
    fn p2d_synth() {
        let (ctx, zh, zl) = synth_b::<12>();
        let e0 = p2d(&ctx, &zh, &zl, 0);
        println!("F1 P2d CR in Delta (exact jets): worst block rel {e0:.3e}");
        assert!(e0 < 1e-25, "P2d");
        let e5 = p2d(&ctx, &zh, &zl, CX_MUT_OMEGA_IM);
        println!("F1 P2d C5 (omega's imaginary sign): worst block rel {e5:.3e}");
        assert!(e5 > 1e-25, "C5 must fail P2d");
    }

    /// P2e: clean, the defect falls as h^2 and sits below 1e-12 at h = 2^-27 and 2^-28 (powers of two, so that dividing
    /// by 2h is exact); the three controls the other checks do not see in Delta (coupling, block sign, conjugate) must
    /// fail it by size, with a defect flat in h; KappaImag is its blind spot
    #[test]
    fn p2e_synth() {
        let (ctx, zh, zl) = synth_b::<12>();
        let (h1, h2) = (2f64.powi(-27), 2f64.powi(-28));
        let (e1, e2) = (p2e(&ctx, &zh, &zl, h1, 0), p2e(&ctx, &zh, &zl, h2, 0));
        println!("F1 P2e Delta jet vs central difference: h={h1:e} {e1:.3e}, h={h2:e} {e2:.3e}, ratio {:.3}", e1 / e2);
        assert!(e1 < 1e-12 && e2 < 1e-12 && e1 / e2 > 3.5 && e1 / e2 < 4.5, "P2e");
        for (c, name, fires) in [
            (CX_MUT_SOLVE_COUPLING, "PeriodicCoupling", true),
            (CX_MUT_FACTOR_SIGN, "ComplexBlockSign", true),
            (CX_MUT_SOLVE_CONJ, "ComplexConjugate", true),
            (CX_MUT_FACTOR_KAPPA, "ComplexKappaImag", false),
        ] {
            let (f1, f2) = (p2e(&ctx, &zh, &zl, h1, c), p2e(&ctx, &zh, &zl, h2, c));
            let pass = f1 < 1e-12 && f2 < 1e-12 && f1 / f2 > 3.5 && f1 / f2 < 4.5;
            println!("F1 P2e {name}: h={h1:e} {f1:.3e}, h={h2:e} {f2:.3e}, ratio {:.3}, pass rule {pass}", f1 / f2);
            if fires {
                assert!(!pass && f1 > 1e-12 && f2 > 1e-12 && f1 / f2 < 2.0, "{name} must fail P2e by size, flat in h");
            }
        }
    }

    /// the state with unknown j moved by s (exactly, in double-double: a two-sum of the hi part, the error into lo)
    fn bumped(ch: &[f64], cl: &[f64], j: usize, s: f64) -> (Vec<f64>, Vec<f64>) {
        let (mut zh, mut zl) = (ch.to_vec(), cl.to_vec());
        let (x, sm) = (zh[j], zh[j] + s);
        let bb = sm - x;
        let e = (x - (sm - bb)) + (s - bb) + zl[j];
        zh[j] = sm + e;
        zl[j] = e - (zh[j] - sm);
        (zh, zl)
    }

    /// the (re, im) index pairs of the complex unknowns of the doubled state, Delta last
    fn unknown_pairs<const B: usize>(ctx: &Ctx<B>) -> Vec<(usize, usize)> {
        let m = Ctx::<B>::M;
        let lay = LayoutC::of(ctx);
        let mut blocks = vec![(0, 2 * m)];
        blocks.extend((0..ctx.k()).map(|i| (lay.off_node(i), 4 * m)));
        blocks.push((lay.off_right(), 2 * m));
        let mut v: Vec<(usize, usize)> = blocks.into_iter().flat_map(|(s, n)| (s..s + n).map(move |j| (j, j + n))).collect();
        v.push((lay.len() - 2, lay.len() - 1));
        v
    }

    /// column j of a column-major Jacobian as a (hi, lo) pair
    fn jcol(j: &(Vec<f64>, Vec<f64>, usize), c: usize, len: usize) -> (Vec<f64>, Vec<f64>) {
        (j.0[c * j.2..c * j.2 + len].to_vec(), j.1[c * j.2..c * j.2 + len].to_vec())
    }

    /// J1: a sample of the Jacobian's columns against the central difference of `residual_c` in that unknown, for each h:
    /// the worst block relative defect over the sample
    fn j1<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], hs: &[f64], mutate: u8) -> Vec<f64> {
        let (ch, cl) = complex_state(ctx, zh, zl);
        let n_im = DD::from_f64(0.25);
        let l = ch.len();
        let jac = jacobian_c(ctx, n_im, &ch, &cl, true, mutate).unwrap();
        let pairs = unknown_pairs(ctx);
        let (np, lay) = (pairs.len(), LayoutC::of(ctx));
        let mut cols: Vec<usize> = [0, np / 5, np / 2, np - 12, np - 1].iter().flat_map(|&p| [pairs[p].0, pairs[p].1]).collect();
        for c in [lay.off_ah_re(), lay.off_ah_im(), l - 2, l - 1] {
            cols.push(c);
        }
        hs.iter()
            .map(|&h| {
                cols.iter()
                    .map(|&c| {
                        let at = |s: f64| {
                            let (a, b) = bumped(&ch, &cl, c, s);
                            residual_c(ctx, n_im, &a, &b, true, mutate).unwrap()
                        };
                        let d = pair_minus(&at(h), &at(-h));
                        let fd = (d.0.iter().map(|x| x / (2.0 * h)).collect(), d.1.iter().map(|x| x / (2.0 * h)).collect());
                        cblock_rel::<B>(&jcol(&jac, c, l), &fd)
                    })
                    .fold(0.0, f64::max)
            })
            .collect()
    }

    /// K1: the Re a_h and Im a_h columns of the Jacobian against the central difference of `residual_c`, per h, under `mutate`
    fn k1<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], hs: &[f64], mutate: u8) -> Vec<f64> {
        let (ch, cl) = complex_state(ctx, zh, zl);
        let n_im = DD::from_f64(0.25);
        let l = ch.len();
        let jac = jacobian_c(ctx, n_im, &ch, &cl, true, mutate).unwrap();
        let lay = LayoutC::of(ctx);
        hs.iter()
            .map(|&h| {
                [lay.off_ah_re(), lay.off_ah_im()]
                    .iter()
                    .map(|&c| {
                        let at = |s: f64| {
                            let (a, b) = bumped(&ch, &cl, c, s);
                            residual_c(ctx, n_im, &a, &b, true, mutate).unwrap()
                        };
                        let d = pair_minus(&at(h), &at(-h));
                        let fd = (d.0.iter().map(|x| x / (2.0 * h)).collect(), d.1.iter().map(|x| x / (2.0 * h)).collect());
                        cblock_rel::<B>(&jcol(&jac, c, l), &fd)
                    })
                    .fold(0.0, f64::max)
            })
            .collect()
    }

    #[test]
    fn k1_synth() {
        let (ctx, zh, zl) = synth_b::<12>();
        let hs = [2f64.powi(-27), 2f64.powi(-28)];
        let e = k1(&ctx, &zh, &zl, &hs, 0);
        println!("K1 a_h columns vs central difference: h={:e} {:.3e}, h={:e} {:.3e}, ratio {:.3}", hs[0], e[0], hs[1], e[1], e[0] / e[1]);
        assert!(e[0] < 1e-12 && e[1] < 1e-12 && e[0] / e[1] > 3.5 && e[0] / e[1] < 4.5, "K1 clean");
        let f = k1(&ctx, &zh, &zl, &hs, CX_MUT_FACTOR_KAPPA);
        println!("K1 control ComplexKappaImag: {:.3e}, {:.3e}, ratio {:.3}", f[0], f[1], f[0] / f[1]);
        assert!(f[0] > 1e-12 && f[1] > 1e-12, "ComplexKappaImag must fail K1 by size");
    }

    /// J2: column (im part of u) against i x column (re part of u) in every row but the two phase rows, over every complex
    /// unknown u: the worst block relative defect
    fn j2<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], mutate: u8) -> f64 {
        let (ch, cl) = complex_state(ctx, zh, zl);
        let l = ch.len();
        let jac = jacobian_c(ctx, DD::from_f64(0.25), &ch, &cl, true, mutate).unwrap();
        unknown_pairs(ctx)
            .iter()
            .map(|&(r, i)| cblock_rel::<B>(&jcol(&jac, i, l), &times_i::<B>(&jcol(&jac, r, l))))
            .fold(0.0, f64::max)
    }

    #[test]
    fn j1_synth() {
        let (ctx, zh, zl) = synth_b::<12>();
        let hs = [2f64.powi(-27), 2f64.powi(-28)];
        let e = j1(&ctx, &zh, &zl, &hs, 0);
        println!("F1 J1 columns vs central difference: h={:e} {:.3e}, h={:e} {:.3e}, ratio {:.3}", hs[0], e[0], hs[1], e[1], e[0] / e[1]);
        assert!(e[0] < 1e-12 && e[1] < 1e-12 && e[0] / e[1] > 3.5 && e[0] / e[1] < 4.5, "J1");
        let f = j1(&ctx, &zh, &zl, &hs, CX_MUT_SOLVE_COUPLING);
        println!("F1 J1 control PeriodicCoupling: {:.3e}, {:.3e}", f[0], f[1]);
        assert!(f[0] > 1e-12 && f[1] > 1e-12, "PeriodicCoupling must fail J1 by size");
    }

    #[test]
    fn j2_synth() {
        let (ctx, zh, zl) = synth_b::<12>();
        let e0 = j2(&ctx, &zh, &zl, 0);
        println!("F1 J2 Cauchy-Riemann of the Jacobian: worst block rel {e0:.3e}");
        assert!(e0 < 1e-25, "J2");
        for (c, name) in [(CX_MUT_SOLVE_CONJ, "ComplexConjugate"), (CX_MUT_DROP_IM, "C1")] {
            let e = j2(&ctx, &zh, &zl, c);
            println!("F1 J2 {name}: worst block rel {e:.3e}");
            assert!(e > 1e-25, "{name} must fail J2");
        }
    }

    /// S8: the f64 Jacobian of the doubled system (`Fu` and `Dtn<4>` tangent lanes) against the double-double one, per
    /// column: the worst block relative defect over every column, and over the columns of the horizon block (a_h and
    /// Delta, both parts), where the tangent solves of `csolve` act
    fn s8<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], n_im: DD) -> [(f64, f64); 2] {
        let (ch, cl) = complex_state(ctx, zh, zl);
        let l = ch.len();
        let dd = jacobian_c(ctx, n_im, &ch, &cl, true, 0).unwrap();
        let lay = LayoutC::of(ctx);
        let hor = [lay.off_ah_re(), lay.off_ah_im(), l - 2, l - 1];
        let sh = ctx.shooting_c(n_im, 0);
        let lanes = [sh.jacobian_f64::<Fu>(&[&ch, &cl], true).unwrap(), sh.jacobian_f64::<Dtn<4>>(&[&ch, &cl], true).unwrap()];
        lanes.map(|(f, ld)| {
            let (mut all, mut hz) = (0.0f64, 0.0f64);
            for c in 0..l {
                let a = (f[c * ld..c * ld + l].to_vec(), vec![0.0; l]);
                let e = cblock_rel::<B>(&a, &jcol(&dd, c, l));
                all = all.max(e);
                if hor.contains(&c) {
                    hz = hz.max(e);
                }
            }
            (all, hz)
        })
    }

    #[test]
    fn s8_synth() {
        let (mut ctx, zh, zl) = synth_b::<12>();
        for (n_im, name) in [(DD::from_f64(0.25), "n_im 0.25"), (DD::ZERO, "n_im 0")] {
            let e = s8(&ctx, &zh, &zl, n_im);
            println!("S8 {name}: Fu all {:.3e} horizon {:.3e}; Dtn4 all {:.3e} horizon {:.3e}", e[0].0, e[0].1, e[1].0, e[1].1);
            assert!(e.iter().all(|x| x.0 < 1e-12), "S8 {name}");
        }
        ctx.mutate = F64_MUT_COUPLING;
        let f = s8(&ctx, &zh, &zl, DD::from_f64(0.25));
        println!("S8 control F64_MUT_COUPLING: Fu all {:.3e} horizon {:.3e}; Dtn4 all {:.3e} horizon {:.3e}", f[0].0, f[0].1, f[1].0, f[1].1);
        assert!(f.iter().all(|x| x.1 > 1e-9), "F64_MUT_COUPLING must fail S8 in the horizon columns");
    }

    /// S9: the f64 staircase solve of the doubled system (`Dtn<4>` lanes, two globals, two phase rows) against the dense
    /// double-double solve of the same right-hand side b = -F: the whole-vector relative difference. mutate: a
    /// `jacobian_block_c` control; Err is multishoot's refusal.
    fn s9<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], n_im: DD, mutate: u8) -> Result<f64, String> {
        let (ch, cl) = complex_state(ctx, zh, zl);
        let n = ch.len();
        let (fh, fl) = residual_c(ctx, n_im, &ch, &cl, true, 0).unwrap();
        let b: Vec<DD> = fh.iter().zip(&fl).map(|(&h, &l)| -DD { hi: h, lo: l }).collect();
        let (jh, jl, ld) = jacobian_c(ctx, n_im, &ch, &cl, true, 0).unwrap();
        let dense = crate::linalg::DDLu::factor(n, ld, jh, jl, true).unwrap();
        let mut xd = b.clone();
        dense.solve(&mut xd);
        let st = jacobian_block_c::<Dtn<4>, B>(ctx, n_im, &ch, &cl, true, mutate, 0.0)?;
        let mut xs = b;
        st.solve(&mut xs);
        let (mut num, mut den) = (0.0f64, 0.0f64);
        for (a, d) in xs.iter().zip(&xd) {
            let e = (*a - *d).hi;
            num += e * e;
            den += d.hi * d.hi;
        }
        Ok((num / den).sqrt())
    }

    #[test]
    fn s9_synth() {
        let (ctx, zh, zl) = synth_b::<12>();
        let n_im = DD::from_f64(0.25);
        let clean = s9(&ctx, &zh, &zl, n_im, 0).unwrap();
        println!("S9 staircase vs dense dd solve, Dtn<4>, M 12 synthetic: clean {clean:.3e}");
        assert!(clean < 1e-3, "S9 clean");
        for (c, name) in [(MUT_LINK, "S1 StaircaseLink"), (BMUT_PHASE_INDEX, "S3 phase row on M + i"), (MUT_PIVOT, "S4 StaircasePivot")] {
            let e = s9(&ctx, &zh, &zl, n_im, c).unwrap();
            println!("S9 control {name}: {e:.3e}");
            if c != MUT_PIVOT {
                assert!(e > 1e-3 && e > 100.0 * clean, "{name} must fail S9");
            }
        }
        let err = s9(&ctx, &zh, &zl, n_im, BMUT_DROP_ROW).unwrap_err();
        println!("S9 control S2 dropped row: refused: {err}");
        assert!(err.contains("2 globals and 1 rows"), "S2 must be refused by name");
    }

    /// J3: at the lifted real state and n_im 0 the doubled Jacobian's real-real block is the real Jacobian and its
    /// imaginary-real block is exactly 0
    #[test]
    fn j3_synth() {
        let (ctx, zh, zl) = synth_b::<12>();
        let (m, k) = (Ctx::<12>::M, ctx.k());
        let (ch, cl) = lift_state(&ctx, &zh, &zl);
        let (l, rl) = (ch.len(), zh.len());
        let real = crate::model::jacobian(&ctx, &zh, &zl, true).unwrap();
        let col_map = |j: usize| -> usize {
            let mut e = vec![0.0; rl];
            e[j] = 1.0;
            let (h, _) = lift_state(&ctx, &e, &vec![0.0; rl]);
            h.iter().position(|&x| x == 1.0).unwrap()
        };
        let row_map = |r: usize| if r < 4 * m * (k + 1) { 8 * m * (r / (4 * m)) + r % (4 * m) } else { l - 2 };
        for mutate in [0u8, CX_MUT_ULP] {
            let jac = jacobian_c(&ctx, DD::ZERO, &ch, &cl, true, mutate).unwrap();
            let (mut worst, mut im_max) = (0.0f64, 0.0f64);
            for j in 0..rl {
                let cj = col_map(j);
                let sc = (0..rl).map(|r| real.0[j * real.2 + r].abs()).fold(0.0, f64::max);
                for r in 0..rl {
                    let (rr, ri) = (row_map(r), row_map(r) + if r < 4 * m * (k + 1) { 4 * m } else { 0 });
                    let d = (jac.0[cj * jac.2 + rr] - real.0[j * real.2 + r]) + (jac.1[cj * jac.2 + rr] - real.1[j * real.2 + r]);
                    worst = worst.max(d.abs() / sc);
                    if ri != rr {
                        im_max = im_max.max((jac.0[cj * jac.2 + ri].abs()).max(jac.1[cj * jac.2 + ri].abs()));
                    }
                }
            }
            println!("F1 J3 mutate {mutate}: worst real-real defect {worst:.3e}, imaginary-real block max {im_max:.3e}");
            if mutate == 0 {
                assert!(worst < 1e-25 && im_max == 0.0, "J3");
            } else {
                assert!(worst >= 1e-25 || im_max != 0.0, "CX_MUT_ULP must fail J3");
            }
        }
    }

    /// the backward error of a step, max|F + J dz| / (max|F| + max_i sum_j |J_ij||dz_j|), the products in double-double
    fn backward_error(n: usize, f: &(Vec<f64>, Vec<f64>), jac: &(Vec<f64>, Vec<f64>, usize), dz: &(Vec<f64>, Vec<f64>)) -> f64 {
        let dd = |h: &[f64], l: &[f64], i: usize| DD { hi: h[i], lo: l[i] };
        let mut res: Vec<DD> = (0..n).map(|i| dd(&f.0, &f.1, i)).collect();
        let mut sum = vec![0.0f64; n];
        for j in 0..n {
            let d = dd(&dz.0, &dz.1, j);
            for i in 0..n {
                let a = DD { hi: jac.0[j * jac.2 + i], lo: jac.1[j * jac.2 + i] };
                res[i] = res[i] + a * d;
                sum[i] += (a.hi * d.hi).abs();
            }
        }
        let fm = f.0.iter().map(|v| v.abs()).fold(0.0, f64::max);
        res.iter().map(|v| v.hi.abs()).fold(0.0, f64::max) / (fm + sum.iter().copied().fold(0.0, f64::max))
    }

    /// N1: the Newton step's backward error: below 1e-27 at the complex state; at the lifted real state at most 10 times
    /// the real system's (the real code as the calibration); a dz moved by 1e-14 in its largest entry must exceed 1e-27
    #[test]
    fn n1_synth() {
        let (ctx, zh, zl) = synth_b::<12>();
        let n_im = DD::from_f64(0.25);
        let (ch, cl) = complex_state(&ctx, &zh, &zl);
        let l = ch.len();
        let (dh, dl, fh, fl) = newton_c(&ctx, n_im, &ch, &cl, true, 0).unwrap();
        let jac = jacobian_c(&ctx, n_im, &ch, &cl, true, 0).unwrap();
        let (fm, dz) = ((fh.clone(), fl.clone()), (dh.clone(), dl.clone()));
        let be = backward_error(l, &fm, &jac, &dz);
        let fnorm = fh.iter().map(|v| v.abs()).fold(0.0, f64::max);
        println!("F1 N1a complex state: backward error {be:.3e} (|F| {fnorm:.3e})");
        assert!(be < 1e-27, "N1a");
        let jmax = (0..l).max_by(|&a, &b| dh[a].abs().total_cmp(&dh[b].abs())).unwrap();
        let mut bad = dz.clone();
        // the move is below an f64 ulp at 1e-20 and is too small for the bound there: 1e-14, in the low part
        bad.1[jmax] += bad.0[jmax] * 1e-14;
        let be_bad = backward_error(l, &fm, &jac, &bad);
        println!("F1 N1 control (dz[{jmax}] x (1 + 1e-14)): backward error {be_bad:.3e}");
        let (lh, ll) = lift_state(&ctx, &zh, &zl);
        let (dh0, dl0, fh0, fl0) = newton_c(&ctx, DD::ZERO, &lh, &ll, true, 0).unwrap();
        let jac0 = jacobian_c(&ctx, DD::ZERO, &lh, &ll, true, 0).unwrap();
        let bec = backward_error(lh.len(), &(fh0, fl0), &jac0, &(dh0, dl0));
        let rl = zh.len();
        let st = crate::model::newton_in::<Double, 12>(&ctx, &[&zh, &zl], true).unwrap();
        let rdz = (st.dz[0].clone(), st.dz[1].clone());
        let rf = (st.f.iter().map(|v| v.hi).collect::<Vec<f64>>(), st.f.iter().map(|v| v.lo).collect::<Vec<f64>>());
        let rj = crate::model::jacobian(&ctx, &zh, &zl, true).unwrap();
        let ber = backward_error(rl, &rf, &rj, &rdz);
        println!("F1 N1b lifted real state: doubled backward error {bec:.3e}, real {ber:.3e}, ratio {:.3}", bec / ber);
        assert!(bec <= 10.0 * ber, "N1b");
        assert!(be_bad > 1e-27, "the control must exceed the N1a bound");
        // the residual after the step, recorded
        let (zh2, zl2): (Vec<f64>, Vec<f64>) = (0..l).map(|i| { let s = DD { hi: ch[i], lo: cl[i] } + DD { hi: dh[i], lo: dl[i] }; (s.hi, s.lo) }).unzip();
        let f2 = residual_c(&ctx, n_im, &zh2, &zl2, true, 0).map(|(a, b)| a.iter().zip(&b).map(|(x, y)| (x + y).abs()).fold(0.0, f64::max)).unwrap();
        println!("F1 N1 |F| after the step {f2:.3e}, before {fnorm:.3e}, factor {:.3e}", f2 / fnorm);
    }

    /// the imaginary-direction jet against the central difference of `residual_c` in n_im (the jet's route and the
    /// value route share only the equations): the pair of errors at h and h / 2, per block, relative
    fn p2b_fd<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], h: f64, mutate: u8) -> (f64, f64) {
        let (ch, cl) = complex_state(ctx, zh, zl);
        let zero = vec![0.0; ch.len()];
        let n_im = 0.25;
        let ji = residual_jet_c::<2, B>(ctx, DD::from_f64(n_im), 1, &[(&ch, &cl), (&zero, &zero)], true, 2, mutate).unwrap();
        let at = |s: f64| residual_c(ctx, DD::from_f64(n_im + s), &ch, &cl, true, mutate).unwrap();
        let (fp, fm) = (at(h), at(-h));
        // the jet's Im direction is dF / d(n_im) = dF/dn times i; the pair (re, im) of it is i times the jet in n
        let fd: (Vec<f64>, Vec<f64>) = (
            fp.0.iter().zip(&fm.0).map(|(a, b)| (a - b) / (2.0 * h)).collect(),
            fp.1.iter().zip(&fm.1).map(|(a, b)| (a - b) / (2.0 * h)).collect(),
        );
        let lo0 = vec![0.0; fd.0.len()];
        let fdv = (fd.0.iter().zip(&fd.1).map(|(a, b)| a + b).collect::<Vec<f64>>(), lo0);
        let jv = (ji[1].0.iter().zip(&ji[1].1).map(|(a, b)| a + b).collect::<Vec<f64>>(), vec![0.0; fdv.0.len()]);
        // the derivative in n_im of a holomorphic F is i dF/dn; the jet's imaginary direction is the same quantity
        (cblock_rel::<B>(&jv, &fdv), 0.0)
    }

    #[test]
    fn p2b_synth() {
        let (ctx, zh, zl) = synth_b::<12>();
        let e0 = p2b(&ctx, &zh, &zl, 0);
        println!("F1 P2b CR in D (exact jets): worst block rel {e0:.3e}");
        assert!(e0 < 1e-25, "P2b");
        for (c, name) in [(CX_MUT_CONJ_N, "C2"), (CX_MUT_DROP_IM, "C1")] {
            let e = p2b(&ctx, &zh, &zl, c);
            println!("F1 P2b {name}: worst block rel {e:.3e}");
            assert!(e > 1e-25, "{name} must fail P2b");
        }
    }

    /// the controls of multishoot's periodic solves through hp's horizon factors: each must be seen by P2a (the hash of
    /// the residual), P2b (exact Cauchy-Riemann) or P2b' (jet against the value route)
    #[test]
    fn p2c_synth() {
        let (ctx, zh, zl) = synth_b::<12>();
        let (ch, cl) = complex_state(&ctx, &zh, &zl);
        let h0 = hash_at(&ctx, &ch, &cl, 0);
        let (h1, h2) = hpair();
        for (c, name) in [
            (CX_MUT_SOLVE_CONJ, "ComplexConjugate"),
            (CX_MUT_FACTOR_SIGN, "ComplexBlockSign"),
            (CX_MUT_FACTOR_KAPPA, "ComplexKappaImag"),
            (CX_MUT_SOLVE_COUPLING, "PeriodicCoupling"),
        ] {
            let hash = hash_at(&ctx, &ch, &cl, c) != h0;
            let e = p2b(&ctx, &zh, &zl, c);
            let (f1, f2) = (p2b_fd(&ctx, &zh, &zl, h1, c).0, p2b_fd(&ctx, &zh, &zl, h2, c).0);
            let fd_ok = f1 / f2 > 3.5 && f1 / f2 < 4.5 && f2 < 1e-5;
            let d = p2d(&ctx, &zh, &zl, c);
            println!(
                "F1 P2c {name}: hash changed {hash}, P2b {e:.3e}, P2b' {f1:.3e} / {f2:.3e} (pass window {fd_ok}), P2d {d:.3e} (pass < 1e-25)"
            );
            assert!(hash || e > 1e-25 || !fd_ok || d > 1e-25, "{name} must fail P2a, P2b, P2b' or P2d");
        }
    }

    #[test]
    fn p2b_fd_synth() {
        let (ctx, zh, zl) = synth_b::<12>();
        let (h1, h2) = hpair();
        let (e1, e2) = (p2b_fd(&ctx, &zh, &zl, h1, 0).0, p2b_fd(&ctx, &zh, &zl, h2, 0).0);
        println!("F1 P2b' jet vs central difference in n_im: h={h1:e} {e1:.3e}, h={h2:e} {e2:.3e}, ratio {:.3}", e1 / e2);
        assert!(e1 / e2 > 3.5 && e1 / e2 < 4.5 && e2 < 1e-5, "P2b'");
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
    fn hash_at<const B: usize>(ctx: &Ctx<B>, ch: &[f64], cl: &[f64], mutate: u8) -> u64 {
        let (fh, fl) = residual_c(ctx, DD::from_f64(0.25), ch, cl, true, mutate).unwrap();
        fnv(&fh, &fl)
    }

    #[test]
    fn p2a_hash() {
        let (ctx, zh, zl) = synth_b::<12>();
        let (mut ch, cl) = complex_state(&ctx, &zh, &zl);
        let at = |ch: &[f64]| hash_at(&ctx, ch, &cl, 0);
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

    /// `Rho` keeps each slot's largest value over the points, and a NaN once one is seen
    #[test]
    fn rho_keeps_the_largest_and_nan() {
        let r = Rho::new();
        r.max(0, 3.0);
        r.max(0, 1.0);
        r.max(1, 0.5);
        r.max(1, 8.0);
        assert_eq!(r.get(), [3.0, 8.0, 0.0]);
        r.max(0, f64::NAN);
        r.max(0, 1e9);
        let g = r.get();
        assert!(g[0].is_nan() && g[1] == 8.0 && g[2] == 0.0, "{g:?}");
    }

    /// rho at the lifted real state is exactly 0 in every slot, with `par` on and off (control: `CX_MUT_LOG_IM` reads the
    /// operand's imaginary part as its real one, so rho is |re| / 0), and it grows with Im D
    #[test]
    fn rho_log_at_real_and_complex_d() {
        let (ctx, zh, zl) = synth_b::<12>();
        let (ch, cl) = lift_state(&ctx, &zh, &zl);
        for par in [true, false] {
            let (_, _, r) = residual_c_rho(&ctx, DD::ZERO, &ch, &cl, par, 0).unwrap();
            assert_eq!(r, [0.0; 3], "par {par}");
        }
        let (_, _, c) = residual_c_rho(&ctx, DD::ZERO, &ch, &cl, true, CX_MUT_LOG_IM).unwrap();
        assert!(c.iter().all(|x| *x > 0.0), "control: {c:?}");
        let mx = |n: f64| {
            let (_, _, r) = residual_c_rho(&ctx, DD::from_f64(n), &ch, &cl, true, 0).unwrap();
            println!("rho at n_im {n}: {r:?}");
            assert!(r.iter().all(|x| x.is_finite()), "{r:?}");
            r.into_iter().fold(0.0, f64::max)
        };
        let (a, b, c) = (mx(0.125), mx(0.25), mx(0.5));
        assert!(0.0 < a && a < b && b < c, "{a} {b} {c}");
    }

    #[test]
    fn rho_gate_passes_fails_and_rejects_nan() {
        let r = [1e4, 1.0, 1e-3];
        assert!(rho_gate(&r, 3, 1e-12).is_ok());
        assert!(rho_gate(&r, 3, 1e-22).is_err());
        assert!(rho_gate(&r, 0, 1e-12).is_ok());
        assert!(rho_gate(&[f64::NAN, 0.0, 0.0], 1, 1.0).is_err());
        assert!(rho_gate(&[0.0, 0.0, f64::INFINITY], 1, 1.0).is_err());
    }

    /// Smith's division on double-double series lanes against the conjugate form on octo-double ones: coefficient k's
    /// relative error is at most 1e3 rho^k 1e-32 for rho = |im / re| of the divisor's constant term (the gate's rule)
    fn div_lane_worst(rho: f64, damage: bool) -> [f64; 4] {
        let mut st = 0x9E37_79B9_7F4A_7C15u64;
        let mut u = move || {
            st ^= st << 13;
            st ^= st >> 7;
            st ^= st << 17;
            (st >> 11) as f64 / (1u64 << 52) as f64 - 1.0
        };
        let mut dd = |lo: f64, hi: f64| {
            let t = (u() + 1.0) * 0.5;
            DD::from_f64(lo + (hi - lo) * t) + DD::from_f64(u() * 2f64.powi(-60))
        };
        let mut worst = [0.0f64; 4];
        for _ in 0..40 {
            let ser = |dd: &mut dyn FnMut(f64, f64) -> DD| Series::<4> { c: std::array::from_fn(|_| dd(-1.0, 1.0)) };
            let (xr, xi) = (ser(&mut dd), ser(&mut dd));
            let (mut yr, mut yi) = (ser(&mut dd), ser(&mut dd));
            yr.c[0] = dd(0.5, 2.0) / DD::from_f64(rho);
            yi.c[0] = dd(0.5, 2.0);
            let (x, y) = (CP { re: xr, im: xi }, CP { re: yr, im: yi });
            let o = |s: Series<4>| OSeries::<4> { c: s.c.map(OD::from_dd) };
            let (xo, yo) = (CP { re: o(x.re), im: o(x.im) }, CP { re: o(y.re), im: o(y.im) });
            let num = xo * yo.conj();
            let d = yo.re * yo.re + yo.im * yo.im;
            let (qr, qi) = (num.re / d, num.im / d);
            let mut y = y;
            if damage {
                y.re.c[0] = y.re.c[0] + y.re.c[0].mul_f(1e-24);
            }
            let q = x / y;
            for k in 0..4 {
                let e = |a: DD, b: OD| (OD::from_dd(a) - b).to_f64().abs();
                let err = e(q.re.c[k], qr.c[k]).max(e(q.im.c[k], qi.c[k]));
                let mag = qr.c[k].to_f64().abs().max(qi.c[k].to_f64().abs());
                worst[k] = worst[k].max(err / mag);
            }
        }
        worst
    }

    #[test]
    fn div_lane_error_follows_the_gate() {
        for rho in [1.0, 1e2, 1e4] {
            let w = div_lane_worst(rho, false);
            println!("Div lane rho {rho:e}: worst relative error k=0..3 {:?}", w.map(|x| format!("{x:.2e}")));
            for (k, e) in w.iter().enumerate() {
                let bound = 1e3 * rho.powi(k as i32) * 1e-32;
                assert!(*e <= bound, "rho {rho} k {k}: {e:e} > {bound:e}");
            }
        }
        let w = div_lane_worst(1.0, true);
        println!("Div lane control (1e-24 operand error): {:?}", w.map(|x| format!("{x:.2e}")));
        assert!(w[0] > 1e3 * 1e-32, "control: {w:?}");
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
