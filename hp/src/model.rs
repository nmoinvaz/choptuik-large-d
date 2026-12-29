//! The DSS critical-solution equations in double-double: centre series, Taylor stepping in x, horizon series, as
//! multishoot's `Equations` (`Dss`), and the kernel's entry points on multishoot's engine (`Shooting`).
//!
//! Fields p, m (odd), a, c (even) on the half tau grid; d/dtau = omega d/dtheta, omega = 2 pi / Delta. With x the
//! self-similar radius (horizon at x = 1, where c = 1):
//!
//!   x c_x         = (n-1)(c a^2 - c)                         =: G
//!   2 x a_x       = a (p^2 + m^2) + (n-1)(a - a a^2)          =: H
//!   x (x - c) p_x = -omega x p_th + G p - c p + (n/2) c (p + m)
//!   x (x + c) m_x = -omega x m_th - G m + c m - (n/2) c (p + m)
//!
//! Unknowns z (length L = 4M(K+1) + 1, M = 8B, K nodes): centre data p1, c0 (M each); for each node the state
//! p, m, a, c (4M); horizon data m_h, a_h (M each); Delta. Residual blocks: centre series at node 0 minus node 0;
//! Taylor integration node b-1 -> node b minus node b (b = 1..K-1); horizon series at u = 1 - x_{K-1} minus node
//! K-1; and a phase row (sum_j w_j p1_j). All in physical values on the grid.
//!
//! This is multishoot's layout with NF = 4 fields, NL = 2 (p1, c0) and NR = 2 (m_h, a_h) endpoint fields, one global
//! (Delta) and one extra row (the phase row): `Ctx::shooting` gives the engine's problem, whose residual, exact
//! Jacobians (double-double, quad-, octo-double, f64 lanes, staircase storage), jets, Jacobian-vector product and mode
//! matrix serve the kernel. `Dss` supplies the equations: the Taylor recursion, the centre and horizon series as the
//! endpoint maps, and the horizon LUs as the preparation of an evaluation.
use crate::dd::DD;
use crate::dv::DV;
use crate::field::{cs, cs_range, cs_sq, cs_w, horner, sums_at, DMat, Fl, State, SumAt, TangentTail};
use crate::lane::{coef_at, put_at, CoefLane, Fu, Fun, Lane};
use crate::linalg::StaircaseLu;
use multidouble::dual::{Coefs, Param};
use multidouble::exact::Dy;
use multidouble::field::{cs_at, cs_lane_into, cs_range_at, cs_sq_at, cs_sq_lane_into, cs_w_lane_into, MidSum, Middles};
use multidouble::native::{Dtn, OV, QV};
use multidouble::precision::{Double, Octo, Precision};
use multisolver::Problem;
use multidouble::simd::Native;
use multishoot::BlockLanes;
use multishoot::control::Control;
use multishoot::periodic::{DMatRef, Parity};
use multishoot::series::{series_lus, Derivative, PeriodicLu, Refine};
use multishoot::{Equations, ExtraRow, LaneConst, ProjectedRows, Rate, Shooting, Work};
use crate::team::{Slots, TeamRef};
use multidouble::simd::Simd;

pub struct Ctx<const B: usize> {
    pub n: DD,
    /// folded odd-sector d/dtheta (M x M)
    pub d: DMat<B>,
    /// phase-row weights on p1
    pub phase: Fl<DV, B>,
    pub nodes: Vec<f64>,
    /// segs[b-1]: x points of the Taylor steps from nodes[b-1] to nodes[b], both ends included (b = 1..K-1)
    pub segs: Vec<Vec<f64>>,
    /// Taylor order (coefficients 0..=kt)
    pub kt: usize,
    /// centre series order
    pub kc: usize,
    /// horizon series order
    pub ks: usize,
    /// Optional (Pi_low, Pi_high): projectors onto the low / high tau-harmonics of an odd field on the half grid.
    /// With it, the horizon block's p rows become Pi_low (p mismatch) + Pi_high p1: the high harmonics of the p
    /// matching are dropped and the high harmonics of p1 pinned to zero instead. Those p1 harmonics reach the matching
    /// point only through exponentially small couplings (the near-null directions), and their effect on Delta is
    /// below 1e-12 per unit change. The rows are multishoot's projected rows (`Shooting::project_rows`, the cutoff
    /// read from Pi_low by `kfreeze_of`), whose projector is formed in octo-double and read in each solve's
    /// precision; these double-double matrices give the cutoff and serve hp/modecount_cx.
    pub freeze: Option<(DMat<B>, DMat<B>)>,
    /// Index of the node where the outward integration from the centre meets the inward integration from the
    /// horizon side. Segments b <= match_node run outward (node b-1 -> node b); segments b > match_node run inward
    /// (node b -> node b-1). nodes.len() - 1 (the default) is the all-outward layout.
    pub match_node: usize,
    /// Growth rate of a mode matrix in the layout of hp/modecount_cx, which reads it; hp's own mode matrix passes its
    /// rate to the engine (`mode_matrix`, multishoot's `Rate`), and hp's equations take the rate from the engine
    /// (`Work::rate`, `HPrep::rate`), so this stays zero here.
    pub lam: DD,
    /// Deliberate breakage of the f64 lanes only (`jacobian_f64`), for the control of the Jacobian-agreement check
    /// (hp/mixed_check.py --mutate): 0 none, 1 no tau derivative, 2 omega scaled by 1 + 1e-9, 3 the horizon solves'
    /// f64 tangents without the derivative of their system (F64_MUT_COUPLING); 6 the centre series' scale wrong at one
    /// order (twice sigma for the order-7 terms built from order 6), the control of the scaled series' bit-identity
    /// (hp/highm_check.py scaled). The double-double lanes never read it. The quad-double lanes read QD_MUT_NOREFINE and QD_MUT_REFINE4 only (and
    /// `residual_in` QD_MUT_STATE_DD), and the octo-double lanes the same two (and `residual_in` OD_MUT_STATE_QD).
    pub mutate: u8,
    /// Parts of the f64 Jacobian (TAN_F64 lanes) computed in double-double instead, rounded to f64; bit flags HDD_*
    /// (notes/LARGE_D_MIXED.md). 0, the default, changes nothing. The double-double lanes never read it.
    pub f64_dd: u8,
    /// How the horizon series and `horizon_lus` handle a = 1 + alpha (HALPHA_*): 0, the default, as before (in a);
    /// HALPHA_ON carries alpha = a - 1 and writes a^2 - 1 and a - a^3 in alpha, where they no longer cancel;
    /// HALPHA_MUT, the control, carries alpha but forms them from 1 + alpha as before (the cancellation put back).
    /// All lanes read it.
    pub horizon_alpha: u8,
    /// The sums of the horizon series one jet order at a time (`horizon_series_at`): 0, the default, each term by
    /// term; SPLIT_MIDDLE forms each sum's middle terms ahead of the pass.
    pub series_split: u8,
    /// The horizon series' factor 1/k (RECIP_*): 0, the default, `recip_int(k)`, 1/k rounded to double-double, in
    /// every lane (the quad- and octo-double lanes widen it); RECIP_EXACT, 1/k rounded once to each lane's precision
    /// (`recip_value`, `mul_recip`). Every lane reads it. The centre series and the Taylor steps keep `recip_int`.
    pub exact_recip: u8,
    /// The planted change of hp/exact_recip_check.py: k > 0 multiplies the horizon series' 1/k by 1 + 2^-106 at that k
    /// alone (`recip_value`); 0, the default, none
    pub recip_planted: usize,
    /// folded even-sector d/dtheta (M x M), for form S's slaving of B = 1/a^2 (`form_s`); None until set
    pub de: Option<DMat<B>>,
    /// the f64 remainders c = D - (hi + lo) of d and de, from 80-digit values (Solver.set_dmat_corr; None, the
    /// default, without): the quad- and octo-double lanes apply D + c (`Ctx::dapp`, `dapply_c`), which cuts the
    /// double-double matrices' rounding of about 2^-106, a fixed perturbation of the operator that the near-null top
    /// harmonics amplify into Delta, to about 2^-159 (#1098)
    pub dc: Option<DMat<B>>,
    pub dec: Option<DMat<B>>,
    /// form S's horizon variable: 0, the default, u = 1 - x (`form_s::horizon_series_s`); a > 0 the Moebius variable
    /// t = (1 - z)/(1 + a z), z = x^2 (`form_s::horizon_mob`)
    pub hmob: f64,
    /// form S's Moebius horizon series' Cauchy sums (`form_s::horizon_mob`): 0, the default, each formed term by term;
    /// 1, as relaxed products (multidouble's `series::Relaxed`), whose squares of earlier coefficients are exact block
    /// products, on the lanes that have them (DV, QV, OV and the dual lanes Du, Qu, Ou; the others as by 0)
    pub hrelax: u8,
    /// form S's Jacobian columns of the horizon block (and the globals) evaluated at once: 0, the default, all of them
    /// (multishoot's `jacobian` on every thread); c > 0 at most c, the rest of the pool's threads shared among their
    /// series (`form_s::jacobian_sub_s_in`), the same bits
    pub cif: usize,
    /// The tilted chart (#1153, notes/LOW_D_CONTINUE.md section 3): None, the default, every segment marches in x;
    /// Some, the segments from node xa to node xb march in xi with x = xi + h(theta) beta(xi) at each grid angle
    /// (`Tilt`, `taylor_coeffs_tilted`), outward or inward as they run. beta and its slope vanish at xa and xb, so
    /// those node states and every segment outside are unchanged; a node in between holds the state on its line of
    /// constant xi.
    pub tilt: Option<Tilt<B>>,
    /// omega's 2 pi (`omega_of`): 0, the default, DD::TWO_PI in every lane, 2 pi (1 + 9.53e-34); TWO_PI_LANE, 2 pi
    /// rounded to the quad- and octo-double lanes' precision (`TWO_PI_PARTS`). The double-double LUs built with
    /// DD::TWO_PI precondition solves that refine with the lane's omega, so only omega_of reads it (#1129)
    pub two_pi: u8,
    /// form S's frozen horizon block (with `freeze`): 0, the default, p's rows above kfreeze projected and pinned on
    /// p1; FREEZE_M, m's rows above kfreeze projected as well, pinned on m_h (`form_s::DssS`'s shooting_s, #1129)
    pub freeze_m: u8,
}

/// The tilted chart (`Ctx::tilt`): between nodes xa and xb, one segment or several, the march runs in xi, with
/// x = xi + h beta(xi), beta = 16 s^2 (1 - s)^2, s = (xi - xa)/(xb - xa), at each grid angle. h and hp = dh/dtheta
/// are given on the half grid (period pi, as c). The march in x stops where x - c turns zero on an angle (the low-D
/// family's sonic closing); in xi the p and m equations divide by x -+ c - omega x_theta instead, which h keeps away
/// from zero. mutate = TILT_MUT_NOCHART drops the chart's term omega x_theta there, the control of the tilted
/// segment's checks. inward: the segment runs inward (`Ctx::seg_inward`), its steps from xb down to xa.
#[derive(Clone)]
pub struct Tilt<const B: usize> {
    pub xa: f64,
    pub xb: f64,
    pub h: Fl<DV, B>,
    pub hp: Fl<DV, B>,
    pub mutate: u8,
    pub inward: bool,
}

/// `Tilt::mutate`: the chart's term omega x_theta dropped from the p and m denominators (the control)
pub const TILT_MUT_NOCHART: u8 = 1;
/// `Tilt::mutate`: an inward segment covered as an outward one, so its first step, from xb, runs in x and the rest in
/// xi (the control of the inward chart)
pub const TILT_MUT_MIXED: u8 = 2;

/// The largest difference between hp and h's spectral derivative on the half grid theta_j = pi j / M (period pi, the
/// Nyquist term dropped), and the largest |hp|: a pair whose difference is not small against |hp| is no change of
/// variables, and only the mismatch at node x_b would show it. On a mapped grid, theta_j = g(s_j) with s_j uniform,
/// gp holds g'(s_j), and the derivative in s is compared with hp g'.
pub fn tilt_hp_mismatch(h: &[f64], hp: &[f64], gp: Option<&[f64]>) -> (f64, f64) {
    let m = h.len();
    let tau = std::f64::consts::TAU / m as f64;
    // Both Fourier sums use the same m angles.
    let angles: Vec<_> = (0..m)
        .map(|i| {
            let a = tau * i as f64;
            (a.cos(), a.sin())
        })
        .collect();
    let modes: Vec<(f64, f64)> = (1..m.div_ceil(2))
        .map(|k| {
            h.iter().enumerate().fold((0.0, 0.0), |(re, im), (l, v)| {
                let (cos, sin) = angles[k * l % m];
                (re + v * cos, im - v * sin)
            })
        })
        .collect();
    let (mut err, mut size) = (0.0f64, 0.0f64);
    for (j, hpj) in hp.iter().enumerate() {
        let d: f64 = modes
            .iter()
            .enumerate()
            .map(|(i, (re, im))| {
                let k = i + 1;
                let (cos, sin) = angles[k * j % m];
                -4.0 * k as f64 * (re * sin + im * cos) / m as f64
            })
            .sum();
        let ds = gp.map_or(*hpj, |g| hpj * g[j]);
        err = err.max((d - ds).abs());
        size = size.max(ds.abs());
    }
    (err, size)
}

impl<const B: usize> Tilt<B> {
    /// a Taylor step from x0 lies in the tilted segment: outward steps start in [xa, xb), inward ones in (xa, xb]
    #[inline(always)]
    pub fn covers(&self, x0: f64) -> bool {
        if self.inward && self.mutate != TILT_MUT_MIXED {
            x0 > self.xa && x0 <= self.xb
        } else {
            x0 >= self.xa && x0 < self.xb
        }
    }
}

/// `Ctx::two_pi`: 2 pi in the lane's precision in `omega_of`
pub const TWO_PI_LANE: u8 = 1;
/// 2 pi's parts, each the nearest f64 to what the earlier ones leave (mpmath at 1200 bits; the first four are
/// QD::TWO_PI's): their sum is 2 pi to 9.7e-134 relative, read by `LaneConst::lane` as two or four double-double pairs
pub const TWO_PI_PARTS: [f64; 8] = [
    f64::from_bits(0x401921fb54442d18),
    f64::from_bits(0x3cb1a62633145c07),
    f64::from_bits(0xb93f1976b7ed8fbc),
    f64::from_bits(0x35d4cf98e804177d),
    f64::from_bits(0x32731d89cd9128a5),
    f64::from_bits(0x2ed0f31c6809bbdf),
    f64::from_bits(0x2b6519b3cd3a431b),
    f64::from_bits(0x27f8158536f92f8a),
];
/// `Ctx::freeze_m`: m's horizon rows above kfreeze projected with p's
pub const FREEZE_M: u8 = 1;

/// `Ctx::series_split`: from jet order 2 on, the middle terms of the horizon series' Cauchy sums formed ahead of the
/// order, in parallel and as products of series in u (multidouble's `Middles`), so that the result can differ from the
/// default's at the jet's rounding
pub const SPLIT_MIDDLE: u8 = 1;
/// the control of SPLIT_MIDDLE's accuracy check (Ctx::mutate): the middle terms without the jet order l = 1
/// (multidouble's `mutate::JET_MIDDLE`)
pub const SPLIT_MUT_DROP_L1: u8 = 31;

/// `Ctx::f64_dd`: the horizon series' periodic solves (`psolve`) in double-double for the f64 lanes, value and
/// tangents, with the full double-double LU factors instead of their hi parts
pub const HDD_SOLVE: u8 = 1;
/// `Ctx::mutate` for the quad-double and octo-double lanes (the control of their precision checks): the horizon
/// solves without their refinement, so only to the double-double factors' accuracy (a tangent keeps the one step that
/// brings in the derivative of its system)
pub const QD_MUT_NOREFINE: u8 = 7;
/// `Ctx::mutate` for the quad-double lanes: four refinement steps, the reference of the refinement's convergence check;
/// for the octo-double lanes eight steps, twice that, as their refinement takes twice the steps (a tangent one more)
pub const QD_MUT_REFINE4: u8 = 8;
/// `Ctx::mutate` for the f64 lanes (hp/mixed_check.py --mutate 3): the horizon solves' f64 tangents without the
/// derivative of their system
const F64_MUT_COUPLING: u8 = 3;
/// refinement steps of a horizon solve in the quad-double lanes (VAL_QD): the double-double LU solves to about eps_dd times the
/// condition number (pivots 1e-3..1e2), so two steps reach quad-double; a tangent lane takes one more, as its first
/// solve ignores the derivative of the system
const QD_REFINE: usize = 2;
/// refinement steps of a horizon solve in the octo-double lanes (VAL_OD): twice QD_REFINE, as each step gains about
/// cond 2^-104 and octo-double needs twice quad-double's bits (multidouble's `Lane::VAL_OD`); a tangent lane (`Ou`)
/// takes one more, as for QD_REFINE
const OD_REFINE: usize = 4;
/// `Ctx::f64_dd`: no early end of the horizon series for f64 tangents (`TangentTail`); the series runs to ks
pub const HDD_NOTAIL: u8 = 2;
/// `Ctx::f64_dd`: the horizon block's column tasks (m_h, a_h, Delta) with `Du` lanes, i.e. the double-double
/// Jacobian's columns of that block, rounded to f64
pub const HDD_BLOCK: u8 = 4;
/// `Ctx::f64_dd`: the last segment's column tasks (block K - 1) with `Du` lanes
pub const HDD_LASTSEG: u8 = 8;
/// `Ctx::f64_dd`: the horizon block's column tasks with `Dtn<4>` lanes (a double-double base trajectory, f64
/// tangents); with HDD_SOLVE also the tangent solves in double-double
pub const HDD_DTN: u8 = 16;
/// `Ctx::f64_dd`, for the double-double tangent lanes (`Du`) of `jvp`: the centre and horizon series stop once their
/// tangent terms are below double-double resolution (`TangentTail` with TAIL_TOL_DD), instead of running to kc and ks. The
/// scan's kc = 420 at large D is far past that (the centre series' terms fall to 1e-134 at D = 50), and the centre
/// series is most of a product's cost there.
pub const HDD_DU_CUT: u8 = 32;

/// `Ctx::horizon_alpha`: the horizon series carries alpha = a - 1 (a(1) = a_h = 1 + O(1e-3) at large D) and forms
/// a^2 - 1 = 2 alpha + alpha^2 and a - a^3 = -(2 alpha + 3 alpha^2 + alpha^3) from it; `horizon_lus` likewise
/// c1 = (n - 1)(1 - a_h^2) = -(n - 1)(2 alpha_h + alpha_h^2). In a, both differences lose about -log10(alpha_h) digits
/// to cancellation, and the horizon series' rounding errors excite the mass mode, which grows by G = x_m^-(n-1)
/// between the horizon and the last node x_m (7e8 at D = 60): the large-D residual floor (notes/LARGE_D_MIXED.md
/// section 10). alpha_h = a_h - 1 is exact, so the unknowns and the solution are unchanged; only the rounding in the
/// series differs.
pub const HALPHA_ON: u8 = 1;
/// `Ctx::horizon_alpha`: the control of HALPHA_ON. alpha is carried as with HALPHA_ON, but a^2 - 1 and a - a^3 are
/// formed from a = 1 + alpha as without it (the cancellation put back); the results are those of 0 bit for bit.
pub const HALPHA_MUT: u8 = 2;

/// the scratch series of the Taylor recursion (`Work::aux`): a2, q2, g, h, pth, mth, ww, vv;
/// uq = q2 - (n - 1) a2, which h sums against a; ps = p + m, pd = p - m, gs = g + (n - 1) c and
/// gd = g - c, whose two sums give the right sides of p and m; and jp_i = i p_i, jm_i = i m_i, so
/// W p' and V m' are plain sums
const N_AUX: usize = 15;

impl<const B: usize> Ctx<B> {
    pub const M: usize = 8 * B;
    pub fn k(&self) -> usize {
        self.nodes.len()
    }
    #[allow(clippy::len_without_is_empty)] // the length of z, not of a collection
    pub fn len(&self) -> usize {
        4 * Self::M * (self.k() + 1) + 1
    }
    pub fn off_node(&self, i: usize) -> usize {
        2 * Self::M + 4 * Self::M * i
    }
    pub fn off_mh(&self) -> usize {
        2 * Self::M + 4 * Self::M * self.k()
    }
    pub fn off_ah(&self) -> usize {
        3 * Self::M + 4 * Self::M * self.k()
    }
    /// z offsets of the fields block b depends on (besides Delta)
    pub fn block_inputs(&self, b: usize) -> Vec<usize> {
        let m = Self::M;
        let k = self.k();
        if b == 0 {
            vec![0, m]
        } else if b < k {
            let o = if self.seg_inward(b) { self.off_node(b) } else { self.off_node(b - 1) };
            vec![o, o + m, o + 2 * m, o + 3 * m]
        } else {
            vec![self.off_mh(), self.off_ah()]
        }
    }
    /// segment b (1 <= b < K) runs inward, from node b to node b-1
    pub fn seg_inward(&self, b: usize) -> bool {
        b > self.match_node && b < self.k()
    }
    pub fn block_target(&self, b: usize) -> usize {
        if b < self.k() {
            if self.seg_inward(b) {
                self.off_node(b - 1)
            } else {
                self.off_node(b)
            }
        } else {
            self.off_node(self.k() - 1)
        }
    }
    pub fn fld(&self, zh: &[f64], zl: &[f64], off: usize) -> Fl<DV, B> {
        Fl::load(&zh[off..off + Self::M], &zl[off..off + Self::M])
    }
    pub fn u0(&self) -> DD {
        DD::ONE - DD::from_f64(self.nodes[self.k() - 1])
    }
    /// The engine's problem on this context: `Dss` on the nodes, segments, Taylor order and matching node, with the
    /// phase row as its one extra row. Its layout is this context's (multishoot's `Shooting` with NL = 2, NF = 4,
    /// NR = 2 and the global Delta last).
    pub fn shooting(&self) -> Shooting<Dss<'_, B>, B> {
        let mut s = Shooting::new(Dss(self), self.nodes.clone(), self.kt);
        s.segs = self.segs.clone();
        s.match_node = self.match_node;
        s.extra = vec![ExtraRow { terms: (0..Self::M).map(|i| (i, self.phase.get(i))).collect(), rhs: DD::ZERO }];
        if let Some((lo, _)) = &self.freeze {
            // the horizon block's p rows, p1 pinned to the high harmonics
            s.project_rows(self.k(), 0, 0, Parity::Odd, kfreeze_of(lo)).expect("the horizon block's p rows");
        }
        s
    }
}

/// The cutoff k_max of Pi_low, the projector onto the odd harmonics k <= k_max of a field on the M points of the half
/// grid: each harmonic adds 2 / M to every diagonal entry, so the trace is twice their number and
/// k_max = 2 round(tr / 2) - 1.
pub fn kfreeze_of<const B: usize>(lo: &DMat<B>) -> usize {
    let tr: f64 = (0..Ctx::<B>::M).map(|i| lo.cols[i].get(i).hi).sum();
    (2 * (tr / 2.0).round() as usize).max(1) - 1
}

/// The cutoff of Pi_low after checking that it is multishoot's projector onto the odd harmonics k <= k_max
/// (`ProjectedRows`, formed in octo-double) to double-double rounding, 1e-30 per entry: the frozen rows use that
/// projector, not this matrix.
pub fn check_freeze<const B: usize>(lo: &DMat<B>) -> Result<usize, String> {
    let m = Ctx::<B>::M;
    let kf = kfreeze_of(lo);
    let p = ProjectedRows::new(m, 0, 0, 0, Parity::Odd, kf);
    let worst = (0..m)
        .flat_map(|i| (0..m).map(move |j| (i, j)))
        .map(|(i, j)| (lo.cols[j].get(i) - p.entry::<Double>(true, i, j, false)).hi.abs())
        .fold(0.0, multisolver::prec::nan_max);
    if worst > 1e-30 || worst.is_nan() {
        return Err(format!("plow is not the projector onto the odd harmonics k <= {kf} (largest difference {worst:.1e})"));
    }
    Ok(kf)
}

#[inline(always)]
pub(crate) fn recip_int(k: usize) -> DD {
    DD::ONE / DD::from_f64(k as f64)
}

/// `Ctx::exact_recip`: the horizon series' 1/k rounded once to each lane's precision (`recip_value`), in place of
/// `recip_int(k)` widened
pub const RECIP_EXACT: u8 = 1;
/// the relative change of the planted 1/k (`Ctx::recip_planted`), 2^-106
pub const RECIP_PLANT: f64 = 1.232595164407831e-32;
/// `Ctx::mutate`, the control of recip_tests' rounding check: the last part of the lane's 1/k one ulp up (the hi part
/// on an f64 value, lo on double-double, the fourth part on quad-double, the eighth on octo-double), wherever
/// `mul_recip` forms 1/k from `recip_value`
pub const RECIP_MUT_ULP: u8 = 41;

/// 1/k in eight parts by greedy round-to-nearest, r_0 = RN(1/k) and r_i = RN(1/k - r_0 - ... - r_(i-1)), by exact
/// integer arithmetic (multidouble's `recip::recip_parts`). A prefix of P parts is 1/k rounded to P parts (P = 2: its
/// nearest double-double), the form multidouble's types keep: each part at most half the ulp of the one before, zeros
/// only at the end. recip_tests checks the expansion against exact dyadic arithmetic.
pub use multidouble::recip::recip_parts;

/// r (1 + 2^-106) exactly, rounded to eight parts by greedy round-to-nearest (multidouble's exact dyadic arithmetic):
/// the planted 1/k
fn recip_planted_parts(r: &[f64; 8]) -> [f64; 8] {
    let terms: Vec<f64> = r.iter().flat_map(|&x| [x, x * RECIP_PLANT]).collect();
    let mut v = Dy::sum(&terms);
    let mut out = [0.0; 8];
    for o in out.iter_mut() {
        *o = v.to_f64();
        if *o == 0.0 {
            break;
        }
        v = v.sub(&Dy::from_f64(*o));
    }
    out
}

/// The horizon series' factor 1/k under ctx, as the parts of an octo-double: `recip_int(k)`'s two by default, 1/k's
/// eight with RECIP_EXACT (`recip_parts`), and at k = Ctx::recip_planted either times 1 + 2^-106. A lane of fewer parts
/// takes the first ones, which with RECIP_EXACT are 1/k's own rounding to that many.
pub fn recip_value<const B: usize>(ctx: &Ctx<B>, k: usize) -> [f64; 8] {
    let r = if ctx.exact_recip == RECIP_EXACT {
        // Reuse the exact parts across fields and steps. Apply the controls to a copy below.
        use std::sync::OnceLock;
        static PARTS: [OnceLock<[f64; 8]>; 128] = [const { OnceLock::new() }; 128];
        if (1..=PARTS.len()).contains(&k) {
            *PARTS[k - 1].get_or_init(|| recip_parts(k as u64))
        } else {
            recip_parts(k as u64)
        }
    } else {
        let d = recip_int(k);
        [d.hi, d.lo, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    };
    if ctx.recip_planted == k {
        recip_planted_parts(&r)
    } else {
        r
    }
}

/// x times the horizon series' 1/k under ctx. By default `x.muls(recip_int(k))`, as before. Otherwise
/// `recip_value`'s parts as multishoot's `LaneConst`: on the f64 and double-double lanes `muls` of its double-double
/// part (an f64 value reads the hi part, 1/k's nearest f64 under RECIP_EXACT); on the quad- and octo-double lanes the
/// lane's own product with its rounding of 1/k, coefficient by coefficient on a jet (`coef_qd`, `coef_od`) and by
/// `mul_t` on any other lane, whose tangents the dual's product scales by the same constant.
#[inline(always)]
pub(crate) fn mul_recip<T: Lane, const B: usize>(ctx: &Ctx<B>, x: Fl<T, B>, k: usize) -> Fl<T, B> {
    if ctx.exact_recip == 0 && ctx.recip_planted != k {
        return x.muls(recip_int(k));
    }
    let mut r = recip_value(ctx, k);
    if ctx.mutate == RECIP_MUT_ULP {
        let np = LaneConst::parts::<T>();
        r[np - 1] = r[np - 1].next_up();
    }
    LaneConst(r).mul(x)
}

/// d/dtau = omega D, its tangents shifted by the growth rate of a mode-matrix evaluation (multishoot's `Rate::shift`:
/// perturbations ~ exp(lambda tau) gain lambda times themselves; values are unaffected; zero rate: unchanged)
#[inline(always)]
pub(crate) fn dtau<T: Lane, const B: usize>(ctx: &Ctx<B>, x: &Fl<T, B>, omega: T, rate: &Rate) -> Fl<T, B> {
    if T::TAN_F64 && ctx.mutate == 1 {
        return Fl::zero();
    }
    rate.shift(x, ctx.dapp(x).mul_t(omega))
}

/// `dtau` with each lane vector of D x on its own team job when a team is given and the rate is zero (`Rate::shift`
/// then returns D x omega as it is): lane vector b of the product is `apply_lane`'s, so the bits are `dtau`'s
#[inline(always)]
pub(crate) fn dtau_t<T: Lane, const B: usize>(ctx: &Ctx<B>, x: &Fl<T, B>, omega: T, rate: &Rate, team: TeamRef) -> Fl<T, B> {
    let t = crate::trace::tick();
    let r = match team.filter(|_| rate.is_zero() && !T::TAN_F64) {
        Some(tm) => {
            let out = Slots::new(B, T::zero());
            tm.borrow_mut().run(B, &|b| {
                T::S::vectorize(
                    #[inline(always)]
                    // SAFETY: job b writes slot b alone
                    || unsafe { out.set(b, dapply_c_lane(&ctx.d, ctx.dc.as_ref(), b, x) * omega) },
                )
            });
            // SAFETY: the run that wrote the slots has returned
            Fl(std::array::from_fn(|b| unsafe { out.get(b) }))
        }
        None => dtau(ctx, x, omega, rate),
    };
    crate::trace::acc(crate::trace::HZ_DTAU, t);
    r
}

/// lane vector b of `dapply_c`
#[inline(always)]
pub(crate) fn dapply_c_lane<T: Lane, const B: usize>(d: &DMat<B>, c: Option<&DMat<B>>, b: usize, f: &Fl<T, B>) -> T {
    DMatRef { d, c }.apply_lane(b, f)
}

/// The residual rhs - (omega D f + kappa f) of a slaving or horizon solve, D with its remainder (`dapply_c`), each lane
/// vector on its own team job when a team is given (the bits of the whole-field expression: every operation of `Fl` acts
/// on one lane vector at a time)
#[inline(always)]
pub(crate) fn resid_d<T: Lane, const B: usize>(
    d: &DMat<B>,
    c: Option<&DMat<B>>,
    rhs: &Fl<T, B>,
    kappa: &Fl<T, B>,
    omega: T,
    f: &Fl<T, B>,
    team: TeamRef,
) -> Fl<T, B> {
    let t = crate::trace::tick();
    let r = match team {
        Some(tm) => {
            let out = Slots::new(B, T::zero());
            tm.borrow_mut().run(B, &|b| {
                T::S::vectorize(
                    #[inline(always)]
                    // SAFETY: job b writes slot b alone
                    || unsafe { out.set(b, rhs.0[b] - (dapply_c_lane(d, c, b, f) * omega + kappa.0[b] * f.0[b])) },
                )
            });
            // SAFETY: the run that wrote the slots has returned
            Fl(std::array::from_fn(|b| unsafe { out.get(b) }))
        }
        None => *rhs - (dapply_c(d, c, f).mul_t(omega) + *kappa * *f),
    };
    crate::trace::acc(crate::trace::HZ_APPLY, t);
    r
}

/// D from its row-major hi and lo parts. With HP_COMPACT_DMAT=1 the f64 dual lanes' products go by D's diagonals when
/// its hi parts are Toeplitz (`DMat::use_diagonals`), with the dense products' bits. With HP_FFT_DMAT=1 they go by FFTs
/// where D is circulant or skew-circulant (`DMat::use_fft`), with their own roundings; a D it refuses keeps the dense
/// products, with a notice.
#[cfg(any(test, feature = "python"))]
pub(crate) fn dmat_rows<const B: usize>(hi: &[f64], lo: &[f64]) -> DMat<B> {
    let mut d = DMat::<B>::from_rows(hi, lo);
    if std::env::var("HP_COMPACT_DMAT").as_deref() == Ok("1") {
        d.use_diagonals();
    }
    if std::env::var("HP_FFT_DMAT").as_deref() == Ok("1") {
        if let Err(defect) = d.use_fft() {
            eprintln!("HP_FFT_DMAT: D at M {} is not circulant (defect {defect:.3e}); dense products", 8 * B);
        }
    }
    d
}

/// D f in the lane, plus c f on the quad- and octo-double lanes when the remainder c is set (Ctx::dc, Ctx::dec); the
/// f64 and double-double lanes apply D alone
#[inline(always)]
pub(crate) fn dapply_c<T: Lane, const B: usize>(d: &DMat<B>, c: Option<&DMat<B>>, f: &Fl<T, B>) -> Fl<T, B> {
    DMatRef { d, c }.apply(f)
}

impl<const B: usize> Ctx<B> {
    /// the odd d/dtheta applied in the lane, with its remainder (`dapply_c`)
    #[inline(always)]
    pub(crate) fn dapp<T: Lane>(&self, f: &Fl<T, B>) -> Fl<T, B> {
        dapply_c(&self.d, self.dc.as_ref(), f)
    }
}

/// omega = 2 pi / Delta in the lane, from the global Delta (with the f64 lanes' control ctx.mutate 2, scaled by
/// 1 + 1e-9); 2 pi is DD::TWO_PI, or under Ctx::two_pi = TWO_PI_LANE the lane's rounding of 2 pi on the quad- and
/// octo-double lanes
#[inline(always)]
pub(crate) fn omega_of<T: Lane, const B: usize>(ctx: &Ctx<B>, delta: T) -> T {
    let tp = if ctx.two_pi == TWO_PI_LANE && LaneConst::parts::<T>() > 2 {
        LaneConst(TWO_PI_PARTS).lane::<T>()
    } else {
        T::splat(DD::TWO_PI)
    };
    let omega = tp / delta;
    if T::TAN_F64 && ctx.mutate == 2 {
        omega.mulf(1.0 + 1e-9)
    } else {
        omega
    }
}

/// Early end of the centre and horizon series for the f64-tangent lanes (a Jacobian in f64 needs their terms only
/// to the f64 rounding level, and the series orders kc, ks are set for double-double values): multidouble's
/// `TangentTail`, which stops a series after order k once the tangent terms max |c_k| r^k (r the evaluation radius,
/// over the four fields, all lanes and tangents) of TAIL_RUN consecutive orders are all below TAIL_TOL times the
/// largest tangent term so far, k >= TAIL_MIN. The dropped tail is then below the rounding of an f64 sum (checked
/// against the double-double Jacobian by hp/mixed_check.py). The double-double lanes never stop early, unless
/// HDD_DU_CUT asks (TAIL_TOL_DD).
const TAIL_TOL: f64 = 8.673617379884035e-19; // 2^-60
/// the cut of HDD_DU_CUT (double-double tangents)
const TAIL_TOL_DD: f64 = 7.703719777548943e-34; // 2^-110
const TAIL_RUN: usize = 4;
const TAIL_MIN: usize = 8;

/// whether the series of lane type T stop early under ctx: f64 tangents always (TAIL_TOL), double-double tangents
/// with HDD_DU_CUT (TAIL_TOL_DD)
fn tail_active<T: Lane, const B: usize>(ctx: &Ctx<B>) -> bool {
    T::TAN_F64 || (T::TANGENT && ctx.f64_dd & HDD_DU_CUT != 0)
}

/// the tail monitor of lane type T for a series evaluated at radius r (in the scaled variable)
fn tail_of<T: Lane>(r: f64) -> TangentTail {
    TangentTail::new(r, if T::TAN_F64 { TAIL_TOL } else { TAIL_TOL_DD }, TAIL_RUN, TAIL_MIN)
}

// ---------------------------------------------------------------------------------------------------------------
// centre series (regular centre), evaluated at nodes[0]
// ---------------------------------------------------------------------------------------------------------------
/// The power of two nearest to x (x > 0; multidouble's `pow2_near`): the series below are computed in the scaled
/// variable x / series_scale(x0)
/// (u / series_scale(u0) at the horizon), so that their coefficients c_k sigma^k stay near the evaluation radius's
/// scale instead of growing like r^-k, which overflows the f64 exponent range (and the f64 Jacobian's tangents first)
/// when r is small and the order high (r ~ 1e-3 at 100 orders: 1e300). Scaling by a power of two is exact in binary
/// floating point, so the values agree bit for bit with the unscaled recursion wherever that one neither overflows nor
/// underflows (notes/HIGH_M.md 9.5).
pub use multidouble::dd::pow2_near as series_scale;

/// Centre-series coefficients of p, m, a, c in the scaled variable x / sigma, sigma = series_scale(nodes[0]): entry k
/// is c_k sigma^k (multiply by sigma^-k for the coefficients in x). rate: the growth rate of a mode-matrix
/// evaluation (`Rate::ZERO` otherwise).
pub fn centre_series<T: Lane, const B: usize>(ctx: &Ctx<B>, p1: &Fl<T, B>, c0: &Fl<T, B>, omega: T, rate: &Rate) -> [Vec<Fl<T, B>>; 4] {
    let sig = series_scale(ctx.nodes[0]);
    let n = dim::<T, B>(ctx);
    let n1 = n - T::P::one();
    let nh = n.mul_f(0.5);
    let kmax = ctx.kc;
    let z = Fl::<T, B>::zero();
    let mut pp = vec![z; kmax + 1];
    let mut mm = vec![z; kmax + 1];
    let mut aa = vec![z; kmax + 1];
    let mut cc = vec![z; kmax + 1];
    let mut q2 = vec![z; kmax + 1];
    let mut a2 = vec![z; kmax + 1];
    let mut uq = vec![z; kmax + 1]; // q2 - (n - 1) a2
    aa[0] = Fl::splat(DD::ONE);
    cc[0] = *c0;
    pp[1] = p1.mul_pwr2(sig);
    mm[1] = -pp[1];
    a2[0] = aa[0] * aa[0];
    let invc = Fl::<T, B>::splat(DD::ONE) / cc[0];
    let mut tail = tail_of::<T>(ctx.nodes[0] / sig);
    let cut = tail_active::<T, B>(ctx);
    if cut {
        tail.done(0, &[&pp[0], &mm[0], &aa[0], &cc[0]]);
        tail.done(1, &[&pp[1], &mm[1], &aa[1], &cc[1]]);
    }
    for k in 2..=kmax {
        let kf = k as f64;
        q2[k] = cs_sq(&pp, k) + cs_sq(&mm, k); // pp[k], mm[k] still 0
        a2[k] = cs_sq(&aa, k); // aa[k] still 0
        uq[k] = q2[k] - a2[k].mulp(n1); // a2[k] still without a_k
        let s = cs_range(&aa, &uq, k, 0, k - 1); // a q2 - (n - 1) a a2 as one sum
        aa[k] = s.mul_pwr2(0.5).mulp(T::P::one() / (T::P::from_f64(kf) + n1));
        a2[k] = a2[k] + aa[k].mul_pwr2(2.0); // adds 2 a_0 a_k, a_0 = 1
        uq[k] = q2[k] - a2[k].mulp(n1);
        cc[k] = cs_range(&cc, &a2, k, 0, k - 1).mulp(n1 * T::P::from_dd(recip_int(k)));
        // in the scaled variable every term of the x^(k-1) equation carries sigma^k: those built from order k - 1
        // alone (the d/dtau and x p' terms) gain one factor sigma, the Cauchy sums of index sum k none
        let sk = if T::TAN_F64 && ctx.mutate == 6 && k == 7 { 2.0 * sig } else { sig };
        let dp = dtau(ctx, &pp[k - 1], omega, rate).mul_pwr2(sk);
        let dm = dtau(ctx, &mm[k - 1], omega, rate).mul_pwr2(sk);
        // p_0 and p_k are zero, so the x p' and x c' p terms are k - 1 times these sums
        let cp = cs_range(&cc, &pp, k, 1, k - 1);
        let cm = cs_range(&cc, &mm, k, 1, k - 1);
        let xpx = pp[k - 1].mulf(kf - 1.0).mul_pwr2(sk);
        let xmx = mm[k - 1].mulf(kf - 1.0).mul_pwr2(sk);
        let cpm = cp + cm;
        let r3 = ((dp + xpx) - cp.mulf(kf - 1.0)) - cpm.mulp(nh);
        let r4 = ((dm + xmx) + cm.mulf(kf - 1.0)) + cpm.mulp(nh);
        // [m11 m12; m21 m22] = c [mu11 mu12; mu21 mu22]; det = c^2 delta, delta = -(k-1)(k-1+n)
        let mu11 = T::P::from_f64(1.0 - kf) - nh;
        let mu12 = -nh;
        let mu21 = nh;
        let mu22 = T::P::from_f64(kf - 1.0) + nh;
        let idel = T::P::one() / (-(T::P::from_f64(kf - 1.0) * (T::P::from_f64(kf - 1.0) + n)));
        pp[k] = ((r4.mulp(mu12) - r3.mulp(mu22)) * invc).mulp(idel);
        mm[k] = ((r3.mulp(mu21) - r4.mulp(mu11)) * invc).mulp(idel);
        if cut && tail.done(k, &[&pp[k], &mm[k], &aa[k], &cc[k]]) {
            for v in [&mut pp, &mut mm, &mut aa, &mut cc] {
                v.truncate(k + 1);
            }
            break;
        }
    }
    [pp, mm, aa, cc]
}

/// coefficient j of `horner(s, x)` on a jet lane, in the jet's own coefficient arithmetic (Horner's rule acts on a
/// jet coefficient by coefficient), the other coefficients zero
fn horner_at<T: Lane, const B: usize>(s: &[Fl<T, B>], x: DD, j: usize) -> Fl<T, B> {
    let mut out = Fl::<T, B>::zero();
    multidouble::field::horner_at(&mut out, s, x, j);
    out
}

/// the series `centre_series_at` keeps (`keep`, each of kc + 1 entries), in this order: the four fields p, m, a, c;
/// q^2, a^2, and a^2 before a_k (the value `centre_series` reads in (a a^2)_k); and the intermediates that enter a
/// product: (a a^2)_k, the factor of 1/(k + n - 1), (c a^2)_k over i < k, D p_(k-1), D m_(k-1), (c p)_k + (c m)_k,
/// r_3, r_4, the factors of 1/c_0 and of the inverse determinant for p_k and for m_k (two each); then omega (lane 0)
/// and 1/c_0
const C_SERIES: usize = 21;

/// `centre_series` for the coefficient of order j in the jet variable alone, into the series of `keep` (C_*), which
/// hold their coefficients below j from the calls for the lower orders: each coefficient j formed in the order
/// `centre_series` forms it, so that it is that coefficient bit for bit. The entries that `centre_series` reads while
/// they are still zero (a_k in a^2_k; p_k and m_k in q^2_k) are zero while those sums are formed, and a2_k and uq_k
/// as it reads them before a_k are kept apart (a2p, uqp). Jet lanes only, at rate zero, without the tangents' early
/// end. delta is the global's lane (omega = 2 pi / delta, kept).
pub fn centre_series_at<T: Lane, const B: usize>(
    ctx: &Ctx<B>,
    p1: &Fl<T, B>,
    c0: &Fl<T, B>,
    delta: &T,
    keep: &mut Vec<Vec<Fl<T, B>>>,
    j: usize,
) {
    debug_assert!(T::NJ > 0 && !tail_active::<T, B>(ctx), "centre_series_at: jet lanes");
    let kmax = ctx.kc;
    let z = Fl::<T, B>::zero();
    if keep.len() < C_SERIES {
        *keep = vec![vec![z; kmax + 1]; C_SERIES];
    }
    let [pp, mm, aa, cc, q2, a2, a2p, uq, uqp, au, ccu, dpp, dmm, cpm, r3s, r4s, pu, pv, mu, mv, kept] =
        &mut keep[..C_SERIES]
    else {
        unreachable!("twenty-one series")
    };
    let sig = series_scale(ctx.nodes[0]);
    let n = dim::<T, B>(ctx);
    let n1 = n - T::P::one();
    let nh = n.mul_f(0.5);
    let one = Fl::<T, B>::splat(DD::ONE);
    T::div_at(&T::splat(DD::TWO_PI), delta, j, &mut kept[0].0[0]);
    let omega = kept[0].0[0];
    aa[0].copy_at(&one, j);
    cc[0].copy_at(c0, j);
    pp[1].copy_at(&p1.mul_pwr2(sig), j);
    let m1 = -pp[1];
    mm[1].copy_at(&m1, j);
    aa[0].mul_at(&aa[0], j, &mut a2[0]);
    one.div_at(&cc[0], j, &mut kept[1]);
    // The sums of order k in three rounds, each formed together (sums_at): those on series formed
    // when k begins; a uq; c a2. Each reads what centre_series reads, so the order changes no bit.
    let (mut s, mut t, mut u, mut cp, mut cm) = (z, z, z, z, z);
    for k in 2..=kmax {
        let kf = k as f64;
        // p_k, m_k and a_k are zero where centre_series reads them before forming them
        let (pk, mk, ak) = (std::mem::replace(&mut pp[k], z), std::mem::replace(&mut mm[k], z), std::mem::replace(&mut aa[k], z));
        // JET_MUT_AT_ROUND_C's control forms a uq in the first round, before uq_k
        let early = ctx.mutate == JET_MUT_AT_ROUND_C;
        let mut round = vec![
            SumAt::sq(&mut t, pp, k),
            SumAt::sq(&mut u, mm, k),
            SumAt::sq(&mut a2p[k], aa, k),
            SumAt::new(&mut cp, cc, pp, k).range(1, k - 1),
            SumAt::new(&mut cm, cc, mm, k).range(1, k - 1),
        ];
        if early {
            round.push(SumAt::new(&mut s, aa, uq, k).range(0, k - 1));
        }
        sums_at(round, j);
        q2[k].copy_at(&(t + u), j);
        a2p[k].mulp_at(&n1, j, &mut t);
        uqp[k].copy_at(&(q2[k] - t), j);
        if !early {
            std::mem::swap(&mut uq[k], &mut uqp[k]);
            sums_at(vec![SumAt::new(&mut s, aa, uq, k).range(0, k - 1)], j);
            std::mem::swap(&mut uq[k], &mut uqp[k]);
        }
        aa[k] = ak;
        au[k].copy_at(&s.mul_pwr2(0.5), j);
        au[k].mulp_at(&(T::P::one() / (T::P::from_f64(kf) + n1)), j, &mut aa[k]);
        a2[k].copy_at(&(a2p[k] + aa[k].mul_pwr2(2.0)), j);
        a2[k].mulp_at(&n1, j, &mut t);
        uq[k].copy_at(&(q2[k] - t), j);
        sums_at(vec![SumAt::new(&mut ccu[k], cc, a2, k).range(0, k - 1)], j);
        ccu[k].mulp_at(&(n1 * T::P::from_dd(recip_int(k))), j, &mut cc[k]);
        dapply_at(ctx, &pp[k - 1], j, &mut dpp[k - 1]);
        dapply_at(ctx, &mm[k - 1], j, &mut dmm[k - 1]);
        dpp[k - 1].mul_t_at(&omega, j, &mut t);
        dmm[k - 1].mul_t_at(&omega, j, &mut u);
        let (dp, dm) = (t.mul_pwr2(sig), u.mul_pwr2(sig));
        let xpx = pp[k - 1].mulf(kf - 1.0).mul_pwr2(sig);
        let xmx = mm[k - 1].mulf(kf - 1.0).mul_pwr2(sig);
        pp[k] = pk;
        mm[k] = mk;
        cpm[k].copy_at(&(cp + cm), j);
        cpm[k].mulp_at(&nh, j, &mut t);
        r3s[k].copy_at(&(((dp + xpx) - cp.mulf(kf - 1.0)) - t), j);
        r4s[k].copy_at(&(((dm + xmx) + cm.mulf(kf - 1.0)) + t), j);
        let mu11 = T::P::from_f64(1.0 - kf) - nh;
        let mu12 = -nh;
        let mu21 = nh;
        let mu22 = T::P::from_f64(kf - 1.0) + nh;
        let idel = T::P::one() / (-(T::P::from_f64(kf - 1.0) * (T::P::from_f64(kf - 1.0) + n)));
        r4s[k].mulp_at(&mu12, j, &mut t);
        r3s[k].mulp_at(&mu22, j, &mut u);
        pu[k].copy_at(&(t - u), j);
        pu[k].mul_at(&kept[1], j, &mut pv[k]);
        pv[k].mulp_at(&idel, j, &mut pp[k]);
        r3s[k].mulp_at(&mu21, j, &mut t);
        r4s[k].mulp_at(&mu11, j, &mut u);
        mu[k].copy_at(&(t - u), j);
        mu[k].mul_at(&kept[1], j, &mut mv[k]);
        mv[k].mulp_at(&idel, j, &mut mm[k]);
    }
}

/// `centre_state` for the coefficient of order j alone (`centre_series_at`, then each field's sum at coefficient j)
pub fn centre_state_at<T: Lane, const B: usize>(
    ctx: &Ctx<B>,
    p1: &Fl<T, B>,
    c0: &Fl<T, B>,
    delta: &T,
    keep: &mut Vec<Vec<Fl<T, B>>>,
    j: usize,
) -> State<T, B> {
    centre_series_at(ctx, p1, c0, delta, keep, j);
    let x = DD::from_f64(ctx.nodes[0]).mul_pwr2(1.0 / series_scale(ctx.nodes[0]));
    std::array::from_fn(|f| horner_at(&keep[f], x, j))
}

pub fn centre_state<T: Lane, const B: usize>(ctx: &Ctx<B>, p1: &Fl<T, B>, c0: &Fl<T, B>, omega: T, rate: &Rate) -> State<T, B> {
    let s = centre_series(ctx, p1, c0, omega, rate);
    let x = DD::from_f64(ctx.nodes[0]).mul_pwr2(1.0 / series_scale(ctx.nodes[0]));
    [horner(&s[0], x), horner(&s[1], x), horner(&s[2], x), horner(&s[3], x)]
}

// ---------------------------------------------------------------------------------------------------------------
// Taylor stepping in x
// ---------------------------------------------------------------------------------------------------------------

/// Taylor coefficients 1..=w.kt of the state about x0, order 0 in w.c[0..4] (p, m, a, c): the recursion of
/// `Dss::taylor_coeffs` at the given omega, its tau derivatives shifted by `w.rate`. The f64 lanes (`VAL_F64`,
/// `TAN_F64`) form it one lane vector at a time, by default reading 9 or 10 series per order (`taylor_coeffs_lean`,
/// `taylor_coeffs_tilted_lean`), otherwise as `cols_form` says (`taylor_coeffs_cols`, `taylor_coeffs_tilted_cols`,
/// `taylor_coeffs_tilted`), bitwise the same.
#[inline(always)]
pub fn taylor_coeffs<T: Lane, const B: usize>(ctx: &Ctx<B>, x0: f64, omega: T, w: &mut Work<T, B>) {
    let lanes = (T::VAL_F64 || T::TAN_F64) && !by_fields();
    let form = if lanes { cols_form() } else { COLS_LEAN };
    if let Some(t) = ctx.tilt.as_ref().filter(|t| t.covers(x0)) {
        return match form {
            _ if !lanes => taylor_coeffs_tilted(ctx, t, x0, omega, w),
            COLS_LEAN => taylor_coeffs_tilted_lean::<T, B, true>(ctx, t, x0, omega, w),
            COLS_STORED => taylor_coeffs_tilted_cols(ctx, t, x0, omega, w),
            _ => taylor_coeffs_tilted(ctx, t, x0, omega, w),
        };
    }
    if lanes {
        if form == COLS_LEAN {
            taylor_coeffs_lean::<T, B, true>(ctx, x0, omega, w)
        } else if fuse_sd() {
            taylor_coeffs_cols::<T, B, true, true>(ctx, x0, omega, w)
        } else {
            taylor_coeffs_cols::<T, B, false, true>(ctx, x0, omega, w)
        }
    } else {
        taylor_coeffs_fields(ctx, x0, omega, w)
    }
}

// Tests only: `taylor_coeffs` takes the field-wide form (`taylor_coeffs_fields`) on the f64 lanes too, on this thread,
// the reference of the lane-vector form's bit-identity checks
#[cfg(test)]
thread_local!(pub(crate) static BY_FIELDS: std::cell::Cell<bool> = const { std::cell::Cell::new(false) });

#[inline(always)]
fn by_fields() -> bool {
    #[cfg(test)]
    return BY_FIELDS.with(|f| f.get());
    #[cfg(not(test))]
    false
}

// Tests only: `taylor_coeffs_cols` takes the given form of its two sums on this thread; None is the target's own
#[cfg(test)]
thread_local!(pub(crate) static FUSE_SD: std::cell::Cell<Option<bool>> = const { std::cell::Cell::new(None) });

/// whether the lane-vector form builds ps, pd, gs and gd inside its two sums (`lane_cs_sd`) or stores them first; both
/// give the same bits. Building them reads 11 series per order instead of 14 at the cost of O(k) more adds per order:
/// the faster form on x86-64, where the f64 Jacobian waits on cache misses, and the slower on aarch64
#[inline(always)]
pub(crate) fn fuse_sd() -> bool {
    #[cfg(test)]
    if let Some(f) = FUSE_SD.with(|f| f.get()) {
        // the control of cols_tests' check of which form ran: COLS_MUT_FUSE ignores the request
        if std::env::var_os("COLS_MUT_FUSE").is_none() {
            return f;
        }
    }
    cfg!(target_arch = "x86_64")
}

/// `cols_form`: the f64 lanes' recursion reads 9 series per order across their whole history (10 on the tilted
/// segment), the 12-sum recursion's count: `taylor_coeffs_lean`, `taylor_coeffs_tilted_lean`. The default.
pub const COLS_LEAN: u8 = 0;
/// `cols_form`: the sums read their operands stored, 14 series per order (11 with `fuse_sd`):
/// `taylor_coeffs_cols`, `taylor_coeffs_tilted_cols`. HP_COLS_FORM=stored
pub const COLS_STORED: u8 = 1;
/// `cols_form`: as COLS_STORED, the tilted segment field-wide (`taylor_coeffs_tilted`). HP_COLS_FORM=fieldtilt
pub const COLS_FIELD_TILT: u8 = 2;

// Tests only: `taylor_coeffs` takes the given COLS_* form on the f64 lanes on this thread; None is the default, or
// COLS_STORED where FUSE_SD asks for one of that form's sums
#[cfg(test)]
thread_local!(pub(crate) static COLS_FORM: std::cell::Cell<Option<u8>> = const { std::cell::Cell::new(None) });

/// The form of the f64 lanes' recursion (COLS_*), all of the same bits, from HP_COLS_FORM once per process: "stored"
/// and "fieldtilt" choose those forms, anything else COLS_LEAN. Order k of every form reads coefficients 0..=k of
/// each series it sums, so the series it sums, times k + 1 coefficients of B lane vectors, must stay in a thread's
/// share of the cache from one order to the next; at M 320 on `Fun<4>` lanes the 14 series of COLS_STORED do not.
#[inline(always)]
pub(crate) fn cols_form() -> u8 {
    #[cfg(test)]
    {
        // the control of cols_tests' check of which form ran: COLS_MUT_FUSE ignores the request
        let control = std::env::var_os("COLS_MUT_FUSE").is_some();
        if let Some(f) = COLS_FORM.with(|f| f.get()).filter(|_| !control) {
            return f;
        }
        if FUSE_SD.with(|f| f.get()).is_some() && !control {
            return COLS_STORED;
        }
    }
    static FORM: std::sync::OnceLock<u8> = std::sync::OnceLock::new();
    *FORM.get_or_init(|| match std::env::var("HP_COLS_FORM").as_deref() {
        Ok("stored") => COLS_STORED,
        Ok("fieldtilt") => COLS_FIELD_TILT,
        _ => COLS_LEAN,
    })
}

/// `taylor_coeffs` with each operation on whole fields: every Cauchy sum runs over all B lane vectors before the next
fn taylor_coeffs_fields<T: Lane, const B: usize>(ctx: &Ctx<B>, x0: f64, omega: T, w: &mut Work<T, B>) {
    let kt = w.kt;
    let rate = w.rate;
    let [p, m, a, c] = &mut w.c[..] else { unreachable!("four fields") };
    let [a2, q2, g, h, pth, mth, ww, vv, uq, ps, pd, gs, gd, jp, jm] = &mut w.aux[..N_AUX] else {
        unreachable!("fifteen scratch series")
    };
    let n1 = dim::<T, B>(ctx) - T::P::one();
    let x0d = DD::from_f64(x0);
    let inv_x0 = DD::ONE / x0d;
    let x2 = [x0d * x0d, x0d.mul_f(2.0), DD::ONE];
    let mut iw0 = Fl::<T, B>::zero();
    let mut iv0 = Fl::<T, B>::zero();
    for k in 0..kt {
        let kf = k as f64;
        a2[k] = cs_sq(a, k);
        q2[k] = cs_sq(p, k) + cs_sq(m, k);
        g[k] = (cs(c, a2, k) - c[k]).mulp(n1);
        // a q2 - (n - 1) a a2 as one sum
        uq[k] = q2[k] - a2[k].mulp(n1);
        h[k] = cs(a, uq, k) + a[k].mulp(n1);
        pth[k] = dtau(ctx, &p[k], omega, &rate);
        mth[k] = dtau(ctx, &m[k], omega, &rate);
        let mut xp = pth[k].muls(x0d);
        let mut xm = mth[k].muls(x0d);
        if k > 0 {
            xp = xp + pth[k - 1];
            xm = xm + mth[k - 1];
        }
        // the right sides rp and rm from their difference s and sum d
        ps[k] = p[k] + m[k];
        pd[k] = p[k] - m[k];
        gs[k] = g[k] + c[k].mulp(n1);
        gd[k] = g[k] - c[k];
        let s = cs(gs, ps, k) - (xp - xm);
        let d = cs(gd, pd, k) - (xp + xm);
        let rp = (d + s).mul_pwr2(0.5);
        let rm = (d - s).mul_pwr2(0.5);
        let ik = inv_x0 * recip_int(k + 1);
        c[k + 1] = (g[k] - c[k].mulf(kf)).muls(ik);
        a[k + 1] = (h[k].mulf(0.5) - a[k].mulf(kf)).muls(ik);
        // W = x (x - c), V = x (x + c)
        let mut xc = c[k].muls(x0d);
        if k > 0 {
            xc = xc + c[k - 1];
        }
        if k <= 2 {
            ww[k] = (-xc).adds(x2[k]);
            vv[k] = xc.adds(x2[k]);
        } else {
            ww[k] = -xc;
            vv[k] = xc;
        }
        if k == 0 {
            iw0 = Fl::<T, B>::splat(DD::ONE) / ww[0];
            iv0 = Fl::<T, B>::splat(DD::ONE) / vv[0];
        }
        let ik1 = recip_int(k + 1);
        let (sp, sm) = if k >= 1 {
            (cs_range(ww, jp, k + 1, 1, k), cs_range(vv, jm, k + 1, 1, k))
        } else {
            (Fl::zero(), Fl::zero())
        };
        jp[k + 1] = (rp - sp) * iw0;
        jm[k + 1] = (rm - sm) * iv0;
        p[k + 1] = jp[k + 1].muls(ik1);
        m[k + 1] = jm[k + 1].muls(ik1);
    }
}

/// the scratch series of the tilted chart past N_AUX: x, x_xi and x_theta at each grid angle, the right sides of the
/// p and m equations before their factor x_xi, and x - c - omega x_theta, x + c - omega x_theta
const N_AUX_TILT: usize = N_AUX + 7;

/// the Taylor coefficients in t = xi - xi0 of beta(xi) = 16 s^2 (1 - s)^2, s = (xi - xa)/(xb - xa), a quartic
fn beta_series(xi0: f64, xa: f64, xb: f64) -> [DD; 5] {
    let l = DD::from_f64(xb) - DD::from_f64(xa);
    let s = (DD::from_f64(xi0) - DD::from_f64(xa)) / l;
    let s2 = s * s;
    let s3 = s2 * s;
    let s4 = s2 * s2;
    let c16 = DD::from_f64(16.0);
    let l2 = l * l;
    [
        c16 * ((s2 - s3.mul_f(2.0)) + s4),
        c16 * ((s.mul_f(2.0) - s2.mul_f(6.0)) + s3.mul_f(4.0)) / l,
        c16 * ((DD::ONE - s.mul_f(6.0)) + s2.mul_f(6.0)) / l2,
        c16 * (s.mul_f(4.0) - DD::from_f64(2.0)) / (l2 * l),
        c16 / (l2 * l2),
    ]
}

/// `taylor_coeffs` on the tilted segment (`Ctx::tilt`, notes/LOW_D_CONTINUE.md section 3): the series in
/// t = xi - xi0 of the equations in xi,
///   x c_xi = x_xi G,  x a_xi = x_xi H / 2,
///   x (x - c - omega x_theta) p_xi = x_xi (G p - c p + (n/2) c (p + m) - omega x p_theta),
///   x (x + c - omega x_theta) m_xi = x_xi (c m - G m - (n/2) c (p + m) - omega x m_theta),
/// with x = xi + h beta(xi) a quartic in t at each grid angle and theta derivatives at fixed xi. G and H are those of
/// the march in x. With h = 0 these are that march's equations (its products in another order, so other bits).
fn taylor_coeffs_tilted<T: Lane, const B: usize>(ctx: &Ctx<B>, t: &Tilt<B>, x0: f64, omega: T, w: &mut Work<T, B>) {
    let kt = w.kt;
    let rate = w.rate;
    if w.aux.len() < N_AUX_TILT {
        w.aux.resize(N_AUX_TILT, vec![Fl::<T, B>::zero(); kt + 2]);
    }
    let [p, m, a, c] = &mut w.c[..] else { unreachable!("four fields") };
    let [a2, q2, g, h, pth, mth, ww, vv, uq, ps, pd, gs, gd, jp, jm, xs, xi, xt, rps, rms, yw, yv] =
        &mut w.aux[..N_AUX_TILT]
    else {
        unreachable!("twenty-two scratch series")
    };
    let n1 = dim::<T, B>(ctx) - T::P::one();
    let ix0 = tilt_x_series(t, x0, kt, xs, xi, xt);
    let mut iw0 = Fl::<T, B>::zero();
    let mut iv0 = Fl::<T, B>::zero();
    for k in 0..kt {
        a2[k] = cs_sq(a, k);
        q2[k] = cs_sq(p, k) + cs_sq(m, k);
        g[k] = (cs(c, a2, k) - c[k]).mulp(n1);
        uq[k] = q2[k] - a2[k].mulp(n1);
        h[k] = cs(a, uq, k) + a[k].mulp(n1);
        pth[k] = dtau(ctx, &p[k], omega, &rate);
        mth[k] = dtau(ctx, &m[k], omega, &rate);
        let xp = cs_range(xs, pth, k, 0, k.min(4));
        let xm = cs_range(xs, mth, k, 0, k.min(4));
        // the right sides from their difference s and sum d, as in `taylor_coeffs_fields`
        ps[k] = p[k] + m[k];
        pd[k] = p[k] - m[k];
        gs[k] = g[k] + c[k].mulp(n1);
        gd[k] = g[k] - c[k];
        let s = cs(gs, ps, k) - (xp - xm);
        let d = cs(gd, pd, k) - (xp + xm);
        rps[k] = (d + s).mul_pwr2(0.5);
        rms[k] = (d - s).mul_pwr2(0.5);
        let ik1 = recip_int(k + 1);
        // x c_xi = x_xi G and x a_xi = x_xi H / 2: (k + 1) x_0 c_(k+1) = (x_xi G)_k - sum_{j=1..k} (k + 1 - j) x_j c_(k+1-j)
        let gx = cs_range(xi, g, k, 0, k.min(3));
        let hx = cs_range(xi, h, k, 0, k.min(3)).mulf(0.5);
        let (sc, sa) = if k >= 1 {
            (
                cs_w(xs, c, k + 1, 1, k.min(4), |j| (k + 1 - j) as f64),
                cs_w(xs, a, k + 1, 1, k.min(4), |j| (k + 1 - j) as f64),
            )
        } else {
            (Fl::zero(), Fl::zero())
        };
        c[k + 1] = ((gx - sc) * ix0).muls(ik1);
        a[k + 1] = ((hx - sa) * ix0).muls(ik1);
        // W = x (x - c - omega x_theta), V = x (x + c - omega x_theta), both with c_k known
        let ot = xt[k].mul_t(omega);
        yw[k] = (xs[k] - c[k]) - ot;
        yv[k] = (xs[k] + c[k]) - ot;
        ww[k] = cs_range(xs, yw, k, 0, k.min(4));
        vv[k] = cs_range(xs, yv, k, 0, k.min(4));
        if k == 0 {
            iw0 = Fl::<T, B>::splat(DD::ONE) / ww[0];
            iv0 = Fl::<T, B>::splat(DD::ONE) / vv[0];
        }
        let (sp, sm) = if k >= 1 {
            (cs_range(ww, jp, k + 1, 1, k), cs_range(vv, jm, k + 1, 1, k))
        } else {
            (Fl::zero(), Fl::zero())
        };
        let rpx = cs_range(xi, rps, k, 0, k.min(3));
        let rmx = cs_range(xi, rms, k, 0, k.min(3));
        jp[k + 1] = (rpx - sp) * iw0;
        jm[k + 1] = (rmx - sm) * iv0;
        p[k + 1] = jp[k + 1].muls(ik1);
        m[k + 1] = jm[k + 1].muls(ik1);
    }
}

/// the chart's series of a tilted step at x0, orders 0..=kt, as both forms of the step read them: x, x_xi and x_theta
/// at each grid angle, and 1 / x at x0
fn tilt_x_series<T: Lane, const B: usize>(
    t: &Tilt<B>,
    x0: f64,
    kt: usize,
    xs: &mut [Fl<T, B>],
    xi: &mut [Fl<T, B>],
    xt: &mut [Fl<T, B>],
) -> Fl<T, B> {
    let be = beta_series(x0, t.xa, t.xb);
    let hh = Fl::<T, B>::cst(&t.h);
    let hq = Fl::<T, B>::cst(&t.hp);
    let chart = t.mutate != TILT_MUT_NOCHART;
    for j in 0..=kt {
        xs[j] = Fl::zero();
        xi[j] = Fl::zero();
        xt[j] = Fl::zero();
    }
    // x = xi0 + t + h beta, x_xi = 1 + h beta'(xi), x_theta = hp beta (zero in the control)
    for j in 0..5.min(kt + 1) {
        xs[j] = hh.muls(be[j]);
        if chart {
            xt[j] = hq.muls(be[j]);
        }
    }
    xs[0] = xs[0].adds(DD::from_f64(x0));
    if kt >= 1 {
        xs[1] = xs[1].adds(DD::ONE);
    }
    for j in 0..4.min(kt + 1) {
        xi[j] = hh.muls(be[j + 1].mul_f((j + 1) as f64));
    }
    xi[0] = xi[0].adds(DD::ONE);
    Fl::<T, B>::splat(DD::ONE) / xs[0]
}

/// `taylor_coeffs_tilted` one lane vector at a time, for the f64 lanes, as `taylor_coeffs_cols` is the plain step's:
/// at each order the tau derivatives first, then the rest of the order for lane vector b, then b + 1. Each sum is its
/// lane vector's alone (`lane_cs`, `lane_sq`, `lane_cs_w`) and every other operation the field operation's on that
/// vector, so the coefficients are the field-wide form's bit for bit. A vector's operands stay in registers and cache,
/// where each field operation of the field-wide form copies whole fields in and out.
fn taylor_coeffs_tilted_cols<T: Lane, const B: usize>(
    ctx: &Ctx<B>,
    t: &Tilt<B>,
    x0: f64,
    omega: T,
    w: &mut Work<T, B>,
) {
    let kt = w.kt;
    let rate = w.rate;
    if w.aux.len() < N_AUX_TILT {
        w.aux.resize(N_AUX_TILT, vec![Fl::<T, B>::zero(); kt + 2]);
    }
    let [p, m, a, c] = &mut w.c[..] else { unreachable!("four fields") };
    let [a2, q2, g, h, pth, mth, ww, vv, uq, ps, pd, gs, gd, jp, jm, xs, xi, xt, rps, rms, yw, yv] =
        &mut w.aux[..N_AUX_TILT]
    else {
        unreachable!("twenty-two scratch series")
    };
    let n1 = dim::<T, B>(ctx) - T::P::one();
    let ix0 = tilt_x_series(t, x0, kt, xs, xi, xt);
    let one = T::splat(DD::ONE);
    let mut iw0 = [T::zero(); B];
    let mut iv0 = [T::zero(); B];
    for k in 0..kt {
        pth[k] = dtau(ctx, &p[k], omega, &rate);
        mth[k] = dtau(ctx, &m[k], omega, &rate);
        // `Fl::muls` splats its double-double factor so
        let ik1 = DV::splat(recip_int(k + 1));
        for b in 0..B {
            let a2k = lane_sq(a, k, b);
            a2[k].0[b] = a2k;
            let q2k = lane_sq(p, k, b) + lane_sq(m, k, b);
            q2[k].0[b] = q2k;
            let gk = (lane_cs(c, a2, k, 0, k, b) - c[k].0[b]).mulp(n1);
            g[k].0[b] = gk;
            uq[k].0[b] = q2k - a2k.mulp(n1);
            let hk = lane_cs(a, uq, k, 0, k, b) + a[k].0[b].mulp(n1);
            h[k].0[b] = hk;
            let xp = lane_cs(xs, pth, k, 0, k.min(4), b);
            let xm = lane_cs(xs, mth, k, 0, k.min(4), b);
            ps[k].0[b] = p[k].0[b] + m[k].0[b];
            pd[k].0[b] = p[k].0[b] - m[k].0[b];
            gs[k].0[b] = gk + c[k].0[b].mulp(n1);
            gd[k].0[b] = gk - c[k].0[b];
            let s = lane_cs(gs, ps, k, 0, k, b) - (xp - xm);
            let d = lane_cs(gd, pd, k, 0, k, b) - (xp + xm);
            rps[k].0[b] = (d + s).mul_pwr2(0.5);
            rms[k].0[b] = (d - s).mul_pwr2(0.5);
            let gx = lane_cs(xi, g, k, 0, k.min(3), b);
            let hx = lane_cs(xi, h, k, 0, k.min(3), b).mulf(0.5);
            let (sc, sa) = if k >= 1 {
                (
                    lane_cs_w(xs, c, k + 1, 1, k.min(4), b, |j| (k + 1 - j) as f64),
                    lane_cs_w(xs, a, k + 1, 1, k.min(4), b, |j| (k + 1 - j) as f64),
                )
            } else {
                (T::zero(), T::zero())
            };
            c[k + 1].0[b] = ((gx - sc) * ix0.0[b]).mulc(ik1);
            a[k + 1].0[b] = ((hx - sa) * ix0.0[b]).mulc(ik1);
            let ot = xt[k].0[b] * omega;
            yw[k].0[b] = (xs[k].0[b] - c[k].0[b]) - ot;
            yv[k].0[b] = (xs[k].0[b] + c[k].0[b]) - ot;
            let wk = lane_cs(xs, yw, k, 0, k.min(4), b);
            let vk = lane_cs(xs, yv, k, 0, k.min(4), b);
            ww[k].0[b] = wk;
            vv[k].0[b] = vk;
            if k == 0 {
                iw0[b] = one / wk;
                iv0[b] = one / vk;
            }
            let (sp, sm) = if k >= 1 {
                (lane_cs(ww, jp, k + 1, 1, k, b), lane_cs(vv, jm, k + 1, 1, k, b))
            } else {
                (T::zero(), T::zero())
            };
            let rpx = lane_cs(xi, rps, k, 0, k.min(3), b);
            let rmx = lane_cs(xi, rms, k, 0, k.min(3), b);
            let jpk = (rpx - sp) * iw0[b];
            let jmk = (rmx - sm) * iv0[b];
            jp[k + 1].0[b] = jpk;
            jm[k + 1].0[b] = jmk;
            p[k + 1].0[b] = jpk.mulc(ik1);
            m[k + 1].0[b] = jmk.mulc(ik1);
        }
        if k == 0 && (ctx.mutate == COLS_MUT_ULP || ctx.mutate == COLS_MUT_ULP_TILT) {
            ulp_up(&mut p[1].0[0]);
        }
    }
}

/// `taylor_coeffs_tilted_cols` reading 10 series per order across their history, where it reads 14, as
/// `taylor_coeffs_lean` does for the plain step: the same operations on the same values, so the same bits. W and V
/// are each their own sum here, so both stay stored. For each lane vector, W p' and V m' come right after the column
/// of p and m, while jp and jm are in cache.
fn taylor_coeffs_tilted_lean<T: Lane, const B: usize, const PACK: bool>(
    ctx: &Ctx<B>,
    t: &Tilt<B>,
    x0: f64,
    omega: T,
    w: &mut Work<T, B>,
) {
    let kt = w.kt;
    let rate = w.rate;
    if w.aux.len() < N_AUX_TILT {
        w.aux.resize(N_AUX_TILT, vec![Fl::<T, B>::zero(); kt + 2]);
    }
    let [p, m, a, c] = &mut w.c[..] else { unreachable!("four fields") };
    // ps and pd stay unwritten: the sums form them from the column of p and m
    let [a2, q2, g, h, pth, mth, ww, vv, uq, _, _, gs, gd, jp, jm, xs, xi, xt, rps, rms, yw, yv] =
        &mut w.aux[..N_AUX_TILT]
    else {
        unreachable!("twenty-two scratch series")
    };
    let n1 = dim::<T, B>(ctx) - T::P::one();
    let ix0 = tilt_x_series(t, x0, kt, xs, xi, xt);
    let one = T::splat(DD::ONE);
    let ri = recips(kt);
    let mut col = PmCol::<T>::new(kt);
    let mut iw0 = [T::zero(); B];
    let mut iv0 = [T::zero(); B];
    for k in 0..kt {
        pth[k] = dtau(ctx, &p[k], omega, &rate);
        mth[k] = dtau(ctx, &m[k], omega, &rate);
        let ik1 = ri[k + 1];
        for i in 0..B {
            let b = snake::<B>(k, i);
            // W = x (x - c - omega x_theta), V = x (x + c - omega x_theta), both with c_k known
            let ot = xt[k].0[b] * omega;
            yw[k].0[b] = (xs[k].0[b] - c[k].0[b]) - ot;
            yv[k].0[b] = (xs[k].0[b] + c[k].0[b]) - ot;
            let wk = lane_cs(xs, yw, k, 0, k.min(4), b);
            let vk = lane_cs(xs, yv, k, 0, k.min(4), b);
            store_term::<T, B, PACK>(ww, k, b, wk);
            store_term::<T, B, PACK>(vv, k, b, vk);
            if k == 0 {
                iw0[b] = one / wk;
                iv0[b] = one / vk;
            }
            fill_col::<T, B, PACK>(&mut col, p, m, jp, jm, &ri, k, b);
            let (sp, sm) = if k >= 1 {
                (scratch_sum::<T, B, PACK>(ww, jp, k + 1, 1, k, b), scratch_sum::<T, B, PACK>(vv, jm, k + 1, 1, k, b))
            } else {
                (T::zero(), T::zero())
            };
            let a2k = lane_sq(a, k, b);
            a2[k].0[b] = a2k;
            let q2k = col.q2(k);
            q2[k].0[b] = q2k;
            let gk = (lane_cs(c, a2, k, 0, k, b) - c[k].0[b]).mulp(n1);
            g[k].0[b] = gk;
            uq[k].0[b] = q2k - a2k.mulp(n1);
            let hk = lane_cs(a, uq, k, 0, k, b) + a[k].0[b].mulp(n1);
            h[k].0[b] = hk;
            let xp = lane_cs(xs, pth, k, 0, k.min(4), b);
            let xm = lane_cs(xs, mth, k, 0, k.min(4), b);
            store_term::<T, B, PACK>(gs, k, b, gk + c[k].0[b].mulp(n1));
            store_term::<T, B, PACK>(gd, k, b, gk - c[k].0[b]);
            let (ss, sd) = col_sums::<T, B, PACK>(&col, gs, gd, k, b);
            let s = ss - (xp - xm);
            let d = sd - (xp + xm);
            rps[k].0[b] = (d + s).mul_pwr2(0.5);
            rms[k].0[b] = (d - s).mul_pwr2(0.5);
            let gx = lane_cs(xi, g, k, 0, k.min(3), b);
            let hx = lane_cs(xi, h, k, 0, k.min(3), b).mulf(0.5);
            let (sc, sa) = if k >= 1 {
                (
                    lane_cs_w(xs, c, k + 1, 1, k.min(4), b, |j| (k + 1 - j) as f64),
                    lane_cs_w(xs, a, k + 1, 1, k.min(4), b, |j| (k + 1 - j) as f64),
                )
            } else {
                (T::zero(), T::zero())
            };
            c[k + 1].0[b] = ((gx - sc) * ix0.0[b]).mulc(ik1);
            a[k + 1].0[b] = ((hx - sa) * ix0.0[b]).mulc(ik1);
            let rpx = lane_cs(xi, rps, k, 0, k.min(3), b);
            let rmx = lane_cs(xi, rms, k, 0, k.min(3), b);
            let jpk = (rpx - sp) * iw0[b];
            let jmk = (rmx - sm) * iv0[b];
            store_term::<T, B, PACK>(jp, k + 1, b, jpk);
            store_term::<T, B, PACK>(jm, k + 1, b, jmk);
            p[k + 1].0[b] = jpk.mulc(ik1);
            m[k + 1].0[b] = jmk.mulc(ik1);
        }
        if k == 0 && (ctx.mutate == COLS_MUT_ULP || ctx.mutate == COLS_MUT_ULP_TILT) {
            ulp_up(&mut p[1].0[0]);
        }
    }
}

/// `taylor_coeffs_cols` reading 9 series per order across their history, where its stored form reads 14 and its
/// fused form 11: a, c, a2, uq, gs, gd, jp, jm and vv, as many as the recursion of 12 sums read. The sums and their
/// operands are the stored form's, so are its bits. For each lane vector, p_1..p_(k-1) are formed again from jp, as
/// the recursion forms p_i = jp_i / i, into a column that serves the squares and the sums of p + m and p - m
/// (`PmCol`); likewise m from jm. W_i is -V_i for i >= 3, as the recursion forms both, so W p' reads V. The lane
/// vectors run forward on even orders and backward on odd ones (`snake`), so that an order starts on the vectors
/// whose series the previous order touched last.
pub(crate) fn taylor_coeffs_lean<T: Lane, const B: usize, const PACK: bool>(ctx: &Ctx<B>, x0: f64, omega: T, w: &mut Work<T, B>) {
    let kt = w.kt;
    let rate = w.rate;
    let [p, m, a, c] = &mut w.c[..] else { unreachable!("four fields") };
    // ps and pd stay unwritten: the sums form them from the column of p and m
    let [a2, q2, g, h, pth, mth, ww, vv, uq, _, _, gs, gd, jp, jm] = &mut w.aux[..N_AUX] else {
        unreachable!("fifteen scratch series")
    };
    let n1 = dim::<T, B>(ctx) - T::P::one();
    let x0d = DD::from_f64(x0);
    let inv_x0 = DD::ONE / x0d;
    // the double-double constants as `Fl::muls` and `Fl::adds` splat them
    let sx0 = DV::splat(x0d);
    let x2 = [x0d * x0d, x0d.mul_f(2.0), DD::ONE].map(DV::splat);
    let one = T::splat(DD::ONE);
    let ri = recips(kt);
    let mut col = PmCol::<T>::new(kt);
    let mut iw0 = [T::zero(); B];
    let mut iv0 = [T::zero(); B];
    for k in 0..kt {
        let kf = k as f64;
        pth[k] = dtau(ctx, &p[k], omega, &rate);
        mth[k] = dtau(ctx, &m[k], omega, &rate);
        let ik = DV::splat(inv_x0 * recip_int(k + 1));
        let ik1 = ri[k + 1];
        for i in 0..B {
            let b = snake::<B>(k, i);
            // W = x (x - c), V = x (x + c)
            let mut xc = c[k].0[b].mulc(sx0);
            if k > 0 {
                xc = xc + c[k - 1].0[b];
            }
            let (wk, vk) = if k <= 2 { ((-xc).addc(x2[k]), xc.addc(x2[k])) } else { (-xc, xc) };
            store_term::<T, B, PACK>(ww, k, b, wk);
            store_term::<T, B, PACK>(vv, k, b, vk);
            if k == 0 {
                iw0[b] = one / wk;
                iv0[b] = one / vk;
            }
            fill_col::<T, B, PACK>(&mut col, p, m, jp, jm, &ri, k, b);
            let (sp, sm) = if k >= 1 { wv_sums::<T, B, PACK>(ww, vv, jp, jm, k, b) } else { (T::zero(), T::zero()) };
            let a2k = lane_sq(a, k, b);
            a2[k].0[b] = a2k;
            let q2k = col.q2(k);
            q2[k].0[b] = q2k;
            let gk = (lane_cs(c, a2, k, 0, k, b) - c[k].0[b]).mulp(n1);
            g[k].0[b] = gk;
            uq[k].0[b] = q2k - a2k.mulp(n1);
            let hk = lane_cs(a, uq, k, 0, k, b) + a[k].0[b].mulp(n1);
            h[k].0[b] = hk;
            let mut xp = pth[k].0[b].mulc(sx0);
            let mut xm = mth[k].0[b].mulc(sx0);
            if k > 0 {
                xp = xp + pth[k - 1].0[b];
                xm = xm + mth[k - 1].0[b];
            }
            store_term::<T, B, PACK>(gs, k, b, gk + c[k].0[b].mulp(n1));
            store_term::<T, B, PACK>(gd, k, b, gk - c[k].0[b]);
            let (ss, sd) = col_sums::<T, B, PACK>(&col, gs, gd, k, b);
            let s = ss - (xp - xm);
            let d = sd - (xp + xm);
            let rp = (d + s).mul_pwr2(0.5);
            let rm = (d - s).mul_pwr2(0.5);
            c[k + 1].0[b] = (gk - c[k].0[b].mulf(kf)).mulc(ik);
            a[k + 1].0[b] = (hk.mulf(0.5) - a[k].0[b].mulf(kf)).mulc(ik);
            let jpk = (rp - sp) * iw0[b];
            let jmk = (rm - sm) * iv0[b];
            store_term::<T, B, PACK>(jp, k + 1, b, jpk);
            store_term::<T, B, PACK>(jm, k + 1, b, jmk);
            p[k + 1].0[b] = jpk.mulc(ik1);
            m[k + 1].0[b] = jmk.mulc(ik1);
        }
        if k == 0 && ctx.mutate == COLS_MUT_ULP {
            ulp_up(&mut p[1].0[0]);
        }
    }
}

/// lane vector i of order k in the lean forms' order: forward on even orders, backward on odd ones. Each vector's
/// work of an order is its own, so the order of the vectors changes no bit.
#[inline(always)]
fn snake<const B: usize>(k: usize, i: usize) -> usize {
    if k.is_multiple_of(2) {
        i
    } else {
        B - 1 - i
    }
}

/// 1/i for i = 0..=kt + 1 (1 at i = 0) as the recursion's p_i = jp_i / i splats it (`Fl::muls`)
fn recips(kt: usize) -> Vec<DV> {
    (0..kt + 2).map(|i| DV::splat(recip_int(i.max(1)))).collect()
}

/// One lane vector's coefficients p_0..=p_k and m_0..=m_k for the lean forms, in a column of their own (`Fl<T, 1>`,
/// so that multidouble's lane sums read it as a field of one vector)
struct PmCol<T: Lane> {
    p: Vec<Fl<T, 1>>,
    m: Vec<Fl<T, 1>>,
}

impl<T: Lane> PmCol<T> {
    fn new(kt: usize) -> Self {
        PmCol { p: vec![Fl::zero(); kt + 1], m: vec![Fl::zero(); kt + 1] }
    }

    /// p_0..=p_k and m_0..=m_k of lane vector b: p_0 and p_k as stored, and p_i = jp_i / i between, as the recursion
    /// formed them (so bitwise the stored p_i); the same for m
    #[inline(always)]
    #[allow(clippy::too_many_arguments)]
    fn fill<const B: usize, const BJ: usize>(
        &mut self,
        p: &[Fl<T, B>],
        m: &[Fl<T, B>],
        jp: &[Fl<T, BJ>],
        jm: &[Fl<T, BJ>],
        ri: &[DV],
        k: usize,
        b: usize,
        bj: usize,
    ) {
        self.p[0].0[0] = p[0].0[b];
        self.m[0].0[0] = m[0].0[b];
        for i in 1..k {
            self.p[i].0[0] = jp[i].0[bj].mulc(ri[i]);
            self.m[i].0[0] = jm[i].0[bj].mulc(ri[i]);
        }
        if k > 0 {
            self.p[k].0[0] = p[k].0[b];
            self.m[k].0[0] = m[k].0[b];
        }
    }

    /// cs_sq(p, k) + cs_sq(m, k) of the column (multidouble's `cs_sq_lane_into`, bitwise `lane_sq` on p and m)
    #[inline(always)]
    fn q2(&self, k: usize) -> T {
        let (mut sp, mut sm) = (T::zero(), T::zero());
        cs_sq_lane_into(&mut sp, 0, &self.p, k);
        cs_sq_lane_into(&mut sm, 0, &self.m, k);
        sp + sm
    }

    /// lane vector b of cs(gs, ps, k) and cs(gd, pd, k), ps = p + m and pd = p - m formed term by term from the
    /// column: each sum's products and their order j = 0..=k are `lane_cs`'s on the stored ps and pd, so the bits are
    /// the same
    #[inline(always)]
    fn sums<const B: usize>(&self, gs: &[Fl<T, B>], gd: &[Fl<T, B>], k: usize, b: usize) -> (T, T) {
        let mut s = T::acc0();
        let mut d = T::acc0();
        for j in 0..=k {
            let (pi, mi) = (self.p[k - j].0[0], self.m[k - j].0[0]);
            T::acc_mut(&mut s, &gs[j].0[b], &(pi + mi));
            T::acc_mut(&mut d, &gd[j].0[b], &(pi - mi));
        }
        (T::fin(s), T::fin(d))
    }
}

/// lane vector b of cs_range(ww, jp, k + 1, 1, k) and cs_range(vv, jm, k + 1, 1, k) on the plain step, W_j read as
/// -V_j for j >= 3, where the recursion stores W_j = -x c and V_j = x c, so bitwise W_j: each sum's products and their
/// order are `lane_cs`'s, so the bits are the same
#[inline(always)]
fn lane_wv<T: Lane, const B: usize>(
    ww: &[Fl<T, B>],
    vv: &[Fl<T, B>],
    jp: &[Fl<T, B>],
    jm: &[Fl<T, B>],
    k: usize,
    b: usize,
) -> (T, T) {
    let mut sp = T::acc0();
    let mut sm = T::acc0();
    for j in 1..=k.min(2) {
        T::acc_mut(&mut sp, &ww[j].0[b], &jp[k + 1 - j].0[b]);
        T::acc_mut(&mut sm, &vv[j].0[b], &jm[k + 1 - j].0[b]);
    }
    for j in 3..=k {
        let v = vv[j].0[b];
        T::acc_mut(&mut sp, &(-v), &jp[k + 1 - j].0[b]);
        T::acc_mut(&mut sm, &v, &jm[k + 1 - j].0[b]);
    }
    (T::fin(sp), T::fin(sm))
}

/// lane vector b of `cs_range(x, y, k, lo, hi)` (multidouble's `cs_lane_into`, bitwise that sum's lane vector b)
#[inline(always)]
fn lane_cs<T: Lane, const B: usize>(x: &[Fl<T, B>], y: &[Fl<T, B>], k: usize, lo: usize, hi: usize, b: usize) -> T {
    let mut s = T::zero();
    cs_lane_into(&mut s, b, x, y, k, lo, hi);
    s
}

/// lane vector b of cs(gs, ps, k) and cs(gd, pd, k), with gs = g + (n - 1) c, gd = g - c, ps = p + m and pd = p - m
/// formed term by term instead of read from stored series. Each sum's products and their order j = 0..=k are those
/// of `lane_cs` on the stored series (multidouble's `cs_lane_into`), so the two are bitwise the same; the order reads
/// g, c, p and m, three of which its other sums read anyway, instead of four more series, so less of the history
/// passes through the cache
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn lane_cs_sd<T: Lane, const B: usize>(
    g: &[Fl<T, B>],
    c: &[Fl<T, B>],
    p: &[Fl<T, B>],
    m: &[Fl<T, B>],
    n1: T::P,
    k: usize,
    b: usize,
) -> (T, T) {
    let mut s = T::acc0();
    let mut d = T::acc0();
    for j in 0..=k {
        let (gj, cj) = (g[j].0[b], c[j].0[b]);
        let (pi, mi) = (p[k - j].0[b], m[k - j].0[b]);
        T::acc_mut(&mut s, &(gj + cj.mulp(n1)), &(pi + mi));
        T::acc_mut(&mut d, &(gj - cj), &(pi - mi));
    }
    (T::fin(s), T::fin(d))
}

/// lane vector b of `cs_sq(x, k)` (multidouble's `cs_sq_lane_into`, bitwise)
#[inline(always)]
fn lane_sq<T: Lane, const B: usize>(x: &[Fl<T, B>], k: usize, b: usize) -> T {
    let mut s = T::zero();
    cs_sq_lane_into(&mut s, b, x, k);
    s
}

/// lane vector b of `cs_w(x, y, k, lo, hi, w)` (multidouble's `cs_w_lane_into`, bitwise)
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn lane_cs_w<T: Lane, const B: usize>(
    x: &[Fl<T, B>],
    y: &[Fl<T, B>],
    k: usize,
    lo: usize,
    hi: usize,
    b: usize,
    w: impl Fn(usize) -> f64,
) -> T {
    let mut s = T::zero();
    cs_w_lane_into(&mut s, b, x, y, k, lo, hi, w);
    s
}

// The scratch series used only in pairs can keep each vector's orders together.
// The state and its derivatives stay contiguous across the grid.
#[inline(always)]
fn store_term<T: Lane, const B: usize, const PACK: bool>(x: &mut [Fl<T, B>], k: usize, b: usize, v: T) {
    if PACK {
        multidouble::field::LaneSeries::scratch(x)[b][k] = Fl([v]);
        return;
    }
    x[k].0[b] = v;
}

#[inline(always)]
fn scratch_sum<T: Lane, const B: usize, const PACK: bool>(
    x: &mut [Fl<T, B>], y: &mut [Fl<T, B>], k: usize, lo: usize, hi: usize, b: usize,
) -> T {
    if PACK {
        use multidouble::field::LaneSeries;
        return lane_cs(&LaneSeries::scratch(x)[b], &LaneSeries::scratch(y)[b], k, lo, hi, 0);
    }
    lane_cs(x, y, k, lo, hi, b)
}

/// `PmCol::fill` with jp and jm read as `store_term` wrote them
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn fill_col<T: Lane, const B: usize, const PACK: bool>(
    col: &mut PmCol<T>,
    p: &[Fl<T, B>],
    m: &[Fl<T, B>],
    jp: &mut [Fl<T, B>],
    jm: &mut [Fl<T, B>],
    ri: &[DV],
    k: usize,
    b: usize,
) {
    if PACK {
        use multidouble::field::LaneSeries;
        return col.fill(p, m, &LaneSeries::scratch(jp)[b], &LaneSeries::scratch(jm)[b], ri, k, b, 0);
    }
    col.fill(p, m, jp, jm, ri, k, b, b)
}

/// `lane_wv` on series as `store_term` wrote them
#[inline(always)]
fn wv_sums<T: Lane, const B: usize, const PACK: bool>(
    ww: &mut [Fl<T, B>],
    vv: &mut [Fl<T, B>],
    jp: &mut [Fl<T, B>],
    jm: &mut [Fl<T, B>],
    k: usize,
    b: usize,
) -> (T, T) {
    if PACK {
        use multidouble::field::LaneSeries;
        return lane_wv(
            &LaneSeries::scratch(ww)[b],
            &LaneSeries::scratch(vv)[b],
            &LaneSeries::scratch(jp)[b],
            &LaneSeries::scratch(jm)[b],
            k,
            0,
        );
    }
    lane_wv(ww, vv, jp, jm, k, b)
}

/// `PmCol::sums` on gs and gd as `store_term` wrote them
#[inline(always)]
fn col_sums<T: Lane, const B: usize, const PACK: bool>(
    col: &PmCol<T>,
    gs: &mut [Fl<T, B>],
    gd: &mut [Fl<T, B>],
    k: usize,
    b: usize,
) -> (T, T) {
    if PACK {
        use multidouble::field::LaneSeries;
        return col.sums(&LaneSeries::scratch(gs)[b], &LaneSeries::scratch(gd)[b], k, 0);
    }
    col.sums(gs, gd, k, b)
}

/// `taylor_coeffs_fields` one lane vector at a time, for the f64 lanes. At each order the tau derivatives come first
/// (D couples the points, and reads only p_k and m_k); the rest of the order acts on each point alone, so it runs lane
/// vector by lane vector: every Cauchy sum of the order and the four new coefficients for vector b, then b + 1. Each
/// sum is its lane vector's alone in the order j = lo..=hi (`lane_cs`), as the interleaved field-wide sums take it,
/// and every other operation is the field operation's on that vector, so the coefficients are the field-wide form's
/// bit for bit. A vector's terms of one order stay in cache across its sums, where the field-wide form streams each
/// series through the cache once per sum (notes/MIXED_PRECISION.md, memory traffic).
pub(crate) fn taylor_coeffs_cols<T: Lane, const B: usize, const FUSE: bool, const PACK: bool>(ctx: &Ctx<B>, x0: f64, omega: T, w: &mut Work<T, B>) {
    let kt = w.kt;
    let rate = w.rate;
    let [p, m, a, c] = &mut w.c[..] else { unreachable!("four fields") };
    // with FUSE, ps, pd, gs and gd stay unwritten: lane_cs_sd builds them term by term (`fuse_sd`)
    let [a2, q2, g, h, pth, mth, ww, vv, uq, ps, pd, gs, gd, jp, jm] = &mut w.aux[..N_AUX] else {
        unreachable!("fifteen scratch series")
    };
    let n1 = dim::<T, B>(ctx) - T::P::one();
    let x0d = DD::from_f64(x0);
    let inv_x0 = DD::ONE / x0d;
    // the double-double constants as `Fl::muls` and `Fl::adds` splat them
    let sx0 = DV::splat(x0d);
    let x2 = [x0d * x0d, x0d.mul_f(2.0), DD::ONE].map(DV::splat);
    let one = T::splat(DD::ONE);
    let mut iw0 = [T::zero(); B];
    let mut iv0 = [T::zero(); B];
    for k in 0..kt {
        let kf = k as f64;
        pth[k] = dtau(ctx, &p[k], omega, &rate);
        mth[k] = dtau(ctx, &m[k], omega, &rate);
        let ik = DV::splat(inv_x0 * recip_int(k + 1));
        let ik1 = DV::splat(recip_int(k + 1));
        for b in 0..B {
            let a2k = lane_sq(a, k, b);
            a2[k].0[b] = a2k;
            let q2k = lane_sq(p, k, b) + lane_sq(m, k, b);
            q2[k].0[b] = q2k;
            let gk = (lane_cs(c, a2, k, 0, k, b) - c[k].0[b]).mulp(n1);
            g[k].0[b] = gk;
            uq[k].0[b] = q2k - a2k.mulp(n1);
            let hk = lane_cs(a, uq, k, 0, k, b) + a[k].0[b].mulp(n1);
            h[k].0[b] = hk;
            let mut xp = pth[k].0[b].mulc(sx0);
            let mut xm = mth[k].0[b].mulc(sx0);
            if k > 0 {
                xp = xp + pth[k - 1].0[b];
                xm = xm + mth[k - 1].0[b];
            }
            let (ss, sd) = if FUSE {
                lane_cs_sd(g, c, p, m, n1, k, b)
            } else {
                store_term::<T, B, PACK>(ps, k, b, p[k].0[b] + m[k].0[b]);
                store_term::<T, B, PACK>(pd, k, b, p[k].0[b] - m[k].0[b]);
                store_term::<T, B, PACK>(gs, k, b, gk + c[k].0[b].mulp(n1));
                store_term::<T, B, PACK>(gd, k, b, gk - c[k].0[b]);
                (scratch_sum::<T, B, PACK>(gs, ps, k, 0, k, b), scratch_sum::<T, B, PACK>(gd, pd, k, 0, k, b))
            };
            let s = ss - (xp - xm);
            let d = sd - (xp + xm);
            let rp = (d + s).mul_pwr2(0.5);
            let rm = (d - s).mul_pwr2(0.5);
            c[k + 1].0[b] = (gk - c[k].0[b].mulf(kf)).mulc(ik);
            a[k + 1].0[b] = (hk.mulf(0.5) - a[k].0[b].mulf(kf)).mulc(ik);
            // W = x (x - c), V = x (x + c)
            let mut xc = c[k].0[b].mulc(sx0);
            if k > 0 {
                xc = xc + c[k - 1].0[b];
            }
            let (wk, vk) = if k <= 2 { ((-xc).addc(x2[k]), xc.addc(x2[k])) } else { (-xc, xc) };
            store_term::<T, B, PACK>(ww, k, b, wk);
            store_term::<T, B, PACK>(vv, k, b, vk);
            if k == 0 {
                iw0[b] = one / wk;
                iv0[b] = one / vk;
            }
            let (sp, sm) = if k >= 1 {
                (scratch_sum::<T, B, PACK>(ww, jp, k + 1, 1, k, b), scratch_sum::<T, B, PACK>(vv, jm, k + 1, 1, k, b))
            } else {
                (T::zero(), T::zero())
            };
            let jpk = (rp - sp) * iw0[b];
            let jmk = (rm - sm) * iv0[b];
            store_term::<T, B, PACK>(jp, k + 1, b, jpk);
            store_term::<T, B, PACK>(jm, k + 1, b, jmk);
            p[k + 1].0[b] = jpk.mulc(ik1);
            m[k + 1].0[b] = jmk.mulc(ik1);
        }
        if k == 0 && ctx.mutate == COLS_MUT_ULP {
            ulp_up(&mut p[1].0[0]);
        }
    }
}

/// `Ctx::mutate` for the f64 lanes: the lane-vector form's p_1 one ulp off in one lane (its first tangent, or its value
/// on lanes without tangents), the control of its bit-identity checks (cols_tests)
pub const COLS_MUT_ULP: u8 = 40;

/// `Ctx::mutate`: as COLS_MUT_ULP on the tilted segment's lane-vector forms only, so a control sees whether they ran
pub const COLS_MUT_ULP_TILT: u8 = 42;

/// lane 0 of x moved to the next f64 up: its first f64 tangent, or its value on lanes without
fn ulp_up<T: Lane>(x: &mut T) {
    if T::TAN_F64 {
        let mut t = x.tan64(0).to_array();
        t[0] = t[0].next_up();
        x.set_tan64(0, crate::v8::V8::from_array(t));
    } else {
        let v = x.val();
        let mut hi = v.hi.to_array();
        hi[0] = hi[0].next_up();
        *x = T::from_vt(DV { hi: crate::v8::V8::from_array(hi), lo: v.lo }, DV::zero());
    }
}

/// the scratch series `taylor_coeffs_at` adds past N_AUX: gu = (c a^2)_k - c_k (the factor of n - 1), dp = D p_k and
/// dm = D m_k (the factors of omega), rps = r_p - s_p and rms = r_m - s_m (the factors of 1/W_0 and 1/V_0), and
/// kept[0..3] = omega (lane 0), 1/W_0, 1/V_0
const N_AUX_AT: usize = N_AUX + 6;

/// coefficient j of D x (the folded d/dtheta) into coefficient j of out, on a jet lane: D applied to the coefficient's
/// values in the jet's own coefficient arithmetic (octo-, quad- or double-double), as `MatLane::dmat_apply` forms each
/// coefficient of a jet
pub(crate) fn dapply_at<T: Lane, const B: usize>(ctx: &Ctx<B>, x: &Fl<T, B>, j: usize, out: &mut Fl<T, B>) {
    DMatRef { d: &ctx.d, c: ctx.dc.as_ref() }.apply_at(x, j, out);
}

/// `taylor_coeffs` for the coefficient of order j in the jet variable alone (multishoot's
/// `Equations::taylor_coeffs_at`): every series of w, and the scratch series this adds (N_AUX_AT), holds its
/// coefficients below j from the calls for the lower orders, and coefficient j of each is formed from them in the
/// order `taylor_coeffs` forms it, so that it is that coefficient bit for bit. Every intermediate that enters a product
/// is kept as a series, since a product's order j reads its factors' lower orders. delta is the global's lane, whose
/// omega = 2 pi / delta is kept likewise. Jet lanes only, at rate zero.
pub fn taylor_coeffs_at<T: Lane, const B: usize>(ctx: &Ctx<B>, x0: f64, delta: &T, w: &mut Work<T, B>, j: usize) {
    assert!(
        ctx.tilt.as_ref().is_none_or(|t| !t.covers(x0)),
        "taylor_coeffs_at: the tilted segment (Ctx::tilt) has no order-at-a-time form"
    );
    debug_assert!(T::NJ > 0 && w.rate == Rate::ZERO, "taylor_coeffs_at: jet lanes at rate zero");
    let kt = w.kt;
    if w.aux.len() < N_AUX_AT {
        w.aux.resize(N_AUX_AT, vec![Fl::<T, B>::zero(); kt + 2]);
    }
    let [p, m, a, c] = &mut w.c[..] else { unreachable!("four fields") };
    let [a2, q2, g, h, pth, mth, ww, vv, uq, ps, pd, gs, gd, jp, jm, gu, dp, dm, rps, rms, kept] =
        &mut w.aux[..N_AUX_AT]
    else {
        unreachable!("twenty-one scratch series")
    };
    let n1 = dim::<T, B>(ctx) - T::P::one();
    let x0d = DD::from_f64(x0);
    let inv_x0 = DD::ONE / x0d;
    let x2 = [x0d * x0d, x0d.mul_f(2.0), DD::ONE];
    let one = Fl::<T, B>::splat(DD::ONE);
    T::div_at(&T::splat(DD::TWO_PI), delta, j, &mut kept[0].0[0]);
    let omega = kept[0].0[0];
    let (mut t, mut u) = (Fl::<T, B>::zero(), Fl::<T, B>::zero());
    for k in 0..kt {
        let kf = k as f64;
        cs_sq_at(&mut a2[k], a, k, j);
        cs_sq_at(&mut t, p, k, j);
        cs_sq_at(&mut u, m, k, j);
        q2[k].copy_at(&(t + u), j);
        cs_at(&mut t, c, a2, k, j);
        if !(k == 1 && ctx.mutate == JET_MUT_AT_KEEP) {
            gu[k].copy_at(&(t - c[k]), j);
        }
        gu[k].mulp_at(&n1, j, &mut g[k]);
        a2[k].mulp_at(&n1, j, &mut t);
        uq[k].copy_at(&(q2[k] - t), j);
        cs_at(&mut t, a, uq, k, j);
        a[k].mulp_at(&n1, j, &mut u);
        h[k].copy_at(&(t + u), j);
        dapply_at(ctx, &p[k], j, &mut dp[k]);
        dapply_at(ctx, &m[k], j, &mut dm[k]);
        dp[k].mul_t_at(&omega, j, &mut pth[k]);
        dm[k].mul_t_at(&omega, j, &mut mth[k]);
        let mut xp = pth[k].muls(x0d);
        let mut xm = mth[k].muls(x0d);
        if k > 0 {
            xp = xp + pth[k - 1];
            xm = xm + mth[k - 1];
        }
        ps[k].copy_at(&(p[k] + m[k]), j);
        pd[k].copy_at(&(p[k] - m[k]), j);
        c[k].mulp_at(&n1, j, &mut t);
        gs[k].copy_at(&(g[k] + t), j);
        gd[k].copy_at(&(g[k] - c[k]), j);
        cs_at(&mut t, gs, ps, k, j);
        let s = t - (xp - xm);
        cs_at(&mut u, gd, pd, k, j);
        let d = u - (xp + xm);
        let rp = (d + s).mul_pwr2(0.5);
        let rm = (d - s).mul_pwr2(0.5);
        let ik = inv_x0 * recip_int(k + 1);
        let nc = (g[k] - c[k].mulf(kf)).muls(ik);
        c[k + 1].copy_at(&nc, j);
        let na = (h[k].mulf(0.5) - a[k].mulf(kf)).muls(ik);
        a[k + 1].copy_at(&na, j);
        let mut xc = c[k].muls(x0d);
        if k > 0 {
            xc = xc + c[k - 1];
        }
        if k <= 2 {
            ww[k].copy_at(&(-xc).adds(x2[k]), j);
            vv[k].copy_at(&xc.adds(x2[k]), j);
        } else {
            ww[k].copy_at(&(-xc), j);
            vv[k].copy_at(&xc, j);
        }
        if k == 0 {
            one.div_at(&ww[0], j, &mut kept[1]);
            one.div_at(&vv[0], j, &mut kept[2]);
        }
        let ik1 = recip_int(k + 1);
        let (mut sp, mut sm) = (Fl::<T, B>::zero(), Fl::<T, B>::zero());
        if k >= 1 {
            cs_range_at(&mut sp, ww, jp, k + 1, 1, k, j);
            cs_range_at(&mut sm, vv, jm, k + 1, 1, k, j);
        }
        rps[k].copy_at(&(rp - sp), j);
        rms[k].copy_at(&(rm - sm), j);
        rps[k].mul_at(&kept[1], j, &mut t);
        jp[k + 1].copy_at(&t, j);
        p[k + 1].copy_at(&t.muls(ik1), j);
        rms[k].mul_at(&kept[2], j, &mut u);
        jm[k + 1].copy_at(&u, j);
        m[k + 1].copy_at(&u.muls(ik1), j);
    }
}

/// Work for one Taylor step of the four fields at order kt
pub fn work<T: Lane, const B: usize>(kt: usize) -> Work<T, B> {
    Work::new(4, N_AUX, kt)
}

/// One Taylor step of the state s from x0 to x1 at the given omega (multishoot's `taylor::taylor_step` with the
/// Delta of the evaluation replaced by its omega)
pub fn taylor_step<T: Lane, const B: usize>(ctx: &Ctx<B>, s: &State<T, B>, x0: f64, x1: f64, omega: T, w: &mut Work<T, B>) -> State<T, B> {
    for (f, sf) in s.iter().enumerate() {
        w.c[f][0] = *sf;
    }
    taylor_coeffs(ctx, x0, omega, w);
    let h = DD::from_f64(x1) - DD::from_f64(x0);
    let kt = w.kt;
    std::array::from_fn(|f| horner(&w.c[f][..=kt], h))
}

/// Taylor steps through the points xs (the first the start) at the given omega
pub fn taylor_path<T: Lane, const B: usize>(ctx: &Ctx<B>, s0: &State<T, B>, xs: &[f64], omega: T, w: &mut Work<T, B>) -> State<T, B> {
    let mut s = *s0;
    for i in 0..xs.len() - 1 {
        s = taylor_step(ctx, &s, xs[i], xs[i + 1], omega, w);
    }
    s
}

/// max over fields and lanes of |coefficient k| (hi part, value)
fn coef_norm<T: Lane, const B: usize>(w: &Work<T, B>, k: usize) -> f64 {
    w.c.iter().map(|q| q[k].val().amax()).fold(0.0, f64::max)
}

/// Adaptive step points from xa to xb for a state s (values): h from the last two Taylor coefficients so that the
/// truncation term is ~ tol (absolute; the fields are O(1)), capped at hmax. hp's planner: the roots are the
/// double-double rational power rounded once, with no libm call; multishoot's `plan_path` takes them from `kth_root`
/// and stops at the end exactly, so its plans differ from these in the last bits.
pub fn plan_path<const B: usize>(ctx: &Ctx<B>, s0: &State<DV, B>, xa: f64, xb: f64, omega: DV, tol: f64, hmax: f64) -> Vec<f64> {
    let mut w = work::<DV, B>(ctx.kt);
    let kt = ctx.kt;
    // HP_PLAN_TRACE=N prints the position, step and time every N steps and at the end (diagnosis only)
    let trace = std::env::var("HP_PLAN_TRACE").ok().and_then(|v| v.parse::<usize>().ok()).unwrap_or(0);
    let t0 = std::time::Instant::now();
    let mut xs = vec![xa];
    let mut x = xa;
    let mut s = *s0;
    let dir = if xb > xa { 1.0 } else { -1.0 };
    while (xb - x) * dir > 1e-15 {
        for (f, sf) in s.iter().enumerate() {
            w.c[f][0] = *sf;
        }
        taylor_coeffs(ctx, x, omega, &mut w);
        let e1 = coef_norm(&w, kt - 1).max(1e-300);
        let e2 = coef_norm(&w, kt).max(1e-300);
        let h1 = DD::from_f64(tol / e1).powr(1, (kt - 1) as u32).to_f64();
        let h2 = DD::from_f64(tol / e2).powr(1, kt as u32).to_f64();
        let mut h = h1.min(h2).min(hmax);
        let rest = (xb - x) * dir;
        if h >= rest {
            h = rest;
        } else if h > 0.6 * rest {
            h = 0.5 * rest; // two near-equal last steps instead of a sliver
        }
        let xn = if h == rest { xb } else { x + dir * h };
        // the step's sum from the coefficients just formed (they depend on s and x only)
        let hd = DD::from_f64(xn) - DD::from_f64(x);
        s = std::array::from_fn(|f| horner(&w.c[f][..=kt], hd));
        x = xn;
        xs.push(x);
        if trace > 0 && (xs.len() - 1).is_multiple_of(trace) {
            eprintln!("plan_path {xa}->{xb}: step {}, x {x:.12}, h {h:.3e}, {:.1} s", xs.len() - 1, t0.elapsed().as_secs_f64());
        }
    }
    if trace > 0 {
        eprintln!("plan_path {xa}->{xb}: done, {} steps, {:.1} s", xs.len() - 1, t0.elapsed().as_secs_f64());
    }
    xs
}

// ---------------------------------------------------------------------------------------------------------------
// horizon series (regular horizon), in u = 1 - x
// ---------------------------------------------------------------------------------------------------------------

/// The factors of (omega D + diag kappa_kk), kk = 0..=ks, at the given (a_h, Delta) values and the rate (multishoot's
/// `series_lus`; zero but for a mode-matrix evaluation, whose tangents take the shifted systems' factors):
/// kappa_kk = (c1 + 1) kk + c1 + 1 - n/2, c1 = (n-1)(1 - a_h^2). The solves' settings follow the context (`set_solve`).
pub fn horizon_lus<const B: usize>(ctx: &Ctx<B>, a0: &Fl<DV, B>, delta: DD, par: bool, rate: Rate) -> Result<Vec<PeriodicLu>, String> {
    let m = Ctx::<B>::M;
    let omega = DD::TWO_PI / delta;
    let n1 = ctx.n - DD::ONE;
    let c1 = c1_of(ctx, a0, n1);
    let c1s: Vec<DD> = (0..m).map(|i| c1.get(i)).collect();
    let nh = ctx.n.mul_f(0.5);
    let kappa = |kk: usize| -> Vec<DD> { c1s.iter().map(|&c| (c + DD::ONE).mul_f(kk as f64) + c + DD::ONE - nh).collect() };
    let mut lus = series_lus(&ctx.d, omega, ctx.ks, kappa, rate, par)?;
    for lu in &mut lus {
        set_solve(ctx, lu, rate);
    }
    Ok(lus)
}

/// The settings of the horizon factors from the context: the refinement steps (QD_REFINE, OD_REFINE; none under
/// QD_MUT_NOREFINE, 4 and 8 under QD_MUT_REFINE4), the f64 lanes by the double-double factors under HDD_SOLVE, and at
/// a complex rate the control MODE_MUT_REAL_SOLVE (the complex tangents by the factors at the values, multishoot's
/// `Control::RateUnshifted`)
fn set_solve<const B: usize>(ctx: &Ctx<B>, lu: &mut PeriodicLu, rate: Rate) {
    lu.refine = match ctx.mutate {
        QD_MUT_NOREFINE => Refine { qd: 0, od: 0 },
        QD_MUT_REFINE4 => Refine { qd: 4, od: 8 },
        _ => Refine { qd: QD_REFINE, od: OD_REFINE },
    };
    lu.f64_dd = ctx.f64_dd & HDD_SOLVE != 0;
    if ctx.mutate == MODE_MUT_REAL_SOLVE && rate.im.hi != 0.0 {
        lu.set_control(Control::RateUnshifted);
    }
    if ctx.mutate == MODE_MUT_RATE_RESIDUAL {
        lu.set_control(Control::RateResidual);
    }
}

/// c1 = (n - 1)(1 - a_h^2), in alpha = a_h - 1 with HALPHA_ON
fn c1_of<const B: usize>(ctx: &Ctx<B>, a0: &Fl<DV, B>, n1: DD) -> Fl<DV, B> {
    if ctx.horizon_alpha == HALPHA_ON {
        let al = *a0 - Fl::<DV, B>::splat(DD::ONE);
        -(al.mulf(2.0) + al * al).muls(n1)
    } else {
        (Fl::<DV, B>::splat(DD::ONE) - *a0 * *a0).muls(n1)
    }
}

/// The preparation of one evaluation (multishoot's `Equations::Prep`): the horizon factors at the state's
/// double-double a_h and Delta (`horizon_lus`), at the growth rate of a mode-matrix evaluation.
#[derive(Default)]
pub struct HPrep {
    /// the factors of (omega D + diag kappa_kk), kk = 0..=ks
    pub lus: Vec<PeriodicLu>,
    pub rate: Rate,
}

impl HPrep {
    /// the preparation of the factors alone (rate zero)
    pub fn of(lus: Vec<PeriodicLu>) -> Self {
        HPrep { lus, ..Default::default() }
    }
}

/// The derivative of the horizon and slaving solves (multishoot's `series::Derivative`): D with its remainder c on
/// the quad- and octo-double lanes (`dapply_c`), and at rate zero the refinement residual formed on a team's threads
/// when one is given (`resid_d`, the bits of the whole-field residual)
pub(crate) struct DOp<'a, const B: usize> {
    pub d: &'a DMat<B>,
    pub c: Option<&'a DMat<B>>,
    pub team: TeamRef<'a>,
}

impl<const B: usize> Derivative<B> for DOp<'_, B> {
    #[inline(always)]
    fn apply<T: Lane>(&self, f: &Fl<T, B>) -> Fl<T, B> {
        dapply_c(self.d, self.c, f)
    }

    #[inline(always)]
    fn residual<T: Lane>(&self, rhs: &Fl<T, B>, kappa: &Fl<T, B>, omega: T, f: &Fl<T, B>, rate: Rate) -> Fl<T, B> {
        if rate.is_zero() {
            resid_d(self.d, self.c, rhs, kappa, omega, f, self.team)
        } else {
            *rhs - (rate.shift(f, self.apply(f).mul_t(omega)) + *kappa * *f)
        }
    }
}

/// (omega D + diag kappa) f = r by the horizon factors of order kk (multishoot's `PeriodicLu::solve`, D with its
/// remainder): refined to quad- or octo-double on those lanes (Moler, J. ACM 14 (1967) 316,
/// doi:10.1145/321386.321394), a tangent's system differentiated, A_t f_d = r_d - omega_d D f_v - kappa_d f_v, a jet's
/// orders in turn, and at a mode matrix's rate the tangents by A + lambda (`HPrep::rate`). Under Ctx::mutate 3 the f64
/// tangents leave out the derivative of the system (multishoot's `Control::PeriodicCoupling`).
pub(crate) fn psolve<T: Lane, const B: usize>(ctx: &Ctx<B>, prep: &HPrep, kk: usize, kappa: &Fl<T, B>, rhs: &Fl<T, B>, omega: T) -> Fl<T, B> {
    psolve_t(ctx, prep, kk, kappa, rhs, omega, None)
}

/// `psolve`, the residual of its quad- and octo-double refinement formed on a team's threads when one is given
pub(crate) fn psolve_t<T: Lane, const B: usize>(ctx: &Ctx<B>, prep: &HPrep, kk: usize, kappa: &Fl<T, B>, rhs: &Fl<T, B>, omega: T, team: TeamRef) -> Fl<T, B> {
    let d = DOp { d: &ctx.d, c: ctx.dc.as_ref(), team };
    let lu = &prep.lus[kk];
    if T::TAN_F64 && ctx.mutate == F64_MUT_COUPLING {
        let mut lu = lu.clone();
        lu.set_control(Control::PeriodicCoupling);
        return lu.solve(&d, omega, kappa, rhs);
    }
    lu.solve(&d, omega, kappa, rhs)
}

/// Horizon-series coefficients of p, m, a, c in the scaled variable u / sigma, sigma = series_scale(u0) (u = 1 - x):
/// entry kk is c_kk sigma^kk, as for centre_series. prep: the horizon LUs (and the rate of a mode-matrix evaluation).
pub fn horizon_series<T: Lane, const B: usize>(ctx: &Ctx<B>, m0: &Fl<T, B>, a0: &Fl<T, B>, omega: T, prep: &HPrep) -> [Vec<Fl<T, B>>; 4] {
    let rate = &prep.rate;
    let sig = series_scale(ctx.u0().hi);
    let isig = 1.0 / sig;
    let n1 = dim::<T, B>(ctx) - T::P::one();
    let nh = dim::<T, B>(ctx).mul_f(0.5);
    // kappa's n: the control JET_MUT_KAPPA freezes it (the exponents of the horizon block at fixed n)
    let nh_kappa = if ctx.mutate == JET_MUT_KAPPA { T::P::from_dd(ctx.n.mul_f(0.5)) } else { nh };
    let ks = ctx.ks;
    let len = ks + 2;
    let z = Fl::<T, B>::zero();
    let one = Fl::<T, B>::splat(DD::ONE);
    let mut pp = vec![z; len];
    let mut mm = vec![z; len];
    let mut aa = vec![z; len];
    let mut cc = vec![z; len];
    let mut a2 = vec![z; len];
    let mut q2 = vec![z; len];
    let mut dp = vec![z; len];
    let mut dm = vec![z; len];
    let mut pm = vec![z; len];
    let mut vv = vec![z; len];
    let mut ww = vec![z; len];
    let mut zc = vec![z; len];
    let mut vs = vec![z; len]; // v + c
    let mut vd = vec![z; len]; // v - (n - 1) c
    let mut pd = vec![z; len]; // p - m
    let mut uq = vec![z; len]; // q2 - (n - 1) a2
    // Ctx::horizon_alpha: aa holds alpha = a - 1 (its order 0 only differs) and a2 alpha^2; am1 is a^2 - 1. The
    // control (HALPHA_MUT) rebuilds a = 1 + alpha (af, af2 = a^2) and forms everything from it as without alpha.
    let alpha = ctx.horizon_alpha != 0;
    let ctl = ctx.horizon_alpha == HALPHA_MUT;
    let mut am1 = if alpha { vec![z; len] } else { Vec::new() };
    let mut af = if ctl { vec![z; len] } else { Vec::new() };
    let mut af2 = if ctl { vec![z; len] } else { Vec::new() };
    let mut uqf = if ctl { vec![z; len] } else { Vec::new() };
    aa[0] = if alpha { *a0 - one } else { *a0 };
    cc[0] = one;
    mm[0] = *m0;
    a2[0] = aa[0] * aa[0];
    if ctl {
        af[0] = aa[0] + one;
        af2[0] = af[0] * af[0];
    }
    dm[0] = dtau(ctx, &mm[0], omega, rate);
    // the scaled coefficients (sigma^i times) of w = (1 - u) - c and z = c + (1 - u); `sone` is the u term's sigma
    let sone = one.mul_pwr2(sig);
    let wfun = |c: &Vec<Fl<T, B>>, i: usize| -> Fl<T, B> {
        match i {
            0 => one - c[0],
            1 => -c[1] - sone,
            _ => -c[i],
        }
    };
    let zfun = |c: &Vec<Fl<T, B>>, i: usize| -> Fl<T, B> {
        match i {
            0 => c[0] + one,
            1 => c[1] - sone,
            _ => c[i],
        }
    };
    ww[0] = wfun(&cc, 0);
    zc[0] = zfun(&cc, 0);
    let izc0 = one / zc[0];
    let mut tail = tail_of::<T>(ctx.u0().hi * isig);
    let cut = tail_active::<T, B>(ctx) && ctx.f64_dd & HDD_NOTAIL == 0;
    let mut last = ks;
    // In the scaled variable each term of the order-kk equations carries sigma^kk: a coefficient of order kk + 1 made
    // from order-kk terms gains sigma, a term of index sum kk - 1 gains sigma, one of index sum kk + 1 loses it.
    for kk in 0..=ks {
        let kf = kk as f64;
        // (c (a^2 - 1))_kk
        let ca1 = if ctl {
            cs(&cc, &af2, kk) - cc[kk]
        } else if alpha {
            am1[kk] = aa[kk].mulf(2.0) + a2[kk];
            cs(&cc, &am1, kk)
        } else {
            cs(&cc, &a2, kk) - cc[kk]
        };
        cc[kk + 1] = mul_recip(ctx, cc[kk].mulf(kf) - ca1.mulp(n1), kk + 1).mul_pwr2(sig);
        ww[kk + 1] = wfun(&cc, kk + 1) - wfun(&cc, kk).mul_pwr2(sig);
        vv[kk] = cc[kk + 1].mulf((kk + 1) as f64).mul_pwr2(isig) - cc[kk].mulf(kf);
        zc[kk + 1] = zfun(&cc, kk + 1) - zfun(&cc, kk).mul_pwr2(sig);
        // the sums of r and of rest, both before p_kk's solve, from their sum s and difference d
        pm[kk] = pp[kk] + mm[kk];
        pd[kk] = pp[kk] - mm[kk];
        vs[kk] = vv[kk] + cc[kk];
        vd[kk] = vv[kk] - cc[kk].mulp(n1);
        let (s, d) = (cs(&vs, &pd, kk), cs(&vd, &pm, kk));
        let (rs, ms) = ((s + d).mul_pwr2(0.5), (s - d).mul_pwr2(0.5));
        let wpu = cs_w(&pp, &ww, kk + 1, 0, kk, |i| i as f64).mul_pwr2(isig);
        let tau = if kk >= 1 { -dp[kk - 1].mul_pwr2(sig) } else { z };
        let r = (tau - wpu) + rs;
        // kappa (and the LUs of horizon_lus) take the unscaled first-order coefficient
        let c1 = cc[1].mul_pwr2(isig);
        let kappa = ((c1 + one).mulf(kf) + c1 + one).addp(-nh_kappa);
        pp[kk] = psolve(ctx, prep, kk, &kappa, &(-r), omega);
        dp[kk] = dtau(ctx, &pp[kk], omega, rate);
        pm[kk] = pp[kk] + mm[kk];
        pd[kk] = pp[kk] - mm[kk];
        q2[kk] = cs_sq(&pp, kk) + cs_sq(&mm, kk);
        if kk == ks || (cut && tail.done(kk, &[&pp[kk], &mm[kk], &aa[kk], &cc[kk]])) {
            last = kk;
            break;
        }
        // a q2 + (n - 1) (a - a^3), with a q2 - (n - 1) a a2 as one sum; aa is a - 1 with alpha
        let ag = if ctl {
            uqf[kk] = q2[kk] - af2[kk].mulp(n1);
            cs(&af, &uqf, kk) + af[kk].mulp(n1)
        } else if alpha {
            uq[kk] = q2[kk] - a2[kk].mulp(n1);
            (q2[kk] + cs(&aa, &uq, kk)) - (aa[kk].mulf(2.0) + a2[kk].mulf(3.0)).mulp(n1)
        } else {
            uq[kk] = q2[kk] - a2[kk].mulp(n1);
            cs(&aa, &uq, kk) + aa[kk].mulp(n1)
        };
        aa[kk + 1] = mul_recip(ctx, aa[kk].mulf(kf) - ag.mulf(0.5), kk + 1).mul_pwr2(sig);
        a2[kk + 1] = cs_sq(&aa, kk + 1);
        if ctl {
            af[kk + 1] = aa[kk + 1];
            af2[kk + 1] = cs_sq(&af, kk + 1);
        }
        let tau = if kk >= 1 { dm[kk] - dm[kk - 1].mul_pwr2(sig) } else { dm[kk] };
        let zmu = cs_w(&mm, &zc, kk + 1, 0, kk, |i| i as f64).mul_pwr2(isig);
        // c (p + m) gains c_0 p_kk, with c_0 = 1, now that p_kk is solved
        let rest = ((tau - zmu) + ms) + pp[kk].mulp(nh);
        mm[kk + 1] = mul_recip(ctx, rest * izc0, kk + 1).mul_pwr2(sig);
        dm[kk + 1] = dtau(ctx, &mm[kk + 1], omega, rate);
    }
    if alpha {
        aa[0] = *a0;
    }
    pp.truncate(last + 1);
    mm.truncate(last + 1);
    aa.truncate(last + 1);
    cc.truncate(last + 1);
    [pp, mm, aa, cc]
}

pub fn horizon_state<T: Lane, const B: usize>(ctx: &Ctx<B>, m0: &Fl<T, B>, a0: &Fl<T, B>, omega: T, prep: &HPrep) -> State<T, B> {
    let s = horizon_series(ctx, m0, a0, omega, prep);
    let u = ctx.u0().mul_pwr2(1.0 / series_scale(ctx.u0().hi));
    [horner(&s[0], u), horner(&s[1], u), horner(&s[2], u), horner(&s[3], u)]
}

/// `psolve` on a jet lane for the coefficient of order j alone, into f, whose coefficients below j are the solution's
/// from the calls for the lower orders (multishoot's `PeriodicLu::solve_at`): the right-hand side of order j,
/// rhs_j - sum_{i=1..j} (omega_i D + kappa_i) f_{j-i}, and its solve, so that f_j is `psolve`'s bit for bit.
#[allow(clippy::too_many_arguments)]
pub(crate) fn psolve_at<T: Lane, const B: usize>(
    ctx: &Ctx<B>,
    prep: &HPrep,
    kk: usize,
    kappa: &Fl<T, B>,
    rhs: &Fl<T, B>,
    omega: &T,
    f: &mut Fl<T, B>,
    j: usize,
) {
    prep.lus[kk].solve_at(&DOp { d: &ctx.d, c: ctx.dc.as_ref(), team: None }, omega, kappa, rhs, f, j);
}

/// the series `horizon_series_at` keeps (`keep`, each of ks + 2 entries), in this order: p, m, a (alpha with
/// HALPHA_ON), c, a^2, q^2, the tau derivatives of p and m, p + m, v, w, z, a^2 - 1 (HALPHA_ON); p + m before p_k (the
/// value `horizon_series` reads before p_k's solve); v + c, v - (n - 1) c, p - m, p - m before p_k, q^2 - (n - 1) a^2;
/// and the intermediates that enter a product: the factor of n - 1 in c's recursion, D p_k, D m_k, the factor of n - 1
/// in a's recursion (HALPHA_ON), and the factor of 1/z_0 in m's; then omega (lane 0) and 1/z_0
pub(crate) const H_SERIES: usize = 25;

/// `horizon_series` for the coefficient of order j in the jet variable alone, into the series of `keep`
/// (H_SERIES), which hold their coefficients below j from the calls for the lower orders: each coefficient j formed in
/// the order `horizon_series` forms it, so that it is that coefficient bit for bit, the periodic solves by
/// `psolve_at`. p_k is zero while the sums that `horizon_series` forms before solving for it read it, and the p + m and
/// p - m it reads then are kept apart. Jet lanes at rate zero, without HALPHA_MUT; the series runs to ks (no early end
/// on jets). delta is the global's lane (omega = 2 pi / delta, kept).
pub fn horizon_series_at<T: Lane, const B: usize>(
    ctx: &Ctx<B>,
    m0: &Fl<T, B>,
    a0: &Fl<T, B>,
    delta: &T,
    prep: &HPrep,
    keep: &mut Vec<Vec<Fl<T, B>>>,
    j: usize,
) {
    debug_assert!(T::NJ > 0 && prep.rate.is_zero() && ctx.horizon_alpha != HALPHA_MUT, "horizon_series_at: jet lanes");
    match delta.coefs() {
        Coefs::D(_) => horizon_series_at_in::<T, DV, B>(ctx, m0, a0, delta, prep, keep, j),
        Coefs::Q(_) => horizon_series_at_in::<T, QV, B>(ctx, m0, a0, delta, prep, keep, j),
        Coefs::O(_) => horizon_series_at_in::<T, OV, B>(ctx, m0, a0, delta, prep, keep, j),
        Coefs::None => unreachable!("horizon_series_at: jet lanes"),
    }
}

/// `horizon_series_at` on jets of coefficients C, the sums and constant factors of the recursion formed at j alone
fn horizon_series_at_in<T: Lane, C: CoefLane, const B: usize>(
    ctx: &Ctx<B>,
    m0: &Fl<T, B>,
    a0: &Fl<T, B>,
    delta: &T,
    prep: &HPrep,
    keep: &mut Vec<Vec<Fl<T, B>>>,
    j: usize,
) {
    let ks = ctx.ks;
    let z = Fl::<T, B>::zero();
    if keep.len() < H_SERIES {
        *keep = vec![vec![z; ks + 2]; H_SERIES];
    }
    let [pp, mm, aa, cc, a2, q2, dp, dm, pm, vv, ww, zc, am1, pmp, vs, vd, pd, pdp, uq, ca1, dpp, dmm, agu, rest, kept] =
        &mut keep[..H_SERIES]
    else {
        unreachable!("twenty-five series")
    };
    let sig = series_scale(ctx.u0().hi);
    let isig = 1.0 / sig;
    let n1 = dim::<T, B>(ctx) - T::P::one();
    let nh = dim::<T, B>(ctx).mul_f(0.5);
    let nh_kappa = if ctx.mutate == JET_MUT_KAPPA { T::P::from_dd(ctx.n.mul_f(0.5)) } else { nh };
    let one = Fl::<T, B>::splat(DD::ONE);
    let alpha = ctx.horizon_alpha != 0;
    T::div_at(&T::splat(DD::TWO_PI), delta, j, &mut kept[0].0[0]);
    let omega = kept[0].0[0];
    let a00 = if alpha { *a0 - one } else { *a0 };
    aa[0].copy_at(&a00, j);
    cc[0].copy_at(&one, j);
    mm[0].copy_at(m0, j);
    aa[0].mul_at(&aa[0], j, &mut a2[0]);
    dapply_at(ctx, &mm[0], j, &mut dmm[0]);
    dmm[0].mul_t_at(&omega, j, &mut dm[0]);
    let sone = one.mul_pwr2(sig);
    let wfun = |c: &[Fl<T, B>], i: usize| -> Fl<T, B> {
        match i {
            0 => one - c[0],
            1 => -c[1] - sone,
            _ => -c[i],
        }
    };
    let zfun = |c: &[Fl<T, B>], i: usize| -> Fl<T, B> {
        match i {
            0 => c[0] + one,
            1 => c[1] - sone,
            _ => c[i],
        }
    };
    ww[0].copy_at(&wfun(cc, 0), j);
    zc[0].copy_at(&zfun(cc, 0), j);
    one.div_at(&zc[0], j, &mut kept[1]);
    // The sums of order kk in five rounds, each formed together (sums_at): those on series formed when
    // kk begins; those that read c_(kk+1), before p_kk's solve; p squared; a uq; a2_(kk+1). Each reads
    // what horizon_series reads, so the order changes no bit.
    let (mut t, mut u, mut sd, mut dd, mut umm, mut wpu, mut zmu, mut rhs) = (z, z, z, z, z, z, z, z);
    let wi = |i: usize| i as f64;
    // Every sum of the rounds in their order, its terms on the orders below j formed here. p_kk is zero before its
    // solve: the sum of p and w leaves it out, and the term i = 0 of the sums with p - m and p + m is a sum of its own.
    let mids = (ctx.series_split != 0 && j >= 2).then(|| {
        use multidouble::dual::mutate;
        let drop1 = ctx.mutate == SPLIT_MUT_DROP_L1;
        if drop1 {
            mutate::set(mutate::JET_MIDDLE);
        }
        let sums = [
            MidSum::new(cc, if alpha { am1 } else { a2 }),
            MidSum::sq(mm),
            MidSum::new(pp, ww).range(1, 2).weighted(&wi),
            MidSum::new(vs, pd).range(1, 0),
            MidSum::new(vd, pm).range(1, 0),
            MidSum::new(&vs[..1], pdp),
            MidSum::new(&vd[..1], pmp),
            MidSum::new(mm, zc).range(0, 1).weighted(&wi),
            MidSum::sq(pp),
            MidSum::new(aa, uq),
            MidSum::sq(aa),
        ];
        let mids = Middles::new(&sums, ks + 2, j);
        if drop1 {
            mutate::set(0);
        }
        mids
    });
    // coefficient j of the sums from `first` on in that order
    let form = |first: usize, round: Vec<SumAt<'_, T, B>>| match &mids {
        Some(m) => round.into_iter().enumerate().for_each(|(i, s)| m.sum_at(first + i, s)),
        None => sums_at(round, j),
    };
    // coefficient j alone of the expressions that horizon_series forms on whole jets
    let c = |f: &Fl<T, B>| coef_at::<C, T, B>(f, j);
    let zero = Fl::<C, B>::zero();
    let (onej, sonej) = (c(&one), c(&sone));
    let wj = |cs: &[Fl<T, B>], i: usize| match i {
        0 => onej - c(&cs[0]),
        1 => -c(&cs[1]) - sonej,
        _ => -c(&cs[i]),
    };
    let zj = |cs: &[Fl<T, B>], i: usize| match i {
        0 => c(&cs[0]) + onej,
        1 => c(&cs[1]) - sonej,
        _ => c(&cs[i]),
    };
    for kk in 0..=ks {
        let kf = kk as f64;
        // past ks horizon_series forms neither a's nor m's next coefficient
        let more = kk < ks;
        if alpha {
            put_at(&mut am1[kk], j, c(&aa[kk]).mulf(2.0) + c(&a2[kk]));
        }
        let round = vec![
            if alpha { SumAt::new(&mut ca1[kk], cc, am1, kk) } else { SumAt::new(&mut t, cc, a2, kk) },
            SumAt::sq(&mut umm, mm, kk),
        ];
        form(0, round);
        if !alpha {
            put_at(&mut ca1[kk], j, c(&t) - c(&cc[kk]));
        }
        ca1[kk].mulp_at(&n1, j, &mut t);
        let c_next = mul_recip(ctx, c(&cc[kk]).mulf(kf) - c(&t), kk + 1).mul_pwr2(sig);
        put_at(&mut cc[kk + 1], j, c_next);
        put_at(&mut ww[kk + 1], j, wj(cc, kk + 1) - wj(cc, kk).mul_pwr2(sig));
        put_at(&mut vv[kk], j, c(&cc[kk + 1]).mulf((kk + 1) as f64).mul_pwr2(isig) - c(&cc[kk]).mulf(kf));
        put_at(&mut zc[kk + 1], j, zj(cc, kk + 1) - zj(cc, kk).mul_pwr2(sig));
        put_at(&mut vs[kk], j, c(&vv[kk]) + c(&cc[kk]));
        cc[kk].mulp_at(&n1, j, &mut t);
        put_at(&mut vd[kk], j, c(&vv[kk]) - c(&t));
        // p_k is zero where horizon_series reads it before its solve
        put_at(&mut pmp[kk], j, zero + c(&mm[kk]));
        put_at(&mut pdp[kk], j, zero - c(&mm[kk]));
        let (s_sum, d_sum) = if mids.is_some() {
            let mut round = vec![
                SumAt::new(&mut wpu, pp, ww, kk + 1).range(1, kk.saturating_sub(1)).weighted(&wi),
                SumAt::new(&mut sd, vs, pd, kk).range(1, kk),
                SumAt::new(&mut dd, vd, pm, kk).range(1, kk),
                SumAt::new(&mut t, &vs[..1], pdp, kk).range(0, 0),
                SumAt::new(&mut u, &vd[..1], pmp, kk).range(0, 0),
            ];
            if more {
                round.push(SumAt::new(&mut zmu, mm, zc, kk + 1).range(0, kk).weighted(&wi));
            }
            form(2, round);
            (c(&sd) + c(&t), c(&dd) + c(&u))
        } else {
            let pk = pp[kk];
            if ctx.mutate != JET_MUT_AT_ROUND {
                pp[kk] = z;
            }
            std::mem::swap(&mut pm[kk], &mut pmp[kk]);
            std::mem::swap(&mut pd[kk], &mut pdp[kk]);
            let mut round = vec![
                SumAt::new(&mut wpu, pp, ww, kk + 1).range(0, kk).weighted(&wi),
                SumAt::new(&mut sd, vs, pd, kk),
                SumAt::new(&mut dd, vd, pm, kk),
            ];
            if more {
                round.push(SumAt::new(&mut zmu, mm, zc, kk + 1).range(0, kk).weighted(&wi));
            }
            sums_at(round, j);
            std::mem::swap(&mut pm[kk], &mut pmp[kk]);
            std::mem::swap(&mut pd[kk], &mut pdp[kk]);
            pp[kk] = pk;
            (c(&sd), c(&dd))
        };
        let (rs, ms) = ((s_sum + d_sum).mul_pwr2(0.5), (s_sum - d_sum).mul_pwr2(0.5));
        let wpus = c(&wpu).mul_pwr2(isig);
        let tau = if kk >= 1 { -c(&dp[kk - 1]).mul_pwr2(sig) } else { zero };
        let c1 = cc[1].mul_pwr2(isig);
        let kappa = ((c1 + one).mulf(kf) + c1 + one).addp(-nh_kappa);
        put_at(&mut rhs, j, -((tau - wpus) + rs));
        psolve_at(ctx, prep, kk, &kappa, &rhs, &omega, &mut pp[kk], j);
        dapply_at(ctx, &pp[kk], j, &mut dpp[kk]);
        dpp[kk].mul_t_at(&omega, j, &mut dp[kk]);
        put_at(&mut pm[kk], j, c(&pp[kk]) + c(&mm[kk]));
        put_at(&mut pd[kk], j, c(&pp[kk]) - c(&mm[kk]));
        form(8, vec![SumAt::sq(&mut t, pp, kk)]);
        put_at(&mut q2[kk], j, c(&t) + c(&umm));
        if kk == ks {
            break;
        }
        a2[kk].mulp_at(&n1, j, &mut t);
        put_at(&mut uq[kk], j, c(&q2[kk]) - c(&t));
        form(9, vec![SumAt::new(&mut u, aa, uq, kk)]);
        let ag = if alpha {
            put_at(&mut agu[kk], j, c(&aa[kk]).mulf(2.0) + c(&a2[kk]).mulf(3.0));
            agu[kk].mulp_at(&n1, j, &mut t);
            (c(&q2[kk]) + c(&u)) - c(&t)
        } else {
            aa[kk].mulp_at(&n1, j, &mut t);
            c(&u) + c(&t)
        };
        let a_next = mul_recip(ctx, c(&aa[kk]).mulf(kf) - ag.mulf(0.5), kk + 1).mul_pwr2(sig);
        put_at(&mut aa[kk + 1], j, a_next);
        form(10, vec![SumAt::sq(&mut a2[kk + 1], aa, kk + 1)]);
        let tau = if kk >= 1 { c(&dm[kk]) - c(&dm[kk - 1]).mul_pwr2(sig) } else { c(&dm[kk]) };
        let zmus = c(&zmu).mul_pwr2(isig);
        pp[kk].mulp_at(&nh, j, &mut t);
        put_at(&mut rest[kk], j, ((tau - zmus) + ms) + c(&t));
        rest[kk].mul_at(&kept[1], j, &mut u);
        put_at(&mut mm[kk + 1], j, mul_recip(ctx, c(&u), kk + 1).mul_pwr2(sig));
        dapply_at(ctx, &mm[kk + 1], j, &mut dmm[kk + 1]);
        dmm[kk + 1].mul_t_at(&omega, j, &mut dm[kk + 1]);
    }
}

/// `horizon_state` for the coefficient of order j alone (`horizon_series_at`, then each field's sum at coefficient j,
/// a's with its value a0 at order 0 as `horizon_series` returns it)
pub fn horizon_state_at<T: Lane, const B: usize>(
    ctx: &Ctx<B>,
    m0: &Fl<T, B>,
    a0: &Fl<T, B>,
    delta: &T,
    prep: &HPrep,
    keep: &mut Vec<Vec<Fl<T, B>>>,
    j: usize,
) -> State<T, B> {
    horizon_series_at(ctx, m0, a0, delta, prep, keep, j);
    let u = ctx.u0().mul_pwr2(1.0 / series_scale(ctx.u0().hi));
    let ks = ctx.ks;
    let saved = std::mem::replace(&mut keep[2][0], *a0);
    let s = std::array::from_fn(|f| horner_at(&keep[f][..=ks], u, j));
    keep[2][0] = saved;
    s
}

// ---------------------------------------------------------------------------------------------------------------
// the equations for multishoot
// ---------------------------------------------------------------------------------------------------------------

/// hp's equations as multishoot's `Equations`: the fields p, m, a, c (NF = 4), the centre data p1, c0 (NL = 2), the
/// horizon data m_h, a_h (NR = 2) and Delta (NG = 1), on the context's constants and controls
pub struct Dss<'a, const B: usize>(pub &'a Ctx<B>);

impl<const B: usize> Equations<B> for Dss<'_, B> {
    const NF: usize = 4;
    const NL: usize = 2;
    const NR: usize = 2;
    const NG: usize = 1;
    const NAUX: usize = N_AUX;
    // every form taylor_coeffs runs writes each entry of its work before reading it (reuse_tests); taylor_coeffs_at
    // never gets a kept work, as the jet sessions that call it make their own
    const REUSE_WORK: bool = true;
    type Prep = HPrep;

    fn try_prepare(&self, zh: &[f64], zl: &[f64]) -> Result<HPrep, String> {
        self.try_prepare_rate(zh, zl, Rate::ZERO)
    }

    /// the horizon LUs at the state's double-double a_h and Delta (the preconditioners of the refined solves in quad-
    /// and octo-double), and at a nonzero rate the factors of the shifted solves (hp/modecount_cx's HLus); the error of
    /// an LU with a zero or non-finite pivot is the entry point's
    fn try_prepare_rate(&self, zh: &[f64], zl: &[f64], rate: Rate) -> Result<HPrep, String> {
        let ctx = self.0;
        let ah = ctx.fld(zh, zl, ctx.off_ah());
        let delta = delta_of(zh, zl);
        let lus = horizon_lus(ctx, &ah, delta, true, rate)?;
        Ok(HPrep { lus, rate })
    }

    fn taylor_coeffs<T: Lane>(&self, x0: f64, g: &[T], w: &mut Work<T, B>) {
        taylor_coeffs(self.0, x0, omega_of(self.0, g[0]), w);
    }

    /// order k alone on jet lanes at rate zero (`taylor_coeffs_at`), every order on any other lane and on the tilted
    /// segment, which has no order-at-a-time form
    fn taylor_coeffs_at<T: Lane>(&self, x0: f64, g: &[T], w: &mut Work<T, B>, k: usize) {
        if T::NJ > 0 && w.rate == Rate::ZERO && !self.0.tilt.as_ref().is_some_and(|t| t.covers(x0)) {
            taylor_coeffs_at(self.0, x0, &g[0], w, k);
        } else {
            self.taylor_coeffs(x0, g, w);
        }
    }

    fn left_state<T: Lane>(&self, _x: f64, data: &[Fl<T, B>], g: &[T], prep: &HPrep) -> multishoot::State<T, B> {
        centre_state(self.0, &data[0], &data[1], omega_of(self.0, g[0]), &prep.rate).to_vec()
    }

    /// order k alone on jet lanes at rate zero (`centre_state_at`), every order on any other lane
    fn left_state_at<T: Lane>(
        &self,
        x: f64,
        data: &[Fl<T, B>],
        g: &[T],
        prep: &HPrep,
        keep: &mut Vec<Vec<Fl<T, B>>>,
        k: usize,
    ) -> multishoot::State<T, B> {
        if T::NJ > 0 && prep.rate.is_zero() && !tail_active::<T, B>(self.0) {
            centre_state_at(self.0, &data[0], &data[1], &g[0], keep, k).to_vec()
        } else {
            self.left_state(x, data, g, prep)
        }
    }

    fn right_state<T: Lane>(&self, _x: f64, data: &[Fl<T, B>], g: &[T], prep: &HPrep) -> multishoot::State<T, B> {
        horizon_state(self.0, &data[0], &data[1], omega_of(self.0, g[0]), prep).to_vec()
    }

    /// order k alone on jet lanes at rate zero without HALPHA_MUT (`horizon_state_at`), every order otherwise
    fn right_state_at<T: Lane>(
        &self,
        x: f64,
        data: &[Fl<T, B>],
        g: &[T],
        prep: &HPrep,
        keep: &mut Vec<Vec<Fl<T, B>>>,
        k: usize,
    ) -> multishoot::State<T, B> {
        if T::NJ > 0 && prep.rate.is_zero() && !tail_active::<T, B>(self.0) && self.0.horizon_alpha != HALPHA_MUT {
            horizon_state_at(self.0, &data[0], &data[1], &g[0], prep, keep, k).to_vec()
        } else {
            self.right_state(x, data, g, prep)
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// residual, Jacobian (multishoot's)
// ---------------------------------------------------------------------------------------------------------------

pub(crate) fn delta_of(zh: &[f64], zl: &[f64]) -> DD {
    let l = zh.len();
    DD { hi: zh[l - 1], lo: zl[l - 1] }
}

pub fn phase_row<const B: usize>(ctx: &Ctx<B>, p1: &Fl<DV, B>) -> DD {
    let mut acc = DD::ZERO;
    for i in 0..Ctx::<B>::M {
        acc = acc + ctx.phase.get(i) * p1.get(i);
    }
    acc
}

fn split(f: &[DD]) -> (Vec<f64>, Vec<f64>) {
    f.iter().map(|v| (v.hi, v.lo)).unzip()
}

/// Residual (hi, lo), length L.
pub fn residual<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], par: bool) -> Result<(Vec<f64>, Vec<f64>), String> {
    let sh = ctx.shooting();
    let z = [zh, zl];
    let f = sh.residual::<Double>(&z, par)?;
    Ok(split(&f))
}

/// a double-double vector as its high and low parts
type HiLo = (Vec<f64>, Vec<f64>);

/// The residual on a jet state z(h) = sum_k z_k h^k with the dimension n + h as the jet variable: zs are the
/// coefficient vectors z_k (hi, lo), at most N of them, and the result the residual's coefficients of orders
/// 0..nout-1 (nout <= N), each (hi, lo) of length L. With z_k absent (zero) the order-k coefficient is the right-hand
/// side of order k of the Taylor continuation in D (notes/QUAD_DOUBLE.md 13.15). The horizon LUs are those of the
/// values (z_0); psolve continues them order by order.
pub fn residual_jet<const N: usize, const B: usize>(ctx: &Ctx<B>, zs: &[(&[f64], &[f64])], par: bool, nout: usize) -> Result<Vec<HiLo>, String> {
    let zp: Vec<Vec<&[f64]>> = zs.iter().map(|&(h, lo)| vec![h, lo]).collect();
    let f = residual_jet_in::<Double, N, B>(ctx, &zp, par, nout)?;
    Ok(f.iter().map(|v| split(v)).collect())
}

/// Exact Jacobian dF/dz by forward-mode duals, column-major with leading dimension ld_for(L): (hi, lo, ld).
pub fn jacobian<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], par: bool) -> Result<(Vec<f64>, Vec<f64>, usize), String> {
    let (mut c, ld) = jacobian_in::<Double, B>(ctx, &[zh, zl], par)?;
    let jl = c.pop().expect("two parts");
    let jh = c.pop().expect("two parts");
    Ok((jh, jl, ld))
}

// ---------------------------------------------------------------------------------------------------------------
// the residual, its jet, the exact Jacobian and the Newton step in any precision (quad-double: notes/QUAD_DOUBLE.md
// section 12; octo-double: notes/OCTO_DOUBLE.md): multishoot's at multidouble's `Precision` (`Double`, `Quad`, `Octo`),
// the state in PARTS parts, the horizon solves refined to the lanes' precision (psolve, `Lane::VAL_QD`,
// `Lane::VAL_OD`), the model's constants double-double, so that the discrete system is the double-double solver's
// ---------------------------------------------------------------------------------------------------------------

/// `Ctx::mutate` for the quad-double entry points (the control of their precision checks): the state read in its
/// double-double part only (multishoot's `Control::HalfParts`)
pub const QD_MUT_STATE_DD: u8 = 9;
/// `Ctx::mutate` for the octo-double entry points: the state read in its quad-double part only (its first four parts)
pub const OD_MUT_STATE_QD: u8 = 10;

impl<const B: usize> Ctx<B> {
    /// `shooting` for an evaluation in P: the state read in its lower half of parts (multishoot's
    /// `Control::HalfParts`) under P's state mutation, QD_MUT_STATE_DD or OD_MUT_STATE_QD
    pub fn shooting_in<P: Precision<Native>>(&self) -> Shooting<Dss<'_, B>, B> {
        let mut s = self.shooting();
        let code = match P::PARTS {
            4 => QD_MUT_STATE_DD,
            8 => OD_MUT_STATE_QD,
            _ => 0,
        };
        if code != 0 && self.mutate == code {
            s.set_control(Control::HalfParts);
        }
        if self.mutate == JAC_MUT_TANGENT_ORDER {
            s.set_control(Control::TangentOrder);
        }
        s
    }
}

/// The residual with every block in the precision P, one scalar per row: each block reads its inputs, Delta and its
/// target in all parts, and the projected rows and the phase row are in P too
pub fn residual_in<P: Precision<Native>, const B: usize>(ctx: &Ctx<B>, z: &[&[f64]], par: bool) -> Result<Vec<P::Scalar>, String> {
    ctx.shooting_in::<P>().residual::<P>(z, par)
}

/// The residual on a jet state z(h) = sum_k z_k h^k in P (`P::J<N>` lanes), with the dimension n + h as the jet
/// variable: at most N coefficient vectors, each in PARTS parts, and F's coefficients of orders 0..nout-1 (nout <= N).
/// The horizon LUs are those of z_0's double-double part, the preconditioners of the refined solves; the D-dependent
/// constants are formed in the jet's parameter arithmetic, so order 0 is residual_in's residual up to that rounding.
pub fn residual_jet_in<P: Precision<Native>, const N: usize, const B: usize>(
    ctx: &Ctx<B>,
    zs: &[Vec<&[f64]>],
    par: bool,
    nout: usize,
) -> Result<Vec<Vec<P::Scalar>>, String> {
    ctx.shooting_in::<P>().residual_jet::<P, N>(zs, par, nout)
}

/// The exact Jacobian in P by forward-mode duals (`P::U` lanes, one evaluation per column): (PARTS column-major part
/// arrays with leading dimension ld_for(L), ld), part q of entry (i, j) at c[q][j ld + i]
pub fn jacobian_in<P: Precision<Native>, const B: usize>(ctx: &Ctx<B>, z: &[&[f64]], par: bool) -> Result<(Vec<Vec<f64>>, usize), String> {
    ctx.shooting_in::<P>().jacobian::<P>(z, par)
}

/// The octo-double exact Jacobian with n tangents per evaluation (multishoot's `with_tangents`: `jacobian_tangents`
/// with multidouble's `Oun<n>`, n columns of a block from one evaluation, the value formed once for them): bit for bit
/// `jacobian_in`'s at `Octo`, which n = 1 is. n is 1, 2, 4 or 8.
pub fn jacobian_o_tangents<const B: usize>(ctx: &Ctx<B>, z: &[&[f64]], par: bool, n: usize) -> Result<(Vec<Vec<f64>>, usize), String> {
    let sh = ctx.shooting_in::<Octo>();
    if n == 1 {
        return sh.jacobian::<Octo>(z, par);
    }
    Problem::<Octo>::jacobian(&sh.with_tangents(n)?, z, par)
}

/// `newton_in` at `Octo` with the Jacobian of `jacobian_o_tangents` (n tangents per evaluation, multishoot's
/// `with_tangents`): bit for bit `newton_in`'s, which n = 1 is
pub fn newton_o_tangents<const B: usize>(ctx: &Ctx<B>, z: &[&[f64]], par: bool, n: usize) -> Result<multisolver::newton::Step<Octo>, String> {
    let sh = ctx.shooting_in::<Octo>();
    if n == 1 {
        return sh.newton_step::<Octo>(z, par);
    }
    multisolver::newton::newton_step::<Octo, _>(&sh.with_tangents(n)?, z, par)
}

/// The Newton step in P at z: dz = -J^-1 F in PARTS parts, F, the dense LU in P and the seconds of the residual, the
/// Jacobian, the factorization and the solve (multishoot's `newton_step`)
pub fn newton_in<P: Precision<Native>, const B: usize>(ctx: &Ctx<B>, z: &[&[f64]], par: bool) -> Result<multisolver::newton::Step<P>, String> {
    ctx.shooting_in::<P>().newton_step::<P>(z, par)
}

/// The Jacobian in plain f64 (the same columns with `Fu` lanes: constants and the base state rounded to f64, the
/// horizon solves with the hi parts of the double-double LU factors), column-major with leading dimension
/// ld_for(L): (J, ld). For the mixed-precision Newton step (double-double residual, f64 Jacobian).
pub fn jacobian_f64<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], par: bool) -> Result<(Vec<f64>, usize), String> {
    jacobian_f64_lanes::<Fu, B>(ctx, zh, zl, par)
}

/// The f64 Jacobian with `Dtn<N>` lanes: a double-double base trajectory and N f64 tangents per evaluation (N
/// columns of one block at a time), column-major with leading dimension ld_for(L): (J, ld).
pub fn jacobian_dtn<const N: usize, const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], par: bool) -> Result<(Vec<f64>, usize), String> {
    jacobian_f64_lanes::<Dtn<N>, B>(ctx, zh, zl, par)
}

/// The f64 Jacobian with `Fun<N>` lanes: an f64 base trajectory and N f64 tangents per evaluation: (J, ld).
pub fn jacobian_fun<const N: usize, const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], par: bool) -> Result<(Vec<f64>, usize), String> {
    jacobian_f64_lanes::<Fun<N>, B>(ctx, zh, zl, par)
}

/// The f64 Jacobian with T::NT tangents per evaluation (TAN_F64 lanes): multishoot's `jacobian_f64`; with
/// Ctx::f64_dd's HDD_BLOCK, HDD_LASTSEG or HDD_DTN some blocks' columns on other lanes (`f64_lanes_of`, multishoot's
/// `jacobian_f64_by`).
fn jacobian_f64_lanes<T: Lane, const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], par: bool) -> Result<(Vec<f64>, usize), String> {
    let sh = ctx.shooting();
    if ctx.f64_dd & (HDD_BLOCK | HDD_LASTSEG | HDD_DTN) != 0 {
        return sh.jacobian_f64_by::<T>(&[zh, zl], par, |b| f64_lanes_of(ctx, b));
    }
    sh.jacobian_f64::<T>(&[zh, zl], par)
}

/// The lanes of block b's column tasks in the f64 Jacobian under Ctx::f64_dd: `Du` (the double-double Jacobian's
/// columns, rounded to f64 when stored, its projected rows formed before the rounding) for the horizon block
/// (HDD_BLOCK) or the last segment (HDD_LASTSEG), `Dtn<4>` for the horizon block (HDD_DTN), the call's lanes otherwise
fn f64_lanes_of<const B: usize>(ctx: &Ctx<B>, b: usize) -> BlockLanes {
    let k = ctx.k();
    if (ctx.f64_dd & HDD_BLOCK != 0 && b == k) || (ctx.f64_dd & HDD_LASTSEG != 0 && k >= 2 && b == k - 1) {
        BlockLanes::Double
    } else if ctx.f64_dd & HDD_DTN != 0 && b == k {
        BlockLanes::Dtn4
    } else {
        BlockLanes::Lanes
    }
}

/// Deliberate breakage of `jvp`, for the controls of hp/largeD_mixed_check.py: the Delta tangent scaled by
/// 1 + 1e-20 (a subtle error in one column's contribution)
pub const JVP_MUT_DELTA: u8 = 1;
/// residual_jet's controls (Ctx::mutate): the dimension frozen (the jet variable a constant, so every coefficient
/// past the value is that of a fixed n: the Taylor continuation then predicts no change, and must fail its branch
/// test), and kappa's dependence on n frozen (the horizon exponents at fixed n: must fail the residual test)
pub const JET_MUT_FREEZE_N: u8 = 21;
pub const JET_MUT_KAPPA: u8 = 22;
/// the control of the series one order at a time (Ctx::mutate): `taylor_coeffs_at` forms (c a^2)_1 - c_1 without
/// keeping it, so its product with n - 1 reads a coefficient that was never formed
pub const JET_MUT_AT_KEEP: u8 = 24;
/// the control of the octo-double Jacobian with several tangents per evaluation (Ctx::mutate): each evaluation's
/// tangents read in reverse order (multishoot's `Control::TangentOrder`), so its columns land in one another's places
pub const JAC_MUT_TANGENT_ORDER: u8 = 25;
/// the control of the order-k sums formed together (Ctx::mutate): `horizon_series_at` forms its sums before p_k's solve
/// with p_k in place, as a sum moved past that solve would read it, so the weighted sum of p and w reads p_k's lower
/// coefficients where `horizon_series` reads zero
pub const JET_MUT_AT_ROUND: u8 = 26;
/// the control of the centre's order-k rounds (Ctx::mutate): `centre_series_at` forms the sum of a and uq in its first
/// round, before uq_k, so the term a_0 uq_k reads uq_k's coefficient j unformed
pub const JET_MUT_AT_ROUND_C: u8 = 27;

/// the dimension in the lane's parameter arithmetic (multidouble's Param): the double-double scalar on every lane
/// but a jet, bit for bit as before; on a jet the series n + h, so the coefficients carry their own derivatives in
/// n (the Taylor continuation in D, notes/QUAD_DOUBLE.md 13.15); JET_MUT_FREEZE_N keeps it a constant
pub(crate) fn dim<T: Lane, const B: usize>(ctx: &Ctx<B>) -> T::P {
    if ctx.mutate == JET_MUT_FREEZE_N {
        T::P::from_dd(ctx.n)
    } else {
        <T::P as Param>::var(ctx.n)
    }
}
/// the control of the complex-rate mode matrix's check (mode_tests): the horizon solves at a complex rate with their
/// tangents solved by the M x M factors at rate zero (multishoot's Control::RateUnshifted), the 2M x 2M form ignored
pub const MODE_MUT_REAL_SOLVE: u8 = 23;
/// the control of the real-rate mode matrix's check (mode_tests): the quad- and octo-double refinement of the horizon
/// solves at a nonzero rate with its residual formed without the rate's shift (multishoot's Control::RateResidual)
pub const MODE_MUT_RATE_RESIDUAL: u8 = 28;
/// `jvp` control: the horizon block's state tangent dropped
pub const JVP_MUT_HORIZON: u8 = 2;
/// `jvp` control: the phase row's product dropped
pub const JVP_MUT_PHASE: u8 = 3;

/// Exact Jacobian-vector product J v in double-double: the tangent of the residual along v, by one forward-mode
/// pass per block (`Du` lanes, the lanes of the double-double Jacobian) with the block's inputs and Delta carrying
/// v's entries as their tangent (multishoot's `jvp`). It equals the double-double Jacobian times v to double-double
/// rounding, for a cost of about K + 1 Jacobian columns. Returns (Jv hi, Jv lo, F hi, F lo): the residual comes with
/// it. mutate: JVP_MUT_* (controls; 0 none).
#[allow(clippy::type_complexity)]
pub fn jvp<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], vh: &[f64], vl: &[f64], par: bool, mutate: u8) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>), String> {
    let l = ctx.len();
    let m = Ctx::<B>::M;
    if zh.len() != l || zl.len() != l || vh.len() != l || vl.len() != l {
        return Err(format!("z and v must have length {l}"));
    }
    if ctx.lam.hi != 0.0 {
        return Err("jvp: no mode-matrix shift (lam) supported".into());
    }
    // JVP_MUT_DELTA: the Delta tangent dv + dv 1e-20
    let sh = ctx.shooting();
    let (mut jv, f) = if mutate == JVP_MUT_DELTA {
        let dv = delta_of(vh, vl);
        let dv = dv + dv * DD::from_f64(1e-20);
        let (mut h, mut lpart) = (vh.to_vec(), vl.to_vec());
        (h[l - 1], lpart[l - 1]) = (dv.hi, dv.lo);
        sh.jvp::<Double>(&[zh, zl], &[&h, &lpart], par)?
    } else {
        sh.jvp::<Double>(&[zh, zl], &[vh, vl], par)?
    };
    let kb = ctx.k();
    if mutate == JVP_MUT_HORIZON {
        let (t, r0) = (ctx.block_target(kb), kb * 4 * m);
        for q in 0..4 {
            let d = -ctx.fld(vh, vl, t + q * m);
            for i in 0..m {
                jv[r0 + q * m + i] = d.get(i);
            }
        }
        // its projected rows: Pi on the rows, Pi' on v's pinned unknowns, as the engine forms them
        for p in &sh.projected {
            let r0 = sh.row_block(p.block) + p.field * m;
            let y: Vec<DD> = (0..m).map(|j| DD::new(vh[p.pin + j], vl[p.pin + j])).collect();
            let rows = p.apply::<Double>(&jv[r0..r0 + m], Some(&y), false);
            jv[r0..r0 + m].copy_from_slice(&rows);
        }
    }
    if mutate == JVP_MUT_PHASE {
        jv[l - 1] = DD::ZERO;
    }
    let (jh, jl) = split(&jv);
    let (fh, fl) = split(&f);
    Ok((jh, jl, fh, fl))
}

/// The Newton system of the mixed-precision step in block storage: the f64 Jacobian (TAN_F64 lanes T: `Fu`,
/// `Fun<N>` or `Dtn<N>`) built block by block and factored by the staircase LU (multishoot's `jacobian_staircase`,
/// multidouble's `StaircaseLu`) without forming the dense matrix; its entries are those of the dense f64 Jacobian.
/// Not for the frozen-harmonics layout (Ctx::freeze couples the horizon block to p1) or a mode matrix (lam != 0).
/// mutate: MUT_PIVOT, MUT_LINK (controls).
pub fn jacobian_block<T: Lane, const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], par: bool, mutate: u8) -> Result<StaircaseLu, String> {
    if ctx.freeze.is_some() {
        return Err("block storage does not support the frozen-harmonics layout (kfreeze)".into());
    }
    if ctx.lam.hi != 0.0 || !T::TAN_F64 {
        return Err("block storage is for the f64 Jacobian only".into());
    }
    let mut sh = ctx.shooting();
    sh.set_control(match mutate {
        MUT_PIVOT => Control::StaircasePivot,
        MUT_LINK => Control::StaircaseLink,
        _ => Control::None,
    });
    sh.jacobian_staircase::<T>(&[zh, zl], par)
}

/// `jacobian_block`'s deliberate breakage for the controls (hp/highm_check.py): one pivot of the staircase LU's middle
/// step scaled by 1 + 1e-6 (multishoot's `Control::StaircasePivot`)
pub const MUT_PIVOT: u8 = 1;
/// the link rows replaced by delta_s = 0, the copies of Delta no longer tied to it (`Control::StaircaseLink`)
pub const MUT_LINK: u8 = 2;

/// The mode matrix M(lam) at a real growth rate lam: the linearization of the residual for perturbations
/// ~ exp(lam tau), Delta held fixed, over the block rows and the unknowns before Delta (multishoot's `mode_matrix`,
/// its real part). Column-major with leading dimension ld_for(L-1): (hi, lo, ld).
pub fn mode_matrix<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], lam: DD, par: bool) -> Result<(Vec<f64>, Vec<f64>, usize), String> {
    let sh = ctx.shooting();
    let mm = sh.mode_matrix(&[zh, zl], Rate::new(lam, DD::ZERO), par)?;
    let ld = mm.ld;
    let mut re = mm.re;
    let l = re.pop().expect("two parts");
    let h = re.pop().expect("two parts");
    Ok((h, l, ld))
}

/// The mode matrix at a real rate in block storage (multishoot's `mode_staircase`): its blocks are
/// `mode_matrix_real_dd`'s entries rounded to f64, the globals held by unit rows, factored by the staircase LU without
/// the dense matrix. Its solves of (b, 0) give the mode system's solution with the globals zero, to f64 accuracy: the
/// factors of an inverse iteration. Not for the frozen-harmonics layout.
pub fn mode_staircase<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], lam: DD, par: bool) -> Result<StaircaseLu, String> {
    if ctx.freeze.is_some() {
        return Err("block storage does not support the frozen-harmonics layout (kfreeze)".into());
    }
    ctx.shooting().mode_staircase(&[zh, zl], lam, par)
}

/// The mode matrix at a real rate from real tangents (multishoot's `mode_matrix_real` at `Double`): `mode_matrix`'s
/// real part bit for bit, without its imaginary part's memory; (hi, lo, ld)
pub fn mode_matrix_real_dd<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], lam: DD, par: bool) -> Result<(Vec<f64>, Vec<f64>, usize), String> {
    let (mut c, ld) = ctx.shooting().mode_matrix_real::<Double>(&[zh, zl], lam, par)?;
    let l = c.pop().expect("two parts");
    let h = c.pop().expect("two parts");
    Ok((h, l, ld))
}

/// M(lam) v without the matrix (multishoot's `mode_jvp` in double-double): the mode matrix's L - 1 rows times v, v of
/// length L with its Delta entry not read; (hi, lo). It equals `mode_matrix`'s real part times v to double-double's
/// rounding.
pub fn mode_jvp<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], vh: &[f64], vl: &[f64], lam: DD, par: bool) -> Result<(Vec<f64>, Vec<f64>), String> {
    let l = ctx.len();
    if zh.len() != l || zl.len() != l || vh.len() != l || vl.len() != l {
        return Err(format!("mode_jvp: z and v must have length {l}"));
    }
    let y = ctx.shooting().mode_jvp::<Double>(&[zh, zl], &[vh, vl], lam, par)?;
    Ok((y.iter().map(|d| d.hi).collect(), y.iter().map(|d| d.lo).collect()))
}

/// The mode matrix M(lam) at the complex growth rate lam = re + i im in P (`Quad` on `Qun<2>` lanes, `Octo` on
/// `Oun<2>`), the complex tangent's real and imaginary parts carried as the lanes' two tangents (multishoot's
/// `mode_matrix_c`), the rate exact as given: (re, im, ld), each P::PARTS column-major part arrays with leading
/// dimension ld_for(L-1). At a real rate the real part is `mode_matrix_real`'s bit for bit and the imaginary part zero.
#[allow(clippy::type_complexity)]
pub fn mode_matrix_c_in<P, T, const B: usize>(ctx: &Ctx<B>, z: &[&[f64]], re: DD, im: DD, par: bool) -> Result<(Vec<Vec<f64>>, Vec<Vec<f64>>, usize), String>
where
    P: Precision<Native>,
    T: Lane + multidouble::dual::Tangents<V = P::V>,
{
    ctx.shooting_in::<P>().mode_matrix_c::<P, T>(z, Rate::new(re, im), par)
}

/// The octo-double LU with partial pivoting (multidouble's `ODLu`) of `mode_matrix_c_in`'s M(lam) at `Octo` in its
/// real form [[Re, -Im], [Im, Re]], of order 2(L-1), which acts on (x_re, x_im)
pub fn mode_lu_o<const B: usize>(ctx: &Ctx<B>, z: &[&[f64]], re: DD, im: DD, par: bool) -> Result<crate::linalg::ODLu, String> {
    let (mr, mi, ld) = mode_matrix_c_in::<Octo, multidouble::native::Oun<2>, B>(ctx, z, re, im, par)?;
    let n = ctx.len() - 1;
    let n2 = 2 * n;
    let ld2 = crate::linalg::ld_for(n2);
    let c: [Vec<f64>; 8] = std::array::from_fn(|q| {
        let mut a = vec![0.0; ld2 * n2];
        for j in 0..n {
            for i in 0..n {
                let (r, m) = (mr[q][j * ld + i], mi[q][j * ld + i]);
                a[j * ld2 + i] = r;
                a[j * ld2 + i + n] = m;
                a[(j + n) * ld2 + i] = -m;
                a[(j + n) * ld2 + i + n] = r;
            }
        }
        a
    });
    crate::linalg::ODLu::factor(n2, ld2, c, par)
}

/// A solver context read from a file written by hp/dump_ctx.py (Rust benches and data-driven tests).
#[cfg(test)]
pub(crate) mod ctxfile {
    use super::*;

    pub fn read(path: &str) -> Vec<f64> {
        let b = std::fs::read(path).unwrap_or_else(|e| panic!("{path}: {e}"));
        b.chunks(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect()
    }

    pub fn m_of(v: &[f64]) -> usize {
        v[0] as usize
    }

    /// (ctx, zh, zl)
    pub fn load<const B: usize>(v: &[f64]) -> (Ctx<B>, Vec<f64>, Vec<f64>) {
        let m = v[0] as usize;
        assert_eq!(m, 8 * B);
        let n = DD::new(v[1], v[2]);
        let (kt, kc, ks, k) = (v[3] as usize, v[4] as usize, v[5] as usize, v[6] as usize);
        let mut i = 7;
        let nodes = v[i..i + k].to_vec();
        i += k;
        let mut segs = Vec::new();
        for _ in 0..k - 1 {
            let len = v[i] as usize;
            segs.push(v[i + 1..i + 1 + len].to_vec());
            i += 1 + len;
        }
        let d = super::dmat_rows::<B>(&v[i..i + m * m], &v[i + m * m..i + 2 * m * m]);
        i += 2 * m * m;
        let phase = Fl::<DV, B>::load(&v[i..i + m], &v[i + m..i + 2 * m]);
        i += 2 * m;
        let l = v[i] as usize;
        let zh = v[i + 1..i + 1 + l].to_vec();
        let zl = v[i + 1 + l..i + 1 + 2 * l].to_vec();
        let ctx = Ctx::<B> { n, d, phase, nodes, segs, kt, kc, ks, freeze: None, match_node: k - 1, lam: DD::ZERO, mutate: 0, f64_dd: 0, horizon_alpha: 0, series_split: 0, exact_recip: 0, recip_planted: 0, de: None, dc: None, dec: None, hmob: 0.0, hrelax: 0, cif: 0, tilt: None, two_pi: 0, freeze_m: 0 };
        assert_eq!(ctx.len(), l);
        (ctx, zh, zl)
    }
}

#[cfg(test)]
mod bench {
    use super::*;
    use crate::field::cs;
    use crate::lane::Du;
    use multishoot::jacobian::Seed;
    use std::time::Instant;

    /// seconds per column for the sample tasks (one block), one evaluation per column (`Du`) or groups of T::NT
    /// columns per evaluation (f64 lanes; the sample is then extended to whole groups of consecutive lanes)
    fn time_cols<T: Lane, const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], prep: &HPrep, tasks: &[(usize, Seed)]) -> f64 {
        let sh = ctx.shooting();
        let z = [zh, zl];
        let g = sh.globals::<Double>(&z);
        let mut s = 0.0;
        let t0 = Instant::now();
        let n = if T::TAN_F64 {
            let mut n = 0;
            for gr in tasks.chunks(T::NT) {
                s += sh.jac_columns_f64::<T>(&z, &g, prep, gr)[0][3];
                n += gr.len();
            }
            n
        } else {
            for &t in tasks {
                s += sh.jac_column::<Double>(&z, &g, prep, t)[3].hi;
            }
            tasks.len()
        };
        assert!(s.is_finite());
        t0.elapsed().as_secs_f64() / n as f64
    }

    fn prim<T: Lane, const B: usize>(ctx: &Ctx<B>, name: &str) {
        let mut f = Fl::<T, B>::zero();
        for b in 0..B {
            f.0[b] = T::splat(DD::from_f64(0.1 + b as f64 * 0.01));
        }
        let reps = 20000;
        let t0 = Instant::now();
        for _ in 0..reps {
            f = ctx.d.apply(&f).mulf(0.01);
        }
        let t_apply = t0.elapsed().as_secs_f64() / reps as f64;
        let xs: Vec<Fl<T, B>> = (0..40).map(|k| f.mulf(1.0 / (k + 1) as f64)).collect();
        let t0 = Instant::now();
        let mut acc = Fl::<T, B>::zero();
        for _ in 0..reps / 10 {
            for k in 0..36 {
                acc = acc + cs(&xs, &xs, k);
            }
        }
        let t_cs = t0.elapsed().as_secs_f64() / (reps / 10 * 36) as f64;
        let per = T::NT.max(1) as f64;
        println!(
            "  {name:6}: DMat::apply {:.2} us, cs (k = 0..35, mean) {:.3} us; per tangent {:.2} / {:.3} us   [{:.1e}]",
            t_apply * 1e6,
            t_cs * 1e6,
            t_apply * 1e6 / per,
            t_cs * 1e6 / per,
            acc.val().amax()
        );
    }

    fn run<const B: usize>(v: &[f64]) {
        let (ctx, zh, zl) = ctxfile::load::<B>(v);
        let delta = delta_of(&zh, &zl);
        let prep = HPrep::of(horizon_lus(&ctx, &ctx.fld(&zh, &zl, ctx.off_ah()), delta, false, Rate::ZERO).unwrap());
        println!("M = {}, L = {}, single thread; seconds for all columns of a block (from a sample)", 8 * B, ctx.len());
        prim::<Du, B>(&ctx, "Du");
        prim::<Fu, B>(&ctx, "Fu");
        prim::<Fun<4>, B>(&ctx, "Fun<4>");
        prim::<Dtn<1>, B>(&ctx, "Dtn<1>");
        prim::<Dtn<4>, B>(&ctx, "Dtn<4>");
        prim::<Dtn<8>, B>(&ctx, "Dtn<8>");
        let all = ctx.shooting().jac_tasks();
        let nb = ctx.k() + 1;
        let names = ["Du", "Fu", "Fun<2>", "Fun<4>", "Fun<8>", "Dtn<1>", "Dtn<4>", "Dtn<8>"];
        let mut tot = [0.0; 8];
        for b in 0..nb {
            let ncol = all.iter().filter(|t| t.0 == b).count() as f64;
            // 16 consecutive lanes of the second input field (each evaluation group within one field)
            let sample: Vec<(usize, Seed)> = all.iter().filter(|t| t.0 == b && matches!(t.1, Seed::Field(1, j) if j < 16)).cloned().collect();
            let ts = [
                time_cols::<Du, B>(&ctx, &zh, &zl, &prep, &sample[..4]),
                time_cols::<Fu, B>(&ctx, &zh, &zl, &prep, &sample[..8]),
                time_cols::<Fun<2>, B>(&ctx, &zh, &zl, &prep, &sample[..8]),
                time_cols::<Fun<4>, B>(&ctx, &zh, &zl, &prep, &sample[..8]),
                time_cols::<Fun<8>, B>(&ctx, &zh, &zl, &prep, &sample),
                time_cols::<Dtn<1>, B>(&ctx, &zh, &zl, &prep, &sample[..4]),
                time_cols::<Dtn<4>, B>(&ctx, &zh, &zl, &prep, &sample[..8]),
                time_cols::<Dtn<8>, B>(&ctx, &zh, &zl, &prep, &sample),
            ];
            let steps = if b > 0 && b < ctx.k() { ctx.segs[b - 1].len() - 1 } else { 0 };
            let mut line = format!("  block {b:2} ({ncol} columns, {steps:2} steps):");
            for i in 0..8 {
                tot[i] += ts[i] * ncol;
                line += &format!(" {} {:6.3}", names[i], ts[i] * ncol);
            }
            println!("{line}");
        }
        let mut line = String::from("  total (one thread):");
        for i in 0..8 {
            line += &format!(" {} {:.2} s ({:.1}x)", names[i], tot[i], tot[0] / tot[i]);
        }
        println!("{line}");
    }

    /// cargo test --release --lib bench_jac -- --ignored --nocapture   (env FILE from hp/dump_ctx.py)
    #[test]
    #[ignore]
    fn bench_jac() {
        let v = ctxfile::read(&std::env::var("FILE").expect("FILE"));
        match ctxfile::m_of(&v) / 8 {
            6 => run::<6>(&v),
            8 => run::<8>(&v),
            10 => run::<10>(&v),
            b => panic!("B = {b} not built into the bench"),
        }
    }
}
