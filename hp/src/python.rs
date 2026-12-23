//! Python bindings: `Solver(M, n, dmat, phase, nodes, segs, kt, kc, ks, threads)`.
//! Double-double arrays are passed as (hi, lo) pairs of float64 numpy arrays.
use crate::dd::DD;
use crate::dv::DV;
use crate::field::{DMat, Fl, State};
use crate::linalg::{DDLu, ODMixedLu, QDLu, StaircaseLu as BlockLu};
use crate::qd::QD;
use multidouble::native::Oun;
use multidouble::od::OD;
use multidouble::precision::{Double, Octo, Precision, Quad, TransposeSolve};
use multidouble::simd::Native;
use multishoot::MixedLu as Lu;
use multisolver::anm::{series_given, series_with};
use multisolver::gcr::{Coef, GcrInfo, GcrOpts, Refined};
use multisolver::circle::{circle as wind_circle, CircleOpts};
use multisolver::lm::{levenberg_marquardt, LmOpts};
use multisolver::ladder::{newton_ladder_with, LadderHooks, LadderStep, Prec, Solve as LSolve, Stage};
use multisolver::newton::{newton_with_source, Damping, Factored, FactorsIn, Hooks, NewtonOpts, Source, Step, StepEvent, Stop};
use multisolver::predict::{self, tangent_with};
use multisolver::subspace::{weak_subspace as sub_weak, Deflated, Factors};
use multisolver::{Jvp, Problem, ResidualJet};
use std::cell::{Cell, RefCell};
use std::rc::Rc;
use crate::model::{self, Ctx};
use crate::model_c;
use crate::v8::V8;
use numpy::ndarray::Array2;
use numpy::{IntoPyArray, PyArray1, PyArray2, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::sync::Arc;

type V = (Vec<f64>, Vec<f64>);

/// How the f64 Jacobian is evaluated: `tangents` columns per evaluation (1: `Fu` lanes, N > 1: `Fun<N>`), and with
/// dd_base the base trajectory in double-double (`Dtn<N>` lanes: N f64 tangents on a double-double value).
#[derive(Clone, Copy)]
struct F64Jac {
    tangents: usize,
    dd_base: bool,
    /// Ctx::f64_dd for this Jacobian (model::HDD_* flags; 0 none)
    hdd: u8,
}

trait Api: Send + Sync {
    fn len(&self) -> usize;
    fn m(&self) -> usize;
    fn residual(&self, zh: &[f64], zl: &[f64]) -> Result<V, String>;
    fn jacobian(&self, zh: &[f64], zl: &[f64]) -> Result<(Vec<f64>, Vec<f64>, usize), String>;
    /// the doubled complex system (model_c): its state length 8M(K+1) + 2
    fn complex_len(&self) -> usize;
    /// model_c::lift_state: the doubled state of a real one
    fn lift_state_c(&self, zh: &[f64], zl: &[f64]) -> V;
    /// model_c::residual_c at the imaginary part n_im of the dimension; mutate: model_c::CX_MUT_* for this call
    fn residual_c(&self, n_im: DD, zh: &[f64], zl: &[f64], mutate: u8) -> Result<V, String>;
    /// model_c::jacobian_c: (hi, lo, ld), column-major
    fn jacobian_c(&self, n_im: DD, zh: &[f64], zl: &[f64], mutate: u8) -> Result<(Vec<f64>, Vec<f64>, usize), String>;
    /// model_c::residual_jet_c: the doubled residual's coefficients 0..nout-1 along the jet in D, in the real direction
    /// (n_dir 0) or the imaginary one (1); the jet lanes are those of residual_jet
    #[allow(clippy::type_complexity)]
    fn residual_jet_c(&self, n_im: DD, n_dir: u8, zs: &[(&[f64], &[f64])], nout: usize, mutate: u8) -> Result<Vec<V>, String>;
    /// model_c::newton_c: (dz hi, dz lo, F hi, F lo)
    #[allow(clippy::type_complexity)]
    fn newton_c(&self, n_im: DD, zh: &[f64], zl: &[f64], mutate: u8) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>), String>;
    /// model_c::jacobian_block_c: the doubled f64 Jacobian built and factored in block storage; mutate: model::MUT_* or
    /// model_c::BMUT_* (controls); jac_mutate: Ctx::mutate for this call
    fn jacobian_block_c(&mut self, n_im: DD, zh: &[f64], zl: &[f64], how: F64Jac, mutate: u8, jac_mutate: u8, fault: f64) -> Result<BlockLu, String>;
    /// model_c::staircase_blocks_c: the blocks `jacobian_block_c` factors, formed once
    fn staircase_blocks_c(&mut self, n_im: DD, zh: &[f64], zl: &[f64], how: F64Jac) -> Result<Vec<Vec<f64>>, String>;
    /// model_c::stair_map_c: per block, the system row of each buffer row and the unknown of each column (-1: none)
    #[allow(clippy::type_complexity)]
    fn stair_map_c(&self, n_im: DD) -> Result<Vec<(Vec<i64>, Vec<i64>)>, String>;
    /// model_c::staircase_block_dd: block b of the same matrix in double-double, (hi, lo)
    fn staircase_block_dd(&self, n_im: DD, zh: &[f64], zl: &[f64], b: usize) -> Result<(Vec<f64>, Vec<f64>), String>;
    /// model_c::matvec_blocks_dd: K z in double-double from the hi and lo planes of the blocks
    fn matvec_blocks_dd(&self, n_im: DD, bh: &[Vec<f64>], bl: &[Vec<f64>], zh: &[f64], zl: &[f64]) -> Result<(Vec<f64>, Vec<f64>), String>;
    /// model_c::factor_blocks_dd: the double-double staircase LU of the dd blocks
    fn factor_blocks_dd(&self, n_im: DD, bh: &[Vec<f64>], bl: &[Vec<f64>], control: u8) -> Result<BlockLu, String>;
    /// model_c::equilibrate_blocks_c: power-of-two (row scales, column scales) of the blocks
    fn equilibrate_blocks_c(&self, n_im: DD, blocks: &[Vec<f64>], iters: usize) -> Result<(Vec<f64>, Vec<f64>), String>;
    /// model_c::matvec_blocks_c: K z in double-double from the blocks
    fn matvec_blocks_c(&self, n_im: DD, blocks: &[Vec<f64>], zh: &[f64], zl: &[f64]) -> Result<(Vec<f64>, Vec<f64>), String>;
    /// model_c::factor_blocks_c: the staircase LU of the blocks times the scales
    fn factor_blocks_c(&self, n_im: DD, blocks: &[Vec<f64>], rs: &[f64], cs: &[f64]) -> Result<BlockLu, String>;
    /// f64 Jacobian, column-major: (J, ld); `F64Jac` the lanes; mutate: Ctx::mutate for this call (0 = none)
    fn jacobian_f64(&mut self, zh: &[f64], zl: &[f64], mutate: u8, how: F64Jac) -> Result<(Vec<f64>, usize), String>;
    fn plan(&self, zh: &[f64], zl: &[f64], tol: f64, hmax: f64) -> Vec<Vec<f64>>;
    /// the Taylor order of least estimated cost and its plan (plan_auto::plan_auto); does not change the context
    #[allow(clippy::too_many_arguments)]
    fn plan_auto(&self, zh: &[f64], zl: &[f64], tol: f64, hmax: f64, w: usize, orders: Option<&[usize]>, kmax: usize, refine: bool, mutate: u8) -> Result<crate::plan_auto::Choice, String>;
    fn kt(&self) -> usize;
    fn set_kt(&mut self, kt: usize);
    fn set_segs(&mut self, segs: Vec<Vec<f64>>) -> Result<(), String>;
    fn segs(&self) -> Vec<Vec<f64>>;
    fn integrate(&self, zh: &[f64], zl: &[f64], sh: &[f64], sl: &[f64], xs: &[f64]) -> V;
    /// series coefficients (orders, 4, M); scaled: in the scaled variable of model::series_scale (c_k sigma^k), else
    /// in x (u) as before the scaling (exact: multiplied by 1/sigma k times; it may overflow where the scaled ones do not)
    fn series(&self, zh: &[f64], zl: &[f64], which: u8, scaled: bool) -> Result<V, String>;
    /// sigma of the centre (which = 0) or horizon (1) series
    fn series_scale(&self, which: u8) -> f64;
    /// Mode matrix M(lam): the Jacobian of the residual for perturbations ~ exp(lam tau) (every tau-derivative of a
    /// perturbation gains + lam), Delta held fixed: the leading (L-1) x (L-1) block (no Delta column, no phase row).
    /// Column-major with leading dimension ld_for(L-1): (hi, lo, ld).
    fn mode_matrix(&mut self, zh: &[f64], zl: &[f64], lam: DD) -> Result<(Vec<f64>, Vec<f64>, usize), String>;
    /// The mode matrix at a real rate from real tangents (model::mode_matrix_real_dd): mode_matrix's real part bit for
    /// bit, in half its memory, (hi, lo, ld)
    fn mode_matrix_real(&mut self, zh: &[f64], zl: &[f64], lam: DD) -> Result<(Vec<f64>, Vec<f64>, usize), String>;
    /// The mode matrix at a real rate in block storage (model::mode_staircase), L unknowns with the globals held
    fn mode_staircase(&mut self, zh: &[f64], zl: &[f64], lam: DD) -> Result<BlockLu, String>;
    /// M(lam) v without the matrix (model::mode_jvp): the L - 1 rows, (hi, lo)
    fn mode_jvp(&mut self, zh: &[f64], zl: &[f64], vh: &[f64], vl: &[f64], lam: DD) -> Result<(Vec<f64>, Vec<f64>), String>;
    /// The f64 Jacobian built and factored in block storage (model::jacobian_block); mutate: model::MUT_* (controls);
    /// jac_mutate: Ctx::mutate for this call (0 = none; 1, no tau derivative, is used to time the tau derivative)
    fn jacobian_block(&mut self, zh: &[f64], zl: &[f64], how: F64Jac, mutate: u8, jac_mutate: u8) -> Result<BlockLu, String>;
    /// J v in double-double and the residual (model::jvp): (Jv hi, Jv lo, F hi, F lo); cut: the series stop at
    /// double-double resolution (model::HDD_DU_CUT)
    #[allow(clippy::type_complexity)]
    fn jvp(&mut self, zh: &[f64], zl: &[f64], vh: &[f64], vl: &[f64], mutate: u8, cut: bool) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>), String>;
    /// Ctx::horizon_alpha (model::HALPHA_*)
    fn set_horizon_alpha(&mut self, mode: u8);
    /// Ctx::exact_recip (model::RECIP_*) and Ctx::recip_planted
    fn set_exact_recip(&mut self, mode: u8, planted: usize);
    /// the horizon series' 1/k under the context (model::recip_value), eight parts
    fn recip_value(&self, k: usize) -> [f64; 8];
    /// model::residual_in at `Quad` at the four-part state z, F in four parts; mutate: Ctx::mutate for this call
    fn residual_q(&mut self, z: [&[f64]; 4], mutate: u8) -> Result<Q4, String>;
    /// model::jacobian_in at `Quad`: (four parts, ld)
    fn jacobian_q(&mut self, z: [&[f64]; 4], mutate: u8) -> Result<(Q4, usize), String>;
    /// model::newton_in at `Quad`
    fn newton_q(&mut self, z: [&[f64]; 4], mutate: u8) -> Result<Step<Quad>, String>;
    /// model::residual_jet: the residual's coefficients 0..nout-1 on the jet state zs with the dimension n + h as the
    /// jet variable; the jet lanes are instantiated at every M of make_ctx's list and for N = 8, 16, 32 coefficients
    fn residual_jet(&mut self, zs: &[(&[f64], &[f64])], nout: usize, mutate: u8) -> Result<Vec<(Vec<f64>, Vec<f64>)>, String>;
    /// model::residual_jet_in at `Quad`: residual_jet in quad-double, each z_k and each output coefficient in four parts; the
    /// quad-double jet lanes are instantiated for M = 32 and 48 and N = 8, 24, 32 coefficients only
    fn residual_jet_q(&mut self, zs: &[[&[f64]; 4]], nout: usize, mutate: u8) -> Result<Vec<Q4>, String>;
    /// model::residual_in at `Octo` at the eight-part state z, F in eight parts; mutate: Ctx::mutate for this call
    fn residual_o(&mut self, z: [&[f64]; 8], mutate: u8) -> Result<O8, String>;
    /// model::jacobian_in at `Octo`: (eight parts, ld)
    fn jacobian_o(&mut self, z: [&[f64]; 8], mutate: u8, tangents: usize) -> Result<(O8, usize), String>;
    /// model::newton_in at `Octo`
    fn newton_o(&mut self, z: [&[f64]; 8], mutate: u8, tangents: usize) -> Result<Step<Octo>, String>;
    /// model::mode_matrix_c_in at `Octo` (`Oun<2>` lanes) at the rate re + i im: (Re's eight parts, Im's, ld)
    fn mode_matrix_o(&mut self, z: [&[f64]; 8], re: DD, im: DD, mutate: u8) -> Result<(O8, O8, usize), String>;
    /// model::mode_lu_o at the rate re + i im and its solves of the right-hand sides bs, each of 2(L-1) values (the
    /// real parts, then the imaginary ones): (the solutions, (min |u_kk|, max |u_kk|))
    #[allow(clippy::type_complexity)]
    fn mode_solve_o(&mut self, z: [&[f64]; 8], re: DD, im: DD, bs: Vec<Vec<OD>>, mutate: u8) -> Result<(Vec<Vec<OD>>, (f64, f64)), String>;
    /// model::residual_jet_in at `Octo`: residual_jet in octo-double, each z_k and each output coefficient in eight parts;
    /// lanes: the jet's coefficient count, 0 for the smallest of OJET_LANES that holds nout and zs
    fn residual_jet_o(&mut self, zs: &[[&[f64]; 8]], nout: usize, lanes: usize, mutate: u8) -> Result<Vec<O8>, String>;
    /// the octo-double series one order at a time (multishoot's JetSession over hp's equations at `Octo`): from z_0,
    /// each order k = 1..n's right-hand side -F_k (eight parts) handed to solve(k, b), which returns z_k; z_1..z_n.
    /// split: Ctx::series_split for the call. tangent_from: the session's JetSession::tangent_from, the orders from it
    /// on moved by their tangents
    #[allow(clippy::too_many_arguments)]
    fn series_o(
        &mut self,
        z0: [&[f64]; 8],
        n: usize,
        solve: &mut (dyn FnMut(usize, O8) -> Result<O8, String> + Send),
        mutate: u8,
        split: u8,
        tangent_from: Option<usize>,
    ) -> Result<Vec<O8>, String>;
    /// jac_sub::jacobian_sub_in in the precision of z's part count (2 Double, 4 Quad, 8 Octo): J[rows, cols] as z's
    /// number of row-major part arrays; mutate: Ctx::mutate for this call
    fn jacobian_sub(&mut self, z: &[&[f64]], rows: &[usize], cols: &[usize], mutate: u8) -> Result<Vec<Vec<f64>>, String>;
    /// jac_sub::residual_sub_in in the precision of z's part count (2 Double, 4 Quad, 8 Octo): F[rows] as z's number
    /// of part arrays; mutate: Ctx::mutate for this call
    fn residual_sub(&mut self, z: &[&[f64]], rows: &[usize], mutate: u8) -> Result<Vec<Vec<f64>>, String>;
    /// form S (form_s.rs): the folded even-sector d/dtheta of B's slaving, row-major (M, M) hi / lo
    fn set_dmat_even(&mut self, hi: &[f64], lo: &[f64]);
    /// the f64 remainders of the odd and (form S) even d/dtheta, row-major (M, M) (Ctx::dc, Ctx::dec)
    fn set_dmat_corr(&mut self, odd: &[f64], even: Option<&[f64]>);
    /// form S's horizon variable (Ctx::hmob): 0 u = 1 - x, a > 0 the Moebius t = (1 - z)/(1 + a z)
    fn set_horizon_mobius(&mut self, a: f64);
    /// form S's Moebius horizon series' sums (Ctx::hrelax): 0 term by term, 1 relaxed products
    fn set_horizon_relaxed(&mut self, mode: u8);
    /// form S's Jacobian columns of the horizon evaluated at once (Ctx::cif): 0 all, c at most c
    fn set_cols_in_flight(&mut self, c: usize);
    /// the tilted chart of one segment (Ctx::tilt, model::Tilt): None clears it; Some((xa, xb, h hi, h lo, hp hi,
    /// hp lo, mutate, gp)) with h and hp of length M on the half grid, [xa, xb] two consecutive nodes, and gp the
    /// grid's g'(s_j) on a mapped tau grid (None on the uniform one)
    #[allow(clippy::type_complexity)]
    fn set_tilt(&mut self, t: Option<(f64, f64, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, u8, Option<Vec<f64>>)>) -> Result<(), String>;
    /// omega's 2 pi (Ctx::two_pi): 0 DD::TWO_PI, 1 the lane's rounding of 2 pi
    fn set_two_pi(&mut self, mode: u8);
    /// form S's frozen horizon block (Ctx::freeze_m): 0 p's rows projected, 1 p's and m's
    fn set_freeze_m(&mut self, mode: u8);
    /// form S's state carried from the last node through xs by Taylor steps, recorded at rec (form_s::path_s_in)
    fn path_s(&mut self, z: &[&[f64]], xs: &[f64], rec: &[usize]) -> Result<Vec<Vec<f64>>, String>;
    /// form S's J[rows, cols] (form_s::jacobian_sub_s_in), in z's precision
    fn jacobian_sub_s(&mut self, z: &[&[f64]], rows: &[usize], cols: &[usize], mutate: u8) -> Result<Vec<Vec<f64>>, String>;
    /// form S's length 3M(K + 1) + 1
    fn len_s(&self) -> usize;
    /// form S's residual in the precision of z's part count (2 Double, 4 Quad, 8 Octo), as that many part arrays
    fn residual_s(&mut self, z: &[&[f64]], mutate: u8) -> Result<Vec<Vec<f64>>, String>;
    /// form S's horizon series at the last node (form_s::horizon_s_in), in z's precision
    fn horizon_s(&mut self, z: &[&[f64]], mutate: u8) -> Result<Vec<Vec<f64>>, String>;
    /// form S's exact Jacobian in z's precision: its part arrays, column-major with leading dimension ld, and ld;
    /// tangents: the octo-double columns per evaluation (1 or 2)
    fn jacobian_s(&mut self, z: &[&[f64]], mutate: u8, tangents: usize) -> Result<(Vec<Vec<f64>>, usize), String>;
    /// form S's Newton step in z's precision: dz's parts, F's parts, the LU's pivot range, and the LU when z has eight
    /// parts (for olu_solve)
    #[allow(clippy::type_complexity)]
    fn newton_s(&mut self, z: &[&[f64]], mutate: u8, tangents: usize) -> Result<(Vec<Vec<f64>>, Vec<Vec<f64>>, (f64, f64), Option<ODMixedLu>), String>;
    /// form S's mode matrix at a real rate in z's precision (form_s::mode_matrix_s_in)
    fn mode_matrix_s(&mut self, z: &[&[f64]], lam: DD) -> Result<(Vec<Vec<f64>>, usize), String>;
    /// form S's (sign, ln|det M(lam)|, min and max pivot) in z's precision (form_s::mode_det_s)
    fn mode_det_s(&mut self, z: &[&[f64]], lam: DD, mutate: u8) -> Result<(f64, f64, f64, f64), String>;
}

/// f on the context as Ctx<4>, Ctx<6> or Ctx<8> (M = 32, 48 or 64), with Ctx::mutate set for the call: form S is
/// instantiated for these sizes (48 and 64 for #1098's M budget)
macro_rules! fs_sizes {
    ($me:expr, $mutate:expr, |$c:ident| $body:expr) => {{
        let me: &mut dyn std::any::Any = $me;
        if let Some($c) = me.downcast_mut::<Ctx<4>>() {
            if $c.tilt.is_some() {
                return Err("form S does not take the tilted chart: set_tilt(None) first".into());
            }
            $c.mutate = $mutate;
            let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| $body));
            $c.mutate = 0;
            r.unwrap_or_else(|p| std::panic::resume_unwind(p))
        } else if let Some($c) = me.downcast_mut::<Ctx<6>>() {
            if $c.tilt.is_some() {
                return Err("form S does not take the tilted chart: set_tilt(None) first".into());
            }
            $c.mutate = $mutate;
            let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| $body));
            $c.mutate = 0;
            r.unwrap_or_else(|p| std::panic::resume_unwind(p))
        } else if let Some($c) = me.downcast_mut::<Ctx<8>>() {
            if $c.tilt.is_some() {
                return Err("form S does not take the tilted chart: set_tilt(None) first".into());
            }
            $c.mutate = $mutate;
            let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| $body));
            $c.mutate = 0;
            r.unwrap_or_else(|p| std::panic::resume_unwind(p))
        } else {
            Err("form S is built for M = 32, 48 and 64 only".to_string())
        }
    }};
}

/// a residual's scalars as part arrays (two, four or eight)
fn dd_part_vecs(f: &[DD]) -> Vec<Vec<f64>> {
    vec![f.iter().map(|v| v.hi).collect(), f.iter().map(|v| v.lo).collect()]
}
fn qd_part_vecs(f: &[QD]) -> Vec<Vec<f64>> {
    (0..4).map(|q| f.iter().map(|x| x.x[q]).collect()).collect()
}
fn od_part_vecs(f: &[OD]) -> Vec<Vec<f64>> {
    (0..8).map(|q| f.iter().map(|x| x.x[q]).collect()).collect()
}

/// series_o's control of the series moved by its tangents (Ctx::mutate): multishoot's `Control::JetTangentKeep`, the
/// tangent update without the series hp's order-k functions keep
const JET_MUT_TANGENT_KEEP: u8 = 28;

/// `Api::series_o` on jets of N coefficients
fn series_o_in<const N: usize, const B: usize>(
    c: &Ctx<B>,
    z0: [&[f64]; 8],
    n: usize,
    solve: &mut (dyn FnMut(usize, O8) -> Result<O8, String> + Send),
    tangent_from: Option<usize>,
) -> Result<Vec<O8>, String> {
    let mut sh = c.shooting_in::<Octo>();
    if c.mutate == JET_MUT_TANGENT_KEEP {
        sh.set_control(multishoot::control::Control::JetTangentKeep);
    }
    let mut s = sh.jet_session::<Octo, N>();
    s.tangent_from(tangent_from);
    let mut z: O8 = z0.map(|p| p.to_vec());
    let mut out = Vec::with_capacity(n);
    for k in 1..=n {
        let zr: Vec<&[f64]> = z.iter().map(|p| &p[..]).collect();
        let f = s.next(&zr, true)?;
        let b: Vec<OD> = f.iter().map(|&x| -x).collect();
        z = solve(k, od_parts(&b))?;
        out.push(z.clone());
    }
    Ok(out)
}

/// a quad-double vector as its four parts' arrays
type Q4 = [Vec<f64>; 4];
/// an octo-double vector as its eight parts' arrays
type O8 = [Vec<f64>; 8];

/// f on the context as Ctx<4> (M = 32), with Ctx::mutate set for the call: the octo-double lanes are instantiated for
/// this size only (the release build's memory, notes/OCTO_DOUBLE.md)
/// the octo-double jet's coefficient counts (Solver.residual_jet_o): every fourth from 12, so that the series' order k
/// (nout k + 1, hp/anm_run.py coefficients_o) pays for at most three unused orders past the eighth
const OJET_LANES: [usize; 7] = [8, 12, 16, 20, 24, 28, 32];

macro_rules! od_sizes {
    ($me:expr, $mutate:expr, |$c:ident| $body:expr) => {{
        let me: &mut dyn std::any::Any = $me;
        if let Some($c) = me.downcast_mut::<Ctx<4>>() {
            $c.mutate = $mutate;
            // reset on a panic too (series_split's fast form asserts its exactness), then unwind as before
            let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| $body));
            $c.mutate = 0;
            r.unwrap_or_else(|p| std::panic::resume_unwind(p))
        } else {
            Err("the octo-double solver is built for M = 32 only".to_string())
        }
    }};
}

/// f on the context as Ctx<4> or Ctx<6> (M = 32 or 48), with Ctx::mutate set for the call: the octo-double mode
/// matrix (`Oun<2>` lanes) is instantiated for these sizes only, the other octo-double entry points for M = 32 only
/// (od_sizes)
macro_rules! od_mode_sizes {
    ($me:expr, $mutate:expr, |$c:ident| $body:expr) => {{
        let me: &mut dyn std::any::Any = $me;
        if let Some($c) = me.downcast_mut::<Ctx<4>>() {
            $c.mutate = $mutate;
            let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| $body));
            $c.mutate = 0;
            r.unwrap_or_else(|p| std::panic::resume_unwind(p))
        } else if let Some($c) = me.downcast_mut::<Ctx<6>>() {
            $c.mutate = $mutate;
            let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| $body));
            $c.mutate = 0;
            r.unwrap_or_else(|p| std::panic::resume_unwind(p))
        } else {
            Err("the octo-double mode matrix is built for M = 32 and 48 only".to_string())
        }
    }};
}

/// an octo-double vector's eight parts' arrays from a Vec<OD>
fn od_parts(v: &[OD]) -> O8 {
    std::array::from_fn(|q| v.iter().map(|x| x.x[q]).collect())
}

/// a residual in P rounded to double-double, (hi, lo): F is small, so the rounding is relative to F
fn f_dd<P: Precision<multidouble::simd::Native>>(f: &[P::Scalar]) -> V {
    f.iter().map(|&v| P::to_dd(v)).map(|d| (d.hi, d.lo)).unzip()
}

/// f on the context as Ctx<4> or Ctx<6> (M = 32 or 48), with Ctx::mutate set for the call: the quad-double lanes are
/// instantiated for these sizes only (the release build's memory)
macro_rules! qd_sizes {
    ($me:expr, $mutate:expr, |$c:ident| $body:expr) => {{
        let me: &mut dyn std::any::Any = $me;
        if let Some($c) = me.downcast_mut::<Ctx<4>>() {
            $c.mutate = $mutate;
            let r = $body;
            $c.mutate = 0;
            r
        } else if let Some($c) = me.downcast_mut::<Ctx<6>>() {
            $c.mutate = $mutate;
            let r = $body;
            $c.mutate = 0;
            r
        } else {
            Err("the quad-double solver is built for M = 32 and 48 only".to_string())
        }
    }};
}

fn state_of<const B: usize>(sh: &[f64], sl: &[f64]) -> State<DV, B> {
    let m = 8 * B;
    [0, 1, 2, 3].map(|q| Fl::<DV, B>::load(&sh[q * m..(q + 1) * m], &sl[q * m..(q + 1) * m]))
}

fn store_state<const B: usize>(s: &State<DV, B>) -> V {
    let m = 8 * B;
    let mut h = vec![0.0; 4 * m];
    let mut l = vec![0.0; 4 * m];
    for q in 0..4 {
        s[q].store(&mut h[q * m..(q + 1) * m], &mut l[q * m..(q + 1) * m]);
    }
    (h, l)
}

impl<const B: usize> Api for Ctx<B> {
    fn len(&self) -> usize {
        Ctx::<B>::len(self)
    }
    fn m(&self) -> usize {
        8 * B
    }
    fn residual(&self, zh: &[f64], zl: &[f64]) -> Result<V, String> {
        model::residual(self, zh, zl, true)
    }
    fn jacobian(&self, zh: &[f64], zl: &[f64]) -> Result<(Vec<f64>, Vec<f64>, usize), String> {
        model::jacobian(self, zh, zl, true)
    }
    fn complex_len(&self) -> usize {
        model_c::LayoutC::of(self).len()
    }
    fn lift_state_c(&self, zh: &[f64], zl: &[f64]) -> V {
        model_c::lift_state(self, zh, zl)
    }
    fn residual_c(&self, n_im: DD, zh: &[f64], zl: &[f64], mutate: u8) -> Result<V, String> {
        model_c::residual_c(self, n_im, zh, zl, true, mutate)
    }
    fn jacobian_c(&self, n_im: DD, zh: &[f64], zl: &[f64], mutate: u8) -> Result<(Vec<f64>, Vec<f64>, usize), String> {
        model_c::jacobian_c(self, n_im, zh, zl, true, mutate)
    }
    fn newton_c(&self, n_im: DD, zh: &[f64], zl: &[f64], mutate: u8) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>), String> {
        model_c::newton_c(self, n_im, zh, zl, true, mutate)
    }
    fn residual_jet_c(&self, n_im: DD, n_dir: u8, zs: &[(&[f64], &[f64])], nout: usize, mutate: u8) -> Result<Vec<V>, String> {
        match nout {
            0 => Err("nout must be at least 1".into()),
            1..=8 => model_c::residual_jet_c::<8, B>(self, n_im, n_dir, zs, true, nout, mutate),
            9..=16 => model_c::residual_jet_c::<16, B>(self, n_im, n_dir, zs, true, nout, mutate),
            17..=32 => model_c::residual_jet_c::<32, B>(self, n_im, n_dir, zs, true, nout, mutate),
            _ => Err(format!("nout must be at most 32, not {nout}")),
        }
    }
    fn jacobian_f64(&mut self, zh: &[f64], zl: &[f64], mutate: u8, how: F64Jac) -> Result<(Vec<f64>, usize), String> {
        self.mutate = mutate;
        self.f64_dd = how.hdd;
        let r = match (how.dd_base, how.tangents) {
            (false, 1) => model::jacobian_f64(self, zh, zl, true),
            (false, 2) => model::jacobian_fun::<2, B>(self, zh, zl, true),
            (false, 4) => model::jacobian_fun::<4, B>(self, zh, zl, true),
            (false, 8) => model::jacobian_fun::<8, B>(self, zh, zl, true),
            (true, 1) => model::jacobian_dtn::<1, B>(self, zh, zl, true),
            (true, 2) => model::jacobian_dtn::<2, B>(self, zh, zl, true),
            (true, 4) => model::jacobian_dtn::<4, B>(self, zh, zl, true),
            (true, 8) => model::jacobian_dtn::<8, B>(self, zh, zl, true),
            (_, t) => Err(format!("tangents must be 1, 2, 4 or 8, not {t}")),
        };
        self.mutate = 0;
        self.f64_dd = 0;
        r
    }
    fn plan(&self, zh: &[f64], zl: &[f64], tol: f64, hmax: f64) -> Vec<Vec<f64>> {
        use rayon::prelude::*;
        let delta = DD { hi: zh[zh.len() - 1], lo: zl[zl.len() - 1] };
        let omega = DV::splat(DD::TWO_PI / delta);
        let m = 8 * B;
        (1..self.k())
            .into_par_iter()
            .map(|b| {
                let (from, to) = if self.seg_inward(b) { (b, b - 1) } else { (b - 1, b) };
                let o = self.off_node(from);
                let s = state_of::<B>(&zh[o..o + 4 * m], &zl[o..o + 4 * m]);
                model::plan_path(self, &s, self.nodes[from], self.nodes[to], omega, tol, hmax)
            })
            .collect()
    }
    fn plan_auto(&self, zh: &[f64], zl: &[f64], tol: f64, hmax: f64, w: usize, orders: Option<&[usize]>, kmax: usize, refine: bool, mutate: u8) -> Result<crate::plan_auto::Choice, String> {
        crate::plan_auto::plan_auto(self, zh, zl, tol, hmax, w, orders, kmax, refine, mutate)
    }
    fn kt(&self) -> usize {
        self.kt
    }
    fn set_kt(&mut self, kt: usize) {
        self.kt = kt;
    }
    fn set_segs(&mut self, segs: Vec<Vec<f64>>) -> Result<(), String> {
        if segs.len() + 1 != self.k() {
            return Err(format!("need {} segments, got {}", self.k() - 1, segs.len()));
        }
        for (b, s) in segs.iter().enumerate() {
            let (from, to) = if self.seg_inward(b + 1) { (b + 1, b) } else { (b, b + 1) };
            if s.len() < 2 || s[0] != self.nodes[from] || *s.last().unwrap() != self.nodes[to] {
                return Err(format!("segment {} must run from node {} to node {}", b + 1, self.nodes[from], self.nodes[to]));
            }
        }
        self.segs = segs;
        Ok(())
    }
    fn segs(&self) -> Vec<Vec<f64>> {
        self.segs.clone()
    }
    fn integrate(&self, zh: &[f64], zl: &[f64], sh: &[f64], sl: &[f64], xs: &[f64]) -> V {
        let delta = DD { hi: zh[zh.len() - 1], lo: zl[zl.len() - 1] };
        let omega = DV::splat(DD::TWO_PI / delta);
        let s = state_of::<B>(sh, sl);
        let mut w = model::work::<DV, B>(self.kt);
        store_state(&model::taylor_path(self, &s, xs, omega, &mut w))
    }
    /// which = 0: centre series coefficients (kc+1, 4, M); 1: horizon series (ks+1, 4, M)
    fn series_scale(&self, which: u8) -> f64 {
        if which == 0 {
            model::series_scale(self.nodes[0])
        } else {
            model::series_scale(self.u0().hi)
        }
    }
    fn series(&self, zh: &[f64], zl: &[f64], which: u8, scaled: bool) -> Result<V, String> {
        let delta = DD { hi: zh[zh.len() - 1], lo: zl[zl.len() - 1] };
        let omega = DV::splat(DD::TWO_PI / delta);
        let s = if which == 0 {
            model::centre_series(self, &self.fld(zh, zl, 0), &self.fld(zh, zl, 8 * B), omega, &multishoot::Rate::ZERO)
        } else {
            let prep = model::HPrep::of(model::horizon_lus(self, &self.fld(zh, zl, self.off_ah()), delta, true, multishoot::Rate::ZERO)?);
            model::horizon_series(self, &self.fld(zh, zl, self.off_mh()), &self.fld(zh, zl, self.off_ah()), omega, &prep)
        };
        let m = 8 * B;
        let nk = s[0].len();
        let isig = 1.0 / self.series_scale(which);
        let mut h = vec![0.0; nk * 4 * m];
        let mut l = vec![0.0; nk * 4 * m];
        for k in 0..nk {
            for q in 0..4 {
                let o = (k * 4 + q) * m;
                let mut v = s[q][k].val();
                if !scaled {
                    for _ in 0..k {
                        v = v.mul_pwr2(isig);
                    }
                }
                v.store(&mut h[o..o + m], &mut l[o..o + m]);
            }
        }
        Ok((h, l))
    }
    fn mode_matrix(&mut self, zh: &[f64], zl: &[f64], lam: DD) -> Result<(Vec<f64>, Vec<f64>, usize), String> {
        model::mode_matrix(self, zh, zl, lam, true)
    }
    fn mode_jvp(&mut self, zh: &[f64], zl: &[f64], vh: &[f64], vl: &[f64], lam: DD) -> Result<(Vec<f64>, Vec<f64>), String> {
        model::mode_jvp(self, zh, zl, vh, vl, lam, true)
    }
    fn mode_matrix_real(&mut self, zh: &[f64], zl: &[f64], lam: DD) -> Result<(Vec<f64>, Vec<f64>, usize), String> {
        model::mode_matrix_real_dd(self, zh, zl, lam, true)
    }
    fn mode_staircase(&mut self, zh: &[f64], zl: &[f64], lam: DD) -> Result<BlockLu, String> {
        model::mode_staircase(self, zh, zl, lam, true)
    }
    fn jacobian_block_c(&mut self, n_im: DD, zh: &[f64], zl: &[f64], how: F64Jac, mutate: u8, jac_mutate: u8, fault: f64) -> Result<BlockLu, String> {
        if how.hdd != 0 {
            return Err("block storage: horizon_dd is not supported".into());
        }
        self.mutate = jac_mutate;
        let r = match (how.dd_base, how.tangents) {
            (false, 1) => model_c::jacobian_block_c::<crate::lane::Fu, B>(self, n_im, zh, zl, true, mutate, fault),
            (false, 4) => model_c::jacobian_block_c::<crate::lane::Fun<4>, B>(self, n_im, zh, zl, true, mutate, fault),
            (true, 4) => model_c::jacobian_block_c::<crate::lane::Dtn<4>, B>(self, n_im, zh, zl, true, mutate, fault),
            (d, t) => Err(format!("block storage: tangents {t}{} not built (f64x1, f64x4, dd4 are)", if d { " with dd_base" } else { "" })),
        };
        self.mutate = 0;
        r
    }
    fn staircase_blocks_c(&mut self, n_im: DD, zh: &[f64], zl: &[f64], how: F64Jac) -> Result<Vec<Vec<f64>>, String> {
        if how.hdd != 0 {
            return Err("block storage: horizon_dd is not supported".into());
        }
        match (how.dd_base, how.tangents) {
            (false, 1) => model_c::staircase_blocks_c::<crate::lane::Fu, B>(self, n_im, zh, zl, true),
            (false, 4) => model_c::staircase_blocks_c::<crate::lane::Fun<4>, B>(self, n_im, zh, zl, true),
            (true, 4) => model_c::staircase_blocks_c::<crate::lane::Dtn<4>, B>(self, n_im, zh, zl, true),
            (d, t) => Err(format!("block storage: tangents {t}{} not built (f64x1, f64x4, dd4 are)", if d { " with dd_base" } else { "" })),
        }
    }
    fn stair_map_c(&self, n_im: DD) -> Result<Vec<(Vec<i64>, Vec<i64>)>, String> {
        model_c::stair_map_c(self, n_im)
    }
    fn staircase_block_dd(&self, n_im: DD, zh: &[f64], zl: &[f64], b: usize) -> Result<(Vec<f64>, Vec<f64>), String> {
        model_c::staircase_block_dd(self, n_im, zh, zl, b, true)
    }
    fn matvec_blocks_dd(&self, n_im: DD, bh: &[Vec<f64>], bl: &[Vec<f64>], zh: &[f64], zl: &[f64]) -> Result<(Vec<f64>, Vec<f64>), String> {
        model_c::matvec_blocks_dd(self, n_im, bh, bl, zh, zl)
    }
    fn factor_blocks_dd(&self, n_im: DD, bh: &[Vec<f64>], bl: &[Vec<f64>], control: u8) -> Result<BlockLu, String> {
        model_c::factor_blocks_dd(self, n_im, bh, bl, control, true)
    }
    fn equilibrate_blocks_c(&self, n_im: DD, blocks: &[Vec<f64>], iters: usize) -> Result<(Vec<f64>, Vec<f64>), String> {
        model_c::equilibrate_blocks_c(self, n_im, blocks, iters)
    }
    fn factor_blocks_c(&self, n_im: DD, blocks: &[Vec<f64>], rs: &[f64], cs: &[f64]) -> Result<BlockLu, String> {
        model_c::factor_blocks_c(self, n_im, blocks, rs, cs, true)
    }
    fn matvec_blocks_c(&self, n_im: DD, blocks: &[Vec<f64>], zh: &[f64], zl: &[f64]) -> Result<(Vec<f64>, Vec<f64>), String> {
        model_c::matvec_blocks_c(self, n_im, blocks, zh, zl)
    }
    fn jacobian_block(&mut self, zh: &[f64], zl: &[f64], how: F64Jac, mutate: u8, jac_mutate: u8) -> Result<BlockLu, String> {
        if how.hdd != 0 {
            return Err("block storage: horizon_dd is not supported (the large-D runs use kfreeze, which block storage refuses)".into());
        }
        self.mutate = jac_mutate;
        let r = match (how.dd_base, how.tangents) {
            (false, 1) => model::jacobian_block::<crate::lane::Fu, B>(self, zh, zl, true, mutate),
            (false, 4) => model::jacobian_block::<crate::lane::Fun<4>, B>(self, zh, zl, true, mutate),
            (true, 4) => model::jacobian_block::<crate::lane::Dtn<4>, B>(self, zh, zl, true, mutate),
            (d, t) => Err(format!("block storage: tangents {t}{} not built (f64x1, f64x4, dd4 are)", if d { " with dd_base" } else { "" })),
        };
        self.mutate = 0;
        r
    }
    fn jvp(&mut self, zh: &[f64], zl: &[f64], vh: &[f64], vl: &[f64], mutate: u8, cut: bool) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>), String> {
        self.f64_dd = if cut { model::HDD_DU_CUT } else { 0 };
        let r = model::jvp(self, zh, zl, vh, vl, true, mutate);
        self.f64_dd = 0;
        r
    }
    fn set_horizon_alpha(&mut self, mode: u8) {
        self.horizon_alpha = mode;
    }
    fn set_exact_recip(&mut self, mode: u8, planted: usize) {
        self.exact_recip = mode;
        self.recip_planted = planted;
    }
    fn recip_value(&self, k: usize) -> [f64; 8] {
        model::recip_value(self, k)
    }
    fn residual_q(&mut self, z: [&[f64]; 4], mutate: u8) -> Result<Q4, String> {
        qd_sizes!(self, mutate, |c| model::residual_in::<Quad, _>(c, &z, true).map(|f| std::array::from_fn(|q| f.iter().map(|v| v.x[q]).collect())))
    }
    fn jacobian_q(&mut self, z: [&[f64]; 4], mutate: u8) -> Result<(Q4, usize), String> {
        qd_sizes!(self, mutate, |c| model::jacobian_in::<Quad, _>(c, &z, true).map(|(c, ld)| (c.try_into().expect("four parts"), ld)))
    }
    fn newton_q(&mut self, z: [&[f64]; 4], mutate: u8) -> Result<Step<Quad>, String> {
        qd_sizes!(self, mutate, |c| model::newton_in::<Quad, _>(c, &z, true))
    }
    fn residual_jet(&mut self, zs: &[(&[f64], &[f64])], nout: usize, mutate: u8) -> Result<Vec<(Vec<f64>, Vec<f64>)>, String> {
        self.mutate = mutate;
        let r = self.residual_jet_sized(zs, nout);
        self.mutate = 0;
        r
    }
    fn residual_jet_q(&mut self, zs: &[[&[f64]; 4]], nout: usize, mutate: u8) -> Result<Vec<Q4>, String> {
        let parts = |f: Vec<Vec<QD>>| -> Vec<Q4> { f.iter().map(|v| std::array::from_fn(|q| v.iter().map(|x| x.x[q]).collect())).collect() };
        let zs: Vec<Vec<&[f64]>> = zs.iter().map(|z| z.to_vec()).collect();
        qd_sizes!(self, mutate, |c| match nout {
            0 => Err("nout must be at least 1".to_string()),
            1..=8 => model::residual_jet_in::<Quad, 8, _>(c, &zs, true, nout).map(parts),
            9..=24 => model::residual_jet_in::<Quad, 24, _>(c, &zs, true, nout).map(parts),
            25..=32 => model::residual_jet_in::<Quad, 32, _>(c, &zs, true, nout).map(parts),
            _ => Err(format!("nout must be at most 32, not {nout}")),
        })
    }
    fn residual_o(&mut self, z: [&[f64]; 8], mutate: u8) -> Result<O8, String> {
        od_sizes!(self, mutate, |c| model::residual_in::<Octo, _>(c, &z, true).map(|f| od_parts(&f)))
    }
    fn jacobian_o(&mut self, z: [&[f64]; 8], mutate: u8, tangents: usize) -> Result<(O8, usize), String> {
        od_sizes!(self, mutate, |c| model::jacobian_o_tangents(c, &z, true, tangents).map(|(c, ld)| (c.try_into().expect("eight parts"), ld)))
    }
    fn newton_o(&mut self, z: [&[f64]; 8], mutate: u8, tangents: usize) -> Result<Step<Octo>, String> {
        od_sizes!(self, mutate, |c| model::newton_o_tangents(c, &z, true, tangents))
    }
    fn mode_matrix_o(&mut self, z: [&[f64]; 8], re: DD, im: DD, mutate: u8) -> Result<(O8, O8, usize), String> {
        let eight = |v: Vec<Vec<f64>>| -> O8 { v.try_into().expect("eight parts") };
        od_mode_sizes!(self, mutate, |c| model::mode_matrix_c_in::<Octo, Oun<2>, _>(c, &z, re, im, true).map(|(r, i, ld)| (eight(r), eight(i), ld)))
    }
    fn mode_solve_o(&mut self, z: [&[f64]; 8], re: DD, im: DD, bs: Vec<Vec<OD>>, mutate: u8) -> Result<(Vec<Vec<OD>>, (f64, f64)), String> {
        let n2 = 2 * (self.len() - 1);
        if let Some(b) = bs.iter().find(|b| b.len() != n2) {
            return Err(format!("mode_solve_o: a right-hand side of {} values for the order {n2}", b.len()));
        }
        od_mode_sizes!(self, mutate, |c| model::mode_lu_o(c, &z, re, im, true).map(|lu| {
            let xs = bs
                .iter()
                .map(|b| {
                    let mut x = b.clone();
                    lu.solve(&mut x);
                    x
                })
                .collect();
            (xs, lu.pivot_range())
        }))
    }
    fn residual_jet_o(&mut self, zs: &[[&[f64]; 8]], nout: usize, lanes: usize, mutate: u8) -> Result<Vec<O8>, String> {
        let parts = |f: Vec<Vec<OD>>| -> Vec<O8> { f.iter().map(|v| od_parts(v)).collect() };
        let zs: Vec<Vec<&[f64]>> = zs.iter().map(|z| z.to_vec()).collect();
        if nout == 0 {
            return Err("nout must be at least 1".to_string());
        }
        // a product's order k sums orders 0..k only, so the outputs do not depend on the lane count, bitwise; the
        // smallest count that holds them costs the least (prec_tests::ojet_lanes_bitwise)
        let need = nout.max(zs.len());
        let n = match lanes {
            0 => OJET_LANES.iter().copied().find(|&n| n >= need).unwrap_or(0),
            n if OJET_LANES.contains(&n) && n >= need => n,
            n => return Err(format!("lanes must be 0 or one of {OJET_LANES:?} holding {need} coefficients, not {n}")),
        };
        od_sizes!(self, mutate, |c| match n {
            8 => model::residual_jet_in::<Octo, 8, _>(c, &zs, true, nout).map(parts),
            12 => model::residual_jet_in::<Octo, 12, _>(c, &zs, true, nout).map(parts),
            16 => model::residual_jet_in::<Octo, 16, _>(c, &zs, true, nout).map(parts),
            20 => model::residual_jet_in::<Octo, 20, _>(c, &zs, true, nout).map(parts),
            24 => model::residual_jet_in::<Octo, 24, _>(c, &zs, true, nout).map(parts),
            28 => model::residual_jet_in::<Octo, 28, _>(c, &zs, true, nout).map(parts),
            32 => model::residual_jet_in::<Octo, 32, _>(c, &zs, true, nout).map(parts),
            _ => Err(format!("nout and the coefficient vectors must be at most 32, not {need}")),
        })
    }

    fn series_o(
        &mut self,
        z0: [&[f64]; 8],
        n: usize,
        solve: &mut (dyn FnMut(usize, O8) -> Result<O8, String> + Send),
        mutate: u8,
        split: u8,
        tangent_from: Option<usize>,
    ) -> Result<Vec<O8>, String> {
        // the session's jets hold the orders 0..=n
        let Some(lanes) = OJET_LANES.iter().copied().find(|&l| l > n) else {
            return Err(format!("n must be at most {}, not {n}", OJET_LANES[OJET_LANES.len() - 1] - 1));
        };
        od_sizes!(self, mutate, |c| {
            c.series_split = split;
            let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| match lanes {
                8 => series_o_in::<8, _>(c, z0, n, solve, tangent_from),
                12 => series_o_in::<12, _>(c, z0, n, solve, tangent_from),
                16 => series_o_in::<16, _>(c, z0, n, solve, tangent_from),
                20 => series_o_in::<20, _>(c, z0, n, solve, tangent_from),
                24 => series_o_in::<24, _>(c, z0, n, solve, tangent_from),
                28 => series_o_in::<28, _>(c, z0, n, solve, tangent_from),
                _ => series_o_in::<32, _>(c, z0, n, solve, tangent_from),
            }));
            // the form is the call's alone, a panic's included
            c.series_split = 0;
            r.unwrap_or_else(|p| std::panic::resume_unwind(p))
        })
    }

    fn jacobian_sub(&mut self, z: &[&[f64]], rows: &[usize], cols: &[usize], mutate: u8) -> Result<Vec<Vec<f64>>, String> {
        match z.len() {
            2 => {
                self.mutate = mutate;
                let r = crate::jac_sub::jacobian_sub_in::<Double, B>(self, z, rows, cols, true);
                self.mutate = 0;
                r
            }
            4 => qd_sizes!(self, mutate, |c| crate::jac_sub::jacobian_sub_in::<Quad, _>(c, z, rows, cols, true)),
            8 => od_sizes!(self, mutate, |c| crate::jac_sub::jacobian_sub_in::<Octo, _>(c, z, rows, cols, true)),
            n => Err(format!("jacobian_sub: z must be 2, 4 or 8 part arrays, not {n}")),
        }
    }

    fn residual_sub(&mut self, z: &[&[f64]], rows: &[usize], mutate: u8) -> Result<Vec<Vec<f64>>, String> {
        match z.len() {
            2 => {
                self.mutate = mutate;
                let r = crate::jac_sub::residual_sub_in::<Double, B>(self, z, rows, true);
                self.mutate = 0;
                r
            }
            4 => qd_sizes!(self, mutate, |c| crate::jac_sub::residual_sub_in::<Quad, _>(c, z, rows, true)),
            8 => od_sizes!(self, mutate, |c| crate::jac_sub::residual_sub_in::<Octo, _>(c, z, rows, true)),
            n => Err(format!("residual_sub: z must be 2, 4 or 8 part arrays, not {n}")),
        }
    }
    fn set_dmat_even(&mut self, hi: &[f64], lo: &[f64]) {
        self.de = Some(DMat::<B>::from_rows(hi, lo));
    }
    fn set_dmat_corr(&mut self, odd: &[f64], even: Option<&[f64]>) {
        let zero = vec![0.0; odd.len()];
        self.dc = Some(DMat::<B>::from_rows(odd, &zero));
        self.dec = even.map(|e| DMat::<B>::from_rows(e, &zero));
    }
    fn set_horizon_mobius(&mut self, a: f64) {
        self.hmob = a;
    }
    fn set_horizon_relaxed(&mut self, mode: u8) {
        self.hrelax = mode;
    }
    fn set_cols_in_flight(&mut self, c: usize) {
        self.cif = c;
    }
    fn set_tilt(&mut self, t: Option<(f64, f64, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, u8, Option<Vec<f64>>)>) -> Result<(), String> {
        let Some((xa, xb, hh, hl, qh, ql, mutate, gp)) = t else {
            self.tilt = None;
            return Ok(());
        };
        let m = Self::M;
        if hh.len() != m || hl.len() != m || qh.len() != m || ql.len() != m {
            return Err(format!("set_tilt: h and hp need {m} values (the half grid), hi and lo"));
        }
        let Some(b) = (1..self.nodes.len()).find(|&b| self.nodes[b - 1] == xa && self.nodes[b] == xb) else {
            return Err(format!("set_tilt: [{xa}, {xb}] is not a segment between two consecutive nodes"));
        };
        let inward = self.seg_inward(b);
        if mutate > model::TILT_MUT_MIXED || (mutate == model::TILT_MUT_MIXED && !inward) {
            return Err(format!("set_tilt: mutate must be 0, 1, or 2 on an inward segment, not {mutate}"));
        }
        if gp.as_ref().is_some_and(|g| g.len() != m) {
            return Err(format!("set_tilt: gp needs {m} values"));
        }
        // hp must be dh/dtheta, or the chart is no change of variables and only node x_b's mismatch would show it
        let h: Vec<f64> = hh.iter().zip(&hl).map(|(a, b)| a + b).collect();
        let hp: Vec<f64> = qh.iter().zip(&ql).map(|(a, b)| a + b).collect();
        let (err, size) = model::tilt_hp_mismatch(&h, &hp, gp.as_deref());
        if err > 1e-10 * size {
            return Err(format!("set_tilt: hp is not dh/dtheta on the grid (max difference {err:e}, max|hp| {size:e})"));
        }
        self.tilt = Some(model::Tilt { xa, xb, h: Fl::<DV, B>::load(&hh, &hl), hp: Fl::<DV, B>::load(&qh, &ql), mutate, inward });
        Ok(())
    }
    fn set_two_pi(&mut self, mode: u8) {
        self.two_pi = mode;
    }
    fn set_freeze_m(&mut self, mode: u8) {
        self.freeze_m = mode;
    }
    fn path_s(&mut self, z: &[&[f64]], xs: &[f64], rec: &[usize]) -> Result<Vec<Vec<f64>>, String> {
        use crate::form_s::path_s_in;
        fs_sizes!(self, 0, |c| match z.len() {
            2 => path_s_in::<Double, _>(c, z, xs, rec),
            4 => path_s_in::<Quad, _>(c, z, xs, rec),
            8 => path_s_in::<Octo, _>(c, z, xs, rec),
            n => Err(format!("path_s: z must be 2, 4 or 8 part arrays, not {n}")),
        })
    }
    fn jacobian_sub_s(&mut self, z: &[&[f64]], rows: &[usize], cols: &[usize], mutate: u8) -> Result<Vec<Vec<f64>>, String> {
        use crate::form_s::jacobian_sub_s_in;
        fs_sizes!(self, mutate, |c| match z.len() {
            2 => jacobian_sub_s_in::<Double, _>(c, z, rows, cols, true),
            4 => jacobian_sub_s_in::<Quad, _>(c, z, rows, cols, true),
            8 => jacobian_sub_s_in::<Octo, _>(c, z, rows, cols, true),
            n => Err(format!("jacobian_sub_s: z must be 2, 4 or 8 part arrays, not {n}")),
        })
    }
    fn len_s(&self) -> usize {
        Ctx::<B>::len_s(self)
    }
    fn residual_s(&mut self, z: &[&[f64]], mutate: u8) -> Result<Vec<Vec<f64>>, String> {
        use crate::form_s::residual_s_in;
        fs_sizes!(self, mutate, |c| match z.len() {
            2 => residual_s_in::<Double, _>(c, z, true).map(|f| dd_part_vecs(&f)),
            4 => residual_s_in::<Quad, _>(c, z, true).map(|f| qd_part_vecs(&f)),
            8 => residual_s_in::<Octo, _>(c, z, true).map(|f| od_part_vecs(&f)),
            n => Err(format!("residual_s: z must be 2, 4 or 8 part arrays, not {n}")),
        })
    }
    fn horizon_s(&mut self, z: &[&[f64]], mutate: u8) -> Result<Vec<Vec<f64>>, String> {
        use crate::form_s::horizon_s_in;
        fs_sizes!(self, mutate, |c| match z.len() {
            2 => horizon_s_in::<Double, _>(c, z),
            4 => horizon_s_in::<Quad, _>(c, z),
            8 => horizon_s_in::<Octo, _>(c, z),
            n => Err(format!("horizon_s: z must be 2, 4 or 8 part arrays, not {n}")),
        })
    }
    fn jacobian_s(&mut self, z: &[&[f64]], mutate: u8, tangents: usize) -> Result<(Vec<Vec<f64>>, usize), String> {
        use crate::form_s::{jacobian_s_d, jacobian_s_o, jacobian_s_q};
        fs_sizes!(self, mutate, |c| match z.len() {
            2 => jacobian_s_d::<_>(c, z, true, tangents),
            4 => jacobian_s_q::<_>(c, z, true, tangents),
            8 => jacobian_s_o::<_>(c, z, true, tangents),
            n => Err(format!("jacobian_s: z must be 2, 4 or 8 part arrays, not {n}")),
        })
    }
    fn newton_s(&mut self, z: &[&[f64]], mutate: u8, tangents: usize) -> Result<(Vec<Vec<f64>>, Vec<Vec<f64>>, (f64, f64), Option<ODMixedLu>), String> {
        use crate::form_s::{newton_s_n, newton_s_o};
        fs_sizes!(self, mutate, |c| match z.len() {
            2 => newton_s_n::<Double, _>(c, z, true, tangents).map(|st| (st.dz, dd_part_vecs(&st.f), st.lu.pivot_range(), None)),
            4 => newton_s_n::<Quad, _>(c, z, true, tangents).map(|st| (st.dz, qd_part_vecs(&st.f), st.lu.pivot_range(), None)),
            8 => newton_s_o::<_>(c, z, true, tangents).map(|st| (st.dz, od_part_vecs(&st.f), st.lu.pivot_range(), Some(st.lu))),
            n => Err(format!("newton_s: z must be 2, 4 or 8 part arrays, not {n}")),
        })
    }
    fn mode_matrix_s(&mut self, z: &[&[f64]], lam: DD) -> Result<(Vec<Vec<f64>>, usize), String> {
        use crate::form_s::mode_matrix_s_in;
        fs_sizes!(self, 0, |c| match z.len() {
            2 => mode_matrix_s_in::<Double, _>(c, z, lam, true),
            4 => mode_matrix_s_in::<Quad, _>(c, z, lam, true),
            8 => mode_matrix_s_in::<Octo, _>(c, z, lam, true),
            n => Err(format!("mode_matrix_s: z must be 2, 4 or 8 part arrays, not {n}")),
        })
    }
    fn mode_det_s(&mut self, z: &[&[f64]], lam: DD, mutate: u8) -> Result<(f64, f64, f64, f64), String> {
        fs_sizes!(self, mutate, |c| crate::form_s::mode_det_s(c, z, lam, true))
    }
}

impl<const B: usize> Ctx<B> {
    /// residual_jet at this context's size: generic in B, so the jet lanes exist at every M that make_ctx builds and a
    /// size added there needs nothing here (the low-D runs use M = 320, 384 and 512)
    fn residual_jet_sized(&self, zs: &[(&[f64], &[f64])], nout: usize) -> Result<Vec<(Vec<f64>, Vec<f64>)>, String> {
        match nout {
            0 => Err("nout must be at least 1".into()),
            1..=8 => model::residual_jet::<8, B>(self, zs, true, nout),
            9..=16 => model::residual_jet::<16, B>(self, zs, true, nout),
            17..=32 => model::residual_jet::<32, B>(self, zs, true, nout),
            _ => Err(format!("nout must be at most 32, not {nout}")),
        }
    }
}

/// The largest M for which the dense n x n paths (jacobian, jacobian_f64, newton, newton_mixed with block=False,
/// lm_steps, mode_matrix, mode_det, lu_factor) run: 128 unless the environment sets HP_DENSE_M_MAX (read once).
/// Above it the dense double-double Jacobian takes 1.3 GB or more (M = 160, 13 nodes: n = 8961), and by default only
/// newton_mixed in block storage is available.
fn dense_m_max() -> usize {
    static V: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *V.get_or_init(|| std::env::var("HP_DENSE_M_MAX").ok().and_then(|v| v.parse().ok()).unwrap_or(128))
}

fn slice<'a>(a: &'a PyReadonlyArray1<f64>, name: &str) -> PyResult<&'a [f64]> {
    a.as_slice().map_err(|_| PyValueError::new_err(format!("{name} must be contiguous")))
}

fn arr<'py>(py: Python<'py>, v: Vec<f64>) -> Bound<'py, PyArray1<f64>> {
    v.into_pyarray(py)
}

type A1<'py> = Bound<'py, PyArray1<f64>>;

/// four parts' arrays as slices, each of length n
fn parts4<'a>(z: [&'a PyReadonlyArray1<f64>; 4], n: usize) -> PyResult<[&'a [f64]; 4]> {
    let mut out: [&[f64]; 4] = [&[], &[], &[], &[]];
    for (q, a) in z.iter().enumerate() {
        out[q] = slice(a, "z")?;
        if out[q].len() != n {
            return Err(PyValueError::new_err(format!("each part must have length {n}")));
        }
    }
    Ok(out)
}

/// the eight parts of an octo-double vector, each of length n, from a sequence of eight arrays
fn parts8<'a>(z: &'a [PyReadonlyArray1<f64>], n: usize) -> PyResult<[&'a [f64]; 8]> {
    if z.len() != 8 {
        return Err(PyValueError::new_err(format!("an octo-double vector is eight part arrays, not {}", z.len())));
    }
    let mut out: [&[f64]; 8] = [&[]; 8];
    for (q, a) in z.iter().enumerate() {
        out[q] = slice(a, "z")?;
        if out[q].len() != n {
            return Err(PyValueError::new_err(format!("each part must have length {n}")));
        }
    }
    Ok(out)
}

/// an octo-double vector's eight parts as a tuple of arrays
type T8<'py> = (A1<'py>, A1<'py>, A1<'py>, A1<'py>, A1<'py>, A1<'py>, A1<'py>, A1<'py>);

fn arr8<'py>(py: Python<'py>, v: O8) -> T8<'py> {
    let [a, b, c, d, e, f, g, h] = v.map(|p| arr(py, p));
    (a, b, c, d, e, f, g, h)
}

fn arr4<'py>(py: Python<'py>, v: Q4) -> (A1<'py>, A1<'py>, A1<'py>, A1<'py>) {
    let [a, b, c, d] = v;
    (arr(py, a), arr(py, b), arr(py, c), arr(py, d))
}

/// hp's equations as multisolver's problem in double-double, through the API's residual, Jacobian and products J v
/// (Solver.jvp, its series cut at double-double resolution with `cut`), with the seconds its residuals and products
/// took and the products formed. The API sits in a cell that newton_loop's source borrows mutably for the f64
/// Jacobians, which set the context's flags for their call; the loop never evaluates two of them at once.
struct ApiDD<'a, 'b> {
    api: &'a RefCell<&'b mut (dyn Api + 'static)>,
    t_res: Cell<f64>,
    cut: bool,
    t_prod: Cell<f64>,
    products: Cell<usize>,
    /// model::JVP_MUT_* for the products (a control; 0 none)
    jvp_mutate: u8,
}

impl Problem<Double> for ApiDD<'_, '_> {
    fn len(&self) -> usize {
        self.api.borrow().len()
    }
    fn residual(&self, z: &[&[f64]], _par: bool) -> Result<Vec<DD>, String> {
        let t0 = std::time::Instant::now();
        let (fh, fl) = self.api.borrow().residual(z[0], z[1])?;
        self.t_res.set(self.t_res.get() + t0.elapsed().as_secs_f64());
        Ok(fh.iter().zip(&fl).map(|(&hi, &lo)| DD { hi, lo }).collect())
    }
    fn jacobian(&self, z: &[&[f64]], _par: bool) -> Result<(Vec<Vec<f64>>, usize), String> {
        let (jh, jl, ld) = self.api.borrow().jacobian(z[0], z[1])?;
        Ok((vec![jh, jl], ld))
    }
}

impl Jvp<Double> for ApiDD<'_, '_> {
    fn jvp(&self, z: &[&[f64]], v: &[&[f64]], _par: bool) -> Result<Vec<DD>, String> {
        let t0 = std::time::Instant::now();
        let (jh, jl, _, _) = self.api.borrow_mut().jvp(z[0], z[1], v[0], v[1], self.jvp_mutate, self.cut)?;
        self.t_prod.set(self.t_prod.get() + t0.elapsed().as_secs_f64());
        self.products.set(self.products.get() + 1);
        Ok(jh.iter().zip(&jl).map(|(&hi, &lo)| DD { hi, lo }).collect())
    }
}

/// The LU of a Newton step in newton_loop, solving -J^-1 r as newton and newton_mixed do (the same bits), with the
/// seconds of its Jacobian (block storage: the copy into the staircase blocks), its factorization and its solves
struct StepLu {
    lu: Lu,
    t_jac: f64,
    t_lu: f64,
    t_solve: Cell<f64>,
}

impl Factored<Double> for StepLu {
    fn solve_neg(&self, r: &[DD]) -> Vec<DD> {
        let t0 = std::time::Instant::now();
        let mut b: Vec<DD> = r.iter().map(|&v| -v).collect();
        self.lu.solve(&mut b);
        self.t_solve.set(self.t_solve.get() + t0.elapsed().as_secs_f64());
        b
    }
}

/// The factors of a step in newton_loop: its LU, or with the correction loop (jac "f64g", "f64hg") that LU refined by
/// multisolver's gcr on the exact products J v at the step's z, as driver.gmres_refine refines newton_mixed's step
enum StepF<'r, 'a, 'b> {
    Lu(Rc<StepLu>),
    Gcr(Refined<'r, Double, ApiDD<'a, 'b>, Rc<StepLu>>),
}

impl StepF<'_, '_, '_> {
    fn lu(&self) -> &Rc<StepLu> {
        match self {
            StepF::Lu(f) => f,
            StepF::Gcr(g) => &g.inner,
        }
    }
}

impl Factored<Double> for StepF<'_, '_, '_> {
    fn solve_neg(&self, r: &[DD]) -> Vec<DD> {
        match self {
            StepF::Lu(f) => f.solve_neg(r),
            StepF::Gcr(g) => g.solve_neg(r),
        }
    }
    fn try_solve_neg(&self, r: &[DD]) -> Result<Vec<DD>, String> {
        match self {
            StepF::Lu(f) => f.try_solve_neg(r),
            StepF::Gcr(g) => g.try_solve_neg(r),
        }
    }
}

/// newton_loop's mixed steps: newton_mixed's options, and whether a refused step is retried with the dd4 Jacobian
/// (f64 tangents on a double-double base) instead of the exact one
#[derive(Clone, Copy)]
struct MixedHow {
    how: F64Jac,
    lu_f64: bool,
    block: bool,
    block_mutate: u8,
    jac_mutate: u8,
    retry_dd4: bool,
}

/// newton_loop's factors: the exact LU (newton's), or with `mixed` the f64 Jacobian's (newton_mixed's), which are not
/// fresh, so that a step they leave without a decrease is taken again with the exact LU or the dd4 one. With `gcr`
/// the f64 Jacobian's LU is refined by the correction loop (StepF::Gcr); the retries are not. `exact` (set by the
/// observer) switches the remaining steps to the exact LU. The last factors formed are kept in `last`, and the report
/// of the correction loop of a step that was then retried in `refused`.
struct LoopSrc<'r, 'a, 'b> {
    api: &'a RefCell<&'b mut (dyn Api + 'static)>,
    mixed: Option<MixedHow>,
    gcr: Option<(&'r ApiDD<'a, 'b>, GcrOpts)>,
    exact: &'r Cell<bool>,
    retry: bool,
    last: &'r RefCell<Option<Rc<StepF<'r, 'a, 'b>>>>,
    refused: &'r RefCell<Option<GcrInfo>>,
}

impl LoopSrc<'_, '_, '_> {
    /// newton's LU at z
    fn exact_lu(&self, z: &[&[f64]]) -> Result<StepLu, String> {
        let api = self.api.borrow();
        // block storage runs above the dense limit, but an exact retry or exact steps would form the dense Jacobian
        if api.m() > dense_m_max() {
            return Err(format!(
                "newton_loop: newton's dense LU is limited to M <= {} (memory; HP_DENSE_M_MAX raises it); at M = {} \
                 retry with retry_dd4=True",
                dense_m_max(),
                api.m()
            ));
        }
        let t0 = std::time::Instant::now();
        let (jh, jl, ld) = api.jacobian(z[0], z[1])?;
        let t_jac = t0.elapsed().as_secs_f64();
        let t0 = std::time::Instant::now();
        let lu = DDLu::factor(api.len(), ld, jh, jl, true)?;
        Ok(StepLu { lu: Lu::Dense(lu), t_jac, t_lu: t0.elapsed().as_secs_f64(), t_solve: Cell::new(0.0) })
    }

    /// newton_mixed's LU at z, the Jacobian evaluated as `how`
    fn mixed_lu(&self, z: &[&[f64]], how: F64Jac, m: &MixedHow) -> Result<StepLu, String> {
        let mut api = self.api.borrow_mut();
        let n = api.len();
        if m.block {
            let lu = api.jacobian_block(z[0], z[1], how, m.block_mutate, m.jac_mutate)?;
            let (t_jac, t_lu) = (lu.t_fill, lu.t_factor);
            return Ok(StepLu { lu: Lu::Staircase(lu), t_jac, t_lu, t_solve: Cell::new(0.0) });
        }
        let t0 = std::time::Instant::now();
        let (jh, ld) = api.jacobian_f64(z[0], z[1], 0, how)?;
        let t_jac = t0.elapsed().as_secs_f64();
        let t0 = std::time::Instant::now();
        let lu = if m.lu_f64 {
            DDLu::factor_f64(n, ld, jh, true)?
        } else {
            let jl = vec![0.0; jh.len()];
            DDLu::factor(n, ld, jh, jl, true)?
        };
        Ok(StepLu { lu: Lu::Dense(lu), t_jac, t_lu: t0.elapsed().as_secs_f64(), t_solve: Cell::new(0.0) })
    }
}

impl<'r, 'a, 'b> Source<Double, Rc<StepF<'r, 'a, 'b>>> for LoopSrc<'r, 'a, 'b> {
    fn get(&mut self, z: &[&[f64]]) -> Result<(Rc<StepF<'r, 'a, 'b>>, bool), String> {
        let retry = std::mem::take(&mut self.retry);
        if retry {
            if let Some(StepF::Gcr(g)) = self.last.borrow().as_deref() {
                *self.refused.borrow_mut() = Some(g.last.borrow().clone());
            }
        }
        let (f, fresh) = match &self.mixed {
            Some(m) if !self.exact.get() => {
                if !retry {
                    let lu = Rc::new(self.mixed_lu(z, m.how, m)?);
                    match self.gcr {
                        Some((pr, opts)) => (StepF::Gcr(Refined::new(pr, z, lu, opts, true)), false),
                        None => (StepF::Lu(lu), false),
                    }
                } else if m.retry_dd4 {
                    // driver.newton_solve's retry above DENSE_M_MAX: newton_mixed(**dict(mixed, tangents=4, dd_base=True,
                    // jac_mutate=0)); jac_mutate is the f64 step's, as the exact retry has none
                    let r = MixedHow { jac_mutate: 0, ..*m };
                    (StepF::Lu(Rc::new(self.mixed_lu(z, F64Jac { tangents: 4, dd_base: true, hdd: 0 }, &r)?)), true)
                } else {
                    (StepF::Lu(Rc::new(self.exact_lu(z)?)), true)
                }
            }
            _ => (StepF::Lu(Rc::new(self.exact_lu(z)?)), true),
        };
        let f = Rc::new(f);
        *self.last.borrow_mut() = Some(f.clone());
        Ok((f, fresh))
    }
    fn stale(&mut self) {
        self.retry = true;
    }
}

/// lm_loop's control (its mutate): the Jacobian's last column, Delta's, zeroed, so that no step moves Delta
const LM_MUT_DELTA_COL: u8 = 1;

/// ApiDD for lm_loop, with its control on the Jacobian
struct LmPr<'r, 'a, 'b> {
    pr: &'r ApiDD<'a, 'b>,
    mutate: u8,
}

impl Problem<Double> for LmPr<'_, '_, '_> {
    fn len(&self) -> usize {
        self.pr.len()
    }
    fn residual(&self, z: &[&[f64]], par: bool) -> Result<Vec<DD>, String> {
        self.pr.residual(z, par)
    }
    fn jacobian(&self, z: &[&[f64]], par: bool) -> Result<(Vec<Vec<f64>>, usize), String> {
        let (mut c, ld) = self.pr.jacobian(z, par)?;
        if self.mutate == LM_MUT_DELTA_COL {
            let n = self.len();
            for p in c.iter_mut() {
                p[(n - 1) * ld..(n - 1) * ld + n].fill(0.0);
            }
        }
        Ok((c, ld))
    }
}

/// newton_loop's source with a basis: the factors of `inner` with every correction's components along the basis
/// removed (multisolver's subspace::Deflated)
struct DeflSrc<'s, S> {
    inner: &'s mut S,
    basis: &'s [Vec<f64>],
}

impl<S: Source<Double, F>, F: Factored<Double>> Source<Double, Deflated<F>> for DeflSrc<'_, S> {
    fn get(&mut self, z: &[&[f64]]) -> Result<(Deflated<F>, bool), String> {
        let (f, fresh) = self.inner.get(z)?;
        Ok((Deflated { inner: f, basis: self.basis.to_vec() }, fresh))
    }
    fn stale(&mut self) {
        self.inner.stale();
    }
}

/// The jet problem of Solver.tangent and Solver.branch_series: ApiDD with the residual's jet in D (Api::residual_jet), its
/// mutate a control; held = (rows, fields): field k - 1 is taken from the order-k coefficient on those rows, so that
/// the series' right-hand side -F_k gains it there
struct JetPr<'r, 'a, 'b> {
    pr: &'r ApiDD<'a, 'b>,
    mutate: u8,
    held: Option<(&'r [usize], &'r [Vec<DD>])>,
}

impl Problem<Double> for JetPr<'_, '_, '_> {
    fn len(&self) -> usize {
        self.pr.len()
    }
    fn residual(&self, z: &[&[f64]], par: bool) -> Result<Vec<DD>, String> {
        self.pr.residual(z, par)
    }
    fn jacobian(&self, z: &[&[f64]], par: bool) -> Result<(Vec<Vec<f64>>, usize), String> {
        self.pr.jacobian(z, par)
    }
}

impl Jvp<Double> for JetPr<'_, '_, '_> {
    fn jvp(&self, z: &[&[f64]], v: &[&[f64]], par: bool) -> Result<Vec<DD>, String> {
        self.pr.jvp(z, v, par)
    }
}

impl ResidualJet<Double> for JetPr<'_, '_, '_> {
    fn residual_jet(&self, zs: &[Vec<&[f64]>], nout: usize, _par: bool) -> Result<Vec<Vec<DD>>, String> {
        let z: Vec<(&[f64], &[f64])> = zs.iter().map(|p| (p[0], p[1])).collect();
        let f = self.pr.api.borrow_mut().residual_jet(&z, nout, self.mutate)?;
        let mut out: Vec<Vec<DD>> = f.iter().map(|(h, l)| h.iter().zip(l).map(|(&hi, &lo)| DD { hi, lo }).collect()).collect();
        if let Some((rows, fields)) = self.held {
            for (k, fk) in out.iter_mut().enumerate().skip(1) {
                let Some(field) = fields.get(k - 1) else { break };
                for (&r, &v) in rows.iter().zip(field) {
                    fk[r] = fk[r] - v;
                }
            }
        }
        Ok(out)
    }
}

/// The quad-double jet problem of Solver.tangent_q: Api::residual_q, jacobian_q and residual_jet_q (M 32 and 48), its
/// mutate a control; it has no exact products J v, so its tangent takes no refinement
struct JetPrQ<'a, 'b> {
    api: &'a RefCell<&'b mut (dyn Api + 'static)>,
    mutate: u8,
}

/// four part slices of z
fn q4<'z>(z: &[&'z [f64]]) -> [&'z [f64]; 4] {
    [z[0], z[1], z[2], z[3]]
}

/// the quad-doubles of four part arrays
fn qd_of(p: &Q4) -> Vec<QD> {
    (0..p[0].len()).map(|i| <Quad as Precision<Native>>::from_raw(&[p[0][i], p[1][i], p[2][i], p[3][i]])).collect()
}

impl Problem<Quad> for JetPrQ<'_, '_> {
    fn len(&self) -> usize {
        self.api.borrow().len()
    }
    fn residual(&self, z: &[&[f64]], _par: bool) -> Result<Vec<QD>, String> {
        Ok(qd_of(&self.api.borrow_mut().residual_q(q4(z), 0)?))
    }
    fn jacobian(&self, z: &[&[f64]], _par: bool) -> Result<(Vec<Vec<f64>>, usize), String> {
        let (c, ld) = self.api.borrow_mut().jacobian_q(q4(z), 0)?;
        Ok((c.to_vec(), ld))
    }
}

impl Jvp<Quad> for JetPrQ<'_, '_> {
    fn jvp(&self, _z: &[&[f64]], _v: &[&[f64]], _par: bool) -> Result<Vec<QD>, String> {
        Err("tangent_q: no quad-double products J v; refine must be 0".into())
    }
}

impl ResidualJet<Quad> for JetPrQ<'_, '_> {
    fn residual_jet(&self, zs: &[Vec<&[f64]>], nout: usize, _par: bool) -> Result<Vec<Vec<QD>>, String> {
        let z: Vec<[&[f64]; 4]> = zs.iter().map(|p| q4(p)).collect();
        let f = self.api.borrow_mut().residual_jet_q(&z, nout, self.mutate)?;
        Ok(f.iter().map(qd_of).collect())
    }
}

/// numpy's sum of a float64 array (pairwise, blocks of 8 accumulators up to 128 entries; np.sum on numpy 2.5, bit
/// for bit, hp/loop_check.py), for newton_loop's merit
fn numpy_sum(a: &[f64]) -> f64 {
    let n = a.len();
    if n < 8 {
        return a.iter().fold(0.0, |s, &x| s + x);
    }
    if n <= 128 {
        let mut r: [f64; 8] = std::array::from_fn(|j| a[j]);
        let mut i = 8;
        while i < n - n % 8 {
            for j in 0..8 {
                r[j] += a[i + j];
            }
            i += 8;
        }
        let mut s = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        for &x in &a[i..] {
            s += x;
        }
        return s;
    }
    let n2 = n / 2;
    let n2 = n2 - n2 % 8;
    numpy_sum(&a[..n2]) + numpy_sum(&a[n2..])
}

/// driver.rnorm of F: sqrt(np.sum((Fh + Fl) ** 2)), bit for bit
fn rnorm_dd(f: &[DD]) -> f64 {
    let sq: Vec<f64> = f.iter().map(|v| v.hi + v.lo).map(|x| x * x).collect();
    numpy_sum(&sq).sqrt()
}

/// part arrays as scalars of P, the parts taken as they are (part q of scalar i at f[q][i])
fn scalars_of<P: Precision<Native>>(f: &[Vec<f64>]) -> Vec<P::Scalar> {
    let mut b = vec![0.0; P::PARTS];
    (0..f[0].len())
        .map(|i| {
            for (q, v) in b.iter_mut().enumerate() {
                *v = f[q][i];
            }
            P::from_raw(&b)
        })
        .collect()
}

/// the K part slices of a state
fn fixed<'z, const K: usize>(z: &[&'z [f64]]) -> Result<[&'z [f64]; K], String> {
    <[&[f64]; K]>::try_from(z).map_err(|_| format!("newton_ladder: a state of {K} parts, not {}", z.len()))
}

/// hp's equations as multisolver's problem in double-, quad- and octo-double, for newton_ladder: the residual and the
/// exact Jacobian of residual and jacobian, residual_q and jacobian_q, residual_o and jacobian_o, which newton,
/// newton_q and newton_o factor (quad-double for M = 32 and 48 only, octo-double for M = 32 only). mutate is Ctx::mutate
/// for the quad- and octo-double calls, as newton_q and newton_o take it; tangents the octo-double Jacobian's columns
/// per evaluation. The API sits in a cell because those calls set the context's flags; the ladder makes one at a time.
/// offset: part arrays c subtracted from every residual (F - c, c's leading parts in the residual's precision), the
/// offset of a pinned system (octo_corrector.PinnedO's).
struct ApiLadder<'a, 'b> {
    api: &'a RefCell<&'b mut (dyn Api + 'static)>,
    mutate: u8,
    tangents: usize,
    offset: Option<&'a [Vec<f64>]>,
}

/// The factors of a basis stage of Solver.newton_ladder, quad- or octo-double, with the basis removed from their solves
enum BasisLu {
    Quad(Deflated<FactorsIn<Quad>>),
    // boxed, as the octo-double LU is several times the quad-double one's size
    Octo(Box<Deflated<FactorsIn<Octo>>>),
}

impl<P: Precision<Native>> Factored<P> for BasisLu {
    fn solve_neg(&self, r: &[P::Scalar]) -> Vec<P::Scalar> {
        match self {
            BasisLu::Quad(f) => Factored::<P>::solve_neg(f, r),
            BasisLu::Octo(f) => Factored::<P>::solve_neg(&**f, r),
        }
    }
    fn try_solve_neg(&self, r: &[P::Scalar]) -> Result<Vec<P::Scalar>, String> {
        match self {
            BasisLu::Quad(f) => Factored::<P>::try_solve_neg(f, r),
            BasisLu::Octo(f) => Factored::<P>::try_solve_neg(&**f, r),
        }
    }
}

/// f - c, c's leading parts (zero parts added) as scalars of P
fn minus_offset<P: Precision<Native>>(mut f: Vec<P::Scalar>, c: Option<&[Vec<f64>]>) -> Vec<P::Scalar> {
    if let Some(c) = c {
        let mut b = [0.0f64; 8];
        for (i, v) in f.iter_mut().enumerate() {
            for (q, x) in b.iter_mut().enumerate().take(P::PARTS) {
                *x = c.get(q).map_or(0.0, |p| p[i]);
            }
            *v = *v - P::from_raw(&b[..P::PARTS]);
        }
    }
    f
}

impl Problem<Double> for ApiLadder<'_, '_> {
    fn len(&self) -> usize {
        self.api.borrow().len()
    }
    fn residual(&self, z: &[&[f64]], _par: bool) -> Result<Vec<DD>, String> {
        let [h, l] = fixed::<2>(z)?;
        let (fh, fl) = self.api.borrow().residual(h, l)?;
        Ok(minus_offset::<Double>(fh.iter().zip(&fl).map(|(&hi, &lo)| DD { hi, lo }).collect(), self.offset))
    }
    fn jacobian(&self, z: &[&[f64]], _par: bool) -> Result<(Vec<Vec<f64>>, usize), String> {
        let [h, l] = fixed::<2>(z)?;
        let (jh, jl, ld) = self.api.borrow().jacobian(h, l)?;
        Ok((vec![jh, jl], ld))
    }
}

impl Problem<Quad> for ApiLadder<'_, '_> {
    fn len(&self) -> usize {
        self.api.borrow().len()
    }
    fn residual(&self, z: &[&[f64]], _par: bool) -> Result<Vec<QD>, String> {
        let f = self.api.borrow_mut().residual_q(fixed::<4>(z)?, self.mutate)?;
        Ok(minus_offset::<Quad>(scalars_of::<Quad>(&f), self.offset))
    }
    fn jacobian(&self, z: &[&[f64]], _par: bool) -> Result<(Vec<Vec<f64>>, usize), String> {
        let (c, ld) = self.api.borrow_mut().jacobian_q(fixed::<4>(z)?, self.mutate)?;
        Ok((c.into(), ld))
    }
}

impl Problem<Octo> for ApiLadder<'_, '_> {
    fn len(&self) -> usize {
        self.api.borrow().len()
    }
    fn residual(&self, z: &[&[f64]], _par: bool) -> Result<Vec<OD>, String> {
        let f = self.api.borrow_mut().residual_o(fixed::<8>(z)?, self.mutate)?;
        Ok(minus_offset::<Octo>(scalars_of::<Octo>(&f), self.offset))
    }
    fn jacobian(&self, z: &[&[f64]], _par: bool) -> Result<(Vec<Vec<f64>>, usize), String> {
        let (c, ld) = self.api.borrow_mut().jacobian_o(fixed::<8>(z)?, self.mutate, self.tangents)?;
        Ok((c.into(), ld))
    }
}

/// a stage's precision from its parts (2, 4 or 8)
fn ladder_prec(parts: usize) -> PyResult<Prec> {
    match parts {
        2 => Ok(Prec::Double),
        4 => Ok(Prec::Quad),
        8 => Ok(Prec::Octo),
        _ => Err(PyValueError::new_err(format!("newton_ladder: a precision is 2, 4 or 8 parts, not {parts}"))),
    }
}

/// why a ladder's stage ended, with the cut and max |dz| of the floor rule's step (NaN for the other stops)
fn stop_name(s: Stop) -> (&'static str, f64, f64) {
    let nan = f64::NAN;
    match s {
        Stop::Tol => ("tol", nan, nan),
        Stop::TolDz => ("tol_dz", nan, nan),
        Stop::Floor { cut, dz } => ("floor", cut, dz),
        Stop::Refused => ("refused", nan, nan),
        Stop::NotFinite => ("not_finite", nan, nan),
        Stop::NoDecrease => ("no_decrease", nan, nan),
        Stop::Observer => ("observer", nan, nan),
        Stop::MaxIter => ("max_iter", nan, nan),
    }
}

/// a stage of newton_ladder as Python gets it back: (res, jac, solve, max_iter, chord)
type StageT = (usize, usize, &'static str, usize, bool);
/// a stage's record: the stage, (stop, cut, dz, the row of a residual that is not finite), and max |F| before each step
/// and at the end, lam, theta and dz_bar per step
type StageRec = (StageT, (&'static str, f64, f64, Option<usize>), Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>);
/// a step a ladder took, as its observer saw it: (stage, step, max |F| before, max |F| after, lam, max |dz|, fresh,
/// Delta's leading two parts after)
type LadderRec = (usize, usize, f64, f64, f64, f64, bool, f64, f64);

#[pyclass]
struct Solver {
    api: Box<dyn Api>,
    pool: Arc<rayon::ThreadPool>,
    lu: Option<Lu>,
    /// the quad-double LU of the last newton_q (qlu_solve)
    qlu: Option<QDLu>,
    /// the octo-double LU of the last newton_o (olu_solve), with that call
    olu: Option<OctoLast>,
    /// the double-double LU of the mode matrix of the last mode_lu (mode_lu_solve), with its rate
    mlu: Option<(Lu, DD, usize)>,
    /// seconds of the last newton / newton_mixed call: residual, Jacobian (in block storage only the staircase fill),
    /// factorization, solve (step_timing)
    last_t: [f64; 4],
    /// the octo-double Jacobian's columns per evaluation when newton_o and jacobian_o are not given `tangents`
    /// (set_octo_tangents; 2 by default, 1 the one-tangent Jacobian), the same bits at any (#921)
    octo_tangents: usize,
}

/// The last newton_o: its octo-double LU and the call that formed it, the bits of the state's eight parts, mutate and
/// tangents (olu_pivots_at), the octo-double residual it formed at the state (newton_o_residual) and, when asked to
/// keep it, its Jacobian (eight parts, ld; jacobian_o_kept). It is dropped wherever the context changes (set_segs,
/// set_horizon_alpha, set_exact_recip), and a failed newton_o leaves the previous one with its own call.
struct OctoLast {
    lu: ODMixedLu,
    z: Vec<u64>,
    mutate: u8,
    tangents: usize,
    f: O8,
    keep_jacobian: bool,
}

/// the bits of an octo-double vector's eight parts, part after part
fn bits8(z: &[&[f64]; 8]) -> Vec<u64> {
    z.iter().flat_map(|p| p.iter().map(|x| x.to_bits())).collect()
}

impl OctoLast {
    /// whether this newton_o was at z, every part's bits equal (so -0 differs from +0), with mutate, and with tangents
    /// unless None
    fn at(&self, z: &[&[f64]; 8], mutate: u8, tangents: Option<usize>) -> bool {
        self.mutate == mutate && tangents.is_none_or(|t| t == self.tangents) && self.z == bits8(z)
    }
}

impl Solver {
    /// the doubled system's dense paths: its matrix has twice the rows, so half the real path's M
    fn dense_c(&self, what: &str) -> PyResult<()> {
        if 2 * self.api.m() > dense_m_max() {
            return Err(PyValueError::new_err(format!(
                "{what}: the doubled dense path is limited to M <= {} (HP_DENSE_M_MAX / 2); at M = {} it does not fit",
                dense_m_max() / 2,
                self.api.m()
            )));
        }
        Ok(())
    }
    /// the (hi, lo) of a doubled state, checked for contiguity and length
    fn complex_z<'a>(&self, zh: &'a PyReadonlyArray1<f64>, zl: &'a PyReadonlyArray1<f64>) -> PyResult<(&'a [f64], &'a [f64])> {
        let (h, l) = (slice(zh, "zh")?, slice(zl, "zl")?);
        let n = self.api.complex_len();
        if h.len() != n || l.len() != n {
            return Err(PyValueError::new_err(format!("the doubled state must have length {n}")));
        }
        Ok((h, l))
    }
    fn dense_ok(&self, what: &str) -> PyResult<()> {
        if self.api.m() > dense_m_max() {
            return Err(PyValueError::new_err(format!(
                "{what}: the dense n x n path is limited to M <= {} (memory; HP_DENSE_M_MAX raises it); at M = {} use newton_mixed (block storage)",
                dense_m_max(),
                self.api.m()
            )));
        }
        Ok(())
    }
}

/// (Pi_low, Pi_high) from plow, which must be the projector onto the odd harmonics k <= kfreeze (model::check_freeze):
/// the frozen rows are multishoot's projected rows at that cutoff
fn freeze_pair<const B: usize>(p: &Option<(Vec<f64>, Vec<f64>)>) -> PyResult<Option<(DMat<B>, DMat<B>)>> {
    let pair = p.as_ref().map(|(h, l)| {
        let m = 8 * B;
        let lo = DMat::<B>::from_rows(h, l);
        // Pi_high = I - Pi_low
        let mut hh = vec![0.0; m * m];
        let mut hl = vec![0.0; m * m];
        for i in 0..m {
            for j in 0..m {
                let v = DD::from_f64(if i == j { 1.0 } else { 0.0 }) - DD { hi: h[i * m + j], lo: l[i * m + j] };
                hh[i * m + j] = v.hi;
                hl[i * m + j] = v.lo;
            }
        }
        (lo, DMat::<B>::from_rows(&hh, &hl))
    });
    if let Some((lo, _)) = &pair {
        model::check_freeze(lo).map_err(PyValueError::new_err)?;
    }
    Ok(pair)
}

macro_rules! make_ctx {
    ($b:expr, $n:expr, $dh:expr, $dl:expr, $ph:expr, $pl:expr, $nodes:expr, $segs:expr, $kt:expr, $kc:expr, $ks:expr, $plow:expr, $mn:expr, [$($bb:literal),*]) => {
        match $b {
            $( $bb => Box::new(Ctx::<$bb> {
                n: $n,
                d: model::dmat_rows::<$bb>($dh, $dl),
                phase: Fl::<DV, $bb>::load($ph, $pl),
                nodes: $nodes,
                segs: $segs,
                kt: $kt,
                kc: $kc,
                ks: $ks,
                freeze: freeze_pair::<$bb>(&$plow)?,
                match_node: $mn,
                lam: DD::ZERO,
                mutate: 0,
                f64_dd: 0,
                horizon_alpha: 0,
                series_split: 0,
                exact_recip: 0,
                recip_planted: 0,
                de: None,
            dc: None,
            dec: None,
                hmob: 0.0,
                hrelax: 0,
                cif: 0,
                tilt: None,
                two_pi: 0,
                freeze_m: 0,
            }) as Box<dyn Api>, )*
            _ => return Err(PyValueError::new_err("M must be one of 8, 16, 32, 40, 48, 64, 80, 96, 128, 160, 192, 256, 320, 384, 512")),
        }
    };
}

#[pymethods]
impl Solver {
    #[new]
    #[pyo3(signature = (m, n_hi, n_lo, dmat_hi, dmat_lo, phase_hi, phase_lo, nodes, segs, kt, kc, ks, threads=0, plow_hi=None, plow_lo=None, match_node=None))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        m: usize,
        n_hi: f64,
        n_lo: f64,
        dmat_hi: PyReadonlyArray2<f64>,
        dmat_lo: PyReadonlyArray2<f64>,
        phase_hi: PyReadonlyArray1<f64>,
        phase_lo: PyReadonlyArray1<f64>,
        nodes: Vec<f64>,
        segs: Vec<Vec<f64>>,
        kt: usize,
        kc: usize,
        ks: usize,
        threads: usize,
        plow_hi: Option<PyReadonlyArray2<f64>>,
        plow_lo: Option<PyReadonlyArray2<f64>>,
        match_node: Option<usize>,
    ) -> PyResult<Self> {
        if m % 8 != 0 {
            return Err(PyValueError::new_err("M must be a multiple of 8"));
        }
        let dh = dmat_hi.as_slice().map_err(|_| PyValueError::new_err("dmat_hi must be C-contiguous"))?;
        let dl = dmat_lo.as_slice().map_err(|_| PyValueError::new_err("dmat_lo must be C-contiguous"))?;
        if dh.len() != m * m || dl.len() != m * m {
            return Err(PyValueError::new_err("dmat must be (M, M)"));
        }
        let ph = slice(&phase_hi, "phase_hi")?;
        let pl = slice(&phase_lo, "phase_lo")?;
        if ph.len() != m || pl.len() != m {
            return Err(PyValueError::new_err("phase must have M entries"));
        }
        // one node is the factored form S (#1129): the centre series and the horizon series meet at it, no Taylor step
        if nodes.is_empty() {
            return Err(PyValueError::new_err("need at least one node"));
        }
        let n = DD::new(n_hi, n_lo);
        let plow: Option<(Vec<f64>, Vec<f64>)> = match (plow_hi, plow_lo) {
            (Some(a), Some(b)) => {
                let (a, b) = (a.as_slice().map_err(|_| PyValueError::new_err("plow"))?, b.as_slice().map_err(|_| PyValueError::new_err("plow"))?);
                if a.len() != m * m || b.len() != m * m {
                    return Err(PyValueError::new_err("plow must be (M, M)"));
                }
                Some((a.to_vec(), b.to_vec()))
            }
            _ => None,
        };
        let mut api: Box<dyn Api> =
            make_ctx!(m / 8, n, dh, dl, ph, pl, nodes.clone(), vec![], kt, kc, ks, plow, match_node.unwrap_or(nodes.len() - 1).min(nodes.len() - 1), [1, 2, 4, 5, 6, 8, 10, 12, 16, 20, 24, 32, 40, 48, 64]);
        let mn = match_node.unwrap_or(nodes.len() - 1).min(nodes.len() - 1);
        let segs = if segs.is_empty() {
            (1..nodes.len()).map(|b| if b > mn { vec![nodes[b], nodes[b - 1]] } else { vec![nodes[b - 1], nodes[b]] }).collect()
        } else {
            segs
        };
        api.set_segs(segs).map_err(PyValueError::new_err)?;
        let t = if threads == 0 { std::thread::available_parallelism().map(|v| v.get()).unwrap_or(1) } else { threads };
        // a large stack for the workers: the field arrays live on the stack and grow with M (a state of Dtn<8> lanes
        // at M = 384 is 120 kB); the pages are only touched as needed
        let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(t).stack_size(256 << 20).build().unwrap());
        Ok(Solver { api, pool, lu: None, qlu: None, olu: None, mlu: None, last_t: [0.0; 4], octo_tangents: 2 })
    }

    #[getter]
    fn size(&self) -> usize {
        self.api.len()
    }

    #[getter]
    fn m(&self) -> usize {
        self.api.m()
    }

    fn get_segs(&self) -> Vec<Vec<f64>> {
        self.api.segs()
    }

    /// How the horizon series handles a = 1 + alpha (Ctx::horizon_alpha): 0 (the default) in a, as before; 1 carries
    /// alpha = a - 1, so that a^2 - 1 and a - a^3 do not cancel (a lower residual floor at large D, where the mass mode
    /// amplifies the series' rounding; the same solution); 2 the control: alpha carried, the cancelling forms kept
    /// (bit for bit the results of 0). Drops the stored LU.
    fn set_horizon_alpha(&mut self, mode: u8) -> PyResult<()> {
        if mode > model::HALPHA_MUT {
            return Err(PyValueError::new_err(format!("horizon_alpha must be 0, 1 or 2, not {mode}")));
        }
        self.lu = None;
        self.mlu = None;
        self.qlu = None;
        self.olu = None;
        self.api.set_horizon_alpha(mode);
        Ok(())
    }

    /// The horizon series' factor 1/k (Ctx::exact_recip): 0 (the default) `recip_int(k)`, 1/k rounded to
    /// double-double, in every lane, as before; 1 (model::RECIP_EXACT) 1/k rounded once to each lane's precision, its
    /// nearest double-double, quad-double or octo-double (#1043). planted = k > 0 multiplies that 1/k by 1 + 2^-106
    /// at k alone, the planted change of hp/exact_recip_check.py; 0, the default, none. The centre series and the
    /// Taylor steps keep the double-double 1/k. Drops the stored LUs.
    #[pyo3(signature = (mode, planted=0))]
    fn set_exact_recip(&mut self, mode: u8, planted: usize) -> PyResult<()> {
        if mode > model::RECIP_EXACT {
            return Err(PyValueError::new_err(format!("exact_recip must be 0 or 1, not {mode}")));
        }
        self.lu = None;
        self.mlu = None;
        self.qlu = None;
        self.olu = None;
        self.api.set_exact_recip(mode, planted);
        Ok(())
    }

    /// The horizon series' 1/k at order k under set_exact_recip, as the eight parts of an octo-double (model::
    /// recip_value): the octo-double lanes multiply by all eight, the quad-double ones by the first four, the
    /// double-double ones by the first two, an f64 value by the first.
    fn horizon_recip(&self, k: usize) -> PyResult<Vec<f64>> {
        if k == 0 || k >= 1 << 40 {
            return Err(PyValueError::new_err(format!("k must be in 1..2^40, not {k}")));
        }
        Ok(self.api.recip_value(k).to_vec())
    }

    fn set_segs(&mut self, segs: Vec<Vec<f64>>) -> PyResult<()> {
        self.lu = None;
        self.mlu = None;
        self.qlu = None;
        self.olu = None;
        self.api.set_segs(segs).map_err(PyValueError::new_err)
    }

    /// The residual's Taylor coefficients in the dimension: on the jet state z(h) = sum_k z_k h^k (zs_hi, zs_lo the
    /// coefficient vectors z_k, the first the state itself) with n + h as the variable, the coefficients of orders
    /// 0..nout-1 of F, as two lists of arrays (hi, lo). With z_k absent the order-k coefficient is the right-hand side
    /// of order k of the Taylor continuation in D (notes/QUAD_DOUBLE.md 13.15). Every M the kernel is built for; nout <= 32.
    /// mutate: model::JET_MUT_FREEZE_N (21, the dimension frozen) or JET_MUT_KAPPA (22, kappa's n frozen), the controls.
    #[pyo3(signature = (zs_hi, zs_lo, nout, mutate=0))]
    #[allow(clippy::type_complexity)]
    fn residual_jet<'py>(
        &mut self,
        py: Python<'py>,
        zs_hi: Vec<PyReadonlyArray1<'py, f64>>,
        zs_lo: Vec<PyReadonlyArray1<'py, f64>>,
        nout: usize,
        mutate: u8,
    ) -> PyResult<(Vec<Bound<'py, PyArray1<f64>>>, Vec<Bound<'py, PyArray1<f64>>>)> {
        if zs_hi.len() != zs_lo.len() || zs_hi.is_empty() {
            return Err(PyValueError::new_err("zs_hi and zs_lo must be non-empty lists of the same length"));
        }
        let l = self.api.len();
        let mut zs: Vec<(&[f64], &[f64])> = Vec::with_capacity(zs_hi.len());
        for (h, lo) in zs_hi.iter().zip(zs_lo.iter()) {
            let (h, lo) = (slice(h, "zs_hi")?, slice(lo, "zs_lo")?);
            if h.len() != l || lo.len() != l {
                return Err(PyValueError::new_err(format!("every z_k must have length {l}")));
            }
            zs.push((h, lo));
        }
        let pool = self.pool.clone();
        let api = &mut self.api;
        let out = py.detach(|| pool.install(|| api.residual_jet(&zs, nout, mutate))).map_err(PyValueError::new_err)?;
        let (mut hs, mut ls) = (Vec::with_capacity(out.len()), Vec::with_capacity(out.len()));
        for (h, lo) in out {
            hs.push(arr(py, h));
            ls.push(arr(py, lo));
        }
        Ok((hs, ls))
    }

    /// Length of the doubled complex state, 8M(K+1) + 2: per node [re | im] blocks, then (Re Delta, Im Delta).
    fn complex_len(&self) -> usize {
        self.api.complex_len()
    }

    /// The doubled state of a real one: every imaginary entry +0 (notes/COMPLEX_D_PORT.md).
    fn lift_state<'py>(
        &self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        if h.len() != self.api.len() || l.len() != self.api.len() {
            return Err(PyValueError::new_err(format!("z must have length {}", self.api.len())));
        }
        let (ch, cl) = self.api.lift_state_c(h, l);
        Ok((arr(py, ch), arr(py, cl)))
    }

    /// The doubled residual at the dimension n = n_re + i n_im (n_re is the context's; n_im = n_im_hi + n_im_lo).
    /// mutate: a model_c::CX_MUT_* control for this call (0 none).
    #[pyo3(signature = (zh, zl, n_im_hi=0.0, n_im_lo=0.0, mutate=0))]
    fn residual_c<'py>(
        &self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        n_im_hi: f64,
        n_im_lo: f64,
        mutate: u8,
    ) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
        let (h, l) = self.complex_z(&zh, &zl)?;
        let (api, pool) = (&self.api, &self.pool);
        let n_im = DD { hi: n_im_hi, lo: n_im_lo };
        let (fh, fl) = py.detach(|| pool.install(|| api.residual_c(n_im, h, l, mutate))).map_err(PyValueError::new_err)?;
        Ok((arr(py, fh), arr(py, fl)))
    }

    /// The doubled Jacobian as two (L, L) arrays, L = complex_len() (row = residual, column = unknown); dense, so limited to
    /// twice the real path's M.
    #[pyo3(signature = (zh, zl, n_im_hi=0.0, n_im_lo=0.0, mutate=0))]
    fn jacobian_c<'py>(
        &self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        n_im_hi: f64,
        n_im_lo: f64,
        mutate: u8,
    ) -> PyResult<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<f64>>)> {
        self.dense_c("jacobian_c")?;
        let (h, l) = self.complex_z(&zh, &zl)?;
        let (api, pool) = (&self.api, &self.pool);
        let n = api.complex_len();
        let n_im = DD { hi: n_im_hi, lo: n_im_lo };
        let (jh, jl, ld) = py.detach(|| pool.install(|| api.jacobian_c(n_im, h, l, mutate))).map_err(PyValueError::new_err)?;
        let to2 = |v: Vec<f64>| {
            let mut a = Array2::<f64>::zeros((n, n));
            for c in 0..n {
                for r in 0..n {
                    a[[r, c]] = v[c * ld + r];
                }
            }
            a
        };
        Ok((to2(jh).into_pyarray(py), to2(jl).into_pyarray(py)))
    }

    /// The doubled residual's Taylor coefficients 0..nout-1 along the jet z(h) = sum_k z_k h^k with D + h (n_dir 0) or
    /// D + i h (n_dir 1) as the variable; z_k absent is zero, as residual_jet. The result is the doubled state's rows.
    #[pyo3(signature = (zs_hi, zs_lo, nout, n_im_hi=0.0, n_im_lo=0.0, n_dir=0, mutate=0))]
    #[allow(clippy::type_complexity, clippy::too_many_arguments)]
    fn residual_jet_c<'py>(
        &self,
        py: Python<'py>,
        zs_hi: Vec<PyReadonlyArray1<'py, f64>>,
        zs_lo: Vec<PyReadonlyArray1<'py, f64>>,
        nout: usize,
        n_im_hi: f64,
        n_im_lo: f64,
        n_dir: u8,
        mutate: u8,
    ) -> PyResult<(Vec<Bound<'py, PyArray1<f64>>>, Vec<Bound<'py, PyArray1<f64>>>)> {
        if zs_hi.len() != zs_lo.len() || zs_hi.is_empty() {
            return Err(PyValueError::new_err("zs_hi and zs_lo must be non-empty lists of the same length"));
        }
        if n_dir > 1 {
            return Err(PyValueError::new_err("n_dir must be 0 (real) or 1 (imaginary)"));
        }
        let mut zs: Vec<(&[f64], &[f64])> = Vec::with_capacity(zs_hi.len());
        for (h, lo) in zs_hi.iter().zip(zs_lo.iter()) {
            zs.push(self.complex_z(h, lo)?);
        }
        let (api, pool) = (&self.api, &self.pool);
        let n_im = DD { hi: n_im_hi, lo: n_im_lo };
        let out = py.detach(|| pool.install(|| api.residual_jet_c(n_im, n_dir, &zs, nout, mutate))).map_err(PyValueError::new_err)?;
        let (mut hs, mut ls) = (Vec::with_capacity(out.len()), Vec::with_capacity(out.len()));
        for (h, lo) in out {
            hs.push(arr(py, h));
            ls.push(arr(py, lo));
        }
        Ok((hs, ls))
    }

    /// Factor the doubled Jacobian at z (dense double-double LU) and store it as the LU lu_solve uses: (min, max pivot).
    /// order = (rows, cols): the matrix factored is J[rows[i], cols[j]], so lu_solve takes the right-hand side
    /// rhs[rows] and returns y with x[cols] = y (rows and cols are permutations of 0..n).
    #[pyo3(signature = (zh, zl, n_im_hi=0.0, n_im_lo=0.0, mutate=0, order=None))]
    #[allow(clippy::too_many_arguments)]
    fn factor_c<'py>(
        &mut self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        n_im_hi: f64,
        n_im_lo: f64,
        mutate: u8,
        order: Option<(Vec<usize>, Vec<usize>)>,
    ) -> PyResult<(f64, f64)> {
        self.dense_c("factor_c")?;
        let (h, l) = self.complex_z(&zh, &zl)?;
        let (api, pool) = (&self.api, &self.pool);
        let n = api.complex_len();
        if let Some((r, c)) = &order {
            let is_perm = |p: &Vec<usize>| {
                let mut seen = vec![false; n];
                p.len() == n && p.iter().all(|&i| i < n && !std::mem::replace(&mut seen[i], true))
            };
            if !is_perm(r) || !is_perm(c) {
                return Err(PyValueError::new_err(format!("rows and cols must each be a permutation of 0..{n}")));
            }
        }
        let n_im = DD { hi: n_im_hi, lo: n_im_lo };
        let lu = py
            .detach(|| {
                pool.install(|| -> Result<_, String> {
                    let (mut jh, mut jl, ld) = api.jacobian_c(n_im, h, l, mutate)?;
                    if let Some((r, c)) = &order {
                        let (mut ph, mut pl) = (vec![0.0; jh.len()], vec![0.0; jl.len()]);
                        for (j, &cj) in c.iter().enumerate() {
                            for (i, &ri) in r.iter().enumerate() {
                                ph[j * ld + i] = jh[cj * ld + ri];
                                pl[j * ld + i] = jl[cj * ld + ri];
                            }
                        }
                        (jh, jl) = (ph, pl);
                    }
                    DDLu::factor(n, ld, jh, jl, true)
                })
            })
            .map_err(PyValueError::new_err)?;
        let range = lu.pivot_range();
        self.lu = Some(Lu::Dense(lu));
        Ok(range)
    }

    /// Factor the doubled f64 Jacobian at z in block storage (the staircase LU, `jacobian_block_c`) and store it as the LU
    /// lu_solve uses: (seconds of the fill, of the factorization, bytes held, min pivot, max pivot). tangents and
    /// dd_base choose the lanes as newton_mixed's (1 or 4 f64 tangents, or 4 on a double-double base); block_mutate:
    /// model::MUT_PIVOT (1), MUT_LINK (2), model_c::BMUT_DROP_ROW (3), BMUT_PHASE_INDEX (4), BMUT_ROW_SCALE (5: one row of the middle block times 1 + fault);
    /// jac_mutate: Ctx::mutate.
    #[pyo3(signature = (zh, zl, n_im_hi=0.0, n_im_lo=0.0, tangents=4, dd_base=true, block_mutate=0, jac_mutate=0, fault=0.0))]
    #[allow(clippy::too_many_arguments)]
    fn factor_block_c<'py>(
        &mut self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        n_im_hi: f64,
        n_im_lo: f64,
        tangents: usize,
        dd_base: bool,
        block_mutate: u8,
        jac_mutate: u8,
        fault: f64,
    ) -> PyResult<(f64, f64, usize, f64, f64)> {
        let (h, l) = self.complex_z(&zh, &zl)?;
        let n_im = DD { hi: n_im_hi, lo: n_im_lo };
        let how = F64Jac { tangents, dd_base, hdd: 0 };
        let (api, pool) = (&mut self.api, &self.pool);
        let lu = py
            .detach(|| pool.install(|| api.jacobian_block_c(n_im, h, l, how, block_mutate, jac_mutate, fault)))
            .map_err(PyValueError::new_err)?;
        let (pmin, pmax) = lu.pivot_range();
        let out = (lu.t_fill, lu.t_factor, lu.bytes(), pmin, pmax);
        self.lu = Some(Lu::Staircase(lu));
        Ok(out)
    }

    /// The blocks of the doubled f64 Jacobian's staircase at z, as `factor_block_c` forms them before the factorization
    /// (model_c::staircase_blocks_c): one array per block, NG + NF M rows by its columns, column-major.
    #[pyo3(signature = (zh, zl, n_im_hi=0.0, n_im_lo=0.0, tangents=4, dd_base=true))]
    fn columns_c<'py>(
        &mut self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        n_im_hi: f64,
        n_im_lo: f64,
        tangents: usize,
        dd_base: bool,
    ) -> PyResult<Vec<Bound<'py, PyArray1<f64>>>> {
        let (h, l) = self.complex_z(&zh, &zl)?;
        let n_im = DD { hi: n_im_hi, lo: n_im_lo };
        let how = F64Jac { tangents, dd_base, hdd: 0 };
        let (api, pool) = (&mut self.api, &self.pool);
        let blocks = py
            .detach(|| pool.install(|| api.staircase_blocks_c(n_im, h, l, how)))
            .map_err(PyValueError::new_err)?;
        Ok(blocks.into_iter().map(|b| arr(py, b)).collect())
    }

    /// Block b of the doubled Jacobian's staircase in double-double (model_c::staircase_block_dd): (hi, lo), each
    /// NG + NF M rows by the block's columns, column-major; the entries are `jacobian_c`'s.
    #[pyo3(signature = (zh, zl, b, n_im_hi=0.0, n_im_lo=0.0))]
    fn block_dd_c<'py>(
        &self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        b: usize,
        n_im_hi: f64,
        n_im_lo: f64,
    ) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
        let (h, l) = self.complex_z(&zh, &zl)?;
        let n_im = DD { hi: n_im_hi, lo: n_im_lo };
        let (api, pool) = (&self.api, &self.pool);
        let (bh, bl) = py.detach(|| pool.install(|| api.staircase_block_dd(n_im, h, l, b))).map_err(PyValueError::new_err)?;
        Ok((arr(py, bh), arr(py, bl)))
    }

    /// The position of every entry of the staircase blocks in the dense matrix: per block, (the system row of each of its
    /// rows, the unknown of each of its columns), -1 for none.
    #[pyo3(signature = (n_im_hi=0.0, n_im_lo=0.0))]
    #[allow(clippy::type_complexity)]
    fn stair_map_c<'py>(&self, py: Python<'py>, n_im_hi: f64, n_im_lo: f64) -> PyResult<Vec<(Bound<'py, PyArray1<i64>>, Bound<'py, PyArray1<i64>>)>> {
        let n_im = DD { hi: n_im_hi, lo: n_im_lo };
        let map = self.api.stair_map_c(n_im).map_err(PyValueError::new_err)?;
        Ok(map.into_iter().map(|(r, c)| (PyArray1::from_vec(py, r), PyArray1::from_vec(py, c))).collect())
    }

    /// K z in double-double, K the double-double blocks of `block_dd_c` (lists of the hi and the lo arrays).
    #[pyo3(signature = (bh, bl, zh, zl, n_im_hi=0.0, n_im_lo=0.0))]
    fn matvec_dd_c<'py>(
        &self,
        py: Python<'py>,
        bh: Vec<PyReadonlyArray1<'py, f64>>,
        bl: Vec<PyReadonlyArray1<'py, f64>>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        n_im_hi: f64,
        n_im_lo: f64,
    ) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
        let n_im = DD { hi: n_im_hi, lo: n_im_lo };
        let cv = |v: &[PyReadonlyArray1<'py, f64>]| -> PyResult<Vec<Vec<f64>>> { v.iter().map(|b| b.as_slice().map(|s| s.to_vec())).collect::<Result<_, _>>().map_err(|e| PyValueError::new_err(e.to_string())) };
        let (bh, bl) = (cv(&bh)?, cv(&bl)?);
        let (h, l) = self.complex_z(&zh, &zl)?;
        let (api, pool) = (&self.api, &self.pool);
        let (yh, yl) = py.detach(|| pool.install(|| api.matvec_blocks_dd(n_im, &bh, &bl, h, l))).map_err(PyValueError::new_err)?;
        Ok((arr(py, yh), arr(py, yl)))
    }

    /// Factor the double-double blocks of `block_dd_c` (lists of the hi and the lo arrays) in the double-double staircase
    /// LU and store it as the LU lu_solve uses: (seconds of the fill, of the factorization, bytes held, min pivot, max
    /// pivot). control: 0 none, 1 pivot of the middle step times 1 + 1e-6, 2 link rows replaced by p_s = 0, 3 the low
    /// parts of the factors dropped.
    #[pyo3(signature = (bh, bl, n_im_hi=0.0, n_im_lo=0.0, control=0))]
    fn factor_dd_c<'py>(
        &mut self,
        py: Python<'py>,
        bh: Vec<PyReadonlyArray1<'py, f64>>,
        bl: Vec<PyReadonlyArray1<'py, f64>>,
        n_im_hi: f64,
        n_im_lo: f64,
        control: u8,
    ) -> PyResult<(f64, f64, usize, f64, f64)> {
        let n_im = DD { hi: n_im_hi, lo: n_im_lo };
        let cv = |v: &[PyReadonlyArray1<'py, f64>]| -> PyResult<Vec<Vec<f64>>> { v.iter().map(|b| b.as_slice().map(|s| s.to_vec())).collect::<Result<_, _>>().map_err(|e| PyValueError::new_err(e.to_string())) };
        let (bh, bl) = (cv(&bh)?, cv(&bl)?);
        let (api, pool) = (&self.api, &self.pool);
        let lu = py.detach(|| pool.install(|| api.factor_blocks_dd(n_im, &bh, &bl, control))).map_err(PyValueError::new_err)?;
        let (pmin, pmax) = lu.pivot_range();
        let out = (lu.t_fill, lu.t_factor, lu.bytes(), pmin, pmax);
        self.lu = Some(Lu::Staircase(lu));
        Ok(out)
    }

    /// Factor the blocks of `columns_c` (a list of arrays) in the staircase LU and store it as the LU lu_solve uses
    /// (the factors of `factor_block_c`; equil must be 0). Returns (seconds of the fill, of the factorization,
    /// bytes held, min pivot, max pivot, then the base-2 exponents of the smallest and largest row scale and of the
    /// smallest and largest column scale).
    #[pyo3(signature = (blocks, n_im_hi=0.0, n_im_lo=0.0, equil=0))]
    #[allow(clippy::type_complexity)]
    fn factor_cols_c<'py>(
        &mut self,
        py: Python<'py>,
        blocks: Vec<PyReadonlyArray1<'py, f64>>,
        n_im_hi: f64,
        n_im_lo: f64,
        equil: usize,
    ) -> PyResult<(f64, f64, usize, f64, f64, i32, i32, i32, i32)> {
        if equil > 0 {
            return Err(PyValueError::new_err("equil > 0: the scaled solve is not in this build"));
        }
        let n_im = DD { hi: n_im_hi, lo: n_im_lo };
        let bl: Vec<Vec<f64>> = blocks.iter().map(|b| b.as_slice().map(|s| s.to_vec())).collect::<Result<_, _>>().map_err(|e| PyValueError::new_err(e.to_string()))?;
        let (api, pool) = (&self.api, &self.pool);
        let (lu, rs, cs) = py
            .detach(|| {
                pool.install(|| -> Result<_, String> {
                    let n = api.complex_len();
                    let (rs, cs) = if equil > 0 { api.equilibrate_blocks_c(n_im, &bl, equil)? } else { (vec![1.0; n], vec![1.0; n]) };
                    let lu = api.factor_blocks_c(n_im, &bl, &rs, &cs)?;
                    Ok((lu, rs, cs))
                })
            })
            .map_err(PyValueError::new_err)?;
        let ex = |v: &[f64], f: fn(f64, f64) -> f64, init: f64| v.iter().fold(init, |a, &x| f(a, x)).log2().round() as i32;
        let e = (ex(&rs, f64::min, f64::INFINITY), ex(&rs, f64::max, 0.0), ex(&cs, f64::min, f64::INFINITY), ex(&cs, f64::max, 0.0));
        let (pmin, pmax) = lu.pivot_range();
        let out = (lu.t_fill, lu.t_factor, lu.bytes(), pmin, pmax, e.0, e.1, e.2, e.3);
        self.lu = Some(Lu::Staircase(lu));
        Ok(out)
    }

    /// K z in double-double, K the matrix of the blocks of `columns_c` (f64 entries) and z a doubled vector (hi, lo).
    #[pyo3(signature = (blocks, zh, zl, n_im_hi=0.0, n_im_lo=0.0))]
    fn matvec_cols_c<'py>(
        &self,
        py: Python<'py>,
        blocks: Vec<PyReadonlyArray1<'py, f64>>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        n_im_hi: f64,
        n_im_lo: f64,
    ) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
        let n_im = DD { hi: n_im_hi, lo: n_im_lo };
        let bl: Vec<Vec<f64>> = blocks.iter().map(|b| b.as_slice().map(|s| s.to_vec())).collect::<Result<_, _>>().map_err(|e| PyValueError::new_err(e.to_string()))?;
        let (h, l) = self.complex_z(&zh, &zl)?;
        let (api, pool) = (&self.api, &self.pool);
        let (yh, yl) = py.detach(|| pool.install(|| api.matvec_blocks_c(n_im, &bl, h, l))).map_err(PyValueError::new_err)?;
        Ok((arr(py, yh), arr(py, yl)))
    }

    /// The doubled Newton step dz = -J^-1 F (dense double-double LU): (dz hi, dz lo, F hi, F lo).
    #[pyo3(signature = (zh, zl, n_im_hi=0.0, n_im_lo=0.0, mutate=0))]
    #[allow(clippy::type_complexity)]
    fn newton_c<'py>(
        &self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        n_im_hi: f64,
        n_im_lo: f64,
        mutate: u8,
    ) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
        self.dense_c("newton_c")?;
        let (h, l) = self.complex_z(&zh, &zl)?;
        let (api, pool) = (&self.api, &self.pool);
        let n_im = DD { hi: n_im_hi, lo: n_im_lo };
        let (dh, dl, fh, fl) = py.detach(|| pool.install(|| api.newton_c(n_im, h, l, mutate))).map_err(PyValueError::new_err)?;
        Ok((arr(py, dh), arr(py, dl), arr(py, fh), arr(py, fl)))
    }

    fn residual<'py>(
        &self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        if h.len() != self.api.len() || l.len() != self.api.len() {
            return Err(PyValueError::new_err(format!("z must have length {}", self.api.len())));
        }
        let (api, pool) = (&self.api, &self.pool);
        let (fh, fl) = py.detach(|| pool.install(|| api.residual(h, l))).map_err(PyValueError::new_err)?;
        Ok((arr(py, fh), arr(py, fl)))
    }

    /// Full Jacobian as two (L, L) arrays (row index = residual, column = unknown).
    fn jacobian<'py>(
        &self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<f64>>)> {
        self.dense_ok("jacobian")?;
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        let (api, pool) = (&self.api, &self.pool);
        let n = api.len();
        let (jh, jl, ld) = py.detach(|| pool.install(|| api.jacobian(h, l))).map_err(PyValueError::new_err)?;
        let to2 = |v: Vec<f64>| {
            let mut a = Array2::<f64>::zeros((n, n));
            for c in 0..n {
                for r in 0..n {
                    a[[r, c]] = v[c * ld + r];
                }
            }
            a
        };
        Ok((to2(jh).into_pyarray(py), to2(jl).into_pyarray(py)))
    }

    /// The Jacobian in plain f64 as one (L, L) array: f64 vector lanes, constants and the base state rounded to f64
    /// (the horizon solves with the hi parts of the double-double LU factors; the centre and horizon series stopped
    /// once their tangent terms are below f64 rounding). tangents: columns per evaluation (1, 2, 4 (default), 8; the
    /// columns agree to rounding whatever the count); dd_base: the base trajectory in double-double (a more accurate
    /// Jacobian where the f64 base trajectory's rounding is amplified, but no faster Newton convergence; slower). mutate
    /// (default 0): a deliberate breakage of the f64 path for the controls of hp/mixed_check.py (1 no tau derivative,
    /// 2 omega scaled by 1 + 1e-9, 3 the horizon solves' kappa tangent term dropped).
    /// horizon_dd (default 0): parts computed in double-double and rounded to f64, bit flags (model::HDD_*): 1 the
    /// horizon series' periodic solves, 2 no early end of the horizon series, 4 the horizon block's columns (the
    /// large-D fix; notes/LARGE_D_MIXED.md), 8 the last segment's columns, 16 the horizon block on a double-double
    /// base trajectory (Dtn<4>). 0 changes nothing.
    #[pyo3(signature = (zh, zl, mutate=0, tangents=4, dd_base=false, horizon_dd=0))]
    #[allow(clippy::too_many_arguments)]
    fn jacobian_f64<'py>(
        &mut self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        mutate: u8,
        tangents: usize,
        dd_base: bool,
        horizon_dd: u8,
    ) -> PyResult<Bound<'py, PyArray2<f64>>> {
        self.dense_ok("jacobian_f64")?;
        let how = F64Jac { tangents, dd_base, hdd: horizon_dd };
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        if h.len() != self.api.len() || l.len() != self.api.len() {
            return Err(PyValueError::new_err(format!("z must have length {}", self.api.len())));
        }
        let (api, pool) = (&mut self.api, &self.pool);
        let n = api.len();
        let (jh, ld) = py.detach(|| pool.install(|| api.jacobian_f64(h, l, mutate, how))).map_err(PyValueError::new_err)?;
        let mut a = Array2::<f64>::zeros((n, n));
        for c in 0..n {
            for r in 0..n {
                a[[r, c]] = jh[c * ld + r];
            }
        }
        Ok(a.into_pyarray(py))
    }

    /// Mixed-precision Newton step: residual F in double-double, the Jacobian in f64 (jacobian_f64 with tangents,
    /// dd_base), its LU (lu = "f64": the blocked LU in plain f64, DDLu::factor_f64; "dd": promoted to double-double
    /// with lo = 0 and factored by the double-double LU), kept for chord steps, and dz = -J^-1 F solved in
    /// double-double with those factors. Same return as newton: (dz_hi, dz_lo, F_hi, F_lo, min |u_kk|, max |u_kk|).
    /// Iterated, it converges to the same solution as newton (linearly, with a contraction factor of about the f64
    /// Jacobian's relative error times the condition number; notes/MIXED_PRECISION.md).
    /// block: build and factor the Jacobian in block storage (model::jacobian_block, multidouble's StaircaseLu: only the node
    /// blocks, never the dense n x n matrix; an f64 staircase LU with partial pivoting on a system augmented by one
    /// Delta copy per residual block; lu must be "f64"; tangents 1 or 4, dd_base only with 4). None (default): block
    /// storage when M > 128, the dense path otherwise (so M <= 128 is unchanged); notes/HIGH_M.md. block_mutate:
    /// deliberate breakage of the block path for the controls of hp/highm_check.py (1 a pivot scaled by 1 + 1e-6,
    /// 2 the Delta copies untied). jac_mutate (block path only): as jacobian_f64's mutate (1 drops the tau
    /// derivative from the f64 lanes; hp/highm_check.py profile uses it to time the tau derivative). horizon_dd: as
    /// jacobian_f64's (dense path only). The seconds of the parts are kept for step_timing, whose second entry is in
    /// block storage only the copy of the columns into the staircase blocks (the columns are formed before, untimed).
    #[allow(clippy::type_complexity, clippy::too_many_arguments)]
    #[pyo3(signature = (zh, zl, tangents=4, dd_base=false, lu="f64", block=None, block_mutate=0, jac_mutate=0, horizon_dd=0))]
    fn newton_mixed<'py>(
        &mut self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        tangents: usize,
        dd_base: bool,
        lu: &str,
        block: Option<bool>,
        block_mutate: u8,
        jac_mutate: u8,
        horizon_dd: u8,
    ) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>, f64, f64)> {
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        if h.len() != self.api.len() || l.len() != self.api.len() {
            return Err(PyValueError::new_err(format!("z must have length {}", self.api.len())));
        }
        let lu_f64 = match lu {
            "f64" => true,
            "dd" => false,
            _ => return Err(PyValueError::new_err("lu must be \"f64\" or \"dd\"")),
        };
        let block = block.unwrap_or(self.api.m() > dense_m_max());
        if block && !lu_f64 {
            return Err(PyValueError::new_err("block storage factors in f64 only (lu=\"f64\")"));
        }
        if !block {
            self.dense_ok("newton_mixed with block=False")?;
        }
        let (api, pool) = (&mut self.api, &self.pool);
        let n = api.len();
        let res = py
            .detach(|| {
                pool.install(|| -> Result<_, String> {
                    let mut tm = [0.0f64; 4];
                    let t0 = std::time::Instant::now();
                    let (fh, fl) = api.residual(h, l)?;
                    tm[0] = t0.elapsed().as_secs_f64();
                    let mut b: Vec<DD> = (0..n).map(|i| -DD { hi: fh[i], lo: fl[i] }).collect();
                    let how = F64Jac { tangents, dd_base, hdd: horizon_dd };
                    let lu = if block {
                        let lu = api.jacobian_block(h, l, how, block_mutate, jac_mutate)?;
                        (tm[1], tm[2]) = (lu.t_fill, lu.t_factor);
                        let t0 = std::time::Instant::now();
                        lu.solve(&mut b);
                        tm[3] = t0.elapsed().as_secs_f64();
                        Lu::Staircase(lu)
                    } else {
                        let t0 = std::time::Instant::now();
                        let (jh, ld) = api.jacobian_f64(h, l, 0, how)?;
                        tm[1] = t0.elapsed().as_secs_f64();
                        let t0 = std::time::Instant::now();
                        let lu = if lu_f64 {
                            DDLu::factor_f64(n, ld, jh, true)?
                        } else {
                            let jl = vec![0.0; jh.len()];
                            DDLu::factor(n, ld, jh, jl, true)?
                        };
                        tm[2] = t0.elapsed().as_secs_f64();
                        let t0 = std::time::Instant::now();
                        lu.solve(&mut b);
                        tm[3] = t0.elapsed().as_secs_f64();
                        Lu::Dense(lu)
                    };
                    Ok((b, fh, fl, lu, tm))
                })
            })
            .map_err(PyValueError::new_err)?;
        let (b, fh, fl, lu, tm) = res;
        self.last_t = tm;
        let (pmin, pmax) = lu.pivot_range();
        self.lu = Some(lu);
        Ok((arr(py, b.iter().map(|v| v.hi).collect()), arr(py, b.iter().map(|v| v.lo).collect()), arr(py, fh), arr(py, fl), pmin, pmax))
    }

    /// The stored LU: (bytes held by its factors, in block storage, and for block storage the seconds of the staircase
    /// LU's fill and of its factorization). The fill only copies the columns, which multishoot's jacobian_staircase
    /// forms for every block before the factorization starts; their time is in neither (#1040).
    fn lu_info(&self) -> PyResult<(usize, bool, Option<f64>, Option<f64>)> {
        match &self.lu {
            None => Err(PyValueError::new_err("no stored LU")),
            Some(Lu::Dense(l)) => Ok((16 * l.hi.len(), false, None, None)),
            Some(Lu::Staircase(l)) => Ok((l.bytes(), true, Some(l.t_fill), Some(l.t_factor))),
        }
    }

    /// Seconds spent in the parts of the last newton, newton_q, newton_o or newton_mixed call: (residual, Jacobian,
    /// factorization, solve). In dense storage (all but newton_mixed with block=True) the four hold the whole call.
    /// In block storage (newton_mixed with block=True, the default above M = 128) the second is, since multishoot
    /// (#523), only the staircase LU's fill: multishoot's jacobian_staircase forms every block's columns before the
    /// factorization, and the fill copies them into the blocks. The third is the staircase factorization's sum over
    /// its steps. The columns, the Jacobian's own work, are in none of the four: the Jacobian's seconds are the call's
    /// wall clock less the residual, factorization and solve (driver.newton_step's t_jac; #1040,
    /// hp/step_timing_check.py).
    fn step_timing(&self) -> (f64, f64, f64, f64) {
        (self.last_t[0], self.last_t[1], self.last_t[2], self.last_t[3])
    }

    /// Exact Jacobian-vector product: J v in double-double (model::jvp; one forward-mode pass per block, the lanes of
    /// the double-double Jacobian, with v as the tangent), where J is the exact Jacobian at z. Returns (Jv_hi, Jv_lo),
    /// or with with_residual=True (Jv_hi, Jv_lo, F_hi, F_lo), F the residual at z (computed in the same pass).
    /// mutate: deliberate breakage for the controls (1 the Delta tangent scaled by 1 + 1e-20, 2 the horizon block's
    /// state tangent dropped, 3 the phase row dropped). cut=True: the centre and horizon series stop once the
    /// tangent terms fall below double-double resolution (2^-110 of the largest, four orders in a row) instead of
    /// running to kc and ks; at large D (kc = 420) that makes a product several times cheaper, and it agrees with the
    /// full product to double-double accuracy, but not bitwise. cut=False (default): bitwise the double-double
    /// Jacobian's column for a unit vector.
    #[pyo3(signature = (zh, zl, vh, vl, mutate=0, with_residual=false, cut=false))]
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    fn jvp<'py>(
        &mut self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        vh: PyReadonlyArray1<'py, f64>,
        vl: PyReadonlyArray1<'py, f64>,
        mutate: u8,
        with_residual: bool,
        cut: bool,
    ) -> PyResult<Vec<Bound<'py, PyArray1<f64>>>> {
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        let (a, b) = (slice(&vh, "vh")?, slice(&vl, "vl")?);
        let (api, pool) = (&mut self.api, &self.pool);
        let (jh, jl, fh, fl) = py.detach(|| pool.install(|| api.jvp(h, l, a, b, mutate, cut))).map_err(PyValueError::new_err)?;
        let mut out = vec![arr(py, jh), arr(py, jl)];
        if with_residual {
            out.push(arr(py, fh));
            out.push(arr(py, fl));
        }
        Ok(out)
    }

    /// residual_jet in quad-double (model::residual_jet_in at `Quad`): zs a list of the coefficient vectors z_k, each a tuple of
    /// its four parts (z_k = sum of the parts), the first the state itself; the coefficients of orders 0..nout-1 of F,
    /// a list of nout tuples of four arrays. M = 32 and 48 only; nout <= 32. mutate: as residual_jet's, and
    /// model::QD_MUT_NOREFINE, QD_MUT_REFINE4, QD_MUT_STATE_DD as residual_q's.
    #[pyo3(signature = (zs, nout, mutate=0))]
    #[allow(clippy::type_complexity)]
    fn residual_jet_q<'py>(
        &mut self,
        py: Python<'py>,
        zs: Vec<(PyReadonlyArray1<'py, f64>, PyReadonlyArray1<'py, f64>, PyReadonlyArray1<'py, f64>, PyReadonlyArray1<'py, f64>)>,
        nout: usize,
        mutate: u8,
    ) -> PyResult<Vec<(A1<'py>, A1<'py>, A1<'py>, A1<'py>)>> {
        if zs.is_empty() {
            return Err(PyValueError::new_err("zs must be a non-empty list of four-part tuples"));
        }
        let l = self.api.len();
        let mut zq: Vec<[&[f64]; 4]> = Vec::with_capacity(zs.len());
        for (a, b, c, d) in zs.iter() {
            zq.push(parts4([a, b, c, d], l)?);
        }
        let (api, pool) = (&mut self.api, &self.pool);
        let out = py.detach(|| pool.install(|| api.residual_jet_q(&zq, nout, mutate))).map_err(PyValueError::new_err)?;
        Ok(out.into_iter().map(|f| arr4(py, f)).collect())
    }

    /// The residual with every block in quad-double (model::residual_in at `Quad`) at the state z0 + z1 + z2 + z3: F in four
    /// parts. mutate: Ctx::mutate for this call (model::QD_MUT_NOREFINE, QD_MUT_REFINE4, QD_MUT_STATE_DD;
    /// 0 none). M = 32 and 48 only.
    #[pyo3(signature = (z0, z1, z2, z3, mutate=0))]
    #[allow(clippy::too_many_arguments)]
    fn residual_q<'py>(
        &mut self,
        py: Python<'py>,
        z0: PyReadonlyArray1<'py, f64>,
        z1: PyReadonlyArray1<'py, f64>,
        z2: PyReadonlyArray1<'py, f64>,
        z3: PyReadonlyArray1<'py, f64>,
        mutate: u8,
    ) -> PyResult<(A1<'py>, A1<'py>, A1<'py>, A1<'py>)> {
        let z = parts4([&z0, &z1, &z2, &z3], self.api.len())?;
        let (api, pool) = (&mut self.api, &self.pool);
        let f = py.detach(|| pool.install(|| api.residual_q(z, mutate))).map_err(PyValueError::new_err)?;
        Ok(arr4(py, f))
    }

    /// The exact Jacobian in quad-double (model::jacobian_in at `Quad`) as four (L, L) arrays, its parts (row = residual,
    /// column = unknown). M = 32 and 48 only.
    #[pyo3(signature = (z0, z1, z2, z3, mutate=0))]
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    fn jacobian_q<'py>(
        &mut self,
        py: Python<'py>,
        z0: PyReadonlyArray1<'py, f64>,
        z1: PyReadonlyArray1<'py, f64>,
        z2: PyReadonlyArray1<'py, f64>,
        z3: PyReadonlyArray1<'py, f64>,
        mutate: u8,
    ) -> PyResult<Vec<Bound<'py, PyArray2<f64>>>> {
        let n = self.api.len();
        let z = parts4([&z0, &z1, &z2, &z3], n)?;
        let (api, pool) = (&mut self.api, &self.pool);
        let (c, ld) = py.detach(|| pool.install(|| api.jacobian_q(z, mutate))).map_err(PyValueError::new_err)?;
        Ok(c.iter().map(|p| Array2::from_shape_fn((n, n), |(i, j)| p[j * ld + i]).into_pyarray(py)).collect())
    }

    /// One Newton step in quad-double (model::newton_in at `Quad`) at z0 + z1 + z2 + z3: returns (dz0, dz1, dz2, dz3, F hi,
    /// F lo, min |u_kk|, max |u_kk|), dz = -J^-1 F in four parts. The quad-double LU is kept for qlu_solve; the
    /// times are step_timing's. M = 32 and 48 only.
    #[pyo3(signature = (z0, z1, z2, z3, mutate=0))]
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    fn newton_q<'py>(
        &mut self,
        py: Python<'py>,
        z0: PyReadonlyArray1<'py, f64>,
        z1: PyReadonlyArray1<'py, f64>,
        z2: PyReadonlyArray1<'py, f64>,
        z3: PyReadonlyArray1<'py, f64>,
        mutate: u8,
    ) -> PyResult<(A1<'py>, A1<'py>, A1<'py>, A1<'py>, A1<'py>, A1<'py>, f64, f64)> {
        let z = parts4([&z0, &z1, &z2, &z3], self.api.len())?;
        let (api, pool) = (&mut self.api, &self.pool);
        let st = py.detach(|| pool.install(|| api.newton_q(z, mutate))).map_err(PyValueError::new_err)?;
        self.last_t = st.t;
        let (pmin, pmax) = st.lu.pivot_range();
        let (fh, fl) = f_dd::<Quad>(&st.f);
        self.qlu = Some(st.lu);
        let (a, b, c, d) = arr4(py, st.dz.try_into().expect("four parts"));
        Ok((a, b, c, d, arr(py, fh), arr(py, fl), pmin, pmax))
    }

    /// x with J x = b (J^T x = b with transpose) by the quad-double LU of the last newton_q; b and x in four parts
    #[pyo3(signature = (b0, b1, b2, b3, transpose=false))]
    #[allow(clippy::type_complexity)]
    fn qlu_solve<'py>(
        &self,
        py: Python<'py>,
        b0: PyReadonlyArray1<'py, f64>,
        b1: PyReadonlyArray1<'py, f64>,
        b2: PyReadonlyArray1<'py, f64>,
        b3: PyReadonlyArray1<'py, f64>,
        transpose: bool,
    ) -> PyResult<(A1<'py>, A1<'py>, A1<'py>, A1<'py>)> {
        let lu = self.qlu.as_ref().ok_or_else(|| PyValueError::new_err("no quad-double LU (call newton_q first)"))?;
        let b = parts4([&b0, &b1, &b2, &b3], lu.n)?;
        let mut x: Vec<QD> = (0..lu.n).map(|i| QD::new([b[0][i], b[1][i], b[2][i], b[3][i]])).collect();
        py.detach(|| if transpose { lu.solve_t(&mut x) } else { lu.solve(&mut x) });
        Ok(arr4(py, std::array::from_fn(|q| x.iter().map(|v| v.x[q]).collect())))
    }

    /// The residual with every block in octo-double (model::residual_in at `Octo`) at the state z, a sequence of eight part
    /// arrays: F in eight parts. mutate: Ctx::mutate for this call (model::QD_MUT_NOREFINE, QD_MUT_REFINE4,
    /// model::OD_MUT_STATE_QD; 0 none). M = 32 only.
    #[pyo3(signature = (z, mutate=0))]
    fn residual_o<'py>(&mut self, py: Python<'py>, z: Vec<PyReadonlyArray1<'py, f64>>, mutate: u8) -> PyResult<T8<'py>> {
        let z = parts8(&z, self.api.len())?;
        let (api, pool) = (&mut self.api, &self.pool);
        let f = py.detach(|| pool.install(|| api.residual_o(z, mutate))).map_err(PyValueError::new_err)?;
        Ok(arr8(py, f))
    }

    /// residual_jet in octo-double (model::residual_jet_in at `Octo`): zs a list of the coefficient vectors z_k, each a sequence
    /// of its eight parts, the first the state itself; the coefficients of orders 0..nout-1 of F, a list of nout
    /// tuples of eight arrays. M = 32 only; nout <= 32. lanes: the jet's coefficient count, one of OJET_LANES (8, 12,
    /// ..., 32) holding nout and zs, or 0 (the default) for the smallest such; the outputs are the same bits at any.
    /// mutate: as residual_jet_q's, with model::OD_MUT_STATE_QD for QD_MUT_STATE_DD.
    #[pyo3(signature = (zs, nout, mutate=0, lanes=0))]
    fn residual_jet_o<'py>(
        &mut self,
        py: Python<'py>,
        zs: Vec<Vec<PyReadonlyArray1<'py, f64>>>,
        nout: usize,
        mutate: u8,
        lanes: usize,
    ) -> PyResult<Vec<T8<'py>>> {
        if zs.is_empty() {
            return Err(PyValueError::new_err("zs must be a non-empty list of eight-part sequences"));
        }
        let l = self.api.len();
        let mut zo: Vec<[&[f64]; 8]> = Vec::with_capacity(zs.len());
        for z in zs.iter() {
            zo.push(parts8(z, l)?);
        }
        let (api, pool) = (&mut self.api, &self.pool);
        let out = py.detach(|| pool.install(|| api.residual_jet_o(&zo, nout, lanes, mutate))).map_err(PyValueError::new_err)?;
        Ok(out.into_iter().map(|f| arr8(py, f)).collect())
    }

    /// The octo-double Jacobian's columns per evaluation for newton_o and jacobian_o calls without `tangents`: 1, 2,
    /// 4 or 8 (multidouble's Oun; 2 by default, the fastest at D 253 in #921, 1 the one-tangent Jacobian). The same
    /// bits at any.
    fn set_octo_tangents(&mut self, n: usize) -> PyResult<()> {
        if ![1, 2, 4, 8].contains(&n) {
            return Err(PyValueError::new_err(format!("octo tangents must be 1, 2, 4 or 8, not {n}")));
        }
        self.octo_tangents = n;
        Ok(())
    }

    /// the octo-double Jacobian's columns per evaluation (set_octo_tangents)
    #[getter]
    fn octo_tangents(&self) -> usize {
        self.octo_tangents
    }

    /// The exact Jacobian in octo-double (model::jacobian_in at `Octo`, `Ou` lanes) at the eight-part state z, as eight (L, L)
    /// arrays, its parts (row = residual, column = unknown). M = 32 only. tangents: Jacobian columns per evaluation
    /// (1, 2, 4 or 8; model::jacobian_o_tangents; the solver's set_octo_tangents when not given), the same bits at any.
    #[pyo3(signature = (z, mutate=0, tangents=None))]
    fn jacobian_o<'py>(&mut self, py: Python<'py>, z: Vec<PyReadonlyArray1<'py, f64>>, mutate: u8, tangents: Option<usize>) -> PyResult<Vec<Bound<'py, PyArray2<f64>>>> {
        let tangents = tangents.unwrap_or(self.octo_tangents);
        let n = self.api.len();
        let z = parts8(&z, n)?;
        let (api, pool) = (&mut self.api, &self.pool);
        let (c, ld) = py.detach(|| pool.install(|| api.jacobian_o(z, mutate, tangents))).map_err(PyValueError::new_err)?;
        Ok(c.iter().map(|p| Array2::from_shape_fn((n, n), |(i, j)| p[j * ld + i]).into_pyarray(py)).collect())
    }

    /// One Newton step in octo-double (model::newton_in at `Octo`) at the eight-part state z: returns (dz, F hi, F lo, pmin,
    /// pmax), dz = -J^-1 F a tuple of its eight parts, pmin and pmax the pivot range of the LU that solves (ODMixedLu's
    /// quad-double LU, the pivots of J rounded to quad-double). The octo-double LU is kept for olu_solve; the
    /// times are step_timing's. M = 32 only. tangents: the Jacobian's columns per evaluation (1, 2, 4 or 8;
    /// model::newton_o_tangents; the solver's set_octo_tangents when not given), the same bits at any. keep_jacobian:
    /// allow jacobian_o_kept to read the original matrix from the LU.
    #[pyo3(signature = (z, mutate=0, tangents=None, keep_jacobian=false))]
    #[allow(clippy::type_complexity)]
    fn newton_o<'py>(
        &mut self,
        py: Python<'py>,
        z: Vec<PyReadonlyArray1<'py, f64>>,
        mutate: u8,
        tangents: Option<usize>,
        keep_jacobian: bool,
    ) -> PyResult<(T8<'py>, A1<'py>, A1<'py>, f64, f64)> {
        let tangents = tangents.unwrap_or(self.octo_tangents);
        let z = parts8(&z, self.api.len())?;
        let (api, pool) = (&mut self.api, &self.pool);
        let st = py.detach(|| pool.install(|| api.newton_o(z, mutate, tangents))).map_err(PyValueError::new_err)?;
        self.last_t = st.t;
        let (pmin, pmax) = st.lu.pivot_range();
        let (fh, fl) = f_dd::<Octo>(&st.f);
        self.olu = Some(OctoLast { lu: st.lu, z: bits8(&z), mutate, tangents, f: od_parts(&st.f), keep_jacobian });
        Ok((arr8(py, st.dz.try_into().expect("eight parts")), arr(py, fh), arr(py, fl), pmin, pmax))
    }

    /// The Jacobian the last newton_o formed and factored, as jacobian_o returns it (eight (L, L) arrays; bit for bit
    /// jacobian_o at that state), when that call was at the eight-part state z (every part's bits equal) with this
    /// mutate and tangents (the solver's set_octo_tangents when not given) and kept it (keep_jacobian); None otherwise.
    /// A caller that needs the LU and the Jacobian forms the Jacobian once (hp/near_null.py).
    #[pyo3(signature = (z, mutate=0, tangents=None))]
    fn jacobian_o_kept<'py>(
        &self,
        py: Python<'py>,
        z: Vec<PyReadonlyArray1<'py, f64>>,
        mutate: u8,
        tangents: Option<usize>,
    ) -> PyResult<Option<Vec<Bound<'py, PyArray2<f64>>>>> {
        let tangents = tangents.unwrap_or(self.octo_tangents);
        let n = self.api.len();
        let z = parts8(&z, n)?;
        let kept = self.olu.as_ref().filter(|o| o.keep_jacobian && o.at(&z, mutate, Some(tangents)));
        Ok(kept.map(|o| {
            let ld = o.lu.ld;
            o.lu.original_parts().iter().map(|p| Array2::from_shape_fn((n, n), |(i, j)| p[j * ld + i]).into_pyarray(py)).collect()
        }))
    }

    /// The residual F in eight parts that the last newton_o formed (its F hi and F lo are its first two parts rounded),
    /// when that call was at the eight-part state z (every part's bits equal) with this mutate; None otherwise. It is
    /// residual_o(z, mutate) bit for bit, the same evaluation (multisolver's newton_step forms F by the problem's
    /// residual, model::residual_in at `Octo`, at any tangents), so a caller that needs both saves one octo-double
    /// residual (hp/octo_corrector.py PinnedO.newton_o).
    #[pyo3(signature = (z, mutate=0))]
    fn newton_o_residual<'py>(&self, py: Python<'py>, z: Vec<PyReadonlyArray1<'py, f64>>, mutate: u8) -> PyResult<Option<T8<'py>>> {
        let z = parts8(&z, self.api.len())?;
        Ok(self.olu.as_ref().filter(|o| o.at(&z, mutate, None)).map(|o| arr8(py, o.f.clone())))
    }

    /// The pivot range of the octo-double LU the last newton_o kept (ODMixedLu::pivot_range), when that call was at the
    /// eight-part state z (every part's bits equal) with this mutate and tangents (the solver's set_octo_tangents when
    /// not given); None otherwise, or with no LU kept. The LU is dropped wherever the context changes (set_segs,
    /// set_horizon_alpha, set_exact_recip) and a failed newton_o keeps the previous call's, so a match means that newton_o at z would
    /// form this LU again, and olu_solve and series_o can use it as it stands (hp/anm_run.py's series base after the
    /// octo-double corrector).
    #[pyo3(signature = (z, mutate=0, tangents=None))]
    fn olu_pivots_at(&self, z: Vec<PyReadonlyArray1<'_, f64>>, mutate: u8, tangents: Option<usize>) -> PyResult<Option<(f64, f64)>> {
        let tangents = tangents.unwrap_or(self.octo_tangents);
        let z = parts8(&z, self.api.len())?;
        Ok(self.olu.as_ref().filter(|o| o.at(&z, mutate, Some(tangents))).map(|o| o.lu.pivot_range()))
    }

    /// z_1..z_n of the octo-double series formed one order at a time (Api::series_o: multishoot's JetSession over hp's
    /// equations, model::taylor_coeffs_at, centre_state_at and horizon_state_at), bit for bit hp/anm_run.py
    /// coefficients_o's series by residual_jet_o: each order's right-hand side b = -F_k (eight parts) goes to rhs(k, b)
    /// when given, which returns the b to solve (the held rows, a perturbation), and is solved by the octo-double LU of
    /// the last newton_o (as olu_solve), which must have been taken at z0. Returns the eight-part tuples z_1..z_n.
    /// mutate: Ctx::mutate for the call (model::JET_MUT_AT_KEEP, the control). split: the horizon series' form
    /// (Ctx::series_split; 0, the default, as before; 1, model::SPLIT_MIDDLE, each Cauchy sum's middle terms formed
    /// ahead of the order, in parallel, the same sums in another order, so other bits at most at the octo-double
    /// rounding, hp/series_split_check.py; 2, model::SPLIT_FAST, those middle terms by the block-scaled exact products
    /// of multidouble's series module, other bits at about the octo-double rounding). tangent_from: the orders from it on formed
    /// once and moved by their tangents (multishoot's JetSession::tangent_from; JET_MUT_TANGENT_KEEP = 28 its
    /// control), which agree with the series formed twice to rounding rather than bit for bit; None forms every order
    /// twice. M = 32 only.
    #[pyo3(signature = (z0, n, rhs=None, mutate=0, split=0, tangent_from=None))]
    #[allow(clippy::too_many_arguments)]
    fn series_o<'py>(
        &mut self,
        py: Python<'py>,
        z0: Vec<PyReadonlyArray1<'py, f64>>,
        n: usize,
        rhs: Option<Bound<'py, PyAny>>,
        mutate: u8,
        split: u8,
        tangent_from: Option<usize>,
    ) -> PyResult<Vec<T8<'py>>> {
        if split > model::SPLIT_FAST {
            return Err(PyValueError::new_err(format!(
                "split must be 0, {} or {}, not {split}",
                model::SPLIT_MIDDLE,
                model::SPLIT_FAST
            )));
        }
        let l = self.api.len();
        let z0 = parts8(&z0, l)?;
        let lu = self.olu.as_ref().map(|o| &o.lu).ok_or_else(|| PyValueError::new_err("no octo-double LU (call newton_o at z0 first)"))?;
        let rhs: Option<Py<PyAny>> = rhs.map(|r| r.unbind());
        let mut solve = |k: usize, b: O8| -> Result<O8, String> {
            let b = match &rhs {
                None => b,
                Some(f) => Python::attach(|py| -> PyResult<O8> {
                    let got: Vec<PyReadonlyArray1<f64>> = f.bind(py).call1((k, arr8(py, b)))?.extract()?;
                    Ok(parts8(&got, l)?.map(|p| p.to_vec()))
                })
                .map_err(|e| e.to_string())?,
            };
            let mut x: Vec<OD> = (0..l).map(|i| OD::new(std::array::from_fn(|q| b[q][i]))).collect();
            <Octo as Precision<Native>>::lu_solve(lu, &mut x);
            Ok(od_parts(&x))
        };
        let (api, pool) = (&mut self.api, &self.pool);
        let out = py.detach(|| pool.install(|| api.series_o(z0, n, &mut solve, mutate, split, tangent_from))).map_err(PyValueError::new_err)?;
        Ok(out.into_iter().map(|z| arr8(py, z)).collect())
    }

    /// Form S (hp/src/form_s.rs): sets the folded even-sector d/dtheta (M x M, row-major hi / lo; driver.dmat_even)
    /// that the slaving of B = 1/a^2 uses. M = 32 only for form S's entry points.
    fn set_dmat_even(&mut self, dmat_hi: PyReadonlyArray2<f64>, dmat_lo: PyReadonlyArray2<f64>) -> PyResult<()> {
        let m = self.api.m();
        let dh = dmat_hi.as_slice().map_err(|_| PyValueError::new_err("dmat_hi must be C-contiguous"))?;
        let dl = dmat_lo.as_slice().map_err(|_| PyValueError::new_err("dmat_lo must be C-contiguous"))?;
        if dh.len() != m * m || dl.len() != m * m {
            return Err(PyValueError::new_err("dmat must be (M, M)"));
        }
        self.api.set_dmat_even(dh, dl);
        self.olu = None;
        Ok(())
    }

    /// The f64 remainders c = D - (hi + lo) of the double-double d/dtheta matrices (M x M, row-major; form_s.py's
    /// dmat_corr, from 80-digit values): the odd one and, for form S, the even one. The quad- and octo-double lanes then
    /// apply D + c, good to about 2^-159 where the double-double D alone is good to 2^-106 (#1098).
    #[pyo3(signature = (odd, even=None))]
    fn set_dmat_corr(&mut self, odd: PyReadonlyArray2<f64>, even: Option<PyReadonlyArray2<f64>>) -> PyResult<()> {
        let m = self.api.m();
        let co = odd.as_slice().map_err(|_| PyValueError::new_err("odd must be C-contiguous"))?;
        let ce = match &even {
            Some(e) => Some(e.as_slice().map_err(|_| PyValueError::new_err("even must be C-contiguous"))?),
            None => None,
        };
        if co.len() != m * m || ce.is_some_and(|e| e.len() != m * m) {
            return Err(PyValueError::new_err("the remainders must be (M, M)"));
        }
        self.api.set_dmat_corr(co, ce);
        self.olu = None;
        Ok(())
    }

    /// form S's state carried by Taylor steps from the last node through the points xs (xs[0] the last node's x, the
    /// steps the caller's), recorded at the indices rec (increasing): as many (len(rec), 3M) arrays as z has parts
    /// (2, 4 or 8), rows (p, m, c) on the half grid. M = 32 only.
    fn path_s<'py>(&mut self, py: Python<'py>, z: Vec<PyReadonlyArray1<'py, f64>>, xs: Vec<f64>, rec: Vec<usize>) -> PyResult<Vec<Bound<'py, PyArray2<f64>>>> {
        let n = self.api.len_s();
        let zs: Vec<&[f64]> = z.iter().map(|a| slice(a, "z")).collect::<PyResult<_>>()?;
        if zs.iter().any(|p| p.len() != n) {
            return Err(PyValueError::new_err(format!("each part must have length {n}")));
        }
        if rec.windows(2).any(|w| w[0] >= w[1]) || rec.iter().any(|&r| r >= xs.len()) {
            return Err(PyValueError::new_err("rec must be increasing indices into xs"));
        }
        let m = self.api.m();
        let (api, pool) = (&mut self.api, &self.pool);
        let c = py.detach(|| pool.install(|| api.path_s(&zs, &xs, &rec))).map_err(PyValueError::new_err)?;
        c.into_iter()
            .map(|p| Array2::from_shape_vec((rec.len(), 3 * m), p).map(|a| a.into_pyarray(py)).map_err(|e| PyValueError::new_err(e.to_string())))
            .collect()
    }

    /// form S's J[rows, cols] at z (2, 4 or 8 part arrays): multishoot's jacobian_sub, only the column tasks whose
    /// blocks meet rows, with the projected rows (kfreeze); as many (len(rows), len(cols)) arrays as z has parts
    #[pyo3(signature = (z, rows, cols, mutate=0))]
    fn jacobian_sub_s<'py>(&mut self, py: Python<'py>, z: Vec<PyReadonlyArray1<'py, f64>>, rows: Vec<usize>, cols: Vec<usize>, mutate: u8) -> PyResult<Vec<Bound<'py, PyArray2<f64>>>> {
        let n = self.api.len_s();
        let zs: Vec<&[f64]> = z.iter().map(|a| slice(a, "z")).collect::<PyResult<_>>()?;
        if zs.iter().any(|p| p.len() != n) {
            return Err(PyValueError::new_err(format!("each part must have length {n}")));
        }
        let (api, pool) = (&mut self.api, &self.pool);
        let c = py.detach(|| pool.install(|| api.jacobian_sub_s(&zs, &rows, &cols, mutate))).map_err(PyValueError::new_err)?;
        let (nr, nc) = (rows.len(), cols.len());
        c.into_iter()
            .map(|p| Array2::from_shape_vec((nr, nc), p).map(|a| a.into_pyarray(py)).map_err(|e| PyValueError::new_err(e.to_string())))
            .collect()
    }

    /// Form S's horizon series variable: 0 (the default) u = 1 - x; a > 0 the Moebius variable t = (1 - z)/(1 + a z),
    /// z = x^2, scaled so that the last node is at 1 (form_s::horizon_mob; #1090's, a = 6-8 there). Its order k
    /// runs to ks, so ks follows the variable (about 1.5 n for a tail below 1e-50).
    fn set_horizon_mobius(&mut self, a: f64) -> PyResult<()> {
        if !(a >= 0.0 && a.is_finite()) {
            return Err(PyValueError::new_err("a must be finite and >= 0"));
        }
        self.api.set_horizon_mobius(a);
        self.olu = None;
        Ok(())
    }

    /// Form S's Moebius horizon series' Cauchy sums (form_s::horizon_mob): 0 (the default) each term by term; 1 as
    /// relaxed products (multidouble's series::Relaxed: the products of blocks of earlier coefficients exact block
    /// products, the terms with a recent coefficient direct) on the double-, quad- and octo-double lanes and their
    /// single-tangent duals, whose results differ from the term-by-term sums' by about the lane's rounding
    fn set_horizon_relaxed(&mut self, mode: u8) -> PyResult<()> {
        if mode > 1 {
            return Err(PyValueError::new_err("mode must be 0 or 1"));
        }
        self.api.set_horizon_relaxed(mode);
        self.olu = None;
        Ok(())
    }

    /// Form S's Jacobian columns that reach the horizon series (the horizon block's inputs and the globals) evaluated at
    /// most c at a time (form_s::jacobian_sub_s_in), the pool's threads shared among their series: 0 (the default) all
    /// at once, one per thread. The memory of the horizon series is held once per column in flight, the bits are the
    /// same. Applies to jacobian_s and jacobian_sub_s with one tangent per column (the default at 2 or 4 parts; at 8,
    /// set_octo_tangents(1)), and to the Newton steps newton_s takes with them; jacobian_s and newton_s refuse several
    /// tangents while it is set
    fn set_cols_in_flight(&mut self, c: usize) -> PyResult<()> {
        self.api.set_cols_in_flight(c);
        self.olu = None;
        Ok(())
    }

    /// The tilted chart of one segment (#1153, notes/LOW_D_CONTINUE.md section 3): on [xa, xb], two consecutive
    /// nodes, the march runs in xi with x = xi + h(theta) beta(xi), beta = 16 s^2 (1 - s)^2, s = (xi - xa)/(xb - xa),
    /// outward or inward as the segment runs (an inward one when xa is at or past match_node). h and hp = dh/dtheta are
    /// given on the half grid as double-double (hi, lo), length M; on a mapped tau grid gp gives g'(s_j), length M, for
    /// the check that hp is h's derivative. mutate = 1 drops the chart's term omega x_theta, mutate = 2 (inward only)
    /// runs the segment's first step in x (the controls). With no arguments the tilt is cleared and every segment
    /// marches in x, bit for bit as before. Drops the stored LUs.
    #[pyo3(signature = (xa=None, xb=None, h_hi=None, h_lo=None, hp_hi=None, hp_lo=None, mutate=0, gp=None))]
    #[allow(clippy::too_many_arguments)]
    fn set_tilt(
        &mut self,
        xa: Option<f64>,
        xb: Option<f64>,
        h_hi: Option<Vec<f64>>,
        h_lo: Option<Vec<f64>>,
        hp_hi: Option<Vec<f64>>,
        hp_lo: Option<Vec<f64>>,
        mutate: u8,
        gp: Option<Vec<f64>>,
    ) -> PyResult<()> {
        let t = match (xa, xb, h_hi, h_lo, hp_hi, hp_lo) {
            (None, None, None, None, None, None) => None,
            (Some(xa), Some(xb), Some(hh), Some(hl), Some(qh), Some(ql)) => Some((xa, xb, hh, hl, qh, ql, mutate, gp)),
            _ => return Err(PyValueError::new_err("set_tilt: give all of xa, xb, h_hi, h_lo, hp_hi, hp_lo, or none")),
        };
        self.api.set_tilt(t).map_err(PyValueError::new_err)?;
        self.lu = None;
        self.mlu = None;
        self.qlu = None;
        self.olu = None;
        Ok(())
    }

    /// omega's 2 pi: 0 (the default) multidouble's DD::TWO_PI in every lane, 2 pi (1 + 9.53e-34); 1 2 pi rounded to
    /// the quad- and octo-double lanes' own precision (model::TWO_PI_PARTS; #1129). The f64 and double-double lanes
    /// read DD::TWO_PI either way.
    fn set_two_pi(&mut self, mode: u8) -> PyResult<()> {
        if mode > model::TWO_PI_LANE {
            return Err(PyValueError::new_err("mode must be 0 or 1"));
        }
        self.api.set_two_pi(mode);
        self.lu = None;
        self.mlu = None;
        self.qlu = None;
        self.olu = None;
        Ok(())
    }

    /// Form S's frozen horizon block (a solver made with kfreeze): 0 (the default) p's rows above kfreeze projected
    /// and pinned on p1's harmonics; 1 m's rows above kfreeze projected as well, pinned on m_h's (#1129)
    fn set_freeze_m(&mut self, mode: u8) -> PyResult<()> {
        if mode > model::FREEZE_M {
            return Err(PyValueError::new_err("mode must be 0 or 1"));
        }
        self.api.set_freeze_m(mode);
        self.lu = None;
        self.mlu = None;
        self.qlu = None;
        self.olu = None;
        Ok(())
    }

    /// form S's length 3M(K + 1) + 1: p1, c0 | node i: p, m, c | m_h | Delta
    #[getter]
    fn size_s(&self) -> usize {
        self.api.len_s()
    }

    /// form S's residual at z (2, 4 or 8 part arrays of length size_s: double-, quad- or octo-double), as that many
    /// part arrays
    #[pyo3(signature = (z, mutate=0))]
    fn residual_s<'py>(&mut self, py: Python<'py>, z: Vec<PyReadonlyArray1<'py, f64>>, mutate: u8) -> PyResult<Vec<A1<'py>>> {
        let n = self.api.len_s();
        let zs: Vec<&[f64]> = z.iter().map(|a| slice(a, "z")).collect::<PyResult<_>>()?;
        if zs.iter().any(|p| p.len() != n) {
            return Err(PyValueError::new_err(format!("each part must have length {n}")));
        }
        let (api, pool) = (&mut self.api, &self.pool);
        let f = py.detach(|| pool.install(|| api.residual_s(&zs, mutate))).map_err(PyValueError::new_err)?;
        Ok(f.into_iter().map(|v| arr(py, v)).collect())
    }

    /// form S's horizon series at the last node (p, m, c at x_l from z's m_h and Delta; 2, 4 or 8 part arrays of
    /// length size_s), as that many part arrays of 3M values: the residual's horizon block without the Taylor steps
    #[pyo3(signature = (z, mutate=0))]
    fn horizon_s<'py>(&mut self, py: Python<'py>, z: Vec<PyReadonlyArray1<'py, f64>>, mutate: u8) -> PyResult<Vec<A1<'py>>> {
        let n = self.api.len_s();
        let zs: Vec<&[f64]> = z.iter().map(|a| slice(a, "z")).collect::<PyResult<_>>()?;
        if zs.iter().any(|p| p.len() != n) {
            return Err(PyValueError::new_err(format!("each part must have length {n}")));
        }
        let (api, pool) = (&mut self.api, &self.pool);
        let f = py.detach(|| pool.install(|| api.horizon_s(&zs, mutate))).map_err(PyValueError::new_err)?;
        Ok(f.into_iter().map(|v| arr(py, v)).collect())
    }

    /// form S's exact Jacobian at z (2, 4 or 8 part arrays), as that many (L, L) arrays; tangents: the columns per
    /// evaluation, one evaluation forming the base series once for them (multidouble's Dun<n>, Qun<n>, Oun<n>): 1, 2, 4
    /// or 8 at 2 or 4 parts (1 when not given), 1 or 2 at 8 (the solver's set_octo_tangents, capped at 2, when not
    /// given); the same bits at any. More than one is refused with set_cols_in_flight
    #[pyo3(signature = (z, mutate=0, tangents=None))]
    fn jacobian_s<'py>(&mut self, py: Python<'py>, z: Vec<PyReadonlyArray1<'py, f64>>, mutate: u8, tangents: Option<usize>) -> PyResult<Vec<Bound<'py, PyArray2<f64>>>> {
        let tangents = tangents.unwrap_or(if z.len() == 8 { self.octo_tangents.min(2) } else { 1 });
        let n = self.api.len_s();
        let zs: Vec<&[f64]> = z.iter().map(|a| slice(a, "z")).collect::<PyResult<_>>()?;
        if zs.iter().any(|p| p.len() != n) {
            return Err(PyValueError::new_err(format!("each part must have length {n}")));
        }
        let (api, pool) = (&mut self.api, &self.pool);
        let (c, ld) = py.detach(|| pool.install(|| api.jacobian_s(&zs, mutate, tangents))).map_err(PyValueError::new_err)?;
        Ok(c.iter().map(|p| Array2::from_shape_fn((n, n), |(i, j)| p[j * ld + i]).into_pyarray(py)).collect())
    }

    /// One Newton step of form S at z (2, 4 or 8 part arrays): (dz's parts, F's parts, min |u_kk|, max |u_kk|). With
    /// eight parts the octo-double LU is kept for olu_solve (in form S's length). tangents: as jacobian_s's
    #[pyo3(signature = (z, mutate=0, tangents=None))]
    #[allow(clippy::type_complexity)]
    fn newton_s<'py>(
        &mut self,
        py: Python<'py>,
        z: Vec<PyReadonlyArray1<'py, f64>>,
        mutate: u8,
        tangents: Option<usize>,
    ) -> PyResult<(Vec<A1<'py>>, Vec<A1<'py>>, f64, f64)> {
        let tangents = tangents.unwrap_or(if z.len() == 8 { self.octo_tangents.min(2) } else { 1 });
        let n = self.api.len_s();
        let zs: Vec<&[f64]> = z.iter().map(|a| slice(a, "z")).collect::<PyResult<_>>()?;
        if zs.iter().any(|p| p.len() != n) {
            return Err(PyValueError::new_err(format!("each part must have length {n}")));
        }
        let (api, pool) = (&mut self.api, &self.pool);
        let (dz, f, (pmin, pmax), lu) = py.detach(|| pool.install(|| api.newton_s(&zs, mutate, tangents))).map_err(PyValueError::new_err)?;
        if let Some(lu) = lu {
            let bits: Vec<u64> = zs.iter().flat_map(|p| p.iter().map(|x| x.to_bits())).collect();
            let fo: O8 = std::array::from_fn(|q| f[q].clone());
            self.olu = Some(OctoLast { lu, z: bits, mutate, tangents, f: fo, keep_jacobian: false });
        }
        Ok((dz.into_iter().map(|v| arr(py, v)).collect(), f.into_iter().map(|v| arr(py, v)).collect(), pmin, pmax))
    }

    /// form S's mode matrix M(lam) at z (2, 4 or 8 part arrays of length size_s), Delta fixed and no phase row, as
    /// that many (size_s - 1, size_s - 1) arrays (form_s::mode_matrix_s_in)
    fn mode_matrix_s<'py>(&mut self, py: Python<'py>, z: Vec<PyReadonlyArray1<'py, f64>>, lam_hi: f64, lam_lo: f64) -> PyResult<Vec<Bound<'py, PyArray2<f64>>>> {
        let n = self.api.len_s() - 1;
        let zs: Vec<&[f64]> = z.iter().map(|a| slice(a, "z")).collect::<PyResult<_>>()?;
        let (api, pool) = (&mut self.api, &self.pool);
        let lam = DD::new(lam_hi, lam_lo);
        let (c, ld) = py.detach(|| pool.install(|| api.mode_matrix_s(&zs, lam))).map_err(PyValueError::new_err)?;
        Ok(c.iter().map(|p| Array2::from_shape_fn((n, n), |(i, j)| p[j * ld + i]).into_pyarray(py)).collect())
    }

    /// (sign, ln|det M(lam)|, min and max |u_kk|) of mode_matrix_s at z, two or four part arrays (form_s::mode_det_s).
    /// mutate: form_s::FS_MUT_SLAVE_RATE (a control)
    #[pyo3(signature = (z, lam_hi, lam_lo, mutate=0))]
    fn mode_det_s(&mut self, py: Python<'_>, z: Vec<PyReadonlyArray1<'_, f64>>, lam_hi: f64, lam_lo: f64, mutate: u8) -> PyResult<(f64, f64, f64, f64)> {
        let zs: Vec<&[f64]> = z.iter().map(|a| slice(a, "z")).collect::<PyResult<_>>()?;
        let (api, pool) = (&mut self.api, &self.pool);
        let lam = DD::new(lam_hi, lam_lo);
        py.detach(|| pool.install(|| api.mode_det_s(&zs, lam, mutate))).map_err(PyValueError::new_err)
    }

    /// x with J x = b (J^T x = b with transpose) by the octo-double LU of the last newton_o, refined as its step was
    /// (multidouble's Octo solves: NaN where the solve failed); b a sequence of eight part arrays (each entry
    /// renormalized), x their tuple
    #[pyo3(signature = (b, transpose=false))]
    fn olu_solve<'py>(&self, py: Python<'py>, b: Vec<PyReadonlyArray1<'py, f64>>, transpose: bool) -> PyResult<T8<'py>> {
        let lu = self.olu.as_ref().map(|o| &o.lu).ok_or_else(|| PyValueError::new_err("no octo-double LU (call newton_o first)"))?;
        let b = parts8(&b, lu.n)?;
        let mut x: Vec<OD> = (0..lu.n).map(|i| OD::new(std::array::from_fn(|q| b[q][i]))).collect();
        py.detach(|| {
            if transpose {
                <Octo as TransposeSolve<Native>>::lu_solve_t(lu, &mut x)
            } else {
                <Octo as Precision<Native>>::lu_solve(lu, &mut x)
            }
        });
        Ok(arr8(py, od_parts(&x)))
    }

    /// The block J[rows, cols] of the exact Jacobian at z, two, four or eight part arrays (double-, quad- or octo-double):
    /// bit for bit those entries of jacobian, jacobian_q or jacobian_o at z, formed from only the column tasks that
    /// reach them (jac_sub::jacobian_sub_in). Returns as many (len(rows), len(cols)) arrays as z has parts. rows, cols:
    /// sequences of indices, in any order, repeats allowed. A solver with frozen rows (kfreeze) is refused. Four parts
    /// at M = 32 and 48 only, eight at M = 32. mutate: Ctx::mutate for the call, as jacobian_q's and jacobian_o's.
    #[pyo3(signature = (z, rows, cols, mutate=0))]
    fn jacobian_sub<'py>(
        &mut self,
        py: Python<'py>,
        z: Vec<PyReadonlyArray1<'py, f64>>,
        rows: Vec<usize>,
        cols: Vec<usize>,
        mutate: u8,
    ) -> PyResult<Vec<Bound<'py, PyArray2<f64>>>> {
        let n = self.api.len();
        let zs: Vec<&[f64]> = z.iter().map(|a| slice(a, "z")).collect::<PyResult<_>>()?;
        if zs.iter().any(|p| p.len() != n) {
            return Err(PyValueError::new_err(format!("each part must have length {n}")));
        }
        let (api, pool) = (&mut self.api, &self.pool);
        let c = py.detach(|| pool.install(|| api.jacobian_sub(&zs, &rows, &cols, mutate))).map_err(PyValueError::new_err)?;
        let (nr, nc) = (rows.len(), cols.len());
        c.into_iter()
            .map(|p| Array2::from_shape_vec((nr, nc), p).map(|a| a.into_pyarray(py)).map_err(|e| PyValueError::new_err(e.to_string())))
            .collect()
    }

    /// The rows F[rows] of the residual at z, two, four or eight part arrays (double-, quad- or octo-double): bit for
    /// bit those entries of residual, residual_q or residual_o at z, formed from only the blocks that hold them
    /// (jac_sub::residual_sub_in), so that the re-seed's rung skips the centre series. Returns as many arrays of
    /// len(rows) as z has parts. rows: a sequence of indices, in any order, repeats allowed. A solver with frozen rows
    /// (kfreeze) is refused. Four parts at M = 32 and 48 only, eight at M = 32. mutate: Ctx::mutate for the call.
    #[pyo3(signature = (z, rows, mutate=0))]
    fn residual_sub<'py>(
        &mut self,
        py: Python<'py>,
        z: Vec<PyReadonlyArray1<'py, f64>>,
        rows: Vec<usize>,
        mutate: u8,
    ) -> PyResult<Vec<Bound<'py, PyArray1<f64>>>> {
        let n = self.api.len();
        let zs: Vec<&[f64]> = z.iter().map(|a| slice(a, "z")).collect::<PyResult<_>>()?;
        if zs.iter().any(|p| p.len() != n) {
            return Err(PyValueError::new_err(format!("each part must have length {n}")));
        }
        let (api, pool) = (&mut self.api, &self.pool);
        let f = py.detach(|| pool.install(|| api.residual_sub(&zs, &rows, mutate))).map_err(PyValueError::new_err)?;
        Ok(f.into_iter().map(|p| p.into_pyarray(py)).collect())
    }

    /// Mode matrix M(lam) (Delta fixed, no phase row) as two (L-1, L-1) arrays.
    fn mode_matrix<'py>(
        &mut self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        lam_hi: f64,
        lam_lo: f64,
    ) -> PyResult<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<f64>>)> {
        self.dense_ok("mode_matrix")?;
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        let (api, pool) = (&mut self.api, &self.pool);
        let n = api.len() - 1;
        let lam = DD::new(lam_hi, lam_lo);
        let (mh, ml, ld) = py.detach(|| pool.install(|| api.mode_matrix(h, l, lam))).map_err(PyValueError::new_err)?;
        let to2 = |v: Vec<f64>| {
            let mut a = Array2::<f64>::zeros((n, n));
            for c in 0..n {
                for r in 0..n {
                    a[[r, c]] = v[c * ld + r];
                }
            }
            a
        };
        Ok((to2(mh).into_pyarray(py), to2(ml).into_pyarray(py)))
    }

    /// The mode matrix M(lam) in octo-double at the complex growth rate lam = lam_re + i lam_im, each a double-double
    /// (hi, lo) pair taken as it is (model::mode_matrix_c_in at `Octo`, the complex tangent on `Oun<2>` lanes), at the
    /// eight-part state z: (Re, Im), each a list of its eight parts as (L-1, L-1) arrays. At a real rate Re is the
    /// real-rate octo-double matrix bit for bit and Im is zero. M = 32 and 48.
    #[pyo3(signature = (z, lam_re, lam_im, mutate=0))]
    #[allow(clippy::type_complexity)]
    fn mode_matrix_o<'py>(
        &mut self,
        py: Python<'py>,
        z: Vec<PyReadonlyArray1<'py, f64>>,
        lam_re: (f64, f64),
        lam_im: (f64, f64),
        mutate: u8,
    ) -> PyResult<(Vec<Bound<'py, PyArray2<f64>>>, Vec<Bound<'py, PyArray2<f64>>>)> {
        self.dense_ok("mode_matrix_o")?;
        let n = self.api.len() - 1;
        let z = parts8(&z, self.api.len())?;
        let (re, im) = (DD::new(lam_re.0, lam_re.1), DD::new(lam_im.0, lam_im.1));
        let (api, pool) = (&mut self.api, &self.pool);
        let (mr, mi, ld) = py.detach(|| pool.install(|| api.mode_matrix_o(z, re, im, mutate))).map_err(PyValueError::new_err)?;
        let to2 = |c: O8| -> Vec<Bound<'py, PyArray2<f64>>> { c.iter().map(|p| Array2::from_shape_fn((n, n), |(i, j)| p[j * ld + i]).into_pyarray(py)).collect() };
        Ok((to2(mr), to2(mi)))
    }

    /// x = M(lam)^-1 b in octo-double at the complex growth rate lam (as mode_matrix_o's) for each right-hand side b of
    /// bs, by one LU with partial pivoting of M's real form [[Re, -Im], [Im, Re]] (model::mode_lu_o): b and x are
    /// octo-double vectors of 2(L-1) values, the real parts and then the imaginary ones, each a list of its eight part
    /// arrays. Returns (xs, min |u_kk|, max |u_kk|). M = 32 and 48.
    #[pyo3(signature = (z, lam_re, lam_im, bs, mutate=0))]
    #[allow(clippy::type_complexity)]
    fn mode_solve_o<'py>(
        &mut self,
        py: Python<'py>,
        z: Vec<PyReadonlyArray1<'py, f64>>,
        lam_re: (f64, f64),
        lam_im: (f64, f64),
        bs: Vec<Vec<PyReadonlyArray1<'py, f64>>>,
        mutate: u8,
    ) -> PyResult<(Vec<T8<'py>>, f64, f64)> {
        self.dense_ok("mode_solve_o")?;
        let n2 = 2 * (self.api.len() - 1);
        let z = parts8(&z, self.api.len())?;
        let bs: Vec<Vec<OD>> = bs
            .iter()
            .map(|b| parts8(b, n2).map(|p| (0..n2).map(|i| OD { x: std::array::from_fn(|q| p[q][i]) }).collect()))
            .collect::<PyResult<_>>()?;
        let (re, im) = (DD::new(lam_re.0, lam_re.1), DD::new(lam_im.0, lam_im.1));
        let (api, pool) = (&mut self.api, &self.pool);
        let (xs, (pmin, pmax)) = py.detach(|| pool.install(|| api.mode_solve_o(z, re, im, bs, mutate))).map_err(PyValueError::new_err)?;
        Ok((xs.iter().map(|x| arr8(py, od_parts(x))).collect(), pmin, pmax))
    }

    /// det M(lam) by double-double LU: (sign, ln|det|, min |u_kk|, max |u_kk|). Its sign changes at the growth rate of
    /// an unstable mode; the critical exponent is gamma = 1/lam.
    fn mode_det(&mut self, py: Python<'_>, zh: PyReadonlyArray1<'_, f64>, zl: PyReadonlyArray1<'_, f64>, lam_hi: f64, lam_lo: f64) -> PyResult<(f64, f64, f64, f64)> {
        self.dense_ok("mode_det")?;
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        let (api, pool) = (&mut self.api, &self.pool);
        let n = api.len() - 1;
        let lam = DD::new(lam_hi, lam_lo);
        let r = py
            .detach(|| {
                pool.install(|| -> Result<_, String> {
                    let (mh, ml, ld) = api.mode_matrix(h, l, lam)?;
                    let lu = DDLu::factor(n, ld, mh, ml, true)?;
                    let (s, la) = lu.logdet();
                    let (pmin, pmax) = lu.pivot_range();
                    Ok((s, la, pmin, pmax))
                })
            })
            .map_err(PyValueError::new_err)?;
        Ok(r)
    }

    /// M(lam) v without the matrix (model::mode_jvp, multishoot's mode_jvp: one dual pass per block at the rate): v of
    /// length L (its Delta entry is not read), the L - 1 rows as (hi, lo). It equals mode_matrix(lam) @ v to
    /// double-double's rounding.
    #[allow(clippy::too_many_arguments)]
    fn mode_jvp<'py>(
        &mut self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        vh: PyReadonlyArray1<'py, f64>,
        vl: PyReadonlyArray1<'py, f64>,
        lam_hi: f64,
        lam_lo: f64,
    ) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        let (a, b) = (slice(&vh, "vh")?, slice(&vl, "vl")?);
        let (api, pool) = (&mut self.api, &self.pool);
        let lam = DD::new(lam_hi, lam_lo);
        let (yh, yl) = py.detach(|| pool.install(|| api.mode_jvp(h, l, a, b, lam))).map_err(PyValueError::new_err)?;
        Ok((arr(py, yh), arr(py, yl)))
    }

    /// The mode matrix at lam factored and kept for mode_lu_solve: (sign, ln|det|, min and max |u_kk|). storage
    /// "dense": in double-double (DDLu), formed from real tangents (mode_matrix's real part bit for bit, in half the
    /// memory), with mode_det's values. "block": in block storage (model::mode_staircase), its entries rounded to f64,
    /// without the dense matrix and its M limit; sign 0 and ln|det| NaN (not formed). A later mode_lu replaces it; a
    /// change of the problem drops it.
    #[pyo3(signature = (zh, zl, lam_hi, lam_lo, storage="dense"))]
    fn mode_lu(
        &mut self,
        py: Python<'_>,
        zh: PyReadonlyArray1<'_, f64>,
        zl: PyReadonlyArray1<'_, f64>,
        lam_hi: f64,
        lam_lo: f64,
        storage: &str,
    ) -> PyResult<(f64, f64, f64, f64)> {
        let block = match storage {
            "dense" => false,
            "block" => true,
            s => return Err(PyValueError::new_err(format!("mode_lu: storage {s:?} (dense or block)"))),
        };
        if !block {
            self.dense_ok("mode_lu")?;
        }
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        let (api, pool) = (&mut self.api, &self.pool);
        let n = api.len() - 1;
        let lam = DD::new(lam_hi, lam_lo);
        let lu = py
            .detach(|| {
                pool.install(|| -> Result<Lu, String> {
                    if block {
                        return Ok(Lu::Staircase(api.mode_staircase(h, l, lam)?));
                    }
                    let (mh, ml, ld) = api.mode_matrix_real(h, l, lam)?;
                    Ok(Lu::Dense(DDLu::factor(n, ld, mh, ml, true)?))
                })
            })
            .map_err(PyValueError::new_err)?;
        let (sg, la) = match &lu {
            Lu::Dense(d) => d.logdet(),
            Lu::Staircase(_) => (0.0, f64::NAN),
        };
        let (pmin, pmax) = lu.pivot_range();
        self.mlu = Some((lu, lam, n));
        Ok((sg, la, pmin, pmax))
    }

    /// x = M(lam)^-1 b, or M(lam)^-T b with transpose, by the LU of the last mode_lu at its rate lam: b of length L - 1,
    /// x as (hi, lo), in double-double arithmetic on the stored factors (f64 entries in block storage)
    #[pyo3(signature = (bh, bl, transpose=false))]
    fn mode_lu_solve<'py>(
        &self,
        py: Python<'py>,
        bh: PyReadonlyArray1<'py, f64>,
        bl: PyReadonlyArray1<'py, f64>,
        transpose: bool,
    ) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
        let (lu, _, n) = self.mlu.as_ref().ok_or_else(|| PyValueError::new_err("mode_lu_solve: no mode_lu stored"))?;
        let n = *n;
        let (h, l) = (slice(&bh, "bh")?, slice(&bl, "bl")?);
        if h.len() != n || l.len() != n {
            return Err(PyValueError::new_err(format!("mode_lu_solve: b must have length {n}")));
        }
        // block storage holds the globals by unit rows: (b, 0) in, the first n entries out
        let mut b: Vec<DD> = h.iter().zip(l).map(|(&a, &c)| DD::new(a, c)).collect();
        b.resize(lu.n(), DD::ZERO);
        let pool = &self.pool;
        py.detach(|| pool.install(|| if transpose { lu.solve_t(&mut b) } else { lu.solve(&mut b) }));
        b.truncate(n);
        Ok((arr(py, b.iter().map(|d| d.hi).collect()), arr(py, b.iter().map(|d| d.lo).collect())))
    }

    /// The damped Newton loop of driver.newton_solve with the exact Jacobian (jac "dd") or the f64 one (jac "f64",
    /// "f64h"), run by multisolver's Armijo rule (newton_with_source): each step the residual at z, the Jacobian and
    /// its LU as newton forms them (mixed: as newton_mixed does with these options, horizon_dd included), trials z +
    /// lam dz for lam = 1, 1/2, ..., 2^-max_halvings until driver.rnorm of F falls to (1 - armijo lam) of its value at
    /// z (rnorm_dd, the same bits), and the run ends when max |F| < tol at a step's start, at it_max steps, when no
    /// trial passes, or when observe stops it. A mixed step that no trial passes is taken again from z with newton's
    /// LU, or with retry_dd4 with newton_mixed's at tangents=4 and dd_base=True, and fails only if that one does too.
    /// jac_mutate applies to the f64 steps only: neither retry's Jacobian carries it.
    /// gcr=(max_products, step_tol, confirm) (mixed only; jac "f64g", "f64hg"): each mixed step's LU is refined by
    /// multisolver's gcr (coefficients in f64, nu 0.9) on the exact products J v of Solver.jvp(cut=cut), driver.
    /// gmres_refine's loop; the retries are not. jvp_mutate: model::JVP_MUT_* for those products (a control).
    /// basis: an (L, w) array whose columns are orthonormal f64 directions; every correction then has its components
    /// along them removed in double-double (multisolver's subspace::Deflated), so the steps never move z along them.
    /// observe(it, F, F_new, lam, max |dz|, dz hi, dz lo, Delta, (pmin, pmax), (t_res, t_jac, t_lu, t_solve), fresh,
    /// (products, converged, changes, t_prod[, rnorm_new])) is called after each step taken (dz's last entry, Delta z's
    /// last entry after the step; fresh: the step took the retry's LU, or newton's; the last tuple: the products J v
    /// the step formed, whether its last correction loop converged, that loop's relative changes, the products'
    /// seconds, and with a basis only driver.rnorm of F at the new iterate) and returns True to go on, False to stop, or "dd" to go on
    /// with newton's LU for the remaining steps. Returns (zh, zl, stop, steps, max |F| at the end), stop one of "tol", "max_iter",
    /// "no_decrease", "not_finite" and "observer". The last LU formed is kept for chord, lu_solve and lu_solve_t; at
    /// "tol" none was formed at z, so newton(z) or newton_mixed(z) gives the converged point's step and LU as the
    /// Python loop does.
    #[pyo3(signature = (zh, zl, tol, it_max, max_halvings=10, armijo=1e-4, observe=None, mixed=false, tangents=4,
                        dd_base=false, lu="f64", block=None, block_mutate=0, jac_mutate=0, horizon_dd=0, retry_dd4=false,
                        gcr=None, cut=true, jvp_mutate=0, basis=None))]
    #[allow(clippy::too_many_arguments)]
    fn newton_loop<'py>(
        &mut self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        tol: f64,
        it_max: usize,
        max_halvings: usize,
        armijo: f64,
        observe: Option<Py<PyAny>>,
        mixed: bool,
        tangents: usize,
        dd_base: bool,
        lu: &str,
        block: Option<bool>,
        block_mutate: u8,
        jac_mutate: u8,
        horizon_dd: u8,
        retry_dd4: bool,
        gcr: Option<(usize, f64, usize)>,
        cut: bool,
        jvp_mutate: u8,
        basis: Option<PyReadonlyArray2<'py, f64>>,
    ) -> PyResult<(A1<'py>, A1<'py>, &'static str, usize, f64)> {
        let basis: Option<Vec<Vec<f64>>> = match basis {
            Some(b) => {
                let b = b.as_array();
                if b.nrows() != self.api.len() {
                    return Err(PyValueError::new_err(format!("basis must have {} rows", self.api.len())));
                }
                Some((0..b.ncols()).map(|j| b.column(j).to_vec()).collect())
            }
            None => None,
        };
        let lu_f64 = match lu {
            "f64" => true,
            "dd" => false,
            _ => return Err(PyValueError::new_err("lu must be \"f64\" or \"dd\"")),
        };
        let block = block.unwrap_or(self.api.m() > dense_m_max());
        if mixed && block && !lu_f64 {
            return Err(PyValueError::new_err("block storage factors in f64 only (lu=\"f64\")"));
        }
        if gcr.is_some() && !mixed {
            return Err(PyValueError::new_err("gcr refines the mixed steps only (mixed=True)"));
        }
        let gopts = gcr.map(|(max_products, step_tol, confirm)| GcrOpts { max_products, step_tol, confirm, coef: Coef::F64, nu: 0.9 });
        // newton's LU and newton_mixed's dense one: block storage alone runs above the dense limit
        if !(mixed && block) {
            self.dense_ok("newton_loop")?;
        }
        let how = mixed.then_some(MixedHow {
            how: F64Jac { tangents, dd_base, hdd: horizon_dd },
            lu_f64,
            block,
            block_mutate,
            jac_mutate,
            retry_dd4,
        });
        let mut z = vec![slice(&zh, "zh")?.to_vec(), slice(&zl, "zl")?.to_vec()];
        let (api, pool) = (&mut self.api, &self.pool);
        let n = api.len();
        // max |F| < tol as the Python loop tests it: multisolver stops at max |F| <= its tol. No floor rule: it would
        // try the f64 LU's full step alone, where the Python loop halves it.
        let opts = NewtonOpts {
            tol: if tol > 0.0 { tol.next_down() } else { tol },
            max_iter: it_max,
            max_halvings,
            armijo,
            damping: Damping::Armijo,
            floor_cut: 0.0,
            par: true,
            ..Default::default()
        };
        let res = py.detach(|| {
            pool.install(|| {
                let cell = RefCell::new(api.as_mut());
                let pr = ApiDD { api: &cell, t_res: Cell::new(0.0), cut, t_prod: Cell::new(0.0), products: Cell::new(0), jvp_mutate };
                let last: RefCell<Option<Rc<StepF>>> = RefCell::new(None);
                let refused: RefCell<Option<GcrInfo>> = RefCell::new(None);
                let exact = Cell::new(false);
                let failed: RefCell<Option<PyErr>> = RefCell::new(None);
                let mut src = LoopSrc {
                    api: &cell,
                    mixed: how,
                    gcr: gopts.map(|o| (&pr, o)),
                    exact: &exact,
                    retry: false,
                    last: &last,
                    refused: &refused,
                };
                let merit = |f: &[DD]| rnorm_dd(f);
                // with a basis the observer's last tuple also carries the new iterate's rnorm (the deflated phases'
                // stall rule); without one it keeps its four entries
                let with_basis = basis.is_some();
                let mut obs = |ev: &StepEvent<Double>| -> bool {
                    let Some(cb) = observe.as_ref() else {
                        return true;
                    };
                    let (piv, tm, info) = match last.borrow().as_deref() {
                        Some(sf) => {
                            let f = sf.lu();
                            // the step's own loop, else that of the step refused before its retry
                            let info = match sf {
                                StepF::Gcr(g) => Some(g.last.borrow().clone()),
                                StepF::Lu(_) => refused.borrow().clone(),
                            };
                            (f.lu.pivot_range(), [pr.t_res.get(), f.t_jac, f.t_lu, f.t_solve.get()], info)
                        }
                        None => ((f64::NAN, f64::NAN), [pr.t_res.get(), 0.0, 0.0, 0.0], None),
                    };
                    refused.borrow_mut().take();
                    let (conv, changes) = info.map_or((true, vec![]), |i| (i.converged, i.changes));
                    let g4 = (pr.products.replace(0), conv, changes, pr.t_prod.replace(0.0));
                    let rn = with_basis.then(|| rnorm_dd(ev.f));
                    pr.t_res.set(0.0);
                    // driver.dd_norm(dh, dl): max |dh + dl| in f64, NaN when any is
                    let dzmax = ev.dz.iter().map(|v| (v.hi + v.lo).abs()).fold(0.0, multisolver::prec::nan_max);
                    let dl = ev.dz[n - 1];
                    Python::attach(|py| {
                        let g = match rn {
                            Some(r) => (g4.0, g4.1, g4.2, g4.3, r).into_pyobject(py).map(|t| t.into_any()),
                            None => g4.into_pyobject(py).map(|t| t.into_any()),
                        };
                        let word = g.and_then(|g| {
                            let args = (ev.it, ev.fnorm, ev.fnorm_new, ev.lam, dzmax, dl.hi, dl.lo, ev.z[0][n - 1], piv, (tm[0], tm[1], tm[2], tm[3]), ev.fresh, g);
                            cb.call1(py, args)
                        });
                        let word = word.and_then(|r| {
                            let r = r.bind(py);
                            if let Ok(go) = r.extract::<bool>() {
                                return Ok(go);
                            }
                            match r.extract::<String>() {
                                Ok(w) if w == "dd" => {
                                    exact.set(true);
                                    Ok(true)
                                }
                                _ => Err(PyValueError::new_err("newton_loop: observe must return True, False or \"dd\"")),
                            }
                        });
                        word.unwrap_or_else(|e| {
                            *failed.borrow_mut() = Some(e);
                            false
                        })
                    })
                };
                let hooks = Hooks { merit: Some(&merit), observe: Some(&mut obs) };
                let rep = match &basis {
                    Some(b) => newton_with_source::<Double, _, _>(&pr, &mut z, &opts, &mut DeflSrc { inner: &mut src, basis: b }, hooks),
                    None => newton_with_source::<Double, _, _>(&pr, &mut z, &opts, &mut src, hooks),
                };
                // the loop's own handles are gone with it
                drop(src);
                let last = last.take().map(|f| {
                    let lu = match Rc::try_unwrap(f).map_err(|_| "newton_loop: the last factors are still shared")? {
                        StepF::Lu(lu) => lu,
                        StepF::Gcr(g) => g.inner,
                    };
                    Rc::try_unwrap(lu).map_err(|_| "newton_loop: the last LU is still shared")
                });
                (rep, last, failed.take())
            })
        });
        let (rep, last, failed) = res;
        if let Some(e) = failed {
            return Err(e);
        }
        let rep = rep.map_err(PyValueError::new_err)?;
        if let Some(f) = last {
            let f = f.map_err(PyValueError::new_err)?;
            self.last_t = [0.0, f.t_jac, f.t_lu, f.t_solve.get()];
            self.lu = Some(f.lu);
        }
        let steps = rep.scale.len();
        let stop = match rep.stop {
            // the Python loop tests max |F| only at a step's start: one reached after the last step is not seen
            Stop::Tol if steps < it_max => "tol",
            Stop::Tol | Stop::MaxIter => "max_iter",
            Stop::NoDecrease => "no_decrease",
            Stop::NotFinite => "not_finite",
            Stop::Observer => "observer",
            s => return Err(PyValueError::new_err(format!("newton_loop: unexpected stop {s:?}"))),
        };
        let fend = rep.fnorm.last().copied().unwrap_or(f64::NAN);
        let [h, l] = <[Vec<f64>; 2]>::try_from(z).map_err(|_| PyValueError::new_err("newton_loop: two parts"))?;
        Ok((arr(py, h), arr(py, l), stop, steps, fend))
    }

    /// Newton's method through a ladder of precisions (multisolver's ladder::newton_ladder) from the state z, a list
    /// of 2, 4 or 8 part arrays. Each stage (res, jac, solve, max_iter, chord) runs the damped loop with the state and
    /// its residual in res parts (2, 4 or 8: residual, residual_q, residual_o), the exact Jacobian formed in jac parts
    /// at the state's leading parts (jacobian, jacobian_q, jacobian_o) and factored in solve ("f64", "dd", "qd" or
    /// "od"), at most max_iter steps, and with chord the factors in hand kept until a step gains too little. Each
    /// stage that does not converge hands its state to the next. damping: "correction" (Deuflhard's error-oriented
    /// rule), "armijo" (the first lam = 1, 1/2, ..., 2^-max_halvings at which the residual's 2-norm falls to (1 -
    /// armijo lam) of its value) or "residual" (halving while max |F| does not fall). floor_cut > 0 turns the floor
    /// rule on: a full step of max |dz| <= floor_dz that cuts max |F| by less ends a stage at its precision's floor.
    /// mutate is Ctx::mutate for the quad- and octo-double calls, as newton_q and newton_o take it; tangents the
    /// octo-double Jacobian's columns per evaluation (set_octo_tangents's when not given). Quad-double stages run for
    /// M = 32 and 48 only, octo-double ones for M = 32 only. No LU is kept. Returns (z, converged, jacobians, stages):
    /// z the last stage's parts, jacobians the Jacobians formed, and one record per stage run, ((res, jac, solve,
    /// max_iter, chord), (stop, cut, dz, row), fnorm, lam, theta, dz_bar): stop one of "tol", "tol_dz", "floor" (with
    /// the cut and max |dz| of its step), "refused", "not_finite" (with the row), "no_decrease" and "max_iter"; fnorm
    /// max |F| before each step and at the end; lam each step's; theta and dz_bar the correction rule's contraction
    /// and simplified correction per step (empty with the other rules; with "own", dz_bar holds each accepted trial's
    /// own correction). damping "own" is the trial's own correction rule: a trial is accepted when the Newton correction
    /// there, with factors formed there, is smaller than dz in the max norm, or when its max |F| <= tol; tol_dz then
    /// ends a stage converged at an iterate whose correction is at most tol_dz. basis, an (L, w) array, removes its
    /// directions from every correction of the stages listed in basis_stages, each a stage of 4, 4, qd or 8, 8, od
    /// (subspace::Deflated over the factors of jacobian_q or jacobian_o, the directions removed in the stage's
    /// precision). stall, (stage, ratio) pairs, ends that stage after a step that leaves max |F| above ratio times its
    /// value before the step; the next stage goes on from there. offset, 2 to 8 part arrays c: every residual is F - c
    /// (a pinned system's, octo_corrector.PinnedO's), the Jacobian unchanged. Also returns one record per step taken,
    /// (stage, step, max |F| before, after, lam, max |dz|, fresh, Delta's leading two parts after).
    #[pyo3(signature = (z, stages, tol, tol_dz=0.0, floor_cut=0.0, floor_dz=1e-12, max_halvings=10, damping="correction",
                        armijo=1e-4, lambda0=1.0, mutate=0, tangents=None, basis=None, basis_stages=vec![],
                        stall=vec![], offset=None))]
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    fn newton_ladder<'py>(
        &mut self,
        py: Python<'py>,
        z: Vec<PyReadonlyArray1<'py, f64>>,
        stages: Vec<(usize, usize, String, usize, bool)>,
        tol: f64,
        tol_dz: f64,
        floor_cut: f64,
        floor_dz: f64,
        max_halvings: usize,
        damping: &str,
        armijo: f64,
        lambda0: f64,
        mutate: u8,
        tangents: Option<usize>,
        basis: Option<PyReadonlyArray2<'py, f64>>,
        basis_stages: Vec<usize>,
        stall: Vec<(usize, f64)>,
        offset: Option<Vec<PyReadonlyArray1<'py, f64>>>,
    ) -> PyResult<(Vec<A1<'py>>, bool, usize, Vec<StageRec>, Vec<LadderRec>)> {
        self.dense_ok("newton_ladder")?;
        let n = self.api.len();
        if !matches!(z.len(), 2 | 4 | 8) {
            return Err(PyValueError::new_err(format!("newton_ladder: z is 2, 4 or 8 part arrays, not {}", z.len())));
        }
        let mut zs = Vec::with_capacity(z.len());
        for p in &z {
            let s = slice(p, "z")?;
            if s.len() != n {
                return Err(PyValueError::new_err(format!("each part must have length {n}")));
            }
            zs.push(s.to_vec());
        }
        let mut st = Vec::with_capacity(stages.len());
        let mut back = Vec::with_capacity(stages.len());
        for (res, jac, solve, max_iter, chord) in &stages {
            let (s, name) = match solve.as_str() {
                "f64" => (LSolve::F64, "f64"),
                "dd" => (LSolve::Double, "dd"),
                "qd" => (LSolve::Quad, "qd"),
                "od" => (LSolve::Octo, "od"),
                _ => return Err(PyValueError::new_err(format!("newton_ladder: solve is f64, dd, qd or od, not {solve:?}"))),
            };
            st.push(Stage { res: ladder_prec(*res)?, jac: ladder_prec(*jac)?, solve: s, max_iter: *max_iter, chord: *chord });
            back.push((*res, *jac, name, *max_iter, *chord));
        }
        let damping = match damping {
            "correction" => Damping::Correction,
            "armijo" => Damping::Armijo,
            "residual" => Damping::Residual,
            "own" => Damping::Own,
            _ => return Err(PyValueError::new_err(format!("newton_ladder: damping is correction, armijo, residual or own, not {damping:?}"))),
        };
        // the basis's columns, each of length L
        let cols: Option<Vec<Vec<f64>>> = match &basis {
            Some(b) => {
                let a = b.as_array();
                if a.nrows() != n {
                    return Err(PyValueError::new_err(format!("newton_ladder: basis must have {n} rows, not {}", a.nrows())));
                }
                Some((0..a.ncols()).map(|j| a.column(j).to_vec()).collect())
            }
            None => None,
        };
        let offset: Option<Vec<Vec<f64>>> = match &offset {
            Some(c) => {
                if !(2..=8).contains(&c.len()) {
                    return Err(PyValueError::new_err(format!("newton_ladder: offset is 2 to 8 part arrays, not {}", c.len())));
                }
                let mut o = Vec::with_capacity(c.len());
                for p in c {
                    let s = slice(p, "offset")?;
                    if s.len() != n {
                        return Err(PyValueError::new_err(format!("each offset part must have length {n}")));
                    }
                    o.push(s.to_vec());
                }
                Some(o)
            }
            None => None,
        };
        for &k in &basis_stages {
            let ok = st.get(k).is_some_and(|s| {
                matches!((s.res, s.jac, s.solve), (Prec::Quad, Prec::Quad, LSolve::Quad) | (Prec::Octo, Prec::Octo, LSolve::Octo))
            });
            if cols.is_none() || !ok {
                return Err(PyValueError::new_err(format!("newton_ladder: basis stage {k} needs a basis and a stage of 4, 4, qd or 8, 8, od")));
            }
        }
        let octo: Vec<bool> = st.iter().map(|s| s.solve == LSolve::Octo).collect();
        // max_iter is each stage's own
        let opts = NewtonOpts { tol, tol_dz, floor_cut, floor_dz, max_iter: 0, max_halvings, lambda0, armijo, damping, par: true, ..Default::default() };
        let tangents = tangents.unwrap_or(self.octo_tangents);
        let (api, pool) = (&mut self.api, &self.pool);
        let mut steps: Vec<LadderRec> = Vec::new();
        let rep = py
            .detach(|| {
                pool.install(|| {
                    let cell = RefCell::new(api.as_mut());
                    let pr = ApiLadder { api: &cell, mutate, tangents, offset: offset.as_deref() };
                    // the basis stages' factors: the LU of jacobian_q or jacobian_o with the basis removed from its solves
                    let mut fac = |s: usize, z: &[&[f64]]| -> Result<Option<(BasisLu, bool)>, String> {
                        let Some(b) = cols.as_ref().filter(|_| basis_stages.contains(&s)) else { return Ok(None) };
                        let f = if octo[s] {
                            let (c, ld) = Problem::<Octo>::jacobian(&pr, z, true)?;
                            BasisLu::Octo(Box::new(Deflated { inner: FactorsIn::<Octo>::factor(n, ld, c, true)?, basis: b.clone() }))
                        } else {
                            let (c, ld) = Problem::<Quad>::jacobian(&pr, z, true)?;
                            BasisLu::Quad(Deflated { inner: FactorsIn::<Quad>::factor(n, ld, c, true)?, basis: b.clone() })
                        };
                        Ok(Some((f, true)))
                    };
                    let mut obs = |e: &LadderStep| {
                        steps.push((e.stage, e.it, e.fnorm, e.fnorm_new, e.lam, e.dz, e.fresh, e.z[0][n - 1], e.z.get(1).map_or(0.0, |l| l[n - 1])));
                        !stall.iter().any(|&(k, r)| k == e.stage && e.fnorm_new > r * e.fnorm)
                    };
                    let hooks = LadderHooks { factors: Some(&mut fac), observe: Some(&mut obs) };
                    newton_ladder_with(&pr, &mut zs, &st, &opts, hooks)
                })
            })
            .map_err(PyValueError::new_err)?;
        let recs = rep
            .stages
            .into_iter()
            .zip(back)
            .map(|((_, r), b)| {
                let (stop, cut, dz) = stop_name(r.stop);
                (b, (stop, cut, dz, r.non_finite_row), r.fnorm, r.scale, r.theta, r.dz_bar)
            })
            .collect();
        Ok((zs.into_iter().map(|p| arr(py, p)).collect(), rep.converged, rep.jacobians, recs, steps))
    }

    /// Newton step: residual F, exact Jacobian J, its LU (kept for chord steps), dz = -J^-1 F.
    /// Returns (dz_hi, dz_lo, F_hi, F_lo, min |u_kk|, max |u_kk|).
    #[allow(clippy::type_complexity)]
    fn newton<'py>(
        &mut self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>, f64, f64)> {
        self.dense_ok("newton")?;
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        let (api, pool) = (&self.api, &self.pool);
        let n = api.len();
        let res = py.detach(|| {
            pool.install(|| -> Result<_, String> {
                let mut tm = [0.0f64; 4];
                let t0 = std::time::Instant::now();
                let (fh, fl) = api.residual(h, l)?;
                tm[0] = t0.elapsed().as_secs_f64();
                let t0 = std::time::Instant::now();
                let (jh, jl, ld) = api.jacobian(h, l)?;
                tm[1] = t0.elapsed().as_secs_f64();
                let t0 = std::time::Instant::now();
                let lu = DDLu::factor(n, ld, jh, jl, true)?;
                tm[2] = t0.elapsed().as_secs_f64();
                let t0 = std::time::Instant::now();
                let mut b: Vec<DD> = (0..n).map(|i| -DD { hi: fh[i], lo: fl[i] }).collect();
                lu.solve(&mut b);
                tm[3] = t0.elapsed().as_secs_f64();
                Ok((b, fh, fl, lu, tm))
            })
        })
        .map_err(PyValueError::new_err)?;
        let (b, fh, fl, lu, tm) = res;
        self.last_t = tm;
        let (pmin, pmax) = lu.pivot_range();
        self.lu = Some(Lu::Dense(lu));
        Ok((arr(py, b.iter().map(|v| v.hi).collect()), arr(py, b.iter().map(|v| v.lo).collect()), arr(py, fh), arr(py, fl), pmin, pmax))
    }

    /// Factor a given (L, L) matrix (hi, and lo or None for an f64 matrix) by the double-double LU and store it as the
    /// LU for chord / lu_solve / lu_solve_t / lu_solve_many (as newton does with the Jacobian). Returns
    /// (min |u_kk|, max |u_kk|).
    /// f64: factor the hi part by the f64 LU (DDLu::factor_f64) instead.
    #[pyo3(signature = (ah, al=None, f64=false))]
    fn lu_factor(&mut self, py: Python<'_>, ah: PyReadonlyArray2<'_, f64>, al: Option<PyReadonlyArray2<'_, f64>>, f64: bool) -> PyResult<(f64, f64)> {
        self.dense_ok("lu_factor")?;
        let n = self.api.len();
        if ah.as_array().shape() != [n, n] || al.as_ref().is_some_and(|a| a.as_array().shape() != [n, n]) {
            return Err(PyValueError::new_err(format!("the matrix must be ({n}, {n})")));
        }
        let ld = crate::linalg::ld_for(n);
        let (a, b) = (ah.as_array(), al.as_ref().map(|a| a.as_array()));
        let mut h = vec![0.0; ld * n];
        let mut l = vec![0.0; ld * n];
        for c in 0..n {
            for r in 0..n {
                h[c * ld + r] = a[[r, c]];
                if let Some(b) = &b {
                    l[c * ld + r] = b[[r, c]];
                }
            }
        }
        let pool = &self.pool;
        let lu = py
            .detach(|| pool.install(|| if f64 { DDLu::factor_f64(n, ld, h, true) } else { DDLu::factor(n, ld, h, l, true) }))
            .map_err(PyValueError::new_err)?;
        let r = lu.pivot_range();
        self.lu = Some(Lu::Dense(lu));
        Ok(r)
    }

    /// Chord step with the stored LU: dz = -J0^-1 F(z). Returns (dz_hi, dz_lo, F_hi, F_lo).
    #[allow(clippy::type_complexity)]
    fn chord<'py>(
        &self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
        let lu = self.lu.as_ref().ok_or_else(|| PyValueError::new_err("no stored LU: call newton first"))?;
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        let (api, pool) = (&self.api, &self.pool);
        let n = api.len();
        let (b, fh, fl) = py
            .detach(|| {
                pool.install(|| -> Result<_, String> {
                    let (fh, fl) = api.residual(h, l)?;
                    let mut b: Vec<DD> = (0..n).map(|i| -DD { hi: fh[i], lo: fl[i] }).collect();
                    lu.solve(&mut b);
                    Ok((b, fh, fl))
                })
            })
            .map_err(PyValueError::new_err)?;
        Ok((arr(py, b.iter().map(|v| v.hi).collect()), arr(py, b.iter().map(|v| v.lo).collect()), arr(py, fh), arr(py, fl)))
    }

    /// Solve with the stored LU: x = J0^-1 r.
    fn lu_solve<'py>(
        &self,
        py: Python<'py>,
        rh: PyReadonlyArray1<'py, f64>,
        rl: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
        let lu = self.lu.as_ref().ok_or_else(|| PyValueError::new_err("no stored LU: call newton first"))?;
        let (h, l) = (slice(&rh, "rh")?, slice(&rl, "rl")?);
        let mut b: Vec<DD> = h.iter().zip(l).map(|(&a, &c)| DD { hi: a, lo: c }).collect();
        lu.solve(&mut b);
        Ok((arr(py, b.iter().map(|v| v.hi).collect()), arr(py, b.iter().map(|v| v.lo).collect())))
    }

    /// Levenberg-Marquardt steps: J at z, G = J^T J, g = -J^T F; for each mu, dz = (G + mu^2 diag(G))^-1 g.
    /// Returns ([(dz_hi, dz_lo) per mu], F_hi, F_lo). Also stores the plain LU of J (for chord / transpose solves).
    #[allow(clippy::type_complexity)]
    fn lm_steps<'py>(
        &mut self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        mus: Vec<f64>,
    ) -> PyResult<(Vec<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)>, Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
        self.dense_ok("lm_steps")?;
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        let (api, pool) = (&self.api, &self.pool);
        let n = api.len();
        let res = py
            .detach(|| {
                pool.install(|| -> Result<_, String> {
                    let (fh, fl) = api.residual(h, l)?;
                    let (jh, jl, ld) = api.jacobian(h, l)?;
                    let nfh: Vec<f64> = fh.iter().map(|v| -v).collect();
                    let nfl: Vec<f64> = fl.iter().map(|v| -v).collect();
                    let (gh, gl, g) = crate::linalg::gram(n, ld, &jh, &jl, &nfh, &nfl);
                    let mut steps = Vec::new();
                    for &mu in &mus {
                        let mut ah = gh.clone();
                        let mut al = gl.clone();
                        for i in 0..n {
                            let d = DD { hi: ah[i * ld + i], lo: al[i * ld + i] };
                            let v = d + d.mul_f(mu * mu);
                            ah[i * ld + i] = v.hi;
                            al[i * ld + i] = v.lo;
                        }
                        let lu = DDLu::factor(n, ld, ah, al, true)?;
                        let mut b = g.clone();
                        lu.solve(&mut b);
                        steps.push(b);
                    }
                    let lu = DDLu::factor(n, ld, jh, jl, true)?;
                    Ok((steps, fh, fl, lu))
                })
            })
            .map_err(PyValueError::new_err)?;
        let (steps, fh, fl, lu) = res;
        self.lu = Some(Lu::Dense(lu));
        let out = steps
            .into_iter()
            .map(|b| (arr(py, b.iter().map(|v| v.hi).collect()), arr(py, b.iter().map(|v| v.lo).collect())))
            .collect();
        Ok((out, arr(py, fh), arr(py, fl)))
    }

    /// multisolver's Levenberg-Marquardt iteration (lm::levenberg_marquardt) in double-double from (zh, zl), without
    /// its handover to Newton, which driver.lm_solve makes itself: each step solves (G + mu D) dz = -J^T F, with
    /// G = J^T J and D = diag(G) formed in double-double from the exact Jacobian (jacobian), mu first tau and then
    /// adapted by the gain ratio, and a step that does not lower |F|_2 refused for a larger mu. It ends when max |F| <=
    /// tol, after it_max steps, or when refusals take mu past f64's range. mutate 1 (a control) zeroes the Jacobian's
    /// Delta column, so that no step moves Delta. No LU is kept. Returns (zh, zl, converged, fnorm, mu,
    /// factorizations): max |F| before each step and at the end, each step's mu, and the factorizations of G + mu D.
    #[pyo3(signature = (zh, zl, tol, it_max, tau=1e-3, mutate=0))]
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    fn lm_loop<'py>(
        &mut self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        tol: f64,
        it_max: usize,
        tau: f64,
        mutate: u8,
    ) -> PyResult<(A1<'py>, A1<'py>, bool, Vec<f64>, Vec<f64>, usize)> {
        self.dense_ok("lm_loop")?;
        if mutate > LM_MUT_DELTA_COL {
            return Err(PyValueError::new_err(format!("lm_loop: mutate is 0 or 1, not {mutate}")));
        }
        let n = self.api.len();
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        if h.len() != n || l.len() != n {
            return Err(PyValueError::new_err(format!("z must have length {n}")));
        }
        let mut z = vec![h.to_vec(), l.to_vec()];
        let opts = LmOpts { tol, max_iter: it_max, tau, newton_after: 0.0, newton: NewtonOpts::default(), par: true };
        let (api, pool) = (&mut self.api, &self.pool);
        let rep = py
            .detach(|| {
                pool.install(|| {
                    let cell = RefCell::new(api.as_mut());
                    let dd = ApiDD { api: &cell, t_res: Cell::new(0.0), cut: true, t_prod: Cell::new(0.0), products: Cell::new(0), jvp_mutate: 0 };
                    levenberg_marquardt::<Double, _>(&LmPr { pr: &dd, mutate }, &mut z, &opts)
                })
            })
            .map_err(PyValueError::new_err)?;
        let [h, l] = <[Vec<f64>; 2]>::try_from(z).map_err(|_| PyValueError::new_err("lm_loop: two parts"))?;
        Ok((arr(py, h), arr(py, l), rep.converged, rep.fnorm, rep.mu, rep.factorizations))
    }

    /// Solve with the transpose of the stored LU: y = J0^-T r. With r = e_Delta, y is dDelta/dF: the change of the
    /// converged Delta caused by a residual perturbation dF is -y . dF.
    fn lu_solve_t<'py>(
        &self,
        py: Python<'py>,
        rh: PyReadonlyArray1<'py, f64>,
        rl: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
        let lu = self.lu.as_ref().ok_or_else(|| PyValueError::new_err("no stored LU: call newton first"))?;
        let (h, l) = (slice(&rh, "rh")?, slice(&rl, "rl")?);
        let mut b: Vec<DD> = h.iter().zip(l).map(|(&a, &c)| DD { hi: a, lo: c }).collect();
        py.detach(|| lu.solve_t(&mut b));
        Ok((arr(py, b.iter().map(|v| v.hi).collect()), arr(py, b.iter().map(|v| v.lo).collect())))
    }

    /// The series z_1..z_n of the branch through the solution (zh, zl) in D, by multisolver's anm::series_with: order
    /// k solves J z_k = -F_k, F_k the order-k coefficient of the residual's jet (residual_jet) with z_k left out, with
    /// the stored LU (newton's at z), refined `refine` times by the exact products J v (jvp, cut=False), as
    /// anm_run.coefficients forms it. held = (rows, fields): fields[k - 1] (hi, lo) is added to the order-k right-hand
    /// side on those rows. z1 = (hi, lo): z_1 given in place of its solve (anm::series_given), not refined, its entry
    /// the max |J z_1 + F_1| over max |F_1| (NaN without refinement, as every order's). mutate: Ctx::mutate for the jet
    /// (a control). Returns ([(hi, lo) of z_1..z_n], the last refinement's max |residual| over max |right-hand side|
    /// for each order, NaN without refinement).
    #[pyo3(signature = (zh, zl, n, refine=1, held=None, mutate=0, z1=None))]
    #[allow(clippy::type_complexity, clippy::too_many_arguments)]
    fn branch_series<'py>(
        &mut self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        n: usize,
        refine: usize,
        held: Option<(Vec<usize>, Vec<(PyReadonlyArray1<'py, f64>, PyReadonlyArray1<'py, f64>)>)>,
        mutate: u8,
        z1: Option<(PyReadonlyArray1<'py, f64>, PyReadonlyArray1<'py, f64>)>,
    ) -> PyResult<(Vec<(A1<'py>, A1<'py>)>, Vec<f64>)> {
        let len = self.api.len();
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        if h.len() != len || l.len() != len {
            return Err(PyValueError::new_err(format!("z must have length {len}")));
        }
        let z = [h.to_vec(), l.to_vec()];
        let z1: Option<[Vec<f64>; 2]> = match &z1 {
            Some((a, b)) => {
                let (a, b) = (slice(a, "z1")?, slice(b, "z1")?);
                if a.len() != len || b.len() != len {
                    return Err(PyValueError::new_err(format!("z1 must have length {len}")));
                }
                Some([a.to_vec(), b.to_vec()])
            }
            None => None,
        };
        let held: Option<(Vec<usize>, Vec<Vec<DD>>)> = match held {
            Some((rows, fields)) => {
                if rows.iter().any(|&r| r >= len) {
                    return Err(PyValueError::new_err("branch_series: a held row past the state"));
                }
                let mut fs = Vec::with_capacity(fields.len());
                for (fh, fl) in &fields {
                    let (a, b) = (slice(fh, "held")?, slice(fl, "held")?);
                    if a.len() != rows.len() || b.len() != rows.len() {
                        return Err(PyValueError::new_err("branch_series: each held field has one value per row"));
                    }
                    fs.push(a.iter().zip(b).map(|(&hi, &lo)| DD { hi, lo }).collect());
                }
                Some((rows, fs))
            }
            None => None,
        };
        let lu = self.lu.take().ok_or_else(|| PyValueError::new_err("branch_series: no stored LU (newton first)"))?;
        let (api, pool) = (&mut self.api, &self.pool);
        let (lu, br) = py.detach(|| {
            pool.install(|| {
                let cell = RefCell::new(api.as_mut());
                let dd = ApiDD { api: &cell, t_res: Cell::new(0.0), cut: false, t_prod: Cell::new(0.0), products: Cell::new(0), jvp_mutate: 0 };
                let f = Rc::new(StepLu { lu, t_jac: 0.0, t_lu: 0.0, t_solve: Cell::new(0.0) });
                let zp = [z[0].as_slice(), z[1].as_slice()];
                let jet = JetPr { pr: &dd, mutate, held: held.as_ref().map(|(r, f)| (r.as_slice(), f.as_slice())) };
                let br = match &z1 {
                    Some(g) => series_given::<Double, _, _>(&jet, &zp, &[g[0].as_slice(), g[1].as_slice()], n, refine, true, |_| Ok(f.clone())),
                    None => series_with::<Double, _, _>(&jet, &zp, n, refine, true, |_| Ok(f.clone())),
                };
                (Rc::try_unwrap(f).ok().map(|f| f.lu), br)
            })
        });
        self.lu = lu;
        let br = br.map_err(PyValueError::new_err)?;
        let zs = br.z[1..]
            .iter()
            .map(|v| (arr(py, v.iter().map(|x| x.hi).collect()), arr(py, v.iter().map(|x| x.lo).collect())))
            .collect();
        Ok((zs, br.residual))
    }

    /// dz/dD at the solution (zh, zl) by multisolver's predict::tangent_with: -J^-1 dF/dD, with dF/dD the order-1
    /// coefficient of the residual's jet in D (residual_jet), not a difference quotient, and J^-1 the stored LU (that
    /// of the last newton or newton_mixed, at z for a converged point's tangent), its solve refined `refine` times by
    /// the exact products J v (jvp). mutate: Ctx::mutate for the jet (a control). Returns (th, tl).
    #[pyo3(signature = (zh, zl, refine=0, mutate=0))]
    fn tangent<'py>(
        &mut self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        refine: usize,
        mutate: u8,
    ) -> PyResult<(A1<'py>, A1<'py>)> {
        let n = self.api.len();
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        if h.len() != n || l.len() != n {
            return Err(PyValueError::new_err(format!("z must have length {n}")));
        }
        let z = [h.to_vec(), l.to_vec()];
        let lu = self.lu.take().ok_or_else(|| PyValueError::new_err("tangent: no stored LU (newton first)"))?;
        let (api, pool) = (&mut self.api, &self.pool);
        let (lu, t) = py.detach(|| {
            pool.install(|| {
                let cell = RefCell::new(api.as_mut());
                let dd = ApiDD { api: &cell, t_res: Cell::new(0.0), cut: true, t_prod: Cell::new(0.0), products: Cell::new(0), jvp_mutate: 0 };
                let f = Rc::new(StepLu { lu, t_jac: 0.0, t_lu: 0.0, t_solve: Cell::new(0.0) });
                let zp = [z[0].as_slice(), z[1].as_slice()];
                let t = tangent_with::<Double, _, _>(&JetPr { pr: &dd, mutate, held: None }, &zp, refine, true, |_| Ok(f.clone()));
                (Rc::try_unwrap(f).ok().map(|f| f.lu), t)
            })
        });
        self.lu = lu;
        let [th, tl] = <[Vec<f64>; 2]>::try_from(t.map_err(PyValueError::new_err)?).map_err(|_| PyValueError::new_err("tangent: two parts"))?;
        Ok((arr(py, th), arr(py, tl)))
    }

    /// tangent in quad-double at the four-part solution z (M 32 and 48): -J^-1 dF/dD with dF/dD from residual_jet_q
    /// and J^-1 the quad-double LU of the last newton_q (at z for a converged point's tangent). No refinement (there
    /// are no quad-double products J v). mutate: Ctx::mutate for the jet (a control). Returns the four parts.
    #[pyo3(signature = (z0, z1, z2, z3, mutate=0))]
    #[allow(clippy::too_many_arguments)]
    fn tangent_q<'py>(
        &mut self,
        py: Python<'py>,
        z0: PyReadonlyArray1<'py, f64>,
        z1: PyReadonlyArray1<'py, f64>,
        z2: PyReadonlyArray1<'py, f64>,
        z3: PyReadonlyArray1<'py, f64>,
        mutate: u8,
    ) -> PyResult<(A1<'py>, A1<'py>, A1<'py>, A1<'py>)> {
        let n = self.api.len();
        let z: Vec<Vec<f64>> = [&z0, &z1, &z2, &z3].iter().map(|a| slice(a, "z").map(|s| s.to_vec())).collect::<PyResult<_>>()?;
        if z.iter().any(|p| p.len() != n) {
            return Err(PyValueError::new_err(format!("z must have length {n}")));
        }
        let lu = self.qlu.take().ok_or_else(|| PyValueError::new_err("tangent_q: no quad-double LU (newton_q first)"))?;
        let (api, pool) = (&mut self.api, &self.pool);
        let (lu, t) = py.detach(|| {
            pool.install(|| {
                let cell = RefCell::new(api.as_mut());
                let f = Rc::new(FactorsIn::<Quad>(lu));
                let zp: Vec<&[f64]> = z.iter().map(|p| p.as_slice()).collect();
                let t = tangent_with::<Quad, _, _>(&JetPrQ { api: &cell, mutate }, &zp, 0, true, |_| Ok(f.clone()));
                (Rc::try_unwrap(f).ok().map(|f| f.0), t)
            })
        });
        self.qlu = lu;
        let [a, b, c, d] = <[Vec<f64>; 4]>::try_from(t.map_err(PyValueError::new_err)?).map_err(|_| PyValueError::new_err("tangent_q: four parts"))?;
        Ok((arr(py, a), arr(py, b), arr(py, c), arr(py, d)))
    }

    /// The w weakest right singular directions of the Jacobian whose LU is stored, by multisolver's
    /// subspace::weak_subspace: inverse subspace iteration on (J^T J)^-1 from a deterministic start (seed), iters
    /// products, each solved with the LU and its transpose and rounded to f64, then Rayleigh-Ritz on the subspace. lu
    /// "dd": the dense double-double LU of the last newton, newton_mixed in dense storage, lm_steps or newton_loop; "qd":
    /// the quad-double LU of the last newton_q; "od": the octo-double LU of the last newton_o. Returns (basis, sigma):
    /// the orthonormal f64 directions, weakest first, as the columns of an (L, w) array, and their singular values (NaN
    /// where Rayleigh-Ritz gave no positive eigenvalue). The products of an iteration run in parallel; the result does
    /// not depend on it.
    #[pyo3(signature = (w, iters=8, seed=1, lu="dd"))]
    fn weak_subspace<'py>(
        &mut self,
        py: Python<'py>,
        w: usize,
        iters: usize,
        seed: u64,
        lu: &str,
    ) -> PyResult<(Bound<'py, PyArray2<f64>>, Vec<f64>)> {
        let n = self.api.len();
        if w == 0 || w > n {
            return Err(PyValueError::new_err(format!("weak_subspace: w must lie in 1..={n}, not {w}")));
        }
        let pool = self.pool.clone();
        let (basis, sigma) = match lu {
            "dd" => {
                let d = match self.lu.take() {
                    Some(Lu::Dense(d)) => d,
                    other => {
                        self.lu = other;
                        return Err(PyValueError::new_err("weak_subspace: no dense double-double LU stored (newton first)"));
                    }
                };
                let f = Factors::<Double> { n, lu: d, norm1: f64::NAN };
                let r = py.detach(|| pool.install(|| sub_weak(&f, w, iters, seed)));
                self.lu = Some(Lu::Dense(f.lu));
                r
            }
            "qd" => {
                let q = self.qlu.take().ok_or_else(|| PyValueError::new_err("weak_subspace: no quad-double LU (newton_q first)"))?;
                let f = Factors::<Quad> { n, lu: q, norm1: f64::NAN };
                let r = py.detach(|| pool.install(|| sub_weak(&f, w, iters, seed)));
                self.qlu = Some(f.lu);
                r
            }
            "od" => {
                let o = self.olu.take().ok_or_else(|| PyValueError::new_err("weak_subspace: no octo-double LU (newton_o first)"))?;
                if o.lu.n != n {
                    let m = o.lu.n;
                    self.olu = Some(o);
                    return Err(PyValueError::new_err(format!(
                        "weak_subspace: the stored octo-double LU has order {m}, not the state's {n} \
                         (newton_s's form S; newton_o first)"
                    )));
                }
                let f = Factors::<Octo> { n, lu: o.lu, norm1: f64::NAN };
                let r = py.detach(|| pool.install(|| sub_weak(&f, w, iters, seed)));
                self.olu = Some(OctoLast { lu: f.lu, ..o });
                r
            }
            _ => return Err(PyValueError::new_err(format!("weak_subspace: lu is \"dd\", \"qd\" or \"od\", not {lu:?}"))),
        };
        let v = Array2::from_shape_fn((n, w), |(i, j)| basis[j][i]);
        Ok((v.into_pyarray(py), sigma))
    }

    /// Solve with the stored LU for several right-hand sides at once: the rows of R (k, L) as (hi, lo) -> the rows of
    /// X with J0 X^T = R^T (transpose: J0^T X^T = R^T). Eight right-hand sides per lane vector, groups of eight in
    /// parallel; every row is bitwise what lu_solve / lu_solve_t gives for it.
    #[pyo3(signature = (rh, rl, transpose=false))]
    #[allow(clippy::type_complexity)]
    fn lu_solve_many<'py>(
        &self,
        py: Python<'py>,
        rh: PyReadonlyArray2<'py, f64>,
        rl: PyReadonlyArray2<'py, f64>,
        transpose: bool,
    ) -> PyResult<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<f64>>)> {
        let lu = self.lu.as_ref().ok_or_else(|| PyValueError::new_err("no stored LU: call newton first"))?;
        let n = lu.n();
        let sh = rh.as_array().shape().to_vec();
        if sh[1] != n || rl.as_array().shape() != sh.as_slice() {
            return Err(PyValueError::new_err(format!("R must be (k, {n}) for hi and lo")));
        }
        let k = sh[0];
        let mut h = rh.as_slice().map_err(|_| PyValueError::new_err("rh must be C-contiguous"))?.to_vec();
        let mut l = rl.as_slice().map_err(|_| PyValueError::new_err("rl must be C-contiguous"))?.to_vec();
        let pool = &self.pool;
        py.detach(|| pool.install(|| lu.solve_many(&mut h, &mut l, k, transpose, true)));
        let to2 = |v: Vec<f64>| Array2::from_shape_vec((k, n), v).unwrap().into_pyarray(py);
        Ok((to2(h), to2(l)))
    }

    /// Adaptive Taylor step points for every segment (from the node states in z); does not change the solver.
    fn plan(&self, py: Python<'_>, zh: PyReadonlyArray1<'_, f64>, zl: PyReadonlyArray1<'_, f64>, tol: f64, hmax: f64) -> PyResult<Vec<Vec<f64>>> {
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        let (api, pool) = (&self.api, &self.pool);
        Ok(py.detach(|| pool.install(|| api.plan(h, l, tol, hmax))))
    }

    /// The Taylor order of least estimated cost and its plan (hp/src/plan_auto.rs; multishoot's plan_segments_auto):
    /// every candidate order planned from the node states in z, the step cost k^2 + w k, the candidates `orders`
    /// (default multishoot's Plan::candidate_orders(tol)) and, with refine, every order near the first pass's choice,
    /// then the orders past it while it is the lowest or highest of its pass; none above kmax (0: no bound). An order at
    /// which a Taylor coefficient is not finite is dropped. mutate 1 inverts the step cost (the control of
    /// hp/plan_auto_gain.py). Returns (kt, segs, passes, dropped), each pass a list of (order, steps per segment or
    /// None, estimated cost or None) by increasing order (None: dropped once it cost more than the cheapest). Does not
    /// change the solver: set_kt(kt) and set_segs(segs) apply it. Its points are multishoot's planner's, so at the
    /// solver's own order they differ from plan()'s in the last bits.
    #[pyo3(signature = (zh, zl, tol, hmax, w=20, orders=None, kmax=0, refine=true, mutate=0))]
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    fn plan_auto(
        &self,
        py: Python<'_>,
        zh: PyReadonlyArray1<'_, f64>,
        zl: PyReadonlyArray1<'_, f64>,
        tol: f64,
        hmax: f64,
        w: usize,
        orders: Option<Vec<usize>>,
        kmax: usize,
        refine: bool,
        mutate: u8,
    ) -> PyResult<(usize, Vec<Vec<f64>>, Vec<Vec<(usize, Option<Vec<usize>>, Option<f64>)>>, Vec<usize>)> {
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        if h.len() != self.api.len() || l.len() != self.api.len() {
            return Err(PyValueError::new_err(format!("z must have length {}", self.api.len())));
        }
        if orders.as_ref().is_some_and(|o| o.is_empty() || o.iter().any(|&k| k < 2)) {
            return Err(PyValueError::new_err("orders must be a non-empty list of orders >= 2"));
        }
        let (api, pool) = (&self.api, &self.pool);
        let c = py
            .detach(|| pool.install(|| api.plan_auto(h, l, tol, hmax, w, orders.as_deref(), kmax, refine, mutate)))
            .map_err(PyValueError::new_err)?;
        let passes: Vec<Vec<(usize, Option<Vec<usize>>, Option<f64>)>> =
            c.passes.iter().map(|p| p.candidates.iter().map(|q| (q.kt, q.steps.clone(), q.cost)).collect()).collect();
        Ok((c.kt, c.segs, passes, c.dropped))
    }

    /// The Taylor order (coefficients 0..=kt)
    #[getter]
    fn kt(&self) -> usize {
        self.api.kt()
    }

    /// Sets the Taylor order (at least 2), for a plan of plan_auto; set_segs then sets its points. Drops the stored LU.
    fn set_kt(&mut self, kt: usize) -> PyResult<()> {
        if kt < 2 {
            return Err(PyValueError::new_err(format!("kt must be at least 2, not {kt}")));
        }
        self.lu = None;
        self.mlu = None;
        self.qlu = None;
        self.olu = None;
        self.api.set_kt(kt);
        Ok(())
    }

    /// Taylor-integrate a state (hi, lo; 4M) along the x points xs with Delta from z; returns the final state.
    #[allow(clippy::too_many_arguments)]
    fn integrate<'py>(
        &self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        sh: PyReadonlyArray1<'py, f64>,
        sl: PyReadonlyArray1<'py, f64>,
        xs: Vec<f64>,
    ) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        let (a, b) = (slice(&sh, "sh")?, slice(&sl, "sl")?);
        if a.len() != 4 * self.api.m() {
            return Err(PyValueError::new_err("state must have 4M entries"));
        }
        let api = &self.api;
        let (oh, ol) = py.detach(|| api.integrate(h, l, a, b, &xs));
        Ok((arr(py, oh), arr(py, ol)))
    }

    /// Series coefficients, flattened (orders, 4, M): which = 0 centre, 1 horizon; scaled: the coefficients of the
    /// scaled variable x / sigma (u / sigma), c_k sigma^k, sigma = series_scale(which), as the kernel computes them;
    /// otherwise those of x (u), which overflow to inf where c_k is beyond the f64 range.
    #[pyo3(signature = (zh, zl, which, scaled=false))]
    fn series<'py>(
        &self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        which: u8,
        scaled: bool,
    ) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        let (api, pool) = (&self.api, &self.pool);
        let (oh, ol) = py.detach(|| pool.install(|| api.series(h, l, which, scaled))).map_err(PyValueError::new_err)?;
        Ok((arr(py, oh), arr(py, ol)))
    }

    /// The power of two sigma by which the centre (which = 0) or horizon (1) series variable is scaled
    /// (model::series_scale of the first node, or of u0 = 1 - the last node).
    fn series_scale(&self, which: u8) -> f64 {
        self.api.series_scale(which)
    }
}

/// the SIMD backend this kernel was compiled for (multidouble's compile-time backend; the generic functions dd_op,
/// dd_solve and qd_axpy are multidouble's Python package's)
/// circle's result for Python: (turns, resolved, mismatches, evals, beta, t, values, zeros, zeros' error estimates)
type CircleOut = (f64, bool, usize, usize, (f64, f64), Vec<f64>, Vec<(f64, f64)>, Vec<(f64, f64)>, Vec<f64>);

/// The winding of det on the circle |lambda - c| = r and the zeros inside, by multisolver's circle::circle: det(lambda)
/// (a Python complex) returns (ln|det|, arg det), and its error ends the scan and is raised. The settings are
/// CircleOpts' (n0 the starting arcs and the points of the power sums, tol the largest arg step, alias the largest arc
/// times the local scale of ln h, neighbours, min_arc the shortest arc bisected, max_evals, max_zeros the largest
/// winding whose zeros are located). Returns (turns, resolved, mismatches, evals, beta, t, values, zeros, zeros_err):
/// t the samples' fractions of the turn and values their detrended (ln|h|, arg h), with t = 1 the first again.
/// mutate 1 (a control): arg det taken with the opposite sign, which turns the winding over.
#[pyfunction]
#[pyo3(signature = (det, c, r, n0=16, tol=std::f64::consts::FRAC_PI_4, alias=std::f64::consts::FRAC_PI_2, neighbours=3,
                    min_arc=1e-6, max_evals=20000, max_zeros=6, mutate=0))]
#[allow(clippy::too_many_arguments)]
fn winding_circle(
    py: Python<'_>,
    det: Py<PyAny>,
    c: (f64, f64),
    r: f64,
    n0: usize,
    tol: f64,
    alias: f64,
    neighbours: usize,
    min_arc: f64,
    max_evals: usize,
    max_zeros: usize,
    mutate: u8,
) -> PyResult<CircleOut> {
    if mutate > 1 {
        return Err(PyValueError::new_err(format!("winding_circle: mutate is 0 or 1, not {mutate}")));
    }
    let opts = CircleOpts { n0, tol, alias, neighbours, min_arc, max_evals, max_zeros };
    let failed: RefCell<Option<PyErr>> = RefCell::new(None);
    let g = |lam: (f64, f64)| -> Result<(f64, f64), String> {
        let r = det
            .call1(py, (pyo3::types::PyComplex::from_doubles(py, lam.0, lam.1),))
            .and_then(|v| v.extract::<(f64, f64)>(py));
        match r {
            Ok((la, arg)) => Ok((la, if mutate == 1 { -arg } else { arg })),
            Err(e) => {
                let msg = e.to_string();
                *failed.borrow_mut() = Some(e);
                Err(msg)
            }
        }
    };
    let res = wind_circle(g, c, r, &opts);
    if let Some(e) = failed.take() {
        return Err(e);
    }
    let o = res.map_err(PyValueError::new_err)?;
    Ok((o.turns, o.resolved, o.mismatches, o.evals, o.beta, o.t, o.val, o.zeros, o.zeros_err))
}

/// owned part arrays of a state (one part taken as two, the second zero) and their count
fn owned_parts(z: &[PyReadonlyArray1<'_, f64>], n: usize) -> PyResult<Vec<Vec<f64>>> {
    let mut v: Vec<Vec<f64>> = z.iter().map(|a| slice(a, "z").map(|s| s.to_vec())).collect::<PyResult<_>>()?;
    if v.iter().any(|p| p.len() != n) {
        return Err(PyValueError::new_err("every part array of the states must have the same length"));
    }
    if v.len() == 1 {
        v.push(vec![0.0; n]);
    }
    Ok(v)
}

/// multisolver's predictors in the precision of the states' part count (1 or 2 parts: double-double, 4: quad-double,
/// 8: octo-double): kind "lagrange" (zs the states, ts empty) or "hermite" (ps two values, zs and ts the two states and
/// their tangents); every state with the same part count and length
fn predict_parts(kind: &str, ps: &[f64], zs: &[Vec<Vec<f64>>], ts: &[Vec<Vec<f64>>], p: f64) -> PyResult<Vec<Vec<f64>>> {
    fn go<P: Precision<Native>>(kind: &str, ps: &[f64], zs: &[Vec<Vec<f64>>], ts: &[Vec<Vec<f64>>], p: f64) -> Vec<Vec<f64>> {
        fn sl(z: &[Vec<f64>]) -> Vec<&[f64]> {
            z.iter().map(|v| v.as_slice()).collect()
        }
        let zv: Vec<Vec<&[f64]>> = zs.iter().map(|z| sl(z)).collect();
        let tv: Vec<Vec<&[f64]>> = ts.iter().map(|z| sl(z)).collect();
        if kind == "lagrange" {
            let pts: Vec<(f64, &[&[f64]])> = ps.iter().zip(&zv).map(|(&pi, z)| (pi, z.as_slice())).collect();
            predict::lagrange::<P>(&pts, p)
        } else {
            predict::hermite::<P>((ps[0], &zv[0], &tv[0]), (ps[1], &zv[1], &tv[1]), p)
        }
    }
    match zs[0].len() {
        2 => Ok(go::<Double>(kind, ps, zs, ts, p)),
        4 => Ok(go::<Quad>(kind, ps, zs, ts, p)),
        8 => Ok(go::<Octo>(kind, ps, zs, ts, p)),
        k => Err(PyValueError::new_err(format!("states of 1, 2, 4 or 8 parts, not {k}"))),
    }
}

/// The Lagrange polynomial through the points (ps[i], zs[i]) at p, by multisolver's predict::lagrange: each state a
/// list of 1, 2, 4 or 8 part arrays (one part is taken as double-double), the weights formed in that precision from
/// the parameters' exact differences, the sum in it. Returns the parts of the precision (two for one or two).
#[pyfunction]
fn lagrange<'py>(py: Python<'py>, ps: Vec<f64>, zs: Vec<Vec<PyReadonlyArray1<'py, f64>>>, p: f64) -> PyResult<Vec<A1<'py>>> {
    if ps.is_empty() || ps.len() != zs.len() || zs[0].is_empty() || zs.iter().any(|z| z.len() != zs[0].len()) {
        return Err(PyValueError::new_err("lagrange: one state per value, each with the same number of parts"));
    }
    if (0..ps.len()).any(|i| (0..i).any(|j| ps[i] == ps[j]) || !ps[i].is_finite()) {
        return Err(PyValueError::new_err("lagrange: the values must be finite and differ"));
    }
    let n = slice(&zs[0][0], "z")?.len();
    let own: Vec<Vec<Vec<f64>>> = zs.iter().map(|z| owned_parts(z, n)).collect::<PyResult<_>>()?;
    let out = py.detach(|| predict_parts("lagrange", &ps, &own, &[], p))?;
    Ok(out.into_iter().map(|v| arr(py, v)).collect())
}

/// The cubic Hermite polynomial through (p0, z0) and (p1, z1) with the tangents t0 and t1 there, at p, by
/// multisolver's predict::hermite: states and tangents as lagrange's, all with the same number of parts.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn hermite<'py>(
    py: Python<'py>,
    p0: f64,
    z0: Vec<PyReadonlyArray1<'py, f64>>,
    t0: Vec<PyReadonlyArray1<'py, f64>>,
    p1: f64,
    z1: Vec<PyReadonlyArray1<'py, f64>>,
    t1: Vec<PyReadonlyArray1<'py, f64>>,
    p: f64,
) -> PyResult<Vec<A1<'py>>> {
    let k = z0.len();
    if k == 0 || [t0.len(), z1.len(), t1.len()].iter().any(|&m| m != k) {
        return Err(PyValueError::new_err("hermite: the states and tangents must have the same number of parts"));
    }
    if p0 == p1 || !p0.is_finite() || !p1.is_finite() {
        return Err(PyValueError::new_err("hermite: p0 and p1 must be finite and differ"));
    }
    let n = slice(&z0[0], "z0")?.len();
    let own = |z: &[PyReadonlyArray1<'py, f64>]| owned_parts(z, n);
    let (zs, ts) = (vec![own(&z0)?, own(&z1)?], vec![own(&t0)?, own(&t1)?]);
    let out = py.detach(|| predict_parts("hermite", &[p0, p1], &zs, &ts, p))?;
    Ok(out.into_iter().map(|v| arr(py, v)).collect())
}

#[pyfunction]
fn isa() -> &'static str {
    V8::ISA
}

/// start a new allocation peak (feature `memprof`)
#[cfg(feature = "memprof")]
#[pyfunction]
fn memprof_reset() {
    crate::memprof::reset();
}

/// (peak bytes, live bytes now, live bytes at the snapshot, big allocations dropped from the table, sizes, thread ids):
/// the big (>= 1 MiB) allocations live at the snapshot nearest the peak (feature `memprof`)
#[cfg(feature = "memprof")]
#[pyfunction]
fn memprof_report() -> (usize, usize, usize, usize, Vec<usize>, Vec<u32>) {
    let r = crate::memprof::report();
    (r.peak, r.live, r.snap_total, r.dropped, r.big.iter().map(|b| b.0).collect(), r.big.iter().map(|b| b.1).collect())
}

#[pymodule]
fn _hpkernel(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Solver>()?;
    m.add_function(wrap_pyfunction!(isa, m)?)?;
    m.add_function(wrap_pyfunction!(winding_circle, m)?)?;
    m.add_function(wrap_pyfunction!(lagrange, m)?)?;
    m.add_function(wrap_pyfunction!(hermite, m)?)?;
    #[cfg(feature = "memprof")]
    {
        m.add_function(wrap_pyfunction!(memprof_reset, m)?)?;
        m.add_function(wrap_pyfunction!(memprof_report, m)?)?;
    }
    let _ = <DV as crate::lane::BaseLane>::TANGENT;
    Ok(())
}
