//! Multiple shooting over the pieces of the half period, and Newton's method on it.
//!
//! The Newton matrix is the exact one in double-double, applied as Jacobian-vector products along the stored
//! trajectories, and its f64 factors precondition GMRES (multisolver's `gcr::Refined`).
use crate::cyclic::Cyclic;
use crate::flow::{self, Traj};
use crate::io::{Ops, State};
use multidouble::dd::{join, DD};
use multisolver::gcr::{GcrOpts, Refined};
use multisolver::newton::{newton_with_hooks, Damping, Factored, Hooks, NewtonOpts, NewtonReport, StepEvent, Stop};
use multisolver::{Double, Jvp, Problem};
use rayon::prelude::*;
use std::sync::{Arc, Mutex};
use std::time::Instant;

#[derive(Clone)]
pub struct Settings {
    pub steps: usize,
    /// (piece, factor): that piece takes factor times the steps; a piece < 0 counts from the end
    pub refine: Vec<(i64, usize)>,
    pub tol: f64,
    pub rtol: f64,
    pub maxit: usize,
    pub damping: Damping,
    /// the smallest damping factor tried is 2^-halvings
    pub halvings: usize,
    /// scale unknowns and equations of the f64 factors by the size of the field
    pub field: bool,
    pub wrong_adjoint: bool,
}

type Cached = (Vec<f64>, Vec<f64>, Arc<Vec<Traj>>);

pub struct Shoot<'a> {
    pub o: &'a Ops,
    pub set: &'a Settings,
    /// the start, whose first state fixes the phase
    pub start: State,
    /// time steps of each piece
    count: Vec<usize>,
    /// the phase condition: the first state stays orthogonal, around its start, to its own time derivative
    pub phase: Vec<f64>,
    /// the trajectories of the last two states
    cache: Mutex<Vec<Cached>>,
}

fn parts(z: &[Vec<f64>]) -> Vec<&[f64]> {
    z.iter().map(|v| v.as_slice()).collect()
}

impl<'a> Shoot<'a> {
    pub fn new(o: &'a Ops, set: &'a Settings, start: State) -> Result<Shoot<'a>, String> {
        let s = start.pieces as i64;
        if s < 2 {
            return Err("S must be at least 2".into());
        }
        let mut count = vec![set.steps; start.pieces];
        for &(k, f) in &set.refine {
            if k < -s || k >= s || f < 1 {
                return Err(format!("bad --refine piece {k}:{f}"));
            }
            count[((k + s) % s) as usize] = f * set.steps;
        }
        let (f, _) = flow::rhs(o, &start.w[0]);
        let norm = f.iter().map(|x| x.hi * x.hi).sum::<f64>().sqrt();
        Ok(Shoot {
            o,
            set,
            phase: f.iter().map(|x| x.hi / norm).collect(),
            start,
            count,
            cache: Mutex::new(Vec::new()),
        })
    }

    /// fields per piece
    fn n(&self) -> usize {
        2 * self.o.n
    }

    pub fn unknowns(&self) -> usize {
        self.start.pieces * self.n() + 1
    }

    fn trajectories(&self, z: &[&[f64]]) -> Result<Arc<Vec<Traj>>, String> {
        let mut cache = self.cache.lock().unwrap();
        if let Some(i) = cache.iter().position(|c| c.0 == z[0] && c.1 == z[1]) {
            let hit = cache.remove(i);
            let t = hit.2.clone();
            cache.push(hit);
            return Ok(t);
        }
        if cache.len() > 1 {
            cache.remove(0);
        }
        let st = self.start.with_unknowns(z);
        let s = st.pieces;
        let t: Vec<Traj> = (0..s)
            .into_par_iter()
            .map(|k| flow::integrate(self.o, &st.w[k], st.h, s * self.count[k], self.count[k]))
            .collect::<Result<_, _>>()?;
        let t = Arc::new(t);
        cache.push((z[0].to_vec(), z[1].to_vec(), t.clone()));
        Ok(t)
    }

    /// the residual of the pieces' ends against the next starts (the last against minus the first) and the phase
    fn defect(&self, ends: &[&[DD]], x: &[DD], around: Option<&[DD]>) -> Vec<DD> {
        let (n, s) = (self.n(), self.start.pieces);
        let mut r = Vec::with_capacity(s * n + 1);
        for (k, end) in ends.iter().enumerate() {
            for i in 0..n {
                r.push(if k + 1 < s { end[i] - x[(k + 1) * n + i] } else { end[i] + x[i] });
            }
        }
        let ph = (0..n).fold(DD::ZERO, |a, i| {
            let d = around.map_or(x[i], |w| x[i] - w[i]);
            a + d.mul_f(self.phase[i])
        });
        r.push(ph);
        r
    }

    /// the tangents of all pieces at z, M_k and then c_k
    pub fn tangents(&self, z: &[&[f64]]) -> Result<Vec<Vec<f64>>, String> {
        let t = self.trajectories(z)?;
        Ok(t.par_iter().map(|t| flow::tangent(self.o, t)).collect())
    }

    /// the weights of the f64 factors: 1, or with --weight field one over the largest |field| at that y or farther out
    fn weights(&self, z: &[&[f64]]) -> Vec<f64> {
        let (n, s, nn) = (self.n(), self.start.pieces, self.o.n);
        let mut w = vec![1.0; s * n];
        for k in 0..s {
            for q in 0..2 {
                let mut env = 1.0f64;
                for i in (0..nn).rev() {
                    // v counts as z v near the center
                    let unit = if q == 0 { 1.0 } else { (self.o.y[i].hi + self.o.y[1].hi).sqrt() };
                    let at = k * n + q * nn + i;
                    if self.set.field {
                        env = env.max(z[0][at].abs() * unit);
                    }
                    w[at] = unit / env;
                }
            }
        }
        w
    }

    pub fn factor(&self, z: &[&[f64]]) -> Result<Cyclic, String> {
        Ok(Cyclic::new(&self.tangents(z)?, &self.phase, self.weights(z), self.set.wrong_adjoint))
    }
}

impl Problem<Double> for Shoot<'_> {
    fn len(&self) -> usize {
        self.unknowns()
    }

    /// NaN where a piece cannot be integrated, which the damping refuses
    fn residual(&self, z: &[&[f64]], _par: bool) -> Result<Vec<DD>, String> {
        match self.trajectories(z) {
            Ok(t) => {
                let ends: Vec<&[DD]> = t.iter().map(|t| t.end.as_slice()).collect();
                Ok(self.defect(&ends, &join(z[0], z[1]), Some(&self.start.w[0])))
            }
            Err(_) => Ok(vec![DD::from_f64(f64::NAN); self.unknowns()]),
        }
    }

    fn jacobian(&self, _z: &[&[f64]], _par: bool) -> Result<(Vec<Vec<f64>>, usize), String> {
        Err("the Newton matrix is only applied, not formed".into())
    }
}

impl Jvp<Double> for Shoot<'_> {
    fn jvp(&self, z: &[&[f64]], v: &[&[f64]], _par: bool) -> Result<Vec<DD>, String> {
        let t = self.trajectories(z)?;
        let (n, s) = (self.n(), self.start.pieces);
        let v = join(v[0], v[1]);
        let ends: Vec<Vec<DD>> = (0..s)
            .into_par_iter()
            .map(|k| flow::jvp(self.o, &t[k], &v[k * n..(k + 1) * n], v[s * n]))
            .collect::<Result<_, _>>()?;
        let ends: Vec<&[DD]> = ends.iter().map(|e| e.as_slice()).collect();
        Ok(self.defect(&ends, &v, None))
    }
}

/// the f64 factors as a Newton matrix: -A^-1 r
impl Factored<Double> for Cyclic {
    fn solve_neg(&self, r: &[DD]) -> Vec<DD> {
        let f: Vec<f64> = r.iter().map(|x| -x.hi).collect();
        self.solve(&f).into_iter().map(DD::from_f64).collect()
    }
}

/// the refined solves of one step, which say what they cost
struct Logged<'p, 'a> {
    inner: Refined<'p, Double, Shoot<'a>, Cyclic>,
    t0: Instant,
}

impl Factored<Double> for Logged<'_, '_> {
    fn solve_neg(&self, r: &[DD]) -> Vec<DD> {
        self.try_solve_neg(r).expect("the refined solve")
    }
    fn try_solve_neg(&self, r: &[DD]) -> Result<Vec<DD>, String> {
        // a residual that is not finite must give a step that is not, or it would count as a small one
        if r.iter().any(|x| !x.hi.is_finite()) {
            return Ok(vec![DD::from_f64(f64::NAN); r.len()]);
        }
        let x = self.inner.try_solve_neg(r)?;
        let info = self.inner.last.borrow();
        println!(
            "  solve: {} products, last change {:.1e}{}, period {:+.3e}, largest field {:.1e}  ({:.0} s)",
            info.products,
            info.changes.last().copied().unwrap_or(0.0),
            if info.converged { "" } else { " NOT converged" },
            2.0 * x[x.len() - 1].hi,
            max_abs(&x[..x.len() - 1]),
            self.t0.elapsed().as_secs_f64()
        );
        Ok(x)
    }
    fn last_converged(&self) -> bool {
        self.inner.last_converged()
    }
}

/// the largest |dx| over the fields, U and z v, and the period's half
fn step_size(o: &Ops, dx: &[DD]) -> f64 {
    let (nn, h) = (o.n, dx.len() - 1);
    dx.iter().enumerate().fold(0.0, |a, (at, d)| {
        let i = at % nn;
        let unit = if at < h && (at / nn) % 2 == 1 { (o.y[i].hi + 1e-3).sqrt() } else { 1.0 };
        a.max(d.hi.abs() * unit)
    })
}

pub fn max_abs(x: &[DD]) -> f64 {
    x.iter().fold(0.0, |a, v| if v.hi.is_finite() { a.max(v.hi.abs()) } else { f64::INFINITY })
}

pub struct Solved {
    pub state: State,
    pub converged: bool,
    pub residual: f64,
    pub report: NewtonReport,
}

/// Newton's method from the start of `pr`. Each accepted state is written to `out`.
pub fn newton(pr: &Shoot, out: &str, t0: Instant) -> Result<Solved, String> {
    let set = pr.set;
    let mut z = pr.start.unknowns();
    let f = pr.residual(&parts(&z), true)?;
    if !max_abs(&f).is_finite() {
        return Err("the start cannot be integrated".into());
    }
    let period = pr.start.period();
    println!(
        "start: max|res| {:.3e} period {} {:+.3e}  ({:.0} s)",
        max_abs(&f),
        crate::io::g17(period.hi),
        period.lo,
        t0.elapsed().as_secs_f64()
    );
    let opts = NewtonOpts {
        tol: 0.0,
        tol_dz: set.tol,
        floor_cut: 10.0,
        floor_dz: 1e-12,
        max_iter: set.maxit,
        damping: set.damping,
        max_halvings: set.halvings,
        ..NewtonOpts::default()
    };
    let gcr = GcrOpts { step_tol: 1e-9, max_products: 40, ..GcrOpts::default() };
    let factor = |z: &[&[f64]]| -> Result<Logged, String> {
        let lu = pr.factor(z)?;
        println!("  factors  ({:.0} s)", t0.elapsed().as_secs_f64());
        Ok(Logged { inner: Refined::new(pr, z, lu, gcr, true), t0 })
    };
    let mut failed = None;
    let mut observe = |ev: &StepEvent<Double>| -> bool {
        let refs = parts(ev.z);
        let st = pr.start.with_unknowns(&refs);
        let period = st.period();
        println!(
            "it {} lambda {}: max|res| {:.3e} max|step| {:.3e} period {} {:+.3e}  ({:.0} s)",
            ev.it + 1,
            ev.lam,
            ev.fnorm_new,
            step_size(pr.o, ev.dz),
            crate::io::g17(period.hi),
            period.lo,
            t0.elapsed().as_secs_f64()
        );
        if let Err(e) = st.save(out) {
            failed = Some(e);
        }
        failed.is_none()
    };
    let hooks = Hooks { observe: Some(&mut |ev| observe(&ev)), ..Hooks::default() };
    let report = newton_with_hooks::<Double, _, _>(pr, &mut z, &opts, factor, hooks)?;
    if let Some(e) = failed {
        return Err(e);
    }
    let refs = parts(&z);
    let state = pr.start.with_unknowns(&refs);
    state.save(out)?;
    let residual = max_abs(&pr.residual(&refs, true)?);
    println!("stop: {:?}", report.stop);
    // at its floor the step is below 1e-12 and no longer gains, and the residual's bound decides
    let ended = report.converged || matches!(report.stop, Stop::Floor { .. });
    Ok(Solved { state, converged: ended && residual < set.rtol, residual, report })
}

/// Takes the Newton step dz at the start and prints how far the residual at z + e dz is from (1 - e) r, e = 1 to
/// 1e-12. For the exact step that falls as e^2; true where it does, on the smallest e that stands above rounding.
/// `wrong` stretches the step by 1e-3, which leaves a part that falls only as e.
pub fn probe(pr: &Shoot, wrong: bool, t0: Instant) -> Result<bool, String> {
    let z = pr.start.unknowns();
    let refs = parts(&z);
    let r = pr.residual(&refs, true)?;
    let lu = pr.factor(&refs)?;
    println!("  factors  ({:.0} s)", t0.elapsed().as_secs_f64());
    let gcr = GcrOpts { step_tol: 1e-9, max_products: 40, ..GcrOpts::default() };
    let mut dz = Logged { inner: Refined::new(pr, &refs, lu, gcr, true), t0 }.try_solve_neg(&r)?;
    if wrong {
        let by = DD::ONE + DD::from_f64(1e-3);
        dz.iter_mut().for_each(|d| *d = *d * by);
    }
    let x = join(refs[0], refs[1]);
    let size = max_abs(&r);
    println!("probe: max|r| {size:.3e}, step: largest field {:.3e}", max_abs(&dz[..dz.len() - 1]));
    let (mut last, mut order, mut linear) = (f64::NAN, f64::NAN, 0.0);
    for k in 0..=12 {
        let e = 10f64.powi(-k);
        let moved: Vec<DD> = x.iter().zip(&dz).map(|(&a, &d)| a + d.mul_f(e)).collect();
        let hi: Vec<f64> = moved.iter().map(|v| v.hi).collect();
        let lo: Vec<f64> = moved.iter().map(|v| v.lo).collect();
        let rest = DD::ONE - DD::from_f64(e);
        let off: Vec<DD> = pr.residual(&[&hi, &lo], true)?.iter().zip(&r).map(|(&a, &b)| a - b * rest).collect();
        let off = max_abs(&off);
        println!("probe: e 1e-{k}: max|r(z + e dz) - (1 - e) r| {off:.3e}  ({:.0} s)", t0.elapsed().as_secs_f64());
        if off.is_finite() && last.is_finite() && off > 1e-19 {
            order = (last / off).log10();
        }
        if linear == 0.0 && off < e * size {
            linear = e;
        }
        last = off;
    }
    let ok = order > 1.7;
    println!(
        "probe: the rest falls as e^{order:.2}: {}",
        if ok { "the step is Newton's" } else { "NOT Newton's step" }
    );
    println!("probe: largest e tried with the rest below e max|r|: {linear:.0e}");
    Ok(ok)
}

/// the damping rules offered
pub fn damping(name: &str) -> Result<Damping, String> {
    match name {
        "natural" => Ok(Damping::Correction),
        "residual" => Ok(Damping::Residual),
        _ => Err(format!("unknown --damp {name}")),
    }
}
