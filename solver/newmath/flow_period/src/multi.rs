//! the same equations on multishoot's closed orbits (engine=multi)
use crate::flow::{stage, tangent, Stage};
use crate::grid::{f, Grid};
use crate::{carry, Rows, Sol};
use multidouble::dd::DD;
use multidouble::native::DV;
use multishoot::flow::{Flow, StepOpts};
use multishoot::orbit::{ClosedOrbit, Orbit, OrbitOpts, Pieces};
use std::sync::Arc;

struct F(Arc<Grid>);
impl Flow for F {
    type Stage = Stage;
    fn len(&self) -> usize {
        self.0.mm
    }
    fn rhs(&self, y: &[DD]) -> (Vec<DD>, Stage) {
        let s = stage(&self.0, y);
        (s.out.clone(), s)
    }
    fn tangent(&self, at: &Stage, z: &[DV], w: usize, out: &mut [DV]) {
        tangent(&self.0, at, z, w, out)
    }
}
struct P {
    g: Vec<F>,
    maps: Vec<Rows>,
}
impl Pieces for P {
    type Flow = F;
    fn count(&self) -> usize {
        self.g.len()
    }
    fn flow(&self, j: usize) -> &F {
        &self.g[j]
    }
    fn join(&self, j: usize, end: Vec<DD>) -> Vec<DD> {
        let v = carry(&self.maps[j], &end, self.g[j].0.m - 1);
        if j + 1 == self.g.len() { v.into_iter().map(|v| -v).collect() } else { v }
    }
}

pub struct Opts {
    pub rtol: f64,
    pub stable: f64,
    pub hold: f64,
    pub tol: f64,
    pub it: usize,
    pub fine: f64,
    pub rounds: usize,
}

/// one solve on the grids of `s`; its iterate replaces the state
fn once(s: &mut Sol, o: &Opts) -> bool {
    let t = std::time::Instant::now();
    let p = P { maps: s.maps(), g: s.g.iter().map(|g| F(g.clone())).collect() };
    let start = Orbit { starts: s.u.clone(), time: s.h };
    let mut opts = OrbitOpts { steps: StepOpts { rtol: o.rtol, atol: o.rtol / 100.0, stable: o.stable, bound: 1e3, ..StepOpts::default() }, hold: o.hold, ..OrbitOpts::default() };
    opts.newton.tol_dz = o.tol;
    opts.newton.max_iter = o.it;
    match ClosedOrbit::solve(&p, &start, &opts) {
        Ok((x, r)) => {
            for n in &r.newton {
                println!("  |F| {:?} step {:?} next {:?} {:?}", n.fnorm.iter().map(|v| format!("{v:.1e}")).collect::<Vec<_>>(), n.scale, n.dz_bar.iter().map(|v| format!("{v:.1e}")).collect::<Vec<_>>(), n.stop);
            }
            println!("  {} period {} steps {} step error {:.2} correction {:.1e} {:.0} s", if r.converged { "converged" } else { "not converged" }, (x.time * f(2.0)).to_sci(24), r.steps, r.step_error, r.correction, t.elapsed().as_secs_f64());
            (s.u, s.h) = (x.starts, x.time);
            r.converged
        }
        Err(e) => {
            println!("  ERROR {e}");
            false
        }
    }
}

/// Newton's method by the module on grids that stay fixed in a solve: after each solve the grids are chosen again from
/// the solution, and the solve is repeated when any changed
pub fn solve(s: &mut Sol, o: &Opts) -> bool {
    for round in 0..o.rounds {
        println!("  solve {round} on grids {:?}", s.g.iter().map(|g| g.j).collect::<Vec<_>>());
        if !once(s, o) {
            return false;
        }
        let before: Vec<usize> = s.g.iter().map(|g| g.j).collect();
        if !s.regrid(o.fine) {
            println!("  grids unchanged: {} solves", round + 1);
            return true;
        }
        println!("  grids changed {:?} -> {:?}", before, s.g.iter().map(|g| g.j).collect::<Vec<_>>());
    }
    false
}
