//! the same equations on multishoot's closed orbits (engine=multi)
use crate::flow::{stage, tangent, Stage};
use crate::grid::{self, f, Grid};
use crate::{carry, Rows, Sol};
use multidouble::dd::DD;
use multidouble::native::DV;
use multishoot::flow::{Flow, StepOpts, Stepper, Steps};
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
        tangent(&self.0, at, z, w, out);
        if w == 1 && grid::mutate("radius") {
            out.iter_mut().for_each(|o| *o = *o * DV::splat_f(0.25));
        }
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

fn step_opts(rtol: f64, stable: f64) -> StepOpts {
    StepOpts { rtol, atol: rtol / 100.0, stable, bound: 1e3, ..StepOpts::default() }
}

/// adaptive steps over a time t at the bound of the cfl key: the end and the lengths of the steps as shares of t
pub fn evolve(g: &Arc<Grid>, u: &[DD], t: f64, rtol: f64) -> (Vec<DD>, Vec<f64>) {
    let p = Stepper::new(&F(g.clone()), step_opts(rtol, *crate::CFL.get().unwrap())).evolve(u, f(t)).expect("evolve");
    (p.end, p.steps.ends().windows(2).map(|w| w[1] - w[0]).collect())
}

/// one step of the time t
pub fn advance(g: &Arc<Grid>, y: &[DD], t: DD) -> Vec<DD> {
    Stepper::new(&F(g.clone()), step_opts(1e-14, f64::INFINITY)).replay(y, t, &Steps::uniform(1))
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
    let mut opts = OrbitOpts { steps: step_opts(o.rtol, o.stable), hold: o.hold, ..OrbitOpts::default() };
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

/// eight fixed vectors, the start of the power iteration
fn seeds(n: usize) -> Vec<DV> {
    (0..n).map(|i| DV::load(&std::array::from_fn::<f64, 8, _>(|l| (((i * 31 + l * 17) * 7919 + 13) % 101) as f64 / 101.0 - 0.5), &[0.0; 8])).collect()
}

/// the spectral radius of the linearization at a stage, by power iteration over `it` rounds
fn radius(g: &Grid, st: &Stage, it: usize) -> f64 {
    let (s0, mut z) = (seeds(g.mm), seeds(g.mm));
    let norm = |v: &[DV]| (0..8).map(|l| v.iter().map(|v| v.lane(l).hi.powi(2)).sum::<f64>().sqrt()).collect::<Vec<_>>();
    let mut r = 0.0;
    for q in 0..it {
        let mut o = vec![DV::zero(); g.mm];
        tangent(g, st, &z, 1, &mut o);
        let (a, b) = (norm(&z), norm(&o));
        if q >= it / 2 {
            r = (0..8).map(|l| b[l] / a[l]).fold(r, f64::max);
        }
        let c: Vec<f64> = b.iter().map(|v| if *v > 1e-200 { 1.0 / v } else { 0.0 }).collect();
        let (c, zero) = (DV { hi: multidouble::native::V8::load(&c), lo: multidouble::native::V8::zero() }, c.contains(&0.0));
        z = o.iter().map(|v| *v * c).collect();
        if zero {
            z.iter_mut().zip(&s0).for_each(|(z, s)| *z = *z + *s);
        }
    }
    r
}

/// the module's stability bound and its exact step derivatives, checked on the first piece of a state against the own
/// power iteration and against differences of its steps
pub fn check(s: &Sol, stable: f64, rtol: f64) -> bool {
    let (g, y, t) = (&s.g[0], &s.u[0], s.h / f(s.s() as f64));
    let fl = F(g.clone());
    let true_radius = |y: &[DD]| radius(g, &stage(g, y), 40);
    // the longest step of a path, as a multiple of the bound at the radius at its end
    let worst = |e: &[f64], opts: StepOpts| {
        (1..e.len())
            .map(|k| {
                let prefix = Steps::new(e[..=k].iter().map(|v| v / e[k]).collect());
                (e[k] - e[k - 1]) * t.hi * true_radius(&Stepper::new(&fl, opts).replay(y, t * f(e[k]), &prefix)) / opts.stable
            })
            .fold(0.0, f64::max)
    };
    let real = StepOpts { rtol, atol: rtol / 100.0, stable, ..StepOpts::default() };
    let stepper = Stepper::new(&fl, real);
    let path = stepper.evolve(y, t).unwrap();
    let steps = path.steps.clone();
    let along = worst(path.steps.ends(), real);
    println!("  stable {stable}, rtol {rtol:e}: {} steps, {} refused, longest over the bound by {along:.3}", steps.count(), path.refused);
    // a first step of half the time with the error test off: only the bound can refuse it
    let tight = stable / 10.0;
    let off = |stable| StepOpts { rtol: 1e3, atol: 1e3, stable, first: 0.5, bound: 1e3, ..StepOpts::default() };
    let (held, free) = (Stepper::new(&fl, off(tight)).evolve(y, t).unwrap(), Stepper::new(&fl, off(f64::INFINITY)).evolve(y, t).unwrap());
    let (after, first) = (worst(held.steps.ends(), off(tight)), free.steps.ends()[1] * t.hi * true_radius(y) / tight);
    println!("  stable {tight}, error test off, first step 0.5 of the time: {} steps, {} refused, longest over the bound by {after:.3}; without the bound {} refused, its first step {first:.1} times the bound", held.steps.count(), held.refused, free.refused);
    let refuses = held.refused > 0 && free.refused == 0 && first > 1.2 && after < 4.0 && along < 4.0;
    let v: Vec<DD> = (0..g.mm).map(|i| f(((i * 7919 + 13) % 101) as f64 / 101.0 - 0.5)).collect();
    let (e, n) = (1e-10, g.mm);
    let at = |x: f64, dt: f64| stepper.replay(&y.iter().zip(&v).map(|(a, b)| *a + *b * f(x)).collect::<Vec<_>>(), t + f(dt), &steps);
    let lin = stepper.linearize(y, t, &steps);
    let (p, m) = (at(e, 0.0), at(-e, 0.0));
    let (mut by_v, mut scale) = (0.0f64, 0.0f64);
    for i in 0..n {
        let exact = (0..n).fold(DD::ZERO, |a, j| a + (f(lin.by_start.0[i * n + j]) + f(lin.by_start.1[i * n + j])) * v[j]);
        by_v = by_v.max(((p[i] - m[i]) / f(2.0 * e) - exact).hi.abs());
        scale = scale.max(exact.hi.abs());
    }
    let (p, m) = (at(0.0, e * t.hi), at(0.0, -e * t.hi));
    let by_time = (0..n).map(|i| ((p[i] - m[i]) / f(2.0 * e * t.hi) - lin.by_time[i]).hi.abs()).fold(0.0, f64::max);
    println!("  exact derivative against differences of the steps: start {by_v:.2e} of {scale:.2e}, time {by_time:.2e}");
    let exact = by_v < 1e-12 * scale && by_time < 1e-12 * scale;
    println!("{}", if refuses && exact { "PASS" } else { "FAIL" });
    refuses && exact
}
