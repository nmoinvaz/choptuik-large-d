//! Periods of the spherical Einstein-scalar equations at D = 4 from polar slices.
//!
//!     polar_period OPS START OUT [options]             Newton's method for the states and the period
//!     polar_period confirm OPS FINER STATE [options]   solve from the period moved up and down, and on a finer grid
//!
//! notes/POLAR_PERIOD.md gives the equations, README.md of the crate the options.
mod cyclic;
mod flow;
mod io;
mod lapack;
mod solver;

use cyclic::Cyclic;
use io::{g17, load_ops, load_state, Ops, State};
use multidouble::dd::DD;
use multisolver::confirm::{confirm, ConfirmOpts, Resolve};
use multisolver::subspace::weak_pairs;
use multisolver::{Double, Problem};
use solver::{damping, newton, probe, Settings, Shoot};
use std::process::exit;
use std::time::Instant;

const USAGE: &str = "polar_period OPS START OUT [options]
polar_period confirm OPS FINER STATE [options]
options: --steps n --refine k:f,... --threads n --move s --scale s --maxit n --tol x --rtol x
         --damp natural|residual --halvings n --weight none|field --mutate ucoef|vcoef|adjoint|step";

struct Args {
    set: Settings,
    threads: usize,
    move_by: f64,
    scale: f64,
    mutate: String,
    refine: String,
}

fn parse(rest: &[String]) -> Result<Args, String> {
    let mut a = Args {
        set: Settings {
            steps: 16,
            refine: Vec::new(),
            tol: 1e-20,
            rtol: 1e-20,
            maxit: 30,
            damping: damping("natural")?,
            halvings: 10,
            field: false,
            wrong_adjoint: false,
        },
        threads: 5,
        move_by: 0.0,
        scale: 0.0,
        mutate: "none".into(),
        refine: "none".into(),
    };
    let mut it = rest.iter();
    while let Some(k) = it.next() {
        let v = it.next().ok_or_else(|| format!("{k} needs a value"))?;
        let bad = || format!("bad {k} {v}");
        let real = || v.parse::<f64>().map_err(|_| bad());
        let whole = || v.parse::<usize>().map_err(|_| bad());
        match k.as_str() {
            "--steps" => a.set.steps = whole()?,
            "--refine" => {
                for item in v.split(',') {
                    let (piece, f) = item.split_once(':').ok_or_else(bad)?;
                    let pair = (piece.parse().map_err(|_| bad())?, f.parse().map_err(|_| bad())?);
                    a.set.refine.push(pair);
                }
                a.refine = v.clone();
            }
            "--threads" => a.threads = whole()?,
            "--move" => a.move_by = real()?,
            "--scale" => a.scale = real()?,
            "--maxit" => a.set.maxit = whole()?,
            "--tol" => a.set.tol = real()?,
            "--rtol" => a.set.rtol = real()?,
            "--damp" => a.set.damping = damping(v)?,
            "--halvings" => a.set.halvings = whole()?,
            "--weight" => {
                a.set.field = match v.as_str() {
                    "field" => true,
                    "none" => false,
                    _ => return Err(bad()),
                }
            }
            "--mutate" => {
                if !["ucoef", "vcoef", "adjoint", "step"].contains(&v.as_str()) {
                    return Err(bad());
                }
                a.set.wrong_adjoint = v == "adjoint";
                a.mutate = v.clone();
            }
            _ => return Err(format!("unknown option {k}")),
        }
    }
    Ok(a)
}

fn read_ops(path: &str, mutate: &str) -> Result<Ops, String> {
    let mut o = load_ops(path)?;
    match mutate {
        "ucoef" => o.cu = DD::from_f64(1.0001),
        "vcoef" => o.cv = DD::from_f64(1.0001),
        _ => {}
    }
    Ok(o)
}

/// the largest over the pieces' starts of the momentum equation, which is not solved, of the last Chebyshev
/// coefficients, and of |ln a^2|, and a^2 on the cone
fn diagnose(o: &Ops, st: &State) -> (f64, f64, f64, f64) {
    let (nn, m) = (o.n, o.n - 1);
    let (mut momentum, mut tail, mut gmax, mut cone) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for w in &st.w {
        let (f, met) = flow::rhs(o, w);
        let sigma_t: Vec<DD> = (0..nn).map(|j| w[j] * f[j] + o.y[j] * (w[nn + j] * f[nn + j])).collect();
        let sigma_t = flow::apply(&o.i, &sigma_t);
        let e_sigma: Vec<DD> = (0..nn).map(|j| met.e[j] * sigma_t[j]).collect();
        let k_e_sigma = flow::apply(&o.k, &e_sigma);
        let dp = flow::apply(&o.d, &met.p);
        for j in 0..nn {
            let lt = sigma_t[j] - k_e_sigma[j] / met.p[j];
            let ly = met.q[j] - dp[j] / met.p[j];
            let r = lt.mul_pwr2(0.5) + o.y[j] * ly - o.y[j] * met.b[j] * w[nn + j] * w[j];
            momentum = momentum.max(r.hi.abs());
            gmax = gmax.max((met.e[j].hi / met.p[j].hi).ln().abs());
        }
        cone = cone.max((met.e[m] / met.p[m]).hi);
        for field in w.chunks(nn) {
            for k in m - 5..=m {
                let c: f64 = (0..=m)
                    .map(|j| {
                        let half = if j == 0 || j == m { 0.5 } else { 1.0 };
                        field[j].hi * (std::f64::consts::PI * (k * j) as f64 / m as f64).cos() * half
                    })
                    .sum();
                tail = tail.max(c.abs() * 2.0 / m as f64);
            }
        }
    }
    (momentum, tail, gmax, cone)
}

/// how far the period moves per unit of residual at this state, and where its own residual would put it
fn drift(pr: &Shoot, z: &[&[f64]]) -> Result<bool, String> {
    let r = pr.residual(z, true)?;
    let tangents = pr.tangents(z)?;
    let lin = pr.factor(z)?;
    let m = pr.unknowns();
    let mut unit = vec![0.0; m];
    unit[m - 1] = 1.0;
    let g = lin.solve_t(&unit);
    let (mut one, mut two, mut here) = (0.0, 0.0, 0.0);
    let mut f = vec![0.0; m];
    for i in 0..m - 1 {
        // the last entry is the phase condition
        one += g[i].abs();
        two += g[i] * g[i];
        here -= g[i] * r[i].hi;
        f[i] = if g[i] < 0.0 { -1.0 } else { 1.0 };
    }
    let x = lin.solve(&f);
    let ok = (x[m - 1] - one).abs() < 1e-2 * one;
    let back = Cyclic::product(&tangents, &pr.phase, &x);
    let worst = back.iter().zip(&f).fold(0.0f64, |a, (&p, &q)| a.max((p - q).abs()));
    println!("linear: f64 solve leaves {worst:.1e} of a right side of size 1");
    let pairs = weak_pairs::<Double>(&lin, 3, 3, 1);
    let unit: Vec<DD> = unit.into_iter().map(DD::from_f64).collect();
    let d = pairs.drift(&lin, &unit);
    println!(
        "weak: sigma {:.3e} {:.3e} {:.3e}; per residual of 2-norm 1 the period moves {:.3e}, along the three weakest \
         {:.3e} {:.3e} {:.3e}",
        pairs.sigma[0].hi,
        pairs.sigma[1].hi,
        pairs.sigma[2].hi,
        2.0 * d.most,
        2.0 * d.along[0],
        2.0 * d.along[1],
        2.0 * d.along[2]
    );
    println!(
        "drift: period moves {:.3e} per unit of residual at worst, {:.3e} for random signs; this state's residual moves \
         it by {:.1e}; solve {:.3e} {}",
        2.0 * one,
        2.0 * two.sqrt(),
        2.0 * here,
        2.0 * x[m - 1],
        if ok { "agrees" } else { "DISAGREES" }
    );
    Ok(ok)
}

fn run(a: &Args, opsfile: &str, startfile: &str, out: &str) -> Result<bool, String> {
    let o = read_ops(opsfile, &a.mutate)?;
    let mut st = load_state(startfile)?;
    st.regrid(&o);
    st.h = st.h * (DD::ONE + DD::from_f64(a.move_by));
    let grow = DD::ONE + DD::from_f64(a.scale);
    for x in st.w.iter_mut().flatten() {
        *x = *x * grow;
    }
    let t0 = Instant::now();
    let pr = Shoot::new(&o, &a.set, st)?;
    println!(
        "M {} S {} map {} steps {} refine {} stages {} threads {} mutate {} move {} scale {} unknowns {}",
        o.n - 1,
        pr.start.pieces,
        o.map,
        a.set.steps,
        a.refine,
        o.s,
        a.threads,
        a.mutate,
        a.move_by,
        a.scale,
        pr.unknowns()
    );
    if std::env::var_os("POLAR_DRIFT").is_some() {
        let z = pr.start.unknowns();
        return drift(&pr, &[&z[0], &z[1]]);
    }
    if std::env::var_os("POLAR_PROBE").is_some() {
        return probe(&pr, a.mutate == "step", t0);
    }
    let s = newton(&pr, out, t0)?;
    let (momentum, tail, gmax, cone) = diagnose(&o, &s.state);
    let p = s.state.period();
    println!(
        "{} period {} {:+.6e} max|res| {:.3e} momentum {:.3e} tail {:.3e} max|ln a^2| {:.3} a^2(cone) {:.3} seconds {:.0}",
        if s.converged { "converged" } else { "NOT converged" },
        g17(p.hi),
        p.lo,
        s.residual,
        momentum,
        tail,
        gmax,
        cone,
        t0.elapsed().as_secs_f64()
    );
    Ok(s.converged)
}

/// the solves that multisolver's `confirm` asks for, on the grid of `coarse` and of `fine`
struct Again<'a> {
    coarse: &'a Ops,
    fine: &'a Ops,
    set: &'a Settings,
}

impl Resolve for Again<'_> {
    type State = State;

    fn number(&self, at: &State) -> DD {
        at.period()
    }

    /// the period and the fields moved by the same factor
    fn moved(&self, at: &State, to: DD) -> State {
        let by = to / at.period();
        let mut st = at.clone();
        st.h = to.mul_pwr2(0.5);
        for x in st.w.iter_mut().flatten() {
            *x = *x * by;
        }
        st
    }

    fn solve(&mut self, start: &State, finer: bool) -> Result<State, String> {
        let o = if finer { self.fine } else { self.coarse };
        let mut st = start.clone();
        st.regrid(o);
        println!("solve on M {} from period {}", o.n - 1, g17(st.period().hi));
        let pr = Shoot::new(o, self.set, st)?;
        let s = newton(&pr, "/dev/null", Instant::now())?;
        let p = s.state.period();
        println!(
            "{} period {} {:+.6e} max|res| {:.3e} after {} steps",
            if s.converged { "converged" } else { "NOT converged" },
            g17(p.hi),
            p.lo,
            s.residual,
            s.report.scale.len()
        );
        if s.converged {
            Ok(s.state)
        } else {
            Err(format!("not converged: {:?}", s.report.stop))
        }
    }
}

fn run_confirm(a: &Args, opsfile: &str, finer: &str, statefile: &str) -> Result<bool, String> {
    let (coarse, fine) = (read_ops(opsfile, &a.mutate)?, read_ops(finer, &a.mutate)?);
    let mut st = load_state(statefile)?;
    st.regrid(&coarse);
    let mut again = Again { coarse: &coarse, fine: &fine, set: &a.set };
    let c = confirm(&mut again, &st, &ConfirmOpts::default())?;
    for t in &c.trials {
        let end = match &t.end {
            Ok(p) => format!("{} {:+.6e}", g17(p.hi), p.lo),
            Err(e) => e.clone(),
        };
        println!("trial {} grid from {}: {end}", if t.finer { "finer" } else { "same" }, g17(t.start.hi));
    }
    println!(
        "confirm: {}; the two starts differ by {:.3e}, the finer grid by {:.3e}",
        if c.accepted { "accepted" } else { "REJECTED" },
        c.by_start,
        c.by_grid
    );
    Ok(c.accepted)
}

fn main() {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let confirming = argv.first().is_some_and(|s| s == "confirm");
    let files = if confirming { 4 } else { 3 };
    if argv.len() < files {
        eprintln!("{USAGE}");
        exit(2);
    }
    let a = parse(&argv[files..]).unwrap_or_else(|e| {
        eprintln!("{e}\n{USAGE}");
        exit(2);
    });
    rayon::ThreadPoolBuilder::new().num_threads(a.threads).build_global().expect("thread pool");
    let done =
        if confirming { run_confirm(&a, &argv[1], &argv[2], &argv[3]) } else { run(&a, &argv[0], &argv[1], &argv[2]) };
    match done {
        Ok(true) => {}
        Ok(false) => exit(1),
        Err(e) => {
            eprintln!("{e}");
            exit(3);
        }
    }
}
