//! Command line of the RT shooting solver (solver/rt/shoot, the equations in `eqs`).
//!
//!   rtshoot resid STATE [--mutate=coef|cone]                 the residual by block, the constraint, the tails
//!   rtshoot newton STATE OUT [--prec=d|q] [--iter=N]         Newton's method from STATE
//!   rtshoot regrid STATE OUT [--nodes=x,...] [--M=m]         the state at other nodes, on another number of t points
//!   rtshoot walk OUTDIR STATE [STATE2 ...] --to=D            continuation in D (multisolver's `walk`) from solved states
//!   rtshoot walk OUTDIR --to=D                               the same walk, resumed from OUTDIR/last.txt
//!   rtshoot mirror STATE OUT                                 (eps, W) -> (-eps, -W) of a state in W and eps: the same w, D and Delta
//!   rtshoot convert STATE OUT --vars=W|w                     a state in W = eps w and eps, or back in w and D (double-double)
//!
//! Options of all: --kt, --kc, --ks (orders), --plan_tol, and of the solves --jac=f64|full (without it f64, then full
//! where that fails; in walk f64), --ends=f64|dtn|dd (the arithmetic of the f64 Jacobian's columns at the two ends),
//! --jkt and --jks (its orders in the steps and in the two series) and --slow=N (stop after N steps in a row with new
//! Jacobians that each cut |F| by less than 10: 2 in walk, 0, never, in newton). newton calls a root whose constraint
//! is above --constraint (1e-3) false: NOT SOLVED, exit code 1. --mutate=early, a control, ends an f64 solve where the
//! first Jacobian's updates stop contracting, whatever |F| is. A state is a text file: `rtshoot 1`, then lines
//! `D hi lo`, `M m`, `nodes x ...`, `parts p`, `n L`, then L lines of p f64 bit patterns in hexadecimal.
//! solver/rt/rt_shoot.py reads and writes them, and maps other states to them. A state in W = eps w and eps (the
//! equations have no pole at D = 3: solver/rt/rt_shoot_weqs_check.py) has the line `vars W` and `eps hi lo` in place of
//! `D hi lo`, and its field slot W holds eps w; every command takes either kind and a walk's parameter is then eps. The
//! constraint printed for it is eps times the old one. --mutate=wsrc (W^2's source dropped) and --mutate=eps (the sign of
//! eps in T_2) are controls of the W equations. --root=sgn takes the light cone's root of W^2 + 2 eps h W + c = 0 with the sign of
//! eps, so that (eps, W) -> (-eps, -W) (`mirror`) is a symmetry of the residual; without it the root is the smooth one in eps.
//!
//! walk: --step, --min_step (every step is a multiple of it), --max_step, --order (the predictor's points), --theta
//! (Newton's first contraction the step aims at, 0.125), --err (the prediction's error max |dz| it aims at, none),
//! --jump (a larger error refuses the step, none). A point whose constraint is above both --constraint (1e-6) and
//! --constraint_ratio (1000) times the last point's is a false root and refuses the step. A point is solved again when
//! a field's top quarter of harmonics exceeds --top of its largest, on the next number of t points of --Ms, and when an
//! end series' last terms exceed --tail, with 40 more terms: at most --kmax at the centre, and at most --ks_max at the
//! light cone, whose node then moves nearer to 1. OUTDIR gets D<D>.rts and a row of walk.csv per point, and last.txt.
mod eqs;
use eqs::{Rt, MUT_COEF, MUT_CONE, MUT_EPS, MUT_NONE, MUT_WSRC, NF};
use multishoot::lane::{Fun, DV};
use multishoot::periodic::{sin_cos_grid, spectrum, Parity, Resampler};
use multishoot::{BlockLanes, Double, ExtraRow, Fl, MixedLu, Native, Plan, Precision, Problem, Quad, Rate, Shooting, Storage, DD};
use multisolver::newton::{NewtonOpts, Stop};
use multisolver::prec::max_abs;
use multisolver::quasi::{newton_quasi, QuasiOpts};
use multisolver::walk::{Point, Taken, Verdict, WalkOpts};
use std::cell::{Cell, RefCell};
use std::collections::HashMap;
use std::io::Write;
use std::rc::Rc;
use std::time::Instant;

#[derive(Clone)]
struct StateFile {
    /// the parameter: D, or eps = sqrt(D - 3) when `w`
    d: DD,
    /// the variables of the file: W = eps w and eps (`vars W`), not w and D (no line, or `vars w`)
    w: bool,
    m: usize,
    nodes: Vec<f64>,
    z: Vec<Vec<f64>>,
}

impl StateFile {
    fn read(path: &str) -> Result<Self, String> {
        let t = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
        let mut it = t.lines();
        if it.next() != Some("rtshoot 1") {
            return Err(format!("{path}: not a state of rtshoot 1"));
        }
        let mut s = StateFile { d: DD::ZERO, w: false, m: 0, nodes: vec![], z: vec![] };
        let (mut has_d, mut has_eps) = (false, false);
        let num = |v: &str| v.parse::<f64>().map_err(|e| format!("{path}: {v}: {e}"));
        let mut parts = 0;
        for line in it.by_ref() {
            let w: Vec<&str> = line.split_whitespace().collect();
            match w[0] {
                "D" | "eps" => {
                    s.d = DD { hi: num(w[1])?, lo: num(w[2])? };
                    (has_d, has_eps) = (w[0] == "D", w[0] == "eps");
                }
                "vars" => match w.get(1) {
                    Some(&"W") => s.w = true,
                    Some(&"w") => s.w = false,
                    v => return Err(format!("{path}: vars {v:?}: w or W")),
                },
                "M" => s.m = num(w[1])? as usize,
                "nodes" => s.nodes = w[1..].iter().map(|v| num(v)).collect::<Result<_, _>>()?,
                "parts" => parts = num(w[1])? as usize,
                "n" => {
                    s.z = vec![Vec::with_capacity(num(w[1])? as usize); parts];
                    break;
                }
                k => return Err(format!("{path}: unknown line {k}")),
            }
        }
        // a file in W and eps names eps, not D, so that no reader takes one for the other
        if s.w != has_eps || s.w == has_d {
            return Err(format!("{path}: the variables {} and the parameter line {} do not go together", if s.w { "W" } else { "w" }, if has_eps { "eps" } else { "D" }));
        }
        for line in it {
            for (p, h) in line.split_whitespace().enumerate() {
                s.z[p].push(f64::from_bits(u64::from_str_radix(h, 16).map_err(|e| format!("{path}: {e}"))?));
            }
        }
        Ok(s)
    }

    fn write(&self, path: &str) -> Result<(), String> {
        let mut o = String::from("rtshoot 1\n");
        if self.w {
            o += "vars W\n";
        }
        o += &format!("{} {:?} {:?}\nM {}\nnodes", pname(self.w), self.d.hi, self.d.lo, self.m);
        for v in &self.nodes {
            o += &format!(" {v:?}");
        }
        o += &format!("\nparts {}\nn {}\n", self.z.len(), self.z[0].len());
        for i in 0..self.z[0].len() {
            let l: Vec<String> = self.z.iter().map(|p| format!("{:016x}", p[i].to_bits())).collect();
            o += &l.join(" ");
            o.push('\n');
        }
        let tmp = format!("{path}.tmp");
        std::fs::File::create(&tmp).and_then(|mut f| f.write_all(o.as_bytes())).map_err(|e| format!("{tmp}: {e}"))?;
        std::fs::rename(&tmp, path).map_err(|e| format!("{path}: {e}"))
    }

    fn parts(&self, n: usize) -> Vec<Vec<f64>> {
        let mut z = self.z.clone();
        z.resize(n, vec![0.0; self.z[0].len()]);
        z
    }
}

#[derive(Clone)]
struct Opts {
    kt: usize,
    kc: usize,
    ks: usize,
    plan_tol: f64,
    iter: usize,
    quad: bool,
    mutate: u8,
    kw: HashMap<String, String>,
}

fn layout<const B: usize>(s: &StateFile, o: &Opts) -> Result<Shooting<Rt<B>, B>, String> {
    let mut eq = Rt::<B>::new(s.d, o.kc, o.ks, s.nodes[0], *s.nodes.last().unwrap());
    (eq.mutate, eq.wvar) = (o.mutate, s.w);
    eq.sgn_root = o.kw.get("root").is_some_and(|v| v == "sgn");
    let mut sh = Shooting::new(eq, s.nodes.clone(), o.kt);
    let m = 8 * B;
    // t's origin: the first harmonic of omega_4^-(t, 0) has no cosine part
    let terms = (0..m).map(|j| (2 * m + j, sin_cos_grid(Parity::Odd, m, j, 1).1)).collect();
    sh.extra.push(ExtraRow { terms, rhs: DD::ZERO });
    if sh.len() != s.z[0].len() || !sh.is_square() {
        return Err(format!("the state has {} values, the layout {} unknowns and {} rows", s.z[0].len(), sh.len(), sh.rows()));
    }
    let z = s.parts(2);
    sh.try_plan_segments(&z[0], &z[1], &Plan { kt: o.kt, tol: o.plan_tol, hmax: 0.5 }).map_err(|e| e.to_string())?;
    Ok(sh)
}

/// the name of the continuation parameter in a state's file and in the logs
fn pname(w: bool) -> &'static str {
    if w {
        "eps"
    } else {
        "D"
    }
}

fn amax(v: &[DD]) -> f64 {
    v.iter().map(|x| x.hi.abs()).fold(0.0, |a, b| if b.is_nan() || a.is_nan() { f64::NAN } else { a.max(b) })
}

/// Delta = 4 pi mu + 2 pi <omega_3^+ - omega_3^->(xi = 0)
fn delta(s: &StateFile) -> DD {
    let z = s.parts(2);
    let g = |i: usize| DD::new(z[0][i], z[1][i]);
    let mut a = DD::ZERO;
    for j in 0..s.m {
        a = a + g(s.m + j);
    }
    DD::TWO_PI * (g(z[0].len() - 1).mul_f(2.0) + a / DD::from_f64(s.m as f64))
}

fn show(x: DD) -> String {
    // 30 digits: the leading 15 by hi, then the rest
    let scaled = 1e12;
    let i = (x.hi * scaled).floor();
    let r = (x - DD::from_f64(i) / DD::from_f64(scaled)) * DD::from_f64(scaled);
    let lo = (r.hi * 1e14).round().clamp(0.0, 1e14 - 1.0);
    let ip = (i / scaled).floor();
    format!("{}.{:012}{:014}", ip as i64, (i - ip * scaled) as i64, lo as i64)
}

/// The constraint's largest value at the nodes; the largest harmonics of each field in t above three quarters of the
/// grid, over the nodes, relative to the field; the last terms of the two series
struct Quality {
    constraint: f64,
    top: f64,
    centre: f64,
    cone: f64,
}

impl std::fmt::Display for Quality {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let Quality { constraint, top, centre, cone } = self;
        write!(f, "constraint {constraint:.1e}, top quarter of harmonics {top:.1e}, series ends: centre {centre:.1e}, light cone {cone:.1e}")
    }
}

fn quality<const B: usize>(s: &StateFile, o: &Opts) -> Result<Quality, String> {
    Ok(tails(&layout::<B>(s, o)?, s))
}

fn tails<const B: usize>(sh: &Shooting<Rt<B>, B>, s: &StateFile) -> Quality {
    let z = s.parts(2);
    let m = 8 * B;
    let (mut top, mut c) = (0f64, 0f64);
    let mu = DD::new(z[0][sh.off_global()], z[1][sh.off_global()]);
    for i in 0..sh.k() {
        let o = sh.off_node(i);
        let st: Vec<Fl<DV, B>> = (0..NF).map(|f| Fl::load(&z[0][o + f * m..o + (f + 1) * m], &z[1][o + f * m..o + (f + 1) * m])).collect();
        for (f, v) in st.iter().enumerate() {
            let par = if f >= eqs::S4 { Parity::Odd } else { Parity::Even };
            let vals: Vec<DD> = (0..m).map(|j| v.get(j)).collect();
            let sp = spectrum(par, &vals);
            let kmax = sp.iter().map(|e| e.0).max().unwrap() as f64;
            let mag = |e: &(i64, DD, DD)| e.1.hi.hypot(e.2.hi);
            let all = sp.iter().map(mag).fold(0.0, f64::max);
            let hi = sp.iter().filter(|e| e.0 as f64 > 0.75 * kmax).map(mag).fold(0.0, f64::max);
            top = top.max(hi / all);
        }
        let v = sh.eq.constraint(sh.nodes[i], &st, DV::splat(mu)).amax();
        c = if v > c || v.is_nan() { v } else { c };
    }
    let last = |v: &[Fl<DV, B>], x: f64| {
        let n = v.len() - 1;
        (0..2).map(|j| v[n - j].amax() * x.powi((n - j) as i32)).fold(0.0, f64::max)
    };
    let mut ce = 0f64;
    let mut co = 0f64;
    let fl = |o: usize| Fl::<DV, B>::load(&z[0][o..o + m], &z[1][o..o + m]);
    let cen = sh.eq.centre::<DV>(&[fl(0), fl(m), fl(2 * m)], DV::splat(mu), &Rate::ZERO);
    for v in &cen {
        ce = ce.max(last(v, sh.eq.first / eqs::scale(sh.eq.first)));
    }
    let or = sh.off_right();
    if let Ok(p) = multishoot::Equations::<B>::try_prepare(&sh.eq, &z[0], &z[1]) {
        let u = 1.0 - sh.eq.last;
        for v in &sh.eq.cone::<DV>(&[fl(or), fl(or + m), fl(or + 2 * m), fl(or + 3 * m)], DV::splat(mu), &p) {
            co = co.max(last(v, u / eqs::scale(u)));
        }
    }
    Quality { constraint: c, top, centre: ce, cone: co }
}

fn resid<const B: usize>(s: &StateFile, o: &Opts) -> Result<(), String> {
    let sh = layout::<B>(s, o)?;
    let z = s.parts(2);
    let zr: Vec<&[f64]> = z.iter().map(|v| &v[..]).collect();
    let f: Vec<DD> = Problem::<Double>::residual(&sh, &zr, true)?;
    let m = 8 * B;
    println!("{} {} M {} nodes {:?} steps {:?}", pname(s.w), s.d.hi, s.m, s.nodes, sh.segs.iter().map(|v| v.len() - 1).collect::<Vec<_>>());
    for b in 0..=sh.k() {
        let r = sh.row_block(b);
        let e: Vec<String> = (0..NF).map(|i| format!("{:.1e}", amax(&f[r + i * m..r + (i + 1) * m]))).collect();
        println!("  block {b}: {}", e.join(" "));
    }
    println!("  phase {:.1e}; max|F| {:.2e}; Delta {}", amax(&f[sh.row_extra()..]), amax(&f), show(delta(s)));
    println!("  {}", tails(&sh, s));
    Ok(())
}

/// A solve's last state, whether it converged, and its first step's contraction theta_0
type Solved = (StateFile, bool, f64);

const AT_FLOOR: &str = "the residual is at its floor";

/// Newton's method from a state, the residual in P. The Newton matrix is the f64 Jacobian, factored in the staircase
/// of its nonzero blocks and kept while Broyden's updates contract; `--jac=full` is the exact Jacobian in P at every
/// step, which the f64 one falls back to when it does not reach the bar, unless `--jac=f64` is given.
fn solve_in<P: Precision<Native>, const B: usize>(s: &StateFile, o: &Opts, np: usize) -> Result<Solved, String> {
    let sh = layout::<B>(s, o)?;
    let (tol, bar) = if np == 4 { (1e-55, 1e-45) } else { (5e-28, 1e-24) };
    // The terms of an end's series grow like exp(z) in the highest harmonic, M / 2, above its sum: f64 tangents keep
    // the end's columns to about exp(z - 40)
    let grow = |h: f64| (4 * B) as f64 * h / s.z[0][sh.off_global()];
    let auto = |z: f64| if z < 30.0 { BlockLanes::Dtn4 } else { BlockLanes::Double };
    let ends = match o.kw.get("ends").map(|v| v.as_str()) {
        None => [auto(grow(sh.eq.first)), auto(grow(0.5 * (1.0 - sh.eq.last)))],
        Some("f64") => [BlockLanes::Lanes; 2],
        Some("dtn") => [BlockLanes::Dtn4; 2],
        Some("dd") => [BlockLanes::Double; 2],
        Some(v) => return Err(format!("--ends={v}: f64, dtn or dd")),
    };
    let int = |k: &str, d: usize| o.kw.get(k).map_or(Ok(d), |v| v.parse::<usize>().map_err(|e| format!("--{k}: {e}")));
    let (jkt, jks) = (int("jkt", o.kt)?, int("jks", o.ks.max(o.kc))?);
    // the f64 Jacobian's layout: the same steps, fewer orders
    let mut sj = Shooting::new(Rt::<B>::new(s.d, jks.min(o.kc), jks.min(o.ks), sh.eq.first, sh.eq.last), sh.nodes.clone(), jkt);
    (sj.eq.mutate, sj.eq.wvar) = (o.mutate, s.w);
    sj.eq.sgn_root = sh.eq.sgn_root;
    (sj.segs, sj.extra) = (sh.segs.clone(), sh.extra.clone());
    let slow_steps = o.kw.get("slow").map_or(Ok(0), |v| v.parse().map_err(|e| format!("--slow: {e}")))?;
    // converged, stopped by the slow rule, theta_0
    let run = |full: bool, z: &mut Vec<Vec<f64>>| -> Result<(bool, bool, f64), String> {
        let t = Instant::now();
        let (r, how) = if full {
            let opts = NewtonOpts { tol, floor_cut: 10.0, slow_steps, max_iter: o.iter, ..Default::default() };
            (sh.newton::<P>(z, &opts)?, "full Jacobians".to_string())
        } else {
            let opts = NewtonOpts { tol, floor_cut: 2.0, slow_steps, max_iter: 4 * o.iter, ..Default::default() };
            let q = QuasiOpts { theta_max: 0.5, max_updates: 40 };
            let lanes = |b: usize| match b {
                0 => ends[0],
                b if b == sh.k() => ends[1],
                _ => BlockLanes::Lanes,
            };
            let (last, formed) = (RefCell::new(None::<Rc<MixedLu>>), Cell::new(0));
            let factor = |z: &[&[f64]]| -> Result<Rc<MixedLu>, String> {
                let lu = Rc::new(sj.mixed_lu_by::<Fun<8>>(z, Storage::Staircase, opts.par, lanes)?);
                *last.borrow_mut() = Some(lu.clone());
                formed.set(formed.get() + 1);
                Ok(lu)
            };
            let early = o.kw.get("mutate").is_some_and(|v| v == "early");
            let near = NewtonOpts { tol: if early { 1e3 } else { 20.0 * tol }, ..opts };
            let (mut r, i) = newton_quasi::<P, _, _>(&sh, z, &near, &q, factor)?;
            if r.converged && *r.fnorm.last().unwrap() > tol {
                // the last digits on the factors at hand: at the residual's floor new ones change nothing
                let calls = Cell::new(0);
                let same = |z: &[&[f64]]| {
                    let lu = last.borrow().clone();
                    match (calls.replace(calls.get() + 1), lu) {
                        (0, Some(lu)) => Ok(lu),
                        (0, None) => factor(z),
                        _ => Err(AT_FLOOR.to_string()),
                    }
                };
                match newton_quasi::<P, _, _>(&sh, z, &opts, &q, same) {
                    Ok((e, _)) => r.fnorm.extend(&e.fnorm[1..]),
                    Err(e) if e == AT_FLOOR => {
                        let zr: Vec<&[f64]> = z.iter().map(|v| &v[..]).collect();
                        r.fnorm.push(max_abs::<P>(&Problem::<P>::residual(&sh, &zr, opts.par)?));
                    }
                    Err(e) => return Err(e),
                }
            }
            (r, format!("{} f64 Jacobians, {} updates", formed.get(), i.quasi_steps))
        };
        let f = r.fnorm.iter().map(|v| format!("{v:.1e}")).collect::<Vec<_>>().join(" ");
        println!("  Newton |F| {f}; {:?}; {how}; {} unknowns, {:.1} s", r.stop, sh.len(), t.elapsed().as_secs_f64());
        // at the floor of the arithmetic, or below the bar
        let ok = r.converged || *r.fnorm.last().unwrap() < bar;
        Ok((ok, matches!(r.stop, Stop::Slow { .. }), r.first_contraction()))
    };
    let mut z = s.parts(np);
    let mut full = o.kw.get("jac").is_some_and(|v| v == "full");
    let (mut ok, slow, mut theta) =
        run(full, &mut z).or_else(|e| if full { Err(e) } else { println!("  failed: {e}"); Ok((false, false, 0.0)) })?;
    if !ok && !slow && !o.kw.contains_key("jac") {
        full = true;
        z = s.parts(np);
        (ok, _, theta) = run(full, &mut z)?;
    }
    Ok((StateFile { z, ..s.clone() }, ok, theta))
}

fn solve<const B: usize>(s: &StateFile, o: &Opts) -> Result<Solved, String> {
    if o.quad {
        solve_in::<Quad, B>(s, o, 4)
    } else {
        solve_in::<Double, B>(s, o, 2)
    }
}

fn newton<const B: usize>(s: &StateFile, out: &str, o: &Opts) -> Result<bool, String> {
    let bar = o.kw.get("constraint").map_or(Ok(1e-3), |v| v.parse::<f64>().map_err(|e| format!("--constraint: {e}")))?;
    let (r, mut ok, _) = solve::<B>(s, o)?;
    r.write(out)?;
    let q = quality::<B>(&r, o)?;
    if ok && (q.constraint.is_nan() || q.constraint > bar) {
        println!("  a false root: the constraint is above {bar:.1e}");
        ok = false;
    }
    println!("{} {} {} Delta {} M {}; {q}", if ok { "SOLVED" } else { "NOT SOLVED" }, pname(r.w), r.d.hi, show(delta(&r)), r.m);
    Ok(ok)
}

macro_rules! sized {
    ($m:expr, $f:ident ( $($a:expr),* )) => {
        match $m {
            32 => $f::<4>($($a),*),
            48 => $f::<6>($($a),*),
            64 => $f::<8>($($a),*),
            96 => $f::<12>($($a),*),
            #[cfg(feature = "all-sizes")]
            16 => $f::<2>($($a),*),
            #[cfg(feature = "all-sizes")]
            24 => $f::<3>($($a),*),
            #[cfg(feature = "all-sizes")]
            40 => $f::<5>($($a),*),
            #[cfg(feature = "all-sizes")]
            80 => $f::<10>($($a),*),
            #[cfg(any(feature = "all-sizes", feature = "large-sizes"))]
            128 => $f::<16>($($a),*),
            #[cfg(any(feature = "all-sizes", feature = "large-sizes"))]
            192 => $f::<24>($($a),*),
            m => Err(format!("M = {m} is not compiled (cargo features large-sizes and all-sizes)")),
        }
    };
}

/// A state in the other variables, in double-double: W = eps w with eps = sqrt(D - 3), or w = W / eps with D = 3 + eps^2
fn convert(s: &StateFile, to_w: bool) -> Result<StateFile, String> {
    if s.w == to_w {
        return Err(format!("the state is in {} already", if to_w { "W and eps" } else { "w and D" }));
    }
    let (m, k) = (s.m, s.nodes.len());
    if s.z[0].len() != 3 * m + 7 * m * k + 4 * m + 1 {
        return Err(format!("the state has {} values, not {} for M {m} and {k} nodes", s.z[0].len(), 3 * m + 7 * m * k + 4 * m + 1));
    }
    let (eps, p) = if to_w {
        let n3 = s.d - DD::from_f64(3.0);
        if n3.hi <= 0.0 {
            return Err(format!("D {} is not above 3", s.d.hi));
        }
        (n3.sqrt(), n3.sqrt())
    } else {
        if s.d.hi == 0.0 {
            return Err("eps is 0: w = W / eps does not exist".into());
        }
        (s.d, DD::from_f64(3.0) + s.d * s.d)
    };
    let z = s.parts(2);
    let (mut h, mut l) = (z[0].clone(), z[1].clone());
    for i in 0..k {
        for j in 0..m {
            let at = 3 * m + 7 * m * i + j;
            let x = DD::new(z[0][at], z[1][at]);
            let y = if to_w { x * eps } else { x / eps };
            (h[at], l[at]) = (y.hi, y.lo);
        }
    }
    Ok(StateFile { d: p, w: to_w, z: vec![h, l], ..s.clone() })
}

/// The state of (-eps, -W): the same w and D, so the same solution; every row of the system but the W row's sign is even in (eps, W)
fn mirror(s: &StateFile) -> Result<StateFile, String> {
    if !s.w {
        return Err("mirror: the state is in w and D".into());
    }
    let (m, k) = (s.m, s.nodes.len());
    let mut z = s.parts(2);
    for i in 0..k {
        for j in 0..m {
            let at = 3 * m + 7 * m * i + j;
            (z[0][at], z[1][at]) = (-z[0][at], -z[1][at]);
        }
    }
    Ok(StateFile { d: DD { hi: -s.d.hi, lo: -s.d.lo }, z, ..s.clone() })
}

/// A state moved to other nodes in double-double, by the end series and the Taylor paths
fn renoded<const B: usize>(s: &StateFile, nodes: &[f64], o: &Opts) -> Result<StateFile, String> {
    let sh = layout::<B>(s, o)?;
    let z = s.parts(2);
    let (h, l) = sh.renode(&z[0], &z[1], nodes, &Plan { kt: o.kt, tol: o.plan_tol, hmax: 0.5 })?;
    Ok(StateFile { nodes: nodes.to_vec(), z: vec![h, l], ..s.clone() })
}

/// A state moved to m points in t, its harmonics cut or continued by zeros
fn resampled(s: &StateFile, m: usize) -> StateFile {
    let z = s.parts(2);
    let rs = [Resampler::new(Parity::Even, s.m, m), Resampler::new(Parity::Odd, s.m, m)];
    let mut odd = vec![0, 0, 1];
    for _ in &s.nodes {
        odd.extend([0, 0, 0, 0, 0, 1, 1]);
    }
    odd.extend([0, 0, 0, 1]);
    let at = |i: usize| DD::new(z[0][i], z[1][i]);
    let mut v: Vec<DD> = Vec::new();
    for (b, &p) in odd.iter().enumerate() {
        v.extend(rs[p].apply(&(b * s.m..(b + 1) * s.m).map(at).collect::<Vec<_>>()));
    }
    v.push(at(z[0].len() - 1));
    StateFile { m, z: vec![v.iter().map(|x| x.hi).collect(), v.iter().map(|x| x.lo).collect()], ..s.clone() }
}

/// A state moved to other nodes and to m points in t (double-double)
fn moved(s: &StateFile, nodes: &[f64], m: usize, o: &Opts) -> Result<StateFile, String> {
    let r = if s.nodes == nodes { s.clone() } else { sized!(s.m, renoded(s, nodes, o))? };
    Ok(if s.m == m { r } else { resampled(&r, m) })
}

fn regrid(s: &StateFile, out: &str, o: &Opts) -> Result<bool, String> {
    let nodes = match o.kw.get("nodes") {
        Some(v) => v.split(',').map(|x| x.parse::<f64>().map_err(|e| format!("--nodes: {x}: {e}"))).collect::<Result<Vec<_>, _>>()?,
        None => s.nodes.clone(),
    };
    let m = o.kw.get("M").map_or(Ok(s.m), |v| v.parse().map_err(|e| format!("--M: {e}")))?;
    moved(s, &nodes, m, o)?.write(out).map(|_| true)
}

/// The walk's side of the solver: the layout of its states, the bars of its checks and what it saves
struct Walker {
    dir: String,
    /// the variables W and eps
    w: bool,
    /// the orders kc and ks as raised so far
    o: Opts,
    m: usize,
    nodes: Vec<f64>,
    sizes: Vec<usize>,
    kmax: usize,
    ks_max: usize,
    top: f64,
    tail: f64,
    jump: f64,
    constraint: f64,
    constraint_ratio: f64,
    /// the last point's quality
    last: Option<Quality>,
    from: Instant,
}

impl Walker {
    fn state(&self, pt: &Point) -> StateFile {
        StateFile { d: pt.p, w: self.w, m: self.m, nodes: self.nodes.clone(), z: pt.z.clone() }
    }

    /// The file that holds a kept state: D<D>.rts as solved, or its copy on the walk's present grid, written if missing
    fn kept(&self, s: &StateFile) -> Result<String, String> {
        let moved = format!("{}{}_M{}_x{}.rts", pname(s.w), s.d.hi, s.m, s.nodes.last().unwrap());
        for name in [format!("{}{}.rts", pname(s.w), s.d.hi), moved] {
            let path = format!("{}/{name}", self.dir);
            if !std::path::Path::new(&path).exists() {
                s.write(&path)?;
                return Ok(name);
            }
            let t = StateFile::read(&path)?;
            if (t.m, &t.nodes) == (s.m, &s.nodes) {
                return Ok(name);
            }
        }
        Err(format!("{}: two files of D {} and neither of M {} at the nodes {:?}", self.dir, s.d.hi, s.m, s.nodes))
    }

    /// Moves every state to other nodes and to m points in t
    fn move_all<P: Precision<Native>>(&mut self, hist: &mut [Point], new: &mut Point, nodes: Vec<f64>, m: usize) -> Result<(), String> {
        for pt in hist.iter_mut().chain([new]) {
            pt.z = moved(&self.state(pt), &nodes, m, &self.o)?.parts(P::PARTS);
        }
        println!("  the states moved to M {m}, nodes {nodes:?}");
        (self.nodes, self.m) = (nodes, m);
        Ok(())
    }

    /// Writes the last state and any other not yet on disk, and last.txt, from which the walk resumes
    fn save(&self, hist: &[Point], step: f64) -> Result<(), String> {
        let mut o = format!("rtshoot walk 1\nstep {step:?}\nkc {}\nks {}\n", self.o.kc, self.o.ks);
        let new = self.state(&hist[hist.len() - 1]);
        new.write(&format!("{}/{}{}.rts", self.dir, pname(new.w), new.d.hi))?;
        for pt in hist {
            o += &format!("state {}\n", self.kept(&self.state(pt))?);
        }
        let path = format!("{}/last.txt", self.dir);
        std::fs::write(format!("{path}.tmp"), o)
            .and_then(|_| std::fs::rename(format!("{path}.tmp"), &path))
            .map_err(|e| format!("{path}: {e}"))
    }
}

impl<P: Precision<Native>> multisolver::walk::Walk<P> for Walker {
    fn solve(&mut self, p: DD, z: &mut Vec<Vec<f64>>) -> Result<f64, String> {
        let s = self.state(&Point { p, z: z.clone() });
        println!("[{:5.0} s] {} {} M {} kc {} ks {}", self.from.elapsed().as_secs_f64(), pname(self.w), p.hi, self.m, self.o.kc, self.o.ks);
        let solved = sized!(self.m, solve(&s, &self.o)).inspect_err(|e| println!("  failed: {e}"));
        let (r, true, theta) = solved? else {
            return Err("Newton's method did not converge".into());
        };
        *z = r.parts(P::PARTS);
        println!("  theta_0 {theta:.1e}");
        Ok(theta)
    }

    fn check(&mut self, hist: &mut [Point], new: &mut Point, err: f64) -> Result<Verdict, String> {
        if err > self.jump {
            println!("  refused: prediction off by {err:.1e}");
            return Ok(Verdict::Refuse(format!("the prediction was off by {err:.1e}")));
        }
        let q = sized!(self.m, quality(&self.state(new), &self.o))?;
        println!("  prediction off by {err:.1e}; {q}");
        let above = |x: f64, bar: f64| x.is_nan() || x > bar;
        // Newton's method converges to roots that are no solutions of the full system: their constraint is not small
        let before = sized!(self.m, quality(&self.state(&hist[hist.len() - 1]), &self.o))?.constraint;
        let bar = self.constraint.max(self.constraint_ratio * before);
        if above(q.constraint, bar) {
            let why = format!("the constraint is {:.1e}, above {bar:.1e} (the last point's is {before:.1e})", q.constraint);
            println!("  refused: {why}");
            return Ok(Verdict::Refuse(why));
        }
        let (top, centre, cone) = (q.top, q.centre, q.cone);
        self.last = Some(q);
        if above(top, self.top) {
            let Some(&m2) = self.sizes.iter().find(|&&m| m > self.m) else {
                return Ok(Verdict::Stop(format!("the top quarter of harmonics is {top:.1e} at M {}", self.m)));
            };
            self.move_all::<P>(hist, new, self.nodes.clone(), m2)?;
            return Ok(Verdict::Again);
        }
        if above(centre, self.tail) {
            if self.o.kc >= self.kmax {
                return Ok(Verdict::Stop(format!("the series at the centre ends at {centre:.1e} with {} terms", self.o.kc)));
            }
            self.o.kc = (self.o.kc + 40).min(self.kmax);
            return Ok(Verdict::Again);
        }
        if above(cone, self.tail) {
            if self.o.ks < self.ks_max {
                self.o.ks = (self.o.ks + 40).min(self.ks_max);
                return Ok(Verdict::Again);
            }
            let k = self.nodes.len();
            // the terms fall by 0.75 per order, 1e-10 at 80; a gap of more than 0.15 keeps the old node as well
            let x = 1.0 - 0.75 * (1.0 - self.nodes[k - 1]);
            if x > 0.99 {
                return Ok(Verdict::Stop(format!("the series at the light cone ends at {cone:.1e} from the node {}", self.nodes[k - 1])));
            }
            let mut nodes = self.nodes.clone();
            if k > 1 && x - nodes[k - 2] <= 0.15 {
                nodes[k - 1] = x;
            } else {
                nodes.push(x);
            }
            self.move_all::<P>(hist, new, nodes, self.m)?;
            return Ok(Verdict::Again);
        }
        Ok(Verdict::Take)
    }

    fn taken(&mut self, hist: &mut [Point], at: &Taken) -> Result<bool, String> {
        let s = self.state(&hist[hist.len() - 1]);
        self.save(hist, at.next)?;
        let path = format!("{}/walk.csv", self.dir);
        let new = !std::path::Path::new(&path).exists();
        let mut row = String::new();
        if new {
            row += if self.w { "eps," } else { "" };
            row += "D,M,kc,ks,Delta,mu,step,points,theta,err,refused,constraint,top,centre,cone,next,seconds\n";
        }
        let q = self.last.as_ref().ok_or("a point taken without a check")?;
        let mu = DD::new(*s.z[0].last().unwrap(), *s.z[1].last().unwrap());
        row += &format!(
            "{}{},{},{},{},{},{},{},{},{:.2e},{:.2e},{},{:.2e},{:.2e},{:.2e},{:.2e},{},{:.0}\n",
            if self.w { format!("{:?},", at.p.hi) } else { String::new() },
            if self.w { show(DD::from_f64(3.0) + at.p * at.p) } else { at.p.hi.to_string() }, self.m, self.o.kc, self.o.ks, show(delta(&s)), show(mu), at.step, at.points, at.theta, at.err, at.refused,
            q.constraint, q.top, q.centre, q.cone, at.next, self.from.elapsed().as_secs_f64()
        );
        std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(&path)
            .and_then(|mut f| f.write_all(row.as_bytes()))
            .map_err(|e| format!("{path}: {e}"))?;
        println!("[{:5.0} s] SOLVED {} {} Delta {} next step {}", self.from.elapsed().as_secs_f64(), pname(self.w), at.p.hi, show(delta(&s)), at.next);
        Ok(true)
    }
}

/// The states, step and orders kc and ks that DIR/last.txt names
fn resume(dir: &str) -> Result<(Vec<StateFile>, f64, usize, usize), String> {
    let path = format!("{dir}/last.txt");
    let t = std::fs::read_to_string(&path).map_err(|e| format!("{path}: {e}"))?;
    let (mut h, mut step, mut k) = (Vec::new(), f64::NAN, [0usize; 2]);
    if t.lines().next() != Some("rtshoot walk 1") {
        return Err(format!("{path}: not a walk of rtshoot walk 1"));
    }
    for line in t.lines().skip(1) {
        let (key, v) = line.split_once(' ').ok_or(format!("{path}: {line}"))?;
        let bad = |e: &dyn std::fmt::Display| format!("{path}: {line}: {e}");
        match key {
            "step" => step = v.parse().map_err(|e| bad(&e))?,
            "kc" => k[0] = v.parse().map_err(|e| bad(&e))?,
            "ks" => k[1] = v.parse().map_err(|e| bad(&e))?,
            "state" => h.push(StateFile::read(&format!("{dir}/{v}"))?),
            _ => return Err(bad(&"unknown line")),
        }
    }
    Ok((h, step, k[0], k[1]))
}

fn compiled<const B: usize>() -> Result<(), String> {
    Ok(())
}

fn walk(dir: &str, files: &[&str], o: &Opts) -> Result<bool, String> {
    let get = |k: &str, d: f64| o.kw.get(k).map_or(Ok(d), |v| v.parse::<f64>().map_err(|e| format!("--{k}: {e}")));
    let to = get("to", f64::NAN)?;
    if to.is_nan() {
        return Err("walk needs --to=D".into());
    }
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    let mut o = o.clone();
    o.kw.entry("slow".into()).or_insert("2".into());
    // half the step costs less than the full Jacobians of a solve that failed
    o.kw.entry("jac".into()).or_insert("f64".into());
    let mut step = get("step", 0.03125)?;
    let mut h = files.iter().map(|f| StateFile::read(f)).collect::<Result<Vec<_>, _>>()?;
    if h.is_empty() {
        (h, step, o.kc, o.ks) = resume(dir)?;
    } else if std::path::Path::new(&format!("{dir}/last.txt")).exists() {
        return Err(format!("{dir} holds a walk: resume it without STATE, or give another OUTDIR"));
    }
    // in the direction of travel: the last state is the one nearest to `to`
    h.sort_by(|a, b| (b.d.hi - to).abs().total_cmp(&(a.d.hi - to).abs()));
    if h.is_empty() {
        return Err("walk: no state".into());
    }
    let w = h[0].w;
    if h.iter().any(|s| s.w != w) {
        return Err("walk: the states are in different variables (vars line)".into());
    }
    let (m, nodes) = (h.iter().map(|s| s.m).max().unwrap(), h[h.len() - 1].nodes.clone());
    // a state may come from another grid
    h = h.iter().map(|s| moved(s, &nodes, m, &o)).collect::<Result<_, _>>()?;
    let large = cfg!(any(feature = "all-sizes", feature = "large-sizes"));
    let sizes = o.kw.get("Ms").map_or(if large { "48,64,96,128,192" } else { "48,64,96" }, |v| v);
    let sizes = sizes.split(',').map(|v| v.parse::<usize>().map_err(|e| format!("--Ms: {e}"))).collect::<Result<Vec<_>, _>>()?;
    for &m in &sizes {
        sized!(m, compiled())?;
    }
    let opts = WalkOpts {
        order: get("order", 4.0)? as usize,
        step,
        step_min: get("min_step", 1.0 / 4096.0)?,
        step_max: get("max_step", 0.25)?,
        theta_target: get("theta", 0.125)?,
        err_target: get("err", f64::INFINITY)?,
    };
    let w = Walker {
        dir: dir.to_string(),
        w,
        m,
        nodes,
        sizes,
        kmax: get("kmax", 240.0)? as usize,
        ks_max: get("ks_max", 120.0)? as usize,
        top: get("top", 1e-12)?,
        tail: get("tail", 1e-22)?,
        jump: get("jump", f64::INFINITY)?,
        constraint: get("constraint", 1e-6)?,
        constraint_ratio: get("constraint_ratio", 1e3)?,
        last: None,
        from: Instant::now(),
        o,
    };
    let quad = w.o.quad;
    let run = if quad { walk_in::<Quad> } else { walk_in::<Double> };
    let rep = run(w, h, to, &opts)?;
    println!("walk {}: {} points, {} steps refused", rep.end, rep.taken.len(), rep.refused.len());
    Ok(rep.reached())
}

fn walk_in<P: Precision<Native>>(
    mut w: Walker,
    h: Vec<StateFile>,
    to: f64,
    opts: &WalkOpts,
) -> Result<multisolver::walk::Report, String> {
    let mut hist: Vec<Point> = h.into_iter().map(|s| Point { p: s.d, z: s.parts(P::PARTS) }).collect();
    multisolver::walk::walk::<P, _>(&mut w, &mut hist, DD::from_f64(to), opts)
}

fn run() -> Result<bool, String> {
    let (mut pos, mut kw) = (Vec::new(), HashMap::new());
    for a in std::env::args().skip(1) {
        match a.strip_prefix("--") {
            Some(k) => {
                let (k, v) = k.split_once('=').ok_or(format!("--{k} needs =VALUE"))?;
                kw.insert(k.to_string(), v.to_string());
            }
            None => pos.push(a),
        }
    }
    let int = |k: &str, d: usize| kw.get(k).map_or(Ok(d), |v| v.parse::<usize>().map_err(|e| format!("--{k}: {e}")));
    let mutate = match kw.get("mutate").map(|s| s.as_str()) {
        None => MUT_NONE,
        Some("coef") => MUT_COEF,
        Some("cone") => MUT_CONE,
        Some("early") => MUT_NONE,
        Some("wsrc") => MUT_WSRC,
        Some("eps") => MUT_EPS,
        Some(k) => return Err(format!("--mutate={k}: coef, cone, early, wsrc or eps")),
    };
    let known = [
        "jac", "ends", "jkt", "jks", "kt", "kc", "ks", "plan_tol", "iter", "prec", "mutate", "slow", "M", "nodes", "to", "step",
        "min_step", "max_step", "order", "theta", "err", "jump", "constraint", "constraint_ratio", "top", "Ms",
        "tail", "kmax", "ks_max", "vars", "root",
    ];
    if let Some(k) = kw.keys().find(|k| !known.contains(&k.as_str())) {
        return Err(format!("unknown option --{k}"));
    }
    let o = Opts {
        kt: int("kt", 40)?,
        kc: int("kc", 80)?,
        ks: int("ks", 80)?,
        plan_tol: kw.get("plan_tol").map_or(Ok(1e-30), |v| v.parse()).map_err(|e| format!("--plan_tol: {e}"))?,
        iter: int("iter", 12)?,
        quad: kw.get("prec").is_some_and(|v| v == "q"),
        mutate,
        kw: kw.clone(),
    };
    let p: Vec<&str> = pos.iter().map(|s| s.as_str()).collect();
    match &p[..] {
        ["resid", f] => {
            let s = StateFile::read(f)?;
            sized!(s.m, resid(&s, &o)).map(|_| true)
        }
        ["newton", f, out] => {
            let s = StateFile::read(f)?;
            sized!(s.m, newton(&s, out, &o))
        }
        ["regrid", f, out] => regrid(&StateFile::read(f)?, out, &o),
        ["mirror", f, out] => mirror(&StateFile::read(f)?)?.write(out).map(|_| true),
        ["convert", f, out] => {
            let to = o.kw.get("vars").ok_or("convert needs --vars=W or --vars=w")?;
            convert(&StateFile::read(f)?, to == "W")?.write(out).map(|_| true)
        }
        ["walk", dir, files @ ..] => walk(dir, files, &o),
        _ => Err("rtshoot resid STATE | newton STATE OUT | regrid STATE OUT | convert STATE OUT --vars=W|w | mirror STATE OUT | walk OUTDIR [STATE...] --to=D".into()),
    }
}

fn main() {
    match run() {
        Ok(true) => {}
        Ok(false) => std::process::exit(1),
        Err(e) => {
            eprintln!("rtshoot: {e}");
            std::process::exit(2)
        }
    }
}
