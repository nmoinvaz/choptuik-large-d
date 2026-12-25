//! Command line of the RT shooting solver (solver/rt/shoot, the equations in `eqs`).
//!
//!   rtshoot resid STATE [--mutate=coef|cone]                 the residual by block, the constraint, the tails
//!   rtshoot newton STATE OUT [--prec=d|q] [--iter=N]         Newton's method from STATE
//!   rtshoot regrid STATE OUT [--nodes=x,...] [--M=m]         the state at other nodes, on another number of t points
//!   rtshoot walk OUTDIR STATE [STATE2 ...] --to=D            continuation in D (multisolver's `walk`) from solved states
//!   rtshoot walk OUTDIR --to=D                               the same walk, resumed from OUTDIR/last.txt
//!
//! Options of all: --kt, --kc, --ks (orders), --plan_tol, and of the solves --jac=f64|full (without it f64, then full
//! where that fails; in walk f64), --ends=f64|dtn|dd (the arithmetic of the f64 Jacobian's columns at the two ends),
//! --lanes=4|8 (its columns formed at a time), --jkt and --jks (its orders in the steps and in the series) and --slow=N
//! (stop after N steps in a row with new Jacobians that each cut |F| by less than 10: 2 in walk, 0, never, in newton).
//! newton gives NOT SOLVED and exit code 1 for a root whose constraint is above --constraint (1e-3) or 1000 times the
//! top quarter of harmonics: it is under-resolved or false, and a solve at a higher M decides. A solve warns of end
//! nodes too far in for the number of points; without --nodes regrid moves such nodes out. --mutate=early, a control,
//! ends an f64 solve where the first Jacobian's updates stop contracting, whatever |F| is. A state is a text file:
//! `rtshoot 1`, then lines `D hi lo`, `M m`, `nodes x ...`, `parts p`, `n L`, then L lines of p f64 bit patterns in
//! hexadecimal. solver/rt/rt_shoot.py reads and writes them, and maps other states to them.
//!
//! walk: --step, --min_step (every step is a multiple of it), --max_step, --order (the predictor's points), --theta
//! (Newton's first contraction the step aims at, 0.125), --err (the prediction's error max |dz| it aims at, none),
//! --jump (a larger error refuses the step, none). A point whose constraint is above both --constraint (1e-6) and
//! --constraint_ratio (1000) times the last point's is a false root and refuses the step. A point is solved again when
//! a field's top quarter of harmonics exceeds --top of its largest, on the next number of t points of --Ms, and when an
//! end series' last terms exceed --tail, with 40 more terms: at most --kmax at the centre, and at most --ks_max at the
//! light cone, whose node then moves nearer to 1. OUTDIR gets D<D>.rts and a row of walk.csv per point, and last.txt.
mod eqs;
use eqs::{Rt, MUT_COEF, MUT_CONE, MUT_NONE, NF};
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
    d: DD,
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
        let mut s = StateFile { d: DD::ZERO, m: 0, nodes: vec![], z: vec![] };
        let num = |v: &str| v.parse::<f64>().map_err(|e| format!("{path}: {v}: {e}"));
        let mut parts = 0;
        for line in it.by_ref() {
            let w: Vec<&str> = line.split_whitespace().collect();
            match w[0] {
                "D" => s.d = DD { hi: num(w[1])?, lo: num(w[2])? },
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
        for line in it {
            for (p, h) in line.split_whitespace().enumerate() {
                s.z[p].push(f64::from_bits(u64::from_str_radix(h, 16).map_err(|e| format!("{path}: {e}"))?));
            }
        }
        Ok(s)
    }

    fn write(&self, path: &str) -> Result<(), String> {
        let mut o = String::from("rtshoot 1\n");
        o += &format!("D {:?} {:?}\nM {}\nnodes", self.d.hi, self.d.lo, self.m);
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
    eq.mutate = o.mutate;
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

/// (M / 2) h / mu for the distances h of the first node to the centre and, by half, of the last one to the light cone.
/// The terms of an end's series grow like its exponential in the highest harmonic, above their sum, and f64 factors
/// lose those digits.
fn growth(m: usize, nodes: &[f64], mu: f64) -> [f64; 2] {
    [nodes[0], 0.5 * (1.0 - nodes[nodes.len() - 1])].map(|h| 0.5 * m as f64 * h / mu)
}

/// The growth the end nodes are kept to, the one they are placed at, and the one above which a solve warns
const GROWTH: (f64, f64, f64) = (18.0, 15.0, 25.0);

/// The nodes for m points: these where both ends' growth is small enough. Else the end nodes are placed nearer to the
/// ends and the inner ones move in proportion, or are spread evenly where two would be more than 0.15 apart
fn placed(m: usize, nodes: &[f64], mu: f64) -> Vec<f64> {
    let g = growth(m, nodes, mu);
    if g[0].max(g[1]) <= GROWTH.0 {
        return nodes.to_vec();
    }
    let h = GROWTH.1 * mu / (0.5 * m as f64);
    let (a, b) = (nodes[0], nodes[nodes.len() - 1]);
    let (first, last) = (a.min(h), b.max(1.0 - 2.0 * h));
    let gap = nodes.windows(2).map(|w| w[1] - w[0]).fold(0.0, f64::max) * (last - first) / (b - a);
    if gap <= 0.15 {
        nodes.iter().map(|x| first + (x - a) * (last - first) / (b - a)).collect()
    } else {
        let k = ((last - first) / 0.15).ceil() as usize;
        (0..=k).map(|i| if i == k { last } else { first + (last - first) * i as f64 / k as f64 }).collect()
    }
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

impl Quality {
    /// Whether the constraint is too large for the harmonics left out, or above `cap`: the state has too few points, or
    /// it is a root of the discrete equations that solves no field equations
    fn doubtful(&self, cap: f64) -> bool {
        self.constraint.is_nan() || self.constraint > cap.min((1e3 * self.top).max(1e-24))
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
    println!("D {} M {} nodes {:?} steps {:?}", s.d.hi, s.m, s.nodes, sh.segs.iter().map(|v| v.len() - 1).collect::<Vec<_>>());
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
    let mut full = o.kw.get("jac").is_some_and(|v| v == "full");
    let g = growth(s.m, &s.nodes, s.z[0][sh.off_global()]);
    if !full && g[0].max(g[1]) > GROWTH.2 {
        let better: Vec<String> = placed(s.m, &s.nodes, s.z[0][sh.off_global()]).iter().map(|x| format!("{x:.4}")).collect();
        println!("  warning: the end nodes are far in for {} points, growth {:.1} and {:.1}; regrid gives {}", s.m, g[0], g[1], better.join(","));
    }
    let auto = |g: f64| if g < 30.0 { BlockLanes::Dtn4 } else { BlockLanes::Double };
    let ends = match o.kw.get("ends").map(|v| v.as_str()) {
        None => g.map(auto),
        Some("f64") => [BlockLanes::Lanes; 2],
        Some("dtn") => [BlockLanes::Dtn4; 2],
        Some("dd") => [BlockLanes::Double; 2],
        Some(v) => return Err(format!("--ends={v}: f64, dtn or dd")),
    };
    let int = |k: &str, d: usize| o.kw.get(k).map_or(Ok(d), |v| v.parse::<usize>().map_err(|e| format!("--{k}: {e}")));
    let (jkt, jks) = (int("jkt", o.kt)?, int("jks", o.ks.max(o.kc))?);
    // the f64 Jacobian's layout: the same steps, fewer orders
    let mut sj = Shooting::new(Rt::<B>::new(s.d, jks.min(o.kc), jks.min(o.ks), sh.eq.first, sh.eq.last), sh.nodes.clone(), jkt);
    sj.eq.mutate = o.mutate;
    (sj.segs, sj.extra) = (sh.segs.clone(), sh.extra.clone());
    let eight = match int("lanes", 4)? {
        4 => false,
        8 => true,
        n => return Err(format!("--lanes={n}: 4 or 8")),
    };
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
                let lu = Rc::new(match eight {
                    true => sj.mixed_lu_by::<Fun<8>>(z, Storage::Staircase, opts.par, lanes)?,
                    false => sj.mixed_lu_by::<Fun<4>>(z, Storage::Staircase, opts.par, lanes)?,
                });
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
    if ok && q.doubtful(bar) {
        println!("  the constraint is {:.1e} times the top quarter of harmonics (bars: 1000 times, and {bar:.1e})", q.constraint / q.top);
        println!("  the state is under-resolved or a false root; solve it at a higher M: the ratio falls for the first and stays for the second");
        ok = false;
    }
    println!("{} D {} Delta {} M {}; {q}", if ok { "SOLVED" } else { "NOT SOLVED" }, r.d.hi, show(delta(&r)), r.m);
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
    let m = o.kw.get("M").map_or(Ok(s.m), |v| v.parse().map_err(|e| format!("--M: {e}")))?;
    let nodes = match o.kw.get("nodes") {
        Some(v) => v.split(',').map(|x| x.parse::<f64>().map_err(|e| format!("--nodes: {x}: {e}"))).collect::<Result<Vec<_>, _>>()?,
        None => placed(m, &s.nodes, *s.z[0].last().unwrap()),
    };
    println!("  M {m}, nodes {nodes:?}");
    moved(s, &nodes, m, o)?.write(out).map(|_| true)
}

/// The walk's side of the solver: the layout of its states, the bars of its checks and what it saves
struct Walker {
    dir: String,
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
        StateFile { d: pt.p, m: self.m, nodes: self.nodes.clone(), z: pt.z.clone() }
    }

    /// The file that holds a kept state: D<D>.rts as solved, or its copy on the walk's present grid, written if missing
    fn kept(&self, s: &StateFile) -> Result<String, String> {
        let moved = format!("D{}_M{}_x{}.rts", s.d.hi, s.m, s.nodes.last().unwrap());
        for name in [format!("D{}.rts", s.d.hi), moved] {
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
        new.write(&format!("{}/D{}.rts", self.dir, new.d.hi))?;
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
        println!("[{:5.0} s] D {} M {} kc {} ks {}", self.from.elapsed().as_secs_f64(), p.hi, self.m, self.o.kc, self.o.ks);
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
            row += "D,M,kc,ks,Delta,mu,step,points,theta,err,refused,constraint,top,centre,cone,next,seconds\n";
        }
        let q = self.last.as_ref().ok_or("a point taken without a check")?;
        let mu = DD::new(*s.z[0].last().unwrap(), *s.z[1].last().unwrap());
        row += &format!(
            "{},{},{},{},{},{},{},{},{:.2e},{:.2e},{},{:.2e},{:.2e},{:.2e},{:.2e},{},{:.0}\n",
            at.p.hi, self.m, self.o.kc, self.o.ks, show(delta(&s)), show(mu), at.step, at.points, at.theta, at.err, at.refused,
            q.constraint, q.top, q.centre, q.cone, at.next, self.from.elapsed().as_secs_f64()
        );
        std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(&path)
            .and_then(|mut f| f.write_all(row.as_bytes()))
            .map_err(|e| format!("{path}: {e}"))?;
        println!("[{:5.0} s] SOLVED D {} Delta {} next step {}", self.from.elapsed().as_secs_f64(), at.p.hi, show(delta(&s)), at.next);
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
        Some(k) => return Err(format!("--mutate={k}: coef, cone or early")),
    };
    let known = [
        "jac", "ends", "lanes", "jkt", "jks", "kt", "kc", "ks", "plan_tol", "iter", "prec", "mutate", "slow", "M", "nodes",
        "to", "step", "min_step", "max_step", "order", "theta", "err", "jump", "constraint", "constraint_ratio", "top", "Ms",
        "tail", "kmax", "ks_max",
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
        ["walk", dir, files @ ..] => walk(dir, files, &o),
        _ => Err("rtshoot resid STATE | newton STATE OUT | regrid STATE OUT | walk OUTDIR [STATE...] --to=D".into()),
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

#[cfg(test)]
mod tests {
    use super::*;

    const N: [f64; 8] = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8];

    #[test]
    fn nodes_with_little_growth_stay() {
        assert_eq!(placed(48, &N, 0.1359), N);
    }

    #[test]
    fn nodes_are_placed_where_the_growth_is_small() {
        for m in [64, 96, 128, 192] {
            let n = placed(m, &N, 0.1359);
            assert!(growth(m, &N, 0.1359)[0] > GROWTH.0);
            assert!(growth(m, &n, 0.1359).iter().all(|&g| g < GROWTH.1 + 1e-9), "{n:?}");
            assert!(n.windows(2).all(|w| w[1] > w[0] && w[1] - w[0] <= 0.15 + 1e-12), "{n:?}");
            assert_eq!(placed(m, &n, 0.1359), n);
        }
    }

    #[test]
    fn a_constraint_is_judged_by_the_harmonics_left_out() {
        let q = |constraint, top| Quality { constraint, top, centre: 0.0, cone: 0.0 };
        // the largest of the good points' ratios, a coefficient off by 1e-3, a false root, and rounding
        assert!(!q(3.7e-6, 1.8e-8).doubtful(1e-3));
        assert!(q(9.5e-4, 4.5e-8).doubtful(1e-3));
        assert!(q(2.34e-1, 7.53e-7).doubtful(1e-3));
        assert!(!q(2.6e-27, 1e-31).doubtful(1e-3));
        assert!(q(f64::NAN, 1e-8).doubtful(1e-3));
        assert!(q(2e-3, 1e-5).doubtful(1e-3));
    }
}
