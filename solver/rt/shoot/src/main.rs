//! Command line of the RT shooting solver (solver/rt/shoot, the equations in `eqs`).
//!
//!   rtshoot resid STATE [--mutate=coef|cone]                 the residual by block, the constraint, the tails
//!   rtshoot newton STATE OUT [--prec=d|q] [--iter=N]         Newton's method from STATE
//!   rtshoot regrid STATE OUT [--nodes=x,...] [--M=m]         the state at other nodes, on another number of t points
//!   rtshoot sigma STATE [--prec=d|q] [--weak=n]              the smallest singular values of the Jacobian (`galerkin`)
//!   rtshoot predict OUT STATE [STATE2 ...] --to=D [--by=1/D|D^-1/2] the start at D, extrapolated from the states
//!   rtshoot walk OUTDIR STATE [STATE2 ...] --to=D --step=dD  continuation in D, predicted through the last states (--by as above)
//!
//! Options of all: --kt, --kc, --ks (orders), --plan_tol, and of the solves --jac=f64|full and
//! --ends=f64|dtn|dd (the arithmetic of the f64 Jacobian's columns at the two ends), --jkt and --jks (its orders in the
//! steps and in the two series). --harm=h solves for the harmonics of t up to h only (`galerkin`),
//! --cut=s[,...] without the directions of singular values below s (`strong`). A state is a text file: `rtshoot 1`, then lines
//! `D hi lo`, `M m`, `nodes x ...`, `parts p`, `n L`, then L lines of p f64 bit patterns in hexadecimal.
//! solver/rt/rt_shoot.py reads and writes them, and maps other states to them.
mod eqs;
mod galerkin;
mod strong;
use eqs::{Rt, MUT_COEF, MUT_CONE, MUT_NONE, NF};
use multishoot::lane::{Fun, DV};
use multishoot::periodic::{sin_cos_grid, spectrum, Parity, Resampler};
use multishoot::{BlockLanes, Double, ExtraRow, Fl, Native, Plan, Precision, Problem, Quad, Rate, Shooting, Storage, DD};
use multisolver::newton::NewtonOpts;
use multisolver::quasi::{newton_quasi, QuasiOpts};
use std::collections::HashMap;
use std::io::Write;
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

/// The largest harmonics of each field in t above three quarters of the grid, over the nodes, and the last terms of the
/// two series, relative to the field
fn tails<const B: usize>(sh: &Shooting<Rt<B>, B>, s: &StateFile) -> String {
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
        c = c.max(sh.eq.constraint(sh.nodes[i], &st, DV::splat(mu)).amax());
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
    format!("constraint {c:.1e}, top quarter of harmonics {top:.1e}, series ends: centre {ce:.1e}, light cone {co:.1e}")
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

/// Newton's method from a state, the residual in P. The Newton matrix is the f64 Jacobian, factored in the staircase
/// of its nonzero blocks and kept while Broyden's updates contract; `--jac=full` is the exact Jacobian in P at every
/// step, which the f64 one falls back to when it does not reach the bar.
fn solve_in<P: Precision<Native>, const B: usize>(s: &StateFile, o: &Opts, np: usize) -> Result<(StateFile, bool), String> {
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
    sj.eq.mutate = o.mutate;
    (sj.segs, sj.extra) = (sh.segs.clone(), sh.extra.clone());
    let run = |full: bool, z: &mut Vec<Vec<f64>>| -> Result<bool, String> {
        let t = Instant::now();
        let (r, how) = if full {
            let opts = NewtonOpts { tol, floor_cut: 10.0, max_iter: o.iter, ..Default::default() };
            (sh.newton::<P>(z, &opts)?, "full Jacobians".to_string())
        } else {
            let opts = NewtonOpts { tol, floor_cut: 2.0, max_iter: 4 * o.iter, ..Default::default() };
            let q = QuasiOpts { theta_max: 0.5, max_updates: 40 };
            let lanes = |b: usize| match b {
                0 => ends[0],
                b if b == sh.k() => ends[1],
                _ => BlockLanes::Lanes,
            };
            let factor = |z: &[&[f64]]| sj.mixed_lu_by::<Fun<8>>(z, Storage::Staircase, opts.par, lanes);
            let (r, i) = newton_quasi::<P, _, _>(&sh, z, &opts, &q, factor)?;
            (r, format!("{} f64 Jacobians, {} updates", i.factorizations, i.quasi_steps))
        };
        let f = r.fnorm.iter().map(|v| format!("{v:.1e}")).collect::<Vec<_>>().join(" ");
        println!("  Newton |F| {f}; {:?}; {how}; {} unknowns, {:.1} s", r.stop, sh.len(), t.elapsed().as_secs_f64());
        // at the floor of the arithmetic, or below the bar
        Ok(r.converged || *r.fnorm.last().unwrap() < bar)
    };
    let mut z = s.parts(np);
    let mut full = o.kw.get("jac").is_some_and(|v| v == "full");
    let mut ok = run(full, &mut z).or_else(|e| if full { Err(e) } else { println!("  failed: {e}"); Ok(false) })?;
    if !ok && !full {
        full = true;
        z = s.parts(np);
        ok = run(full, &mut z)?;
    }
    Ok((StateFile { z, ..s.clone() }, ok))
}

fn solve<const B: usize>(s: &StateFile, o: &Opts) -> Result<(StateFile, bool), String> {
    if o.kw.contains_key("cut") {
        return if o.quad { strong::solve_in::<Quad, B>(s, o, 4) } else { strong::solve_in::<Double, B>(s, o, 2) };
    }
    if o.kw.contains_key("harm") {
        return if o.quad { galerkin::solve_in::<Quad, B>(s, o, 4) } else { galerkin::solve_in::<Double, B>(s, o, 2) };
    }
    if o.quad {
        solve_in::<Quad, B>(s, o, 4)
    } else {
        solve_in::<Double, B>(s, o, 2)
    }
}

fn newton<const B: usize>(s: &StateFile, out: &str, o: &Opts) -> Result<bool, String> {
    let (r, ok) = solve::<B>(s, o)?;
    r.write(out)?;
    let sh = layout::<B>(&r, o)?;
    println!("{} D {} Delta {} M {}; {}", if ok { "SOLVED" } else { "NOT SOLVED" }, r.d.hi, show(delta(&r)), r.m, tails(&sh, &r));
    Ok(ok)
}

/// The variable of the prediction in D
#[derive(Clone, Copy, PartialEq)]
enum By {
    D,
    Inverse,
    InverseRoot,
}

/// The state at D predicted by Lagrange's polynomial through the given ones (their grids alike): in D, or in 1/D or
/// D^-1/2 for the fields times sqrt(D) and for mu
fn predict(h: &[StateFile], d: f64, by: By) -> StateFile {
    let at = |d: DD| match by {
        By::D => d,
        By::Inverse => DD::ONE / d,
        By::InverseRoot => DD::ONE / d.sqrt(),
    };
    let t = at(DD::from_f64(d));
    let n = h[0].z[0].len();
    let mut out = StateFile { d: DD::from_f64(d), z: vec![vec![0.0; n]; 2], ..h[0].clone() };
    let w: Vec<DD> = (0..h.len())
        .map(|i| {
            let mut a = DD::ONE;
            for j in 0..h.len() {
                if j != i {
                    a = a * (t - at(h[j].d)) / (at(h[i].d) - at(h[j].d));
                }
            }
            a
        })
        .collect();
    let size: Vec<DD> = h.iter().map(|s| if by == By::D { DD::ONE } else { (s.d / DD::from_f64(d)).sqrt() }).collect();
    for i in 0..n {
        let mut v = DD::ZERO;
        for ((s, wi), size) in h.iter().zip(&w).zip(&size) {
            let lo = if s.z.len() > 1 { s.z[1][i] } else { 0.0 };
            v = v + DD::new(s.z[0][i], lo) * *wi * if i + 1 < n { *size } else { DD::ONE };
        }
        out.z[0][i] = v.hi;
        out.z[1][i] = v.lo;
    }
    out
}

fn by(kw: &HashMap<String, String>) -> Result<By, String> {
    match kw.get("by").map(|v| v.as_str()) {
        None | Some("D") => Ok(By::D),
        Some("1/D") => Ok(By::Inverse),
        Some("D^-1/2") => Ok(By::InverseRoot),
        Some(v) => Err(format!("--by={v}: D, 1/D or D^-1/2")),
    }
}

fn walk<const B: usize>(dir: &str, mut h: Vec<StateFile>, o: &Opts) -> Result<bool, String> {
    let get = |k: &str, d: f64| o.kw.get(k).map_or(Ok(d), |v| v.parse::<f64>().map_err(|e| format!("--{k}: {e}")));
    let by = by(&o.kw)?;
    let (to, mut step) = (get("to", f64::NAN)?, get("step", 0.03125)?);
    let (smin, smax, order) = (get("min_step", 1.0 / 4096.0)?, get("max_step", 0.25)?, get("order", 4.0)? as usize);
    if to.is_nan() {
        return Err("walk needs --to=D".into());
    }
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    let t = Instant::now();
    h.sort_by(|a, b| b.d.hi.total_cmp(&a.d.hi));
    let sgn = if to < h.last().unwrap().d.hi { -1.0 } else { 1.0 };
    if sgn > 0.0 {
        h.reverse();
    }
    loop {
        let d0 = h.last().unwrap().d.hi;
        if (to - d0) * sgn <= 0.0 {
            println!("walk end at D {d0}");
            return Ok(true);
        }
        let d = if (to - d0) * sgn < step * 1.0001 { to } else { d0 + sgn * step };
        let s = predict(&h[h.len().saturating_sub(order)..], d, by);
        println!("[{:5.0} s] D {d}: step {step}, {} states", t.elapsed().as_secs_f64(), h.len().min(order));
        let dp = delta(&s);
        match solve::<B>(&s, o) {
            Ok((r, true)) => {
                let e = (delta(&r) - dp).hi.abs();
                let sh = layout::<B>(&r, o)?;
                println!("[{:5.0} s] SOLVED D {d} Delta {} start error {e:.1e}; {}", t.elapsed().as_secs_f64(), show(delta(&r)), tails(&sh, &r));
                r.write(&format!("{dir}/D{d}.rts"))?;
                h.push(r);
                if e < 3e-6 && step < smax {
                    step *= 2.0;
                } else if e > 1e-3 {
                    step /= 2.0;
                }
            }
            other => {
                if let Err(e) = other {
                    println!("  failed: {e}");
                }
                step /= 2.0;
                if step < smin {
                    println!("STOP at D {d0}: the step fell below {smin}");
                    return Ok(false);
                }
            }
        }
    }
}

macro_rules! sized {
    ($m:expr, $($f:ident)::+ ( $($a:expr),* )) => {
        match $m {
            32 => $($f)::+::<4>($($a),*),
            48 => $($f)::+::<6>($($a),*),
            #[cfg(not(feature = "few-sizes"))]
            64 => $($f)::+::<8>($($a),*),
            #[cfg(not(feature = "few-sizes"))]
            96 => $($f)::+::<12>($($a),*),
            #[cfg(any(feature = "all-sizes", feature = "few-sizes"))]
            16 => $($f)::+::<2>($($a),*),
            #[cfg(any(feature = "all-sizes", feature = "few-sizes"))]
            24 => $($f)::+::<3>($($a),*),
            #[cfg(feature = "all-sizes")]
            40 => $($f)::+::<5>($($a),*),
            #[cfg(feature = "all-sizes")]
            80 => $($f)::+::<10>($($a),*),
            #[cfg(feature = "all-sizes")]
            128 => $($f)::+::<16>($($a),*),
            m => Err(format!("M = {m} is not compiled (cargo feature all-sizes)")),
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

fn regrid(s: &StateFile, out: &str, o: &Opts) -> Result<bool, String> {
    let mut r = s.clone();
    if let Some(v) = o.kw.get("nodes") {
        let nodes = v.split(',').map(|x| x.parse::<f64>().map_err(|e| format!("--nodes: {x}: {e}"))).collect::<Result<Vec<_>, _>>()?;
        r = sized!(s.m, renoded(s, &nodes, o))?;
    }
    if let Some(v) = o.kw.get("M") {
        r = resampled(&r, v.parse().map_err(|e| format!("--M: {e}"))?);
    }
    r.write(out).map(|_| true)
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
        Some("strong") => strong::MUT_STRONG,
        Some(k) => return Err(format!("--mutate={k}: coef, cone or strong")),
    };
    let known = ["jac", "ends", "jkt", "jks", "kt", "kc", "ks", "plan_tol", "iter", "prec", "mutate", "to", "step", "min_step", "max_step", "order", "M", "nodes", "harm", "weak", "sweeps", "cut", "tol", "last", "chord", "perturb", "keep", "dirs", "by"];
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
        ["sigma", f] => {
            let s = StateFile::read(f)?;
            sized!(s.m, galerkin::sigma(&s, &o)).map(|_| true)
        }
        ["newton", f, out] => {
            let s = StateFile::read(f)?;
            sized!(s.m, newton(&s, out, &o))
        }
        ["regrid", f, out] => regrid(&StateFile::read(f)?, out, &o),
        ["predict", out, files @ ..] if !files.is_empty() => {
            let mut h = files.iter().map(|f| StateFile::read(f)).collect::<Result<Vec<_>, _>>()?;
            if let Some(f) = h.iter().find(|f| f.m != h[0].m || f.nodes != h[0].nodes) {
                return Err(format!("predict: the grid at D {} is not the first state's", f.d.hi));
            }
            let d = kw.get("to").ok_or("predict needs --to=D")?.parse().map_err(|e| format!("--to: {e}"))?;
            h.sort_by(|a, b| a.d.hi.total_cmp(&b.d.hi));
            predict(&h, d, by(&kw)?).write(out).map(|_| true)
        }
        ["walk", dir, files @ ..] if !files.is_empty() => {
            let h = files.iter().map(|f| StateFile::read(f)).collect::<Result<Vec<_>, _>>()?;
            let m = h[0].m;
            sized!(m, walk(dir, h.clone(), &o))
        }
        _ => Err("rtshoot resid STATE | newton STATE OUT | predict OUT STATE... --to=D | walk OUTDIR STATE... --to=D".into()),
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
