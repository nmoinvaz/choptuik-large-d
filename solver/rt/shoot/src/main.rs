//! Command line of the RT shooting solver (solver/rt/shoot, the equations in `eqs`).
//!
//!   rtshoot resid STATE [--mutate=coef|cone]                 the residual by block, the constraint, the tails
//!   rtshoot newton STATE OUT [--prec=d|q] [--iter=N]         Newton's method from STATE
//!   rtshoot regrid STATE OUT [--nodes=x,...] [--M=m]         the state at other nodes, on another number of t points
//!   rtshoot modes STATE [--rates=r,..] [--scan=a,b,n] [--box=re0,re1,im0,im1] ...   the modes exp(rate t) (below)
//!   rtshoot svals STATE [--prec=d|q] [--weak=n]              the smallest singular values in the harmonics of t (`galerkin`)
//!   rtshoot predict OUT STATE [STATE2 ...] --to=D [--by=D|1/D|D^-1/2|eps] [--taper=k]  the start at D, extrapolated from the states;
//!     the harmonics of t above k from fewer of them, 3 less for every 2 harmonics
//!   rtshoot jac STATE OUT                                    the Jacobian, as f64 values by columns
//!   rtshoot walk OUTDIR STATE [STATE2 ...] --to=D            continuation in D (multisolver's `walk`) from solved states
//!   rtshoot walk OUTDIR --to=D                               the same walk, resumed from OUTDIR/last.txt
//!   rtshoot mirror STATE OUT                                 (eps, W) -> (-eps, -W) of a state in W and eps: the same w, D and Delta
//!   rtshoot convert STATE OUT --vars=W|w                     a state in W = eps w and eps, or back in w and D (double-double)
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
//! newton --noise=e[,...]: the constraint joined to the equations in the weak directions (`strong::joint_in`), for a start whose weak directions
//! are not known. Stage by stage the residual counts as exact to e, e falling; the constraint counts to --tau_c. --accept=a keeps the last stage
//! that converged with Delta's error below a when a finer one does not. --fast=1 forms them from
//! f64 factors of J and derivatives along them, --prec=q the residual and the derivatives in quad-double. --kick=e moves the start by e along the weakest directions, a test of
//! whether the solve finds its way back. Control: --mutate=joint
//! newton --cut=s[,...]: the solve without the directions of singular values below s, for large D (`strong`, whose options
//! are there), whose SOLVED line says how many it left out, up to which value, and what they could move Delta by to first
//! order; --harm=h solves for the harmonics of t up to h only (`galerkin`).
//!
//! A state in W = eps w and eps (the
//! equations have no pole at D = 3: solver/rt/rt_shoot_weqs_check.py) has the line `vars W` and `eps hi lo` in place of
//! `D hi lo`, and its field slot W holds eps w; resid, newton, regrid, convert and mirror take it, walk and sigma do not. The
//! constraint printed for it is eps times the old one. --mutate=wsrc (W^2's source dropped) and --mutate=eps (the sign of
//! eps in T_2) are controls of the W equations. --root=sgn takes the light cone's root of W^2 + 2 eps h W + c = 0 with the sign of
//! eps, so that (eps, W) -> (-eps, -W) (`mirror`) is a symmetry of the residual; without it the root is the smooth one in eps.
//!
//! modes: --rates=r,r:i,... finds a zero of the mode matrix's determinant from each rate r + i im (--tol), --scan=a,b,n
//! prints the determinant's sign at n real rates, --box counts its zeros less its poles in a rectangle (--trend, the degree
//! of the growth divided out). --beyn=re,im,a,b,n,k --out=FILE writes M^-1 V at n points of an ellipse for k columns V,
//! from which rt_shoot_modes.py zeros finds the zeros inside and their vectors. --vectors=FILE --refine=N [--out=FILE]
//! takes N Newton steps from them and gives |M v|; without --refine the real ones' rates come from products M v alone,
//! in seconds at any M. --poly=N --span=a,b interpolates the matrix between N real rates of a
//! short span, --lu=dense eliminates the whole matrix, as a check. It plans its steps finer than a solve does (--kt=60
//! --plan_tol=1e-38). --scan, --box and --beyn form the determinants with a coarser plan too (--coarse=order,tolerance, by
//! default 5/6 of the order at 1e4 times the tolerance), and exit 1 where the ratio of the two differs from 1 by 0.5 or
//! more, or where the plans have the same order and number of steps. That compares two plans; it bounds no error. Where it
//! says NOT SETTLED, go on to --plan_tol=1e-42: the solved state at D 3.003 and M 48 needs it.
//!
//! walk: --var=D|eps (the variable of the steps and of the predictor: D, or sqrt(D - 3), in which the predictor takes
//! sqrt(D - 3) omega_1), --step, --min_step (every step is a multiple of it, to 12 decimals of D), --max_step, --order
//! (the predictor's points), --theta (Newton's first contraction the step aims at, 0.125), --err (the prediction's error
//! max |dz| it aims at, none), --jump (a larger error refuses the step, none). A point whose constraint is above both
//! --constraint (1e-6) and --constraint_ratio (1000) times the last point's is a false root and refuses the step. A
//! point is solved again when a field's top quarter of harmonics exceeds --top of its largest, on the next number of t
//! points of --Ms, when an end series' last terms exceed --tail, with 40 more terms (at most --kmax at the centre, and
//! at most --ks_max at the light cone, whose node then moves nearer to 1), and when mu has fallen so far that the end
//! nodes are too far in. OUTDIR gets D<D>.rts and a row of walk.csv per point, and last.txt.
mod eqs;
mod galerkin;
mod modes;
mod rhs;
mod stair;
mod strong;
use eqs::{Rt, MUT_COEF, MUT_CONE, MUT_EPS, MUT_NONE, MUT_WSRC, NF};
use multishoot::lane::{Fun, DV};
use multishoot::periodic::{sin_cos_grid, spectrum, Parity, Resampler};
use multishoot::{BlockLanes, Double, ExtraRow, Fl, Jvp, MixedLu, Native, Plan, Precision, Problem, Quad, Rate, Shooting, Storage, DD};
use multisolver::newton::{Factored, NewtonOpts, Stop};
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

/// The constraint's largest value at the nodes, and the node; the largest harmonics of each field in t above three
/// quarters of the grid, over the nodes, relative to the field; the last terms of the two series
struct Quality {
    constraint: f64,
    top: f64,
    centre: f64,
    cone: f64,
    /// the node of the constraint's largest value
    at: f64,
}

impl std::fmt::Display for Quality {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let Quality { constraint, top, centre, cone, at } = self;
        write!(f, "constraint {constraint:.1e}, top quarter of harmonics {top:.1e}, series ends: centre {centre:.1e}, light cone {cone:.1e}; constraint at x {at}")
    }
}

impl Quality {
    /// Whether the constraint is too large for the harmonics left out, or above `cap`: the state has too few points, or
    /// it solves the equations of the unknowns but not the constraint
    fn doubtful(&self, cap: f64) -> bool {
        self.constraint.is_nan() || self.constraint > cap.min((1e3 * self.top).max(1e-24))
    }
}

fn quality<const B: usize>(s: &StateFile, o: &Opts) -> Result<Quality, String> {
    Ok(tails(&layout::<B>(s, o)?, s))
}

/// The constraint at every node and time, node by node
fn constraints<const B: usize>(sh: &Shooting<Rt<B>, B>, s: &StateFile) -> Vec<DD> {
    let z = s.parts(2);
    let m = 8 * B;
    let mu = DV::splat(DD::new(z[0][sh.off_global()], z[1][sh.off_global()]));
    let mut out = Vec::with_capacity(sh.k() * m);
    for i in 0..sh.k() {
        let o = sh.off_node(i);
        let st: Vec<Fl<DV, B>> = (0..NF).map(|f| Fl::load(&z[0][o + f * m..o + (f + 1) * m], &z[1][o + f * m..o + (f + 1) * m])).collect();
        let c = sh.eq.constraint(sh.nodes[i], &st, mu);
        out.extend((0..m).map(|j| c.get(j)));
    }
    out
}

fn tails<const B: usize>(sh: &Shooting<Rt<B>, B>, s: &StateFile) -> Quality {
    let z = s.parts(2);
    let m = 8 * B;
    let (mut top, mut c, mut at) = (0f64, 0f64, sh.nodes[0]);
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
        // a NaN stays: nothing compares above it
        if v > c || v.is_nan() {
            (c, at) = (v, sh.nodes[i]);
        }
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
    Quality { constraint: c, top, centre: ce, cone: co, at }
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
    if let Some(out) = o.kw.get("cone") {
        cone_series(&sh, s, out)?;
    }
    Ok(())
}

/// The light cone's series, one line per field and order: the coefficient of (1 - xi)^k / scale^k at the M points, two parts each
fn cone_series<const B: usize>(sh: &Shooting<Rt<B>, B>, s: &StateFile, out: &str) -> Result<(), String> {
    let (z, m, or) = (s.parts(2), 8 * B, sh.off_right());
    let fl = |o: usize| Fl::<DV, B>::load(&z[0][o..o + m], &z[1][o..o + m]);
    let mu = DD::new(z[0][sh.off_global()], z[1][sh.off_global()]);
    let p = multishoot::Equations::<B>::try_prepare(&sh.eq, &z[0], &z[1])?;
    let c = sh.eq.cone::<DV>(&[fl(or), fl(or + m), fl(or + 2 * m), fl(or + 3 * m)], DV::splat(mu), &p);
    let mut t = format!("scale {}\n", eqs::scale(1.0 - sh.eq.last));
    for (i, f) in c.iter().enumerate() {
        for (k, v) in f.iter().enumerate() {
            let v: Vec<String> = (0..m).map(|j| v.get(j)).map(|x| format!("{:e} {:e}", x.hi, x.lo)).collect();
            t += &format!("{i} {k} {}\n", v.join(" "));
        }
    }
    std::fs::write(out, t).map_err(|e| format!("{out}: {e}"))
}

/// The f64 Jacobian's layout, the same steps with fewer orders, and the lanes of its columns
struct Jac<const B: usize> {
    sj: Shooting<Rt<B>, B>,
    ends: [BlockLanes; 2],
    eight: bool,
    store: Storage,
}

impl<const B: usize> Jac<B> {
    fn new(s: &StateFile, o: &Opts, sh: &Shooting<Rt<B>, B>) -> Result<Self, String> {
        let auto = |g: f64| if g < 30.0 { BlockLanes::Dtn4 } else { BlockLanes::Double };
        let ends = match o.kw.get("ends").map(|v| v.as_str()) {
            None => growth(s.m, &s.nodes, s.z[0][sh.off_global()]).map(auto),
            Some("f64") => [BlockLanes::Lanes; 2],
            Some("dtn") => [BlockLanes::Dtn4; 2],
            Some("dd") => [BlockLanes::Double; 2],
            Some(v) => return Err(format!("--ends={v}: f64, dtn or dd")),
        };
        let int = |k: &str, d: usize| o.kw.get(k).map_or(Ok(d), |v| v.parse::<usize>().map_err(|e| format!("--{k}: {e}")));
        let (jkt, jks) = (int("jkt", o.kt)?, int("jks", o.ks.max(o.kc))?);
        let mut sj = Shooting::new(Rt::<B>::new(s.d, jks.min(o.kc), jks.min(o.ks), sh.eq.first, sh.eq.last), sh.nodes.clone(), jkt);
        (sj.eq.mutate, sj.eq.wvar, sj.eq.sgn_root) = (o.mutate, s.w, sh.eq.sgn_root);
        (sj.segs, sj.extra) = (sh.segs.clone(), sh.extra.clone());
        let eight = match int("lanes", 4)? {
            4 => false,
            8 => true,
            n => return Err(format!("--lanes={n}: 4 or 8")),
        };
        let store = if o.kw.contains_key("det") { Storage::Dense } else { Storage::Staircase };
        Ok(Jac { sj, ends, eight, store })
    }

    fn factor(&self, z: &[&[f64]], par: bool) -> Result<MixedLu, String> {
        let lanes = |b: usize| match b {
            0 => self.ends[0],
            b if b == self.sj.k() => self.ends[1],
            _ => BlockLanes::Lanes,
        };
        match self.eight {
            true => self.sj.mixed_lu_by::<Fun<8>>(z, self.store, par, lanes),
            false => self.sj.mixed_lu_by::<Fun<4>>(z, self.store, par, lanes),
        }
    }
}

fn eps_of(d: DD) -> DD {
    (d - DD::from_f64(3.0)).sqrt()
}

fn dim_of(eps: DD) -> DD {
    eps * eps + DD::from_f64(3.0)
}

fn last(z: &[&[f64]]) -> DD {
    DD::new(*z[0].last().unwrap(), *z[1].last().unwrap())
}

/// z with v in the last unknown's place
fn with_last(z: &[&[f64]], v: DD) -> Vec<Vec<f64>> {
    let mut z: Vec<Vec<f64>> = z.iter().map(|q| q.to_vec()).collect();
    (*z[0].last_mut().unwrap(), *z[1].last_mut().unwrap()) = (v.hi, v.lo);
    z
}

/// The system of a solve, with a line on stderr for each residual it forms (--steps=1). With `mu` given the last unknown
/// is eps = sqrt(D - 3) in mu's place, and D goes with it: a branch that turns back in D is regular in mu.
struct Asked<'a, const B: usize> {
    sh: &'a Shooting<Rt<B>, B>,
    steps: Option<Instant>,
    mu: Option<DD>,
    o: &'a Opts,
}

impl<const B: usize> Asked<'_, B> {
    /// The layout at another D, with the same steps
    fn at(&self, d: DD) -> Shooting<Rt<B>, B> {
        let sh = self.sh;
        let mut t = Shooting::new(Rt::new(d, self.o.kc, self.o.ks, sh.eq.first, sh.eq.last), sh.nodes.clone(), self.o.kt);
        t.eq.mutate = self.o.mutate;
        (t.segs, t.extra) = (sh.segs.clone(), sh.extra.clone());
        t
    }

    /// J^-1 dF / d eps at eps = e and the state z, F_eps by central differences in double-double
    fn by_eps(&self, z: &[Vec<f64>], e: DD, lu: &MixedLu, par: bool) -> Result<[Vec<DD>; 2], String> {
        let h = 1e-7 * e.hi;
        let f = |h: f64| Problem::<Double>::residual(&self.at(dim_of(e + DD::from_f64(h))), &[&z[0], &z[1]], par);
        let fe: Vec<DD> = f(h)?.iter().zip(f(-h)?).map(|(a, b)| (*a - b) / DD::from_f64(2.0 * h)).collect();
        let mut w = fe.clone();
        lu.solve(&mut w);
        Ok([w, fe])
    }

    /// d eps / d Delta along the branch at a solution z: its tangent in mu, with eps in mu's place in the unknowns, so
    /// that a turn in D is an ordinary point; by the factors of a Jacobian near it and steps of refinement with the
    /// products J x in double-double. Also the last step's size over the tangent's.
    fn slope(&self, z: &[Vec<f64>], e: DD, lu: &MixedLu, par: bool) -> Result<(f64, f64), String> {
        let ([w, fe], here) = (self.by_eps(z, e, lu, par)?, self.at(dim_of(e)));
        let w: Vec<f64> = w.iter().map(|w| w.hi).collect();
        let n = w.len() - 1;
        // d(the fields, eps) / d mu
        let mut x = vec![DD::ZERO; n + 1];
        let mut size = f64::INFINITY;
        for _ in 0..30 {
            let (mut hi, mut lo): (Vec<f64>, Vec<f64>) = x.iter().map(|x| (x.hi, x.lo)).unzip();
            (hi[n], lo[n]) = (1.0, 0.0);
            let j = Jvp::<Double>::jvp(&here, &[&z[0], &z[1]], &[&hi, &lo], par)?;
            let mut r: Vec<DD> = fe.iter().zip(&j).map(|(f, j)| -(*j + *f * x[n])).collect();
            lu.solve(&mut r);
            exchanged(&mut r, &w);
            x.iter_mut().zip(&r).for_each(|(x, r)| *x = *x + *r);
            let now = amax(&r) / amax(&x);
            if now.is_nan() || now > 0.9 * size || now < 1e-15 {
                size = size.min(now);
                break;
            }
            size = now;
        }
        let m = 8 * B;
        let mean = x[m..2 * m].iter().map(|x| x.hi).sum::<f64>() / m as f64;
        Ok((x[n].hi / (std::f64::consts::TAU * (2.0 + mean)), size))
    }
}

impl<P: Precision<Native>, const B: usize> Problem<P> for Asked<'_, B> {
    fn len(&self) -> usize {
        self.sh.len()
    }
    fn residual(&self, z: &[&[f64]], par: bool) -> Result<Vec<P::Scalar>, String> {
        let r = match self.mu {
            None => self.sh.residual::<P>(z, par)?,
            Some(mu) => {
                let y = with_last(z, mu);
                self.at(dim_of(last(z))).residual::<P>(&y.iter().map(|q| &q[..]).collect::<Vec<_>>(), par)?
            }
        };
        if let Some(t) = self.steps {
            let e = if self.mu.is_some() { format!(" eps {:.10}", last(z).hi) } else { String::new() };
            eprintln!("    |F| {:.1e}{e} at {:.0} s", max_abs::<P>(&r), t.elapsed().as_secs_f64());
        }
        Ok(r)
    }
    fn jacobian(&self, z: &[&[f64]], par: bool) -> Result<(Vec<Vec<f64>>, usize), String> {
        match self.mu {
            None => self.sh.jacobian::<P>(z, par),
            Some(_) => Err("the full Jacobian is not formed at a fixed mu".into()),
        }
    }
}

/// The factors of J = F_z, and J^-1 F_eps where eps is the unknown in mu's place
struct Factors {
    lu: MixedLu,
    by_eps: Option<Vec<f64>>,
}

/// y = -J^-1 r made into the step with the column F_eps in the last one's place, w = J^-1 F_eps: by the exchange of one
/// column, x_eps = y_mu / w_mu and x = y - w x_eps elsewhere
fn exchanged(y: &mut [DD], w: &[f64]) {
    let n = y.len() - 1;
    let x = y[n] / DD::from_f64(w[n]);
    y.iter_mut().zip(w).for_each(|(y, w)| *y = *y - x * DD::from_f64(*w));
    y[n] = x;
}

impl<P: Precision<Native>> Factored<P> for Factors {
    fn solve_neg(&self, r: &[P::Scalar]) -> Vec<P::Scalar> {
        let y = Factored::<P>::solve_neg(&self.lu, r);
        let Some(w) = &self.by_eps else {
            return y;
        };
        let mut y: Vec<DD> = y.into_iter().map(P::to_dd).collect();
        exchanged(&mut y, w);
        y.into_iter().map(P::from_dd).collect()
    }
}

/// The sign of the determinant and ln |det| from the diagonal of U and the row interchanges; `perm[k]` is the row
/// exchanged with row k at step k
fn sign_and_ln(diagonal: impl Iterator<Item = f64>, perm: &[usize]) -> (i32, f64) {
    let (mut sign, mut ln) = (1, 0.0);
    for (k, u) in diagonal.enumerate() {
        if (u < 0.0) != (perm[k] != k) {
            sign = -sign;
        }
        ln += u.abs().ln();
    }
    (sign, ln)
}

/// The eigenvalues of a small symmetric matrix, falling, and its eigenvectors as rows, by Jacobi's rotations
fn symmetric_eig(mut a: Vec<Vec<f64>>) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = a.len();
    let mut v: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| (i == j) as u8 as f64).collect()).collect();
    for (p, q) in (0..30).flat_map(|_| (0..n).flat_map(|p| (p + 1..n).map(move |q| (p, q))).collect::<Vec<_>>()) {
        if a[p][q] == 0.0 {
            continue;
        }
        let th = 0.5 * (a[q][q] - a[p][p]) / a[p][q];
        let t = 1f64.copysign(th) / (th.abs() + th.hypot(1.0));
        let c = 1.0 / t.hypot(1.0);
        let s = t * c;
        for row in a.iter_mut() {
            (row[p], row[q]) = (c * row[p] - s * row[q], s * row[p] + c * row[q]);
        }
        for m in [&mut a, &mut v] {
            for k in 0..n {
                (m[p][k], m[q][k]) = (c * m[p][k] - s * m[q][k], s * m[p][k] + c * m[q][k]);
            }
        }
    }
    let mut o: Vec<usize> = (0..n).collect();
    o.sort_by(|&i, &j| a[j][j].total_cmp(&a[i][i]));
    (o.iter().map(|&i| a[i][i]).collect(), o.iter().map(|&i| v[i].clone()).collect())
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// The smallest singular values s of a matrix A of order n with unit vectors v and u, A v = s u, by inverse iteration on a
/// block of q vectors, and the steps used. solve(x, transposed) is A^-1 or A^-T on each row of x.
fn smallest<F: Fn(&[Vec<f64>], bool) -> Vec<Vec<f64>>>(n: usize, q: usize, solve: F) -> (Vec<f64>, [Vec<Vec<f64>>; 2], usize) {
    let orth = |x: &mut Vec<Vec<f64>>| {
        for i in 0..x.len() {
            for j in (0..i).chain(0..i) {
                let (done, rest) = x.split_at_mut(i);
                let d = dot(&rest[0], &done[j]);
                rest[0].iter_mut().zip(&done[j]).for_each(|(a, b)| *a -= d * b);
            }
            let d = dot(&x[i], &x[i]).sqrt();
            x[i].iter_mut().for_each(|a| *a /= d);
        }
    };
    let mut seed = 1u64;
    let mut random = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
    };
    let mut x: Vec<Vec<f64>> = (0..q).map(|_| (0..n).map(|_| random()).collect()).collect();
    orth(&mut x);
    let mut sig = vec![f64::NAN; q];
    for step in 1.. {
        let y = solve(&x, true);
        let (l, v) = symmetric_eig(y.iter().map(|a| y.iter().map(|b| dot(a, b)).collect()).collect());
        let mix = |w: &[Vec<f64>]| -> Vec<Vec<f64>> {
            v.iter().map(|c| (0..n).map(|i| c.iter().zip(w).map(|(a, b)| a * b[i]).sum()).collect()).collect()
        };
        let new: Vec<f64> = l.iter().map(|l| 1.0 / l.sqrt()).collect();
        let done = (0..q.min(3)).all(|i| (new[i] / sig[i] - 1.0).abs() < 1e-7);
        sig = new;
        if done || step == 100 {
            let mut u = mix(&y);
            u.iter_mut().zip(&sig).for_each(|(u, s)| u.iter_mut().for_each(|a| *a *= s));
            return (sig, [mix(&x), u], step);
        }
        x = solve(&mix(&y), false);
        orth(&mut x);
    }
    unreachable!()
}

/// What one solved state says of a turn of its branch in eps
#[derive(Debug)]
struct Turn {
    /// sigma |Z'| / |F_eps|, Z' = dZ/d eps: 1 where F_eps lies along u
    ratio: f64,
    /// u^T F_eps, per d ln eps, and u^T F_zz[v, v]
    c: f64,
    b: f64,
    /// the turn of eps = eps(a) for the state moved by a v: eps + sigma^2 / (2 b c)
    fold: f64,
    /// where the tangent of (d eps / ds)^2 against eps meets 0, s the arclength: eps + |Z'|^2 / (2 Z'^T Z'')
    tangent: f64,
}

/// The two estimates of a turn from one state of F(Z, eps) = 0, F_Z v = sigma u the smallest singular value. Near a turn both
/// give its eps, tangent for as long as the branch is a parabola and fold once sigma is small beside the next value; on a
/// branch that only grows steeper both move with the state. fe is dF / d ln eps, apply and solve are F_Z
/// and its inverse (which need not be exact), second(v, q) is F's second derivative along v and q eps, and inner takes from
/// a vector what the norm leaves out.
fn turn(
    eps: f64,
    u: &[f64],
    fe: &[f64],
    inner: impl Fn(&mut Vec<f64>),
    apply: impl Fn(&[f64]) -> Result<Vec<f64>, String>,
    solve: impl Fn(&[f64]) -> Vec<f64>,
    second: impl Fn(&[f64], f64) -> Result<Vec<f64>, String>,
) -> Result<Turn, String> {
    let refined = |b: &[f64], sign: f64| -> Result<Vec<f64>, String> {
        let b: Vec<f64> = b.iter().map(|a| sign * a).collect();
        let mut x = solve(&b);
        for _ in 0..3 {
            let d: Vec<f64> = b.iter().zip(apply(&x)?).map(|(b, a)| b - a).collect();
            x.iter_mut().zip(solve(&d)).for_each(|(x, d)| *x += d);
        }
        Ok(x)
    };
    let norm = |x: &[f64]| dot(x, x).sqrt();
    let cut = |x: &[f64]| {
        let mut x = x.to_vec();
        inner(&mut x);
        x
    };
    let mut v = refined(u, 1.0)?;
    let sigma = 1.0 / norm(&cut(&v));
    v.iter_mut().for_each(|a| *a *= sigma);
    let w = refined(fe, -1.0)?;
    let ww = cut(&refined(&second(&w, 1.0)?, -1.0)?);
    let w = cut(&w);
    let (c, b) = (dot(u, fe), dot(u, &second(&v, 0.0)?));
    Ok(Turn {
        ratio: sigma * norm(&w) / norm(fe),
        c,
        b,
        fold: eps * (1.0 + sigma * sigma / (2.0 * b * c)),
        tangent: eps * (1.0 + dot(&w, &w) / (2.0 * dot(&w, &ww))),
    })
}

/// Whether the field of a state's block i, of M values each, changes sign over one period: omega_4 does
fn odd(i: usize, k: usize) -> bool {
    if i < 3 || i >= 3 + NF * k {
        return i == 2 || i == 3 + NF * k + 3;
    }
    (i - 3) % NF >= eqs::S4
}

/// The derivative in t of a field given at the M points 2 pi j / M, by its harmonics
fn t_derivative(f: &[f64], odd: bool) -> Vec<f64> {
    let m = f.len();
    let at = |i: usize, j: usize| {
        let (h, sign) = (std::f64::consts::PI * (i as f64 - j as f64) / m as f64, 0.5 - ((i + j) % 2) as f64);
        sign / if odd { h.sin() } else { h.tan() }
    };
    (0..m).map(|i| (0..m).filter(|&j| j != i).map(|j| at(i, j) * f[j]).sum()).collect()
}

/// The smallest singular values of a solved state's Jacobian at fixed D, and the branch's tangent in eps = sqrt(D - 3).
/// At a turning point of the branch in D the smallest one and d eps / ds, s the arclength, go to 0 together.
///
/// The unknowns are W = eps omega_1 and the other fields, each by its mean square over t, and mu; the rows are scaled
/// likewise. The data at the center and at the light cone are left out of the norm: their high harmonics die out before
/// the first node, which gives small values that say nothing of the solution (--ends_in=1 leaves them in). error is
/// |J v - sigma u| / sigma, J v by the exact Jacobian in double-double. shift and branch are the overlaps of v with a shift
/// of t and with the branch's tangent. The shift is the only gauge direction left: xi = 1 is the light cone, so a change of
/// scale is that shift too. The phase condition holds it, so none of the values is 0 for that reason.
///
/// A smallest value that falls is no sign of a turn by itself: it falls like |F_eps| / |dZ/d eps| for any branch that grows
/// steeper. The last line has the two estimates of `turn`, which must agree between states if there is one.
fn sigma<const B: usize>(s: &StateFile, o: &Opts) -> Result<(), String> {
    if s.w {
        return Err("sigma: a state in W: examples/sigma_min.rs takes it".into());
    }
    let sh = layout::<B>(s, o)?;
    let z = s.parts(2);
    let zr: Vec<&[f64]> = z.iter().map(|v| &v[..]).collect();
    let lu = Jac::new(s, o, &sh)?.factor(&zr, true)?;
    if let MixedLu::Dense(d) = &lu {
        let (sign, ln) = sign_and_ln((0..d.n).map(|k| d.hi[k * (d.ld + 1)]), &d.perm);
        println!("det of the f64 Jacobian at fixed D: sign {sign:+} ln|det| {ln:.6}");
    }
    let (n, m, k) = (sh.len(), s.m, sh.k());
    let e = (s.d - DD::from_f64(3.0)).sqrt().hi;
    let rm = (m as f64).sqrt();
    // an unknown is c times the scaled one, a scaled row r times the row
    let (mut c, mut r) = (vec![rm; n], vec![1.0 / rm; n]);
    c[sh.off_global()] = 1.0;
    r[sh.row_extra()] = 1.0 / m as f64;
    (0..k).for_each(|i| c[sh.off_node(i) + eqs::W * m..][..m].iter_mut().for_each(|v| *v /= e));
    (0..=k).for_each(|b| r[sh.row_block(b) + eqs::W * m..][..m].iter_mut().for_each(|v| *v *= e));
    let solve = |x: &[Vec<f64>], transposed: bool| -> Vec<Vec<f64>> {
        let (before, after) = if transposed { (&c, &r) } else { (&r, &c) };
        let mut h: Vec<f64> = x.iter().flat_map(|v| v.iter().zip(before).map(|(a, b)| a / b)).collect();
        let mut l = vec![0.0; h.len()];
        lu.solve_many(&mut h, &mut l, x.len(), transposed, true);
        h.chunks(n).map(|v| v.iter().zip(after).map(|(a, b)| a / b).collect()).collect()
    };
    let all = o.kw.contains_key("ends_in");
    let inner = |v: &mut Vec<f64>| (0..n - 1).filter(|i| !all && !(3 * m..(3 + NF * k) * m).contains(i)).for_each(|i| v[i] = 0.0);
    let (sig, [v, u], steps) = smallest(n, 6, |x, transposed| {
        let mut x = x.to_vec();
        x.iter_mut().filter(|_| transposed).for_each(inner);
        let mut y = solve(&x, transposed);
        y.iter_mut().filter(|_| !transposed).for_each(inner);
        y
    });
    let mut error = Vec::new();
    for (t, u) in solve(&u[..4], false).iter().zip(&u) {
        let hi: Vec<f64> = t.iter().zip(&c).map(|(a, b)| a * b).collect();
        let j = Jvp::<Double>::jvp(&sh, &zr, &[&hi, &vec![0.0; n]], true)?;
        error.push(j.iter().zip(&r).zip(u).map(|((a, b), u)| (a.hi * b - u).powi(2)).sum::<f64>().sqrt());
    }
    // dz / dD = -J^-1 F_D, F_D by central differences in double-double
    let h = 1e-7 * e * e;
    let at = |h: f64| -> Result<Vec<DD>, String> {
        let mut t = layout::<B>(&StateFile { d: s.d + DD::from_f64(h), ..s.clone() }, o)?;
        t.segs = sh.segs.clone();
        Problem::<Double>::residual(&t, &zr, true)
    };
    let mut t: Vec<DD> = at(h)?.iter().zip(at(-h)?).map(|(a, b)| (b - *a) / DD::from_f64(2.0 * h)).collect();
    lu.solve(&mut t);
    // d / d ln eps = 2 eps^2 d / dD
    let f = 2.0 * e * e;
    let slope = std::f64::consts::TAU * f * (2.0 * t[sh.off_global()].hi + t[m..2 * m].iter().map(|v| v.hi).sum::<f64>() / m as f64);
    let mut w: Vec<f64> = t.iter().zip(&c).map(|(a, b)| f * a.hi / b).collect();
    for i in (0..k).flat_map(|i| sh.off_node(i) + eqs::W * m..sh.off_node(i) + (eqs::W + 1) * m) {
        w[i] += z[0][i] / c[i];
    }
    let apply = |x: &[f64]| -> Result<Vec<f64>, String> {
        let hi: Vec<f64> = x.iter().zip(&c).map(|(a, b)| a * b).collect();
        let j = Jvp::<Double>::jvp(&sh, &zr, &[&hi, &vec![0.0; n]], true)?;
        Ok(j.iter().zip(&r).map(|(a, b)| a.hi * b).collect())
    };
    let is_w = |i: usize| i < sh.off_global() && i >= sh.off_node(0) && i < sh.off_node(0) + NF * k * m && (i - sh.off_node(0)) / m % NF == eqs::W;
    // F at the scaled unknowns Z + h v and eps (1 + h q), rows scaled
    let moved = |v: &[f64], q: f64, h: f64| -> Result<Vec<DD>, String> {
        let grow = DD::from_f64(1.0) + DD::from_f64(h * q);
        let mut t = layout::<B>(&StateFile { d: DD::from_f64(3.0) + (s.d - DD::from_f64(3.0)) * grow * grow, ..s.clone() }, o)?;
        t.segs = sh.segs.clone();
        let y: Vec<DD> = (0..n)
            .map(|i| {
                let x = DD::new(z[0][i], z[1][i]) + DD::from_f64(h) * DD::from_f64(v[i] * c[i]);
                if is_w(i) { x / grow } else { x }
            })
            .collect();
        let (hi, lo): (Vec<f64>, Vec<f64>) = y.iter().map(|y| (y.hi, y.lo)).unzip();
        Ok(Problem::<Double>::residual(&t, &[&hi, &lo], true)?.iter().zip(&r).map(|(a, b)| *a * DD::from_f64(*b)).collect())
    };
    let h = 1e-6;
    let fe: Vec<f64> = moved(&vec![0.0; n], 1.0, h)?.iter().zip(moved(&vec![0.0; n], 1.0, -h)?).map(|(a, b)| (*a - b).hi / (2.0 * h)).collect();
    let second = |v: &[f64], q: f64| -> Result<Vec<f64>, String> {
        let h = 1e-5 / dot(v, v).sqrt().max(1.0);
        let (a, b, c) = (moved(v, q, h)?, moved(v, 0.0, 0.0)?, moved(v, q, -h)?);
        Ok((0..n).map(|i| (a[i] - b[i] - b[i] + c[i]).hi / (h * h)).collect())
    };
    let last = turn(e, &u[0], &fe, inner, apply, |b| solve(&[b.to_vec()], false).remove(0), second)?;
    let len = dot(&w, &w).sqrt();
    let mut g: Vec<f64> = (0..n - 1).step_by(m).flat_map(|i| t_derivative(&z[0][i..][..m], odd(i / m, k))).chain([0.0]).collect();
    g.iter_mut().zip(&c).for_each(|(a, b)| *a /= b);
    println!(
        "D {} eps {e:.8} M {m} nodes {k} sigma {:.5e} dDelta/dlneps {slope:.7} |dZ/dlneps| {len:.6e} deps/ds {:.6e} steps {steps}",
        s.d.hi,
        sig[0],
        1.0 / (len / e).hypot(1.0),
    );
    inner(&mut w);
    inner(&mut g);
    let (wlen, glen) = (dot(&w, &w).sqrt(), dot(&g, &g).sqrt());
    for i in 0..4 {
        let v = &v[i];
        // the mean harmonic, sqrt(|dv/dt|^2 / |v|^2), and the field that holds most of v
        let d: f64 = (3..3 + NF * k).map(|b| t_derivative(&v[b * m..][..m], odd(b, k)).iter().map(|a| a * a).sum::<f64>()).sum();
        let size = |b: &usize| dot(&v[b * m..][..m], &v[b * m..][..m]);
        let b = (3..3 + NF * k).max_by(|a, b| size(a).total_cmp(&size(b))).unwrap();
        println!(
            "  sigma {:.5e} error {:.1e} shift {:.4} branch {:.4} mean harmonic {:.1} largest: field {} at x {} ({:.2})",
            sig[i],
            error[i],
            dot(v, &g).abs() / glen,
            dot(v, &w).abs() / wlen,
            d.sqrt(),
            (b - 3) % NF,
            s.nodes[(b - 3) / NF],
            size(&b),
        );
    }
    println!(
        "  turn: sigma |Z'|/|F_eps| {:.4} u.F_eps {:.4e} u.F_zz[v,v] {:.4e} fold at eps {:.7} tangent meets 0 at eps {:.7}",
        last.ratio, last.c, last.b, last.fold, last.tangent
    );
    Ok(())
}

/// A solve's last state, whether it converged, its first step's contraction theta_0, with --slope=1 d eps / d Delta, and
/// what --cut left out
type Solved = (StateFile, bool, f64, f64, String);

const AT_FLOOR: &str = "the residual is at its floor";

/// The factors of an f64 Jacobian, and the grid they belong to
type Kept = (usize, Vec<f64>, Rc<Factors>);

thread_local! {
    /// the last factors of a solve with --keep
    static KEPT: RefCell<Option<Kept>> = const { RefCell::new(None) };
}

/// Newton's method from a state, the residual in P. The Newton matrix is the f64 Jacobian, factored in the staircase
/// of its nonzero blocks and kept while Broyden's updates contract; `--jac=full` is the exact Jacobian in P at every
/// step, which the f64 one falls back to when it does not reach the bar, unless `--jac=f64` is given. With `--keep=1` a
/// solve starts from the last one's factors on the same grid, for a walk whose Jacobian costs far more than a residual; the
/// first contraction is then that of the old factors. Below `--near` (20) times the tolerance no new Jacobian is formed;
/// the residual's floor rises with M. With `--fix=mu` the state's mu stays and D is solved for.
fn solve_in<P: Precision<Native>, const B: usize>(s: &StateFile, o: &Opts, np: usize) -> Result<Solved, String> {
    if s.w && (o.kw.contains_key("fix") || o.kw.contains_key("slope")) {
        return Err("--fix and --slope take a state in omega_1: convert it with --vars=w".into());
    }
    let sh = layout::<B>(s, o)?;
    let (tol, bar) = if np == 4 { (1e-55, 1e-45) } else { (5e-28, 1e-24) };
    let mut full = o.kw.get("jac").is_some_and(|v| v == "full");
    let g = growth(s.m, &s.nodes, s.z[0][sh.off_global()]);
    if !full && g[0].max(g[1]) > GROWTH.2 {
        let better: Vec<String> = placed(s.m, &s.nodes, s.z[0][sh.off_global()]).iter().map(|x| format!("{x:.4}")).collect();
        println!("  warning: the end nodes are far in for {} points, growth {:.1} and {:.1}; regrid gives {}", s.m, g[0], g[1], better.join(","));
    }
    let jac = Jac::new(s, o, &sh)?;
    let mu = match o.kw.get("fix").map(|v| v.as_str()) {
        None => None,
        Some("mu") if np == 2 && o.kw.get("jac").is_some_and(|v| v == "f64") => Some(last(&[&s.z[0], &s.parts(2)[1]])),
        Some("mu") => return Err("--fix=mu works in double-double, with --jac=f64".into()),
        Some(v) => return Err(format!("--fix={v}: mu")),
    };
    let near = o.kw.get("near").map_or(Ok(20.0), |v| v.parse::<f64>().map_err(|e| format!("--near: {e}")))?;
    let slow_steps = o.kw.get("slow").map_or(Ok(0), |v| v.parse().map_err(|e| format!("--slow: {e}")))?;
    let slope = Cell::new(f64::NAN);
    // converged, stopped by the slow rule, theta_0
    let run = |full: bool, z: &mut Vec<Vec<f64>>| -> Result<(bool, bool, f64), String> {
        let t = Instant::now();
        let asked = Asked { sh: &sh, steps: o.kw.contains_key("steps").then_some(t), mu, o };
        let (r, how) = if full {
            let opts = NewtonOpts { tol, floor_cut: 10.0, slow_steps, max_iter: o.iter, ..Default::default() };
            (sh.newton::<P>(z, &opts)?, "full Jacobians".to_string())
        } else {
            let opts = NewtonOpts { tol, floor_cut: 2.0, slow_steps, max_iter: 4 * o.iter, ..Default::default() };
            let q = QuasiOpts { theta_max: 0.5, max_updates: 40 };
            let (last_lu, formed) = (RefCell::new(None::<Rc<Factors>>), Cell::new(0));
            let same = |k: &Kept| (k.0, &k.1, k.2.by_eps.is_some()) == (s.m, &s.nodes, mu.is_some());
            let old = RefCell::new(KEPT.with(|k| k.borrow_mut().take()).filter(same).map(|k| k.2));
            let factor = |z: &[&[f64]]| -> Result<Rc<Factors>, String> {
                if let Some(lu) = old.borrow_mut().take() {
                    *last_lu.borrow_mut() = Some(lu.clone());
                    return Ok(lu);
                }
                let lu = Rc::new(match mu {
                    None => Factors { lu: jac.factor(z, opts.par)?, by_eps: None },
                    Some(mu) => {
                        let here = Jac::new(&StateFile { d: dim_of(last(z)), ..s.clone() }, o, &sh)?;
                        let y = with_last(z, mu);
                        let lu = here.factor(&y.iter().map(|q| &q[..]).collect::<Vec<_>>(), opts.par)?;
                        let [w, _] = asked.by_eps(&y, last(z), &lu, opts.par)?;
                        Factors { by_eps: Some(w.iter().map(|w| w.hi).collect()), lu }
                    }
                });
                if asked.steps.is_some() {
                    eprintln!("    f64 Jacobian {} at {:.0} s", formed.get() + 1, t.elapsed().as_secs_f64());
                }
                *last_lu.borrow_mut() = Some(lu.clone());
                formed.set(formed.get() + 1);
                Ok(lu)
            };
            let early = o.kw.get("mutate").is_some_and(|v| v == "early");
            let near = NewtonOpts { tol: if early { 1e3 } else { near * tol }, ..opts };
            let (mut r, i) = newton_quasi::<P, _, _>(&asked, z, &near, &q, factor)?;
            if r.converged && *r.fnorm.last().unwrap() > tol {
                // the last digits on the factors at hand: at the residual's floor new ones change nothing
                let calls = Cell::new(0);
                let same = |z: &[&[f64]]| {
                    let lu = last_lu.borrow().clone();
                    match (calls.replace(calls.get() + 1), lu) {
                        (0, Some(lu)) => Ok(lu),
                        (0, None) => factor(z),
                        _ => Err(AT_FLOOR.to_string()),
                    }
                };
                match newton_quasi::<P, _, _>(&asked, z, &opts, &q, same) {
                    Ok((e, _)) => r.fnorm.extend(&e.fnorm[1..]),
                    Err(e) if e == AT_FLOOR => {
                        let zr: Vec<&[f64]> = z.iter().map(|v| &v[..]).collect();
                        r.fnorm.push(max_abs::<P>(&Problem::<P>::residual(&asked, &zr, opts.par)?));
                    }
                    Err(e) => return Err(e),
                }
            }
            if o.kw.contains_key("slope") && (r.converged || *r.fnorm.last().unwrap() < bar) {
                let zr: Vec<&[f64]> = z.iter().map(|v| &v[..]).collect();
                let (y, e) = match mu {
                    None => (z.clone(), eps_of(s.d)),
                    Some(mu) => (with_last(&zr, mu), last(&zr)),
                };
                if let Some(lu) = &*last_lu.borrow() {
                    let (v, size) = asked.slope(&y, e, &lu.lu, opts.par)?;
                    println!("  deps/dDelta {v:.12e}, last refinement {size:.1e}");
                    slope.set(v);
                }
            }
            if o.kw.contains_key("keep") && (r.converged || *r.fnorm.last().unwrap() < bar) {
                KEPT.with(|k| *k.borrow_mut() = last_lu.take().map(|lu| (s.m, s.nodes.clone(), lu)));
            }
            (r, format!("{} f64 Jacobians, {} updates", formed.get(), i.quasi_steps))
        };
        let f = r.fnorm.iter().map(|v| format!("{v:.1e}")).collect::<Vec<_>>().join(" ");
        println!("  Newton |F| {f}; {:?}; {how}; {} unknowns, {:.1} s", r.stop, sh.len(), t.elapsed().as_secs_f64());
        // at the floor of the arithmetic, or below the bar
        let ok = r.converged || *r.fnorm.last().unwrap() < bar;
        Ok((ok, matches!(r.stop, Stop::Slow { .. }), r.first_contraction()))
    };
    let start = || match mu {
        None => s.parts(np),
        Some(_) => with_last(&[&s.z[0], &s.parts(2)[1]], eps_of(s.d)),
    };
    let mut z = start();
    let (mut ok, slow, mut theta) =
        run(full, &mut z).or_else(|e| if full { Err(e) } else { println!("  failed: {e}"); Ok((false, false, 0.0)) })?;
    if !ok && !slow && !o.kw.contains_key("jac") {
        full = true;
        z = start();
        (ok, _, theta) = run(full, &mut z)?;
    }
    let zr: Vec<&[f64]> = z.iter().map(|v| &v[..]).collect();
    if let Some(mu) = mu {
        return Ok((StateFile { d: dim_of(last(&zr)), z: with_last(&zr, mu), ..s.clone() }, ok, theta, slope.get(), String::new()));
    }
    Ok((StateFile { z, ..s.clone() }, ok, theta, slope.get(), String::new()))
}

fn solve<const B: usize>(s: &StateFile, o: &Opts) -> Result<Solved, String> {
    if o.kw.contains_key("noise") {
        return if o.quad { strong::joint_in::<Quad, B>(s, o, 4) } else { strong::joint_in::<Double, B>(s, o, 2) };
    }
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
    let bar = o.kw.get("constraint").map_or(Ok(1e-3), |v| v.parse::<f64>().map_err(|e| format!("--constraint: {e}")))?;
    let (r, mut ok, _, _, left_out) = solve::<B>(s, o)?;
    r.write(out)?;
    let q = quality::<B>(&r, o)?;
    if ok && q.doubtful(bar) {
        println!("  the constraint is {:.1e} times the top quarter of harmonics (bars: 1000 times, and {bar:.1e})", q.constraint / q.top);
        println!("  the state is under-resolved or a false root; solve it at a higher M: the constraint falls for the first and stays for the second");
        ok = false;
    }
    println!("{}{left_out} {} {} Delta {} M {}; {q}", if ok { "SOLVED" } else { "NOT SOLVED" }, pname(r.w), r.d.hi, show(delta(&r)), r.m);
    Ok(ok)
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
            #[cfg(any(feature = "all-sizes", feature = "large-sizes"))]
            128 => $($f)::+::<16>($($a),*),
            #[cfg(any(feature = "all-sizes", feature = "large-sizes"))]
            160 => $($f)::+::<20>($($a),*),
            #[cfg(any(feature = "all-sizes", feature = "large-sizes"))]
            192 => $($f)::+::<24>($($a),*),
            #[cfg(any(feature = "all-sizes", feature = "large-sizes"))]
            224 => $($f)::+::<28>($($a),*),
            #[cfg(any(feature = "all-sizes", feature = "large-sizes"))]
            256 => $($f)::+::<32>($($a),*),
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
    let m = o.kw.get("M").map_or(Ok(s.m), |v| v.parse().map_err(|e| format!("--M: {e}")))?;
    let nodes = match o.kw.get("nodes") {
        Some(v) => v.split(',').map(|x| x.parse::<f64>().map_err(|e| format!("--nodes: {x}: {e}"))).collect::<Result<Vec<_>, _>>()?,
        None => placed(m, &s.nodes, *s.z[0].last().unwrap()),
    };
    println!("  M {m}, nodes {nodes:?}");
    moved(s, &nodes, m, o)?.write(out).map(|_| true)
}

/// The variable of the prediction in D
#[derive(Clone, Copy, PartialEq)]
enum By {
    D,
    Inverse,
    InverseRoot,
    Eps,
}

/// The state at D predicted by Lagrange's polynomial through the given ones (their grids alike): in D, or in 1/D or
/// D^-1/2 for the fields times sqrt(D) and for mu
fn predict(h: &[StateFile], d: f64, by: By) -> StateFile {
    let at = |d: DD| match by {
        By::D => d,
        By::Inverse => DD::ONE / d,
        By::InverseRoot => DD::ONE / d.sqrt(),
        By::Eps => eps_of(d),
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
    let size: Vec<DD> = h.iter().map(|s| if matches!(by, By::D | By::Eps) { DD::ONE } else { (s.d / DD::from_f64(d)).sqrt() }).collect();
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

/// predict in eps = sqrt(D - 3), of eps omega_1 in place of omega_1, which grows as 1 / eps towards D = 3
fn predict_eps(h: &[StateFile], d: f64) -> StateFile {
    let turned = |s: &StateFile, back: bool| {
        let mut z = s.parts(2);
        Var::scale::<Double>(eps_of(s.d), &mut z, s.m, s.nodes.len(), back);
        StateFile { z, ..s.clone() }
    };
    let h: Vec<StateFile> = h.iter().map(|s| turned(s, false)).collect();
    turned(&predict(&h, d, By::Eps), true)
}

/// predict, the harmonics of t above `from` from fewer of the nearest states: 3 less for every 2 harmonics, down to 3. They fall fast, so a
/// low order is enough, and it multiplies the noise that --cut leaves in them far less.
fn tapered<const B: usize>(h: &[StateFile], d: f64, by: By, from: f64, o: &Opts) -> Result<StateFile, String> {
    let sh = layout::<B>(&h[0], o)?;
    let g = galerkin::Galerkin::<Double, B>::new(&sh, 8 * B)?;
    let mut h: Vec<StateFile> = h.iter().map(|s| StateFile { z: g.coefficients(&s.parts(2)), ..s.clone() }).collect();
    h.sort_by(|a, b| (a.d.hi - d).abs().total_cmp(&(b.d.hi - d).abs()));
    let mut out = predict(&h, d, by);
    for n in 3..h.len() {
        let few = predict(&h[..n], d, by);
        for i in 0..few.z[0].len() {
            let k = g.name(i).rsplit_once(' ').map_or(0.0, |v| v.1.parse::<f64>().unwrap());
            if k > from && (h.len() as f64 - (1.5 * (k - from)).floor()).max(3.0) == n as f64 {
                (out.z[0][i], out.z[1][i]) = (few.z[0][i], few.z[1][i]);
            }
        }
    }
    let z = g.state(&out.z.iter().map(|v| &v[..]).collect::<Vec<_>>());
    Ok(StateFile { z, ..out })
}

fn by(kw: &HashMap<String, String>) -> Result<By, String> {
    match kw.get("by").map(|v| v.as_str()) {
        None | Some("D") => Ok(By::D),
        Some("1/D") => Ok(By::Inverse),
        Some("D^-1/2") => Ok(By::InverseRoot),
        Some("eps") => Ok(By::Eps),
        Some(v) => Err(format!("--by={v}: D, 1/D, D^-1/2 or eps")),
    }
}

/// The walk's variable p and what its history holds: D and the states, or eps = sqrt(D - 3) and the states with eps
/// omega_1 for omega_1, which grows as 1 / eps towards D = 3, or mu and those states with eps in mu's place, which goes on
/// where the branch turns back in D. The polynomials of the predictor fit the last two better.
#[derive(Clone, Copy, PartialEq)]
enum Var {
    D,
    Eps,
    Mu,
}

impl Var {
    /// eps omega_1 for omega_1 at the `k` nodes, or back
    fn scale<P: Precision<Native>>(eps: DD, z: &mut [Vec<f64>], m: usize, k: usize, back: bool) {
        let f = if back {
            // a step of Newton's method from the double-double 1 / eps
            let r = P::from_dd(DD::ONE / eps);
            r + r * (P::ONE - P::from_dd(eps) * r)
        } else {
            P::from_dd(eps)
        };
        let mut part = vec![0.0; P::PARTS];
        for i in (0..k).flat_map(|j| (0..m).map(move |i| (3 + NF * j + eqs::W) * m + i)) {
            for (x, q) in part.iter_mut().zip(z.iter()) {
                *x = q[i];
            }
            let v = P::from_raw(&part) * f;
            for (j, q) in z.iter_mut().enumerate() {
                q[i] = P::part(v, j);
            }
        }
    }

    /// The state as the history holds it
    fn point<P: Precision<Native>>(self, s: &StateFile) -> Point {
        let (mut z, e) = (s.parts(P::PARTS), eps_of(s.d));
        if self != Var::D {
            Var::scale::<P>(e, &mut z, s.m, s.nodes.len(), false);
        }
        let mu = last(&[&s.z[0], &s.parts(2)[1]]);
        match self {
            Var::D => Point { p: s.d, z },
            Var::Eps => Point { p: e, z },
            Var::Mu => Point { p: mu, z: with_last(&z.iter().map(|q| &q[..]).collect::<Vec<_>>(), e) },
        }
    }

    fn state<P: Precision<Native>>(self, pt: &Point, m: usize, nodes: &[f64]) -> StateFile {
        let mut z = pt.z.clone();
        let e = match self {
            Var::Mu => last(&[&z[0], &z[1]]),
            _ => pt.p,
        };
        if self != Var::D {
            Var::scale::<P>(e, &mut z, m, nodes.len(), true);
        }
        let d = match self {
            Var::D => pt.p,
            // D is a double: eps^2 + 3 is one up to its rounding
            Var::Eps => DD::from_f64(dim_of(e).hi),
            Var::Mu => {
                z = with_last(&[&z[0], &z[1]], pt.p);
                dim_of(e)
            }
        };
        StateFile { d, w: false, m, nodes: nodes.to_vec(), z }
    }
}

/// The walk's side of the solver: the layout of its states, the bars of its checks and what it saves
struct Walker {
    dir: String,
    /// the variables W and eps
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
    /// d eps / d Delta at the last point solved, with --slope=1
    slope: f64,
    /// what --cut left out there
    left_out: String,
    var: Var,
    from: Instant,
}

impl Walker {
    fn state(&self, pt: &Point) -> StateFile {
        let state = if self.o.quad { Var::state::<Quad> } else { Var::state::<Double> };
        state(self.var, pt, self.m, &self.nodes)
    }

    /// The file that holds a kept state: D<D>.rts as solved, or its copy on the walk's present grid, written if missing
    fn kept(&self, s: &StateFile) -> Result<String, String> {
        let moved = format!("D{}_M{}_x{:.4}_{:.4}.rts", s.d.hi, s.m, s.nodes[0], s.nodes.last().unwrap());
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
            pt.z = self.var.point::<P>(&moved(&self.state(pt), &nodes, m, &self.o)?).z;
        }
        println!("  the states moved to M {m}, nodes {nodes:?}");
        (self.nodes, self.m) = (nodes, m);
        Ok(())
    }

    /// Writes the last state and any other not yet on disk, and last.txt, from which the walk resumes. The history is
    /// then what a resumed walk reads.
    fn save<P: Precision<Native>>(&self, hist: &mut [Point], step: f64) -> Result<(), String> {
        let mut o = format!("rtshoot walk 1\nstep {step:?}\nkc {}\nks {}\n", self.o.kc, self.o.ks);
        match self.var {
            Var::D => {}
            Var::Eps => o += "var eps\n",
            Var::Mu => o += "var mu\n",
        }
        let new = self.state(&hist[hist.len() - 1]);
        new.write(&format!("{}/{}{}.rts", self.dir, pname(new.w), new.d.hi))?;
        for pt in hist {
            let name = self.kept(&self.state(pt))?;
            o += &format!("state {name}\n");
            if self.var != Var::D {
                // eps omega_1 / eps is omega_1 up to its rounding
                pt.z = self.var.point::<P>(&StateFile::read(&format!("{}/{name}", self.dir))?).z;
            }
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
        println!("[{:5.0} s] D {} M {} kc {} ks {}", self.from.elapsed().as_secs_f64(), s.d.hi, self.m, self.o.kc, self.o.ks);
        let solved = sized!(self.m, solve(&s, &self.o)).inspect_err(|e| println!("  failed: {e}"));
        let (r, true, theta, slope, left_out) = solved? else {
            return Err("Newton's method did not converge".into());
        };
        *z = self.var.point::<P>(&r).z;
        self.slope = slope;
        self.left_out = left_out;
        println!("  theta_0 {theta:.1e}");
        Ok(theta)
    }

    /// The double of the decimal to 12 places of D, so that a file's name and the row's D are the D that was solved, or of mu
    fn land(&self, p: DD) -> DD {
        let short = |x: DD| DD::from_f64((x.hi * 1e12).round() / 1e12);
        match self.var {
            Var::D | Var::Mu => short(p),
            Var::Eps => eps_of(short(DD::from_f64(dim_of(p).hi))),
        }
    }

    fn check(&mut self, hist: &mut [Point], new: &mut Point, err: f64) -> Result<Verdict, String> {
        if err > self.jump {
            println!("  refused: prediction off by {err:.1e}");
            return Ok(Verdict::Refuse(format!("the prediction was off by {err:.1e}")));
        }
        let s = self.state(new);
        let q = sized!(self.m, quality(&s, &self.o))?;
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
        let mu = *s.z[0].last().unwrap();
        if above(top, self.top) {
            let Some(&m2) = self.sizes.iter().find(|&&m| m > self.m) else {
                return Ok(Verdict::Stop(format!("the top quarter of harmonics is {top:.1e} at M {}", self.m)));
            };
            self.move_all::<P>(hist, new, placed(m2, &self.nodes, mu), m2)?;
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
        // the ends' growth rises as mu falls
        let nodes = placed(self.m, &self.nodes, mu);
        if nodes != self.nodes {
            self.move_all::<P>(hist, new, nodes, self.m)?;
            return Ok(Verdict::Again);
        }
        Ok(Verdict::Take)
    }

    fn taken(&mut self, hist: &mut [Point], at: &Taken) -> Result<bool, String> {
        let s = self.state(&hist[hist.len() - 1]);
        self.save::<P>(hist, at.next)?;
        let path = format!("{}/walk.csv", self.dir);
        let new = !std::path::Path::new(&path).exists();
        let mut row = String::new();
        if new {
            row += "D,M,kc,ks,Delta,mu,step,points,theta,err,refused,constraint,top,centre,cone,next,seconds,constraint_x,deps_dDelta\n";
        }
        let q = self.last.as_ref().ok_or("a point taken without a check")?;
        let mu = DD::new(*s.z[0].last().unwrap(), *s.z[1].last().unwrap());
        row += &format!(
            "{},{},{},{},{},{},{},{},{:.2e},{:.2e},{},{:.2e},{:.2e},{:.2e},{:.2e},{},{:.0},{},{:.12e}\n",
            s.d.hi, self.m, self.o.kc, self.o.ks, show(delta(&s)), show(mu), at.step, at.points, at.theta, at.err, at.refused,
            q.constraint, q.top, q.centre, q.cone, at.next, self.from.elapsed().as_secs_f64(), q.at, self.slope
        );
        std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(&path)
            .and_then(|mut f| f.write_all(row.as_bytes()))
            .map_err(|e| format!("{path}: {e}"))?;
        println!("[{:5.0} s] SOLVED{} D {} Delta {} next step {}", self.from.elapsed().as_secs_f64(), self.left_out, s.d.hi, show(delta(&s)), at.next);
        Ok(true)
    }
}

/// The states, step, orders kc and ks and variable that DIR/last.txt names
fn resume(dir: &str) -> Result<(Vec<StateFile>, f64, usize, usize, Var), String> {
    let path = format!("{dir}/last.txt");
    let t = std::fs::read_to_string(&path).map_err(|e| format!("{path}: {e}"))?;
    let (mut h, mut step, mut k, mut var) = (Vec::new(), f64::NAN, [0usize; 2], Var::D);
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
            "var" if v == "eps" => var = Var::Eps,
            "var" if v == "mu" => var = Var::Mu,
            "state" => h.push(StateFile::read(&format!("{dir}/{v}"))?),
            _ => return Err(bad(&"unknown line")),
        }
    }
    Ok((h, step, k[0], k[1], var))
}

fn compiled<const B: usize>() -> Result<(), String> {
    Ok(())
}

fn walk(dir: &str, files: &[&str], o: &Opts) -> Result<bool, String> {
    let get = |k: &str, d: f64| o.kw.get(k).map_or(Ok(d), |v| v.parse::<f64>().map_err(|e| format!("--{k}: {e}")));
    let to = get("to", f64::NAN)?;
    if to.is_nan() {
        return Err("walk needs --to=D, or --to=MU with --var=mu".into());
    }
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    let mut o = o.clone();
    o.kw.entry("slow".into()).or_insert("2".into());
    // half the step costs less than the full Jacobians of a solve that failed
    o.kw.entry("jac".into()).or_insert("f64".into());
    let mut step = get("step", 0.03125)?;
    let given = match o.kw.get("var").map(|v| v.as_str()) {
        None => None,
        Some("D") => Some(Var::D),
        Some("eps") => Some(Var::Eps),
        Some("mu") => Some(Var::Mu),
        Some(v) => return Err(format!("--var={v}: D, eps or mu")),
    };
    let mut var = given.unwrap_or(Var::D);
    let mut h = files.iter().map(|f| StateFile::read(f)).collect::<Result<Vec<_>, _>>()?;
    if h.is_empty() {
        (h, step, o.kc, o.ks, var) = resume(dir)?;
        if given.is_some_and(|v| v != var) {
            return Err(format!("{dir} holds a walk in the other variable, and its step is in it"));
        }
    } else if std::path::Path::new(&format!("{dir}/last.txt")).exists() {
        return Err(format!("{dir} holds a walk: resume it without STATE, or give another OUTDIR"));
    }
    // in the direction of travel: the last state is the one nearest to `to`
    let at = |s: &StateFile| if var == Var::Mu { *s.z[0].last().unwrap() } else { s.d.hi };
    h.sort_by(|a, b| (at(b) - to).abs().total_cmp(&(at(a) - to).abs()));
    if var == Var::Mu {
        o.kw.insert("fix".into(), "mu".into());
    }
    if h.is_empty() {
        return Err("walk: no state".into());
    }
    if h.iter().any(|s| s.w) {
        return Err("walk: a state in W: convert it with --vars=w and use --var=eps".into());
    }
    let (m, new) = (h.iter().map(|s| s.m).max().unwrap(), &h[h.len() - 1]);
    let nodes = placed(m, &new.nodes, *new.z[0].last().unwrap());
    // a state may come from another grid
    h = h.iter().map(|s| moved(s, &nodes, m, &o)).collect::<Result<_, _>>()?;
    let large = cfg!(any(feature = "all-sizes", feature = "large-sizes"));
    let sizes = o.kw.get("Ms").map_or(if large { "48,64,96,128,192,256" } else { "48,64,96" }, |v| v);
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
        slope: f64::NAN,
        left_out: String::new(),
        var,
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
    let mut hist: Vec<Point> = h.iter().map(|s| w.var.point::<P>(s)).collect();
    let to = if w.var == Var::Eps { eps_of(DD::from_f64(to)) } else { DD::from_f64(to) };
    multisolver::walk::walk::<P, _>(&mut w, &mut hist, to, opts)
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
        Some("strong") => strong::MUT_STRONG,
        Some("dcon") => strong::MUT_DCON,
        Some("joint") => strong::MUT_JOINT,
        Some(k) => return Err(format!("--mutate={k}: coef, cone, early, wsrc, eps, strong, dcon or joint")),
    };
    let known = [
        "jac", "ends", "lanes", "jkt", "jks", "kt", "kc", "ks", "plan_tol", "iter", "prec", "mutate", "slow", "M", "nodes", "to",
        "step", "min_step", "max_step", "var", "order", "theta", "err", "jump", "constraint", "constraint_ratio", "top", "Ms",
        "tail", "kmax", "ks_max", "steps", "ends_in", "keep", "fix", "near", "slope", "det", "vars", "root",
        "rates", "tol", "scan", "box", "trend", "beyn", "out", "vectors", "refine", "poly", "poly_bar", "span", "lu", "coarse",
        "harm", "cut", "weak", "sweeps", "last", "chord", "inner", "leap", "pass", "dstep", "perturb", "stage", "dirs", "noise", "accept", "kick", "curve", "exact", "full", "fast", "tau_c", "prior", "floor", "rate", "by", "taper", "scaled", "cone",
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
        ["sigma", files @ ..] if !files.is_empty() => {
            for f in files {
                let s = StateFile::read(f)?;
                sized!(s.m, sigma(&s, &o))?;
            }
            Ok(true)
        }
        ["svals", f] => {
            let s = StateFile::read(f)?;
            sized!(s.m, galerkin::sigma(&s, &o)).map(|_| true)
        }
        ["predict", out, files @ ..] if !files.is_empty() => {
            let mut h = files.iter().map(|f| StateFile::read(f)).collect::<Result<Vec<_>, _>>()?;
            if let Some(f) = h.iter().find(|f| f.w || f.m != h[0].m || f.nodes != h[0].nodes) {
                return Err(format!("predict: the state at {} {} is not on the first one's grid, or in W", pname(f.w), f.d.hi));
            }
            let d = kw.get("to").ok_or("predict needs --to=D")?.parse().map_err(|e| format!("--to: {e}"))?;
            h.sort_by(|a, b| a.d.hi.total_cmp(&b.d.hi));
            let by = by(&kw)?;
            let r = match kw.get("taper") {
                Some(v) => {
                    let from = v.parse().map_err(|e| format!("--taper: {e}"))?;
                    sized!(h[0].m, tapered(&h, d, by, from, &o))?
                }
                None if by == By::Eps => predict_eps(&h, d),
                None => predict(&h, d, by),
            };
            r.write(out).map(|_| true)
        }
        ["regrid", f, out] => regrid(&StateFile::read(f)?, out, &o),
        ["mirror", f, out] => mirror(&StateFile::read(f)?)?.write(out).map(|_| true),
        ["convert", f, out] => {
            let to = o.kw.get("vars").ok_or("convert needs --vars=W or --vars=w")?;
            convert(&StateFile::read(f)?, to == "W")?.write(out).map(|_| true)
        }
        ["modes", f] => {
            let s = StateFile::read(f)?;
            sized!(s.m, modes::modes(&s, &o))
        }
        ["jac", f, out] => {
            let s = StateFile::read(f)?;
            sized!(s.m, modes::jacobian(&s, out, &o)).map(|_| true)
        }
        ["walk", dir, files @ ..] => walk(dir, files, &o),
        ["eqrhs", f] => {
            let text = std::fs::read_to_string(f).map_err(|e| format!("{f}: {e}"))?;
            let m = text.split_whitespace().nth(3).and_then(|s| s.parse::<usize>().ok()).unwrap_or(0);
            sized!(m, rhs::rhs(&text)).map(|_| true)
        }
        _ => Err("rtshoot resid STATE | newton STATE OUT | regrid STATE OUT | convert STATE OUT --vars=W|w | mirror STATE OUT | sigma STATE... | svals STATE | predict OUT STATE... --to=D | modes STATE | jac STATE OUT | walk OUTDIR [STATE...] --to=D".into()),
    }
}

fn main() {
    // Windows gives the main thread 1 MB, and rayon's threads get 2 MB: debug frames need more
    rayon::ThreadPoolBuilder::new().stack_size(64 << 20).build_global().unwrap();
    let worker = std::thread::Builder::new().stack_size(64 << 20).spawn(run).unwrap();
    match worker.join().unwrap_or_else(|_| std::process::exit(101)) {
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

    /// A = R diag(d) with a reflection R = 1 - 2 u u^T, |u| = 1, so its singular values are d
    #[test]
    fn smallest_singular_values() {
        let d: Vec<f64> = [3e-6, 3.1e-6, 2e-3].into_iter().chain((3..60).map(|i| i as f64)).collect();
        let n = d.len();
        let u: Vec<f64> = (0..n).map(|i| ((i * i + 1) as f64).sin()).collect();
        let uu = dot(&u, &u);
        let reflect = |x: &[f64]| -> Vec<f64> { x.iter().zip(&u).map(|(a, b)| a - 2.0 * dot(x, &u) / uu * b).collect() };
        let div = |x: &[f64]| -> Vec<f64> { x.iter().zip(&d).map(|(a, b)| a / b).collect() };
        let (s, [v, u], _) = smallest(n, 6, |x, t| x.iter().map(|x| if t { reflect(&div(x)) } else { div(&reflect(x)) }).collect());
        assert!((0..3).all(|i| (s[i] / d[i] - 1.0).abs() < 1e-9), "{s:?}");
        assert!((v[0][0].abs() - 1.0).abs() < 1e-9);
        let r0: Vec<f64> = reflect(&[&[1.0][..], &vec![0.0; n - 1]].concat());
        assert!((dot(&u[0], &r0).abs() - 1.0).abs() < 1e-9);
    }

    /// Fields quadratic in eps = sqrt(D - 3), with omega_1 = (a quadratic) / eps, come back exactly in eps and not in D
    #[test]
    fn predictor_in_eps() {
        let (m, k) = (4, 2);
        let at = |d: f64| {
            let e = (d - 3.0f64).sqrt();
            let mut hi: Vec<f64> = (0..m * (7 + NF * k) + 1).map(|i| 1.0 + 0.1 * i as f64 * e - 0.3 * e * e).collect();
            for i in (0..k).flat_map(|j| (0..m).map(move |i| (3 + NF * j + eqs::W) * m + i)) {
                hi[i] /= e;
            }
            StateFile { d: DD::from_f64(d), w: false, m, nodes: vec![0.3, 0.6], z: vec![hi.clone(), vec![0.0; hi.len()]] }
        };
        let h: Vec<StateFile> = [3.3, 3.2, 3.1].map(at).to_vec();
        let off = |s: StateFile| s.z[0].iter().zip(&at(3.04).z[0]).map(|(a, b)| (a / b - 1.0).abs()).fold(0.0, f64::max);
        assert!(off(predict_eps(&h, 3.04)) < 1e-12);
        assert!(off(predict(&h, 3.04, By::D)) > 1e-3);
    }

    /// One planted branch y0(eps) among six unknowns, mixed by a reflection: g(y0, eps) = 0 and y_i = a_i y0
    fn planted(g: impl Fn(f64, f64) -> f64, y0: f64, eps: f64) -> Turn {
        let n = 6;
        let a = [1.0, 0.3, -0.2, 0.1, 0.25, -0.15];
        let q = [0.5, -0.3, 0.7, 0.2, -0.1, 0.4];
        let qq = dot(&q, &q);
        let mix = |x: &[f64]| -> Vec<f64> { x.iter().zip(&q).map(|(b, c)| b - 2.0 * dot(x, &q) / qq * c).collect() };
        let f = |z: &[f64], e: f64| -> Vec<f64> {
            let y = mix(z);
            mix(&(0..n).map(|i| if i == 0 { g(y[0], e) } else { y[i] - a[i] * y[0] }).collect::<Vec<_>>())
        };
        let z = mix(&a.map(|a| a * y0));
        let along = |v: &[f64], p: f64, h: f64| f(&(0..n).map(|i| z[i] + h * v[i]).collect::<Vec<_>>(), eps * (1.0 + h * p));
        let first = |v: &[f64], p: f64| -> Vec<f64> { along(v, p, 1e-5).iter().zip(along(v, p, -1e-5)).map(|(a, b)| (a - b) / 2e-5).collect() };
        let unit = |i: usize| (0..n).map(|j| (i == j) as u8 as f64).collect::<Vec<_>>();
        // Gauss-Jordan on [J | 1]
        let columns: Vec<Vec<f64>> = (0..n).map(|j| first(&unit(j), 0.0)).collect();
        let mut t: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| columns[j][i]).chain(unit(i)).collect()).collect();
        for p in 0..n {
            let b = (p..n).max_by(|&i, &j| t[i][p].abs().total_cmp(&t[j][p].abs())).unwrap();
            t.swap(p, b);
            let row: Vec<f64> = t[p].iter().map(|v| v / t[p][p]).collect();
            t.iter_mut().for_each(|r| {
                let m = r[p];
                r.iter_mut().zip(&row).for_each(|(a, b)| *a -= m * b)
            });
            t[p] = row;
        }
        let solve = |b: &[f64], tr: bool| -> Vec<f64> { (0..n).map(|i| (0..n).map(|j| if tr { t[j][n + i] } else { t[i][n + j] } * b[j]).sum()).collect() };
        let (_, [_, u], _) = smallest(n, 3, |x, tr| x.iter().map(|x| solve(x, tr)).collect());
        let second = |v: &[f64], p: f64| -> Result<Vec<f64>, String> {
            let (a, b, c) = (along(v, p, 1e-4), along(v, p, 0.0), along(v, p, -1e-4));
            Ok((0..n).map(|i| (a[i] - 2.0 * b[i] + c[i]) / 1e-8).collect())
        };
        turn(eps, &u[0], &first(&vec![0.0; n], 1.0), |_| (), |v| Ok(first(v, 0.0)), |b| solve(b, false), second).unwrap()
    }

    /// F(x, y, e) = (x + y^2 - e, x - y / 2): with y fixed in place of e, the step solves the system with the column of e
    #[test]
    fn the_exchanged_column_solves_for_the_other_unknown() {
        let (x, y, e) = (0.3, 0.7, 0.2);
        let (r, det) = ([x + y * y - e, x - 0.5 * y], -0.5 - 2.0 * y);
        // J = [[1, 2 y], [1, -1/2]], F_e = (-1, 0)
        let solve = |b: [f64; 2]| [(-0.5 * b[0] - 2.0 * y * b[1]) / det, (b[1] - b[0]) / det];
        let mut s = solve(r.map(|r| -r)).map(DD::from_f64);
        exchanged(&mut s, &solve([-1.0, 0.0]));
        let (x, e) = (x + s[0].hi, e + s[1].hi);
        assert!((x + y * y - e).abs() < 1e-15 && (x - 0.5 * y).abs() < 1e-15, "{x} {e}");
        // at y = -1/4 the branch turns in e and J is singular; next to it the step is still that of the exchanged system
        let y: f64 = -0.25 + 1e-9;
        let det = -0.5 - 2.0 * y;
        let solve = |b: [f64; 2]| [(-0.5 * b[0] - 2.0 * y * b[1]) / det, (b[1] - b[0]) / det];
        let r = [0.1 + y * y - 0.2, 0.1 - 0.5 * y];
        let mut s = solve(r.map(|r| -r)).map(DD::from_f64);
        exchanged(&mut s, &solve([-1.0, 0.0]));
        assert!((0.1 + s[0].hi - 0.5 * y).abs() < 1e-6 && (0.2 + s[1].hi - y * y - 0.5 * y).abs() < 1e-6);
    }

    /// det [[0, 2, 1], [3, 1, 0], [6, 0, e - 1]] = -6 e
    #[test]
    fn the_determinant_changes_sign_where_it_is_zero() {
        for e in [-0.1, 0.1] {
            // the rows as multidouble's LU reads them: column by column, with the leading dimension 8
            let mut a = vec![0.0; 24];
            for (i, r) in [[0.0, 2.0, 1.0], [3.0, 1.0, 0.0], [6.0, 0.0, -1.0 + e]].iter().enumerate() {
                r.iter().enumerate().for_each(|(j, v)| a[8 * j + i] = *v);
            }
            let lu = multidouble::linalg::DDLu::factor_f64(3, 8, a, false).unwrap();
            let (sign, ln) = sign_and_ln((0..3).map(|k| lu.hi[9 * k]), &lu.perm);
            assert!((sign as f64 * ln.exp() + 6.0 * e).abs() < 1e-14, "{sign} {ln}");
        }
    }

    #[test]
    fn a_turn_stays_and_a_blow_up_slides() {
        for eps in [2.41, 2.68, 3.12, 4.17, 5.72] {
            let fold = planted(|y, e| e - 2.4 - 0.3 * y * y, ((eps - 2.4) / 0.3f64).sqrt(), eps);
            assert!((fold.tangent - 2.4).abs() < 1e-3, "{eps} {fold:?}");
            assert!(eps > 2.5 || (fold.fold - 2.4).abs() < 0.02 * (eps - 2.4), "{eps} {fold:?}");
            let x: f64 = eps - 1.9;
            let grow = planted(|y, e| e - 1.9 - (3.0 / y).powf(1.0 / 0.34), 3.0 * x.powf(-0.34), eps);
            assert!((grow.tangent - (eps - x / 2.68)).abs() < 1e-3, "{eps} {grow:?}");
            assert!((grow.tangent - 1.9).abs() > 0.6 * x, "{eps} {grow:?}");
        }
    }

    #[test]
    fn derivatives_in_t() {
        let t = |j: usize| std::f64::consts::TAU * j as f64 / 32.0;
        for (odd, q) in [(false, 5.0), (true, 4.5)] {
            let f: Vec<f64> = (0..32).map(|j| (q * t(j) + 0.3).sin()).collect();
            let d = t_derivative(&f, odd);
            assert!((0..32).all(|j| (d[j] - q * (q * t(j) + 0.3).cos()).abs() < 1e-12), "{odd}");
            assert!((t_derivative(&f, !odd)[0] - d[0]).abs() > 1e-3);
        }
    }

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
        let q = |constraint, top| Quality { constraint, top, centre: 0.0, cone: 0.0, at: 0.1 };
        // the largest of the good points' ratios, a coefficient off by 1e-3, a false root, and rounding
        assert!(!q(3.7e-6, 1.8e-8).doubtful(1e-3));
        assert!(q(9.5e-4, 4.5e-8).doubtful(1e-3));
        assert!(q(2.34e-1, 7.53e-7).doubtful(1e-3));
        assert!(!q(2.6e-27, 1e-31).doubtful(1e-3));
        assert!(q(f64::NAN, 1e-8).doubtful(1e-3));
        assert!(q(2e-3, 1e-5).doubtful(1e-3));
    }
}
