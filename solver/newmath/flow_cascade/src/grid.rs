//! The unknowns of one light ray: H at Chebyshev points of X = r/R inside ln X = -x1, and the Taylor coefficients of H in
//! ln X on the past light cone X = 1.
use multidouble::dd::{DdAcc, DD};
use multidouble::dense::{inv, DdMat};
use std::collections::HashMap;
use std::sync::Arc;

pub const PI: DD = DD { hi: std::f64::consts::PI, lo: 1.2246467991473532e-16 };
pub static MUTATE: std::sync::OnceLock<String> = std::sync::OnceLock::new();
pub fn mutate(name: &str) -> bool {
    MUTATE.get().is_some_and(|m| m == name)
}
/// the frame's drift e: the cone shrinks as dR/du = -g1 (1 + e)/2, and is the characteristic of the true tip at e = 0
pub static DRIFT: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub fn drift() -> f64 {
    f64::from_bits(DRIFT.load(std::sync::atomic::Ordering::Relaxed))
}
pub fn set_drift(e: f64) {
    DRIFT.store(e.to_bits(), std::sync::atomic::Ordering::Relaxed);
}
pub fn f(x: f64) -> DD {
    DD::from_f64(x)
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Spec {
    /// points of the innermost domain, of the jn domains of width wn next to the cone, of the others (width wf)
    pub n0: usize,
    pub nn: usize,
    pub nf: usize,
    pub jn: usize,
    pub wn: f64,
    pub wf: f64,
    /// the series holds for |ln X| <= x1, in powers of ln X / xs up to k
    pub x1: f64,
    pub xs: f64,
    pub k: usize,
}

impl Spec {
    pub fn width(&self, i: usize) -> f64 {
        if i < self.jn { self.wn } else { self.wf }
    }
    pub fn points(&self, i: usize) -> usize {
        if i < self.jn { self.nn } else { self.nf }
    }
    /// ln X at the inner edge of the i-th domain, counted from the cone. In double-double: domains that meet at a point
    /// rounded to f64 give a kink of 1e-17, and the flow multiplies kinks near the cone by 1e10 to 1e13.
    pub fn edge(&self, i: usize) -> DD {
        let e = (0..i).fold(-f(self.x1), |s, q| s - f(self.width(q)));
        if mutate("edge") { f(e.hi) } else { e }
    }
}

pub fn nodes(n: usize) -> Vec<DD> {
    (0..n).map(|k| -(PI * f(k as f64) / f((n - 1) as f64)).cos()).collect()
}
pub fn bary(n: usize) -> Vec<f64> {
    (0..n).map(|k| (if k % 2 == 0 { 1.0 } else { -1.0 }) * (if k == 0 || k == n - 1 { 0.5 } else { 1.0 })).collect()
}
fn dmat(x: &[DD]) -> Vec<DD> {
    let (n, w) = (x.len(), bary(x.len()));
    let mut d = vec![DD::ZERO; n * n];
    for i in 0..n {
        let mut s = DD::ZERO;
        for j in 0..n {
            if i != j {
                let v = f(w[j] / w[i]) / (x[i] - x[j]);
                d[i * n + j] = v;
                s = s + v;
            }
        }
        d[i * n + i] = -s;
    }
    d
}
fn inverse(n: usize, a: &[DD]) -> Vec<DD> {
    let r = inv(&DdMat::from_fn(n, n, |i, j| a[i * n + j]), 4).expect("inverse");
    (0..n * n).map(|q| r.x.at(q / n, q % n)).collect()
}

/// matrices of one domain in ln X of a given width: d/dlnX, the integral from its inner edge, and the solutions of
/// y + c dy/dlnX = h whose first column multiplies y at the inner edge
pub struct Log {
    pub n: usize,
    pub d: Vec<DD>,
    pub int: Vec<DD>,
    pub p: Vec<DD>,
    pub p2: Vec<DD>,
}
impl Log {
    fn new(n: usize, width: f64, dim: DD) -> Log {
        let x = nodes(n);
        let d: Vec<DD> = dmat(&x).iter().map(|v| *v * f(2.0) / f(width)).collect();
        let first = |c: Option<DD>| {
            let mut b = d.clone();
            for i in 0..n {
                for j in 0..n {
                    let e = if i == j { DD::ONE } else { DD::ZERO };
                    b[i * n + j] = if i == 0 { e } else { c.map_or(d[i * n + j], |c| e + c * d[i * n + j]) };
                }
            }
            inverse(n, &b)
        };
        let mut int = first(None);
        for i in 0..n {
            int[i * n] = DD::ZERO;
        }
        let (p, p2) = (first(Some(f(2.0) / dim)), first(Some(DD::ONE / (dim - DD::ONE))));
        Log { n, d, int, p, p2 }
    }
}
pub struct Core {
    pub n: usize,
    pub d: Vec<DD>,
    pub int: Vec<DD>,
    /// d/dX of phi from H, and phi at the outer edge
    pub lp: Vec<DD>,
    pub pend: Vec<DD>,
    pub p2: Vec<DD>,
}
pub struct Dom {
    pub lo: usize,
    pub log: Arc<Log>,
}
pub struct Grid {
    pub sp: Spec,
    pub dim: DD,
    pub j: usize,
    /// points of X, the last at ln X = -x1 (its H comes from the series), and the number of unknowns
    pub m: usize,
    pub mm: usize,
    pub x: Vec<DD>,
    pub xi: Vec<DD>,
    pub core: Core,
    pub doms: Vec<Dom>,
    /// powers of -x1/xs, and the coefficients of exp(-ln X)
    pub v: Vec<DD>,
    pub em: Vec<DD>,
    pub ephi: Ser,
    pub eg: Ser,
}
/// y + c dy/dlnX = h as series, with y given at ln X = -x1
pub struct Ser {
    pub r: Vec<DD>,
    pub e: Vec<DD>,
    pub iz: DD,
}
impl Ser {
    fn new(xs: f64, c: DD, k: usize, v: &[DD]) -> Ser {
        let r: Vec<DD> = (0..k).map(|j| f(xs) / (c * f((j + 1) as f64))).collect();
        let mut e = vec![DD::ONE; k + 1];
        for j in 0..k {
            e[j + 1] = -e[j] * r[j];
        }
        let z = dot(v, &e);
        Ser { r, e, iz: DD::ONE / z }
    }
    pub fn solve(&self, h: &[DD], end: DD, v: &[DD]) -> Vec<DD> {
        let k = self.r.len();
        let mut y = vec![DD::ZERO; k + 1];
        for j in 0..k {
            y[j + 1] = (h[j] - y[j]) * self.r[j];
        }
        let y0 = (end - dot(v, &y)) * self.iz;
        for j in 0..=k {
            y[j] = y[j] + y0 * self.e[j];
        }
        y
    }
}
pub fn dot(a: &[DD], b: &[DD]) -> DD {
    let mut s = DdAcc::zero();
    for (x, y) in a.iter().zip(b) {
        s = s.add_prod(*x, *y);
    }
    s.finish()
}
#[derive(Default)]
pub struct Cache {
    logs: HashMap<(usize, u64), Arc<Log>>,
    grids: HashMap<usize, Arc<Grid>>,
}
impl Cache {
    pub fn get(&mut self, sp: &Spec, dim: DD, j: usize) -> Arc<Grid> {
        if let Some(g) = self.grids.get(&j) {
            return g.clone();
        }
        let g = Arc::new(Grid::new(*sp, dim, j, &mut self.logs));
        self.grids.insert(j, g.clone());
        g
    }
}
impl Grid {
    fn new(sp: Spec, dim: DD, j: usize, logs: &mut HashMap<(usize, u64), Arc<Log>>) -> Grid {
        let x1 = sp.edge(j).exp();
        let n = sp.n0;
        let t = nodes(n);
        let mut x: Vec<DD> = t.iter().map(|t| x1 * (*t + DD::ONE) / f(2.0)).collect();
        x[0] = DD::ZERO;
        let d: Vec<DD> = dmat(&t).iter().map(|v| *v * f(2.0) / x1).collect();
        let plus = |c: DD| {
            let b: Vec<DD> = (0..n * n).map(|q| (if q / n == q % n { DD::ONE } else { DD::ZERO }) + c * x[q / n] * d[q]).collect();
            inverse(n, &b)
        };
        let (p, p2) = (plus(f(2.0) / dim), plus(DD::ONE / (dim - DD::ONE)));
        let lp = (0..n * n).map(|q| (0..n).fold(DdAcc::zero(), |s, k| s.add_prod(d[(q / n) * n + k], p[k * n + q % n])).finish()).collect();
        let mut b = d.clone();
        for q in 0..n {
            b[q] = if q == 0 { DD::ONE } else { DD::ZERO };
        }
        let mut int = inverse(n, &b);
        for i in 0..n {
            int[i * n] = DD::ZERO;
        }
        let core = Core { n, d, int, lp, pend: p[n * (n - 1)..].to_vec(), p2 };
        let mut doms = Vec::new();
        for i in (0..j).rev() {
            let (w, q) = (sp.width(i), sp.points(i));
            let log = logs.entry((q, w.to_bits())).or_insert_with(|| Arc::new(Log::new(q, w, dim))).clone();
            doms.push(Dom { lo: x.len() - 1, log });
            let a = sp.edge(i + 1);
            for t in &nodes(q)[1..] {
                x.push((a + f(w) * (*t + DD::ONE) / f(2.0)).exp());
            }
        }
        let (m, k) = (x.len(), sp.k);
        let mut v = vec![DD::ONE; k + 1];
        let mut em = vec![DD::ONE; k + 1];
        for q in 1..=k {
            v[q] = v[q - 1] * (-f(sp.x1) / f(sp.xs));
            em[q] = em[q - 1] * (-f(sp.xs)) / f(q as f64);
        }
        let xi = x.iter().map(|x| if x.hi > 0.0 { DD::ONE / *x } else { DD::ZERO }).collect();
        let (ephi, eg) = (Ser::new(sp.xs, f(2.0) / dim, k, &v), Ser::new(sp.xs, DD::ONE / (dim - DD::ONE), k, &v));
        Grid { sp, dim, j, m, mm: m - 1 + k + 1, x, xi, core, doms, v, em, ephi, eg }
    }
    /// H at the point X (or, past ln X = -x1, from the series)
    pub fn eval(&self, u: &[DD], x: DD) -> DD {
        let (m, l) = (self.m, if x.hi > 0.0 { x.ln() } else { f(-1e9) });
        if l.hi > -self.sp.x1 {
            let z = l / f(self.sp.xs);
            return u[m - 1..].iter().rev().fold(DD::ZERO, |s, c| s * z + *c);
        }
        let h = |i: usize| if i == m - 1 { dot(&u[m - 1..], &self.v) } else { u[i] };
        self.row(x, l).into_iter().fold(DdAcc::zero(), |s, (i, w)| s.add_prod(w, h(i))).finish()
    }
    /// interpolation weights (point, weight) for a point with ln X = l <= -x1
    pub fn row(&self, x: DD, l: DD) -> Vec<(usize, DD)> {
        let sp = &self.sp;
        let mut i = 0;
        while i < self.j && l.hi <= sp.edge(i + 1).hi - 1e-13 {
            i += 1;
        }
        let (lo, n, z) = if i == self.j {
            (0, self.core.n, x * f(2.0) / self.x[self.core.n - 1] - DD::ONE)
        } else {
            let d = &self.doms[self.j - 1 - i];
            (d.lo, d.log.n, (l - sp.edge(i + 1)) / f(sp.width(i)) * f(2.0) - DD::ONE)
        };
        let (t, w) = (nodes(n), bary(n));
        for q in 0..n {
            if (z - t[q]).hi.abs() < 1e-26 {
                return vec![(lo + q, DD::ONE)];
            }
        }
        let c: Vec<DD> = (0..n).map(|q| f(w[q]) / (z - t[q])).collect();
        let s = DD::ONE / c.iter().fold(DD::ZERO, |a, b| a + *b);
        (0..n).map(|q| (lo + q, c[q] * s)).collect()
    }
    /// the rows of the map of this grid's unknowns to those of g (same spec): one list per point, the series is kept
    pub fn to(&self, g: &Grid) -> Vec<Vec<(usize, DD)>> {
        (0..g.m - 1).map(|i| self.row(g.x[i], if i == 0 { f(-1e9) } else { g.x[i].ln() })).collect()
    }
    /// unknowns on this grid of a function given on another one, of any spec
    pub fn take(&self, g: &Grid, u: &[DD]) -> Vec<DD> {
        let mut o: Vec<DD> = self.x[..self.m - 1].iter().map(|x| g.eval(u, *x)).collect();
        let r = f(self.sp.xs) / f(g.sp.xs);
        let mut s = DD::ONE;
        for k in 0..=self.sp.k {
            o.push(if k <= g.sp.k { u[g.m - 1 + k] * s } else { DD::ZERO });
            s = s * r;
        }
        o
    }
}
