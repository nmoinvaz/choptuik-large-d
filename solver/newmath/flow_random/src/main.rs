//! flow_random: Newton's method from random starts for a solution whose function H on the light ray returns as -H (or as
//! +H) after a time h of the flow. The equations and grids are those of ../flow_period, here in float64, so that one start
//! costs seconds. The files are those of flow_period, so its double-double solver reads what this one finds.
//!
//!   flow_random solve START OUT [key=value ...]    damped Newton; the last line is RESULT and the reason it stopped
//!   flow_random sample STATE OUT [key=value ...]   H on a common grid at n clock times of the half period
//!   flow_random res STATE [sign=plus]              the residual of a state as it stands, and one Newton correction
//!   flow_random check STATE [mutate=tangent]       float64 against flow_period's double-double; exits 1 when they differ
//!
//! Keys of solve: sign (minus: H(h) = -H(0), plus: H(h) = +H(0) + mu with H(center, 0) = 0), it, tmax (seconds), rtol,
//! res (dd, or f64 to keep the residual in float64), hmax (the largest h), deflate (1: deflate the zero solution), lm (steps of
//! Levenberg-Marquardt before Newton, 0 for none), lmtol (the residual that hands over), lam (the first damping),
//! lmmax (the largest step), lmd (eta of the deflation M = 1 + eta/|u|^2 in Levenberg-Marquardt, 0 for none),
//! lmn0, lmnn, lmnf, lmk (the grid of Levenberg-Marquardt where it differs), lmdd (the residual below which Levenberg-Marquardt computes it in double-double),
//! fine, freeze, max (largest change per step), lmin (smallest damping), tol, d, h, pieces, and the grid's
//! n0 nn nf jn wn wf x1 xs k.
mod flow;
#[path = "../../flow_period/src/flow.rs"]
#[allow(dead_code)]
mod flowdd;
#[path = "../../flow_period/src/grid.rs"]
#[allow(dead_code)]
mod grid;
#[path = "../../flow_period/src/tableau.rs"]
mod tableau;
mod lm;

use flow::{stage, tangent, Grid, Row, Stage};
use grid::{Cache, Spec};
use multidouble::dd::DD;
use multidouble::dot::{dd_matmul, dd_matvec};
use multidouble::linalg::DDLu;
use multidouble::native::V8;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::sync::Arc;
use std::time::Instant;

const LANES: usize = 6; // lanes of 8 tangents carried together

struct Tab {
    a: [[f64; 12]; 12],
    b: [f64; 12],
    e3: [f64; 13],
    e5: [f64; 13],
}
fn tab() -> &'static Tab {
    static T: std::sync::OnceLock<Tab> = std::sync::OnceLock::new();
    T.get_or_init(|| Tab {
        a: tableau::A.map(|r| r.map(|v| v.hi)),
        b: tableau::B.map(|v| v.hi),
        e3: tableau::E3,
        e5: tableau::E5,
    })
}

fn add(u: &[f64], ks: &[Vec<f64>], c: &[f64], dt: f64) -> Vec<f64> {
    let mut o = u.to_vec();
    for (k, c) in ks.iter().zip(c) {
        let c = c * dt;
        if c != 0.0 {
            for (o, k) in o.iter_mut().zip(k) {
                *o = c.mul_add(*k, *o);
            }
        }
    }
    o
}
fn big(u: &[f64]) -> f64 {
    u.iter().fold(0.0, |a, v| if v.is_finite() { a.max(v.abs()) } else { f64::INFINITY })
}
/// one step: the new value and the derivatives at the stages, and the stages if asked for
fn step(g: &Grid, u: &[f64], first: Option<Vec<f64>>, dt: f64, keep: bool) -> (Vec<f64>, Vec<Vec<f64>>, Vec<Stage>) {
    let t = tab();
    let mut ks: Vec<Vec<f64>> = Vec::with_capacity(13);
    let mut st = Vec::new();
    for i in 0..12 {
        if i == 0 && !keep && first.is_some() {
            ks.push(first.clone().unwrap());
            continue;
        }
        let y = if i == 0 { u.to_vec() } else { add(u, &ks, &t.a[i][..i], dt) };
        let mut s = stage(g, &y);
        if keep {
            ks.push(s.out.clone());
            st.push(s);
        } else {
            ks.push(std::mem::take(&mut s.out));
        }
    }
    (add(u, &ks, &t.b, dt), ks, st)
}
/// eight fixed vectors, the start of the power iteration
fn seeds(n: usize) -> Vec<Row<1>> {
    (0..n).map(|i| [V8::load(&std::array::from_fn::<f64, 8, _>(|l| (((i * 31 + l * 17) * 7919 + 13) % 101) as f64 / 101.0 - 0.5))]).collect()
}
/// the spectral radius of the linearization at a stage, by power iteration from z, which keeps its direction
fn radius(g: &Grid, st: &Stage, z: &mut Vec<Row<1>>, it: usize) -> f64 {
    let s0 = seeds(g.mm);
    let tiny = V8::splat(1e-8);
    z.iter_mut().zip(&s0).for_each(|(z, s)| z[0] = s[0].fma(tiny, z[0]));
    let norm = |v: &[Row<1>]| {
        let mut s = V8::zero();
        for v in v {
            s = v[0].fma(v[0], s);
        }
        let mut a = [0.0; 8];
        s.store(&mut a);
        a.map(f64::sqrt)
    };
    let mut r = 0.0f64;
    for q in 0..it {
        let mut o = vec![[V8::zero()]; g.mm];
        tangent(g, st, z, &mut o);
        let (a, b) = (norm(z), norm(&o));
        if q >= it / 2 {
            r = (0..8).map(|l| b[l] / a[l]).fold(r, f64::max);
        }
        let c = b.map(|v| if v > 1e-200 { 1.0 / v } else { 0.0 });
        let cv = V8::load(&c);
        *z = o.iter().map(|v| [v[0].mul(cv)]).collect();
        if c.contains(&0.0) {
            z.iter_mut().zip(&s0).for_each(|(z, s)| z[0] = z[0].add(s[0]));
        }
    }
    r
}
const CFL: f64 = 5.0;
/// adaptive steps over a time t: the end and the steps as fractions of t
fn evolve(g: &Grid, u: &[f64], t: f64, rtol: f64) -> Option<(Vec<f64>, Vec<f64>)> {
    let tb = tab();
    let atol = rtol / 100.0;
    let (mut y, mut s, mut dt, mut st) = (u.to_vec(), 0.0, t.min(0.01), Vec::new());
    let first = stage(g, &y);
    let mut z = seeds(g.mm);
    let mut cap = CFL / radius(g, &first, &mut z, 30);
    let mut k0 = first.out;
    for _ in 0..3000 {
        if s >= t * (1.0 - 1e-13) {
            return Some((y, st.iter().map(|v| v / t).collect()));
        }
        dt = dt.min(cap);
        if s + dt > t * (1.0 - 1e-13) {
            dt = t - s;
        } else if s + 2.0 * dt > t {
            dt = (t - s) / 2.0;
        }
        let (yn, mut ks, _) = step(g, &y, Some(k0.clone()), dt, false);
        if !(big(&yn) <= 100.0) {
            dt *= 0.2;
            if dt < 1e-6 {
                return None;
            }
            continue;
        }
        let end = stage(g, &yn);
        let mut zn = z.clone();
        let next = CFL / radius(g, &end, &mut zn, 4);
        if !(next > 1e-6) {
            return None;
        }
        if dt > 1.2 * next {
            cap = next;
            z = zn;
            continue;
        }
        ks.push(end.out);
        let (mut a, mut b) = (0.0, 0.0);
        for i in 0..y.len() {
            let sc = atol + rtol * y[i].abs().max(yn[i].abs());
            let e = |c: &[f64; 13]| (0..13).map(|q| c[q] * ks[q][i]).sum::<f64>() / sc;
            a += e(&tb.e5).powi(2);
            b += e(&tb.e3).powi(2);
        }
        let er = if a + b > 0.0 { dt * a / ((a + 0.01 * b) * y.len() as f64).sqrt() } else { 0.0 };
        if !er.is_finite() {
            dt *= 0.2;
            if dt < 1e-9 {
                return None;
            }
            continue;
        }
        if er < 1.0 {
            s += dt;
            st.push(dt);
            (y, z, cap) = (yn, zn, next);
            k0 = ks.pop().unwrap();
            dt *= if er > 0.0 { (0.9 * er.powf(-0.125)).min(4.0) } else { 4.0 };
        } else {
            dt *= (0.9 * er.powf(-0.125)).max(0.2);
        }
        if dt < 1e-9 {
            return None;
        }
    }
    None
}
/// the steps for a time t, whose sum is t
fn cut(t: f64, fr: &[f64]) -> Vec<f64> {
    let mut o: Vec<f64> = fr.iter().map(|q| t * q).collect();
    let n = o.len() - 1;
    o[n] = t - o[..n].iter().sum::<f64>();
    o
}
fn fixed(g: &Grid, u: &[f64], t: f64, fr: &[f64]) -> Option<Vec<f64>> {
    let mut y = u.to_vec();
    for dt in cut(t, fr) {
        y = step(g, &y, None, dt, false).0;
        if !(big(&y) <= 100.0) {
            return None;
        }
    }
    Some(y)
}
/// the matrix of the linearized flow over the steps, row-major mm x mm
fn jacobian(g: &Grid, u: &[f64], t: f64, fr: &[f64]) -> Vec<f64> {
    const W: usize = LANES;
    let tb = tab();
    let mm = g.mm;
    let chunks: Vec<usize> = (0..mm).step_by(8 * W).collect();
    let mut z: Vec<Vec<Row<W>>> = chunks
        .iter()
        .map(|c| {
            (0..mm)
                .map(|i| {
                    std::array::from_fn(|l| {
                        let mut a = [0.0; 8];
                        if i >= c + 8 * l && i < c + 8 * l + 8 {
                            a[i - c - 8 * l] = 1.0;
                        }
                        V8::load(&a)
                    })
                })
                .collect()
        })
        .collect();
    let comb = |z: &[Row<W>], ks: &[Vec<Row<W>>], c: &[f64], dt: f64| -> Vec<Row<W>> {
        let mut o = z.to_vec();
        for (k, c) in ks.iter().zip(c) {
            if *c != 0.0 {
                let c = V8::splat(c * dt);
                for (o, k) in o.iter_mut().zip(k) {
                    for l in 0..W {
                        o[l] = c.fma(k[l], o[l]);
                    }
                }
            }
        }
        o
    };
    let mut y = u.to_vec();
    for dt in cut(t, fr) {
        let (yn, _, st) = step(g, &y, None, dt, true);
        for z in z.iter_mut() {
            let mut ks: Vec<Vec<Row<W>>> = Vec::with_capacity(12);
            for i in 0..12 {
                let y = comb(z, &ks, &tb.a[i][..i], dt);
                let mut o = vec![[V8::zero(); W]; mm];
                tangent(g, &st[i], &y, &mut o);
                ks.push(o);
            }
            *z = comb(z, &ks, &tb.b, dt);
        }
        y = yn;
    }
    let mut hi = vec![0.0; mm * mm];
    for (c, z) in chunks.iter().zip(&z) {
        for i in 0..mm {
            for l in 0..W {
                let mut a = [0.0; 8];
                z[i][l].store(&mut a);
                for q in 0..8 {
                    let j = c + 8 * l + q;
                    if j < mm {
                        hi[i * mm + j] = a[q];
                    }
                }
            }
        }
    }
    hi
}

fn hi(u: &[DD]) -> Vec<f64> {
    u.iter().map(|v| v.hi).collect()
}
fn dd(u: &[f64]) -> Vec<DD> {
    u.iter().map(|v| grid::f(*v)).collect()
}
/// the double-double sum u + dt sum c k
fn add_dd(u: &[DD], ks: &[Vec<DD>], c: &[DD], dt: DD) -> Vec<DD> {
    let c: Vec<DD> = c.iter().map(|c| *c * dt).collect();
    (0..u.len())
        .map(|i| {
            let mut s = multidouble::dd::DdAcc::zero().add(u[i]);
            for (k, c) in ks.iter().zip(&c) {
                if c.hi != 0.0 {
                    s = s.add_prod(k[i], *c);
                }
            }
            s.finish()
        })
        .collect()
}
/// the fixed steps in double-double, whose sum is t
fn fixed_dd(g: &Grid, u: &[DD], t: DD, fr: &[f64]) -> Option<Vec<DD>> {
    let mut o: Vec<DD> = fr.iter().map(|q| t * grid::f(*q)).collect();
    let n = o.len() - 1;
    o[n] = o[..n].iter().fold(t, |s, v| s - *v);
    let mut y = u.to_vec();
    for dt in o {
        let mut ks: Vec<Vec<DD>> = Vec::with_capacity(12);
        for i in 0..12 {
            let z = if i == 0 { y.clone() } else { add_dd(&y, &ks, &tableau::A[i][..i], dt) };
            ks.push(flowdd::stage(&g.dd, &z).out);
        }
        y = add_dd(&y, &ks, &tableau::B, dt);
        if !y.iter().all(|v| v.hi.abs() <= 100.0) {
            return None;
        }
    }
    Some(y)
}

#[derive(Default)]
struct Grids {
    dd: Cache,
    g: HashMap<usize, Arc<Grid>>,
}
impl Grids {
    fn get(&mut self, sp: &Spec, dim: DD, j: usize) -> Arc<Grid> {
        if let Some(g) = self.g.get(&j) {
            return g.clone();
        }
        let g = Arc::new(Grid::new(self.dd.get(sp, dim, j)));
        self.g.insert(j, g.clone());
        g
    }
}
/// the unknowns on grid g of the function u given on grid old
fn take(g: &Grid, old: &Grid, u: &[DD]) -> Vec<DD> {
    g.dd.take(&old.dd, u)
}
struct Sol {
    /// the residual's arithmetic: double-double, or float64 throughout
    double: bool,
    dim: DD,
    h: DD,
    /// the constant that H gains over the time h when sign is plus
    mu: DD,
    /// +1: H(h) = -H(0), -1: H(h) = H(0) + mu
    sign: f64,
    sp: Spec,
    cache: Grids,
    g: Vec<Arc<Grid>>,
    u: Vec<Vec<DD>>,
}
type Rows = Vec<Vec<(usize, DD)>>;
fn carry_dd(r: &Rows, u: &[DD], m1: usize) -> Vec<DD> {
    let mut o: Vec<DD> = r.iter().map(|w| w.iter().fold(multidouble::dd::DdAcc::zero(), |s, (i, c)| s.add_prod(u[*i], *c)).finish()).collect();
    o.extend_from_slice(&u[m1..]);
    o
}
fn carry(r: &Rows, u: &[f64], m1: usize) -> Vec<f64> {
    let mut o: Vec<f64> = r.iter().map(|w| w.iter().fold(0.0, |s, (i, c)| c.hi.mul_add(u[*i], s))).collect();
    o.extend_from_slice(&u[m1..]);
    o
}
struct Lin {
    j: Vec<(Vec<f64>, Vec<f64>)>,
    gh: Vec<Vec<f64>>,
    lu: DDLu,
}
fn mvd(n: usize, m: usize, a: &(Vec<f64>, Vec<f64>), v: &[DD]) -> Vec<DD> {
    let (hi, lo): (Vec<f64>, Vec<f64>) = v.iter().map(|x| (x.hi, x.lo)).unzip();
    let r = dd_matvec(n, m, (&a.0, &a.1), (&hi, &lo), false);
    r.0.iter().zip(&r.1).map(|(a, b)| DD { hi: *a, lo: *b }).collect()
}
impl Sol {
    fn s(&self) -> usize {
        self.g.len()
    }
    fn maps(&self) -> Vec<Rows> {
        (0..self.s())
            .map(|j| self.g[j].dd.to(&self.g[(j + 1) % self.s()].dd))
            .collect()
    }
    /// the constant function on grid k
    fn one(&self, k: usize) -> Vec<f64> {
        let g = &self.g[k];
        (0..g.mm).map(|i| if i < g.m - 1 || i == g.m - 1 { 1.0 } else { 0.0 }).collect()
    }
    fn residual(&self, maps: &[Rows], e: &[Vec<DD>]) -> Vec<Vec<DD>> {
        let s = self.s();
        (0..s)
            .map(|j| {
                let k = (j + 1) % s;
                let v = carry_dd(&maps[j], &e[j], self.g[j].m - 1);
                if k > 0 {
                    v.iter().zip(&self.u[k]).map(|(a, b)| *a - *b).collect()
                } else {
                    let one = self.one(0);
                    let mut o: Vec<DD> = v.iter().zip(&self.u[0]).zip(&one).map(|((a, b), c)| *a + grid::f(self.sign) * *b - self.mu * grid::f(*c)).collect();
                    if self.sign < 0.0 {
                        o.push(self.u[0][0]); // the gauge H(center, 0) = 0
                    }
                    o
                }
            })
            .collect()
    }
    fn ends(&self, fr: &mut Vec<Vec<f64>>, frozen: bool, rtol: f64) -> Option<Vec<Vec<DD>>> {
        let t = self.h / grid::f(self.s() as f64);
        if !frozen {
            let mut v = Vec::new();
            for j in 0..self.s() {
                v.push(evolve(&self.g[j], &hi(&self.u[j]), t.hi, rtol)?.1);
            }
            *fr = v;
        }
        (0..self.s())
            .map(|j| if self.double { fixed_dd(&self.g[j], &self.u[j], t, &fr[j]) } else { fixed(&self.g[j], &hi(&self.u[j]), t.hi, &fr[j]).map(|v| dd(&v)) })
            .collect()
    }
    fn phase(&self) -> Vec<f64> {
        let g = &self.g[0];
        let l: Vec<f64> = g.x.iter().map(|x| (x + 0.02).ln()).collect();
        let r = stage(g, &hi(&self.u[0])).out;
        (0..g.mm).map(|i| if i >= g.m - 1 { 0.0 } else { r[i] * (l[i + 1] - l[i.saturating_sub(1)]) }).collect()
    }
    /// per piece the derivative of carry(E_j) in u_j and in h, in float64
    fn blocks(&self, maps: &[Rows], e: &[Vec<DD>], fr: &[Vec<f64>]) -> (Vec<lm::Mat>, Vec<Vec<f64>>) {
        let s = self.s();
        let t = self.h.hi / s as f64;
        let (mut js, mut ghs) = (Vec::new(), Vec::new());
        for j in 0..s {
            let (g, k) = (&self.g[j], (j + 1) % s);
            let a = jacobian(g, &hi(&self.u[j]), t, &fr[j]);
            let (mm, m2) = (g.mm, self.g[k].mm);
            let mut jm = lm::Mat::zero(m2, mm);
            for c in 0..mm {
                let v: Vec<f64> = (0..mm).map(|i| a[i * mm + c]).collect();
                jm.col_mut(c).copy_from_slice(&carry(&maps[j], &v, g.m - 1));
            }
            js.push(jm);
            let d: Vec<f64> = stage(g, &hi(&e[j])).out.iter().map(|v| v / s as f64).collect();
            ghs.push(carry(&maps[j], &d, g.m - 1));
        }
        (js, ghs)
    }
    /// the normal equations of the linearized system, with the phase condition as one more row
    fn normal(&self, j: &[lm::Mat], gh: &[Vec<f64>], r: &[Vec<DD>]) -> lm::System {
        let s = self.s();
        let m0 = self.g[0].mm;
        let plus = self.sign < 0.0;
        let nb = m0 + if plus { 2 } else { 1 };
        let r: Vec<Vec<f64>> = r.iter().map(|v| hi(v)).collect();
        let last = &r[s - 1][..m0];
        let one = self.one(0);
        let (mut diag, mut low, mut cpl, mut g) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for a in 1..s {
            let mm = self.g[a].mm;
            let mut d = j[a].tm(&j[a]);
            (0..mm).for_each(|i| *d.at(i, i) += 1.0);
            diag.push(d);
            if a + 1 < s {
                let mut l = j[a].clone();
                l.a.iter_mut().for_each(|v| *v = -*v);
                low.push(l);
            }
            let mut c = lm::Mat::zero(mm, nb);
            if a == 1 {
                for k in 0..m0 {
                    c.col_mut(k).iter_mut().zip(j[0].col(k)).for_each(|(c, v)| *c -= v);
                }
            }
            if a == s - 1 {
                for i in 0..mm {
                    for k in 0..m0 {
                        *c.at(i, k) += self.sign * j[a].col(i)[k];
                    }
                }
            }
            let h: Vec<f64> = j[a].tv(&gh[a]).iter().zip(&gh[a - 1]).map(|(a, b)| a - b).collect();
            c.col_mut(m0).copy_from_slice(&h);
            if plus && a == s - 1 {
                let v: Vec<f64> = j[a].tv(&one).iter().map(|v| -v).collect();
                c.col_mut(m0 + 1).copy_from_slice(&v);
            }
            cpl.push(c);
            g.push(j[a].tv(&r[a][..j[a].rows]).iter().zip(&r[a - 1]).map(|(a, b)| a - b).collect());
        }
        let mut b = lm::Mat::zero(nb, nb);
        let jj = j[0].tm(&j[0]);
        let c = self.phase();
        let mut gb = vec![0.0; nb];
        let jr = j[0].tv(&r[0]);
        let jh = j[0].tv(&gh[0]);
        for a in 0..m0 {
            for k in 0..m0 {
                *b.at(a, k) = jj.col(k)[a] + c[a] * c[k];
            }
            *b.at(a, a) += 1.0;
            let v = jh[a] + self.sign * gh[s - 1][a];
            *b.at(a, m0) = v;
            *b.at(m0, a) = v;
            gb[a] = jr[a] + self.sign * last[a];
        }
        *b.at(m0, m0) = gh.iter().map(|v| lm::dot(v, v)).sum();
        gb[m0] = (0..s).map(|a| lm::dot(&gh[a], &r[a])).sum();
        if plus {
            *b.at(0, 0) += 1.0;
            gb[0] += r[s - 1][m0];
            for a in 0..m0 {
                let v = -self.sign * one[a];
                *b.at(a, m0 + 1) = v;
                *b.at(m0 + 1, a) = v;
            }
            let v = -lm::dot(&gh[s - 1], &one);
            *b.at(m0, m0 + 1) = v;
            *b.at(m0 + 1, m0) = v;
            *b.at(m0 + 1, m0 + 1) = lm::dot(&one, &one);
            gb[m0 + 1] = -lm::dot(&one, last);
        }
        lm::System { diag, low, cpl, border: b, g: (g, gb) }
    }
    fn linear(&self, maps: &[Rows], e: &[Vec<DD>], fr: &[Vec<f64>]) -> Option<Lin> {
        let s = self.s();
        let (jc, ghs) = self.blocks(maps, e, fr);
        let js: Vec<(Vec<f64>, Vec<f64>)> = jc
            .iter()
            .map(|j| {
                let jm: Vec<f64> = (0..j.rows).flat_map(|i| (0..j.cols).map(move |c| j.a[c * j.rows + i])).collect();
                let n = jm.len();
                (jm, vec![0.0; n])
            })
            .collect();
        let m0 = self.g[0].mm;
        let mut p: Option<(Vec<f64>, Vec<f64>)> = None;
        let mut q = vec![DD::ZERO; m0];
        for k in 0..s {
            let (mm, m2) = (self.g[k].mm, self.g[(k + 1) % s].mm);
            p = Some(match p {
                None => js[0].clone(),
                Some(p) => dd_matmul(m2, mm, m0, (&js[k].0, &js[k].1), (&p.0, &p.1), false),
            });
            q = if k == 0 {
                ghs[0].iter().map(|v| grid::f(*v)).collect()
            } else {
                mvd(m2, mm, &js[k], &q).iter().zip(&ghs[k]).map(|(a, b)| *a + grid::f(*b)).collect()
            };
        }
        let p = p.unwrap();
        let extra = if self.sign < 0.0 { 2 } else { 1 };
        let (n, c, one) = (m0 + extra, self.phase(), self.one(0));
        let ld = n.next_multiple_of(8);
        let (mut hi, mut lo) = (vec![0.0; ld * n], vec![0.0; ld * n]);
        for a in 0..n {
            for b in 0..n {
                let v = if a < m0 && b < m0 {
                    DD { hi: p.0[a * m0 + b], lo: p.1[a * m0 + b] } + if a == b { grid::f(self.sign) } else { DD::ZERO }
                } else if a < m0 && b == m0 {
                    q[a]
                } else if a < m0 {
                    grid::f(-one[a])
                } else if a == m0 {
                    grid::f(if b < m0 { c[b] } else { 0.0 })
                } else {
                    grid::f(if b == 0 { 1.0 } else { 0.0 })
                };
                if !v.hi.is_finite() {
                    return None;
                }
                hi[b * ld + a] = v.hi;
                lo[b * ld + a] = v.lo;
            }
        }
        let lu = DDLu::factor(n, ld, hi, lo, true).ok()?;
        Some(Lin { j: js, gh: ghs, lu })
    }
    /// Newton's correction (per piece, of h and of mu) for residuals r
    fn correct(&self, l: &Lin, r: &[Vec<DD>]) -> (Vec<Vec<DD>>, DD, DD) {
        let s = self.s();
        let push = |v: &[DD], dh: DD, with: bool| -> Vec<Vec<DD>> {
            let mut out = vec![v.to_vec()];
            for k in 0..s {
                let (mm, m2) = (self.g[k].mm, self.g[(k + 1) % s].mm);
                let a = mvd(m2, mm, &l.j[k], &out[k]);
                out.push((0..m2).map(|i| a[i] + if with { grid::f(l.gh[k][i]) * dh } else { DD::ZERO } + r[k][i]).collect());
            }
            out
        };
        let m0 = self.g[0].mm;
        let t = push(&vec![DD::ZERO; m0], DD::ZERO, false);
        let mut b: Vec<DD> = t[s].iter().map(|v| -*v).collect();
        b.push(DD::ZERO);
        if self.sign < 0.0 {
            b.push(-r[s - 1][m0]);
        }
        l.lu.solve(&mut b);
        let dh = b[m0];
        let dmu = if self.sign < 0.0 { b[m0 + 1] } else { DD::ZERO };
        let mut d = push(&b[..m0], dh, true);
        d.truncate(s);
        (d, dh, dmu)
    }
    /// the first domain ends at `fine` times the core's edge, the first point with |X dphi/dX| > 1/4
    fn fit(&self, j: usize, fine: f64) -> usize {
        let st = stage(&self.g[j], &hi(&self.u[j]));
        let g = &self.g[j];
        let c = (0..g.m).find(|i| (st.p[*i] * g.x[*i]).abs() > 0.25).map_or(1.0, |i| g.x[i]);
        let lim = (c * fine).min(0.5).ln();
        (2..JMAX).find(|i| self.sp.edge(*i).hi <= lim).unwrap_or(JMAX)
    }
    fn regrid(&mut self, fine: f64) -> bool {
        let mut ch = false;
        for j in 0..self.s() {
            let n = self.fit(j, fine);
            if n > self.g[j].j || n + 1 < self.g[j].j {
                let g = self.cache.get(&self.sp, self.dim, n);
                self.u[j] = take(&g, &self.g[j], &self.u[j]);
                self.g[j] = g;
                ch = true;
            }
        }
        ch
    }
    fn save(&self, path: &str) {
        let mut o = String::new();
        let sp = &self.sp;
        let _ = writeln!(o, "flow 1\n{:e} {:e}\n{:e} {:e} {}", self.dim.hi, self.dim.lo, self.h.hi, self.h.lo, self.s());
        let _ = writeln!(o, "{} {} {} {} {:e} {:e} {:e} {:e} {}", sp.n0, sp.nn, sp.nf, sp.jn, sp.wn, sp.wf, sp.x1, sp.xs, sp.k);
        for (g, u) in self.g.iter().zip(&self.u) {
            let _ = writeln!(o, "{} {}", g.j, g.mm);
            for v in u {
                let _ = writeln!(o, "{:e} {:e}", v.hi, v.lo);
            }
        }
        std::fs::write(path, o).unwrap();
    }
    fn load(path: &str) -> Sol {
        let s = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}"));
        let mut t = s.split_whitespace().skip(2).map(|v| v.parse::<f64>().unwrap());
        let mut x = || t.next().unwrap();
        let (dim, h, n) = (DD { hi: x(), lo: x() }, DD { hi: x(), lo: x() }, x() as usize);
        let sp = Spec { n0: x() as usize, nn: x() as usize, nf: x() as usize, jn: x() as usize, wn: x(), wf: x(), x1: x(), xs: x(), k: x() as usize };
        let mut c = Grids::default();
        let (mut g, mut u) = (Vec::new(), Vec::new());
        for _ in 0..n {
            let (j, mm) = (x() as usize, x() as usize);
            let q = c.get(&sp, dim, j);
            assert_eq!(q.mm, mm, "grid of the file");
            u.push((0..mm).map(|_| DD { hi: x(), lo: x() }).collect());
            g.push(q);
        }
        Sol { double: true, dim, h, mu: DD::ZERO, sign: 1.0, sp, cache: c, g, u }
    }
    /// H at the time s >= 0, from the piece before it, and that piece's grid
    fn at(&self, s: f64, rtol: f64) -> Option<(Arc<Grid>, Vec<DD>)> {
        let h = self.h.hi;
        let (k, q) = ((s / h).floor(), h / self.s() as f64);
        let t = s - k * h;
        let j = ((t / q + 1e-9).floor() as usize).min(self.s() - 1);
        let d = t - j as f64 * q;
        let mut u = if d > 1e-9 { dd(&evolve(&self.g[j], &hi(&self.u[j]), d, rtol)?.0) } else { self.u[j].clone() };
        if self.sign > 0.0 && k.rem_euclid(2.0) == 1.0 {
            u.iter_mut().for_each(|v| *v = -*v);
        }
        Some((self.g[j].clone(), u))
    }
    /// each piece on another grid, as it stands
    fn respec(&mut self, sp: Spec, fine: f64) {
        let mut cache = Grids::default();
        for j in 0..self.s() {
            let common = cache.get(&sp, self.dim, JMAX);
            self.u[j] = take(&common, &self.g[j], &self.u[j]);
            self.g[j] = common;
        }
        (self.sp, self.cache) = (sp, cache);
        for j in 0..self.s() {
            let g = self.cache.get(&sp, self.dim, self.fit(j, fine));
            self.u[j] = take(&g, &self.g[j], &self.u[j]);
            self.g[j] = g;
        }
    }
    /// the same function on another grid and another number of pieces
    fn turn(&self, sp: Spec, dim: DD, h: DD, s: usize, fine: f64, rtol: f64) -> Option<Sol> {
        let mut o = Sol { double: self.double, dim, h, mu: self.mu, sign: self.sign, sp, cache: Grids::default(), g: Vec::new(), u: Vec::new() };
        for j in 0..s {
            let (g, u) = self.at(j as f64 / s as f64 * self.h.hi, rtol)?;
            let c = o.cache.get(&sp, dim, JMAX);
            o.u.push(take(&c, &g, &u));
            o.g.push(c);
        }
        for j in 0..s {
            let n = o.fit(j, fine);
            let g = o.cache.get(&sp, dim, n);
            o.u[j] = take(&g, &o.g[j], &o.u[j]);
            o.g[j] = g;
        }
        Some(o)
    }
    /// the largest part of H that moves with X (what is left of the field without its constant)
    fn field(&self) -> f64 {
        self.g.iter().zip(&self.u).map(|(g, u)| (0..g.m - 1).fold(0.0f64, |a, i| a.max((u[i] - u[0]).hi.abs())).max(big(&hi(&u[g.m..])))).fold(0.0, f64::max)
    }
    /// the largest odd number q <= 13 such that H is already back (with the closing sign) after h/q, or 1. With sign plus
    /// every q counts, and H there is compared without its constant
    fn repeats(&mut self, rtol: f64, tol: f64) -> (usize, usize) {
        let common = self.cache.get(&self.sp, self.dim, JMAX);
        let on = |v: (Arc<Grid>, Vec<DD>)| {
            let mut o = hi(&take(&common, &v.0, &v.1));
            if self.sign < 0.0 {
                let c = o[0];
                let m = common.m;
                o.iter_mut().take(m).for_each(|v| *v -= c);
            }
            o
        };
        let Some(a) = self.at(0.0, rtol).map(on) else { return (1, 0) };
        let scale = big(&a);
        let near = |b: &[f64], s: f64| a.iter().zip(b).take(common.m - 1).all(|(a, b)| (a - s * b).abs() < tol * scale);
        let (mut same, mut half) = (1, 0);
        for q in 2..=13usize {
            let Some(b) = self.at(self.h.hi / q as f64, rtol).map(on) else { continue };
            if self.sign > 0.0 {
                if q % 2 == 1 && near(&b, -1.0) {
                    same = q;
                }
            } else {
                if near(&b, 1.0) {
                    same = q;
                }
                // sign changing with half period h/q: the solution of the first search, repeated
                if q % 2 == 0 {
                    let s: f64 = a.iter().zip(&b).take(common.m - 1).map(|(a, b)| a + b).sum::<f64>() / (common.m - 1) as f64;
                    let ok = a.iter().zip(&b).take(common.m - 1).all(|(a, b)| (a + b - s).abs() < tol * scale);
                    if ok {
                        half = q;
                    }
                }
            }
        }
        (same, half)
    }
}
const JMAX: usize = 28;

/// deflation of the zero solution (Farrell, Birkisson and Funke 2015): Newton on M F with M = 1 + 1/N, N the mean square of
/// the unknowns. Its step is the plain one times a number, so only `size`, M and the gradient of M along steps are needed
struct Defl {
    m: f64,
    n: f64,
    count: f64,
    u: Vec<Vec<f64>>,
}
impl Defl {
    fn new(u: &[Vec<DD>]) -> Defl {
        let u: Vec<Vec<f64>> = u.iter().map(|v| hi(v)).collect();
        let count = u.iter().map(|v| v.len()).sum::<usize>() as f64;
        let n = u.iter().flatten().map(|v| v * v).sum::<f64>() / count;
        Defl { m: 1.0 + 1.0 / n, n, count, u }
    }
    /// the gradient of M along d
    fn along(&self, d: &[Vec<DD>]) -> f64 {
        let dot: f64 = self.u.iter().zip(d).map(|(u, d)| u.iter().zip(d).map(|(u, d)| u * d.hi).sum::<f64>()).sum();
        -2.0 * dot / (self.count * self.n * self.n)
    }
}
fn times(d: &[Vec<DD>], c: f64) -> Vec<Vec<DD>> {
    let c = grid::f(c);
    d.iter().map(|v| v.iter().map(|x| *x * c).collect()).collect()
}
struct Opts {
    rtol: f64,
    fine: f64,
    freeze: f64,
    tol: f64,
    max: f64,
    lmin: f64,
    it: usize,
    tmax: f64,
    hmax: f64,
    trace: bool,
    deflate: bool,
    lm: usize,
    lmtol: f64,
    lam: f64,
    lmmax: f64,
    lmd: f64,
    lmdd: f64,
}
struct End {
    status: &'static str,
    it: usize,
    res: f64,
    step: f64,
}
/// Levenberg-Marquardt on the sum of squares of the residuals, ahead of Newton: far from any solution the matrix is close to
/// singular and Newton's step is many times the field. None when the residual is below lmtol and Newton can take over
fn levenberg(p: &mut Sol, o: &Opts) -> Option<End> {
    let t0 = Instant::now();
    let mut fr = Vec::new();
    let mut maps = p.maps();
    let end = |status, it, res, step| Some(End { status, it, res, step });
    let nrm = |r: &[Vec<DD>]| r.iter().flatten().fold(0.0f64, |a, v| if v.hi.is_finite() { a.max(v.hi.abs()) } else { f64::INFINITY });
    let cost = |r: &[Vec<DD>]| r.iter().flatten().map(|v| v.hi * v.hi).sum::<f64>();
    // far from a solution a float64 residual is enough, and much cheaper
    let double = p.double;
    p.double = false;
    let Some(mut e) = p.ends(&mut fr, false, o.rtol) else {
        p.double = double;
        return end("blowup_start", 0, f64::NAN, f64::NAN);
    };
    let mut r = p.residual(&maps, &e);
    let (mut lam, mut nu, mut last) = (o.lam, 2.0, f64::INFINITY);
    let mut hist: Vec<f64> = Vec::new();
    for i in 0..o.lm {
        if double && !p.double && nrm(&r) < o.lmdd {
            p.double = true;
            let Some(q) = p.ends(&mut fr, false, o.rtol) else { return end("blowup", i, nrm(&r), last) };
            e = q;
            r = p.residual(&maps, &e);
            hist.clear();
        }
        if nrm(&r) < o.lmtol {
            p.double = double;
            return None;
        }
        if t0.elapsed().as_secs_f64() > o.tmax {
            return end("time", i, nrm(&r), last);
        }
        let f = cost(&r);
        if !f.is_finite() {
            return end("diverged", i, nrm(&r), last);
        }
        let (j, gh) = p.blocks(&maps, &e, &fr);
        let sys = p.normal(&j, &gh, &r);
        // deflation of the zero solution: the residual is M r with M = 1 + eta/N, N the mean square of the unknowns; its
        // matrix is M (J + r a'), a = grad M / M, which changes J' J by rank two
        let (m, a) = if o.lmd > 0.0 {
            let d = Defl::new(&p.u);
            let c = -2.0 * o.lmd / (d.count * d.n * (d.n + o.lmd));
            let a: lm::Vector = (d.u[1..].iter().map(|u| u.iter().map(|v| c * v).collect()).collect(), {
                let mut a: Vec<f64> = d.u[0].iter().map(|v| c * v).collect();
                a.resize(sys.g.1.len(), 0.0);
                a
            });
            (1.0 + o.lmd / d.n, Some(a))
        } else {
            (1.0, None)
        };
        let (u0, h0, mu0, fr0) = (p.u.clone(), p.h, p.mu, fr.clone());
        let m0 = p.g[0].mm;
        loop {
            if lam > 1e10 {
                (p.u, p.h, p.mu) = (u0, h0, mu0);
                return end("stuck", i, nrm(&r), last);
            }
            let Some(k) = sys.factor(lam) else {
                lam *= 10.0;
                continue;
            };
            // (K + [a g] C [a g]') d = -(g + f a), C = [[f, 1], [1, 0]], by Woodbury
            let (rhs, d) = match &a {
                None => {
                    let d = k.solve(&sys.g);
                    (sys.g.clone(), lm::plus(&d, -2.0, &d))
                }
                Some(a) => {
                    let (xa, xg) = (k.solve(a), k.solve(&sys.g));
                    let rhs = lm::plus(&sys.g, f, a);
                    let y = lm::plus(&xg, f, &xa); // K^-1 rhs
                    // (C^-1 + U' K^-1 U) t = U' y with C^-1 = [[0, 1], [1, -f]]
                    let (p11, p12, p22) = (lm::inner(a, &xa), 1.0 + lm::inner(a, &xg), -f + lm::inner(&sys.g, &xg));
                    let (q1, q2) = (lm::inner(a, &y), lm::inner(&sys.g, &y));
                    let det = p11 * p22 - p12 * p12;
                    let (t1, t2) = ((p22 * q1 - p12 * q2) / det, (p11 * q2 - p12 * q1) / det);
                    let d = lm::plus(&lm::plus(&y, -t1, &xa), -t2, &xg);
                    (rhs, lm::plus(&d, -2.0, &d))
                }
            };
            let pred = lam * lm::inner(&d, &d) - lm::inner(&d, &rhs);
            let (x, b) = d;
            let size = x.iter().flatten().chain(&b).fold(0.0f64, |a, v| a.max(v.abs()));
            if size > o.lmmax {
                lam *= 4.0;
                continue;
            }
            for a in 0..p.s() {
                let d: &[f64] = if a == 0 { &b[..m0] } else { &x[a - 1] };
                p.u[a] = u0[a].iter().zip(d).map(|(a, b)| *a + grid::f(*b)).collect();
            }
            p.h = h0 + grid::f(b[m0]);
            if p.sign < 0.0 {
                p.mu = mu0 + grid::f(b[m0 + 1]);
            }
            let mut got = None;
            let weight = if o.lmd > 0.0 { ((1.0 + o.lmd / Defl::new(&p.u).n) / m).powi(2) } else { 1.0 };
            if p.h.hi > 0.05 {
                if let Some(q) = p.ends(&mut fr, false, o.rtol) {
                    let rq = p.residual(&maps, &q);
                    if weight * cost(&rq) < f {
                        got = Some((q, rq));
                    }
                }
            }
            let Some((q, rq)) = got else {
                lam *= nu;
                nu *= 2.0;
                fr.clone_from(&fr0);
                continue;
            };
            let rho = (f - weight * cost(&rq)) / pred;
            if o.trace {
                println!("lm {i} res {:.3e} -> {:.3e} cost {f:.3e} -> {:.3e} lam {lam:.2e} rho {rho:.2} step {size:.3e} dh {:.2e} h {:.9} field {:.3} {:.1} s", nrm(&r), nrm(&rq), cost(&rq), b[m0], p.h.hi, p.field(), t0.elapsed().as_secs_f64());
            }
            // fast down along a narrow valley: a step that does what the linear model says takes a much smaller damping next
            lam *= if rho > 0.4 { 0.25 } else if rho < 0.1 { 3.0 } else { 1.0 };
            lam = lam.max(1e-9);
            nu = 2.0;
            (e, r, last) = (q, rq, size);
            break;
        }
        if p.field() < 0.02 {
            return end("zero", i + 1, nrm(&r), last);
        }
        if p.h.hi < 0.3 || p.h.hi > o.hmax {
            return end("period_out", i + 1, nrm(&r), last);
        }
        if p.field() > 50.0 {
            return end("diverged", i + 1, nrm(&r), last);
        }
        // a minimum of the sum of squares that is no zero
        hist.push(cost(&r) * if o.lmd > 0.0 { (1.0 + o.lmd / Defl::new(&p.u).n).powi(2) } else { 1.0 });
        if hist.len() > 10 && hist[hist.len() - 1] > 0.7 * hist[hist.len() - 11] {
            return end("stuck", i + 1, nrm(&r), last);
        }
        if p.regrid(o.fine) {
            maps = p.maps();
            let Some(q) = p.ends(&mut fr, false, o.rtol) else { return end("blowup", i + 1, nrm(&r), last) };
            e = q;
            r = p.residual(&maps, &e);
        }
    }
    if nrm(&r) < o.lmtol {
        p.double = double;
        return None;
    }
    end("cap", o.lm, nrm(&r), last)
}
fn newton(p: &mut Sol, o: &Opts) -> End {
    let t0 = Instant::now();
    let mut fr = Vec::new();
    let mut maps = p.maps();
    let nrm = |r: &[Vec<DD>]| r.iter().map(|v| v.iter().fold(0.0f64, |a, v| if v.hi.is_finite() { a.max(v.hi.abs()) } else { f64::INFINITY })).fold(0.0, f64::max);
    let end = |status, it, res, step| End { status, it, res, step };
    let Some(mut e) = p.ends(&mut fr, false, o.rtol) else { return end("blowup_start", 0, f64::NAN, f64::NAN) };
    let mut r = p.residual(&maps, &e);
    let mut frozen = false;
    let mut last = f64::INFINITY;
    let mut hist: Vec<f64> = Vec::new();
    for i in 0..o.it {
        if t0.elapsed().as_secs_f64() > o.tmax {
            return end("time", i, nrm(&r), last);
        }
        let n0 = nrm(&r);
        if !(n0 < 1e3) {
            return end("diverged", i, n0, last);
        }
        let Some(l) = p.linear(&maps, &e, &fr) else { return end("singular", i, n0, last) };
        let (mut d, mut dh, mut dmu) = p.correct(&l, &r);
        let defl = Defl::new(&p.u);
        if o.deflate {
            let gm = defl.along(&d);
            let tau = defl.m / (defl.m - gm);
            d = times(&d, tau);
            dh = dh * grid::f(tau);
            dmu = dmu * grid::f(tau);
        }
        let size = nrm(&d).max(dh.hi.abs()).max(dmu.hi.abs());
        if !size.is_finite() {
            return end("singular", i, n0, last);
        }
        let mut lam = (o.max / size).min(1.0);
        if o.trace {
            let m = p.g[0].m;
            let part = |lo: usize, hi_: usize| (0..p.s()).map(|j| d[j][lo.min(d[j].len())..hi_.min(d[j].len())].iter().fold(0.0f64, |a, v| a.max(v.hi.abs()))).fold(0.0, f64::max);
            let m1 = m - 1;
            println!("  parts: values {:.2e} c0-7 {:.2e} c8-15 {:.2e} c16+ {:.2e} dh {:.2e}", part(0, m1), part(m1, m1 + 8), part(m1 + 8, m1 + 16), part(m1 + 16, 1 << 20), dh.hi);
        }
        let (u0, h0, mu0) = (p.u.clone(), p.h, p.mu);
        let (mut n2, mut x2) = (f64::INFINITY, f64::INFINITY);
        let mut accepted = false;
        loop {
            for j in 0..p.s() {
                p.u[j] = u0[j].iter().zip(&d[j]).map(|(a, b)| *a + *b * grid::f(lam)).collect();
            }
            p.h = h0 + dh * grid::f(lam);
            p.mu = mu0 + dmu * grid::f(lam);
            if p.h.hi > 0.05 {
                if let Some(q) = p.ends(&mut fr, frozen, o.rtol) {
                    e = q;
                    r = p.residual(&maps, &e);
                    n2 = nrm(&r);
                    let (mut d2, mut h2, mut m2) = p.correct(&l, &r);
                    if o.deflate {
                        // the correction of the deflated system with the matrix of the step's start
                        let ratio = Defl::new(&p.u).m / defl.m;
                        let b = times(&d2, ratio);
                        // d is the deflated step
                        let c = defl.along(&b) / defl.m;
                        d2 = b.iter().zip(&d).map(|(b, d)| b.iter().zip(d).map(|(b, d)| *b + *d * grid::f(c)).collect()).collect();
                        h2 = h2 * grid::f(ratio) + dh * grid::f(c);
                        m2 = m2 * grid::f(ratio) + dmu * grid::f(c);
                    }
                    x2 = nrm(&d2).max(h2.hi.abs()).max(m2.hi.abs()) / size;
                }
            }
            if x2 < 1.0 - 0.25 * lam {
                accepted = true;
                break;
            }
            lam /= 4.0;
            if lam < o.lmin {
                break;
            }
        }
        if o.trace {
            println!("it {i} res {n0:.3e} -> {n2:.3e} lam {lam:.4} size {size:.3e} next {:.3e} h {:.12} field {:.3} j {:?} {:.1} s", x2 * size, p.h.hi, p.field(), p.g.iter().map(|g| g.j).collect::<Vec<_>>(), t0.elapsed().as_secs_f64());
        }
        if !accepted {
            (p.u, p.h, p.mu) = (u0, h0, mu0);
            // at the floor of float64 the correction no longer falls
            if n0 < 1e-8 && size < 1e-5 {
                return end("converged", i, n0, size);
            }
            return end("stuck", i, n0, size);
        }
        let mut left = x2 * size;
        last = left;
        while frozen && lam == 1.0 && left >= o.tol {
            let (d, dh, dmu) = p.correct(&l, &r);
            for j in 0..p.s() {
                p.u[j] = p.u[j].iter().zip(&d[j]).map(|(a, b)| *a + *b).collect();
            }
            p.h = p.h + dh;
            p.mu = p.mu + dmu;
            let Some(q) = p.ends(&mut fr, true, o.rtol) else { return end("blowup", i, n0, left) };
            e = q;
            r = p.residual(&maps, &e);
            let (d2, h2, m2) = p.correct(&l, &r);
            let now = nrm(&d2).max(h2.hi.abs()).max(m2.hi.abs());
            if o.trace {
                println!("  same matrix: res {:.3e} next {now:.3e} h {:.12}", nrm(&r), p.h.hi);
            }
            let good = now < 0.2 * left;
            left = now;
            last = now;
            if !good {
                break;
            }
        }
        if p.field() < 0.02 {
            return end("zero", i + 1, nrm(&r), left);
        }
        if p.h.hi < 0.3 || p.h.hi > o.hmax {
            return end("period_out", i + 1, nrm(&r), left);
        }
        if p.field() > 50.0 {
            return end("diverged", i + 1, nrm(&r), left);
        }
        if left < o.tol && lam == 1.0 {
            return end("converged", i + 1, nrm(&r), left);
        }
        // no progress: the residual has not halved in 12 steps
        hist.push(nrm(&r));
        if hist.len() > 12 && hist[hist.len() - 1] > 0.5 * hist[hist.len() - 13] {
            if hist[hist.len() - 1] < 1e-8 && left < 1e-5 {
                return end("converged", i + 1, nrm(&r), left);
            }
            return end("stuck", i + 1, nrm(&r), left);
        }
        if left < o.freeze {
            frozen = true;
        } else {
            if p.regrid(o.fine) {
                maps = p.maps();
            }
            frozen = false;
            let Some(q) = p.ends(&mut fr, false, o.rtol) else { return end("blowup", i + 1, n0, left) };
            e = q;
            r = p.residual(&maps, &e);
        }
    }
    end("cap", o.it, nrm(&r), last)
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let kw: HashMap<&str, &str> = a.iter().filter_map(|s| s.split_once('=')).collect();
    let num = |k: &str, d: f64| kw.get(k).map_or(d, |v| v.parse().unwrap());
    let int = |k: &str, d: usize| kw.get(k).map_or(d, |v| v.parse().unwrap());
    grid::MUTATE.set(kw.get("mutate").unwrap_or(&"").to_string()).unwrap();
    let spec = |s: Spec| Spec {
        n0: int("n0", s.n0),
        nn: int("nn", s.nn),
        nf: int("nf", s.nf),
        jn: int("jn", s.jn),
        wn: num("wn", s.wn),
        wf: num("wf", s.wf),
        x1: num("x1", s.x1),
        xs: num("xs", s.xs),
        k: int("k", s.k),
    };
    let rtol = num("rtol", 1e-10);
    match a[0].as_str() {
        "solve" => {
            let t = Instant::now();
            let s = Sol::load(&a[1]);
            let dim = kw.get("d").map_or(s.dim, |d| DD::parse(d).unwrap() - grid::f(2.0));
            let h = kw.get("h").map_or(s.h, |v| DD::parse(v).unwrap());
            let (sp, fine) = (spec(s.sp), num("fine", 0.45));
            let sign = match kw.get("sign").copied().unwrap_or("minus") {
                "minus" => 1.0,
                "plus" => -1.0,
                v => panic!("sign={v}"),
            };
            let same = sp == s.sp && dim.hi == s.dim.hi && h.hi == s.h.hi && int("pieces", s.s()) == s.s();
            let double = match kw.get("res").copied().unwrap_or("dd") {
                "dd" => true,
                "f64" => false,
                v => panic!("res={v}"),
            };
            let mut s = s;
            s.double = double;
            let mut p = if same {
                s
            } else {
                s.sign = 1.0;
                let Some(p) = s.turn(sp, dim, h, int("pieces", s.s()), fine, rtol) else {
                    println!("RESULT status=blowup_start h={h} it=0 res=nan step=nan field=nan sub=1 half=0 mu=0 t={:.1}", t.elapsed().as_secs_f64());
                    return;
                };
                p
            };
            p.sign = sign;
            if sign < 0.0 {
                let c = p.u[0][0];
                for (g, u) in p.g.iter().zip(&mut p.u) {
                    u.iter_mut().take(g.m).for_each(|v| *v = *v - c);
                }
            }
            p.regrid(fine);
            let o = Opts {
                rtol,
                fine,
                freeze: num("freeze", 1e-4),
                tol: num("tol", 1e-8),
                max: num("max", 0.3),
                lmin: num("lmin", 1.0 / 300.0),
                it: int("it", 40),
                tmax: num("tmax", 900.0),
                hmax: num("hmax", 14.0),
                trace: int("trace", 0) == 1,
                deflate: int("deflate", 0) == 1,
                lm: int("lm", 0),
                lmtol: num("lmtol", 1e-3),
                lam: num("lam", 1e-2),
                lmmax: num("lmmax", 1.0),
                lmd: num("lmd", 0.05),
                lmdd: num("lmdd", 0.05),
            };
            // Levenberg-Marquardt on a coarser grid, then back for Newton
            let full = p.sp;
            let coarse = Spec { n0: int("lmn0", full.n0), nn: int("lmnn", full.nn), nf: int("lmnf", full.nf), k: int("lmk", full.k), ..full };
            let first = if o.lm > 0 {
                if coarse != full {
                    p.respec(coarse, fine);
                }
                let end = levenberg(&mut p, &o);
                if end.is_none() && coarse != full {
                    p.respec(full, fine);
                }
                end
            } else {
                None
            };
            let end = match first {
                Some(end) => end,
                None => newton(&mut p, &o),
            };
            let (sub, half) = if end.status == "converged" { p.repeats(rtol, num("subtol", 2e-2)) } else { (1, 0) };
            let dh: f64 = p.h.hi;
            p.save(&a[2]);
            println!(
                "RESULT status={} h={dh:.12} it={} res={:.3e} step={:.3e} field={:.4} sub={sub} half={half} mu={:.3e} t={:.1}",
                end.status,
                end.it,
                end.res,
                end.step,
                p.field(),
                p.mu.hi,
                t.elapsed().as_secs_f64()
            );
        }
        "res" => {
            // the residual of a state as it stands, and the size of one Newton correction: what an acceptance test reads
            let mut p = Sol::load(&a[1]);
            p.double = kw.get("res") != Some(&"f64");
            p.sign = if kw.get("sign") == Some(&"plus") { -1.0 } else { 1.0 };
            let maps = p.maps();
            let mut fr = Vec::new();
            let Some(e) = p.ends(&mut fr, false, rtol) else {
                println!("RES residual=inf correction=inf h={} field={:.4}", p.h.hi, p.field());
                return;
            };
            let r = p.residual(&maps, &e);
            let size = |v: &[Vec<DD>]| v.iter().flatten().fold(0.0f64, |a, v| a.max(v.hi.abs()));
            let c = p.linear(&maps, &e, &fr).map_or(f64::INFINITY, |l| {
                let (d, dh, dmu) = p.correct(&l, &r);
                size(&d).max(dh.hi.abs()).max(dmu.hi.abs())
            });
            println!("RES residual={:.3e} correction={c:.3e} h={:.12} field={:.4}", size(&r), p.h.hi, p.field());
        }
        "sample" => {
            // one line per time: dphi/dX at the center, then H on the common grid; first line: D-2, h, n, grid
            let s = Sol::load(&a[1]);
            let n = int("n", 64);
            let sp = spec(s.sp);
            let common = Grids::default().get(&sp, s.dim, JMAX);
            let mut o = String::new();
            let _ = writeln!(o, "{:e} {:e} {n} {} {}", s.dim.hi, s.h.hi, common.m, common.mm);
            let _ = writeln!(o, "{}", common.x[..common.m - 1].iter().map(|v| format!("{v:e}")).collect::<Vec<_>>().join(" "));
            for i in 0..n {
                let (g, u) = s.at(i as f64 * s.h.hi / n as f64, 1e-9).expect("evolve");
                let p0 = stage(&g, &hi(&u)).p[0];
                let v = hi(&take(&common, &g, &u));
                let _ = writeln!(o, "{p0:e} {}", v.iter().map(|v| format!("{v:.12e}")).collect::<Vec<_>>().join(" "));
            }
            std::fs::write(&a[2], o).unwrap();
        }
        "check" => {
            let s = Sol::load(&a[1]);
            let (mut w1, mut w2) = (0.0f64, 0.0f64);
            let bad = kw.get("mutate") == Some(&"tangent");
            for (g, ud) in s.g.iter().zip(&s.u) {
                let (a, b) = (stage(g, &hi(ud)), flowdd::stage(&g.dd, ud));
                let size = b.out.iter().fold(0.0f64, |m, v| m.max(v.hi.abs()));
                w1 = w1.max(a.out.iter().zip(&b.out).fold(0.0, |m: f64, (a, b)| m.max((a - b.hi).abs())) / size);
                // the tangent against central differences of the double-double stage
                let v: Vec<f64> = (0..g.mm).map(|i| (((i * 7919 + 13) % 101) as f64 / 101.0 - 0.5) * if i >= g.m - 1 { 0.5f64.powi((i + 1 - g.m) as i32) } else { 1.0 }).collect();
                let e = 1e-9;
                let at = |e: f64| flowdd::stage(&g.dd, &ud.iter().zip(&v).map(|(a, b)| *a + grid::f(*b) * grid::f(e)).collect::<Vec<_>>()).out;
                let (p, q) = (at(e), at(-e));
                let z: Vec<Row<1>> = v.iter().map(|v| [V8::splat(if bad { v * (1.0 + 1e-6 * v) } else { *v })]).collect();
                let mut o = vec![[V8::zero()]; g.mm];
                tangent(g, &a, &z, &mut o);
                let mut d = vec![0.0; g.mm];
                for i in 0..g.mm {
                    let mut l = [0.0; 8];
                    o[i][0].store(&mut l);
                    d[i] = ((p[i] - q[i]) / grid::f(2.0 * e)).hi - l[3];
                }
                let scale = (0..g.mm).fold(0.0f64, |m, i| m.max(((p[i] - q[i]) / grid::f(2.0 * e)).hi.abs()));
                w2 = w2.max(big(&d) / scale);
            }
            println!("float64 against double-double: flow {w1:.2e}, linearized flow {w2:.2e} (bar 1e-8)");
            std::process::exit((!(w1 < 1e-8 && w2 < 1e-8)) as i32);
        }
        c => panic!("unknown command {c}"),
    }
}
