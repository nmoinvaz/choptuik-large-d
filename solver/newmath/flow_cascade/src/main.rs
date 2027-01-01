//! flow_cascade: a copy of flow_period (same solver) with commands that evolve a stored discretely self-similar solution plus
//! modes along its frozen time steps, in double-double.
//!
//!   flow_cascade polish IN OUT [tol= it= refine=]  Newton with the frozen steps of IN.fr, to a tolerance far below solve's
//!   flow_cascade modes IN OUT [pieces=1]           the half-period map (sign flip included) as f64 hi then lo, little endian;
//!                                                  with pieces=1 also the map of each piece, without the flip, in OUT.jK
//!   flow_cascade run IN vec=F coef=c0,c1,.. smax= [refine= out= thr= fine= lvec=F nvec=F theta= thetad= nmin=]
//!                                                  the evolution on the solution's frozen steps; with lvec F (left vectors, one per
//!                                                  mode) it stops at the first half period n >= nmin where the first amplitude passes
//!                                                  theta, or the distance to the solution passes thetad, and prints every amplitude;
//!                                                  with phase=1 it compares with the solution at the nearest clock and writes
//!                                                  OUT.phase (clock, piece, shift, distance, distance without the shift);
//!                                                  phase=2 does so at the start and where the amplitudes are read only
//!                                                  with read=M and phase=2 it stops where the nearest clock of the solution is
//!                                                  M pieces and adds to OUT.phase "read M clock shift distance amplitudes", the
//!                                                  left vectors being those of piece M.  With nvec F, the left vector of the
//!                                                  motion along the solution, the shift is the one at which the difference has no
//!                                                  part along that motion, not the one of the smallest distance
//!
//! The commands below are flow_period's:
//!   flow_period solve IN OUT [key=value ...]    keys: pieces n0 nn nf jn wn wf x1 xs k rtol it fine d h dh freeze tol
//!   flow_period track IN                        the rate of the field at the center along half a period
//!   flow_period grid key=value ...              the points of a grid (for starts written by other programs)
//!   flow_period constraint IN                   the residual of the field equation that the flow does not use
//!   flow_period lin IN                          the linearization against differences
//!
//! Controls, which must spoil a known period: mutate=edge (domain edges rounded to f64), mutate=field (the field's source
//! too large by 1e-6), mutate=radius (the spectral radius 4 times too small), and for lin mutate=tangent. For run, mutate=sign
//! turns the horizon test around.
mod flow;
mod grid;
mod tableau;
use flow::{stage, tangent, Stage};
use grid::{f, set_drift, Cache, Grid, Spec};
use multidouble::dd::DD;
use multidouble::dot::{dd_matmul, dd_matvec};
use multidouble::linalg::DDLu;
use multidouble::native::{DDotAcc, DV};
use rayon::prelude::*;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::io::Write as _;
use std::sync::Arc;
use std::time::Instant;
use tableau::{A, B, E3, E5};

const LANES: usize = 6; // lanes of 8 tangents carried together

struct Sol {
    dim: DD,
    h: DD,
    sp: Spec,
    cache: Cache,
    g: Vec<Arc<Grid>>,
    u: Vec<Vec<DD>>,
}
fn add(u: &[DD], ks: &[&Vec<DD>], c: &[DD], dt: DD) -> Vec<DD> {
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
static BIGMAX: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0x408F400000000000);
fn bigmax() -> f64 {
    f64::from_bits(BIGMAX.load(std::sync::atomic::Ordering::Relaxed))
}
fn big(u: &[DD]) -> f64 {
    u.iter().fold(0.0, |a, v| if v.hi.is_finite() { a.max(v.hi.abs()) } else { f64::INFINITY })
}
/// one step: the new value, the error estimate per unit of tolerance, and the stages if asked for
fn step(g: &Grid, u: &[DD], first: Option<Vec<DD>>, dt: DD, keep: bool) -> (Vec<DD>, Vec<Vec<DD>>, Vec<Stage>) {
    let mut ks: Vec<Vec<DD>> = Vec::with_capacity(12);
    let mut st = Vec::new();
    for i in 0..12 {
        if i == 0 && !keep && first.is_some() {
            ks.push(first.clone().unwrap());
            continue;
        }
        let y = if i == 0 { u.to_vec() } else { add(u, &ks.iter().collect::<Vec<_>>(), &A[i][..i], dt) };
        let mut s = stage(g, &y);
        ks.push(std::mem::take(&mut s.out));
        if keep {
            s.out = ks[i].clone();
            st.push(s);
        }
    }
    (add(u, &ks.iter().collect::<Vec<_>>(), &B, dt), ks, st)
}
/// eight fixed vectors, the start of the power iteration
fn seeds(n: usize) -> Vec<DV> {
    (0..n).map(|i| DV::load(&std::array::from_fn::<f64, 8, _>(|l| (((i * 31 + l * 17) * 7919 + 13) % 101) as f64 / 101.0 - 0.5), &[0.0; 8])).collect()
}
/// the spectral radius of the linearization at a stage, by power iteration from z, which keeps its direction for the next call
fn radius(g: &Grid, st: &Stage, z: &mut Vec<DV>, it: usize) -> f64 {
    // a direction whose rate was zero for a while has died out of z: a little of every direction comes back at each call
    let s0 = seeds(g.mm);
    z.iter_mut().zip(&s0).for_each(|(z, s)| *z = *z + *s * DV::splat_f(1e-8));
    let norm = |v: &[DV]| (0..8).map(|l| v.iter().map(|v| v.lane(l).hi.powi(2)).sum::<f64>().sqrt()).collect::<Vec<_>>();
    let mut r = 0.0;
    for q in 0..it {
        let mut o = vec![DV::zero(); g.mm];
        tangent(g, st, z, 1, &mut o);
        let (a, b) = (norm(z), norm(&o));
        if q >= it / 2 {
            r = (0..8).map(|l| b[l] / a[l]).fold(r, f64::max);
        }
        let c: Vec<f64> = b.iter().map(|v| if *v > 1e-200 { 1.0 / v } else { 0.0 }).collect();
        let (c, zero) = (DV { hi: multidouble::native::V8::load(&c), lo: multidouble::native::V8::zero() }, c.contains(&0.0));
        *z = o.iter().map(|v| *v * c).collect();
        if zero {
            z.iter_mut().zip(&s0).for_each(|(z, s)| *z = *z + *s);
        }
    }
    if grid::mutate("radius") { r / 4.0 } else { r }
}
/// largest step x spectral radius: the explicit method's stability
static CFL: std::sync::OnceLock<f64> = std::sync::OnceLock::new();

/// adaptive steps over a time t: the end and the steps as fractions of t
fn evolve(g: &Grid, u: &[DD], t: f64, rtol: f64) -> Option<(Vec<DD>, Vec<f64>)> {
    let atol = rtol / 100.0;
    let (mut y, mut s, mut dt, mut st) = (u.to_vec(), 0.0, t.min(0.01), Vec::new());
    let first = stage(g, &y);
    let mut z = seeds(g.mm);
    let cfl = *CFL.get().unwrap();
    let mut cap = cfl / radius(g, &first, &mut z, 40);
    let mut k0 = first.out;
    for _ in 0..20000 {
        if s >= t * (1.0 - 1e-13) {
            return Some((y, st.iter().map(|v| v / t).collect()));
        }
        dt = dt.min(cap);
        if s + dt > t * (1.0 - 1e-13) {
            dt = t - s;
        } else if s + 2.0 * dt > t {
            dt = (t - s) / 2.0;
        }
        let (yn, mut ks, _) = step(g, &y, Some(k0.clone()), f(dt), false);
        if !big(&yn).is_finite() || big(&yn) > bigmax() {
            dt *= 0.2;
            if dt < 1e-9 {
                return None;
            }
            continue;
        }
        let end = stage(g, &yn);
        let mut zn = z.clone();
        let next = cfl / radius(g, &end, &mut zn, 6);
        if dt > 1.2 * next {
            cap = next;
            z = zn;
            continue;
        }
        ks.push(end.out);
        let (mut a, mut b) = (0.0, 0.0);
        for i in 0..y.len() {
            let sc = atol + rtol * y[i].hi.abs().max(yn[i].hi.abs());
            let e = |c: &[f64; 13]| (0..13).map(|q| c[q] * ks[q][i].hi).sum::<f64>() / sc;
            a += e(&E5).powi(2);
            b += e(&E3).powi(2);
        }
        let er = if a + b > 0.0 { dt * a / ((a + 0.01 * b) * y.len() as f64).sqrt() } else { 0.0 };
        if !er.is_finite() {
            dt *= 0.2;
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
    }
    None
}
/// the steps for a time t, whose sum is t to double-double
fn cut(t: DD, fr: &[f64]) -> Vec<DD> {
    let mut o: Vec<DD> = fr.iter().map(|q| t * f(*q)).collect();
    let n = o.len() - 1;
    o[n] = o[..n].iter().fold(t, |s, v| s - *v);
    o
}
fn fixed(g: &Grid, u: &[DD], t: DD, fr: &[f64]) -> Option<Vec<DD>> {
    let mut y = u.to_vec();
    for dt in cut(t, fr) {
        y = step(g, &y, None, dt, false).0;
        if !(big(&y) < bigmax()) {
            return None;
        }
    }
    Some(y)
}
/// the matrix of the linearized flow over the steps, row-major mm x mm
fn jacobian(g: &Grid, u: &[DD], t: DD, fr: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let mm = g.mm;
    let chunks: Vec<usize> = (0..mm).step_by(8 * LANES).collect();
    let mut z: Vec<Vec<DV>> = chunks
        .iter()
        .map(|c| {
            (0..mm * LANES)
                .map(|q| {
                    let (i, l) = (q / LANES, q % LANES);
                    let mut a = [0.0; 8];
                    if i >= c + 8 * l && i < c + 8 * l + 8 {
                        a[i - c - 8 * l] = 1.0;
                    }
                    DV::load(&a, &[0.0; 8])
                })
                .collect()
        })
        .collect();
    let mut y = u.to_vec();
    for dt in cut(t, fr) {
        let (yn, _, st) = step(g, &y, None, dt, true);
        z.par_iter_mut().for_each(|z| {
            let mut ks: Vec<Vec<DV>> = Vec::with_capacity(12);
            let comb = |c: &[DD], ks: &[Vec<DV>]| -> Vec<DV> {
                (0..z.len())
                    .map(|i| {
                        let mut s = DDotAcc::zero().add(z[i]);
                        for (k, c) in ks.iter().zip(c) {
                            if c.hi != 0.0 {
                                s = s.add_prod(k[i], DV::splat(*c * dt));
                            }
                        }
                        s.finish()
                    })
                    .collect()
            };
            for i in 0..12 {
                let y = comb(&A[i][..i], &ks);
                let mut o = vec![DV::zero(); mm * LANES];
                tangent(g, &st[i], &y, LANES, &mut o);
                ks.push(o);
            }
            let n = comb(&B, &ks);
            *z = n;
        });
        y = yn;
    }
    let (mut hi, mut lo) = (vec![0.0; mm * mm], vec![0.0; mm * mm]);
    for (c, z) in chunks.iter().zip(&z) {
        for i in 0..mm {
            for l in 0..LANES {
                let (mut a, mut b) = ([0.0; 8], [0.0; 8]);
                z[i * LANES + l].store(&mut a, &mut b);
                for q in 0..8 {
                    let j = c + 8 * l + q;
                    if j < mm {
                        hi[i * mm + j] = a[q];
                        lo[i * mm + j] = b[q];
                    }
                }
            }
        }
    }
    (hi, lo)
}
fn save_fr(path: &str, fr: &[Vec<f64>]) {
    let o: String = fr.iter().map(|v| v.iter().map(|x| format!("{x:?}")).collect::<Vec<_>>().join(" ") + "\n").collect();
    std::fs::write(path, o).unwrap();
}
fn load_fr(path: &str) -> Option<Vec<Vec<f64>>> {
    let s = std::fs::read_to_string(path).ok()?;
    Some(s.lines().map(|l| l.split_whitespace().map(|x| x.parse().unwrap()).collect()).collect())
}
/// the number of log domains that a state needs: the first ends at `fine` times the core's edge, where |X dphi/dX| > 1/4
fn need(sp: &Spec, g: &Grid, u: &[DD], fine: f64) -> usize {
    let st = stage(g, u);
    let c = (0..g.m).find(|i| (st.p[*i] * g.x[*i]).hi.abs() > 0.25).map_or(1.0, |i| g.x[i].hi);
    let lim = (c * fine).min(0.5).ln();
    (2..60).find(|i| sp.edge(*i).hi <= lim).unwrap()
}
fn split(v: &[DD]) -> (Vec<f64>, Vec<f64>) {
    (v.iter().map(|x| x.hi).collect(), v.iter().map(|x| x.lo).collect())
}
fn mvd(n: usize, m: usize, a: &(Vec<f64>, Vec<f64>), v: &[DD]) -> Vec<DD> {
    let v = split(v);
    let r = dd_matvec(n, m, (&a.0, &a.1), (&v.0, &v.1), false);
    r.0.iter().zip(&r.1).map(|(a, b)| DD { hi: *a, lo: *b }).collect()
}
type Rows = Vec<Vec<(usize, DD)>>;
fn carry(r: &Rows, u: &[DD], m1: usize) -> Vec<DD> {
    let mut o: Vec<DD> = r.iter().map(|w| w.iter().fold(multidouble::dd::DdAcc::zero(), |s, (i, c)| s.add_prod(u[*i], *c)).finish()).collect();
    o.extend_from_slice(&u[m1..]);
    o
}
/// one piece of the linear system: its matrix, its right side and its dependence on h
struct Lin {
    j: Vec<(Vec<f64>, Vec<f64>)>,
    gh: Vec<Vec<DD>>,
    lu: DDLu,
    ps: usize,
}
struct Clock {
    zero: f64,
    t: Vec<(f64, f64)>,
}
impl Clock {
    /// ln(T/R) at the clock s: T/R = int_0^inf exp(-x) 2/g(s + x) dx, the integrand repeating after h
    fn scale(&self, s: f64, h: f64) -> f64 {
        let n = self.t.len();
        let w = |x: f64| {
            let y = (s + x).rem_euclid(h) / h * n as f64;
            let i = (y.floor() as usize).min(n - 1);
            let (a, b) = (self.t[i].1, self.t[(i + 1) % n].1);
            a + (b - a) * (y - i as f64)
        };
        let m = 4000;
        let e = h / m as f64;
        let sum: f64 = (0..=m).map(|i| w(i as f64 * e) * (-(i as f64) * e).exp() * if i == 0 || i == m { 0.5 } else { 1.0 }).sum();
        (sum * e / (1.0 - (-h).exp())).ln()
    }
}
/// a solution on the grid g with its core moved by d in ln X: x -> x + d m(x/c) from the cone (x = 0) inward, where m goes
/// from 0 at the cone to 1 at x = c as z^3 (10 - 15 z + 6 z^2)
fn moved(g: &Grid, old: &Grid, u: &[DD], d: f64, c: f64) -> Vec<DD> {
    let (t, r, e) = (g.sp.x1 / g.sp.xs, g.sp.xs / c, d / g.sp.xs);
    let sum = t + e.abs() * (10.0 * (r * t).abs().powi(3) + 15.0 * (r * t).powi(4) + 6.0 * (r * t).abs().powi(5));
    assert!(sum <= 0.8, "predict refused: the shifted series would diverge (sum of absolute terms {sum:.3} > 0.8 at c {c}, d {d})");
    let (d, c) = (f(d), f(c));
    let to = |x: DD| {
        let z = x / c;
        x + if z.hi >= 1.0 { d } else { d * z * z * z * (f(10.0) - f(15.0) * z + f(6.0) * z * z) }
    };
    let mut o: Vec<DD> = (0..g.m - 1).map(|i| if i == 0 { u[0] } else { old.eval(u, to(g.x[i].ln()).exp()) }).collect();
    // the series: H(q(z)) with q the map above in units of xs
    let (k, xs) = (g.sp.k, f(g.sp.xs));
    let mut q = vec![DD::ZERO; k + 1];
    let r = xs / c;
    q[1] = DD::ONE;
    for (i, a) in [(3, 10.0), (4, -15.0), (5, 6.0)] {
        q[i] = d / xs * f(a) * r.powi(i as i32);
    }
    let mut s = vec![DD::ZERO; k + 1];
    for b in u[old.m - 1..].iter().rev() {
        s = flow::conv(&s, &q);
        s[0] = s[0] + *b;
    }
    o.extend(s);
    o
}
impl Sol {
    fn s(&self) -> usize {
        self.g.len()
    }
    fn maps(&self) -> Vec<Rows> {
        (0..self.s()).map(|j| self.g[j].to(&self.g[(j + 1) % self.s()])).collect()
    }
    fn residual(&self, maps: &[Rows], e: &[Vec<DD>]) -> Vec<Vec<DD>> {
        let s = self.s();
        (0..s)
            .map(|j| {
                let k = (j + 1) % s;
                let v = carry(&maps[j], &e[j], self.g[j].m - 1);
                v.iter().zip(&self.u[k]).map(|(a, b)| if k > 0 { *a - *b } else { *a + *b }).collect()
            })
            .collect()
    }
    fn ends(&self, fr: &mut Vec<Vec<f64>>, frozen: bool, rtol: f64) -> Option<Vec<Vec<DD>>> {
        let t = self.h / f(self.s() as f64);
        if !frozen {
            let r: Option<Vec<_>> = (0..self.s()).into_par_iter().map(|j| evolve(&self.g[j], &self.u[j], t.hi, rtol)).collect();
            *fr = r?.into_iter().map(|x| x.1).collect();
        }
        (0..self.s()).into_par_iter().map(|j| fixed(&self.g[j], &self.u[j], t, &fr[j])).collect()
    }
    fn phase(&self) -> Vec<DD> {
        let g = &self.g[0];
        let l: Vec<f64> = g.x.iter().map(|x| (x.hi + 0.02).ln()).collect();
        let r = stage(g, &self.u[0]).out;
        (0..g.mm)
            .map(|i| {
                if i >= g.m - 1 {
                    return DD::ZERO;
                }
                let (a, b) = (i.saturating_sub(1), i + 1);
                r[i] * f(l[b] - l[a])
            })
            .collect()
    }
    fn linear(&self, maps: &[Rows], e: &[Vec<DD>], fr: &[Vec<f64>]) -> Lin {
        let s = self.s();
        let t = self.h / f(s as f64);
        let r: Vec<_> = (0..s)
            .into_par_iter()
            .map(|j| {
                let (g, k) = (&self.g[j], (j + 1) % s);
                let (a, b) = jacobian(g, &self.u[j], t, &fr[j]);
                let (mm, m2) = (g.mm, self.g[k].mm);
                let (mut hi, mut lo) = (vec![0.0; m2 * mm], vec![0.0; m2 * mm]);
                for c in 0..mm {
                    let v: Vec<DD> = (0..mm).map(|i| DD { hi: a[i * mm + c], lo: b[i * mm + c] }).collect();
                    for (i, x) in carry(&maps[j], &v, g.m - 1).iter().enumerate() {
                        hi[i * mm + c] = x.hi;
                        lo[i * mm + c] = x.lo;
                    }
                }
                let d: Vec<DD> = stage(g, &e[j]).out.iter().map(|v| *v / f(s as f64)).collect();
                ((hi, lo), carry(&maps[j], &d, g.m - 1))
            })
            .collect();
        let (j, gh): (Vec<_>, Vec<_>) = r.into_iter().unzip();
        // the product of all pieces
        let m0 = self.g[0].mm;
        let mut p: Option<(Vec<f64>, Vec<f64>)> = None;
        let mut q = vec![DD::ZERO; m0];
        for k in 0..s {
            let (mm, m2) = (self.g[k].mm, self.g[(k + 1) % s].mm);
            p = Some(match p {
                None => j[0].clone(),
                Some(p) => dd_matmul(m2, mm, m0, (&j[k].0, &j[k].1), (&p.0, &p.1), false),
            });
            q = if k == 0 { gh[0].clone() } else { mvd(m2, mm, &j[k], &q).iter().zip(&gh[k]).map(|(a, b)| *a + *b).collect() };
        }
        let p = p.unwrap();
        let (n, c) = (m0 + 1, self.phase());
        let ld = n.next_multiple_of(8);
        let (mut hi, mut lo) = (vec![0.0; ld * n], vec![0.0; ld * n]);
        for a in 0..n {
            for b in 0..n {
                let v = match (a < m0, b < m0) {
                    (true, true) => DD { hi: p.0[a * m0 + b], lo: p.1[a * m0 + b] } + if a == b { DD::ONE } else { DD::ZERO },
                    (true, false) => q[a],
                    (false, true) => c[b],
                    _ => DD::ZERO,
                };
                hi[b * ld + a] = v.hi;
                lo[b * ld + a] = v.lo;
            }
        }
        let ps = m0;
        Lin { j, gh, lu: DDLu::factor(n, ld, hi, lo, true).expect("lu"), ps }
    }
    /// Newton's correction (per piece, and of h) for residuals r
    fn correct(&self, l: &Lin, r: &[Vec<DD>]) -> (Vec<Vec<DD>>, DD) {
        let s = self.s();
        let push = |v: &[DD], dh: DD, with: bool| -> Vec<Vec<DD>> {
            let mut out = vec![v.to_vec()];
            for k in 0..s {
                let (mm, m2) = (self.g[k].mm, self.g[(k + 1) % s].mm);
                let a = mvd(m2, mm, &l.j[k], &out[k]);
                out.push((0..m2).map(|i| a[i] + if with { l.gh[k][i] * dh } else { DD::ZERO } + r[k][i]).collect());
            }
            out
        };
        let t = push(&vec![DD::ZERO; l.ps], DD::ZERO, false);
        let mut b: Vec<DD> = t[s].iter().map(|v| -*v).collect();
        b.push(DD::ZERO);
        l.lu.solve(&mut b);
        let dh = b[l.ps];
        let mut d = push(&b[..l.ps], dh, true);
        d.truncate(s);
        (d, dh)
    }
    fn fit(&mut self, j: usize, fine: f64) -> usize {
        need(&self.sp, &self.g[j], &self.u[j], fine)
    }
    fn regrid(&mut self, fine: f64) -> bool {
        let mut ch = false;
        for j in 0..self.s() {
            let n = self.fit(j, fine);
            if n > self.g[j].j || n + 1 < self.g[j].j {
                let g = self.cache.get(&self.sp, self.dim, n);
                self.u[j] = g.take(&self.g[j], &self.u[j]);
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
        let mut c = Cache::default();
        let (mut g, mut u) = (Vec::new(), Vec::new());
        for _ in 0..n {
            let (j, mm) = (x() as usize, x() as usize);
            let q = c.get(&sp, dim, j);
            assert_eq!(q.mm, mm, "grid of the file");
            u.push((0..mm).map(|_| DD { hi: x(), lo: x() }).collect());
            g.push(q);
        }
        Sol { dim, h, sp, cache: c, g, u }
    }
    /// H at any clock s, from the piece before it
    fn at(&self, s: f64, rtol: f64) -> (Arc<Grid>, Vec<DD>) {
        let h = self.h.to_f64();
        let (k, q) = ((s / h).floor(), h / self.s() as f64);
        let t = s - k * h;
        let j = ((t / q + 1e-9).floor() as usize).min(self.s() - 1);
        let d = t - j as f64 * q;
        // a span too short to integrate is one straight step
        let u = if d > 1e-9 {
            evolve(&self.g[j], &self.u[j], d, rtol).expect("evolve").0
        } else {
            self.u[j].iter().zip(stage(&self.g[j], &self.u[j]).out).map(|(v, r)| *v + f(d) * r).collect()
        };
        (self.g[j].clone(), if k.rem_euclid(2.0) == 1.0 { u.iter().map(|v| -*v).collect() } else { u })
    }
    /// the shift d of the clock, found from the guess d, at which the solution is nearest to u at the points (a constant added to H
    /// changes nothing and is taken out), half the range of the difference there, and the solution at that shift on the grid g
    fn near(&self, g: &Arc<Grid>, u: &[DD], clock: f64, mut d: f64) -> (f64, f64, Vec<DD>) {
        let m = g.m - 1;
        let mut it = 0;
        loop {
            let (gr, r) = self.at(clock + d, 1e-14);
            let r = if gr.j == g.j { r } else { g.take(&gr, &r) };
            let e: Vec<f64> = (0..m).map(|i| (u[i] - r[i]).hi).collect();
            let rate: Vec<f64> = stage(g, &r).out[..m].iter().map(|v| v.hi).collect();
            let mean = |v: &[f64]| v.iter().sum::<f64>() / m as f64;
            let (a, b) = (mean(&e), mean(&rate));
            let (num, den) = (0..m).fold((0.0, 0.0), |(n, q), i| (n + (e[i] - a) * (rate[i] - b), q + (rate[i] - b).powi(2)));
            let step = (num / den).clamp(-0.3, 0.3);
            it += 1;
            let (lo, hi) = e.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| (l.min(*v), h.max(*v)));
            // a step that would move the solution by less than a millionth of the distance is not taken
            let fine = step.abs() * rate.iter().fold(0.0f64, |m, v| m.max(v.abs())) <= 1e-6 * (hi - lo);
            if fine || it == 6 {
                return (d, (hi - lo) / 2.0, r);
            }
            d += step;
        }
    }
    /// the clock at which the field's rate at the center goes through zero upward, as a share of h in [0, 2)
    fn reversal(&self) -> f64 {
        let (n, h) = (4 * self.s(), self.h.to_f64());
        let r = |s: f64| {
            let (g, u) = self.at(s, 1e-8);
            stage(&g, &u).p[0].hi
        };
        let v: Vec<f64> = (0..n).into_par_iter().map(|i| r(i as f64 * h / n as f64)).collect();
        let next = |i: usize| if i + 1 < n { v[i + 1] } else { -v[0] };
        let i = (0..n).find(|i| v[*i] * next(*i) <= 0.0).expect("no reversal at the center");
        let up = next(i) > v[i];
        let (mut a, mut b) = (i as f64 * h / n as f64, (i + 1) as f64 * h / n as f64);
        for _ in 0..30 {
            let c = (a + b) / 2.0;
            if (r(c) > 0.0) == up {
                b = c
            } else {
                a = c
            }
        }
        a / h + if up { 0.0 } else { 1.0 }
    }
    /// the reversal's clock and 2/g(cone) along the half period
    fn clock(&self) -> Clock {
        let (h, q) = (self.h.to_f64(), self.h.to_f64() / self.s() as f64);
        let t: Vec<Vec<(f64, f64)>> = (0..self.s())
            .into_par_iter()
            .map(|j| {
                let (mut y, mut o) = (self.u[j].clone(), Vec::new());
                for i in 0..8 {
                    o.push((j as f64 * q + i as f64 * q / 8.0, 2.0 / stage(&self.g[j], &y).g1.hi));
                    y = evolve(&self.g[j], &y, q / 8.0, 1e-8).expect("evolve").0;
                }
                o
            })
            .collect();
        Clock { zero: self.reversal() * h, t: t.concat() }
    }
    /// the same function on another grid and another number of pieces
    fn turn(&self, sp: Spec, dim: DD, h: DD, s: usize, fine: f64, rtol: f64) -> Sol {
        let (s0, t0) = (self.s(), self.h.to_f64());
        let at: Vec<(Arc<Grid>, Vec<DD>)> = (0..s)
            .into_par_iter()
            .map(|j| {
                let c = j as f64 / s as f64 * s0 as f64;
                let q = (c + 1e-9).floor() as usize;
                let g = self.g[q].clone();
                let u = if c - q as f64 > 1e-9 { evolve(&g, &self.u[q], (c - q as f64) * t0 / s0 as f64, rtol).expect("evolve").0 } else { self.u[q].clone() };
                (g, u)
            })
            .collect();
        let mut o = Sol { dim, h, sp, cache: Cache::default(), g: Vec::new(), u: Vec::new() };
        for (g, u) in &at {
            let c = o.cache.get(&sp, dim, 14);
            o.u.push(c.take(g, u));
            o.g.push(c);
        }
        for j in 0..s {
            let n = o.fit(j, fine);
            let g = o.cache.get(&sp, dim, n);
            o.u[j] = g.take(&at[j].0, &at[j].1);
            o.g[j] = g;
        }
        o
    }
    fn newton(&mut self, it: usize, rtol: f64, fine: f64, freeze: f64, tol: f64, max: f64, keep: Option<&str>) -> bool {
        let mut fr = Vec::new();
        let mut maps = self.maps();
        let mut e = self.ends(&mut fr, false, rtol).expect("the start cannot be evolved");
        let mut r = self.residual(&maps, &e);
        let nrm = |r: &[Vec<DD>]| r.iter().map(|v| big(v)).fold(0.0, f64::max);
        let mut frozen = false;
        for i in 0..it {
            let t0 = Instant::now();
            let parts = |r: &[Vec<DD>]| {
                let s = self.s();
                let m = |k: usize| self.g[(k + 1) % s].m - 1;
                ((0..s).map(|k| big(&r[k][..m(k)])).fold(0.0, f64::max), (0..s).map(|k| big(&r[k][m(k)..])).fold(0.0, f64::max))
            };
            let (n0, np) = (nrm(&r), parts(&r));
            let l = self.linear(&maps, &e, &fr);
            let (d, dh) = self.correct(&l, &r);
            let size = nrm(&d).max(dh.hi.abs());
            if std::env::var("FLOW_WHERE").is_ok() {
                let top = |v: &[DD], g: &Grid| {
                    let i = (0..v.len()).max_by(|a, b| v[*a].hi.abs().total_cmp(&v[*b].hi.abs())).unwrap();
                    if i < g.m - 1 { format!("{:.0e}@{:.2}", v[i].hi.abs(), g.x[i].hi.max(1e-9).ln()) } else { format!("{:.0e}@b{}", v[i].hi.abs(), i + 1 - g.m) }
                };
                let s = self.s();
                println!("    residual {}", (0..s).map(|k| top(&r[k], &self.g[(k + 1) % s])).collect::<Vec<_>>().join(" "));
                println!("    step     {}", (0..s).map(|k| top(&d[k], &self.g[k])).collect::<Vec<_>>().join(" "));
                let jm = |k: usize| l.j[k].0.iter().fold(0.0f64, |a, v| a.max(v.abs()));
                println!("    largest entry of each piece {}", (0..s).map(|k| format!("{:.0e}", jm(k))).collect::<Vec<_>>().join(" "));
            }
            let mut lam = (max / size).min(1.0);
            let (u0, h0) = (self.u.clone(), self.h);
            let (mut n2, mut x2, mut dh2) = (f64::INFINITY, f64::INFINITY, 0.0);
            for _ in 0..9 {
                for j in 0..self.s() {
                    self.u[j] = u0[j].iter().zip(&d[j]).map(|(a, b)| *a + *b * f(lam)).collect();
                }
                self.h = h0 + dh * f(lam);
                if let Some(q) = self.ends(&mut fr, frozen, rtol) {
                    e = q;
                    r = self.residual(&maps, &e);
                    n2 = nrm(&r);
                    let (d2, h2) = self.correct(&l, &r);
                    x2 = nrm(&d2).max(h2.hi.abs()) / size;
                    dh2 = h2.hi;
                }
                if std::env::var("FLOW_WHERE").is_ok() {
                    println!("      step {lam:.4}: residual {n2:.3e} next step/step {x2:.4} dh {dh2:+.3e}");
                }
                if x2 < 1.0 - 0.5 * lam {
                    break;
                }
                lam /= 2.0;
            }
            println!(
                "  it {i} residual {n0:.2e} (points {:.1e} series {:.1e}) -> {n2:.2e} step {lam:.3} of {size:.2e} dh {:+.3e} period {} next {:.1e} dh {dh2:+.1e}  steps {} {:.0} s{}",
                np.0, np.1, dh.hi, (self.h * f(2.0)).to_sci(20), x2 * size, fr.iter().map(|v| v.len()).sum::<usize>(), t0.elapsed().as_secs_f64(),
                if frozen { " frozen" } else { "" }
            );
            // near the solution further corrections with the same matrix, as long as each is 20 times smaller than the last
            let mut left = x2 * size;
            while frozen && lam == 1.0 && left >= tol {
                let (d, dh) = self.correct(&l, &r);
                for j in 0..self.s() {
                    self.u[j] = self.u[j].iter().zip(&d[j]).map(|(a, b)| *a + *b).collect();
                }
                self.h = self.h + dh;
                e = self.ends(&mut fr, true, rtol).expect("evolve");
                r = self.residual(&maps, &e);
                let (d2, h2) = self.correct(&l, &r);
                let now = nrm(&d2).max(h2.hi.abs());
                println!("       same matrix: residual {:.2e} period {} next {now:.1e}", nrm(&r), (self.h * f(2.0)).to_sci(20));
                let good = now < 0.05 * left;
                (left, x2) = (now, now / size);
                if !good {
                    break;
                }
            }
            if let Some(p) = keep {
                self.save(p);
                save_fr(&format!("{p}.fr"), &fr);
            }
            if left < tol && lam == 1.0 {
                return true;
            }
            if x2 >= 1.0 {
                return false;
            }
            if x2 * size < freeze {
                // the grids and time steps stay from here on
                frozen = true;
            } else if self.regrid(fine) {
                maps = self.maps();
                frozen = false;
                e = self.ends(&mut fr, false, rtol).expect("evolve");
                r = self.residual(&maps, &e);
            }
        }
        false
    }
}
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let kw: HashMap<&str, &str> = a.iter().filter_map(|s| s.split_once('=')).collect();
    let num = |k: &str, d: f64| kw.get(k).map_or(d, |v| v.parse().unwrap());
    let int = |k: &str, d: usize| kw.get(k).map_or(d, |v| v.parse().unwrap());
    CFL.set(num("cfl", 5.0)).unwrap();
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
    let base = Spec { n0: 20, nn: 24, nf: 18, jn: 4, wn: 0.3, wf: 0.4, x1: 0.2, xs: 0.4, k: 50 };
    match a[0].as_str() {
        "solve" => {
            let s = Sol::load(&a[1]);
            let dim = kw.get("d").map_or(s.dim, |d| DD::parse(d).unwrap() - f(2.0));
            let h = kw.get("h").map_or(s.h, |v| DD::parse(v).unwrap()) + f(num("dh", 0.0));
            let (sp, fine, rtol) = (spec(s.sp), num("fine", 0.45), num("rtol", 1e-14));
            let t = Instant::now();
            let mut p = s.turn(sp, dim, h, int("pieces", s.s()), fine, rtol);
            println!("{} D {} start period {} pieces {} {:?} rtol {rtol:e} cfl {} fine {fine} unknowns {:?}", a[1], (dim + f(2.0)).hi, (h * f(2.0)).to_sci(20), p.s(), sp, CFL.get().unwrap(), p.g.iter().map(|g| g.mm).collect::<Vec<_>>());
            let ok = p.newton(int("it", 10), rtol, fine, num("freeze", 1e-4), num("tol", 1e-17), num("max", 0.3), Some(&a[2]));
            println!("{} D {} period {} {} {:.0} s", if ok { "SOLVED" } else { "NOT SOLVED" }, (dim + f(2.0)).hi, (p.h * f(2.0)).to_sci(24), a[2], t.elapsed().as_secs_f64());
            std::process::exit(!ok as i32);
        }
        "predict" => {
            // the polynomial in D through solved states (or, with d=, the line through two at a period p=)
            let s: Vec<Sol> = a[2..].iter().filter(|v| !v.contains('=')).map(|v| Sol::load(v)).collect();
            let (x, at): (Vec<DD>, DD) = match (kw.get("d"), kw.get("p")) {
                (Some(d), None) => (s.iter().map(|s| s.dim).collect(), DD::parse(d).unwrap() - f(2.0)),
                (None, Some(p)) => (s.iter().map(|s| s.h).collect(), DD::parse(p).unwrap() / f(2.0)),
                _ => panic!("predict OUT FILES d=D or p=PERIOD"),
            };
            let w: Vec<DD> = (0..x.len()).map(|i| (0..x.len()).filter(|j| *j != i).fold(DD::ONE, |c, j| c * (at - x[j]) / (x[i] - x[j]))).collect();
            let mut o = Sol::load(a[2..].iter().find(|v| !v.contains('=')).unwrap());
            let mix = |v: Vec<DD>| v.iter().zip(&w).fold(DD::ZERO, |s, (a, b)| s + *a * *b);
            o.h = mix(s.iter().map(|s| s.h).collect());
            o.dim = mix(s.iter().map(|s| s.dim).collect());
            o.cache = Cache::default();
            o.g.clear();
            o.u.clear();
            let (ht, np) = (o.h.to_f64(), s[0].s());
            let clocks: Vec<Clock> = s.iter().map(|s| s.clock()).collect();
            let share = clocks[0].zero / s[0].h.to_f64();
            for j in 0..np {
                // the same clock from the reversal, and the same place between the core and the cone
                let t = (j as f64 / np as f64 - share) * ht;
                let k = (t / ht + 0.5).floor();
                let t = t - k * ht;
                let q: Vec<_> = (0..s.len())
                    .into_par_iter()
                    .map(|i| {
                        let h = s[i].h.to_f64();
                        let c = clocks[i].zero + t + (h - ht) * 0.5 * (2.0 * t / ht).powi(3);
                        let (g, u) = s[i].at(c, 1e-13);
                        (g, u, clocks[i].scale(c, h))
                    })
                    .collect();
                let th = mix(q.iter().map(|q| f(q.2)).collect()).to_f64();
                let n = q.iter().map(|q| q.0.j).max().unwrap() + 1;
                let g = o.cache.get(&o.sp, o.dim, n);
                let sign = if k.rem_euclid(2.0) == 1.0 { -DD::ONE } else { DD::ONE };
                let us: Vec<Vec<DD>> = q.par_iter().map(|q| moved(&g, &q.0, &q.1, q.2 - th, th.min(num("cmin", -1.0)))).collect();
                o.u.push((0..g.mm).map(|i| mix(us.iter().map(|u| u[i]).collect()) * sign).collect());
                o.g.push(g);
            }
            println!("start at D {} period {}", (o.dim + f(2.0)).hi, (o.h * f(2.0)).to_sci(16));
            o.save(&a[1]);
        }
        "track" => {
            // clock s, R = exp(-s), dphi/dX at the center, du/ds R^-1 = 2/g1, q^2 on the cone, for each step
            let s = Sol::load(&a[1]);
            let q = s.h.to_f64() / s.s() as f64;
            for j in 0..s.s() {
                let (mut y, mut t) = (s.u[j].clone(), j as f64 * q);
                let (_, fr) = evolve(&s.g[j], &y, q, num("rtol", 1e-12)).unwrap();
                for w in fr {
                    let st = stage(&s.g[j], &y);
                    let q2 = (s.dim - DD::ONE) * (st.gs1 / st.g1 - DD::ONE);
                    println!("{t:e} {:e} {:e} {:e}", st.p[0].hi, st.g1.hi, q2.hi);
                    y = step(&s.g[j], &y, None, f(w * q), false).0;
                    t += w * q;
                }
            }
        }
        "constraint" => {
            // the unused field equation: largest residual per domain (rows, from the cone inward) over all pieces, then at the seams
            let s = Sol::load(&a[1]);
            let r: Vec<Vec<(f64, f64)>> = s.g.par_iter().zip(&s.u).map(|(g, u)| flow::constraint(g, u)).collect();
            let edge: Vec<f64> = (0..60).map(|i| s.sp.edge(i).hi).collect();
            let mut top = vec![0.0f64; 62];
            for (x, v) in r.iter().flatten() {
                let i = if *x > edge[0] + 1e-12 { 0 } else { 1 + (0..59).find(|i| *x > edge[i + 1] - 1e-12).unwrap() };
                top[i] = top[i].max(v.abs());
            }
            let j = s.g.iter().map(|g| g.j).max().unwrap();
            println!("ln X  largest residual\nseries {:.1e}", top[0]);
            for i in 0..=j {
                println!("{:.1} to {:.1} {:.1e}", edge[i + 1], edge[i], top[i + 1]);
            }
            println!("largest over all {:.2e}, for ln X > -1.5 {:.2e}", top.iter().fold(0.0, |a: f64, v| a.max(*v)), (0..=j).filter(|i| *i == 0 || edge[*i] > -1.45).map(|i| top[i]).fold(0.0, f64::max));
        }
        "grid" => {
            let (sp, d) = (spec(base), DD::parse(kw["d"]).unwrap() - f(2.0));
            let g = Cache::default().get(&sp, d, int("j", 14));
            println!("{} {} {} {} {:e} {:e} {:e} {:e} {}\n{} {}", sp.n0, sp.nn, sp.nf, sp.jn, sp.wn, sp.wf, sp.x1, sp.xs, sp.k, g.j, g.mm);
            for x in &g.x[..g.m - 1] {
                println!("{:e}", x.hi);
            }
        }
        "lin" => {
            let s = Sol::load(&a[1]);
            let (mut w1, mut w2) = (0.0f64, 0.0f64);
            for (g, u) in s.g.iter().zip(&s.u) {
                let v: Vec<DD> = (0..g.mm).map(|i| f(((i * 7919 + 13) % 101) as f64 / 101.0 - 0.5) * if i >= g.m - 1 { f(0.5f64.powi((i + 1 - g.m) as i32)) } else { DD::ONE }).collect();
                let at = |e: f64| stage(g, &u.iter().zip(&v).map(|(a, b)| *a + *b * f(e)).collect::<Vec<_>>()).out;
                let e = 1e-10;
                let (p, q, st) = (at(e), at(-e), stage(g, u));
                let z: Vec<DV> = v.iter().map(|v| DV::splat(*v)).collect();
                let mut o = vec![DV::zero(); g.mm];
                tangent(g, &st, &z, 1, &mut o);
                for i in 0..g.mm {
                    w1 = w1.max(((p[i] - q[i]) / f(2.0 * e) - o[i].lane(3)).hi.abs());
                    w2 = w2.max(o[i].lane(3).hi.abs());
                }
            }
            println!("largest difference {w1:.2e} of {w2:.2e}");
            std::process::exit((w1 > 1e-12 * w2) as i32);
        }
        "polish" => {
            // Newton with frozen steps (IN.fr, each step cut into `refine`), until the correction is below tol or stops shrinking
            let mut s = Sol::load(&a[1]);
            let rtol = num("rtol", 1e-14);
            let k = int("refine", 1);
            let mut fr = load_fr(&format!("{}.fr", a[1])).unwrap_or_else(|| {
                println!("no {}.fr: steps from the adaptive rule at the stored state", a[1]);
                let mut fr = Vec::new();
                s.ends(&mut fr, false, rtol).expect("evolve");
                fr
            });
            fr = fr.iter().map(|v| v.iter().flat_map(|x| std::iter::repeat(x / k as f64).take(k)).collect()).collect();
            let maps = s.maps();
            let (tol, mut last) = (num("tol", 1e-30), f64::INFINITY);
            for i in 0..int("it", 6) {
                let t0 = Instant::now();
                let e = s.ends(&mut fr, true, rtol).expect("evolve");
                let r = s.residual(&maps, &e);
                let rn = r.iter().map(|v| big(v)).fold(0.0, f64::max);
                let l = s.linear(&maps, &e, &fr);
                let (d, dh) = s.correct(&l, &r);
                let size = d.iter().map(|v| big(v)).fold(0.0, f64::max).max(dh.hi.abs());
                for j in 0..s.s() {
                    s.u[j] = s.u[j].iter().zip(&d[j]).map(|(a, b)| *a + *b).collect();
                }
                s.h = s.h + dh;
                println!("  it {i} residual {rn:.3e} step {size:.3e} dh {:+.3e} period {} {:.0} s", dh.hi, (s.h * f(2.0)).to_sci(30), t0.elapsed().as_secs_f64());
                s.save(&a[2]);
                save_fr(&format!("{}.fr", a[2]), &fr);
                if size < tol || size > 0.5 * last {
                    break;
                }
                last = size;
            }
            let e = s.ends(&mut fr, true, rtol).expect("evolve");
            let rn = s.residual(&maps, &e).iter().map(|v| big(v)).fold(0.0, f64::max);
            println!("final residual {rn:.3e} period {}", (s.h * f(2.0)).to_sci(30));
            std::process::exit((rn > 1e3 * tol) as i32);
        }
        "modes" => {
            // M = -P, the half-period map of piece 0 with the sign of the return: a mode grows as its eigenvalue
            let s = Sol::load(&a[1]);
            let fr = load_fr(&format!("{}.fr", a[1])).expect("no .fr file");
            let maps = s.maps();
            let e = s.ends(&mut fr.clone(), true, num("rtol", 1e-14)).expect("evolve");
            let l = s.linear(&maps, &e, &fr);
            let (sn, m0) = (s.s(), s.g[0].mm);
            let pieces = int("pieces", 0) == 1;
            let mut p: Option<(Vec<f64>, Vec<f64>)> = None;
            for k in 0..sn {
                let (mm, m2) = (s.g[k].mm, s.g[(k + 1) % sn].mm);
                if pieces {
                    let bytes: Vec<u8> = l.j[k].0.iter().zip(&l.j[k].1).flat_map(|(a, b)| (a + b).to_le_bytes()).collect();
                    std::fs::write(format!("{}.j{k}", a[2]), bytes).unwrap();
                }
                p = Some(match p {
                    None => l.j[0].clone(),
                    Some(p) => dd_matmul(m2, mm, m0, (&l.j[k].0, &l.j[k].1), (&p.0, &p.1), false),
                });
            }
            let p = p.unwrap();
            let bytes: Vec<u8> = p.0.iter().chain(&p.1).flat_map(|x| (-x).to_le_bytes()).collect();
            std::fs::write(&a[2], bytes).unwrap();
            println!("wrote {m0} x {m0} hi then lo to {}", a[2]);
        }
        "run" => {
            // the field from piece 0 plus sum coef[k] vec[k], along the frozen steps of the solution, piece after piece
            let mut s = Sol::load(&a[1]);
            let fr0 = load_fr(kw.get("fr").map_or(format!("{}.fr", a[1]), |v| v.to_string()).as_str()).expect("no .fr file");
            let k = int("refine", 1);
            let fr: Vec<Vec<f64>> = fr0.iter().map(|v| v.iter().flat_map(|x| std::iter::repeat(x / k as f64).take(k)).collect()).collect();
            let (sn, smax, thr, fine) = (s.s(), num("smax", 40.0), num("thr", 0.05), num("fine", 0.45));
            let t = s.h / f(sn as f64);
            let coef: Vec<DD> = kw.get("coef").map_or(Vec::new(), |c| c.split(',').map(|x| DD::parse(x).unwrap()).collect());
            let raw = kw.get("vec").map_or(Vec::new(), |p| std::fs::read(p).unwrap());
            let mm0 = s.g[0].mm;
            assert_eq!(raw.len(), 8 * mm0 * coef.len(), "vec: one vector of {mm0} f64 per coefficient");
            let mut u = s.u[0].clone();
            for (c, v) in coef.iter().zip(raw.chunks(8 * mm0)) {
                for (i, x) in v.chunks(8).enumerate() {
                    u[i] = u[i] + *c * f(f64::from_le_bytes(x.try_into().unwrap()));
                }
            }
            let lvec: Vec<f64> = kw.get("lvec").map_or(Vec::new(), |p| std::fs::read(p).unwrap().chunks(8).map(|x| f64::from_le_bytes(x.try_into().unwrap())).collect());
            let theta = num("theta", 1e-2);
            let thetad = num("thetad", 0.3);
            let nmin = num("nmin", 1.0) as usize;
            // the piece of each half period at whose start the amplitudes are read, with left vectors that belong to it
            let at = int("at", 0);
            let read = kw.get("read").map(|v| v.parse::<usize>().expect("read"));
            let nvec: Vec<f64> = kw.get("nvec").map_or(Vec::new(), |p| std::fs::read(p).unwrap().chunks(8).map(|x| f64::from_le_bytes(x.try_into().unwrap())).collect());
            let mut g = s.g[0].clone();
            let mut out: Option<[std::io::BufWriter<std::fs::File>; 3]> = kw.get("out").map(|p| {
                ["rec", "dev", "states"].map(|e| std::io::BufWriter::new(std::fs::File::create(format!("{p}.{e}")).unwrap()))
            });
            let (mut clock, mut quiet, mut minf_all, mut nstep, mut wraps) = (0.0f64, 0.0f64, f64::INFINITY, 0usize, 0usize);
            // the frame: drift e of the cone, planted for s < plant_s, then set at each reversal of the field at the center by
            // e = gain (ln(R/g) - ln c), R the cone's radius and g the central proper time since the last reversal, or at each
            // half period e = sgain times the amplitude of mode sidx in lvec (the shift-like one)
            let qmax = num("qmax", 0.3);
            BIGMAX.store(num("bigmax", 1e3).to_bits(), std::sync::atomic::Ordering::Relaxed);
            let (lnc, gain, emax, refit_from, kick) = (num("lnc", 0.0), num("gain", 0.0), num("emax", 0.08), int("refit_from", 1), num("kick", 0.0));
            let (sgain, sidx, sfrom) = (num("sgain", 0.0), int("sidx", 1), int("sfrom", 1));
            // phase-free refit on y at each reversal, from the second on: y is the shift amplitude of the orbit the extrema
            // of H(0) sit on (within ytol of yext, or of yext2 with the constant ylnc2 of the second orbit) twice running,
            // and e = -ymu y / yb takes it out; with the extrema on neither, e is 0
            let (ygain, ymu, yb, yext, ytol) = (num("ygain", 0.0), num("ymu", 2.3185), num("yb", -1.794), num("yext", 0.0), num("ytol", 0.02));
            let yforce1 = num("yforce1", 0.0) != 0.0;
            let (yext2, ylnc2, ymu2, yb2) = (num("yext2", 0.0), num("ylnc2", 0.0), num("ymu2", 2.2065), num("yb2", -2.0747));
            let (plant_e, plant_s) = kw.get("plant").map_or((0.0, 0.0), |v| {
                let (a, b) = v.split_once(':').expect("plant=E:S");
                (a.parse::<f64>().unwrap(), b.parse::<f64>().unwrap())
            });
            let mut e = if plant_s > 0.0 { plant_e } else { 0.0 };
            set_drift(e);
            let mut ys = (f64::NAN, 0.0f64, 0usize, 0usize);
            let (mut tau, mut tau_rev, mut rho_prev, mut p_prev, mut clock_prev, mut nrev) = (0.0f64, 0.0f64, f64::NAN, f64::NAN, 0.0f64, 0usize);
            let mut rev = kw.get("out").map(|p| std::io::BufWriter::new(std::fs::File::create(format!("{p}.rev")).unwrap()));
            let mut tauf = kw.get("out").map(|p| std::io::BufWriter::new(std::fs::File::create(format!("{p}.tau")).unwrap()));
            let mut outcome = "open";
            let (mut refined_pieces, mut label) = (0usize, String::new());
            let (phase, mut shift) = (int("phase", 0), 0.0f64);
            let mut near = kw.get("out").filter(|_| phase > 0).map(|p| std::io::BufWriter::new(std::fs::File::create(format!("{p}.phase")).unwrap()));
            let t0 = Instant::now();
            if let Some(w) = near.as_mut() {
                let (d, dist, _) = s.near(&g, &u, 0.0, 0.0);
                let (lo, hi) = (0..g.m - 1).map(|i| (u[i] - s.u[0][i]).hi).fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| (l.min(v), h.max(v)));
                shift = d;
                let _ = writeln!(w, "0.0 0 {d:e} {dist:e} {:e}", (hi - lo) / 2.0);
            }
            'run: loop {
                for j in 0..sn {
                    if j == 0 {
                        if let Some([_, _, st]) = out.as_mut() {
                            let _ = writeln!(st, "{clock:?} {} {} {}", g.j, g.mm, u.iter().map(|v| format!("{:?} {:?}", v.hi, v.lo)).collect::<Vec<_>>().join(" "));
                        }
                    }
                    let n = need(&s.sp, &g, &u, fine);
                    if n > g.j || n + 1 < g.j {
                        if kw.contains_key("trace") {
                            eprintln!("regrid at clock {clock:.6} piece {j}: grid {} to {n} (stored {})", g.j, s.g[j].j);
                        }
                        let g2 = s.cache.get(&s.sp, s.dim, n);
                        u = g2.take(&g, &u);
                        g = g2;
                    }
                    if let Some(m) = read {
                        // the run's clock whose nearest point of the solution is piece m's start
                        let tau = m as f64 * t.hi;
                        let onward = |u: &[DD], s: f64| {
                            let k = (s / t.hi).ceil().max(1.0) as usize;
                            (0..k).try_fold(u.to_vec(), |w, _| fixed(&g, &w, f(s / k as f64), &fr[j]))
                        };
                        if clock + shift > tau - 3.0 * t.hi {
                            let (mut d, _, _) = s.near(&g, &u, clock, shift);
                            shift = d;
                            if tau - d - clock < 1.25 * t.hi {
                                let (mut dist, mut left, mut v) = (0.0, tau - d - clock, u.clone());
                                for _ in 0..4 {
                                    if left <= 0.0 {
                                        outcome = "passed";
                                        break 'run;
                                    }
                                    let Some(w) = onward(&u, left) else {
                                        outcome = "blowup";
                                        break 'run;
                                    };
                                    v = w;
                                    let y = s.near(&g, &v, clock + left, d);
                                    (d, dist, left) = (y.0, y.1, tau - y.0 - clock);
                                }
                                let (mj, n) = (m % sn, m / sn);
                                let gm = &s.g[mj];
                                let sg = if n % 2 == 1 { -DD::ONE } else { DD::ONE };
                                let mut vm = if g.j == gm.j { v } else { gm.take(&g, &v) };
                                if !nvec.is_empty() {
                                    // the clock at which the difference has no part along the solution's motion, by the left vector of the motion
                                    let dot = |x: &[DD]| (0..gm.mm).fold(DD::ZERO, |a, i| a + f(nvec[i]) * x[i]).hi;
                                    let stored: Vec<DD> = s.u[mj].iter().map(|x| sg * *x).collect();
                                    let speed = dot(&stage(gm, &stored).out);
                                    let mut end = tau - d - clock;
                                    for _ in 0..5 {
                                        let diff: Vec<DD> = vm.iter().zip(&stored).map(|(a, b)| *a - *b).collect();
                                        end -= dot(&diff) / speed;
                                        if end <= 0.0 {
                                            outcome = "passed";
                                            break 'run;
                                        }
                                        let Some(w) = onward(&u, end) else {
                                            outcome = "blowup";
                                            break 'run;
                                        };
                                        vm = if g.j == gm.j { w } else { gm.take(&g, &w) };
                                    }
                                    d = tau - clock - end;
                                    let r = vm.iter().zip(&stored).take(gm.m - 1).map(|(a, b)| (*a - *b).hi);
                                    let (lo, hi) = r.fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| (l.min(v), h.max(v)));
                                    dist = (hi - lo) / 2.0;
                                }
                                let ck: Vec<String> = (0..lvec.len() / gm.mm)
                                    .map(|k| (0..gm.mm).fold(DD::ZERO, |a, i| a + f(lvec[k * gm.mm + i]) * (vm[i] - sg * s.u[mj][i])))
                                    .map(|c| format!("{:e}", c.hi))
                                    .collect();
                                if let Some(w) = near.as_mut() {
                                    let _ = writeln!(w, "read {m} {:?} {d:e} {dist:e} {}", tau - d, ck.join(" "));
                                }
                                outcome = "read";
                                break 'run;
                            }
                        }
                    }
                    let (u_s, clock_s, quiet_s, n_s, mf_s) = (u.clone(), clock, quiet, nstep, minf_all);
                    let fs_s = (tau, tau_rev, rho_prev, p_prev, clock_prev, nrev, e, ys);
                    let (mut kk, mut buf, mut stop) = (1usize, String::new(), None);
                    let (mut revbuf, mut taubuf) = (String::new(), String::new());
                    loop {
                        let fine_fr: Vec<f64> = fr[j].iter().flat_map(|x| std::iter::repeat(x / kk as f64).take(kk)).collect();
                        let mut fail = false;
                        for dt in cut(t, &fine_fr) {
                            u = step(&g, &u, None, dt, false).0;
                            if !(big(&u) < bigmax()) {
                                fail = true;
                                break;
                            }
                            clock += dt.hi;
                            nstep += 1;
                            let st = stage(&g, &u);
                            let minf = (0..g.m).map(|i| (st.gb[i] / st.g[i]).hi).fold(f64::INFINITY, f64::min);
                            minf_all = minf_all.min(minf);
                            let core = (0..g.m).find(|i| (st.p[*i] * g.x[*i]).hi.abs() > 0.25).map_or(1.0, |i| g.x[i].hi);
                            let rho = st.g[0].hi * (-clock).exp() / (st.g1.hi * (1.0 + e));
                            let tau_new = if rho_prev.is_nan() { tau + rho * dt.hi } else { tau + 0.5 * (rho + rho_prev) * dt.hi };
                            let p0 = st.p[0].hi;
                            if !p_prev.is_nan() && p_prev * p0 < 0.0 {
                                let w = p_prev / (p_prev - p0);
                                let (s_n, t_n) = (clock_prev + w * dt.hi, tau + w * (tau_new - tau));
                                nrev += 1;
                                let gn = t_n - tau_rev;
                                let y = -s_n - gn.ln() - lnc;
                                tau_rev = t_n;
                                if kick != 0.0 && (nrev == refit_from || nrev == refit_from + 1) {
                                    e = if nrev == refit_from { kick } else { 0.0 };
                                    set_drift(e);
                                }
                                if gain != 0.0 && nrev >= refit_from && clock > plant_s {
                                    e = (gain * y).clamp(-emax, emax);
                                    if grid::mutate("gain") {
                                        e = -e;
                                    }
                                    set_drift(e);
                                }
                                if ygain != 0.0 && clock > plant_s {
                                    let (mut h1, mut h2) = (ys.2, ys.3);
                                    let hit = |x: f64| x > 0.0 && (u[0].hi.abs() - x).abs() <= ytol * x;
                                    h1 = if hit(yext) { h1 + 1 } else { 0 };
                                    h2 = if hit(yext2) { h2 + 1 } else { 0 };
                                    // orbit 2 is tried first when both hit; with neither, the drift is taken off
                                    let (on, a, mu, b) = if nrev < 2 { (false, 0.0, 1.0, 1.0) } else if h2 >= 2 { (true, y + lnc - ylnc2, ymu2, yb2) } else { (h1 >= 2 || yforce1, y, ymu, yb) };
                                    e = if on { (-ygain * mu * a / b).clamp(-emax, emax) } else { 0.0 };
                                    if grid::mutate("gain") {
                                        e = -e;
                                    }
                                    set_drift(e);
                                    ys = (y, e, h1, h2);
                                }
                                let _ = writeln!(revbuf, "{nrev} {s_n:?} {t_n:?} {gn:?} {y:e} {e:e}");
                            }
                            if plant_s > 0.0 && clock_prev < plant_s && clock >= plant_s {
                                e = 0.0;
                                set_drift(e);
                            }
                            (tau, rho_prev, p_prev, clock_prev) = (tau_new, rho, p0, clock);
                            let _ = writeln!(taubuf, "{clock:?} {tau:?} {:?} {e:e}", u[0].hi);
                            if out.is_some() {
                                let _ = writeln!(buf, "{clock:?} {rho:e} {:?} {minf:e} {core:e} {} {:e}", u[0].hi, g.j, st.p[0].hi);
                            }
                            quiet = if core >= 1.0 && minf > 0.8 { quiet + dt.hi } else { 0.0 };
                            let horizon = if grid::mutate("sign") { minf > thr } else { minf < thr };
                            if horizon {
                                stop = Some("horizon");
                            } else if quiet > qmax {
                                stop = Some("dispersal");
                            }
                            if stop.is_some() || clock >= smax {
                                break;
                            }
                        }
                        if !fail {
                            break;
                        }
                        if kk >= 64 {
                            let i = (0..u.len()).max_by(|a, b| u[*a].hi.abs().total_cmp(&u[*b].hi.abs())).unwrap();
                            eprintln!("blowup at clock {clock:.6}: piece {j} grid {} entry {i} of {} ({} points) value {:e}, H(0) {:e}", g.j, g.mm, g.m, u[i].hi, u[0].hi);
                            stop = Some("blowup");
                            break;
                        }
                        kk *= 2;
                        if kw.contains_key("trace") {
                            eprintln!("retry at clock {clock:.6} piece {j}: steps split {kk}");
                        }
                        (u, clock, quiet, nstep, minf_all) = (u_s.clone(), clock_s, quiet_s, n_s, mf_s);
                        (tau, tau_rev, rho_prev, p_prev, clock_prev, nrev, e, ys) = fs_s;
                        set_drift(e);
                        (buf.clear(), revbuf.clear(), taubuf.clear());
                    }
                    if kk > 1 {
                        refined_pieces += 1;
                    }
                    if let Some([rec, _, _]) = out.as_mut() {
                        let _ = rec.write_all(buf.as_bytes());
                    }
                    if let Some(w) = rev.as_mut() {
                        let _ = w.write_all(revbuf.as_bytes());
                    }
                    if let Some(w) = tauf.as_mut() {
                        let _ = w.write_all(taubuf.as_bytes());
                    }
                    if let Some(o) = stop {
                        outcome = o;
                        break 'run;
                    }
                    if clock >= smax {
                        break 'run;
                    }
                    // on to piece j + 1 on its stored grid
                    let (nx, wrap) = ((j + 1) % sn, j + 1 == sn);
                    if !Arc::ptr_eq(&g, &s.g[nx]) && g.j != s.g[nx].j {
                        u = s.g[nx].take(&g, &u);
                    }
                    if g.j != s.g[nx].j || !Arc::ptr_eq(&g, &s.g[nx]) {
                        g = s.g[nx].clone();
                    }
                    wraps += wrap as usize;
                    let sg = if wraps % 2 == 1 { -DD::ONE } else { DD::ONE };
                    let r = if g.j == s.g[nx].j { s.u[nx].clone() } else { g.take(&s.g[nx], &s.u[nx]) };
                    let m1 = g.m - 1;
                    let dv = |lo: usize, hi: usize| (lo..hi).map(|i| (u[i] - sg * r[i]).hi.abs()).fold(0.0, f64::max);
                    let (dp, ds) = (dv(0, m1), dv(m1, g.mm));
                    let nl = if nx == at && g.mm > 0 { lvec.len() / g.mm } else { 0 };
                    // what u is compared with for the amplitudes: the solution at the same clock, or with phase=1 at the nearest clock
                    let mut rc: Vec<DD> = r.iter().map(|v| sg * *v).collect();
                    if phase == 1 || (phase == 2 && nl > 0) {
                        let (d, dist, rn) = s.near(&g, &u, clock, shift);
                        shift = d;
                        let (lo, hi) = (0..m1).map(|i| (u[i] - rc[i]).hi).fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| (l.min(v), h.max(v)));
                        if let Some(w) = near.as_mut() {
                            let _ = writeln!(w, "{clock:?} {nx} {d:e} {dist:e} {:e}", (hi - lo) / 2.0);
                        }
                        rc = rn;
                    }
                    let ck: Vec<f64> = (0..nl).map(|k| (0..g.mm).fold(DD::ZERO, |a, i| a + f(lvec[k * g.mm + i]) * (u[i] - rc[i])).hi).collect();
                    if sgain != 0.0 && nl > sidx && wraps >= sfrom && clock > plant_s {
                        e = (sgain * ck[sidx]).clamp(-emax, emax);
                        if grid::mutate("gain") {
                            e = -e;
                        }
                        set_drift(e);
                    }
                    if let Some([_, dev, _]) = out.as_mut() {
                        let cs = ck.iter().map(|c| format!("{c:e}")).collect::<Vec<_>>().join(" ");
                        let _ = writeln!(dev, "{clock:?} {nx} {dp:e} {ds:e} {:e} {cs}", (u[0] - sg * r[0]).hi);
                    }
                    if nl > 0 && ((wraps >= nmin && ck[0].abs() > theta) || dp > thetad) {
                        outcome = if ck[0] > 0.0 { "label_plus" } else { "label_minus" };
                        label = ck.iter().map(|c| format!("{c:e}")).collect::<Vec<_>>().join(",");
                        break 'run;
                    }
                }
            }
            if let Some(o) = out.as_mut() {
                o.iter_mut().for_each(|w| w.flush().unwrap());
            }
            for w in [rev.as_mut(), tauf.as_mut(), near.as_mut()].into_iter().flatten() {
                w.flush().unwrap();
            }
            println!("END {outcome} s {clock:.6} steps {nstep} min_f {minf_all:.4e} refined_pieces {refined_pieces} c {label} {:.1} s", t0.elapsed().as_secs_f64());
        }
        c => panic!("unknown command {c}"),
    }
}
