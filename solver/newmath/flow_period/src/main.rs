//! flow_period: a discretely self-similar solution is a function H(X) that the flow of `flow.rs` turns into -H after half
//! a period h. Newton's method on S pieces of the half period at once, in double-double.
//!
//!   flow_period solve IN OUT [key=value ...]    keys: pieces n0 nn nf jn wn wf x1 xs k rtol it fine d h dh freeze tol engine rounds
//!   flow_period track IN                        the rate of the field at the center along half a period
//!   flow_period metric IN OUT                   G and gb at the points at each step, as binary f64 records
//!   flow_period grid key=value ...              the points of a grid (for starts written by other programs)
//!   flow_period constraint IN                   the residual of the field equation that the flow does not use
//!   flow_period lin IN                          the linearization against differences
//!   flow_period drift IN [it=N w=W]             how far the period moves for a residual of size 1 at the state IN: the weakest singular
//!                                               directions of the closing matrix and multisolver's WeakPairs::drift of the period
//!
//!   solve ... hold=1             h stays at the start's value: Newton's method lowers the residual as far as it goes, by least
//!                               squares over all pieces at once in the integral norm of misfit.rs, and exits 0 when the
//!                               correction reaches tol whatever residual is left
//!   solve ... hold=1 blind=P     a control that must lose the residual: one more unknown, the size of (1 - X^2)^P, is added to the
//!                               closing error
//!
//!   solve ... hold=1 dh=E push=P the field of another half period that closes up to a push of X^P at the first piece; its size is printed
//!
//! Controls, which must spoil a known period: mutate=edge (domain edges rounded to f64), mutate=field (the field's source
//! too large by 1e-6), mutate=radius (the spectral radius 4 times too small), and for lin mutate=tangent.
mod flow;
mod grid;
mod misfit;
mod multi;
mod tableau;
use flow::{stage, tangent, Stage};
use grid::{f, Cache, Grid, Spec};
use multidouble::dd::DD;
use multidouble::dot::{dd_matmul, dd_matvec};
use multidouble::linalg::DDLu;
use multidouble::native::{DDotAcc, DV};
use multisolver::subspace::{weak_pairs, Inverse};
use multisolver::Double;
use rayon::prelude::*;
use std::collections::HashMap;
use std::fmt::Write as _;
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
    hold: bool,
    /// the control blind=P: the power, and the size of the free part (1 - X^2)^P in the closing error
    blind: Option<f64>,
    alpha: DD,
    /// largest entry and mu (misfit.rs) of the last residual
    last: (f64, f64),
}
/// (1 - X^2)^p on the points of a grid, which goes as |v|^p at the cone; its series there is left empty
/// for p < 0 the push X^-p, smooth at the cone
fn free(g: &Grid, p: f64) -> Vec<DD> {
    if p < 0.0 {
        let (mut c, step) = (DD::ONE, f(-p) * f(g.sp.xs));
        let mut out: Vec<DD> = (0..g.m - 1).map(|i| if g.x[i].hi > 0.0 { (f(-p) * g.x[i].ln()).exp() } else { DD::ZERO }).collect();
        for i in 0..=g.sp.k {
            out.push(c);
            c = c * step / f((i + 1) as f64);
        }
        return out;
    }
    let p = f(p);
    (0..g.mm).map(|i| if i < g.m - 1 && g.x[i].hi < 1.0 { (p * (DD::ONE - g.x[i] * g.x[i]).ln()).exp() } else { DD::ZERO }).collect()
}
/// the inverse of the matrix of the integral norm on a grid, applied to v
fn unweigh(n: &misfit::Norm, v: &[DD]) -> Vec<DD> {
    let m1 = n.wn.len();
    let mut o: Vec<DD> = (0..m1).map(|i| v[i] / (f(n.wn[i]) * f(n.wn[i]))).collect();
    let k1 = v.len() - m1;
    let a: Vec<DD> = n.tail[..k1].iter().map(|v| f(*v)).collect();
    let lc = f(n.tail[k1]) * f(n.tail[k1]);
    let c = grid::dot(&a, &v[m1..]) / (lc + grid::dot(&a, &a));
    o.extend((0..k1).map(|j| (v[m1 + j] - a[j] * c) / lc));
    o
}
fn transpose(n: usize, m: usize, a: &(Vec<f64>, Vec<f64>)) -> (Vec<f64>, Vec<f64>) {
    let t = |v: &[f64]| (0..m * n).map(|q| v[(q % n) * m + q / n]).collect();
    (t(&a.0), t(&a.1))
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
fn nrm_all(r: &[Vec<DD>]) -> f64 {
    r.iter().map(|v| big(v)).fold(0.0, f64::max)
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
        if !big(&yn).is_finite() || big(&yn) > 1e3 {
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
        if !(big(&y) < 1e3) {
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
/// the matrix that closes the orbit, for multisolver's weak directions
struct Closing<'a>(&'a Lin);
impl Inverse<Double> for Closing<'_> {
    fn order(&self) -> usize {
        self.0.ps + 1
    }
    fn solve(&self, b: &[DD]) -> Vec<DD> {
        let mut x = b.to_vec();
        self.0.lu.solve(&mut x);
        x
    }
    fn solve_t(&self, b: &[DD]) -> Vec<DD> {
        let mut x = b.to_vec();
        self.0.lu.solve_t(&mut x);
        x
    }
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
                let mut r: Vec<DD> = v.iter().zip(&self.u[k]).map(|(a, b)| if k > 0 { *a - *b } else { *a + *b }).collect();
                if let (0, Some(p)) = (k, self.blind) {
                    r.iter_mut().zip(free(&self.g[0], p)).for_each(|(r, v)| *r = *r + v * self.alpha);
                }
                r
            })
            .collect()
    }
    fn measure(&self, r: &[Vec<DD>]) -> (f64, f64) {
        let n = self.s();
        let sq = |v: &[Vec<DD>], k: usize| -> f64 { (0..n).map(|j| misfit::norm(&self.g[(j + k) % n]).sq(&v[j])).sum() };
        (nrm_all(r), n as f64 * sq(r, 1).sqrt() / (self.h.hi * sq(&self.u, 0).sqrt()))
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
        if self.hold {
            return self.least(j, gh);
        }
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
    /// The matrix of the held problem: minimize the sum over pieces of |e_j|^2 (integral norm) subject to
    /// (P + I) d0 + t = sum_j M_j e_j and the phase row, where M_j = J_{S-1} ... J_{j+1} and t is the residual carried to
    /// the end. With G = sum_j M_j W_j^-1 M_j^T this is the symmetric system in (lambda, d0, phase multiplier [, free part]).
    fn least(&self, j: Vec<(Vec<f64>, Vec<f64>)>, gh: Vec<Vec<DD>>) -> Lin {
        let s = self.s();
        let m0 = self.g[0].mm;
        let mut gm = (vec![0.0; m0 * m0], vec![0.0; m0 * m0]);
        let mut p: Option<(Vec<f64>, Vec<f64>)> = None;
        for k in 0..s {
            let (mm, m2) = (self.g[k].mm, self.g[(k + 1) % s].mm);
            let t = dd_matmul(m2, mm, mm, (&j[k].0, &j[k].1), (&gm.0, &gm.1), false);
            let jt = transpose(m2, mm, &j[k]);
            gm = dd_matmul(m2, mm, m2, (&t.0, &t.1), (&jt.0, &jt.1), false);
            let w = misfit::norm(&self.g[(k + 1) % s]);
            for c in 0..m2 {
                let mut unit = vec![DD::ZERO; m2];
                unit[c] = DD::ONE;
                for (i, v) in unweigh(&w, &unit).iter().enumerate() {
                    let q = i * m2 + c;
                    let sum = DD { hi: gm.0[q], lo: gm.1[q] } + *v;
                    (gm.0[q], gm.1[q]) = (sum.hi, sum.lo);
                }
            }
            p = Some(match p {
                None => j[0].clone(),
                Some(p) => dd_matmul(m2, mm, m0, (&j[k].0, &j[k].1), (&p.0, &p.1), false),
            });
        }
        let p = p.unwrap();
        let c = self.phase();
        let psi = self.blind.map(|q| free(&self.g[0], q));
        let n = 2 * m0 + 1 + psi.is_some() as usize;
        let ld = n.next_multiple_of(8);
        let (mut hi, mut lo) = (vec![0.0; ld * n], vec![0.0; ld * n]);
        let mut put = |a: usize, b: usize, v: DD| {
            hi[b * ld + a] = v.hi;
            lo[b * ld + a] = v.lo;
        };
        for a in 0..m0 {
            for b in 0..m0 {
                put(a, b, DD { hi: gm.0[a * m0 + b], lo: gm.1[a * m0 + b] });
                let v = DD { hi: p.0[a * m0 + b], lo: p.1[a * m0 + b] } + if a == b { DD::ONE } else { DD::ZERO };
                put(a, m0 + b, -v);
                put(m0 + b, a, v);
            }
            put(m0 + a, 2 * m0, c[a]);
            put(2 * m0, m0 + a, c[a]);
            if let Some(psi) = &psi {
                put(a, 2 * m0 + 1, -psi[a]);
                put(2 * m0 + 1, a, psi[a]);
            }
        }
        Lin { j, gh, lu: DDLu::factor(n, ld, hi, lo, true).expect("lu"), ps: m0 }
    }
    /// the held problem's correction for residuals r: per piece, and of the free part's size
    fn correct_held(&self, l: &Lin, r: &[Vec<DD>]) -> (Vec<Vec<DD>>, DD) {
        let (s, m0) = (self.s(), l.ps);
        let push = |v: &[DD], r: &[Vec<DD>]| -> Vec<Vec<DD>> {
            let mut out = vec![v.to_vec()];
            for k in 0..s {
                let (mm, m2) = (self.g[k].mm, self.g[(k + 1) % s].mm);
                let a = mvd(m2, mm, &l.j[k], &out[k]);
                out.push((0..m2).map(|i| a[i] + r[k][i]).collect());
            }
            out
        };
        let t = push(&vec![DD::ZERO; m0], r);
        let mut b = t[s].clone();
        b.resize(2 * m0 + 1 + self.blind.is_some() as usize, DD::ZERO);
        l.lu.solve(&mut b);
        // what each piece keeps: e_j = W^-1 M_j^T lambda
        let mut v = b[..m0].to_vec();
        let mut left = r.to_vec();
        for k in (0..s).rev() {
            let m2 = self.g[(k + 1) % s].mm;
            let e = unweigh(&misfit::norm(&self.g[(k + 1) % s]), &v);
            left[k].iter_mut().zip(&e).for_each(|(a, b)| *a = *a - *b);
            if k > 0 {
                let mm = self.g[k].mm;
                v = mvd(mm, m2, &transpose(m2, mm, &l.j[k]), &v);
            }
        }
        let mut d = push(&b[m0..2 * m0], &left);
        d.truncate(s);
        (d, if self.blind.is_some() { b[2 * m0 + 1] } else { DD::ZERO })
    }
    /// Newton's correction (per piece, and of h) for residuals r
    fn correct(&self, l: &Lin, r: &[Vec<DD>]) -> (Vec<Vec<DD>>, DD) {
        if self.hold {
            return self.correct_held(l, r);
        }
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
        // the core's edge: the first point with |X dphi/dX| > 1/4; the first domain ends at `fine` times it
        let st = stage(&self.g[j], &self.u[j]);
        let g = &self.g[j];
        let c = (0..g.m).find(|i| (st.p[*i] * g.x[*i]).hi.abs() > 0.25).map_or(1.0, |i| g.x[i].hi);
        let lim = (c * fine).min(0.5).ln();
        (2..60).find(|i| self.sp.edge(*i).hi <= lim).unwrap()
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
        Sol { dim, h, sp, cache: c, g, u, hold: false, blind: None, alpha: DD::ZERO, last: (f64::NAN, f64::NAN) }
    }
    /// H at any clock s, from the piece before it
    fn at(&self, s: f64, rtol: f64) -> (Arc<Grid>, Vec<DD>) {
        let h = self.h.to_f64();
        let (k, q) = ((s / h).floor(), h / self.s() as f64);
        let t = s - k * h;
        let j = ((t / q + 1e-9).floor() as usize).min(self.s() - 1);
        let d = t - j as f64 * q;
        let u = if d > 1e-9 { evolve(&self.g[j], &self.u[j], d, rtol).expect("evolve").0 } else { self.u[j].clone() };
        (self.g[j].clone(), if k.rem_euclid(2.0) == 1.0 { u.iter().map(|v| -*v).collect() } else { u })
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
        let mut o = Sol { dim, h, sp, cache: Cache::default(), g: Vec::new(), u: Vec::new(), hold: false, blind: None, alpha: DD::ZERO, last: (f64::NAN, f64::NAN) };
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
            let (u0, h0, a0) = (self.u.clone(), self.h, self.alpha);
            let (mut n2, mut x2, mut dh2) = (f64::INFINITY, f64::INFINITY, 0.0);
            for _ in 0..9 {
                for j in 0..self.s() {
                    self.u[j] = u0[j].iter().zip(&d[j]).map(|(a, b)| *a + *b * f(lam)).collect();
                }
                if self.hold {
                    self.alpha = a0 + dh * f(lam);
                } else {
                    self.h = h0 + dh * f(lam);
                }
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
                if self.hold {
                    self.alpha = self.alpha + dh;
                } else {
                    self.h = self.h + dh;
                }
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
            }
            self.last = self.measure(&r);
            if self.hold {
                println!("       held: residual largest {:.6e} mu {:.6e} free part {:.12e}", self.last.0, self.last.1, self.alpha.hi);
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
            p.hold = int("hold", 0) == 1;
            p.blind = kw.get("blind").map(|v| v.parse().unwrap()).or(kw.get("push").map(|v| -v.parse::<f64>().unwrap()));
            assert!(p.blind.is_none() || p.hold, "blind= and push= need hold=1");
            assert!(!p.hold || kw.get("engine") != Some(&"multi"), "hold=1 is not in engine=multi");
            let ok = if kw.get("engine") == Some(&"multi") {
                let o = multi::Opts { rtol, stable: num("cfl", 5.0), hold: num("freeze", 1e-4), tol: num("tol", 1e-17), it: int("it", 10), fine, rounds: int("rounds", 6) };
                let ok = multi::solve(&mut p, &o);
                p.save(&a[2]);
                ok
            } else {
                p.newton(int("it", 10), rtol, fine, num("freeze", 1e-4), num("tol", 1e-17), num("max", 0.3), Some(&a[2]))
            };
            if kw.get("engine") != Some(&"multi") {
                println!("last residual largest {:.6e} mu {:.6e}", p.last.0, p.last.1);
            }
            println!("{} D {} period {} {} {:.0} s", if ok { "SOLVED" } else { "NOT SOLVED" }, (dim + f(2.0)).hi, (p.h * f(2.0)).to_sci(24), a[2], t.elapsed().as_secs_f64());
            std::process::exit(!ok as i32);
        }
        "ls" => {
            // the closing error at a held half period, served on stdin and stdout (misfit.rs)
            let s = Sol::load(&a[1]);
            let dim = kw.get("d").map_or(s.dim, |d| DD::parse(d).unwrap() - f(2.0));
            let h = kw.get("h").map_or(s.h, |v| DD::parse(v).unwrap());
            let (sp, fine, rtol) = (spec(s.sp), num("fine", 0.45), num("rtol", 1e-14));
            let p = s.turn(sp, dim, h, int("pieces", s.s()), fine, rtol);
            misfit::serve(p, rtol, fine);
        }
        "resid" => {
            // the residual of a start before any Newton step: largest per piece and where
            let s = Sol::load(&a[1]);
            let dim = kw.get("d").map_or(s.dim, |d| DD::parse(d).unwrap() - f(2.0));
            let h = kw.get("h").map_or(s.h, |v| DD::parse(v).unwrap()) + f(num("dh", 0.0));
            let (sp, fine, rtol) = (spec(s.sp), num("fine", 0.45), num("rtol", 1e-14));
            let p = s.turn(sp, dim, h, int("pieces", s.s()), fine, rtol);
            let mut fr = Vec::new();
            let maps = p.maps();
            let e = p.ends(&mut fr, false, rtol).expect("the start cannot be evolved");
            let r = p.residual(&maps, &e);
            let sn = p.s();
            let top = |v: &[DD], g: &Grid| {
                let i = (0..v.len()).max_by(|a, b| v[*a].hi.abs().total_cmp(&v[*b].hi.abs())).unwrap();
                if i < g.m - 1 { format!("{:.0e}@{:.2}", v[i].hi.abs(), g.x[i].hi.max(1e-9).ln()) } else { format!("{:.0e}@b{}", v[i].hi.abs(), i + 1 - g.m) }
            };
            println!("piece  largest residual @ ln X (or series index b)");
            for k in 0..sn {
                println!("{k:3} {}", top(&r[k], &p.g[(k + 1) % sn]));
            }
            let m = |k: usize| p.g[(k + 1) % sn].m - 1;
            let pts = (0..sn).map(|k| big(&r[k][..m(k)])).fold(0.0, f64::max);
            let ser = (0..sn).map(|k| big(&r[k][m(k)..])).fold(0.0, f64::max);
            println!("D {} period {} residual {:.3e} (points {pts:.1e} series {ser:.1e})", (p.dim + f(2.0)).hi, (p.h * f(2.0)).to_sci(20), pts.max(ser));
        }
        "regrid" => {
            // the same state on the grid of the keys
            let s = Sol::load(&a[1]);
            let (sp, fine, rtol) = (spec(s.sp), num("fine", 0.45), num("rtol", 1e-14));
            let p = s.turn(sp, s.dim, s.h, int("pieces", s.s()), fine, rtol);
            p.save(&a[2]);
        }
        "diff" => {
            // where two states differ, per piece, both moved onto the finest grid of the first
            let (x, y) = (Sol::load(&a[1]), Sol::load(&a[2]));
            assert!(x.s() == y.s(), "different numbers of pieces");
            println!("period {} {} difference {:+.6e}", (x.h * f(2.0)).to_sci(16), (y.h * f(2.0)).to_sci(16), ((x.h - y.h) * f(2.0)).hi);
            let mut cache = Cache::default();
            let c = cache.get(&x.sp, x.dim, 14);
            let mut all = 0.0f64;
            for k in 0..x.s() {
                let (ux, uy) = (c.take(&x.g[k], &x.u[k]), c.take(&y.g[k], &y.u[k]));
                let d: Vec<DD> = ux.iter().zip(&uy).map(|(p, q)| *p - *q).collect();
                let i = (0..d.len()).max_by(|a, b| d[*a].hi.abs().total_cmp(&d[*b].hi.abs())).unwrap();
                all = all.max(d[i].hi.abs());
                let at = if i < c.m - 1 { format!("ln X {:.2}", c.x[i].hi.max(1e-9).ln()) } else { format!("series b{}", i + 1 - c.m) };
                let (pts, ser) = (big(&d[..c.m - 1]), big(&d[c.m - 1..]));
                println!("{k:3} largest |dU| {:.2e} at {at}; points {pts:.1e} series {ser:.1e}; largest |U| {:.2e}", d[i].hi.abs(), big(&ux));
            }
            println!("largest over all pieces {all:.3e}");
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
        "metric" => {
            // the metric functions G, gb at the points and their series on the cone, at each step of each piece, as f64 records:
            // piece header [-1, j, m, k, n0, ndom, (lo, n)..., x...], step [s, g1, p..., G..., gb..., gs..., gbs...]
            use std::io::Write;
            let s = Sol::load(&a[1]);
            let q = s.h.to_f64() / s.s() as f64;
            let mut out = std::io::BufWriter::new(std::fs::File::create(&a[2]).unwrap());
            let mut put = |v: &[f64]| v.iter().for_each(|x| out.write_all(&x.to_le_bytes()).unwrap());
            println!("D {} h {} S {}", (s.dim + f(2.0)).to_sci(16), s.h.to_sci(16), s.s());
            for j in 0..s.s() {
                let g = &s.g[j];
                let mut head = vec![-1.0, j as f64, g.m as f64, g.sp.k as f64, g.core.n as f64, g.doms.len() as f64];
                for d in &g.doms {
                    head.extend([d.lo as f64, d.log.n as f64]);
                }
                head.extend(g.x[..g.m].iter().map(|v| v.hi));
                put(&head);
                let (mut y, mut t) = (s.u[j].clone(), j as f64 * q);
                let (_, fr) = evolve(g, &y, q, num("rtol", 1e-12)).unwrap();
                for w in fr {
                    let st = stage(g, &y);
                    let mut rec = vec![t, st.g1.hi];
                    for v in st.metric() {
                        rec.extend(v.iter().map(|x| x.hi));
                    }
                    put(&rec);
                    y = step(g, &y, None, f(w * q), false).0;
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
        "drift" => {
            let s = Sol::load(&a[1]);
            let (maps, rtol) = (s.maps(), num("rtol", 1e-14));
            let mut fr = Vec::new();
            let e = s.ends(&mut fr, false, rtol).expect("the state cannot be evolved");
            let r = s.residual(&maps, &e);
            let l = s.linear(&maps, &e, &fr);
            let (n, w) = (l.ps + 1, int("w", 4));
            let c = Closing(&l);
            let pairs = weak_pairs::<Double>(&c, w, int("it", 6), 1);
            let mut unit = vec![DD::ZERO; n];
            unit[n - 1] = DD::ONE;
            let d = pairs.drift(&c, &unit);
            let (_, dh) = s.correct(&l, &r);
            println!("{} D {} period {} unknowns {n} residual {:.2e}", a[1], (s.dim + f(2.0)).hi, (s.h * f(2.0)).to_sci(20), nrm_all(&r));
            println!("weakest singular values of the closing matrix {:?}", pairs.sigma.iter().map(|v| format!("{:.2e}", v.hi)).collect::<Vec<_>>());
            println!("period per unit residual (2-norm of the closing residual): most {:.3e} rest {:.3e} along the weak left directions {:?}", 2.0 * d.most, 2.0 * d.rest, d.along.iter().map(|v| format!("{:.2e}", 2.0 * v)).collect::<Vec<_>>());
            let sp = s.s();
            let mut v: Vec<DD> = { let mut y = unit.clone(); l.lu.solve_t(&mut y); y.truncate(l.ps); y };
            let mut per = vec![(0.0f64, 0.0f64); sp];
            let (mut dual, mut size) = (DD::ZERO, 0.0);
            for k in (0..sp).rev() {
                let w = misfit::norm(&s.g[(k + 1) % sp]);
                dual = unweigh(&w, &v).iter().zip(&v).fold(dual, |acc, (a, b)| acc + *a * *b);
                size += misfit::norm(&s.g[k]).sq(&s.u[k]);
                per[k] = (2.0 * v.iter().map(|x| x.hi * x.hi).sum::<f64>().sqrt(), 2.0 * v.iter().map(|x| x.hi.abs()).sum::<f64>());
                if k > 0 {
                    let (mm, m2) = (s.g[k].mm, s.g[(k + 1) % sp].mm);
                    let (jh, jl) = &l.j[k];
                    v = (0..mm).map(|c| (0..m2).fold(multidouble::dd::DdAcc::zero(), |acc, r| acc.add_prod(DD { hi: jh[r * mm + c], lo: jl[r * mm + c] }, v[r])).finish()).collect();
                }
            }
            println!("period per unit residual in piece k (2-norm, max-norm): {}", per.iter().enumerate().map(|(k, p)| format!("{k}:{:.1e},{:.1e}", p.0, p.1)).collect::<Vec<_>>().join(" "));
            // the least mu with h held, per unit of h: the smallest closing error, over all pieces, that moves h by one
            println!("held, first order: mu per unit h {:.6e}", sp as f64 / (s.h.hi * (dual.hi * size).sqrt()));
            println!("drift of this residual: {:+.3e} in the period, largest residual {:.2e}", 2.0 * dh.hi, nrm_all(&r));
        }
        "multicheck" => std::process::exit(!multi::check(&Sol::load(&a[1]), num("cfl", 5.0), num("rtol", 1e-14)) as i32),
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
        c => panic!("unknown command {c}"),
    }
}
