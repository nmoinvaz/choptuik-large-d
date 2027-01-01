//! One piece of the half period: the right-hand side, Radau IIA collocation, the exact Jacobian-vector product of the
//! collocated map, and its f64 Jacobian.
//!
//! Radau IIA and the simplified Newton iteration on the transformed stage equations: Hairer and Wanner, Solving
//! Ordinary Differential Equations II, sections IV.5 and IV.8.
use crate::io::{Mat, Ops};
use crate::lapack::{gemm, Lu, Zlu, C64};
use multidouble::dd::{join, split, DD};
use multidouble::dot::dd_matvec;

pub fn apply(m: &Mat, x: &[DD]) -> Vec<DD> {
    let n = x.len();
    let (hi, lo) = split(x);
    let (rh, rl) = dd_matvec(n, n, (&m.hi, &m.lo), (&hi, &lo), true);
    join(&rh, &rl)
}

fn dot(a: &[DD], b: &[DD]) -> DD {
    a.iter().zip(b).fold(DD::ZERO, |s, (&x, &y)| s + x * y)
}

/// what the right-hand side forms on the way, at a state (U, v)
pub struct Metric {
    pub q: Vec<DD>,
    pub e: Vec<DD>,
    pub p: Vec<DD>,
    pub p1: DD,
    /// b = p / p(1), so that b(1) = 1
    pub b: Vec<DD>,
}

pub fn metric(o: &Ops, w: &[DD]) -> Metric {
    let (u, v) = w.split_at(o.n);
    let q: Vec<DD> = (0..o.n).map(|j| (u[j] * u[j] + o.y[j] * (v[j] * v[j])).mul_pwr2(0.5)).collect();
    let e: Vec<DD> = apply(&o.i, &q).into_iter().map(|s| s.exp()).collect();
    let p = apply(&o.k, &e);
    let p1 = dot(&o.e1, &p);
    let r = p1.recip();
    let b = p.iter().map(|&x| x * r).collect();
    Metric { q, e, p, p1, b }
}

pub fn rhs(o: &Ops, w: &[DD]) -> (Vec<DD>, Metric) {
    let n = o.n;
    let (u, v) = w.split_at(n);
    let m = metric(o, w);
    let bv: Vec<DD> = (0..n).map(|j| m.b[j] * v[j]).collect();
    let bu: Vec<DD> = (0..n).map(|j| m.b[j] * u[j]).collect();
    let diff: Vec<DD> = (0..n).map(|j| bv[j] - u[j]).collect();
    (assemble(o, u, v, &bv, &apply(&o.d, &diff), &apply(&o.d, &bu), &apply(&o.d, v)), m)
}

/// f_U = 3 b v + 2 y (b v - U)_y - U and f_v = 2 ((b U)_y - v - y v_y), which the derivative shares
fn assemble(o: &Ops, u: &[DD], v: &[DD], bv: &[DD], ddiff: &[DD], dbu: &[DD], dv: &[DD]) -> Vec<DD> {
    let n = o.n;
    let mut f = vec![DD::ZERO; 2 * n];
    for j in 0..n {
        f[j] = bv[j].mul_f(3.0) + (o.y[j] * ddiff[j]).mul_pwr2(2.0) - o.cu * u[j];
        f[n + j] = (dbu[j] - o.cv * v[j] - o.y[j] * dv[j]).mul_pwr2(2.0);
    }
    f
}

/// the derivative of `rhs` at (w, m) along dw
fn rhs_jvp(o: &Ops, w: &[DD], m: &Metric, dw: &[DD]) -> Vec<DD> {
    let n = o.n;
    let (u, v) = w.split_at(n);
    let (du, dv) = dw.split_at(n);
    let dq: Vec<DD> = (0..n).map(|j| u[j] * du[j] + o.y[j] * (v[j] * dv[j])).collect();
    let ds = apply(&o.i, &dq);
    let de: Vec<DD> = (0..n).map(|j| m.e[j] * ds[j]).collect();
    let dp = apply(&o.k, &de);
    let dp1 = dot(&o.e1, &dp);
    let r = m.p1.recip();
    let db: Vec<DD> = (0..n).map(|j| (dp[j] - m.b[j] * dp1) * r).collect();
    let dbv: Vec<DD> = (0..n).map(|j| db[j] * v[j] + m.b[j] * dv[j]).collect();
    let dbu: Vec<DD> = (0..n).map(|j| db[j] * u[j] + m.b[j] * du[j]).collect();
    let diff: Vec<DD> = (0..n).map(|j| dbv[j] - du[j]).collect();
    assemble(o, du, dv, &dbv, &apply(&o.d, &diff), &apply(&o.d, &dbu), &apply(&o.d, dv))
}

/// d f_i / d w_j in f64, column-major
fn jacobian(o: &Ops, w: &[DD], m: &Metric) -> Vec<f64> {
    let nn = o.n;
    let n = 2 * nn;
    // delta b = (K - b e1^T K) diag(e) I delta q / p(1)
    let mut e1k = vec![0.0; nn];
    for i in 0..nn {
        for j in 0..nn {
            e1k[j] += o.e1[i].hi * o.k.hi[i * nn + j];
        }
    }
    let mut l = vec![0.0; nn * nn];
    let mut r = vec![0.0; nn * nn];
    for i in 0..nn {
        for j in 0..nn {
            l[i + j * nn] = (o.k.hi[i * nn + j] - m.b[i].hi * e1k[j]) * m.e[j].hi / m.p1.hi;
            r[i + j * nn] = o.i.hi[i * nn + j];
        }
    }
    let mb = gemm(nn, nn, nn, &l, &r);
    let mut abv = vec![0.0; nn * n];
    let mut abu = vec![0.0; nn * n];
    for j in 0..nn {
        let (dqu, dqv) = (w[j].hi, o.y[j].hi * w[nn + j].hi);
        for i in 0..nn {
            let (bu, bv) = (mb[i + j * nn] * dqu, mb[i + j * nn] * dqv);
            abv[i + j * nn] = w[nn + i].hi * bu;
            abv[i + (j + nn) * nn] = w[nn + i].hi * bv;
            abu[i + j * nn] = w[i].hi * bu;
            abu[i + (j + nn) * nn] = w[i].hi * bv;
        }
        abv[j + (j + nn) * nn] += m.b[j].hi;
        abu[j + j * nn] += m.b[j].hi;
    }
    let mut dl = vec![0.0; nn * nn];
    let mut dm = vec![0.0; nn * nn];
    for i in 0..nn {
        for j in 0..nn {
            dl[i + j * nn] = 2.0 * o.y[i].hi * o.d.hi[i * nn + j] + if i == j { 3.0 } else { 0.0 };
            dm[i + j * nn] = 2.0 * o.d.hi[i * nn + j];
        }
    }
    let top = gemm(nn, n, nn, &dl, &abv);
    let bot = gemm(nn, n, nn, &dm, &abu);
    let mut jac = vec![0.0; n * n];
    for j in 0..n {
        jac[j * n..j * n + nn].copy_from_slice(&top[j * nn..(j + 1) * nn]);
        jac[j * n + nn..(j + 1) * n].copy_from_slice(&bot[j * nn..(j + 1) * nn]);
    }
    for i in 0..nn {
        for j in 0..nn {
            let yd = 2.0 * o.y[i].hi * o.d.hi[i * nn + j];
            jac[i + j * n] -= yd;
            jac[nn + i + (nn + j) * n] -= yd;
        }
        jac[i + i * n] -= o.cu.hi;
        jac[nn + i + (nn + i) * n] -= 2.0 * o.cv.hi;
    }
    jac
}

/// the simplified Newton matrix of one step's stage equations, factored in the eigenbasis of the tableau
struct StageLu {
    lu: Vec<(usize, Zlu)>,
    dt: f64,
}

impl StageLu {
    fn new(o: &Ops, y: &[DD], dt: f64) -> StageLu {
        let m = metric(o, y);
        let jac = jacobian(o, y, &m);
        let n = y.len();
        let lu = (0..o.s)
            .filter(|&i| o.lam[i].im >= 0.0)
            .map(|i| {
                let mut a: Vec<C64> = jac.iter().map(|&v| C64 { re: -v, im: 0.0 }).collect();
                for d in 0..n {
                    a[d + d * n].re += o.lam[i].re / dt;
                    a[d + d * n].im += o.lam[i].im / dt;
                }
                (i, Zlu::new(n, a))
            })
            .collect();
        StageLu { lu, dt }
    }

    /// the correction of the stages Z for the residual r = dt (A x I) F - Z (s blocks of n)
    fn correction(&self, o: &Ops, r: &[f64]) -> Vec<f64> {
        let s = o.s;
        let n = r.len() / s;
        let mut d = vec![0.0; r.len()];
        for &(i, ref lu) in &self.lu {
            let mut w = vec![C64::default(); n];
            for j in 0..s {
                let t = o.ti[i * s + j];
                for k in 0..n {
                    w[k].re += t.re * r[j * n + k];
                    w[k].im += t.im * r[j * n + k];
                }
            }
            let (lr, li) = (o.lam[i].re / self.dt, o.lam[i].im / self.dt);
            for x in &mut w {
                *x = C64 { re: lr * x.re - li * x.im, im: lr * x.im + li * x.re };
            }
            lu.solve(&mut w);
            let twice = if o.lam[i].im > 0.0 { 2.0 } else { 1.0 };
            for a in 0..s {
                let t = o.t[a * s + i];
                for k in 0..n {
                    d[a * n + k] += twice * (t.re * w[k].re - t.im * w[k].im);
                }
            }
        }
        d
    }
}

/// the weights that extrapolate a step's stages to start the next one
fn predictor(o: &Ops) -> Vec<f64> {
    let s = o.s;
    let c: Vec<f64> = (0..s).map(|i| (0..s).map(|j| o.a[i * s + j].hi).sum()).collect();
    let mut pred = vec![0.0; s * s];
    for j in 0..s {
        let t = 1.0 + c[j];
        for i in 0..s {
            let mut l = t / c[i];
            for k in 0..s {
                if k != i {
                    l *= (t - c[k]) / (c[i] - c[k]);
                }
            }
            pred[j * s + i] = l;
        }
    }
    pred
}

fn extrapolate(pred: &[f64], z: &[DD], n: usize) -> Vec<DD> {
    let s = z.len() / n;
    let mut out = vec![DD::ZERO; z.len()];
    for j in 0..s {
        for k in 0..n {
            let mut v = -z[(s - 1) * n + k].hi;
            for i in 0..s {
                v += pred[j * s + i] * z[i * n + k].hi;
            }
            out[j * n + k] = DD::from_f64(v);
        }
    }
    out
}

fn residual_of_stages(o: &Ops, dt: DD, f: &[DD], z: &[DD], extra: Option<(DD, &[DD])>) -> Vec<f64> {
    let s = o.s;
    let n = z.len() / s;
    let mut r = vec![0.0; z.len()];
    for i in 0..s {
        for k in 0..n {
            let mut acc = DD::ZERO;
            for j in 0..s {
                let mut g = dt * f[j * n + k];
                if let Some((ddt, f0)) = extra {
                    g = g + ddt * f0[j * n + k];
                }
                acc = acc + o.a[i * s + j] * g;
            }
            r[i * n + k] = (acc - z[i * n + k]).hi;
        }
    }
    r
}

fn max_abs(x: impl Iterator<Item = f64>) -> f64 {
    x.fold(0.0, |a, v| if v.is_nan() { f64::INFINITY } else { a.max(v.abs()) })
}

/// one time step: its start, and at each stage the state y + Z_i, the right-hand side and the metric
pub struct Step {
    y: Vec<DD>,
    f: Vec<DD>,
    stage: Vec<(Vec<DD>, Metric)>,
}

/// a piece's trajectory, which the derivative and the tangent run along
pub struct Traj {
    pub end: Vec<DD>,
    dt: DD,
    /// the number of steps over the whole half period at this piece's step, so that d dt = d h / share
    share: f64,
    steps: Vec<Step>,
}

pub fn integrate(o: &Ops, w0: &[DD], h: DD, share: usize, count: usize) -> Result<Traj, String> {
    let (s, n) = (o.s, w0.len());
    let share = share as f64;
    let dt = h / DD::from_f64(share);
    let pred = predictor(o);
    let mut y = w0.to_vec();
    let mut z = vec![DD::ZERO; s * n];
    let mut steps = Vec::with_capacity(count);
    for step in 0..count {
        let scale = max_abs(y.iter().map(|x| x.hi));
        if step > 0 {
            z = extrapolate(&pred, &z, n);
        }
        let lu = StageLu::new(o, &y, dt.hi);
        let mut prev = f64::INFINITY;
        let mut f = vec![DD::ZERO; s * n];
        let mut stage = Vec::new();
        let mut done = false;
        for _ in 0..80 {
            stage = (0..s)
                .map(|i| {
                    let yy: Vec<DD> = (0..n).map(|k| y[k] + z[i * n + k]).collect();
                    let (fi, m) = rhs(o, &yy);
                    f[i * n..(i + 1) * n].copy_from_slice(&fi);
                    (yy, m)
                })
                .collect();
            let d = lu.correction(o, &residual_of_stages(o, dt, &f, &z, None));
            for (zk, &dk) in z.iter_mut().zip(&d) {
                *zk = *zk + DD::from_f64(dk);
            }
            let delta = max_abs(d.into_iter());
            if !delta.is_finite() || delta > 1e6 {
                break;
            }
            if delta < 1e-25 * (1.0 + scale) || (delta < 1e-21 * (1.0 + scale) && delta > 0.5 * prev) {
                done = true;
                break;
            }
            prev = delta;
        }
        if !done {
            return Err(format!("the stage equations do not converge at step {step} of {count}"));
        }
        let next: Vec<DD> = (0..n).map(|k| y[k] + z[(s - 1) * n + k]).collect();
        steps.push(Step { y: std::mem::replace(&mut y, next), f, stage });
    }
    Ok(Traj { end: y, dt, share, steps })
}

/// the derivative of the piece's end along a change dw of its start and dh of the half period
pub fn jvp(o: &Ops, tr: &Traj, dw: &[DD], dh: DD) -> Result<Vec<DD>, String> {
    let (s, n) = (o.s, dw.len());
    let ddt = dh / DD::from_f64(tr.share);
    let pred = predictor(o);
    let mut dy = dw.to_vec();
    let mut dz = vec![DD::ZERO; s * n];
    for (at, step) in tr.steps.iter().enumerate() {
        if at > 0 {
            dz = extrapolate(&pred, &dz, n);
        }
        let lu = StageLu::new(o, &step.y, tr.dt.hi);
        let mut prev = f64::INFINITY;
        let mut df = vec![DD::ZERO; s * n];
        let mut done = false;
        for _ in 0..80 {
            for (i, (w, m)) in step.stage.iter().enumerate() {
                let along: Vec<DD> = (0..n).map(|k| dy[k] + dz[i * n + k]).collect();
                df[i * n..(i + 1) * n].copy_from_slice(&rhs_jvp(o, w, m, &along));
            }
            let d = lu.correction(o, &residual_of_stages(o, tr.dt, &df, &dz, Some((ddt, &step.f))));
            for (zk, &dk) in dz.iter_mut().zip(&d) {
                *zk = *zk + DD::from_f64(dk);
            }
            let delta = max_abs(d.into_iter());
            let size = max_abs(dy.iter().chain(&dz).map(|x| x.hi));
            if !delta.is_finite() {
                break;
            }
            if delta <= 1e-21 * size || (delta <= 1e-17 * size && delta > 0.5 * prev) {
                done = true;
                break;
            }
            prev = delta;
        }
        if !done {
            return Err(format!("the derivative's stage equations do not converge at step {at}"));
        }
        for k in 0..n {
            dy[k] = dy[k] + dz[(s - 1) * n + k];
        }
    }
    Ok(dy)
}

/// d end / d start and then the column d end / d h, column-major in f64
pub fn tangent(o: &Ops, tr: &Traj) -> Vec<f64> {
    let s = o.s;
    let n = tr.end.len();
    let m = s * n;
    let (dt, dt_dh) = (tr.dt.hi, 1.0 / tr.share);
    let mut v = vec![0.0; n * (n + 1)];
    for i in 0..n {
        v[i + i * n] = 1.0;
    }
    for step in &tr.steps {
        let mut a = vec![0.0; m * m];
        let mut b = vec![0.0; m * (n + 1)];
        for (j, (w, met)) in step.stage.iter().enumerate() {
            let jac = jacobian(o, w, met);
            let jv = gemm(n, n + 1, n, &jac, &v);
            for i in 0..s {
                let tab = o.a[i * s + j].hi;
                let h = dt * tab;
                for q in 0..n {
                    let col = &mut a[i * n + (j * n + q) * m..][..n];
                    for (x, &g) in col.iter_mut().zip(&jac[q * n..(q + 1) * n]) {
                        *x -= h * g;
                    }
                    let col = &mut b[i * n + q * m..][..n];
                    for (x, &g) in col.iter_mut().zip(&jv[q * n..(q + 1) * n]) {
                        *x += h * g;
                    }
                }
                // the column of h also carries the step's own length
                for p in 0..n {
                    b[i * n + p + n * m] += h * jv[p + n * n] + tab * dt_dh * step.f[j * n + p].hi;
                }
            }
        }
        for d in 0..m {
            a[d + d * m] += 1.0;
        }
        // only the last stage is used, so the back substitution stops after its diagonal block
        let last = Lu::new(m, a).solve_last_rows(&mut b, n + 1, n);
        for (x, &d) in v.iter_mut().zip(&last) {
            *x += d;
        }
    }
    v
}
