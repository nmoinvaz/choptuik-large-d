use crate::gauss::legendre;

pub const GL: usize = 8;
const ST: usize = 6;

/// Everything the right-hand side forms on a cone: f_r, d, w, g and fdot at the nodes.
#[derive(Clone, Default)]
pub struct Aux {
    pub phir: Vec<f64>,
    pub delta: Vec<f64>,
    pub w: Vec<f64>,
    pub g: Vec<f64>,
    pub phid: Vec<f64>,
    /// dg/du along the node from the field equation g_u = 4 r e^d (fdot^2 - w^2 f_r^2)
    pub pred: Vec<f64>,
    pub cen: f64,
    abscissa: Vec<f64>,
    weight: Vec<f64>,
    lag: Vec<[f64; ST]>,
    start: Vec<usize>,
    work: Vec<f64>,
}

pub struct Scheme {
    pub n: f64,
    xg: Vec<f64>,
    wg: Vec<f64>,
    cen: bool,
    lo: usize,
    qlo: usize,
    alg: usize,
    eps: f64,
    dp: usize,
}

fn ev(k: &str, d: usize) -> usize {
    std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d)
}

fn lagrange_at(x: &[f64], t: f64) -> Vec<f64> {
    let k = x.len();
    let mut w = vec![1.0; k];
    for j in 0..k {
        for m in 0..k {
            if m != j {
                w[j] *= (t - x[m]) / (x[j] - x[m]);
            }
        }
    }
    w
}

fn evf(k: &str, d: f64) -> f64 {
    std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d)
}

fn binom_alt(p: usize) -> Vec<f64> {
    let mut c = vec![1.0f64];
    for k in 1..=p {
        let prev = c[k - 1];
        c.push(-prev * (p + 1 - k) as f64 / k as f64);
    }
    c
}

fn pw(s: f64, e: f64) -> f64 {
    if e == e.round() && e.abs() < 64.0 {
        s.powi(e as i32)
    } else {
        s.powf(e)
    }
}

fn lagrange<const K: usize>(x: &[f64], t: f64) -> [f64; K] {
    let mut w = [1.0; K];
    for j in 0..K {
        for m in 0..K {
            if m != j {
                w[j] *= (t - x[m]) / (x[j] - x[m]);
            }
        }
    }
    w
}

/// weights d_j with f'(x_i) = sum_j d_j f(x_j) on 5 nodes
fn deriv5(x: &[f64], i: usize) -> [f64; 5] {
    let mut d = [0.0; 5];
    for j in 0..5 {
        if j == i {
            d[j] = (0..5).filter(|&m| m != i).map(|m| 1.0 / (x[i] - x[m])).sum();
        } else {
            let mut num = 1.0;
            let mut den = 1.0;
            for m in 0..5 {
                if m != j {
                    den *= x[j] - x[m];
                    if m != i {
                        num *= x[i] - x[m];
                    }
                }
            }
            d[j] = num / den;
        }
    }
    d
}

/// weights d_j with p'(t) = sum_j d_j f(x_j) for the polynomial through the 5 nodes x
fn deriv_at(x: &[f64], t: f64) -> [f64; 5] {
    let mut d = [0.0; 5];
    for j in 0..5 {
        let den: f64 = (0..5).filter(|&m| m != j).map(|m| x[j] - x[m]).product();
        let mut num = 0.0;
        for k in (0..5).filter(|&k| k != j) {
            num += (0..5).filter(|&m| m != j && m != k).map(|m| t - x[m]).product::<f64>();
        }
        d[j] = num / den;
    }
    d
}

impl Scheme {
    pub fn new(n: f64) -> Self {
        let (xg, wg) = legendre(GL);
        Scheme { n, xg, wg, cen: std::env::var("NC_CEN").is_ok(), lo: ev("NC_LO", 2), qlo: ev("NC_QLO", 2), alg: ev("NC_ALG", 0), eps: evf("NC_EPS", 0.0), dp: ev("NC_P", 4) }
    }

    /// forms f_r, d, w, g, fdot at the nodes r (r[0] = 0) of the field phi
    pub fn eval(&self, r: &[f64], phi: &[f64], a: &mut Aux) {
        let m = r.len();
        assert!(m >= 8);
        let n = self.n;
        let mut pe = phi.to_vec();
        if self.alg > 0 {
            let l = lagrange_at(&r[1..1 + self.alg], 0.0);
            pe[0] = (0..self.alg).map(|j| l[j] * phi[1 + j]).sum();
        }
        let phi = &pe[..];
        a.phir.resize(m, 0.0);
        a.delta.resize(m, 0.0);
        a.w.resize(m, 0.0);
        a.g.resize(m, 0.0);
        a.phid.resize(m, 0.0);
        a.pred.resize(m, 0.0);
        a.work.resize(m, 0.0);
        let ni = m - 1;
        for i in 0..m {
            let s = i.saturating_sub(self.lo).min(m - 5);
            let d = deriv5(&r[s..s + 5], i - s);
            a.phir[i] = (0..5).map(|j| d[j] * phi[s + j]).sum();
        }
        a.cen = if self.cen {
            let d = deriv_at(&r[1..6], 0.0);
            (0..5).map(|j| d[j] * phi[1 + j]).sum()
        } else {
            a.phir[0]
        };
        a.abscissa.resize(ni * GL, 0.0);
        a.weight.resize(ni * GL, 0.0);
        a.lag.resize(ni * GL, [0.0; ST]);
        a.start.resize(ni, 0);
        for k in 0..ni {
            let s = k.saturating_sub(self.qlo).min(m - ST);
            a.start[k] = s;
            let half = (r[k + 1] - r[k]) / 2.0;
            for q in 0..GL {
                let t = r[k] + half * (1.0 + self.xg[q]);
                a.abscissa[k * GL + q] = t;
                a.weight[k * GL + q] = half * self.wg[q];
                a.lag[k * GL + q] = lagrange::<ST>(&r[s..s + ST], t);
            }
        }
        let interp = |f: &[f64], a: &Aux, k: usize, q: usize| -> f64 {
            let s = a.start[k];
            let l = &a.lag[k * GL + q];
            (0..ST).map(|j| l[j] * f[s + j]).sum()
        };
        a.delta[0] = 0.0;
        for k in 0..ni {
            let mut acc = 0.0;
            for q in 0..GL {
                let f = interp(&a.phir, a, k, q);
                acc += a.weight[k * GL + q] * a.abscissa[k * GL + q] * f * f;
            }
            a.delta[k + 1] = a.delta[k] - 2.0 * acc;
        }
        for i in 0..m {
            a.work[i] = (-a.delta[i]).exp();
        }
        a.w[0] = 0.5;
        a.g[0] = 1.0;
        let mut j = 0.0;
        for k in 0..ni {
            let mut acc = 0.0;
            for q in 0..GL {
                let e = interp(&a.work, a, k, q);
                acc += a.weight[k * GL + q] * pw(a.abscissa[k * GL + q], n - 2.0) * e;
            }
            j += acc;
            a.w[k + 1] = (n - 1.0) * j / (2.0 * pw(r[k + 1], n - 1.0));
            a.g[k + 1] = 2.0 * a.w[k + 1] * a.delta[k + 1].exp();
        }
        a.phid[0] = 0.5 * a.phir[0];
        let mut kk = 0.0;
        for k in 0..ni {
            let mut acc = 0.0;
            for q in 0..GL {
                let wq = interp(&a.w, a, k, q);
                let fq = interp(&a.phir, a, k, q);
                acc += a.weight[k * GL + q] * pw(a.abscissa[k * GL + q], n / 2.0 - 1.0) * wq * fq;
            }
            kk += acc;
            a.phid[k + 1] = n / 2.0 * kk / pw(r[k + 1], n / 2.0);
        }
        a.pred[0] = 0.0;
        for i in 1..m {
            let gr = (n - 1.0) * (1.0 - a.g[i]) / r[i] - 2.0 * r[i] * a.g[i] * a.phir[i] * a.phir[i];
            let wf = a.w[i] * a.phir[i];
            a.pred[i] = 4.0 * r[i] * a.delta[i].exp() * (a.phid[i] * a.phid[i] - wf * wf) - a.w[i] * gr;
        }
    }
}

/// state advanced by RK4: u, the node radii (r[0] = 0 fixed) and the field
#[derive(Clone)]
pub struct State {
    pub u: f64,
    pub r: Vec<f64>,
    pub phi: Vec<f64>,
}

#[derive(Default)]
pub struct Work {
    /// fields at the start of the last step
    pub a0: Aux,
    aux: Aux,
    kr: [Vec<f64>; 4],
    kp: [Vec<f64>; 4],
    tr: Vec<f64>,
    tp: Vec<f64>,
    /// RK-weighted dg/du of the field equation, over the last step
    pub pbar: Vec<f64>,
}

impl Scheme {
    fn rhs(&self, r: &[f64], phi: &[f64], kr: &mut Vec<f64>, kp: &mut Vec<f64>, aux: &mut Aux) {
        self.eval(r, phi, aux);
        kr.resize(r.len(), 0.0);
        kp.resize(r.len(), 0.0);
        kr[0] = 0.0;
        for i in 1..r.len() {
            kr[i] = -aux.w[i];
        }
        kp[0] = if self.alg > 0 { 0.0 } else { aux.cen };
        kp[1..].copy_from_slice(&aux.phid[1..]);
        if self.eps > 0.0 {
            let p = self.dp;
            let c = binom_alt(p);
            let m = r.len();
            let sg = if (p / 2) % 2 == 0 { 1.0 } else { -1.0 };
            for i in 1..m {
                let s = i.saturating_sub(p / 2).max(1).min(m - p - 1);
                let d: f64 = (0..=p).map(|j| c[j] * phi[s + j]).sum();
                let h = if i + 1 < m { (r[i + 1] - r[i - 1]) / 2.0 } else { r[i] - r[i - 1] };
                kp[i] -= sg * self.eps / (2f64.powi(p as i32) * h) * d;
            }
        }
    }

    /// one RK4 step of size dt; wk.a0 holds the fields at the start afterwards
    pub fn step(&self, st: &mut State, dt: f64, wk: &mut Work) {
        let m = st.r.len();
        wk.tr.resize(m, 0.0);
        wk.tp.resize(m, 0.0);
        wk.pbar.resize(m, 0.0);
        let Work { a0, aux, kr, kp, tr, tp, pbar } = wk;
        let c = [0.5, 0.5, 1.0];
        let wt = [1.0 / 6.0, 1.0 / 3.0, 1.0 / 3.0, 1.0 / 6.0];
        self.rhs(&st.r, &st.phi, &mut kr[0], &mut kp[0], a0);
        for i in 0..m {
            pbar[i] = wt[0] * a0.pred[i];
        }
        for s in 1..4 {
            for i in 0..m {
                tr[i] = st.r[i] + c[s - 1] * dt * kr[s - 1][i];
                tp[i] = st.phi[i] + c[s - 1] * dt * kp[s - 1][i];
            }
            self.rhs(tr, tp, &mut kr[s], &mut kp[s], aux);
            for i in 0..m {
                pbar[i] += wt[s] * aux.pred[i];
            }
        }
        for i in 0..m {
            st.r[i] += dt / 6.0 * (kr[0][i] + 2.0 * kr[1][i] + 2.0 * kr[2][i] + kr[3][i]);
            st.phi[i] += dt / 6.0 * (kp[0][i] + 2.0 * kp[1][i] + 2.0 * kp[2][i] + kp[3][i]);
        }
        if self.alg > 0 {
            let l = lagrange_at(&st.r[1..1 + self.alg], 0.0);
            st.phi[0] = (0..self.alg).map(|j| l[j] * st.phi[1 + j]).sum();
        }
        st.u += dt;
    }
}

/// 8-point Lagrange interpolation of f given on the increasing nodes x at the points t
pub fn interp8(x: &[f64], f: &[f64], t: &[f64]) -> Vec<f64> {
    let m = x.len();
    let mut out = Vec::with_capacity(t.len());
    let mut k = 0usize;
    for &s in t {
        while k + 2 < m && x[k + 1] <= s {
            k += 1;
        }
        let st = k.saturating_sub(3).min(m - 8);
        let w = lagrange::<8>(&x[st..st + 8], s);
        out.push((0..8).map(|j| w[j] * f[st + j]).sum());
    }
    out
}
