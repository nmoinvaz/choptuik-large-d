use crate::cone::{interp8, phir_nodes, Scheme, State, Work};
use std::fmt::Write as _;

pub struct Params {
    pub n: f64,
    pub cfl: f64,
    pub umax: f64,
    pub nzero: usize,
    pub grid: usize,
    pub every: usize,
    /// black hole when 1 - g reaches this
    pub bh: f64,
    /// dispersed when M falls below this fraction of its running maximum
    pub disp: f64,
    /// undecided when the domain edge falls below this fraction of its start
    pub rmin: f64,
    pub maxsteps: usize,
    pub eps: f64,
    pub dp: usize,
    /// nodes per e-fold of radius for the geometric grid; 0 keeps a uniform grid
    pub adapt: f64,
    /// a feature counts when |r f_r| reaches this fraction of its maximum
    pub theta: f64,
    /// regrid when a cell is this many times the wanted size
    pub trig: f64,
    /// radius of the ingoing ray beyond which nodes are dropped (0 keeps all); it moves with the flow
    pub rcut: f64,
    /// write the fields at the first step at or after each of these u
    pub dump: Vec<f64>,
}

pub struct Out {
    pub rows: String,
    pub zeros: Vec<f64>,
    pub verdict: &'static str,
    pub mbh: f64,
    pub u: f64,
    pub steps: usize,
    pub regrids: usize,
    pub dumps: Vec<(f64, String)>,
}

fn cubic(t: &[f64; 4], f: &[f64; 4], x: f64) -> f64 {
    let mut s = 0.0;
    for j in 0..4 {
        let mut l = f[j];
        for m in 0..4 {
            if m != j {
                l *= (x - t[m]) / (t[j] - t[m]);
            }
        }
        s += l;
    }
    s
}

fn cubic_zero(t: &[f64; 4], f: &[f64; 4]) -> f64 {
    let (mut lo, mut hi) = (t[1], t[2]);
    let flo = cubic(t, f, lo);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if (cubic(t, f, mid) < 0.0) == (flo < 0.0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// radius of the innermost feature of the profile: first r where |r f_r| reaches theta of its maximum
fn feature_scale(r: &[f64], phi: &[f64], theta: f64) -> f64 {
    let fr = phir_nodes(r, phi);
    let psi: Vec<f64> = r.iter().zip(&fr).map(|(x, d)| (x * d).abs()).collect();
    let top = psi.iter().cloned().fold(0.0, f64::max);
    for i in 1..r.len() {
        if psi[i] >= theta * top {
            let t = (theta * top - psi[i - 1]) / (psi[i] - psi[i - 1]);
            return r[i - 1] + t.clamp(0.0, 1.0) * (r[i] - r[i - 1]);
        }
    }
    *r.last().unwrap()
}

/// geometric nodes s((1 + 1/N)^j - 1) from 0 to edge, with edge hit exactly
fn geometric(s: f64, edge: f64, n: f64) -> Vec<f64> {
    let x = 1.0 + edge / s;
    let j = (x.ln() / (1.0 + 1.0 / n).ln()).ceil().max(8.0) as usize;
    let q = x.powf(1.0 / j as f64);
    (0..=j).map(|k| if k == j { edge } else { s * (q.powi(k as i32) - 1.0) }).collect()
}

/// data: nodes r (r[0] = 0, increasing) and the field there
pub fn run(p: &Params, r0: Vec<f64>, phi0: Vec<f64>) -> Out {
    let sch = Scheme::new(p.n, p.eps, p.dp);
    let mut st = State { u: 0.0, r: r0, phi: phi0 };
    let mut wk = Work::default();
    let redge0 = *st.r.last().unwrap();
    let mut rows = String::new();
    writeln!(rows, "u,phir0,phi0,omg_max,M,redge,nodes,dt,cres").unwrap();
    let mut hist: Vec<(f64, f64)> = Vec::new();
    let mut zeros = Vec::new();
    let mut mmax = 0.0f64;
    let mut mbh = 0.0f64;
    let mut rcut = p.rcut;
    let mut ohist: Vec<f64> = Vec::new();
    let (mut steps, mut regrids) = (0usize, 0usize);
    let verdict;
    let mut prev: Option<(Vec<f64>, f64, Vec<f64>)> = None;
    let mut cres = f64::NAN;
    let mut dumps = Vec::new();
    let mut dpend: Vec<f64> = p.dump.clone();
    dpend.reverse();
    loop {
        let mut changed = false;
        while st.r.len() > 9 && st.r[1] < 0.5 * (st.r[2] - st.r[1]) {
            st.r.remove(1);
            st.phi.remove(1);
            changed = true;
        }
        if rcut > 0.0 {
            let keep = st.r.iter().position(|&x| x > rcut).map_or(st.r.len(), |i| (i + 4).min(st.r.len()));
            if keep < st.r.len() && keep >= 16 {
                st.r.truncate(keep);
                st.phi.truncate(keep);
                changed = true;
            }
        }
        if p.adapt > 0.0 {
            let s = feature_scale(&st.r, &st.phi, p.theta);
            let worst = (0..st.r.len() - 1)
                .map(|i| (st.r[i + 1] - st.r[i]) * p.adapt / (s + st.r[i]))
                .fold(0.0, f64::max);
            if worst > p.trig || regrids == 0 {
                let phi00 = st.phi[0];
                let edge = *st.r.last().unwrap();
                let rn = geometric(s, edge, p.adapt);
                let shifted: Vec<f64> = st.phi.iter().map(|x| x - phi00).collect();
                let mut pn = interp8(&st.r, &shifted, &rn);
                pn.iter_mut().for_each(|x| *x += phi00);
                st.r = rn;
                st.phi = pn;
                regrids += 1;
                changed = true;
            }
        }
        if p.adapt <= 0.0 && st.r.len() <= p.grid / 2 + 1 {
            let phi00 = st.phi[0];
            let nn = p.grid;
            let edge = *st.r.last().unwrap();
            let rn: Vec<f64> = (0..=nn).map(|j| edge * j as f64 / nn as f64).collect();
            let shifted: Vec<f64> = st.phi.iter().map(|x| x - phi00).collect();
            let mut pn = interp8(&st.r, &shifted, &rn);
            pn.iter_mut().for_each(|x| *x += phi00);
            st.r = rn;
            st.phi = pn;
            regrids += 1;
            changed = true;
        }
        if changed {
            prev = None;
        }
        let h = (1..st.r.len()).map(|i| st.r[i] - st.r[i - 1]).fold(f64::INFINITY, f64::min);
        let dt = p.cfl * h;
        let rs = st.r.clone();
        let st_phi_start = st.phi.clone();
        sch.step(&mut st, dt, &mut wk);
        steps += 1;
        let a = &wk.a0;
        if rcut > 0.0 {
            let j = rs.iter().position(|&x| x >= rcut).unwrap_or(rs.len() - 1).max(1);
            let t = ((rcut - rs[j - 1]) / (rs[j] - rs[j - 1])).clamp(0.0, 1.0);
            rcut -= dt * (a.w[j - 1] + t * (a.w[j] - a.w[j - 1]));
            if rcut <= rs[1] {
                rcut = rs[1];
            }
        }
        let u = st.u - dt;
        let omg = a.g.iter().map(|g| 1.0 - g).fold(f64::NEG_INFINITY, f64::max);
        let m = (1..rs.len()).map(|i| rs[i] * a.phir[i].abs()).fold(0.0, f64::max);
        mmax = mmax.max(m);
        let ib = (0..rs.len()).max_by(|&i, &j| (1.0 - a.g[i]).total_cmp(&(1.0 - a.g[j]))).unwrap();
        if omg.is_finite() {
            mbh = omg * rs[ib].powf(p.n - 1.0) / 2.0;
        }
        if let Some((pg, pdt, pp)) = &prev {
            let mut worst = 0.0f64;
            let mut scale = 0.0f64;
            for i in 1..rs.len() {
                let dg = (a.g[i] - pg[i]) / pdt;
                worst = worst.max((dg - pp[i]).abs());
                scale = scale.max(dg.abs());
            }
            cres = worst / scale.max(1e-300);
        }
        prev = Some((a.g.clone(), dt, wk.pbar.clone()));
        hist.push((u, a.phir[0]));
        let k = hist.len();
        if k >= 4 && (hist[k - 3].1 < 0.0) != (hist[k - 2].1 < 0.0) {
            let t = [hist[k - 4].0, hist[k - 3].0, hist[k - 2].0, hist[k - 1].0];
            let f = [hist[k - 4].1, hist[k - 3].1, hist[k - 2].1, hist[k - 1].1];
            zeros.push(cubic_zero(&t, &f));
        }
        if k > 8 {
            hist.drain(..k - 8);
        }
        if steps % p.every == 0 {
            writeln!(rows, "{:.15e},{:.15e},{:.15e},{:.6e},{:.6e},{:.6e},{},{:.3e},{:.3e}", u, a.phir[0], st.phi[0], omg, m,
                st.r.last().unwrap(), st.r.len(), dt, cres).unwrap();
        }
        while dpend.last().map_or(false, |&d| u >= d) {
            dpend.pop();
            let mut t = String::from("r,phi,phir,phid,w,g,pred\n");
            for i in 0..rs.len() {
                writeln!(t, "{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e}", rs[i], st_phi_start[i], a.phir[i], a.phid[i], a.w[i], a.g[i], a.pred[i]).unwrap();
            }
            dumps.push((u, t));
        }
        if !(omg.is_finite() && m.is_finite() && st.phi.iter().all(|x| x.is_finite())) {
            let rising = ohist.len() >= 10 && ohist[ohist.len() - 1] >= 0.5 && ohist[ohist.len() - 1] > ohist[ohist.len() - 10];
            verdict = if rising { "black_hole" } else { "undecided_nan" };
            mbh = f64::NAN;
            break;
        }
        ohist.push(omg);
        if omg >= p.bh {
            verdict = "black_hole";
            break;
        }
        if mmax > 0.0 && m < p.disp * mmax && u > 0.0 {
            verdict = "dispersed";
            break;
        }
        if zeros.len() >= p.nzero {
            verdict = "zeros";
            break;
        }
        if *st.r.last().unwrap() < p.rmin * redge0 {
            let rising = ohist.len() >= 10 && ohist[ohist.len() - 1] >= 0.5 && ohist[ohist.len() - 1] > ohist[ohist.len() - 10];
            verdict = if rising { "black_hole" } else { "undecided_scale" };
            if rising {
                mbh = f64::NAN;
            }
            break;
        }
        if st.u >= p.umax || steps >= p.maxsteps {
            verdict = "undecided_limit";
            break;
        }
    }
    Out { rows, zeros, verdict, mbh, u: st.u, steps, regrids, dumps }
}
