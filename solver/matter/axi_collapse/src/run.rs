//! Evolution of data on the first cone until a black hole forms or the field has left.

use crate::basis::{scaled, Basis};
use crate::cone::{Aux, Cone, State, Stepper};
use crate::grid::{drop_inner, feature_scale, geometric, interp8};
use std::io::Write;

/// The scalar field on the first cone, as a function of r and y.
#[derive(Clone, Copy, Debug)]
pub enum Data {
    /// eq. (psieps) of arXiv:2404.15839, d = 1, t0 = -5: a pulse stretched along the axis by eps
    Pulse { p: f64, eps: f64 },
    /// a Gaussian shell at r0 of width w with an l = 2 part of relative size eps
    Shell { p: f64, eps: f64, r0: f64, w: f64 },
}

impl Data {
    pub fn value(&self, n: f64, r: f64, y: f64) -> f64 {
        match *self {
            Data::Pulse { p, eps } => {
                let (t0, a) = (-5.0f64, 1.0 - eps * y * y);
                let g = |s: f64| s * (-a * s * s).exp();
                if r == 0.0 {
                    p * (1.0 - 2.0 * a * t0 * t0) * (-a * t0 * t0).exp()
                } else {
                    p * (g(t0 + 2.0 * r) - g(t0)) / (2.0 * r)
                }
            }
            Data::Shell { p, eps, r0, w } => {
                let x = (r - r0) / w;
                let alpha = 0.5 * (n - 1.0);
                p * (-x * x).exp() * (1.0 + eps * scaled(2, alpha, y, 0) * (r / r0).powi(2))
            }
        }
    }

    /// Coefficients at the nodes r.
    pub fn sample(&self, n: f64, basis: &Basis, r: &[f64]) -> Vec<f64> {
        let (ny, nl) = (basis.y.len(), basis.s.len);
        let mut out = vec![0.0; r.len() * nl];
        for (i, &x) in r.iter().enumerate() {
            let v: Vec<f64> = basis.y.iter().map(|&y| self.value(n, x, y)).collect();
            for k in 0..nl {
                out[i * nl + k] = (0..ny).map(|j| basis.s.a[k * ny + j] * v[j]).sum();
            }
            if x == 0.0 {
                out[i * nl + 1..(i + 1) * nl].fill(0.0);
            }
        }

        out
    }
}

#[derive(Clone, Debug)]
pub struct Params {
    /// time step from each node's own spacing and ray speed, not the smallest spacing and the fastest ray
    pub local: bool,
    pub cfl: f64,
    /// nodes per e-fold of radius
    pub per: f64,
    pub theta: f64,
    pub trig: f64,
    pub rmax: f64,
    pub umax: f64,
    /// black hole when the sphere average of the compactness reaches this
    pub bh: f64,
    /// black hole when the largest gam reaches this
    pub gbh: f64,
    /// dispersed when the compactness is below this and r psi_r has fallen to a fifth of its largest
    pub disp: f64,
    /// undecided when the domain edge falls below this
    pub rmin: f64,
    pub maxsteps: usize,
    /// history row every so many steps
    pub every: usize,
    /// snapshots every `dtau` in -ln(ustar - u)
    pub ustar: f64,
    pub dtau: f64,
}

impl Default for Params {
    fn default() -> Self {
        Params {
            local: false,
            cfl: 0.25,
            per: 60.0,
            theta: 0.1,
            trig: 1.6,
            rmax: 5.5,
            umax: 30.0,
            bh: 0.85,
            gbh: f64::INFINITY,
            disp: 0.01,
            rmin: 1e-7,
            maxsteps: 2_000_000,
            every: 20,
            ustar: 0.0,
            dtau: 0.05,
        }
    }
}

pub struct Outcome {
    pub verdict: &'static str,
    pub u: f64,
    pub mass: f64,
    pub steps: usize,
    pub regrids: usize,
    pub comp_top: f64,
    /// largest gam met, its y and the time
    pub gam_top: (f64, f64, f64),
    /// r d gam / dr where it was largest on the cone of largest gam, with its r and y
    pub grow: (f64, f64, f64),
    /// largest |psi_0,r| at the center and when it was there
    pub tmax: f64,
    pub utmax: f64,
    /// zeros of the central field psi_0(u, 0)
    pub zeros: Vec<f64>,
    /// largest |coefficient| of degree l >= 2 met in psi and f
    pub aspherical: f64,
}

/// index of the largest value
fn at(v: &[f64]) -> usize {
    (0..v.len()).fold(0, |best, i| if v[i] > v[best] { i } else { best })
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

pub fn initial_state(p: &Params, cone: &Cone, data: &Data) -> State {
    let (n, basis) = (cone.n, &cone.basis);
    let fine: Vec<f64> = (0..=4000).map(|i| p.rmax * i as f64 / 4000.0).collect();
    let psi = data.sample(n, basis, &fine);
    let s = feature_scale(&fine, &psi, basis.s.len, p.theta);
    let r = geometric(s, p.rmax, p.per);
    let psi = data.sample(n, basis, &r);
    let f = vec![0.0; r.len() * basis.f.len];
    let mut st = State { u: 0.0, r, psi, f };
    cone.filter_state(&mut st);
    st
}

fn write_snapshot(out: &mut dyn Write, st: &State) {
    let head = [
        st.u,
        st.r.len() as f64,
        st.psi.len() as f64 / st.r.len() as f64,
        st.f.len() as f64 / st.r.len() as f64,
    ];
    for v in head.iter().chain(&st.r).chain(&st.psi).chain(&st.f) {
        out.write_all(&v.to_le_bytes()).expect("write snapshot");
    }
}

/// The smallest of spacing / (2 speed) over the nodes, with the speeds of the last cone at the radii `at`.
fn local_step(r: &[f64], at: &[f64], speed: &[f64]) -> f64 {
    let mut j = 0;
    let mut best = f64::INFINITY;
    for i in 1..r.len() {
        while j + 1 < at.len() && at[j] < r[i] {
            j += 1;
        }
        let v = (-speed[j.saturating_sub(1)]).max(-speed[j]).max(0.5);
        let gap = if i + 1 < r.len() {
            (r[i] - r[i - 1]).min(r[i + 1] - r[i])
        } else {
            r[i] - r[i - 1]
        };
        best = best.min(gap / (2.0 * v));
    }
    best
}

pub fn evolve(
    p: &Params,
    cone: &mut Cone,
    mut st: State,
    mut history: Option<&mut dyn Write>,
    mut snaps: Option<&mut dyn Write>,
) -> Outcome {
    let (nl, nf) = (cone.basis.s.len, cone.basis.f.len);
    let n = cone.n;
    let mut aux = Aux::default();
    let mut stepper = Stepper::new();
    let mut out = Outcome {
        verdict: "undecided_limit",
        u: 0.0,
        mass: f64::NAN,
        steps: 0,
        regrids: 0,
        comp_top: 0.0,
        gam_top: (0.0, 0.0, 0.0),
        grow: (0.0, 0.0, 0.0),
        tmax: 0.0,
        utmax: 0.0,
        zeros: Vec::new(),
        aspherical: 0.0,
    };
    let mut hist: Vec<(f64, f64)> = Vec::new();
    let mut rpsi_top = 0.0f64;
    let mut next_tau = f64::NEG_INFINITY;
    let mut last_r: Vec<f64> = Vec::new();
    if let Some(h) = history.as_deref_mut() {
        writeln!(
            h,
            "u,dt,nodes,edge,psi0,psi0_r,comp,comp_y,rpsi,psi2,f2,r_comp,r_compy,y_compy,gam,gam_y,grow,grow_r,grow_y"
        )
        .unwrap();
    }
    loop {
        if drop_inner(&mut st, nl, nf) {
            cone.filter_state(&mut st);
        }
        let s = feature_scale(&st.r, &st.psi, nl, p.theta);
        let worst = (0..st.r.len() - 1)
            .map(|i| (st.r[i + 1] - st.r[i]) * p.per / (s + st.r[i]))
            .fold(0.0, f64::max);
        if worst > p.trig {
            let edge = *st.r.last().unwrap();
            let r = geometric(s, edge, p.per);
            st.psi = interp8(&st.r, &st.psi, nl, &r);
            st.f = interp8(&st.r, &st.f, nf, &r);
            st.r = r;
            cone.filter_state(&mut st);
            out.regrids += 1;
        }
        let h = (1..st.r.len())
            .map(|i| st.r[i] - st.r[i - 1])
            .fold(f64::INFINITY, f64::min);
        // the nodes move at the speed of the most ingoing ray, 1 / 2 in flat space
        let fastest = aux.speed.iter().fold(0.5f64, |m, v| m.max(-v));
        let mut dt = if p.local && !last_r.is_empty() {
            p.cfl * local_step(&st.r, &last_r, &aux.speed)
        } else {
            p.cfl * h / (2.0 * fastest)
        };
        if st.u + dt > p.umax {
            dt = p.umax - st.u;
        }
        let u0 = st.u;
        let psi00 = st.psi[0];
        if let Some(s) = snaps.as_deref_mut() {
            let tau = if p.ustar > u0 {
                -(p.ustar - u0).ln()
            } else {
                f64::INFINITY
            };
            if tau >= next_tau && tau.is_finite() {
                write_snapshot(s, &st);
                next_tau = if next_tau.is_finite() {
                    next_tau + p.dtau
                } else {
                    tau + p.dtau
                };
            }
        }
        let edge = *st.r.last().unwrap();
        let nodes = st.r.len();
        let r_old = st.r.clone();
        if p.local {
            last_r.clone_from(&r_old);
        }
        let psi_amp = st
            .psi
            .chunks_exact(nl)
            .flat_map(|c| c[1..].iter())
            .fold(0.0f64, |a, b| a.max(b.abs()));
        let f_amp = st.f.iter().fold(0.0f64, |a, b| a.max(b.abs()));
        let psi2 = if nl > 1 {
            st.psi
                .iter()
                .skip(1)
                .step_by(nl)
                .fold(0.0f64, |a, b| a.max(b.abs()))
        } else {
            0.0
        };
        let f2 = if nf > 0 {
            st.f.iter().step_by(nf).fold(0.0f64, |a, b| a.max(b.abs()))
        } else {
            0.0
        };
        out.aspherical = out.aspherical.max(psi_amp).max(f_amp);
        stepper.step(cone, &mut st, dt, None, &mut aux);
        out.steps += 1;
        // aux holds the cone at the start of the step
        let psir0 = aux.psir[0];
        let comp = aux.comp.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let comp_y = aux
            .comp_max
            .iter()
            .cloned()
            .fold(f64::NEG_INFINITY, f64::max);
        let rpsi = (0..nodes)
            .map(|i| r_old[i] * aux.psir[i * nl].abs())
            .fold(0.0, f64::max);
        rpsi_top = rpsi_top.max(rpsi);
        if comp.is_finite() {
            out.comp_top = out.comp_top.max(comp);
        }
        let (gam, gam_y) = aux.gam_top;
        if gam.is_finite() && gam > out.gam_top.0 {
            out.gam_top = (gam, gam_y, u0);
            out.grow = aux.grow;
        }
        if psir0.abs() > out.tmax {
            out.tmax = psir0.abs();
            out.utmax = u0;
        }
        hist.push((u0, psi00));
        let k = hist.len();
        if k >= 4 && (hist[k - 3].1 < 0.0) != (hist[k - 2].1 < 0.0) {
            let t = [hist[k - 4].0, hist[k - 3].0, hist[k - 2].0, hist[k - 1].0];
            let f = [hist[k - 4].1, hist[k - 3].1, hist[k - 2].1, hist[k - 1].1];
            out.zeros.push(cubic_zero(&t, &f));
        }
        if k > 8 {
            hist.drain(..k - 8);
        }
        if out.steps % p.every == 0 || gam >= p.gbh {
            if let Some(h) = history.as_deref_mut() {
                write!(h, "{u0:.15e},{dt:.3e},{nodes},{edge:.6e},{psi00:.12e},{psir0:.12e},{comp:.6e},{comp_y:.6e},{rpsi:.6e},{psi2:.9e},{f2:.9e},{:.6e},{:.6e},{:.6}", r_old[at(&aux.comp)], r_old[at(&aux.comp_max)], aux.comp_y[at(&aux.comp_max)]).unwrap();
                writeln!(
                    h,
                    ",{gam:.9e},{gam_y:.6},{:.6e},{:.9e},{:.6}",
                    aux.grow.0, aux.grow.1, aux.grow.2
                )
                .unwrap();
            }
        }
        out.u = st.u;
        let finite = comp.is_finite()
            && st.psi.iter().all(|x| x.is_finite())
            && st.f.iter().all(|x| x.is_finite());
        if comp >= p.bh {
            out.verdict = "black_hole";
            if let Some(i) = aux.comp.iter().position(|&c| c >= p.bh) {
                out.mass = r_old[i].powf(n - 1.0) * aux.comp[i] / 2.0;
            }
            break;
        }
        if gam >= p.gbh {
            out.verdict = "black_hole_gam";
            out.mass = aux.grow.1.powf(n - 1.0) / 2.0;
            break;
        }
        if !finite {
            out.verdict = if out.comp_top > 0.7 && p.gbh == f64::INFINITY {
                "black_hole_nan"
            } else {
                "undecided_nan"
            };
            break;
        }
        if u0 > 1.0 && comp < p.disp && rpsi < 0.2 * rpsi_top {
            out.verdict = "dispersed";
            break;
        }
        if *st.r.last().unwrap() < p.rmin {
            out.verdict = "undecided_edge";
            break;
        }
        if st.u >= p.umax || out.steps >= p.maxsteps {
            break;
        }
    }
    out
}
