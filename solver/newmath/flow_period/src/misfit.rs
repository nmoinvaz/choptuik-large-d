//! The closing error of the flow at a held half period, as a server for the least-squares script
//! `solver/newmath/period_scan4.py`. The script sends one command per line on stdin and each answer is one line on stdout.
//!
//! With the half period h held there is one equation more than unknowns, so the residual of the pieces has a minimum
//! above zero except at a solution. The norm of the residual is an integral over the light ray, not a sum over unknowns
//! (`Norm`), so it does not change with the grid.
//!
//!   jac DIR          choose the time steps, write the residual, the piece matrices and the norms into DIR
//!   try FILE LAM [R] the residual at u + LAM * (the f64 step in FILE, piece after piece), on the held time steps; R gets
//!                    its hi parts as f64
//!   accept           keep the last try
//!   h VALUE          set the half period
//!   blend PATH W Q   u_j = (1 - W) u_j + W u'_(j+Q), u' the pieces of the state in PATH (same grid spec and piece count),
//!                    with the sign of the half period's return when j + Q wraps past the last piece
//!   regrid           choose the grids again from the state
//!   eval             the residual at the state, with new time steps
//!   save PATH, quit
use crate::grid::{f, Grid};
use crate::{carry, jacobian, Rows, Sol};
use multidouble::dd::DD;
use rayon::prelude::*;
use std::io::{BufRead, Write};

/// The squared norm of a function on a light ray from its unknowns: the points of the domains with the integral weights of
/// Clenshaw and Curtis (∫ e² dX over 0 ≤ X ≤ e^-x1), and the part on the cone as its Taylor coefficients with the weight of
/// the disc |ln X| ≤ xs (their sum of squares, times the length 1 - e^-x1 of the cone's share) and the value at the
/// series' edge with the weight of that point.
pub struct Norm {
    pub wn: Vec<f64>,
    pub tail: Vec<f64>,
    pub rows: usize,
}

fn cc(n: usize) -> Vec<f64> {
    let m = n - 1;
    (0..=m)
        .map(|k| {
            let th = std::f64::consts::PI * k as f64 / m as f64;
            let s: f64 = (1..=m / 2).map(|j| (if 2 * j == m { 1.0 } else { 2.0 }) * (2.0 * j as f64 * th).cos() / (4.0 * (j * j) as f64 - 1.0)).sum();
            (if k == 0 || k == m { 1.0 } else { 2.0 }) / m as f64 * (1.0 - s)
        })
        .collect()
}

pub fn norm(g: &Grid) -> Norm {
    let mut w = vec![0.0; g.m];
    let c = cc(g.core.n);
    let half = g.x[g.core.n - 1].hi / 2.0;
    for q in 0..g.core.n {
        w[q] += half * c[q];
    }
    for d in &g.doms {
        let n = d.log.n;
        let c = cc(n);
        let width = g.x[d.lo + n - 1].hi.ln() - g.x[d.lo].hi.ln();
        for q in 0..n {
            w[d.lo + q] += width / 2.0 * c[q] * g.x[d.lo + q].hi;
        }
    }
    let k1 = g.sp.k + 1;
    let lc = 1.0 - (-g.sp.x1).exp();
    let mut tail = vec![0.0; (k1 + 1) * k1];
    for j in 0..k1 {
        tail[j] = w[g.m - 1].sqrt() * g.v[j].hi;
        tail[(j + 1) * k1 + j] = lc.sqrt();
    }
    Norm { wn: w[..g.m - 1].iter().map(|v| v.sqrt()).collect(), tail, rows: k1 + 1 }
}

impl Norm {
    /// the squared norm of the unknowns `u` of the grid
    pub fn sq(&self, u: &[DD]) -> f64 {
        let m1 = self.wn.len();
        let a: f64 = (0..m1).map(|i| (self.wn[i] * u[i].hi).powi(2)).sum();
        let k1 = u.len() - m1;
        let b: f64 = (0..self.rows).map(|r| (0..k1).map(|j| self.tail[r * k1 + j] * u[m1 + j].hi).sum::<f64>().powi(2)).sum();
        a + b
    }
}

/// the matrix of each piece from its start to the start of the next, carried to that grid: hi parts, row-major
fn blocks(s: &Sol, maps: &[Rows], fr: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let (n, t) = (s.s(), s.h / f(s.s() as f64));
    (0..n)
        .into_par_iter()
        .map(|j| {
            let (g, k) = (&s.g[j], (j + 1) % n);
            let (a, b) = jacobian(g, &s.u[j], t, &fr[j]);
            let (mm, m2) = (g.mm, s.g[k].mm);
            let mut hi = vec![0.0; m2 * mm];
            for c in 0..mm {
                let v: Vec<DD> = (0..mm).map(|i| DD { hi: a[i * mm + c], lo: b[i * mm + c] }).collect();
                for (i, x) in carry(&maps[j], &v, g.m - 1).iter().enumerate() {
                    hi[i * mm + c] = x.hi;
                }
            }
            hi
        })
        .collect()
}

fn bytes(v: impl Iterator<Item = f64>) -> Vec<u8> {
    v.flat_map(|x| x.to_le_bytes()).collect()
}

struct State {
    s: Sol,
    maps: Vec<Rows>,
    fr: Vec<Vec<f64>>,
    norms: Vec<Norm>,
    rtol: f64,
    fine: f64,
    trial: Option<Vec<Vec<DD>>>,
}

impl State {
    fn new(s: Sol, rtol: f64, fine: f64) -> State {
        let maps = s.maps();
        let norms = s.g.iter().map(|g| norm(g)).collect();
        State { s, maps, fr: Vec::new(), norms, rtol, fine, trial: None }
    }
    fn rebuild(&mut self) {
        self.maps = self.s.maps();
        self.norms = self.s.g.iter().map(|g| norm(g)).collect();
    }
    /// (squared norm of the residual, its largest entry, the misfit) of the residual r at the state's half period
    fn measure(&self, u: &[Vec<DD>], r: &[Vec<DD>]) -> (f64, f64, f64) {
        let n = self.s.s();
        let rn: f64 = (0..n).map(|j| self.norms[(j + 1) % n].sq(&r[j])).sum();
        let un: f64 = (0..n).map(|j| self.norms[j].sq(&u[j])).sum();
        let big = r.iter().flatten().fold(0.0f64, |a, v| a.max(v.hi.abs()));
        (rn, big, n as f64 * rn.sqrt() / (self.s.h.hi * un.sqrt()))
    }
    fn run(&mut self, line: &str) -> Result<String, String> {
        let w: Vec<&str> = line.split_whitespace().collect();
        match w[0] {
            "jac" => {
                self.rebuild();
                let e = self.s.ends(&mut self.fr, false, self.rtol).ok_or("the state cannot be evolved")?;
                let r = self.s.residual(&self.maps, &e);
                let j = blocks(&self.s, &self.maps, &self.fr);
                let dir = w[1];
                let n = self.s.s();
                std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
                let mut meta = format!("{n} {:e} {:e}\n", self.s.h.hi, self.s.dim.hi + 2.0);
                for q in [self.s.g.iter().map(|g| g.mm).collect::<Vec<_>>(), self.s.g.iter().map(|g| g.m - 1).collect(), self.norms.iter().map(|n| n.rows).collect()] {
                    meta += &format!("{}\n", q.iter().map(|v| v.to_string()).collect::<Vec<_>>().join(" "));
                }
                let w = |name: &str, b: Vec<u8>| std::fs::write(format!("{dir}/{name}"), b).map_err(|e| e.to_string());
                w("r.bin", bytes(r.iter().flatten().map(|v| v.hi)))?;
                w("J.bin", bytes(j.iter().flatten().copied()))?;
                w("Q.bin", bytes(self.norms.iter().flat_map(|q| q.wn.iter().chain(&q.tail)).copied()))?;
                w("u.bin", bytes(self.s.u.iter().flatten().map(|v| v.hi)))?;
                w("phase.bin", bytes(self.s.phase().iter().map(|v| v.hi)))?;
                std::fs::write(format!("{dir}/meta.txt"), meta).map_err(|e| e.to_string())?;
                let (rn, big, mu) = self.measure(&self.s.u, &r);
                Ok(format!("rn2 {rn:.6e} rmax {big:.3e} mu {mu:.6e} steps {}", self.fr.iter().map(|v| v.len()).sum::<usize>()))
            }
            "try" => {
                let raw = std::fs::read(w[1]).map_err(|e| e.to_string())?;
                let lam: f64 = w[2].parse().map_err(|_| "lam")?;
                let mut it = raw.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap()));
                if raw.len() != 8 * self.s.u.iter().map(|u| u.len()).sum::<usize>() {
                    return Err("step has the wrong length".into());
                }
                let u: Vec<Vec<DD>> = self.s.u.iter().map(|u| u.iter().map(|a| *a + f(it.next().unwrap() * lam)).collect()).collect();
                let old = std::mem::replace(&mut self.s.u, u.clone());
                let mut fr = self.fr.clone();
                let e = self.s.ends(&mut fr, true, self.rtol);
                let res = e.map(|e| self.s.residual(&self.maps, &e));
                self.s.u = old;
                match res {
                    Some(r) => {
                        let (rn, big, mu) = self.measure(&u, &r);
                        if let Some(out) = w.get(3) {
                            std::fs::write(out, bytes(r.iter().flatten().map(|v| v.hi))).map_err(|e| e.to_string())?;
                        }
                        self.trial = Some(u);
                        Ok(format!("rn2 {rn:.6e} rmax {big:.3e} mu {mu:.6e}"))
                    }
                    None => Ok("fail".into()),
                }
            }
            "accept" => {
                self.s.u = self.trial.take().ok_or("no trial")?;
                Ok("kept".into())
            }
            "h" => {
                self.s.h = DD::parse(w[1]).map_err(|_| "h")?;
                Ok(format!("h {:e}", self.s.h.hi))
            }
            "blend" => {
                let o = Sol::load(w[1]);
                let (wt, q): (f64, usize) = (w[2].parse().map_err(|_| "W")?, w[3].parse().map_err(|_| "Q")?);
                let n = self.s.s();
                if o.s() != n || o.sp != self.s.sp {
                    return Err("the other state has another piece count or grid spec".into());
                }
                for j in 0..n {
                    let (t, sg) = ((j + q) % n, if (j + q) / n % 2 == 1 { -1.0 } else { 1.0 });
                    let v = self.s.g[j].take(&o.g[t], &o.u[t]);
                    for (a, b) in self.s.u[j].iter_mut().zip(&v) {
                        *a = *a * f(1.0 - wt) + *b * f(wt * sg);
                    }
                }
                Ok("blended".into())
            }
            "regrid" => {
                let ch = self.s.regrid(self.fine);
                self.rebuild();
                Ok(if ch { "changed" } else { "same" }.into())
            }
            "eval" => {
                self.rebuild();
                let e = self.s.ends(&mut self.fr, false, self.rtol).ok_or("the state cannot be evolved")?;
                let r = self.s.residual(&self.maps, &e);
                let (rn, big, mu) = self.measure(&self.s.u, &r);
                Ok(format!("rn2 {rn:.6e} rmax {big:.3e} mu {mu:.6e} steps {}", self.fr.iter().map(|v| v.len()).sum::<usize>()))
            }
            "save" => {
                self.s.save(w[1]);
                Ok("saved".into())
            }
            c => Err(format!("unknown command {c}")),
        }
    }
}

pub fn serve(s: Sol, rtol: f64, fine: f64) {
    let mut st = State::new(s, rtol, fine);
    let out = std::io::stdout();
    for line in std::io::stdin().lock().lines() {
        let line = line.unwrap();
        if line.trim().is_empty() {
            continue;
        }
        if line.trim() == "quit" {
            break;
        }
        let a = match st.run(&line) {
            Ok(v) => format!("ok {v}"),
            Err(e) => format!("err {e}"),
        };
        let mut o = out.lock();
        writeln!(o, "{a}").unwrap();
        o.flush().unwrap();
    }
}
