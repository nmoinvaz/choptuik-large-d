//! Nodes: geometric grids about the smallest feature, interpolation between grids and removal at the center.

use crate::cone::{node_derivative, State};

/// Nodes s ((1 + 1/per)^j - 1) from 0 to edge, with the edge hit exactly.
pub fn geometric(s: f64, edge: f64, per: f64) -> Vec<f64> {
    let x = 1.0 + edge / s;
    let j = (x.ln() / (1.0 + 1.0 / per).ln()).ceil().max(12.0) as usize;
    let q = x.powf(1.0 / j as f64);
    (0..=j)
        .map(|k| {
            if k == j {
                edge
            } else {
                s * (q.powi(k as i32) - 1.0)
            }
        })
        .collect()
}

/// 8-point Lagrange interpolation of the columns of f[node * nm + k] from the increasing nodes x to t.
pub fn interp8(x: &[f64], f: &[f64], nm: usize, t: &[f64]) -> Vec<f64> {
    let m = x.len();
    let mut out = vec![0.0; t.len() * nm];
    let mut k = 0usize;
    for (i, &s) in t.iter().enumerate() {
        while k + 2 < m && x[k + 1] <= s {
            k += 1;
        }
        let st = k.saturating_sub(3).min(m - 8);
        for j in 0..8 {
            let mut w = 1.0;
            for a in 0..8 {
                if a != j {
                    w *= (s - x[st + a]) / (x[st + j] - x[st + a]);
                }
            }
            for c in 0..nm {
                out[i * nm + c] += w * f[(st + j) * nm + c];
            }
        }
    }
    out
}

/// First radius where |r d psi_0 / dr| reaches theta of its largest value.
pub fn feature_scale(r: &[f64], psi: &[f64], nl: usize, theta: f64) -> f64 {
    let psi0: Vec<f64> = psi.iter().step_by(nl).cloned().collect();
    let mut d = Vec::new();
    node_derivative(r, &psi0, 1, &mut d);
    let v: Vec<f64> = r.iter().zip(&d).map(|(x, d)| (x * d).abs()).collect();
    let top = v.iter().cloned().fold(0.0, f64::max);
    for i in 1..r.len() {
        if v[i] >= theta * top {
            let t = (theta * top - v[i - 1]) / (v[i] - v[i - 1]);
            return r[i - 1] + t.clamp(0.0, 1.0) * (r[i] - r[i - 1]);
        }
    }
    *r.last().unwrap()
}

/// Drops the node next to the center while it is closer to it than half a cell. Returns whether it did.
pub fn drop_inner(st: &mut State, nl: usize, nf: usize) -> bool {
    let mut changed = false;
    while st.r.len() > 12 && st.r[1] < 0.5 * (st.r[2] - st.r[1]) {
        st.r.remove(1);
        st.psi.drain(nl..2 * nl);
        st.f.drain(nf..2 * nf);
        changed = true;
    }
    changed
}
