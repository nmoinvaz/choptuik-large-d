//! Exact fields for the tests: manufactured solutions of the full equations and waves of flat space.

use crate::basis::scaled;
use crate::cone::Forcing;
use crate::eqs::{self, Drop, Jet};
use std::ops::{Add, Mul, Sub};

/// Value, first and second derivatives in (u, r, y); h is ordered uu, ur, uy, rr, ry, yy.
#[derive(Clone, Copy)]
pub struct J2 {
    pub v: f64,
    pub d: [f64; 3],
    pub h: [f64; 6],
}

const PAIR: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];

impl J2 {
    pub fn c(v: f64) -> J2 {
        J2 {
            v,
            d: [0.0; 3],
            h: [0.0; 6],
        }
    }
    pub fn var(v: f64, i: usize) -> J2 {
        let mut x = J2::c(v);
        x.d[i] = 1.0;
        x
    }
    fn map(self, f: f64, f1: f64, f2: f64) -> J2 {
        J2 {
            v: f,
            d: std::array::from_fn(|i| f1 * self.d[i]),
            h: std::array::from_fn(|k| {
                let (i, j) = PAIR[k];
                f1 * self.h[k] + f2 * self.d[i] * self.d[j]
            }),
        }
    }
    pub fn exp(self) -> J2 {
        let e = self.v.exp();
        self.map(e, e, e)
    }
    pub fn sin(self) -> J2 {
        let (s, c) = self.v.sin_cos();
        self.map(s, c, -s)
    }
    pub fn cos(self) -> J2 {
        let (s, c) = self.v.sin_cos();
        self.map(c, -s, -c)
    }
}

impl Add for J2 {
    type Output = J2;
    fn add(self, o: J2) -> J2 {
        J2 {
            v: self.v + o.v,
            d: std::array::from_fn(|i| self.d[i] + o.d[i]),
            h: std::array::from_fn(|i| self.h[i] + o.h[i]),
        }
    }
}
impl Sub for J2 {
    type Output = J2;
    fn sub(self, o: J2) -> J2 {
        J2 {
            v: self.v - o.v,
            d: std::array::from_fn(|i| self.d[i] - o.d[i]),
            h: std::array::from_fn(|i| self.h[i] - o.h[i]),
        }
    }
}
impl Mul for J2 {
    type Output = J2;
    fn mul(self, o: J2) -> J2 {
        J2 {
            v: self.v * o.v,
            d: std::array::from_fn(|i| self.d[i] * o.v + self.v * o.d[i]),
            h: std::array::from_fn(|k| {
                let (i, j) = PAIR[k];
                self.h[k] * o.v + self.v * o.h[k] + self.d[i] * o.d[j] + self.d[j] * o.d[i]
            }),
        }
    }
}
impl Mul<J2> for f64 {
    type Output = J2;
    fn mul(self, o: J2) -> J2 {
        J2::c(self) * o
    }
}

/// Fields analytic in t = u + r, r^2 and z^2 = (r y)^2, so regular on the axis and at the center.
pub struct Manufactured {
    pub n: f64,
    /// makes the angular content infinite: exp(eps z^2)
    pub eps: f64,
    pub amp: f64,
}

pub struct Fields {
    pub psi: J2,
    pub f: J2,
    pub gam: J2,
    pub b: J2,
    pub bb: J2,
}

impl Manufactured {
    pub fn fields(&self, u: f64, r: f64, y: f64) -> Fields {
        let (u, r, y) = (J2::var(u, 0), J2::var(r, 1), J2::var(y, 2));
        let t = u + r;
        let rho = r * r;
        let z = r * y;
        let w = ((-1.0) * rho + self.eps * (z * z)).exp();
        let a = self.amp;
        let psi = a * (1.3 * t).cos() * w
            + (0.6 * a) * t.sin() * (z * z - (1.0 / (self.n + 1.0)) * rho) * w;
        let f = (0.8 * a) * (0.9 * t + J2::c(0.4)).sin() * rho * w;
        let gam = (0.9 * a) * (J2::c(1.0) + 0.5 * t.cos()) * rho * w;
        let bb = J2::c(0.5) + (0.7 * a) * (0.7 * t).cos() * rho * w;
        let b = (0.9 * a) * (t + J2::c(1.0)).sin() * z * w;
        Fields { psi, f, gam, b, bb }
    }
}

pub fn jet_of(r: f64, y: f64, x: &Fields) -> Jet {
    Jet {
        r,
        y,
        f: x.f.v,
        f_r: x.f.d[1],
        f_y: x.f.d[2],
        f_ry: x.f.h[4],
        f_yy: x.f.h[5],
        psi_r: x.psi.d[1],
        psi_y: x.psi.d[2],
        psi_ry: x.psi.h[4],
        psi_yy: x.psi.h[5],
        gam: x.gam.v,
        gam_y: x.gam.d[2],
        gam_yy: x.gam.h[5],
        b: x.b.v,
        b_r: x.b.d[1],
        b_y: x.b.d[2],
        b_ry: x.b.h[4],
        bb: x.bb.v,
    }
}

/// X q = q_u - B q_r - S b q_y and its r derivative.
fn ingoing(q: &J2, x: &Fields, y: f64) -> (f64, f64) {
    let s = 1.0 - y * y;
    let v = q.d[0] - x.bb.v * q.d[1] - s * x.b.v * q.d[2];
    let v_r =
        q.h[1] - x.bb.d[1] * q.d[1] - x.bb.v * q.h[3] - s * x.b.d[1] * q.d[2] - s * x.b.v * q.h[4];
    (v, v_r)
}

impl Forcing for Manufactured {
    /// what the exact fields leave over in each of the five equations
    fn src(&self, u: f64, r: f64, y: f64) -> [f64; 5] {
        let n = self.n;
        let x = self.fields(u, r, y);
        let j = jet_of(r, y, &x);
        let s = 1.0 - y * y;
        let ex = eqs::exps(n, &j);
        let gam_r = x.gam.d[1];
        let f_r = s * x.f.d[1];
        let db =
            r * r / ex.e * (x.b.h[3] + ((n + 2.0) / r + 2.0 * (n - 1.0) * f_r - gam_r) * x.b.d[1]);
        let dbb = r * x.bb.d[1] + (n - 1.0) * x.bb.v;
        let (xf, xf_r) = ingoing(&x.f, &x, y);
        let (xp, xp_r) = ingoing(&x.psi, &x, y);
        [
            gam_r - eqs::gam_r(n, &j),
            db - eqs::src_b(n, &j),
            dbb - eqs::src_bb(n, &j, &ex),
            xf_r + 0.5 * n * xf / r - eqs::src_f(n, &j, &ex, Drop::None),
            xp_r + 0.5 * n * xp / r - eqs::src_psi(n, &j, &ex, Drop::None),
        ]
    }
}

/// A standing wave of flat space of one degree l: psi = a(r) cos(k (u + r) + 0.3) times the angular function,
/// with a = r^{-(n-1)/2} J_{l+(n-1)/2}(k r) scaled to r^l at the center.
pub struct FlatWave {
    pub n: f64,
    pub l: usize,
    pub k: f64,
    pub amp: f64,
}

impl FlatWave {
    pub fn radial(&self, r: f64) -> f64 {
        let nu = self.l as f64 + 0.5 * (self.n - 1.0);
        let x = -0.25 * self.k * self.k * r * r;
        let (mut term, mut sum) = (1.0, 1.0);
        for m in 1..200 {
            term *= x / (m as f64 * (nu + m as f64));
            sum += term;
            if term.abs() < 1e-18 * sum.abs().max(1.0) {
                break;
            }
        }
        r.powi(self.l as i32) * sum
    }

    /// the field at (u, r, y) with the angular function of weight `alpha`
    pub fn value(&self, u: f64, r: f64, alpha: f64, y: f64) -> f64 {
        self.amp * self.radial(r) * (self.k * (u + r) + 0.3).cos() * scaled(self.l, alpha, y, 0)
    }
}
