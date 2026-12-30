//! The sources of the five equations integrated along a cone, at one point (r, y).
//! Metric ds^2 = -2 e^gam du dr - 2 e^gam B du^2 + r^2 [e^{2(n-1)F} (dy + S b du)^2/S + e^{-2F} S dOmega_{n-1}^2],
//! S = 1 - y^2, F = S f, R_ab = 8 pi psi_a psi_b. `solver/matter/axi_eqs.py` derives them and compares them with this.

use std::f64::consts::PI;

/// The point and the values there of everything an earlier stage gives.
#[derive(Clone, Copy, Default)]
pub struct Jet {
    pub r: f64,
    pub y: f64,
    pub f: f64,
    pub f_r: f64,
    pub f_y: f64,
    pub f_ry: f64,
    pub f_yy: f64,
    pub psi_r: f64,
    pub psi_y: f64,
    pub psi_ry: f64,
    pub psi_yy: f64,
    pub gam: f64,
    pub gam_y: f64,
    pub gam_yy: f64,
    pub b: f64,
    pub b_r: f64,
    pub b_y: f64,
    pub b_ry: f64,
    pub bb: f64,
}

/// Names a term left out of the equations, for the controls.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub enum Drop {
    #[default]
    None,
    /// f_r^2 in the gamma equation
    Shear,
    /// the angular Laplacian of psi in the psi equation
    Laplacian,
    /// b_ry in the f equation
    Twist,
}

/// d(gam)/dr
#[inline]
pub fn gam_r(n: f64, j: &Jet) -> f64 {
    let s = 1.0 - j.y * j.y;
    j.r * ((n - 1.0) * s * s * j.f_r * j.f_r + 8.0 * PI / n * j.psi_r * j.psi_r)
}

#[inline]
pub fn gam_r_drop(n: f64, j: &Jet, drop: Drop) -> f64 {
    let s = 1.0 - j.y * j.y;
    match drop {
        Drop::Shear => gam_r(n, j) - j.r * (n - 1.0) * s * s * j.f_r * j.f_r,
        _ => gam_r(n, j),
    }
}

/// d(Q_b)/dr / r^n with Q_b = r^{n+2} e^{2(n-1)F - gam} b_r
#[inline]
pub fn src_b(n: f64, j: &Jet) -> f64 {
    let (r, y) = (j.r, j.y);
    let s = 1.0 - y * y;
    let m = n - 1.0;
    n * j.gam_y / r
        + m * (2.0 * s * j.f_ry - 2.0 * (n + 2.0) * y * j.f_r + 4.0 * n * y * s * j.f * j.f_r
            - 2.0 * n * s * s * j.f_r * j.f_y)
        + m * r * (4.0 * y * s * j.f_r * j.f_r - 2.0 * s * s * j.f_r * j.f_ry)
        - 16.0 * PI * j.psi_r * j.psi_y
        - 16.0 * PI / n * r * j.psi_r * j.psi_ry
}

/// e^{2F - 1}-type exponentials of one point, shared by the last three sources.
#[derive(Clone, Copy)]
pub struct Exps {
    /// e^{gam - 2(n-1)F}
    pub e: f64,
    /// expm1(2 n F)
    pub x: f64,
}

#[inline]
pub fn exps(n: f64, j: &Jet) -> Exps {
    let s = 1.0 - j.y * j.y;
    let cap = s * j.f;
    Exps {
        e: (j.gam - 2.0 * (n - 1.0) * cap).exp(),
        x: (2.0 * n * cap).exp_m1(),
    }
}

/// d(Q_B)/dr / r^{n-2} with Q_B = r^{n-1} B
#[inline]
pub fn src_bb(n: f64, j: &Jet, ex: &Exps) -> f64 {
    let (r, y) = (j.r, j.y);
    let s = 1.0 - y * y;
    let m = n - 1.0;
    let f = j.f;
    let inner = 0.5 * m
        + 0.5 * m * (n - 2.0) / n * ex.x / s
        + 2.0 * m * (y * y * (2.0 * n + 1.0) - 1.0) * f / n
        - 2.0 * y * y * m * (3.0 * n - 2.0) * s * f * f / n
        + 2.0 * y * m * (3.0 * n - 2.0) * s * s * f * j.f_y / n
        - 2.0 * y * m * s * f * j.gam_y / n
        - 2.0 * y * m * (n + 2.0) * s * j.f_y / n
        - 0.5 * m * (3.0 * n - 2.0) * s * s * s * j.f_y * j.f_y / n
        + m * s * s * j.f_y * j.gam_y / n
        + m * s * s * j.f_yy / n
        + 0.5 * y * j.gam_y
        - 0.25 * s * j.gam_y * j.gam_y / n
        - 0.5 * s * j.gam_yy / n
        - 4.0 * PI * s * j.psi_y * j.psi_y / n;
    // e^{2(n-1)F - gam} = 1 / e
    ex.e * inner - 0.25 * s * r.powi(4) * j.b_r * j.b_r / (n * ex.e)
        + n * y * r * j.b
        + 0.5 * y * r * r * j.b_r
        - 0.5 * s * r * r * j.b_ry / n
        - s * r * j.b_y
}

/// d(Q_f)/dr / r^{n/2} with Q_f = r^{n/2} X f
#[inline]
pub fn src_f(n: f64, j: &Jet, ex: &Exps, drop: Drop) -> f64 {
    let (r, y) = (j.r, j.y);
    let s = 1.0 - y * y;
    let (m, k) = (n - 1.0, n - 2.0);
    let f = j.f;
    // (expm1(2 n F) - 2 n F) / S^2, by its series where the subtraction would cancel
    let z = 2.0 * n * s * f;
    let cur = if z.abs() < 0.1 {
        let t = 0.5
            + z * (1.0 / 6.0
                + z * (1.0 / 24.0
                    + z * (1.0 / 120.0
                        + z * (1.0 / 720.0
                            + z * (1.0 / 5040.0 + z * (1.0 / 40320.0 + z / 362880.0))))));
        4.0 * n * n * f * f * t
    } else {
        (ex.x - z) / (s * s)
    };
    let inner = 2.0 * k * (cur + 2.0 * (n + 1.0) * f) + 8.0 * k * m * y * y * f * f
        - 8.0 * k * m * y * s * f * j.f_y
        + 4.0 * k * y * f * j.gam_y
        + 2.0 * k * (n + 4.0) * y * j.f_y
        + 2.0 * k * m * s * s * j.f_y * j.f_y
        - 2.0 * k * s * j.f_y * j.gam_y
        - 2.0 * k * s * j.f_yy
        + j.gam_y * j.gam_y
        + 2.0 * j.gam_yy
        + 16.0 * PI * j.psi_y * j.psi_y;
    let twist = if drop == Drop::Twist {
        0.0
    } else {
        0.5 * j.b_ry / n
    };
    0.5 * n * j.bb * j.f_r / r
        + 0.25 * ex.e * inner / (n * r * r)
        + 0.25 * r * r * j.b_r * j.b_r / (n * ex.e)
        - n * y * j.b * f / r
        - 0.5 * (n + 4.0) * y * j.b * j.f_r
        - y * j.b_r * f
        - 0.5 * s * j.b_r * j.f_y
        + twist
        + 0.5 * s * j.b_y * j.f_r
        + 0.5 * j.b_y / r
}

/// d(Q_psi)/dr / r^{n/2} with Q_psi = r^{n/2} X psi
#[inline]
pub fn src_psi(n: f64, j: &Jet, ex: &Exps, drop: Drop) -> f64 {
    let (r, y) = (j.r, j.y);
    let s = 1.0 - y * y;
    let m = n - 1.0;
    let lap = if drop == Drop::Laplacian {
        0.0
    } else {
        s * j.psi_yy - n * y * j.psi_y
    };
    0.5 * n * j.bb * j.psi_r / r - 0.5 * n * y * j.b * j.psi_r - 0.5 * s * j.b_r * j.psi_y
        + 0.5 * s * j.b_y * j.psi_r
        + 0.5 * ex.e / (r * r)
            * (lap + s * j.gam_y * j.psi_y + 4.0 * m * y * s * j.f * j.psi_y
                - 2.0 * m * s * s * j.f_y * j.psi_y)
}
