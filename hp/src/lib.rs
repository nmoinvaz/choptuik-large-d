//! Double-double DSS solver kernel.
//!
//! * `v8`: 8-lane f64 vector (AVX-512 zmm, 2 x AVX2 ymm, 4 x SSE2 or NEON, or portable), chosen at compile time
//!   (multidouble's `native` backend).
//! * `dd`: scalar double-double; `dv`: 8-lane double-double built on `v8`.
//! * `lane`: the scalar abstraction the model is generic over: `DV` (values) and `Du` (value + one forward-mode
//!   tangent, for exact Jacobian columns); for the mixed-precision Newton's f64 Jacobian `F8`, `Fu` (f64), `Fun<N>`
//!   (f64 value, N tangents) and `Dtn<N>` (double-double value, N f64 tangents).
//! * `field`: a tau field on the half grid (M = 8 B points) as B lane vectors; Cauchy products, d/dtheta.
//! * `linalg`: dense double-double LU with partial pivoting (periodic solves, Newton), and the same blocked LU in f64.
//! * `model`: the equations (centre series, Taylor stepping in x, horizon series) as multishoot's `Equations`, and the
//!   kernel's entry points on multishoot's engine: residual, Jacobians (double-double, f64, staircase storage), jets,
//!   Jacobian-vector product, mode matrix, and the residual, Jacobian, Newton step and jet in quad-double
//!   (notes/QUAD_DOUBLE.md, section 12) and octo-double (notes/OCTO_DOUBLE.md).
//! * `qd`: scalar quad-double (~64 digits); `qv`: 8-lane quad-double built on `v8`, bitwise the same per lane; `exact`:
//!   exact dyadic and decimal arithmetic for their decimal input/output and their tests. Not used by the solver yet
//!   (notes/QUAD_DOUBLE.md).
//!
//! `v8`, `dd`, `dv`, `qd`, `qv`, `exact` and `linalg`, the lane types, the field arithmetic (`field`, with the early
//! end of a series for the tangents and the refined horizon solves) and the staircase LU are the multidouble crate's;
//! the layout, the residual, the Jacobians, the jets and Newton's step are the multishoot crate's; this crate adds the
//! equations.
pub mod field;
pub mod form_s;
pub mod jac_sub;
pub mod lane;
#[cfg(feature = "memprof")]
pub mod memprof;
pub mod model;
pub mod model_c;
pub mod plan_auto;
pub mod series_split;
pub mod team;
pub mod trace;

// The arithmetic, the dual lanes and the dense LU live in the multidouble crate (crates.io; github.com/nmoinvaz/multidouble),
// split out of this one; re-exported under their old paths so the solver code reads as before. Its lane types are
// generic over the SIMD backend; the solver uses them on the backend the build's target features select
// (multidouble::native, `-C target-cpu=native` in hp/build.sh), so V8, DV, QV and the dual lanes here are those aliases.
pub use multidouble::{dd, exact, linalg, qd, simd};

/// 8 f64 lanes on the compile-time backend (multidouble's `v8`, with `V8` and `M8` its `native` aliases)
pub mod v8 {
    pub use multidouble::native::{M8, V8};
    pub use multidouble::v8::*;
}
/// 8-lane double-double on the compile-time backend
pub mod dv {
    pub use multidouble::dv::*;
    pub use multidouble::native::{DDotAcc as DotAcc, DV};
}
/// 8-lane quad-double on the compile-time backend
pub mod qv {
    pub use multidouble::native::{QDotAcc, QV};
    pub use multidouble::qv::*;
}

#[cfg(test)]
mod qd_residual;
#[cfg(test)]
mod jvp_tests;
#[cfg(test)]
mod mode_tests;
#[cfg(test)]
mod freeze_tests;
#[cfg(test)]
mod prec_tests;
#[cfg(test)]
mod split_tests;
#[cfg(test)]
mod recip_tests;
#[cfg(test)]
mod tilt_tests;
#[cfg(test)]
mod cols_tests;
#[cfg(test)]
mod dmat_tests;
#[cfg(test)]
mod reuse_tests;
#[cfg(test)]
mod fill_bench;

#[cfg(feature = "python")]
mod python;
