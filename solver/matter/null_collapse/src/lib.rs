//! Massless scalar field on outgoing null cones, ds^2 = -g e^{-2 d} du^2 - 2 e^{-d} du dr + r^2 dOmega_n^2, D = n + 2.
//!
//! Garfinkle, PRD 51, 5558 (1995), after Goldwirth and Piran, PRD 36, 3575 (1987); the same equations in higher D
//! are used by Sorkin and Oren (hep-th/0502034) and Bland et al. (gr-qc/0507088). Equations: near_null.py eqs.
//!
//! On a cone the field f(r) is free. With f_r its slope, w = g e^{-d} / 2 and fdot the derivative along the ingoing
//! ray dr/du = -w, from the centre outward and with no boundary condition:
//!   d = -2 int_0^r s f_r^2 ds,     2 w = (n - 1) r^{1-n} int_0^r s^{n-2} e^{-d} ds,     g = 2 w e^d,
//!   fdot = (n / 2) r^{-n/2} int_0^r w f_r s^{n/2 - 1} ds,     f_u(u, 0) = f_r(u, 0).
//! The nodes are the ingoing rays: r_i' = -w_i, f_i' = fdot_i, and the centre node stays at r = 0. A node that falls
//! to within half a spacing of the centre is dropped; the nodes are refilled by interpolation when half have gone.
//! f_r is a 5-point derivative (one-sided at the ends), the integrals are Gauss-Legendre on each interval of the
//! 6-point interpolants, the step is RK4. Every step adds sixth-order Kreiss-Oliger dissipation (--eps, --dp): without
//! it the one-sided stencils at the ends grow modes under refinement. With --adapt the grid is geometric in r, with that
//! many nodes per e-fold of radius, and is rebuilt when a cell is --trig times the wanted size. Data with
//! '# rcut R' lose every node beyond the ingoing ray that leaves r = R, which does not feed the nodes inside it.

pub mod cone;
pub mod gauss;
pub mod run;
