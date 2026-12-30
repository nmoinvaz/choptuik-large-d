//! Twist-free axisymmetric collapse of a massless scalar field on outgoing null cones, for real D = n + 2.
//! The method follows Gundlach, Baumgarte and Hilditch (arXiv:2404.15839 and 2404.15105) in its metric, hierarchy
//! and angular basis; the radial gauge here is r itself on nodes that fall inward.

pub mod basis;
pub mod cone;
pub mod eqs;
pub mod grid;
pub mod mms;
pub mod quad;
pub mod run;
