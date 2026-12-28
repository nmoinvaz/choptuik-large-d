//! One number of the solver's: what a double, a multi-double, a `Big` and a `Fixed` all do.

use crate::fixed::Fixed;
use multidouble::big::Big;
use multidouble::real::Real;
use std::ops::{Add, Mul, Neg, Sub};

pub trait Scalar:
    Copy
    + Send
    + Sync
    + 'static
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Neg<Output = Self>
{
    const ZERO: Self;
    const ONE: Self;
    fn from_f64(x: f64) -> Self;
    fn to_f64(self) -> f64;
    fn mul_f(self, b: f64) -> Self;
    /// the sum of x y over the products, and `plain` added as it is
    fn sum<'a>(
        products: impl Iterator<Item = (&'a Self, &'a Self)> + Clone,
        plain: Option<&'a Self>,
    ) -> Self;
}

impl<R: Real> Scalar for R {
    const ZERO: Self = <R as Real>::ZERO;
    const ONE: Self = <R as Real>::ONE;
    fn from_f64(x: f64) -> R {
        <R as Real>::from_f64(x)
    }
    fn to_f64(self) -> f64 {
        Real::to_f64(self)
    }
    fn mul_f(self, b: f64) -> R {
        Real::mul_f(self, b)
    }
    fn sum<'a>(products: impl Iterator<Item = (&'a R, &'a R)> + Clone, plain: Option<&'a R>) -> R {
        let mut a = R::acc_zero();
        for (&x, &y) in products {
            a = R::acc_add_prod(a, x, y);
        }
        if let Some(&x) = plain {
            a = R::acc_add_prod(a, <R as Real>::ONE, x);
        }
        R::acc_finish(a)
    }
}

impl<const F: usize, const I: usize> Scalar for Fixed<F, I> {
    const ZERO: Self = Fixed::ZERO;
    const ONE: Self = Fixed::ONE;
    fn from_f64(x: f64) -> Self {
        Fixed::from_big(Big::<2>::from_f64(x)).expect("a float that fits")
    }
    fn to_f64(self) -> f64 {
        Fixed::to_f64(self)
    }
    /// by an integer, or by a half toward zero
    #[inline(always)]
    fn mul_f(self, b: f64) -> Self {
        if b == 0.5 {
            return self.div_int(2);
        }
        debug_assert!(b == b.trunc());
        self.mul_int(b as i64)
    }
    fn sum<'a>(
        products: impl Iterator<Item = (&'a Self, &'a Self)> + Clone,
        plain: Option<&'a Self>,
    ) -> Self {
        let s = Fixed::dot(products);
        plain.map_or(s, |&x| s + x)
    }
}
