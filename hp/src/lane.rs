//! The model's lane trait: multidouble's `dual::Lane` (values, tangents, accumulators; re-exported here as
//! `BaseLane`) with its `field::MatLane` (`dmat_apply`, the product with a constant tau-derivative matrix), on the
//! compile-time backend. Every lane type of multidouble's is one (`DV`, `Du`, `Dc`, `F8`, `Fu`, `Fun<N>`, `Dtn<N>`,
//! `QV`, `Qu`, `OV`, `Ou`, `Jet<N>`, `QJet<N>`, `OJet<N>`, `Counted<L>`); the quad-double and octo-double ones refine
//! the horizon solves (`BaseLane::VAL_QD`, `BaseLane::VAL_OD`, model::psolve).
use crate::field::Fl;
use multidouble::dual::Coefs;
pub use multidouble::dual::Lane as BaseLane;
pub use multidouble::field::MatLane;
pub use multidouble::native::{Dc, Dtn, Du, Fu, Fun, Jet, OJet, Ou, QJet, Qu, F8};
use multidouble::native::{DV, OV, QV};

/// multidouble's lanes on the compile-time backend (`Native`), with the tau-derivative product (`MatLane::dmat_apply`:
/// the double-double columns through the dot accumulator, the f64 lanes the columns' f64 copy): multishoot's `Lane`,
/// the bound of its `Equations`
pub use multishoot::lane::Lane;

/// The lane of a jet's coefficients (`DV`, `QV` or `OV`), to form one coefficient of an expression that a jet's
/// arithmetic forms coefficient by coefficient (sums, constant factors) without the others: the same bits
pub trait CoefLane: Lane {
    /// coefficient j of a jet with these coefficients
    fn of<T: Lane>(x: &T, j: usize) -> Self;
    /// coefficient j of x set to self
    fn put<T: Lane>(self, x: &mut T, j: usize);
}

macro_rules! coef_lane {
    ($($c:ident, $v:ident, $set:ident;)*) => {$(
        impl CoefLane for $c {
            #[inline(always)]
            fn of<T: Lane>(x: &T, j: usize) -> Self {
                match x.coefs() {
                    Coefs::$v(c) => c[j],
                    _ => unreachable!("a jet of other coefficients"),
                }
            }
            #[inline(always)]
            fn put<T: Lane>(self, x: &mut T, j: usize) {
                x.$set(j, self)
            }
        }
    )*};
}

coef_lane! {
    DV, D, set_coef;
    QV, Q, set_coef_qd;
    OV, O, set_coef_od;
}

/// coefficient j of every lane vector of f
#[inline(always)]
pub fn coef_at<C: CoefLane, T: Lane, const B: usize>(f: &Fl<T, B>, j: usize) -> Fl<C, B> {
    Fl(std::array::from_fn(|b| C::of(&f.0[b], j)))
}

/// coefficient j of every lane vector of f set to v
#[inline(always)]
pub fn put_at<C: CoefLane, T: Lane, const B: usize>(f: &mut Fl<T, B>, j: usize, v: Fl<C, B>) {
    f.0.iter_mut().zip(v.0).for_each(|(f, v)| v.put(f, j));
}
