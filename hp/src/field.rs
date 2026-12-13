//! A tau field on the half grid: M = 8 B collocation points theta_j = 2 pi j / (2M), j < M, stored as B lanes.
//! p, m are odd under theta -> theta + pi and a, c even, so the other half period is implied and pointwise products
//! keep the right parity. d/dtheta of an odd field is the folded spectral matrix (`DMat`).
//!
//! The field type and its arithmetic are multidouble's `field` module (this module's code, moved there): `Fl` and its
//! operations, the Cauchy product coefficients (`cs`, `cs_sq`, `cs_range`, `cs_w`, here by `cs_par` and its kin, with
//! the B lane vectors of long jet sums on separate threads, but not on the f64 lanes), `horner`, the constant matrix
//! `DMat` (on the compile-time backend, multidouble's `native::DMat`), `FieldSolve`, and the order-k sums of a series
//! formed one jet order at a time, several independent sums at once with every lane vector on its own task (`sums_at`,
//! by `sums_at_par` and `SumAt`). This crate adds the four-field state.
use multidouble::dual::Lane;
pub use multidouble::field::{horner, FieldSolve, Fl, SumAt, TangentTail};
pub use multidouble::native::DMat;

/// the state at a point: the four fields p, m, a, c
pub type State<T, const B: usize> = [Fl<T, B>; 4];

/// the f64 lanes, whose multidouble sums interleave the B vectors' f64 chains: their Cauchy products are not split over
/// the vectors' threads
#[inline(always)]
fn f64_lane<T: Lane>() -> bool {
    T::VAL_F64 || T::TAN_F64
}

/// `sum_{j=0..=k} x[j] y[k-j]` (multidouble's `cs`, bitwise): `cs_par`, the B vectors of a long jet sum on separate
/// threads, except on the f64 lanes, summed on the calling thread with the accumulator borrowed (`cs_into`)
#[inline(always)]
pub fn cs<T: Lane, const B: usize>(x: &[Fl<T, B>], y: &[Fl<T, B>], k: usize) -> Fl<T, B> {
    if f64_lane::<T>() {
        let mut out = Fl::<T, B>::zero();
        multidouble::field::cs_into(&mut out, x, y, k);
        out
    } else {
        multidouble::field::cs_par(x, y, k)
    }
}

/// coefficient k of x squared from half its terms (multidouble's `cs_sq`), threaded as `cs` is
#[inline(always)]
pub fn cs_sq<T: Lane, const B: usize>(x: &[Fl<T, B>], k: usize) -> Fl<T, B> {
    if f64_lane::<T>() {
        let mut out = Fl::<T, B>::zero();
        multidouble::field::cs_w_into(&mut out, x, x, k, 0, k / 2, sq_wt(k));
        out
    } else {
        multidouble::field::cs_w_par(x, x, k, 0, k / 2, sq_wt(k))
    }
}

/// the weights of a square from half its terms: 2 on each pair, 1 on the middle term (multidouble's sq_w)
pub fn sq_wt(k: usize) -> impl Fn(usize) -> f64 + Sync + Copy {
    move |i| if 2 * i == k { 1.0 } else { 2.0 }
}

/// `sum_{j=lo..=hi} x[j] y[k-j]` (multidouble's `cs_range`, bitwise), split as `cs`
#[inline(always)]
pub fn cs_range<T: Lane, const B: usize>(x: &[Fl<T, B>], y: &[Fl<T, B>], k: usize, lo: usize, hi: usize) -> Fl<T, B> {
    if f64_lane::<T>() {
        let mut out = Fl::<T, B>::zero();
        multidouble::field::cs_range_into(&mut out, x, y, k, lo, hi);
        out
    } else {
        multidouble::field::cs_range_par(x, y, k, lo, hi)
    }
}

/// `sum_{j=lo..=hi} (w(j) x[j]) y[k-j]` with exact f64 weights w(j) (multidouble's `cs_w`, bitwise), split as `cs`
#[inline(always)]
pub fn cs_w<T: Lane, const B: usize>(
    x: &[Fl<T, B>],
    y: &[Fl<T, B>],
    k: usize,
    lo: usize,
    hi: usize,
    w: impl Fn(usize) -> f64 + Sync,
) -> Fl<T, B> {
    if f64_lane::<T>() {
        let mut out = Fl::<T, B>::zero();
        multidouble::field::cs_w_into(&mut out, x, y, k, lo, hi, w);
        out
    } else {
        multidouble::field::cs_w_par(x, y, k, lo, hi, w)
    }
}

/// Tests only: `sums_at` runs on a pool of one thread, so that its sums are formed one after another, as the series
/// formed them before their lane vectors were split (the baseline of prec_tests' bench_oseries_by_order)
#[cfg(test)]
pub static SERIAL_AT: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// Coefficient k of each of several independent sums (no sum reads another's output), each bitwise its own
/// `cs_range_at` or `cs_w_at`: multidouble's `sums_at_par`, which puts every lane vector of each sum on its own task of
/// rayon's current pool when their terms together are long enough (`cs_at_splits`), so neither the split nor the pool's
/// size changes a bit
pub fn sums_at<T: Lane, const B: usize>(sums: Vec<SumAt<'_, T, B>>, k: usize) {
    #[cfg(test)]
    if SERIAL_AT.load(std::sync::atomic::Ordering::Relaxed) {
        static ONE: std::sync::OnceLock<rayon::ThreadPool> = std::sync::OnceLock::new();
        let pool = ONE.get_or_init(|| rayon::ThreadPoolBuilder::new().num_threads(1).stack_size(256 << 20).build().unwrap());
        return pool.install(|| multidouble::field::sums_at_par(sums, k));
    }
    multidouble::field::sums_at_par(sums, k)
}
