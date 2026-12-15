//! The f64 dual lanes' products by D's diagonals (`DMat::use_diagonals`, which HP_COMPACT_DMAT=1 turns on) against
//! the dense products, bit for bit in the f64 Jacobian of the synthetic context (qd_residual::synth_b). An entry of D's
//! f64 columns moved after the diagonals are formed must give another Jacobian than the same move without them: the
//! dual lanes then read the diagonals, while the lanes without tangents still read the columns.
//!
//! ```text
//! cargo test --profile release-dev --lib dmat_diagonals
//! ```
use crate::lane::{Fun, Lane};
use crate::qd_residual::synth_b;
use crate::v8::V8;

/// the f64 Jacobian of the synthetic context at M = 8 B by lanes T, as bits, with or without D's diagonals, and with
/// or without one entry of D's f64 columns moved once that choice is made
fn jac<T: Lane, const B: usize>(diagonals: bool, moved: bool) -> Vec<u64> {
    let (mut ctx, zh, zl) = synth_b::<B>();
    if diagonals {
        assert!(ctx.d.use_diagonals(), "the synthetic D's hi parts are Toeplitz");
    }
    if moved {
        // D[8 B - 3][3] in the f64 columns alone, which the dense products read and formed diagonals do not
        let mut c = ctx.d.cols64[3][B - 1].to_array();
        c[5] += 0.25;
        ctx.d.cols64[3][B - 1] = V8::from_array(c);
    }
    let (j, _) = ctx.shooting().jacobian_f64::<T>(&[&zh[..], &zl[..]], false).unwrap();
    j.into_iter().map(f64::to_bits).collect()
}

/// Pass: with 1, 4 and 8 f64 tangents at M = 8, 16 and 24 the diagonals give the dense Jacobian's bits, and an entry
/// moved after they are formed gives other bits than the same move without them. Control: the move must change the
/// dense Jacobian.
#[test]
fn dmat_diagonals_jacobian_bits() {
    fn one<T: Lane, const B: usize>() {
        let m = 8 * B;
        let dense = jac::<T, B>(false, false);
        assert!(jac::<T, B>(true, false) == dense, "M = {m}: the diagonals' Jacobian differs from the dense one");
        let moved = jac::<T, B>(false, true);
        assert!(jac::<T, B>(true, true) != moved, "M = {m}: the dual lanes read the moved column, not the diagonals");
        assert!(moved != dense, "control: M = {m}: the moved entry left the dense Jacobian unchanged");
    }
    one::<Fun<1>, 1>();
    one::<Fun<4>, 2>();
    one::<Fun<8>, 3>();
}
