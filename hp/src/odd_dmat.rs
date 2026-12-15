//! The odd spectral derivative on the mixed Jacobian's value and four f64 tangents.
//! Keep both signs of every offset and the computed diagonal, including its tiny remainder.
//! An eight-row window shifts left one entry per input column, in the dense product's FMA order.
use multidouble::field::Fl;
use multidouble::native::{DV, V8};
use multishoot::lane::Lane;

pub struct OddD<const B: usize> {
    lag: Vec<f64>,
}

impl<const B: usize> OddD<B> {
    #[cfg(any(test, feature = "python"))]
    pub(crate) fn configured(rows: &[f64]) -> Option<Self> {
        if std::env::var("HP_COMPACT_DMAT").as_deref() == Ok("1") {
            Self::from_rows(rows)
        } else {
            None
        }
    }

    /// Check the supplied row-major high parts once. Python also accepts arbitrary matrices.
    pub fn from_rows(rows: &[f64]) -> Option<Self> {
        let m = 8 * B;
        if m == 0 || rows.len() != m * m {
            return None;
        }
        let mut lag: Vec<_> = rows[1..m].iter().rev().copied().collect();
        lag.extend(rows.iter().step_by(m).copied());
        for (i, row) in rows.chunks_exact(m).enumerate() {
            if !row
                .iter()
                .rev()
                .zip(&lag[i..i + m])
                .all(|(a, b)| a.to_bits() == b.to_bits())
            {
                return None;
            }
        }
        Some(Self { lag })
    }

    pub fn apply<T: Lane>(&self, f: &Fl<T, B>) -> Fl<T, B> {
        assert!(T::VAL_F64 && T::TAN_F64 && T::NT == 4);
        Fl(std::array::from_fn(|b| {
            let mut v = V8::zero();
            let mut d = [V8::zero(); 4];
            let window = &self.lag[8 * b..8 * b + 8 * B + 7];
            for (jb, x) in f.0.iter().enumerate() {
                let sv = x.val().hi.to_array();
                let sd: [[f64; 8]; 4] = std::array::from_fn(|i| x.tan64(i).to_array());
                let start = 8 * (B - 1 - jb);
                let tile = &window[start..start + 15];
                for j in 0..8 {
                    let c = V8::load(&tile[7 - j..]);
                    v = V8::splat(sv[j]).fma(c, v);
                    for i in 0..4 {
                        d[i] = V8::splat(sd[i][j]).fma(c, d[i]);
                    }
                }
            }
            let mut out = T::cst(DV {
                hi: v,
                lo: V8::zero(),
            });
            for (i, t) in d.into_iter().enumerate() {
                out.set_tan64(i, t);
            }
            out
        }))
    }
}

/// Compare the assembled synthetic Jacobian through the normal shooting path. Corrupting just
/// the compact diagonal must affect it, so an unused compact branch cannot pass.
#[test]
fn odd_dmat_jacobian_bits() {
    use crate::qd_residual::synth_b;
    use multidouble::native::Fun;

    let (mut ctx, h, l) = synth_b::<2>();
    let z = [&h[..], &l[..]];
    let jac = |ctx: &crate::model::Ctx<2>| {
        let (j, _) = ctx.shooting().jacobian_f64::<Fun<4>>(&z, false).unwrap();
        j.into_iter().map(f64::to_bits).collect::<Vec<_>>()
    };
    let dense = jac(&ctx);
    let mut rows = vec![0.; 16 * 16];
    for (j, col) in ctx.d.cols64.iter().enumerate() {
        for (i, x) in col.iter().flat_map(|v| v.to_array()).enumerate() {
            rows[i * 16 + j] = x;
        }
    }
    ctx.odd_d = Some(OddD::from_rows(&rows).unwrap());
    assert!(jac(&ctx) == dense);
    ctx.odd_d.as_mut().unwrap().lag[15] += 0.25;
    assert!(jac(&ctx) != dense);
}
