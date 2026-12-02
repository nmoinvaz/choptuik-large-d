//! Tests of the mode matrix on multishoot's engine (`Shooting::mode_matrix`, complex tangents `Dc`, the horizon
//! solves of multishoot's PeriodicLu through model::psolve) on the small synthetic context of `qd_residual::synth`
//! (M = 8, five nodes):
//!
//! ```text
//! cargo test --release --lib mode_    at rate zero the mode matrix is the Jacobian's leading block bit for bit; at a
//!                                     complex rate lr + i h it is analytic in the rate: Im M(lr + i h) / h equals the
//!                                     central difference of Re M along lr (Cauchy-Riemann), which tests the 2M x 2M
//!                                     horizon solves (control MODE_MUT_REAL_SOLVE, those solves at the real rate's
//!                                     factors, must fail); at a real rate the quad- and octo-double matrices
//!                                     (`mode_matrix_real`) agree with the double-double one to its precision, which
//!                                     tests the refinement's shift by the rate (#1100; control MODE_MUT_RATE_RESIDUAL)
//! ```
use crate::dd::DD;
use crate::model::{jacobian, MODE_MUT_RATE_RESIDUAL, MODE_MUT_REAL_SOLVE};
use crate::qd_residual::synth;
use crate::split_tests::parts8;
use multidouble::precision::{Double, Octo, Quad};
use multishoot::Rate;

#[test]
fn mode_matrix_at_rate_zero_is_the_jacobian_block() {
    let (ctx, zh, zl) = synth();
    let (jh, jl, ld) = jacobian(&ctx, &zh, &zl, false).unwrap();
    let mm = ctx.shooting().mode_matrix(&[&zh, &zl], Rate::ZERO, false).unwrap();
    let n = ctx.len() - 1;
    assert_eq!(mm.n, n);
    let mut same = true;
    let mut imag0 = true;
    for c in 0..n {
        for r in 0..n {
            let k = c * mm.ld + r;
            same &= mm.re[0][k].to_bits() == jh[c * ld + r].to_bits() && mm.re[1][k].to_bits() == jl[c * ld + r].to_bits();
            imag0 &= mm.im[0][k] == 0.0 && mm.im[1][k] == 0.0;
        }
    }
    assert!(same, "the mode matrix at rate zero differs from the Jacobian's leading block");
    assert!(imag0, "the mode matrix at rate zero has an imaginary part");
}

/// max over entries of |Im M(lr + i h) / h - (Re M(lr + h) - Re M(lr - h)) / 2h| / max |dM/dlr|, with ctx.mutate
fn cauchy_riemann(mutate: u8) -> f64 {
    let (mut ctx, zh, zl) = synth();
    ctx.mutate = mutate;
    let sh = ctx.shooting();
    let z = [&zh[..], &zl[..]];
    let (lr, h) = (DD::from_f64(1.3), 2f64.powi(-20));
    let mc = sh.mode_matrix(&z, Rate::new(lr, DD::from_f64(h)), false).unwrap();
    let mp = sh.mode_matrix(&z, Rate::new(lr + DD::from_f64(h), DD::ZERO), false).unwrap();
    let mm = sh.mode_matrix(&z, Rate::new(lr - DD::from_f64(h), DD::ZERO), false).unwrap();
    let n = mc.n;
    let (mut worst, mut scale) = (0.0f64, 0.0f64);
    for c in 0..n {
        for r in 0..n {
            let k = c * mc.ld + r;
            let im = DD { hi: mc.im[0][k], lo: mc.im[1][k] }.mul_pwr2(1.0 / h);
            let d = (DD { hi: mp.re[0][k], lo: mp.re[1][k] } - DD { hi: mm.re[0][k], lo: mm.re[1][k] }).mul_pwr2(0.5 / h);
            worst = worst.max((im - d).hi.abs());
            scale = scale.max(d.hi.abs());
        }
    }
    worst / scale
}

#[test]
fn mode_matrix_complex_rate_is_analytic() {
    let e = cauchy_riemann(0);
    let ec = cauchy_riemann(MODE_MUT_REAL_SOLVE);
    println!("mode matrix at 1.3 + i 2^-20: Im M / h against d Re M / d lr, relative {e:.2e}; control (horizon solves at the real factors) {ec:.2e}");
    // the central difference's truncation, h^2 M''' / 6, and Im M's own h^2 term are near 1e-12 relative
    assert!(e < 1e-9, "Cauchy-Riemann: {e:e}");
    assert!(ec > 1e-6, "control: the real-factor horizon solves are not seen ({ec:e})");
}

/// the largest difference of an entry of two real-rate mode matrices (part arrays, the shorter padded with zeros) over
/// the largest entry of the first
fn gap(a: &[Vec<f64>], b: &[Vec<f64>]) -> f64 {
    let big = a[0].iter().fold(0f64, |m, x| m.max(x.abs()));
    let np = a.len().max(b.len());
    let part = |m: &[Vec<f64>], p: usize, i: usize| m.get(p).map_or(0.0, |v| v[i]);
    let g = (0..a[0].len())
        .map(|i| (0..np).map(|p| part(a, p, i) - part(b, p, i)).sum::<f64>().abs())
        .fold(0f64, f64::max);
    g / big
}

/// (quad- against double-double, octo- against quad-double) gaps of the real-rate mode matrices at the rate r, with
/// ctx.mutate
fn real_rate_gaps(r: f64, mutate: u8) -> (f64, f64) {
    let (mut ctx, zh, zl) = synth();
    ctx.mutate = mutate;
    let z8 = parts8(&zh, &zl);
    let view = |n: usize| z8[..n].iter().map(|v| v.as_slice()).collect::<Vec<_>>();
    let r = DD::from_f64(r);
    let d = ctx.shooting_in::<Double>().mode_matrix_real::<Double>(&view(2), r, true).unwrap().0;
    let q = ctx.shooting_in::<Quad>().mode_matrix_real::<Quad>(&view(4), r, true).unwrap().0;
    let o = ctx.shooting_in::<Octo>().mode_matrix_real::<Octo>(&view(8), r, true).unwrap().0;
    (gap(&q, &d), gap(&o, &q))
}

/// At the real rate 1.3, as at rate zero, the quad-double mode matrix agrees with the double-double one to within
/// 1e-28 of its largest entry and the octo-double one with the quad-double one to within 1e-58: the horizon solves'
/// refinement solves the system shifted by the rate (#1100). The control MODE_MUT_RATE_RESIDUAL, that refinement's
/// residual without the shift, must move the quad-double matrix more than 1e-6 from the double-double one at 1.3.
#[test]
fn mode_matrix_real_rate_agrees_across_precisions() {
    let (q0, o0) = real_rate_gaps(0.0, 0);
    let (q, o) = real_rate_gaps(1.3, 0);
    let (qc, oc) = real_rate_gaps(1.3, MODE_MUT_RATE_RESIDUAL);
    println!("real-rate mode matrices, q - d and o - q relative: rate 0 {q0:.2e} {o0:.2e}; 1.3 {q:.2e} {o:.2e}; control {qc:.2e} {oc:.2e}");
    assert!(q0 < 1e-28 && o0 < 1e-58, "rate 0: {q0:e} {o0:e}");
    assert!(q < 1e-28 && o < 1e-58, "rate 1.3: {q:e} {o:e}");
    assert!(qc > 1e-6, "control: the unshifted refinement is not seen ({qc:e} {oc:e})");
}
