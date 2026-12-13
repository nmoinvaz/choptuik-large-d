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
//! cargo test --release --lib mode_c   the complex-rate matrix in quad- and octo-double (model::mode_matrix_c_in, the
//!                                     complex tangent on `Qun<2>` and `Oun<2>`): at a real rate the real-rate matrix
//!                                     bit for bit (control JAC_MUT_TANGENT_ORDER); at a complex rate the `Dc` matrix
//!                                     to double-double's precision and the quad-double one to its own (controls
//!                                     MODE_MUT_REAL_SOLVE, MODE_MUT_RATE_RESIDUAL); analytic in the rate in octo-double
//!                                     (Cauchy-Riemann at h = 2^-60; control MODE_MUT_REAL_SOLVE); its octo-double LU
//!                                     (model::mode_lu_o) solves M x = b to octo-double's precision, the residual formed
//!                                     as the complex product (control: the LU at the conjugate rate); and at the
//!                                     conjugate rate it is the conjugate matrix bit for bit (control: one ulp)
//! ```
use crate::dd::DD;
use crate::lane::Lane;
use crate::model::{jacobian, mode_lu_o, mode_matrix_c_in, JAC_MUT_TANGENT_ORDER, MODE_MUT_RATE_RESIDUAL, MODE_MUT_REAL_SOLVE};
use crate::qd_residual::synth;
use crate::split_tests::parts8;
use multidouble::dual::Tangents;
use multidouble::native::{Oun, Qun};
use multidouble::od::OD;
use multidouble::precision::{Double, Octo, Precision, Quad};
use multidouble::simd::Native;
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

/// (Re, Im) of the complex-rate mode matrix in P (the complex tangent on T) at the rate re + i im on the synthetic
/// context, with ctx.mutate
fn complex_in<P, T>(re: DD, im: DD, mutate: u8) -> (Vec<Vec<f64>>, Vec<Vec<f64>>)
where
    P: Precision<Native>,
    T: Lane + Tangents<V = P::V>,
{
    let (mut ctx, zh, zl) = synth();
    ctx.mutate = mutate;
    let z8 = parts8(&zh, &zl);
    let view: Vec<&[f64]> = z8[..P::PARTS].iter().map(|v| v.as_slice()).collect();
    let (r, i, _) = mode_matrix_c_in::<P, T, 1>(&ctx, &view, re, im, true).unwrap();
    (r, i)
}

/// the real-rate mode matrix in P at the rate r on the synthetic context (`mode_matrix_real`)
fn real_in<P: Precision<Native>>(r: DD) -> Vec<Vec<f64>> {
    let (ctx, zh, zl) = synth();
    let z8 = parts8(&zh, &zl);
    let view: Vec<&[f64]> = z8[..P::PARTS].iter().map(|v| v.as_slice()).collect();
    ctx.shooting_in::<P>().mode_matrix_real::<P>(&view, r, true).unwrap().0
}

/// whether the complex-rate matrix in P at the real rate 1.3, with ctx.mutate, has the real-rate matrix's bits as its
/// real part and a zero imaginary part
fn real_rate_same<P, T>(mutate: u8) -> bool
where
    P: Precision<Native>,
    T: Lane + Tangents<V = P::V>,
{
    let r = DD::from_f64(1.3);
    let (re, im) = complex_in::<P, T>(r, DD::ZERO, mutate);
    let real = real_in::<P>(r);
    let bits = re.iter().zip(&real).all(|(a, b)| a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits()));
    bits && im.iter().all(|p| p.iter().all(|&x| x == 0.0))
}

/// At a real rate the complex-rate matrix in quad- and octo-double is the real-rate one bit for bit, with a zero
/// imaginary part. The control JAC_MUT_TANGENT_ORDER, the two tangents read in reverse order, must fail.
#[test]
fn mode_c_at_a_real_rate_is_the_real_matrix() {
    let (q, o) = (real_rate_same::<Quad, Qun<2>>(0), real_rate_same::<Octo, Oun<2>>(0));
    let (qc, oc) = (real_rate_same::<Quad, Qun<2>>(JAC_MUT_TANGENT_ORDER), real_rate_same::<Octo, Oun<2>>(JAC_MUT_TANGENT_ORDER));
    println!("complex-rate matrix at the real rate 1.3, the real-rate one's bits: quad {q}, octo {o}; control (tangents swapped) {qc} {oc}");
    assert!(q && o, "the complex-rate matrix at a real rate differs from the real-rate one");
    assert!(!qc && !oc, "control: the swapped tangents are not seen");
}

/// At the complex rate 1.3 + 0.7 i the quad- and octo-double matrices agree with the double-double one (`Dc`, the
/// complex tangent of multishoot's `mode_matrix`) to within 1e-28 of the largest entry, and the octo-double one with the
/// quad-double one to within 1e-58, in their real and imaginary parts. The controls MODE_MUT_REAL_SOLVE (the complex
/// horizon solves by the factors at rate zero) and MODE_MUT_RATE_RESIDUAL (their refinement's residual without the
/// rate) must move the octo-double matrix more than 1e-6 from the double-double one.
#[test]
fn mode_c_at_a_complex_rate_agrees_across_precisions() {
    let (re, im) = (DD::from_f64(1.3), DD::from_f64(0.7));
    let (ctx, zh, zl) = synth();
    let dc = ctx.shooting().mode_matrix(&[&zh, &zl], Rate::new(re, im), true).unwrap();
    let (qr, qi) = complex_in::<Quad, Qun<2>>(re, im, 0);
    let (or, oi) = complex_in::<Octo, Oun<2>>(re, im, 0);
    let qd = gap(&qr, &dc.re).max(gap(&qi, &dc.im));
    let od = gap(&or, &dc.re).max(gap(&oi, &dc.im));
    let oq = gap(&or, &qr).max(gap(&oi, &qi));
    let ctl = |m: u8| {
        let (cr, ci) = complex_in::<Octo, Oun<2>>(re, im, m);
        gap(&cr, &dc.re).max(gap(&ci, &dc.im))
    };
    let (c1, c2) = (ctl(MODE_MUT_REAL_SOLVE), ctl(MODE_MUT_RATE_RESIDUAL));
    println!("complex-rate matrices at 1.3 + 0.7 i, relative: q - dc {qd:.2e}, o - dc {od:.2e}, o - q {oq:.2e}; controls: solves at rate zero {c1:.2e}, residual without the rate {c2:.2e}");
    assert!(qd < 1e-28 && od < 1e-28, "against Dc: {qd:e} {od:e}");
    assert!(oq < 1e-58, "octo against quad: {oq:e}");
    assert!(c1 > 1e-6 && c2 > 1e-6, "controls not seen: {c1:e} {c2:e}");
}

/// an octo-double entry from its part arrays
fn od_at(c: &[Vec<f64>], k: usize) -> OD {
    OD::new(std::array::from_fn(|q| c[q][k]))
}

/// max over entries of |Im M(lr + i h) / h - (Re M(lr + h) - Re M(lr - h)) / 2h| / max |dM/dlr| in octo-double at
/// lr = 1.3, h = 2^-60, the complex-rate matrix with ctx.mutate, the real-rate ones without
fn cauchy_riemann_o(mutate: u8) -> f64 {
    let (lr, h) = (DD::from_f64(1.3), 2f64.powi(-60));
    let mp = real_in::<Octo>(lr + DD::from_f64(h));
    let mm = real_in::<Octo>(lr - DD::from_f64(h));
    let (_, mi) = complex_in::<Octo, Oun<2>>(lr, DD::from_f64(h), mutate);
    let (mut worst, mut scale) = (0f64, 0f64);
    for k in 0..mi[0].len() {
        let im = od_at(&mi, k).mul_pwr2(1.0 / h);
        let d = (od_at(&mp, k) - od_at(&mm, k)).mul_pwr2(0.5 / h);
        worst = worst.max((im - d).abs().to_f64());
        scale = scale.max(d.abs().to_f64());
    }
    worst / scale
}

/// In octo-double the complex-rate matrix is analytic in the rate: Im M(lr + i h) / h equals the central difference of
/// the real-rate matrix along lr at h = 2^-60 to within 1e-30 of the largest derivative. The two differ by
/// h^2 M''' / 3, near 1e-36 relative, where the double-double test's h = 2^-20 stops at 1e-9. The control
/// MODE_MUT_REAL_SOLVE must fail.
#[test]
fn mode_c_octo_is_analytic() {
    let e = cauchy_riemann_o(0);
    let ec = cauchy_riemann_o(MODE_MUT_REAL_SOLVE);
    println!("octo-double mode matrix at 1.3 + i 2^-60: Im M / h against d Re M / d lr, relative {e:.2e}; control (horizon solves at rate zero) {ec:.2e}");
    assert!(e < 1e-30, "Cauchy-Riemann in octo-double: {e:e}");
    assert!(ec > 1e-6, "control: the solves at rate zero are not seen ({ec:e})");
}

/// max |M x - b| of x from the octo-double LU of the real form at the rate 1.3 + i lu_im (model::mode_lu_o), M the
/// complex-rate matrix at 1.3 + 0.7 i, b_i = 1 / (1 + i), the residual formed as the complex product
/// (Re + i Im)(x_re + i x_im) apart from the real form's layout; and the LU's pivot range
fn mode_solve_residual(lu_im: f64) -> (f64, (f64, f64)) {
    let (ctx, zh, zl) = synth();
    let z8 = parts8(&zh, &zl);
    let view: Vec<&[f64]> = z8.iter().map(|v| v.as_slice()).collect();
    let (re, im) = (DD::from_f64(1.3), DD::from_f64(0.7));
    let n = ctx.len() - 1;
    let lu = mode_lu_o(&ctx, &view, re, DD::from_f64(lu_im), true).unwrap();
    let b: Vec<OD> = (0..2 * n).map(|i| OD::from_f64(1.0) / OD::from_f64(1.0 + i as f64)).collect();
    let mut x = b.clone();
    lu.solve(&mut x);
    let (mr, mi, ld) = mode_matrix_c_in::<Octo, Oun<2>, 1>(&ctx, &view, re, im, true).unwrap();
    let mut worst = 0f64;
    for i in 0..n {
        let (mut rr, mut ri) = (-b[i], -b[i + n]);
        for j in 0..n {
            let (ar, ai) = (od_at(&mr, j * ld + i), od_at(&mi, j * ld + i));
            rr = rr + (ar * x[j] - ai * x[j + n]);
            ri = ri + (ai * x[j] + ar * x[j + n]);
        }
        worst = worst.max(rr.abs().to_f64()).max(ri.abs().to_f64());
    }
    (worst, lu.pivot_range())
}

/// The octo-double LU of the complex-rate matrix's real form solves M x = b to within 1e-100 of max |b| = 1, the
/// residual formed as the complex product. The control, the LU at the conjugate rate 1.3 - 0.7 i, must leave a
/// residual above 1e-6.
#[test]
fn mode_c_octo_lu_solves() {
    let (r, (pmin, pmax)) = mode_solve_residual(0.7);
    let (rc, _) = mode_solve_residual(-0.7);
    println!("octo-double LU of M(1.3 + 0.7 i): max |M x - b| {r:.2e}, |u_kk| in [{pmin:.2e}, {pmax:.2e}]; control (LU at the conjugate rate) {rc:.2e}");
    assert!(r < 1e-100, "the octo-double solve's residual: {r:e}");
    assert!(rc > 1e-6, "control: the conjugate rate's LU is not seen ({rc:e})");
}

/// (entries whose real part differs in the bits of any nonzero part, entries whose imaginary part is not the exact
/// negative) of the octo-double matrix at 1.3 - i li against the one at 1.3 + 0.7 i
fn conjugate_differs(li: f64) -> (usize, usize) {
    let (re, im) = (DD::from_f64(1.3), DD::from_f64(0.7));
    let (ar, ai) = complex_in::<Octo, Oun<2>>(re, im, 0);
    let (br, bi) = complex_in::<Octo, Oun<2>>(re, -DD::from_f64(li), 0);
    // zeros of either sign agree: an entry the build leaves zero has no sign to conjugate
    let same = |x: f64, y: f64| x.to_bits() == y.to_bits() || (x == 0.0 && y == 0.0);
    let differ = |a: &[Vec<f64>], b: &[Vec<f64>], neg: f64| (0..a[0].len()).filter(|&k| (0..8).any(|q| !same(a[q][k], neg * b[q][k]))).count();
    (differ(&ar, &br, 1.0), differ(&ai, &bi, -1.0))
}

/// The octo-double matrix at the conjugate rate is the conjugate matrix bit for bit, M(conj lam) = conj M(lam): the
/// equations are real and every operation on the imaginary tangent is odd in it, so a contour symmetric about the real
/// axis needs only its upper half's builds. The control, the rate's imaginary part one ulp off, must differ.
#[test]
fn mode_c_conjugate_rate_is_the_conjugate_matrix() {
    let (r, i) = conjugate_differs(0.7);
    let (rc, ic) = conjugate_differs(f64::from_bits(0.7f64.to_bits() + 1));
    println!("octo-double M(1.3 - 0.7 i) against conj M(1.3 + 0.7 i): {r} real and {i} imaginary entries differ; control (one ulp) {rc} {ic}");
    assert_eq!((r, i), (0, 0), "the conjugate rate's matrix is not the conjugate");
    assert!(rc + ic > 0, "control: one ulp of the rate is not seen");
}

/// max |mode_jvp - M v| / max |M v| at the real rate r, M the double-double mode matrix and M v its product in
/// double-double; v = sin(1.3 i + 0.7) on the L - 1 unknowns and 1e3 on Delta (which the product does not read).
/// shift: the product taken at r + shift (the control)
fn mode_jvp_gap(r: f64, shift: f64) -> f64 {
    let (ctx, zh, zl) = synth();
    let l = ctx.len();
    let n = l - 1;
    let (mh, ml, ld) = crate::model::mode_matrix(&ctx, &zh, &zl, DD::from_f64(r), false).unwrap();
    let vh: Vec<f64> = (0..l).map(|i| if i < n { (1.3 * i as f64 + 0.7).sin() } else { 1e3 }).collect();
    let vl = vec![0.0; l];
    let want: Vec<DD> = (0..n)
        .map(|i| (0..n).fold(DD::ZERO, |acc, j| acc + DD::new(mh[j * ld + i], ml[j * ld + i]) * DD::from_f64(vh[j])))
        .collect();
    let (gh, gl) = crate::model::mode_jvp(&ctx, &zh, &zl, &vh, &vl, DD::from_f64(r + shift), false).unwrap();
    assert_eq!(gh.len(), n);
    let (mut d, mut s) = (0.0f64, 0.0f64);
    for i in 0..n {
        d = d.max((DD::new(gh[i], gl[i]) - want[i]).abs().hi);
        s = s.max(want[i].abs().hi);
    }
    d / s
}

/// mode_jvp (multishoot's product without the matrix) against the mode matrix times v at rates 0, 0.3 and 1.7.
/// Pass: relative gap at most 1e-28. Control: the product at 0.3 + 1e-9 must exceed it.
#[test]
fn mode_jvp_is_the_matrix_times_v() {
    for r in [0.0, 0.3, 1.7] {
        let g = mode_jvp_gap(r, 0.0);
        println!("rate {r}: mode_jvp against M v, relative gap {g:.2e}");
        assert!(g <= 1e-28, "rate {r}: {g:e}");
    }
    let g = mode_jvp_gap(0.3, 1e-9);
    println!("control, the product at 0.3 + 1e-9: relative gap {g:.2e}");
    assert!(g > 1e-28, "control did not fire");
}

/// mode_matrix_real_dd (real tangents) is mode_matrix's real part bit for bit at rates 0, 0.3 and 1.7. Control: the
/// real-tangent matrix at 0.3 plus one ulp must differ.
#[test]
fn mode_matrix_real_dd_is_the_real_part() {
    let (ctx, zh, zl) = synth();
    let differ = |r: f64, r_real: f64| {
        let (ah, al, ld) = crate::model::mode_matrix(&ctx, &zh, &zl, DD::from_f64(r), false).unwrap();
        let (bh, bl, ldb) = crate::model::mode_matrix_real_dd(&ctx, &zh, &zl, DD::from_f64(r_real), false).unwrap();
        assert_eq!(ld, ldb);
        ah.iter().zip(&bh).chain(al.iter().zip(&bl)).filter(|(a, b)| a.to_bits() != b.to_bits()).count()
    };
    for r in [0.0, 0.3, 1.7] {
        let d = differ(r, r);
        println!("rate {r}: {d} entries differ");
        assert_eq!(d, 0, "rate {r}");
    }
    let d = differ(0.3, f64::from_bits(0.3f64.to_bits() + 1));
    println!("control, one ulp up: {d} entries differ");
    assert!(d > 0, "control did not fire");
}

/// The block-storage mode LU (model::mode_staircase) solves the mode system as the dense double-double LU does, at
/// rates 0, 0.3 and 1.7: x of (b, 0) against the dense solve of b. Pass: relative gap at most 1e-9 (the f64 entries of
/// the blocks against double-double ones, times the conditioning) and the globals zero. Control: the block factors at
/// 0.3 + 1e-3 against the dense solve at 0.3 must exceed 1e-6.
#[test]
fn mode_staircase_solves_like_dense() {
    let (ctx, zh, zl) = synth();
    let gap = |r: f64, r_block: f64| -> (f64, f64) {
        let (mh, ml, ld) = crate::model::mode_matrix_real_dd(&ctx, &zh, &zl, DD::from_f64(r), false).unwrap();
        let n = zh.len() - 1;
        let dense = crate::linalg::DDLu::factor(n, ld, mh, ml, false).unwrap();
        let block = crate::model::mode_staircase(&ctx, &zh, &zl, DD::from_f64(r_block), false).unwrap();
        let b: Vec<DD> = (0..n).map(|i| DD::from_f64((1.3 * i as f64 + 0.7).sin())).collect();
        let mut xd = b.clone();
        dense.solve(&mut xd);
        let mut xb = b.clone();
        xb.resize(block.n, DD::ZERO);
        block.solve(&mut xb);
        let glob = xb[n..].iter().map(|g| g.hi.abs()).fold(0.0, f64::max);
        let num = (0..n).map(|i| (xb[i] - xd[i]).hi.abs()).fold(0.0, f64::max);
        let den = xd.iter().map(|x| x.hi.abs()).fold(0.0, f64::max);
        (num / den, glob)
    };
    for r in [0.0, 0.3, 1.7] {
        let (g, glob) = gap(r, r);
        println!("rate {r}: block against dense solve, relative gap {g:.2e}, globals {glob:e}");
        assert!(g <= 1e-9 && glob == 0.0, "rate {r}: {g:e} {glob:e}");
    }
    let (g, _) = gap(0.3, 0.3 + 1e-3);
    println!("control, block factors at 0.3 + 1e-3: relative gap {g:.2e}");
    assert!(g > 1e-6, "control did not fire");
}
