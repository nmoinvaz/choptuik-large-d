//! Dss sets multishoot's `Equations::REUSE_WORK`: a segment's evaluation (`taylor_coeffs`) then gets its thread's work
//! as the last one left it. That keeps the bits only if every form `taylor_coeffs` runs writes each entry of the work
//! before it reads it. The order-at-a-time form (`taylor_coeffs_at`) is not checked: multishoot's jet sessions, its
//! only callers, make their own works. Each check runs the recursion on a new work and on one with NaN in every entry past order 0 (and with the
//! tilted form's extra scratch series already added), and compares the coefficients 0..=kt bit for bit: the field
//! form, the lane-vector form with its two sums fused and stored (`fuse_sd`), the in-place form (`taylor_coeffs_into`),
//! and the tilted chart (on f64 lanes its in-place form, `taylor_coeffs_tilted_into`), on double-double and f64-tangent
//! lanes, and the field form on jet lanes. Its control leaves order 0 poisoned too, and the check must see it.
//!
//! ```text
//! cargo test --profile release-dev --lib reuse_
//! ```
use crate::cols_tests::{lane_field, Rng};
use crate::dd::DD;
use crate::dv::DV;
use crate::field::Fl;
use crate::lane::{Dtn, Fu, Fun, Jet, Lane, OJet, QJet};
use crate::model::{taylor_coeffs, work, Ctx, Tilt, BY_FIELDS, FUSE_SD, INTO_FORM};
use crate::qd_residual::synth_b;
use multishoot::Work;
use std::f64::consts::PI;

const B: usize = 2;
/// the work of a tilted step: N_AUX plus the tilted form's 7 series
const NAUX_TILTED: usize = 15 + 7;

/// the segment [0.01, 0.02] of synth_b's nodes tilted by h = 1e-4 cos 2 theta
fn tilted() -> Tilt<B> {
    let m = Ctx::<B>::M;
    let th: Vec<f64> = (0..m).map(|j| PI * j as f64 / m as f64).collect();
    let h: Vec<f64> = th.iter().map(|t| 1e-4 * (2.0 * t).cos()).collect();
    let hp: Vec<f64> = th.iter().map(|t| -2e-4 * (2.0 * t).sin()).collect();
    let z = vec![0.0; m];
    Tilt { xa: 0.01, xb: 0.02, h: Fl::<DV, B>::load(&h, &z), hp: Fl::<DV, B>::load(&hp, &z), mutate: 0, inward: false }
}

/// a work of order kt with NaN in every entry, its scratch series as many as a tilted step leaves
fn poisoned<T: Lane>(kt: usize) -> Work<T, B> {
    let m = 8 * B;
    let nan = Fl::<T, B>::from_vt(&Fl::<DV, B>::load(&vec![f64::NAN; m], &vec![0.0; m]), &Fl::zero());
    let mut w = work::<T, B>(kt);
    w.aux.resize(NAUX_TILTED, vec![Fl::<T, B>::zero(); kt + 2]);
    for series in w.c.iter_mut().chain(w.aux.iter_mut()) {
        series.iter_mut().for_each(|x| *x = nan);
    }
    w
}

/// the bits of coefficients 0..=kt of every field (values hi and lo, and f64 tangents)
fn coeff_bits<T: Lane>(w: &Work<T, B>) -> Vec<u64> {
    let mut bits = Vec::new();
    for series in &w.c {
        for f in &series[..=w.kt] {
            for x in &f.0 {
                let v = x.val();
                bits.extend(v.hi.to_array().iter().chain(&v.lo.to_array()).map(|y| y.to_bits()));
                if T::TAN_F64 {
                    for k in 0..T::NT {
                        bits.extend(x.tan64(k).to_array().iter().map(|y| y.to_bits()));
                    }
                }
            }
        }
    }
    bits
}

/// (differing coefficient bits, NaN among the poisoned run's) for a random state at x0 and order kt, by the field
/// form when `fields`; with `skip0` the poisoned work's order 0 is left as NaN (the control)
fn poison_diff<T: Lane>(ctx: &Ctx<B>, seed: u64, x0: f64, kt: usize, fields: bool, skip0: bool) -> (usize, bool) {
    let mut r = Rng(seed);
    let mut omega = T::from_vt(DV::splat(DD::from_f64(1.0 + r.next())), DV::splat(DD::from_f64(r.next() - 0.5)));
    if T::TAN_F64 {
        for k in 1..T::NT {
            omega.set_tan64(k, crate::v8::V8::splat(r.next() - 0.5));
        }
    }
    let s: Vec<Fl<T, B>> = (0..4).map(|_| lane_field::<T, B>(&mut r, 0)).collect();
    let mut fresh = work::<T, B>(kt);
    let mut used = poisoned::<T>(kt);
    for f in 0..4 {
        fresh.c[f][0] = s[f];
        if !skip0 {
            used.c[f][0] = s[f];
        }
    }
    BY_FIELDS.with(|c| c.set(fields));
    taylor_coeffs(ctx, x0, omega, &mut fresh);
    taylor_coeffs(ctx, x0, omega, &mut used);
    BY_FIELDS.with(|c| c.set(false));
    // the tilted form adds its scratch series to the new work, and only that form does
    let tilted = ctx.tilt.as_ref().is_some_and(|t| t.covers(x0));
    assert_eq!(fresh.aux.len() == NAUX_TILTED, tilted, "the tilted form ran exactly in the tilted segment");
    let (a, b) = (coeff_bits(&fresh), coeff_bits(&used));
    assert!(a.iter().all(|&x| f64::from_bits(x).is_finite()), "the new work's coefficients are finite");
    (a.iter().zip(&b).filter(|(x, y)| x != y).count(), b.iter().any(|&x| f64::from_bits(x).is_nan()))
}

/// every form a lane type T runs (the field form, the lane-vector form on f64 lanes with its sums fused and stored, the
/// tilted chart) at orders kt 1, 2, 5, 20 and 36, two seeds each: the differing bits, summed
fn all_forms<T: Lane>(skip0: bool) -> usize {
    let (mut ctx, _, _) = synth_b::<B>();
    ctx.tilt = Some(tilted());
    // (field form, fused sums, in place); the fused form leaves ps, pd, gs and gd unwritten, and must not read them
    // either
    let forms: &[(bool, Option<bool>, Option<bool>)] = if T::VAL_F64 || T::TAN_F64 {
        &[(true, None, None), (false, Some(true), None), (false, Some(false), None), (false, None, Some(true))]
    } else {
        &[(true, None, None)]
    };
    let mut nd = 0;
    for &(fields, fuse, into) in forms {
        FUSE_SD.with(|f| f.set(fuse));
        INTO_FORM.with(|f| f.set(into));
        // 0.015 is in the tilted segment, 0.05 and 0.3 in plain ones
        for x0 in [0.015, 0.05, 0.3] {
            for kt in [1, 2, 5, 20, 36] {
                for s in 0..2u64 {
                    let (d, nan) = poison_diff::<T>(&ctx, 0x5851_f42d_4c95_7f2d ^ (s * 131 + kt as u64), x0, kt, fields, skip0);
                    assert_eq!(d > 0, nan, "a changed coefficient without NaN, or the reverse");
                    nd += d;
                }
            }
        }
    }
    FUSE_SD.with(|f| f.set(None));
    INTO_FORM.with(|f| f.set(None));
    nd
}

#[test]
fn reuse_poisoned_work() {
    assert_eq!(all_forms::<DV>(false), 0, "double-double lanes read an entry they had not written");
    assert_eq!(all_forms::<Fu>(false), 0, "Fu lanes read an entry they had not written");
    assert_eq!(all_forms::<Fun<4>>(false), 0, "Fun<4> lanes read an entry they had not written");
    assert_eq!(all_forms::<Dtn<4>>(false), 0, "Dtn<4> lanes read an entry they had not written");
    assert_eq!(all_forms::<Jet<4>>(false), 0, "Jet<4> lanes read an entry they had not written");
    assert_eq!(all_forms::<QJet<4>>(false), 0, "QJet<4> lanes read an entry they had not written");
    assert_eq!(all_forms::<OJet<4>>(false), 0, "OJet<4> lanes read an entry they had not written");
}

#[test]
fn reuse_control() {
    // order 0 left poisoned: every form must carry the NaN into its coefficients
    assert!(all_forms::<DV>(true) > 0, "the check missed a poisoned order 0 on double-double lanes");
    assert!(all_forms::<Fun<4>>(true) > 0, "the check missed a poisoned order 0 on Fun<4> lanes");
    assert!(all_forms::<OJet<4>>(true) > 0, "the check missed a poisoned order 0 on OJet<4> lanes");
}
