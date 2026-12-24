//! The tilted chart of one segment (`Ctx::tilt`, `model::taylor_coeffs_tilted`; #1153, notes/LOW_D_CONTINUE.md
//! section 3), on the small synthetic context of qd_residual (nodes 0.005, 0.01, 0.02, 0.05, 0.1; the segment
//! [0.01, 0.02] tilted).
//!
//! ```text
//! cargo test --release --lib tilt_
//! ```
//! - tilt_h0: with h = 0 the tilted recursion is the march in x, its products in another order: the end states
//!   agree to double-double rounding.
//! - tilt_chart: with h = 1e-4 cos 2 theta both charts reach the same node state (beta vanishes there), up to the
//!   tau truncation of the two charts; its control, the chart's term omega x_theta dropped, misses by far more.
//! - tilt_span: the same with one bump over two segments: the state at the node between them is on its tilted line,
//!   so it differs from the march in x, and the state at the far end does not.
//! - tilt_untouched: the other segments' steps keep their bits with the tilt set.
//! - tilt_inward: out through the tilted segment and back in, the inward march on the inward chart, returns the node
//!   state as the march in x does; its control, the inward segment's first step in x (TILT_MUT_MIXED), misses by far
//!   more.
//! - tilt_hp_check, tilt_hp_mapped: set_tilt's check that hp is dh/dtheta, on the uniform grid and on a mapped one.
use crate::dd::DD;
use crate::dv::DV;
use crate::field::{Fl, State};
use crate::model::{centre_state, taylor_path, tilt_hp_mismatch, work, Ctx, Tilt, TILT_MUT_MIXED, TILT_MUT_NOCHART};
use crate::qd_residual::synth_b;
use multishoot::Rate;
use std::f64::consts::PI;

const B: usize = 2;

/// synth_b's context with data of the right parity: p1 odd (period 2 pi, f(theta + pi) = -f(theta)), c0 even
/// (period pi). synth_b's own data (p1 = 0.3 sin 2 theta) is even, fine for its code-path checks but not a smooth
/// solution of the folded system, whose tau truncation then falls only like 1/M
fn synth_parity<const BB: usize>() -> (Ctx<BB>, Vec<f64>, Vec<f64>) {
    let (ctx, mut zh, mut zl) = synth_b::<BB>();
    let m = Ctx::<BB>::M;
    for j in 0..m {
        let t = PI * j as f64 / m as f64;
        zh[j] = 0.3 * t.sin() + 0.02 * (3.0 * t).sin();
        zh[m + j] = 0.6 + 0.05 * (2.0 * t).cos();
        zl[j] = 0.0;
        zl[m + j] = 0.0;
    }
    (ctx, zh, zl)
}

/// the state at node 0.01 (the centre state carried through the first segment) and omega
fn at_node1(ctx: &Ctx<B>, zh: &[f64], zl: &[f64]) -> (State<DV, B>, DV) {
    let m = Ctx::<B>::M;
    let l = ctx.len();
    let omega = DV::splat(DD::TWO_PI / DD::new(zh[l - 1], zl[l - 1]));
    let s0: State<DV, B> = centre_state(ctx, &ctx.fld(zh, zl, 0), &ctx.fld(zh, zl, m), omega, &Rate::ZERO);
    let mut w = work::<DV, B>(ctx.kt);
    (taylor_path(ctx, &s0, &ctx.segs[0], omega, &mut w), omega)
}

/// h = amp cos 2 theta and hp = -2 amp sin 2 theta on the half grid, the segment [0.01, 0.02] run outward
fn tilt(amp: f64, mutate: u8) -> Tilt<B> {
    tilt_dir(amp, mutate, false)
}

fn tilt_dir(amp: f64, mutate: u8, inward: bool) -> Tilt<B> {
    let m = Ctx::<B>::M;
    let th: Vec<f64> = (0..m).map(|j| PI * j as f64 / m as f64).collect();
    let h: Vec<f64> = th.iter().map(|t| amp * (2.0 * t).cos()).collect();
    let hp: Vec<f64> = th.iter().map(|t| -2.0 * amp * (2.0 * t).sin()).collect();
    let z = vec![0.0; m];
    Tilt { xa: 0.01, xb: 0.02, h: Fl::<DV, B>::load(&h, &z), hp: Fl::<DV, B>::load(&hp, &z), mutate, inward }
}

/// the largest relative difference over the four fields and the grid
fn rel(a: &State<DV, B>, b: &State<DV, B>) -> f64 {
    let m = Ctx::<B>::M;
    let mut out = 0.0f64;
    for f in 0..4 {
        let scale = (0..m).map(|j| a[f].get(j).hi.abs()).fold(1e-300, f64::max);
        for j in 0..m {
            out = out.max((a[f].get(j) - b[f].get(j)).hi.abs() / scale);
        }
    }
    out
}

fn end_of(ctx: &Ctx<B>, s1: &State<DV, B>, omega: DV) -> State<DV, B> {
    let mut w = work::<DV, B>(ctx.kt);
    taylor_path(ctx, s1, &ctx.segs[1], omega, &mut w)
}

#[test]
fn tilt_h0() {
    let (mut ctx, zh, zl) = synth_parity::<B>();
    let (s1, omega) = at_node1(&ctx, &zh, &zl);
    let plain = end_of(&ctx, &s1, omega);
    ctx.tilt = Some(tilt(0.0, 0));
    let tilted = end_of(&ctx, &s1, omega);
    let d = rel(&plain, &tilted);
    println!("tilt_h0: relative difference of the end states {d:.3e}");
    assert!(d < 1e-27, "h = 0: the tilted recursion differs from the march in x by {d:e}");
}

#[test]
fn tilt_chart() {
    let (mut ctx, zh, zl) = synth_parity::<B>();
    let (s1, omega) = at_node1(&ctx, &zh, &zl);
    let plain = end_of(&ctx, &s1, omega);
    ctx.tilt = Some(tilt(1e-4, 0));
    let tilted = end_of(&ctx, &s1, omega);
    ctx.tilt = Some(tilt(1e-4, TILT_MUT_NOCHART));
    let control = end_of(&ctx, &s1, omega);
    let (d, dc) = (rel(&plain, &tilted), rel(&plain, &control));
    println!("tilt_chart: tilted against the march in x {d:.3e}; the control (no chart term) {dc:.3e}");
    assert!(d.is_finite() && dc.is_finite());
    assert!(d < 1e-12, "the tilted chart misses the march in x by {d:e} at M 16 (6.6e-14 when written)");
    assert!(dc > 1e3 * d, "the control must miss by far more than the chart: {dc:e} against {d:e}");
}

#[test]
fn tilt_span() {
    let (mut ctx, zh, zl) = synth_parity::<B>();
    let (s1, omega) = at_node1(&ctx, &zh, &zl);
    let far = *ctx.segs[2].last().unwrap();
    let both = |ctx: &Ctx<B>| {
        let mut w = work::<DV, B>(ctx.kt);
        let mid = taylor_path(ctx, &s1, &ctx.segs[1], omega, &mut w);
        let end = taylor_path(ctx, &mid, &ctx.segs[2], omega, &mut w);
        (mid, end)
    };
    let plain = both(&ctx);
    ctx.tilt = Some(Tilt { xb: far, ..tilt(1e-4, 0) });
    let tilted = both(&ctx);
    ctx.tilt = Some(Tilt { xb: far, ..tilt(1e-4, TILT_MUT_NOCHART) });
    let control = both(&ctx);
    let (mid, end, dc) = (rel(&plain.0, &tilted.0), rel(&plain.1, &tilted.1), rel(&plain.1, &control.1));
    println!("tilt_span to {far}: at the node between {mid:.3e}, at the far end {end:.3e}; the control {dc:.3e}");
    assert!(mid > 1e-6, "the node between lies on a tilted line, its state must differ: {mid:e}");
    assert!(end < 1e-11, "the chart over two segments misses the march in x by {end:e}");
    assert!(dc > 1e3 * end, "the control must miss by far more than the chart: {dc:e} against {end:e}");
}

#[test]
fn tilt_untouched() {
    let (mut ctx, zh, zl) = synth_parity::<B>();
    let (s1, omega) = at_node1(&ctx, &zh, &zl);
    let s2 = end_of(&ctx, &s1, omega);
    let mut w = work::<DV, B>(ctx.kt);
    let plain = taylor_path(&ctx, &s2, &ctx.segs[2], omega, &mut w);
    ctx.tilt = Some(tilt(1e-4, 0));
    let mut w = work::<DV, B>(ctx.kt);
    let with_tilt = taylor_path(&ctx, &s2, &ctx.segs[2], omega, &mut w);
    for f in 0..4 {
        for j in 0..Ctx::<B>::M {
            let (a, b) = (plain[f].get(j), with_tilt[f].get(j));
            assert!(a.hi.to_bits() == b.hi.to_bits() && a.lo.to_bits() == b.lo.to_bits(), "segment 2 changed bits");
        }
    }
}

/// diagnostic: the chart difference against h and M (cargo test --release --lib tilt_scan -- --ignored --nocapture)
fn scan_one<const BB: usize>(amp: f64) -> f64 {
    let (mut ctx, zh, zl) = synth_parity::<BB>();
    let m = Ctx::<BB>::M;
    let l = ctx.len();
    let omega = DV::splat(DD::TWO_PI / DD::new(zh[l - 1], zl[l - 1]));
    let s0: State<DV, BB> = centre_state(&ctx, &ctx.fld(&zh, &zl, 0), &ctx.fld(&zh, &zl, m), omega, &Rate::ZERO);
    let mut w = work::<DV, BB>(ctx.kt);
    let s1 = taylor_path(&ctx, &s0, &ctx.segs[0], omega, &mut w);
    let plain = taylor_path(&ctx, &s1, &ctx.segs[1], omega, &mut w);
    let th: Vec<f64> = (0..m).map(|j| PI * j as f64 / m as f64).collect();
    let h: Vec<f64> = th.iter().map(|t| amp * (2.0 * t).cos()).collect();
    let hp: Vec<f64> = th.iter().map(|t| -2.0 * amp * (2.0 * t).sin()).collect();
    let z = vec![0.0; m];
    ctx.tilt = Some(Tilt { xa: 0.01, xb: 0.02, h: Fl::<DV, BB>::load(&h, &z), hp: Fl::<DV, BB>::load(&hp, &z), mutate: 0, inward: false });
    let mut w = work::<DV, BB>(ctx.kt);
    let t = taylor_path(&ctx, &s1, &ctx.segs[1], omega, &mut w);
    let mut out = 0.0f64;
    for f in 0..4 {
        let scale = (0..m).map(|j| plain[f].get(j).hi.abs()).fold(1e-300, f64::max);
        for j in 0..m {
            out = out.max((plain[f].get(j) - t[f].get(j)).hi.abs() / scale);
        }
    }
    out
}

#[test]
#[ignore]
fn tilt_scan() {
    for amp in [1e-4, 5e-5, 2.5e-5] {
        let (d16, d32, d64) = (scan_one::<2>(amp), scan_one::<4>(amp), scan_one::<8>(amp));
        println!("amp {amp:.1e}: M 16 {d16:.3e}  M 32 {d32:.3e}  M 64 {d64:.3e}");
        // the theta truncation falls fast with M until the double-double floor (about 1e-18 here) holds it
        assert!(d32 < 1e-3 * d16 && d64 < 1e-17, "no fall with M: {d16:e}, {d32:e}, {d64:e}");
    }
}

#[test]
fn tilt_hp_check() {
    // set_tilt's check: a consistent pair passes; hp off by 0.1% must fail it (the control)
    let m = Ctx::<B>::M;
    let th: Vec<f64> = (0..m).map(|j| PI * j as f64 / m as f64).collect();
    let h: Vec<f64> = th.iter().map(|t| 1e-4 * (2.0 * t).cos() + 3e-5 * (6.0 * t).sin()).collect();
    let hp: Vec<f64> = th.iter().map(|t| -2e-4 * (2.0 * t).sin() + 1.8e-4 * (6.0 * t).cos()).collect();
    let (e, s) = tilt_hp_mismatch(&h, &hp, None);
    println!("tilt_hp_check: consistent pair {:.3e} of max|hp| {s:.3e}", e);
    assert!(e <= 1e-12 * s, "a consistent pair fails the check: {e:e} against {s:e}");
    let bad: Vec<f64> = hp.iter().map(|v| v * 1.001).collect();
    let (eb, sb) = tilt_hp_mismatch(&h, &bad, None);
    println!("tilt_hp_check: control, hp x 1.001: {eb:.3e} of {sb:.3e}");
    assert!(eb > 1e-10 * sb, "the control must fail the check: {eb:e} against {sb:e}");
}

#[test]
fn tilt_inward() {
    // out from node 0.01 to 0.02 on the outward chart, then back on the inward chart (the same steps reversed); the
    // march in x the same way gives the round trip's own error
    let (mut ctx, zh, zl) = synth_parity::<B>();
    let (s1, omega) = at_node1(&ctx, &zh, &zl);
    let back: Vec<f64> = ctx.segs[1].iter().rev().copied().collect();
    let mut round = |out: Option<Tilt<B>>, inw: Option<Tilt<B>>| {
        ctx.tilt = out;
        let s2 = end_of(&ctx, &s1, omega);
        ctx.tilt = inw;
        let mut w = work::<DV, B>(ctx.kt);
        taylor_path(&ctx, &s2, &back, omega, &mut w)
    };
    let plain = round(None, None);
    let tilted = round(Some(tilt(1e-4, 0)), Some(tilt_dir(1e-4, 0, true)));
    let mixed = round(Some(tilt(1e-4, 0)), Some(tilt_dir(1e-4, TILT_MUT_MIXED, true)));
    // the outward chart's covering run inward: the first step in x, every later one on the chart
    let outward_cover = round(Some(tilt(1e-4, 0)), Some(tilt(1e-4, 0)));
    let (dp, dt, dm, dc) = (rel(&s1, &plain), rel(&s1, &tilted), rel(&s1, &mixed), rel(&s1, &outward_cover));
    println!("tilt_inward: round trip in x {dp:.3e}, on the charts {dt:.3e}; controls: first step in x {dm:.3e}, outward cover {dc:.3e}");
    assert!(dp.is_finite() && dt.is_finite() && dm.is_finite() && dc.is_finite());
    // in x the steps undo each other to rounding; on the charts the quartic x(xi) leaves the Taylor truncation
    // (7.2e-24 when written)
    assert!(dt < 1e-20, "the inward chart's round trip misses by {dt:e} (in x: {dp:e})");
    assert!(dm > 1e3 * dt && dc > 1e3 * dt, "the controls must miss by far more: {dm:e}, {dc:e} against {dt:e}");
}

#[test]
fn tilt_hp_mapped() {
    // a mapped grid theta_j = g(s_j), g(s) = s + e sin 2s (g(s + pi) = g(s) + pi), s_j = pi j / M,: h and hp at the
    // mapped angles pass with gp = g'(s_j), and fail without it (the control)
    let m = Ctx::<B>::M;
    let e = 0.05;
    let s: Vec<f64> = (0..m).map(|j| PI * j as f64 / m as f64).collect();
    let th: Vec<f64> = s.iter().map(|v| v + e * (2.0 * v).sin()).collect();
    let gp: Vec<f64> = s.iter().map(|v| 1.0 + 2.0 * e * (2.0 * v).cos()).collect();
    let h: Vec<f64> = th.iter().map(|t| 1e-4 * (2.0 * t).cos()).collect();
    let hp: Vec<f64> = th.iter().map(|t| -2e-4 * (2.0 * t).sin()).collect();
    let (em, sm) = tilt_hp_mismatch(&h, &hp, Some(&gp));
    let (eu, su) = tilt_hp_mismatch(&h, &hp, None);
    println!("tilt_hp_mapped: with g' {em:.3e} of {sm:.3e}; control, without g' {eu:.3e} of {su:.3e}");
    // h(g(s)) is not a trigonometric polynomial in s, but at e 0.05 its tail at M 16 is below 1e-13 (numpy: 1.6e-14)
    assert!(em <= 1e-12 * sm, "a consistent mapped pair fails the check: {em:e} against {sm:e}");
    assert!(eu > 1e-2 * su, "the control must fail: {eu:e} against {su:e}");
}
