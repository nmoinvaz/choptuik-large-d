//! The lane-vector form of the Taylor recursion (`taylor_coeffs_cols`, the f64 lanes' default) against the field-wide
//! form (`taylor_coeffs_fields`) bit for bit: the Taylor coefficients on random and edge states, and the f64 Jacobian
//! of the synthetic context (qd_residual::synth_b), with 1, 4 and 8 f64 tangents, the double-double base and values
//! alone. Each check's control (Ctx::mutate = COLS_MUT_ULP, one ulp of p_1 in one lane of the lane-vector form) must
//! fail it. The tilted chart's lane-vector form (`taylor_coeffs_tilted_cols`) is checked the same way against its
//! field-wide form (`taylor_coeffs_tilted`), on its segment of the synthetic context. Every check runs each form of the
//! lane-vector sums (`Form`): operands stored, fused (`fuse_sd`) and lean (`taylor_coeffs_lean`,
//! `taylor_coeffs_tilted_lean`).
//!
//! ```text
//! cargo test --profile release-dev --lib cols_
//! ```
use crate::dd::DD;
use crate::dv::DV;
use crate::field::Fl;
use crate::lane::{Dtn, Fu, Fun, Lane, F8};
use crate::model::{
    fuse_sd, taylor_coeffs, work, Ctx, Tilt, BY_FIELDS, COLS_FIELD_TILT, COLS_FORM, COLS_LEAN, COLS_MUT_ULP,
    COLS_MUT_ULP_TILT, COLS_STORED, FUSE_SD,
};
use crate::qd_residual::synth_b;
use crate::v8::V8;
use multishoot::Work;
use std::f64::consts::PI;

/// The forms of the lane-vector sums: their operands stored (`taylor_coeffs_cols`, `taylor_coeffs_tilted_cols`),
/// fused into the sums (`fuse_sd`; the tilted step stores them), or lean (`taylor_coeffs_lean`,
/// `taylor_coeffs_tilted_lean`), the default
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Form {
    Stored,
    Fused,
    Lean,
}

pub(crate) const FORMS: [Form; 3] = [Form::Stored, Form::Fused, Form::Lean];

/// ask this thread's `taylor_coeffs` for the form f; None leaves the defaults
pub(crate) fn ask(f: Option<Form>) {
    let (fuse, cols) = match f {
        None => (None, None),
        Some(Form::Stored) => (Some(false), Some(COLS_STORED)),
        Some(Form::Fused) => (Some(true), Some(COLS_STORED)),
        Some(Form::Lean) => (None, Some(COLS_LEAN)),
    };
    FUSE_SD.with(|c| c.set(fuse));
    COLS_FORM.with(|c| c.set(cols));
}

/// the form this thread asked for (Lean without a request, HP_COLS_FORM unset), read from the requests themselves so
/// that the control COLS_MUT_FUSE, which makes `taylor_coeffs` ignore them, does not move it
pub(crate) fn asked() -> Form {
    let fuse = FUSE_SD.with(|f| f.get());
    match COLS_FORM.with(|c| c.get()) {
        Some(COLS_LEAN) => Form::Lean,
        None if fuse.is_none() => Form::Lean,
        _ if fuse.unwrap_or_else(fuse_sd) => Form::Fused,
        _ => Form::Stored,
    }
}

/// which of ps, pd, gs and gd (aux 9 to 12) a form leaves unwritten: all four when fused, ps and pd when lean, none
/// when stored; the tilted step stores all four unless lean
fn unwritten(f: Form, tilt: bool) -> [bool; 4] {
    match f {
        Form::Lean => [true, true, false, false],
        Form::Fused if !tilt => [true; 4],
        _ => [false; 4],
    }
}

/// the segment [0.01, 0.02] of synth_b's nodes tilted by h = 1e-4 cos 2 theta
pub(crate) fn tilted<const B: usize>() -> Tilt<B> {
    let m = Ctx::<B>::M;
    let th: Vec<f64> = (0..m).map(|j| PI * j as f64 / m as f64).collect();
    let h: Vec<f64> = th.iter().map(|t| 1e-4 * (2.0 * t).cos()).collect();
    let hp: Vec<f64> = th.iter().map(|t| -2e-4 * (2.0 * t).sin()).collect();
    let z = vec![0.0; m];
    Tilt { xa: 0.01, xb: 0.02, h: Fl::<DV, B>::load(&h, &z), hp: Fl::<DV, B>::load(&hp, &z), mutate: 0, inward: false }
}

/// xorshift64*: a fixed stream of uniform [0, 1) doubles
pub(crate) struct Rng(pub(crate) u64);

impl Rng {
    pub(crate) fn next(&mut self) -> f64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        (self.0.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// The inputs of the coefficient checks: 0 random, 1 signed zeros (a third of the entries +0 or -0), 2 zero tangents,
/// 3 extreme magnitudes (entries times 2^+-500, x0 = 2^-600: overflow, underflow and their infinities and NaNs), 4
/// NaN and infinite entries among random ones
const EDGES: [&str; 5] = ["random", "signed zeros", "zero tangents", "extreme magnitudes", "NaN and inf"];

/// one entry of the kind `edge`
fn entry(r: &mut Rng, edge: usize) -> f64 {
    let x = 2.0 * r.next() - 1.0;
    match edge {
        1 if r.next() < 1.0 / 3.0 => {
            if r.next() < 0.5 {
                0.0
            } else {
                -0.0
            }
        }
        3 => x * if r.next() < 0.5 { 2f64.powi(500) } else { 2f64.powi(-500) },
        4 => match (r.next() * 8.0) as usize {
            0 => f64::NAN,
            1 => f64::INFINITY,
            2 => f64::NEG_INFINITY,
            _ => x,
        },
        _ => x,
    }
}

/// a field of entries of the kind `edge` (values in double-double: hi and a lo below it)
fn dv_field<const B: usize>(r: &mut Rng, edge: usize) -> Fl<DV, B> {
    let m = 8 * B;
    let hi: Vec<f64> = (0..m).map(|_| entry(r, edge)).collect();
    let lo: Vec<f64> = hi.iter().map(|h| if h.is_finite() { h * 2f64.powi(-60) * (r.next() - 0.5) } else { 0.0 }).collect();
    Fl::load(&hi, &lo)
}

/// a lane field: values and every f64 tangent drawn by `edge` (tangents zero for edge 2)
pub(crate) fn lane_field<T: Lane, const B: usize>(r: &mut Rng, edge: usize) -> Fl<T, B> {
    let v = dv_field::<B>(r, edge);
    let mut x = Fl::<T, B>::from_vt(&v, &Fl::zero());
    if T::TAN_F64 && edge != 2 {
        for k in 0..T::NT {
            let t = Fl::<T, B>::from_vt(&v, &dv_field::<B>(r, edge)).tan64(0);
            x.set_tan64(k, &t);
        }
    }
    x
}

/// whether two V8 agree bit for bit, a NaN matching any NaN (the payload of a NaN result depends on the operand order
/// the code generator chose)
fn same(a: V8, b: V8) -> bool {
    a.to_array().iter().zip(b.to_array()).all(|(x, y)| x.to_bits() == y.to_bits() || (x.is_nan() && y.is_nan()))
}

/// whether the form f writes ww, vv, ps, pd, gs, gd, jp and jm by lane vector (`store_term`) in a build with
/// `--cfg hp_lane_series`: every plain form, and the lean tilted one
#[cfg(hp_lane_series)]
pub(crate) fn packs(f: Form, tilt: bool) -> bool {
    !tilt || f == Form::Lean
}

/// Read the scratch by field for comparison with the field-wide recursion.
#[cfg(hp_lane_series)]
pub(crate) fn unpack_scratch<T: Lane, const B: usize>(w: &mut Work<T, B>) {
    for i in [6, 7, 9, 10, 11, 12, 13, 14] {
        let packed = w.aux[i].clone();
        for (k, field) in w.aux[i].iter_mut().enumerate() {
            for b in 0..B {
                let j = b * packed.len() + k;
                field.0[b] = packed[j / B].0[j % B];
            }
        }
    }
}

/// entries (lane vectors' values, hi and lo, and f64 tangents) of two works that differ, and the number compared
fn work_diff<T: Lane, const B: usize>(a: &Work<T, B>, b: &Work<T, B>) -> (usize, usize) {
    let (mut nd, mut nt) = (0, 0);
    // the four fields, then the scratch series; ps, pd, gs and gd (aux 9 to 12) only where the lane-vector form stores
    // them, since its fused and lean forms build some of them term by term in their sums
    let skip = unwritten(asked(), false);
    let unstored = |i: &usize| (4 + 9..=4 + 12).contains(i) && skip[i - 4 - 9];
    let sa_all = a.c.iter().chain(&a.aux).enumerate().filter(|(i, _)| !unstored(i)).map(|(_, s)| s);
    let sb_all = b.c.iter().chain(&b.aux).enumerate().filter(|(i, _)| !unstored(i)).map(|(_, s)| s);
    for (sa, sb) in sa_all.zip(sb_all) {
        for (fa, fb) in sa.iter().zip(sb) {
            for (xa, xb) in fa.0.iter().zip(&fb.0) {
                let (va, vb) = (xa.val(), xb.val());
                let mut d = !same(va.hi, vb.hi) || !same(va.lo, vb.lo);
                if T::TAN_F64 {
                    d |= (0..T::NT).any(|k| !same(xa.tan64(k), xb.tan64(k)));
                }
                nd += d as usize;
                nt += 1;
            }
        }
    }
    (nd, nt)
}

/// the Taylor coefficients of a random state of kind `edge` by both forms at order kt: (differing entries, entries)
fn coeffs_diff<T: Lane, const B: usize>(ctx: &Ctx<B>, seed: u64, kt: usize, edge: usize) -> (usize, usize) {
    let mut r = Rng(seed);
    let x0 = if edge == 3 { 2f64.powi(-600) } else { 0.01 + 0.9 * r.next() };
    // with a tilted chart, x0 at the same fraction of its segment (the middle for the extreme magnitudes)
    let x0 = ctx.tilt.as_ref().map_or(x0, |t| t.xa + (t.xb - t.xa) * if edge == 3 { 0.5 } else { (x0 - 0.01) / 0.9 });
    assert!(ctx.tilt.as_ref().is_none_or(|t| t.covers(x0)), "the tilted check's x0 is in the tilted segment");
    let mut omega = T::from_vt(DV::splat(DD::from_f64(1.0 + r.next())), DV::splat(DD::from_f64(entry(&mut r, edge))));
    if T::TAN_F64 && edge != 2 {
        for k in 1..T::NT {
            omega.set_tan64(k, V8::splat(entry(&mut r, edge)));
        }
    }
    let s: Vec<Fl<T, B>> = (0..4).map(|_| lane_field::<T, B>(&mut r, edge)).collect();
    let mut wf = work::<T, B>(kt);
    let mut wc = work::<T, B>(kt);
    for f in 0..4 {
        wf.c[f][0] = s[f];
        wc.c[f][0] = s[f];
    }
    BY_FIELDS.with(|c| c.set(true));
    taylor_coeffs(ctx, x0, omega, &mut wf);
    BY_FIELDS.with(|c| c.set(false));
    taylor_coeffs(ctx, x0, omega, &mut wc);
    if edge == 0 {
        let want = unwritten(asked(), ctx.tilt.is_some());
        assert_eq!(sd_untouched(ctx, x0, omega, &s, kt), want, "the lane-vector form ran another form of its sums");
    }
    #[cfg(hp_lane_series)]
    if packs(asked(), ctx.tilt.is_some()) {
        unpack_scratch(&mut wc);
    }
    work_diff(&wf, &wc)
}

/// which of ps, pd, gs and gd (aux 9 to 12) the lane-vector form leaves as it found them, NaN in every entry: those it
/// builds in its sums, so each pass can check that the form it asked for ran (`unwritten`). Control: COLS_MUT_FUSE=1
/// in the environment makes `taylor_coeffs` ignore the request, and the check must fail
fn sd_untouched<T: Lane, const B: usize>(ctx: &Ctx<B>, x0: f64, omega: T, s: &[Fl<T, B>], kt: usize) -> [bool; 4] {
    let m = 8 * B;
    let nan = Fl::<T, B>::from_vt(&Fl::<DV, B>::load(&vec![f64::NAN; m], &vec![0.0; m]), &Fl::zero());
    let mut w = work::<T, B>(kt);
    for f in 0..4 {
        w.c[f][0] = s[f];
    }
    for series in &mut w.aux[9..=12] {
        series.iter_mut().for_each(|x| *x = nan);
    }
    taylor_coeffs(ctx, x0, omega, &mut w);
    let nan_all = |series: &Vec<Fl<T, B>>| {
        series.iter().all(|f| f.0.iter().all(|x| x.val().hi.to_array().iter().all(|v| v.is_nan())))
    };
    std::array::from_fn(|i| nan_all(&w.aux[9 + i]))
}

/// every edge kind, orders kt 1, 2, 5, 20, 36 and three seeds each: (differing, compared), and the differing count of
/// the random inputs alone; with `tilt`, on the tilted chart's segment
fn coeffs_all<T: Lane, const B: usize>(mutate: u8, tilt: bool) -> (usize, usize, usize) {
    let (mut ctx, _, _) = synth_b::<B>();
    ctx.mutate = mutate;
    if tilt {
        ctx.tilt = Some(tilted::<B>());
    }
    let (mut nd, mut nt, mut nr) = (0, 0, 0);
    for (e, name) in EDGES.iter().enumerate() {
        let mut ne = 0;
        for kt in [1, 2, 5, 20, 36] {
            for s in 0..3u64 {
                let (d, t) = coeffs_diff::<T, B>(&ctx, 0x9e37_79b9_7f4a_7c15 ^ (s * 977 + kt as u64 * 31 + e as u64), kt, e);
                ne += d;
                nt += t;
            }
        }
        if e == 0 {
            nr = ne;
        }
        if mutate == 0 && ne > 0 {
            println!("  B {B} {}: {name}: {ne} entries differ", std::any::type_name::<T>());
        }
        nd += ne;
    }
    (nd, nt, nr)
}

/// Pass: on every lane type with f64 parts (values alone, 1, 4 and 8 f64 tangents, the double-double base with 4) and
/// B = 1, 2, 3, every Taylor coefficient and stored scratch series of the lane-vector form, in every form of its sums
/// (`Form`), equals the field-wide form's bit for bit, on random states, signed zeros, zero tangents, extreme
/// magnitudes and NaN or infinite entries. Control: with p_1 one ulp off (COLS_MUT_ULP) the coefficients of the random
/// inputs must differ.
#[test]
fn cols_coeffs_bitwise() {
    fn one<T: Lane, const B: usize>() -> (usize, usize) {
        let mut tot = 0;
        for form in FORMS {
            ask(Some(form));
            let (d, t, _) = coeffs_all::<T, B>(0, false);
            let (_, _, dm) = coeffs_all::<T, B>(COLS_MUT_ULP, false);
            ask(None);
            let name = std::any::type_name::<T>();
            println!("  B {B} {name} {form:?}: {d} of {t} entries differ; control: {dm} differ");
            assert_eq!(d, 0, "the lane-vector form differs from the field-wide one");
            assert!(dm > 0, "control: one ulp of p_1 not seen");
            tot += t;
        }
        (0, tot)
    }
    let mut tot = 0;
    tot += one::<F8, 1>().1 + one::<F8, 3>().1;
    tot += one::<Fu, 1>().1 + one::<Fu, 2>().1 + one::<Fu, 3>().1;
    tot += one::<Fun<1>, 2>().1;
    tot += one::<Fun<4>, 1>().1 + one::<Fun<4>, 2>().1 + one::<Fun<4>, 3>().1;
    tot += one::<Fun<8>, 1>().1 + one::<Fun<8>, 3>().1;
    tot += one::<Dtn<4>, 1>().1 + one::<Dtn<4>, 2>().1;
    println!("Taylor coefficients, lane vectors against fields: {tot} entries compared, none differ");
}

/// the f64 Jacobian of the synthetic context at M = 8 B by lanes T: field-wide serial, lane-vector serial (in the form
/// this thread asked for) and lane-vector parallel (the default form); (differing entries of the first two, of the
/// last two, entries); with `tilt`, its segment [0.01, 0.02] tilted
fn jac_diff<T: Lane, const B: usize>(mutate: u8, tilt: bool) -> (usize, usize, usize) {
    let (mut ctx, zh, zl) = synth_b::<B>();
    ctx.mutate = mutate;
    if tilt {
        ctx.tilt = Some(tilted::<B>());
    }
    let sh = ctx.shooting();
    let z = [&zh[..], &zl[..]];
    BY_FIELDS.with(|c| c.set(true));
    let (jf, ld) = sh.jacobian_f64::<T>(&z, false).unwrap();
    BY_FIELDS.with(|c| c.set(false));
    let (jc, _) = sh.jacobian_f64::<T>(&z, false).unwrap();
    let (jp, _) = sh.jacobian_f64::<T>(&z, true).unwrap();
    let l = ctx.len();
    let (mut d1, mut d2) = (0, 0);
    for j in 0..l {
        for i in 0..l {
            let q = j * ld + i;
            d1 += (jf[q].to_bits() != jc[q].to_bits()) as usize;
            d2 += (jc[q].to_bits() != jp[q].to_bits()) as usize;
        }
    }
    (d1, d2, l * l)
}

/// Pass: the f64 Jacobians of the synthetic context (M = 8, 16, 24) with 1, 4 and 8 f64 tangents and with the
/// double-double base agree bit for bit between the field-wide and the lane-vector forms, the latter in every form of
/// its sums serially (`Form`) and in the default form in parallel (worker threads do not see the request).
/// Control: with p_1 one ulp off (COLS_MUT_ULP) the lane-vector Jacobian must differ from the field-wide one.
#[test]
fn cols_jacobian_bitwise() {
    fn one<T: Lane, const B: usize>() {
        for form in FORMS {
            ask(Some(form));
            let (d1, d2, n) = jac_diff::<T, B>(0, false);
            let (m1, _, _) = jac_diff::<T, B>(COLS_MUT_ULP, false);
            ask(None);
            println!(
                "  M {} {} {form:?}: {d1} of {n} entries differ (parallel: {d2}); control: {m1} differ",
                8 * B,
                std::any::type_name::<T>()
            );
            assert_eq!((d1, d2), (0, 0), "the lane-vector Jacobian differs from the field-wide one");
            assert!(m1 > 0, "control: one ulp of p_1 not seen in the Jacobian");
        }
    }
    one::<Fu, 1>();
    one::<Fun<4>, 1>();
    one::<Fun<8>, 1>();
    one::<Dtn<4>, 1>();
    one::<Fu, 2>();
    one::<Fun<4>, 2>();
    one::<Fun<8>, 2>();
    one::<Dtn<4>, 2>();
    one::<Fun<4>, 3>();
}

/// Pass: on the tilted chart's segment, on every lane type with f64 parts (values alone, 1, 4 and 8 f64 tangents, the
/// double-double base with 4) and B = 1, 2, 3, every Taylor coefficient and scratch series of the lane-vector forms
/// (`taylor_coeffs_tilted_cols`, `taylor_coeffs_tilted_lean`) equals the field-wide form's (`taylor_coeffs_tilted`)
/// bit for bit, on the inputs of `cols_coeffs_bitwise`. Control: with p_1 one ulp off (COLS_MUT_ULP) the
/// coefficients of the random inputs must differ.
#[test]
fn cols_tilted_coeffs_bitwise() {
    fn one<T: Lane, const B: usize>() -> usize {
        let mut tot = 0;
        // every scratch series compared but ps and pd of the lean form: the stored tilted form stores all four
        for form in [Form::Stored, Form::Lean] {
            ask(Some(form));
            let (d, t, _) = coeffs_all::<T, B>(0, true);
            let (_, _, dm) = coeffs_all::<T, B>(COLS_MUT_ULP, true);
            ask(None);
            let name = std::any::type_name::<T>();
            println!("  B {B} {name} tilted {form:?}: {d} of {t} entries differ; control: {dm} differ");
            assert_eq!(d, 0, "the tilted lane-vector form differs from the field-wide one");
            assert!(dm > 0, "control: one ulp of p_1 not seen on the tilted segment");
            tot += t;
        }
        tot
    }
    let mut tot = one::<F8, 1>() + one::<F8, 3>();
    tot += one::<Fu, 1>() + one::<Fu, 2>() + one::<Fu, 3>();
    tot += one::<Fun<1>, 2>();
    tot += one::<Fun<4>, 1>() + one::<Fun<4>, 2>() + one::<Fun<4>, 3>();
    tot += one::<Fun<8>, 1>() + one::<Fun<8>, 3>();
    tot += one::<Dtn<4>, 1>() + one::<Dtn<4>, 2>();
    println!("Tilted Taylor coefficients, lane vectors against fields: {tot} entries compared, none differ");
}

/// Pass: the f64 Jacobians of the synthetic context (M = 8, 16, 24) with its segment [0.01, 0.02] tilted, with 1, 4
/// and 8 f64 tangents and with the double-double base, agree bit for bit between the field-wide and the lane-vector
/// forms, stored and lean serially, and in the default form in parallel (worker threads do not see the request).
/// Control: with p_1 one ulp off on the tilted segment only (COLS_MUT_ULP_TILT) the lane-vector Jacobian must differ,
/// so the tilted steps ran a lane-vector form; COLS_MUT_FIELD_TILT=1, which sends them field-wide, must fail it.
#[test]
fn cols_tilted_jacobian_bitwise() {
    fn one<T: Lane, const B: usize>() {
        for form in [Form::Stored, Form::Lean] {
            ask(Some(form));
            if std::env::var_os("COLS_MUT_FIELD_TILT").is_some() {
                COLS_FORM.with(|c| c.set(Some(COLS_FIELD_TILT)));
            }
            let (d1, d2, n) = jac_diff::<T, B>(0, true);
            let (m1, _, _) = jac_diff::<T, B>(COLS_MUT_ULP_TILT, true);
            ask(None);
            let name = std::any::type_name::<T>();
            println!(
                "  M {} {name} tilted {form:?}: {d1} of {n} entries differ (parallel: {d2}); control: {m1} differ",
                8 * B
            );
            assert_eq!((d1, d2), (0, 0), "the tilted lane-vector Jacobian differs from the field-wide one");
            assert!(m1 > 0, "control: one ulp of p_1 on the tilted segment not seen in the Jacobian");
        }
    }
    one::<Fu, 1>();
    one::<Fun<4>, 1>();
    one::<Fun<8>, 1>();
    one::<Dtn<4>, 1>();
    one::<Fu, 2>();
    one::<Fun<4>, 2>();
    one::<Fun<4>, 3>();
}
