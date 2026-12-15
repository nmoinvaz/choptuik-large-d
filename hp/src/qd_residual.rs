//! The model's generic code with quad-double lanes (notes/QUAD_DOUBLE.md, stage 2) and the residual's operation mix
//! and cost (stage 1, item 5).
//!
//! ```text
//! cargo test --release --lib qv_lane                                   QV through every block of a small synthetic
//!     context agrees with DV to double-double accuracy (control: Delta moved by 1e-20 must fail)
//! FILE=ctx.bin cargo test --release --lib bench_qd_residual -- --ignored --nocapture
//!     (ctx.bin from hp/dump_ctx.py) the residual's operations by type (a counting lane), and the time of the
//!     residual's parts in double-double and with QV lanes, one thread
//! ```
use crate::dd::DD;
use crate::dv::{DotAcc, DV};
use crate::field::{DMat, FieldSolve, Fl, State};
use multidouble::dual::{take_counts, Counted, COUNTED_OPS};
use crate::model::{centre_state, horizon_lus, residual, taylor_path, work, Ctx, HPrep};
use multishoot::Rate;
use crate::qd::QD;
use crate::qv::{QDotAcc, QV};
use crate::v8::V8;
use std::f64::consts::PI;
use std::time::Instant;

// -------------------------------------------------------------------------------------------------------------
// the counting double-double lane: multidouble's dual::Counted<DV> (every lane operation counted by kind)
// -------------------------------------------------------------------------------------------------------------

const NC: usize = COUNTED_OPS.len();
const CNAMES: [&str; NC] = COUNTED_OPS;
type CDV = Counted<DV>;

// -------------------------------------------------------------------------------------------------------------
// a small synthetic context (M = 8)
// -------------------------------------------------------------------------------------------------------------

/// The odd-sector d/dtheta of hp/python/hpkernel/driver.py dmat_odd in f64 (lo parts zero), M = 8; nodes
/// 0.005..0.1, four Taylor steps per segment; the state: centre data p1 = 0.3 sin(theta), c0 = 0.6 + 0.05 cos(2
/// theta), the nodes integrated outward from the centre in double-double, the horizon data from the last node.
pub(crate) fn synth() -> (Ctx<1>, Vec<f64>, Vec<f64>) {
    synth_b::<1>()
}

/// `synth` at M = 8 B: the same construction on 8 B points
pub(crate) fn synth_b<const B: usize>() -> (Ctx<B>, Vec<f64>, Vec<f64>) {
    synth_trig::<B>(f64::sin, f64::cos, f64::tan)
}

/// `synth` with sin, cos and tan taken from det_sin and det_cos instead of the platform's libm, so that its inputs
/// have the same bits on every IEEE-754 platform (#1034: win2's and the Mac's libm give different inputs)
pub(crate) fn synth_det() -> (Ctx<1>, Vec<f64>, Vec<f64>) {
    synth_trig::<1>(det_sin, det_cos, |d| det_sin(d) / det_cos(d))
}

/// x reduced to [-pi, pi] by x - 2 pi round(x / 2 pi), in f64
fn det_reduce(x: f64) -> f64 {
    x - 2.0 * PI * (x / (2.0 * PI)).round()
}

/// sin by its Taylor series to x^31 after det_reduce, Horner in f64: only +, -, * and /, so the same bits on every
/// IEEE-754 platform; accurate to about 1e-15 on [-pi, pi], which these inputs need (they are synthetic)
pub(crate) fn det_sin(x: f64) -> f64 {
    let y = det_reduce(x);
    let y2 = y * y;
    let mut s = 0.0;
    for k in (0..16).rev() {
        let n = (2 * k + 2) as f64 * (2 * k + 3) as f64;
        s = 1.0 - y2 / n * s;
    }
    y * s
}

/// cos by its Taylor series to x^30 after det_reduce, as det_sin
pub(crate) fn det_cos(x: f64) -> f64 {
    let y = det_reduce(x);
    let y2 = y * y;
    let mut s = 0.0;
    for k in (0..16).rev() {
        let n = (2 * k + 1) as f64 * (2 * k + 2) as f64;
        s = 1.0 - y2 / n * s;
    }
    s
}

/// the construction of `synth_b`, with its sin, cos and tan passed in
fn synth_trig<const B: usize>(sin: fn(f64) -> f64, cos: fn(f64) -> f64, tan: fn(f64) -> f64) -> (Ctx<B>, Vec<f64>, Vec<f64>) {
    let m = 8 * B;
    let nn = 2 * m;
    let mut dh = vec![0.0; m * m];
    for i in 0..m {
        for j in 0..m {
            let mut v = 0.0;
            for (jj, sgn) in [(j, 1.0), (j + m, -1.0)] {
                if jj != i {
                    let k = i as i64 - jj as i64;
                    let d = k as f64 * PI / nn as f64;
                    v += sgn * 0.5 * if k.rem_euclid(2) == 0 { 1.0 } else { -1.0 } / tan(d);
                }
            }
            dh[i * m + j] = v;
        }
    }
    let d = DMat::<B>::from_rows(&dh, &vec![0.0; m * m]);
    let th: Vec<f64> = (0..m).map(|j| PI * j as f64 / m as f64).collect();
    let phase = Fl::<DV, B>::load(&th.iter().map(|t| sin(*t)).collect::<Vec<_>>(), &vec![0.0; m]);
    let nodes = vec![0.005, 0.01, 0.02, 0.05, 0.1];
    let segs: Vec<Vec<f64>> = nodes.windows(2).map(|w| (0..=4).map(|k| w[0] + (w[1] - w[0]) * k as f64 / 4.0).collect()).collect();
    let k = nodes.len();
    let ctx = Ctx::<B> { n: DD::from_f64(1.7), d, odd_d: None, phase, nodes, segs, kt: 20, kc: 30, ks: 30, freeze: None, match_node: k - 1, lam: DD::ZERO, mutate: 0, f64_dd: 0, horizon_alpha: 0, series_split: 0, exact_recip: 0, recip_planted: 0, de: None, dc: None, dec: None, hmob: 0.0, hrelax: 0, cif: 0, tilt: None, two_pi: 0, freeze_m: 0 };
    let l = ctx.len();
    let (mut zh, mut zl) = (vec![0.0; l], vec![0.0; l]);
    let p1: Vec<f64> = th.iter().map(|t| 0.3 * sin(2.0 * t)).collect();
    let c0: Vec<f64> = th.iter().map(|t| 0.6 + 0.05 * cos(4.0 * t)).collect();
    zh[..m].copy_from_slice(&p1);
    zh[m..2 * m].copy_from_slice(&c0);
    let delta = DD::new(3.4645583951137432, 1.7408255559455386e-17);
    zh[l - 1] = delta.hi;
    zl[l - 1] = delta.lo;
    let omega = DV::splat(DD::TWO_PI / delta);
    let put = |zh: &mut Vec<f64>, zl: &mut Vec<f64>, off: usize, f: &Fl<DV, B>| f.store(&mut zh[off..off + m], &mut zl[off..off + m]);
    let mut s: State<DV, B> = centre_state(&ctx, &ctx.fld(&zh, &zl, 0), &ctx.fld(&zh, &zl, m), omega, &Rate::ZERO);
    let mut w = work::<DV, B>(ctx.kt);
    for b in 0..k {
        if b > 0 {
            s = taylor_path(&ctx, &s, &ctx.segs[b - 1], omega, &mut w);
        }
        for q in 0..4 {
            put(&mut zh, &mut zl, ctx.off_node(b) + q * m, &s[q]);
        }
    }
    put(&mut zh, &mut zl, ctx.off_mh(), &s[1].mulf(0.1));
    put(&mut zh, &mut zl, ctx.off_ah(), &s[2]);
    (ctx, zh, zl)
}

/// max over blocks, fields and points of |QV block state - DV block state| / max(1, |DV|), the QV lanes run with
/// Delta (1 + rel)
fn qv_vs_dv<const B: usize>(ctx: &Ctx<B>, zh: &[f64], zl: &[f64], rel: f64) -> f64 {
    let l = zh.len();
    let delta = DD { hi: zh[l - 1], lo: zl[l - 1] };
    let prep = HPrep::of(horizon_lus(ctx, &ctx.fld(zh, zl, ctx.off_ah()), delta, false, multishoot::Rate::ZERO).unwrap());
    let sh = ctx.shooting();
    let mut worst = 0.0f64;
    for b in 0..ctx.k() + 1 {
        let inp: Vec<Fl<DV, B>> = ctx.block_inputs(b).iter().map(|&o| ctx.fld(zh, zl, o)).collect();
        let sd = sh.block_state::<DV>(b, &inp, &[DV::splat(delta)], &prep);
        let inq: Vec<Fl<QV, B>> = inp.iter().map(Fl::cst).collect();
        let dq = QV::splat(QD::from_dd(delta) + QD::from_f64(delta.hi * rel));
        let sq = sh.block_state::<QV>(b, &inq, &[dq], &prep);
        for q in 0..4 {
            for j in 0..Ctx::<B>::M {
                let (a, c) = (sd[q].get(j), sq[q].0[j / 8].lane(j % 8));
                let diff = (c - QD::from_dd(a)).to_f64().abs();
                assert!(diff.is_finite(), "block {b} field {q} point {j}: {a:?} vs {c:?}");
                worst = worst.max(diff / (a.hi.abs().max(1.0)));
            }
        }
    }
    worst
}

/// QV runs every block of the generic model (centre series, Taylor stepping, horizon series with the double-double
/// solves) and agrees with DV to double-double accuracy; moving Delta by 1e-20 in the QV run must break the check.
#[test]
fn qv_lane_blocks_agree() {
    let (ctx, zh, zl) = synth();
    let d = qv_vs_dv(&ctx, &zh, &zl, 0.0);
    let dc = qv_vs_dv(&ctx, &zh, &zl, 1e-20);
    println!("QV vs DV, all blocks of the synthetic context: max relative difference {d:.2e}; with Delta x (1 + 1e-20): {dc:.2e}");
    assert!(d < 1e-26, "QV and DV differ by {d:e}");
    assert!(dc > 1e-26, "control: Delta moved by 1e-20 not seen ({dc:e})");
}

// -------------------------------------------------------------------------------------------------------------
// the residual: operations, times, and the quad-double estimate
// -------------------------------------------------------------------------------------------------------------

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v[v.len() / 2]
}

fn secs(reps: usize, mut f: impl FnMut()) -> f64 {
    median(
        (0..reps)
            .map(|_| {
                let t = Instant::now();
                f();
                t.elapsed().as_secs_f64()
            })
            .collect(),
    )
}

/// ns per 8-lane operation of each counted type for DV and for QV (throughput, 16 independent vectors)
fn op_costs() -> ([f64; NC], [f64; NC]) {
    use std::hint::black_box;
    const NV: usize = 16;
    let reps = 20000;
    let per = (reps * NV) as f64;
    let mk = |k: usize| QV::splat(QD::new([1.0 + 0.01 * k as f64, 3e-18 * k as f64, -1e-34, 2e-51]));
    let qa: Vec<QV> = (0..NV).map(mk).collect();
    let qb: Vec<QV> = (0..NV).map(|k| mk(k + 3)).collect();
    let da: Vec<DV> = qa.iter().map(|q| q.to_dv()).collect();
    let db: Vec<DV> = qb.iter().map(|q| q.to_dv()).collect();
    macro_rules! t {
        ($x:expr, $f:expr) => {{
            let mut x = $x.clone();
            let t0 = Instant::now();
            for _ in 0..reps {
                for i in 0..NV {
                    x[i] = ($f)(x[i], i);
                }
                black_box(&mut x);
            }
            t0.elapsed().as_secs_f64() * 1e9 / per
        }};
    }
    macro_rules! tacc {
        ($a:expr, $b:expr, $z:expr, $f:expr) => {{
            let t0 = Instant::now();
            let mut s = 0.0;
            for _ in 0..reps {
                for i in 0..NV {
                    let mut acc = $z;
                    for k in 0..16 {
                        acc = ($f)(acc, $a[(i + k) % NV], $b[k]);
                    }
                    s += black_box(&acc).s0();
                }
            }
            black_box(s);
            t0.elapsed().as_secs_f64() * 1e9 / (per * 16.0)
        }};
    }
    let half = 0.5;
    let mut d = [0.0; NC];
    let mut q = [0.0; NC];
    d[0] = t!(da, |x: DV, i: usize| (x + db[i]).mul_f(half)) - t!(da, |x: DV, _i: usize| x.mul_f(half));
    q[0] = t!(qa, |x: QV, i: usize| (x + qb[i]).mul_pwr2(half)) - t!(qa, |x: QV, _i: usize| x.mul_pwr2(half));
    d[1] = t!(da, |x: DV, i: usize| x * db[i]);
    q[1] = t!(qa, |x: QV, i: usize| x * qb[i]);
    d[2] = t!(da, |x: DV, i: usize| x / db[i]);
    q[2] = t!(qa, |x: QV, i: usize| x / qb[i]);
    d[3] = t!(da, |x: DV, _i: usize| -x);
    q[3] = t!(qa, |x: QV, _i: usize| -x);
    d[4] = d[1];
    q[4] = q[1];
    d[5] = t!(da, |x: DV, _i: usize| x.mul_f(1.0000001));
    q[5] = t!(qa, |x: QV, _i: usize| x.mul_f(1.0000001));
    d[6] = d[0];
    q[6] = q[0];
    d[7] = tacc!(da, db, DotAcc::zero(), |a: DotAcc, x: DV, y: DV| a.add_prod(x, y));
    q[7] = tacc!(qa, qb, QDotAcc::zero(), |a: QDotAcc, x: QV, y: QV| a.add_prod(x, y));
    d[8] = d[7];
    q[8] = q[7];
    d[9] = tacc!(da, db, DotAcc::zero(), |a: DotAcc, x: DV, _y: DV| a.add(x));
    q[9] = tacc!(qa, qb, QDotAcc::zero(), |a: QDotAcc, x: QV, _y: QV| a.add(x));
    d[10] = t!(da, |x: DV, i: usize| { let a = DotAcc { s: x.hi, e: db[i].lo }; a.finish() });
    q[10] = t!(qa, |x: QV, i: usize| { let a = QDotAcc { s: [x.c[0], qb[i].c[1], x.c[2], qb[i].c[3], x.c[3]] }; a.finish() });
    (d.map(|v| v.max(0.0)), q.map(|v| v.max(0.0)))
}

trait S0 {
    fn s0(&self) -> f64;
}
impl S0 for DotAcc {
    fn s0(&self) -> f64 {
        self.s.to_array()[0]
    }
}
impl S0 for QDotAcc {
    fn s0(&self) -> f64 {
        self.s[0].to_array()[0]
    }
}

fn run_residual<const B: usize>(v: &[f64]) {
    let (ctx, zh, zl) = crate::model::ctxfile::load::<B>(v);
    let m = Ctx::<B>::M;
    let l = ctx.len();
    let delta = DD { hi: zh[l - 1], lo: zl[l - 1] };
    let nb = ctx.k() + 1;
    let ah = ctx.fld(&zh, &zl, ctx.off_ah());
    println!("M = {m}, L = {l}, kt {}, kc {}, ks {}, {} nodes, {} Taylor steps; isa {}; one thread", ctx.kt, ctx.kc, ctx.ks, ctx.k(), ctx.segs.iter().map(|s| s.len() - 1).sum::<usize>(), V8::ISA);
    let t_res = secs(3, || {
        std::hint::black_box(residual(&ctx, &zh, &zl, false).unwrap());
    });
    let mut lus = Vec::new();
    let t_lus = secs(3, || lus = horizon_lus(&ctx, &ah, delta, false, multishoot::Rate::ZERO).unwrap());
    let sh = ctx.shooting();
    // one horizon solve (double-double, scalar), as in psolve
    let f = ctx.fld(&zh, &zl, ctx.off_ah());
    let t_solve = secs(5, || {
        for lu in &lus {
            std::hint::black_box(lu.lu().solve_lanes(&f));
        }
    }) / lus.len() as f64;
    let inputs = |b: usize| -> Vec<Fl<DV, B>> { ctx.block_inputs(b).iter().map(|&o| ctx.fld(&zh, &zl, o)).collect() };
    let (cd, cq) = op_costs();
    println!("ns per 8-lane operation (dd, qd): {}", (0..NC).filter(|&i| i != 4 && i != 6 && i != 8).map(|i| format!("{} {:.1}/{:.1}", CNAMES[i], cd[i], cq[i])).collect::<Vec<_>>().join(", "));
    println!("{:>6} {:>10} {:>10} {:>10} {:>10} {:>10} {:>7}   operations (8-lane) by type", "block", "dd s", "qd lanes s", "ratio", "model dd", "model qd", "solves");
    let mut tot = [0.0f64; 4];
    let mut counts_tot = [0u64; NC];
    let prep = HPrep::of(lus);
    for b in 0..nb {
        let inp = inputs(b);
        let td = secs(3, || {
            std::hint::black_box(sh.block_state::<DV>(b, &inp, &[DV::splat(delta)], &prep));
        });
        let inq: Vec<Fl<QV, B>> = inp.iter().map(Fl::cst).collect();
        let tq = secs(3, || {
            std::hint::black_box(sh.block_state::<QV>(b, &inq, &[QV::splat(QD::from_dd(delta))], &prep));
        });
        let inc: Vec<Fl<CDV, B>> = inp.iter().map(Fl::cst).collect();
        take_counts();
        std::hint::black_box(sh.block_state::<CDV>(b, &inc, &[Counted(DV::splat(delta))], &prep));
        let c = take_counts();
        let solves = if b == ctx.k() { ctx.ks + 1 } else { 0 };
        // model: counts x per-operation cost, plus the double-double solves (their cost measured above)
        let md: f64 = (0..NC).map(|i| c[i] as f64 * cd[i]).sum::<f64>() * 1e-9 + solves as f64 * t_solve;
        let mq: f64 = (0..NC).map(|i| c[i] as f64 * cq[i]).sum::<f64>() * 1e-9 + solves as f64 * t_solve;
        for i in 0..NC {
            counts_tot[i] += c[i];
        }
        tot[0] += td;
        tot[1] += tq;
        tot[2] += md;
        tot[3] += mq;
        let cs: Vec<String> = (0..NC).filter(|&i| c[i] > 0).map(|i| format!("{} {}", CNAMES[i], c[i])).collect();
        println!("{b:>6} {td:>10.4} {tq:>10.4} {:>10.1} {md:>10.4} {mq:>10.4} {solves:>7}   {}", tq / td, cs.join(", "));
    }
    println!("{:>6} {:>10.4} {:>10.4} {:>10.1} {:>10.4} {:>10.4}", "all", tot[0], tot[1], tot[1] / tot[0], tot[2], tot[3]);
    let cs: Vec<String> = (0..NC).filter(|&i| counts_tot[i] > 0).map(|i| format!("{} {}", CNAMES[i], counts_tot[i])).collect();
    println!("operations in all blocks: {}", cs.join(", "));
    println!(
        "residual (double-double, one thread) {t_res:.4} s = horizon LUs {t_lus:.4} s ({} of {m} x {m}) + blocks {:.4} s (of which {} horizon solves {:.4} s) + assembly",
        ctx.ks + 1,
        tot[0],
        ctx.ks + 1,
        (ctx.ks + 1) as f64 * t_solve
    );
}

/// FILE=ctx.bin (hp/dump_ctx.py) cargo test --release --lib bench_qd_residual -- --ignored --nocapture
#[test]
#[ignore]
fn bench_qd_residual() {
    let v = crate::model::ctxfile::read(&std::env::var("FILE").expect("FILE"));
    match crate::model::ctxfile::m_of(&v) / 8 {
        6 => run_residual::<6>(&v),
        10 => run_residual::<10>(&v),
        b => panic!("M = {} not built into the bench (M = 48, 80)", 8 * b),
    }
}
