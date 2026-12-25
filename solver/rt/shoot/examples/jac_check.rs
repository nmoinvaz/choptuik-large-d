//! The Jacobians against differences of the residual: cargo run --profile quick --example jac_check -- STATE
//! [--cols=40] [--h=1e-12] [--fd_mutate=wsrc|eps|coef] [--mutate=wsrc|eps|coef] [--exact=1] [--kt=] [--kc=] [--ks=]
//! Central differences of the double-double residual in some columns (the d_i(t, 0), the W slots, the light cone's
//! data and mu among them) against the exact Jacobian (double-double, forward mode through the same series) and
//! against the f64 Jacobian the solves use (an approximation by design: lower orders, f64 lanes). `--fd_mutate` is the control (exit 1). Exit 1 when an entry of the exact Jacobian is off by more than 1e-6 of
//! its column's largest.
#[path = "../src/eqs.rs"]
#[allow(dead_code)]
mod eqs;
use eqs::Rt;
use multishoot::lane::Fun;
use multishoot::periodic::{sin_cos_grid, Parity};
use multishoot::{BlockLanes, Double, ExtraRow, Plan, Problem, Shooting, DD};
use std::collections::HashMap;

fn check<const B: usize>(d: DD, nodes: Vec<f64>, z: Vec<Vec<f64>>, kw: &HashMap<String, String>, wvar: bool) -> bool {
    let g = |k: &str, v: f64| kw.get(k).map_or(v, |s| s.parse::<f64>().unwrap());
    let (kt, kc, ks) = (g("kt", 40.0) as usize, g("kc", 80.0) as usize, g("ks", 80.0) as usize);
    let m = 8 * B;
    let mut sh = Shooting::new(Rt::<B>::new(d, kc, ks, nodes[0], *nodes.last().unwrap()), nodes.clone(), kt);
    let terms = (0..m).map(|j| (2 * m + j, sin_cos_grid(Parity::Odd, m, j, 1).1)).collect();
    sh.extra.push(ExtraRow { terms, rhs: DD::ZERO });
    sh.eq.wvar = wvar;
    sh.eq.mutate = match kw.get("mutate").map(|s| s.as_str()) {
        Some("wsrc") => eqs::MUT_WSRC,
        Some("eps") => eqs::MUT_EPS,
        Some("coef") => eqs::MUT_COEF,
        _ => eqs::MUT_NONE,
    };
    sh.try_plan_segments(&z[0], &z[1], &Plan { kt, tol: g("plan_tol", 1e-30), hmax: 0.5 }).unwrap();
    // the control: the differences are taken of the residual with an error the Jacobians do not have
    let mut shf = Shooting::new(Rt::<B>::new(d, kc, ks, nodes[0], *nodes.last().unwrap()), nodes.clone(), kt);
    shf.extra = sh.extra.clone();
    shf.segs = sh.segs.clone();
    shf.eq.wvar = wvar;
    shf.eq.mutate = match kw.get("fd_mutate").map(|s| s.as_str()) {
        Some("wsrc") => eqs::MUT_WSRC,
        Some("eps") => eqs::MUT_EPS,
        Some("coef") => eqs::MUT_COEF,
        _ => sh.eq.mutate,
    };
    let n = sh.len();
    assert_eq!(n, z[0].len());
    let h = g("h", 1e-12);
    let zr: Vec<&[f64]> = z.iter().map(|v| &v[..]).collect();
    // the columns: a stride through all, and the first of each field's block at the first, the middle and the last node
    let mut cols: Vec<usize> = (0..n).step_by((n / g("cols", 40.0) as usize).max(1)).collect();
    let k = nodes.len();
    for f in [0, 1, 2, 3] {
        cols.push(3 * m + f * m + 5);
    }
    for i in [0, k / 2, k - 1] {
        for f in 0..7 {
            cols.push(3 * m + 7 * m * i + f * m + 3);
        }
    }
    cols.extend([0, m + 2, 2 * m + 1, 3 * m + 7 * m * k, 3 * m + 7 * m * k + m + 1, 3 * m + 7 * m * k + 3 * m + 4, n - 1]);
    cols.sort();
    cols.dedup();
    let fd = |j: usize| -> Vec<f64> {
        // the unknown moved in double-double, so that a step of 1e-9 is exact; the step taken is the difference
        let x = DD::new(z[0][j], z[1][j]);
        let at = |s: f64| {
            let mut zz = z.clone();
            let y = x + DD::from_f64(s);
            (zz[0][j], zz[1][j]) = (y.hi, y.lo);
            let r: Vec<&[f64]> = zz.iter().map(|v| &v[..]).collect();
            (Problem::<Double>::residual(&shf, &r, true).unwrap(), y)
        };
        let ((a, ya), (b, yb)) = (at(h), at(-h));
        a.iter().zip(&b).map(|(p, q)| ((*p - *q) / (ya - yb)).hi).collect()
    };
    let exact = (g("exact", 1.0) > 0.0).then(|| Problem::<Double>::jacobian(&sh, &zr, true).unwrap());
    let k_end = sh.k();
    let lanes = |b: usize| if b == 0 || b == k_end { BlockLanes::Dtn4 } else { BlockLanes::Lanes };
    let f64j = sh.jacobian_f64_by::<Fun<8>>(&zr, true, &lanes).unwrap();
    let mut worst = (0f64, 0f64);
    let mut ok = true;
    for &j in &cols {
        let f = fd(j);
        let big = f.iter().fold(0f64, |a, b| a.max(b.abs()));
        let rel = |c: &[f64], ld: usize| (0..f.len()).map(|i| (c[j * ld + i] - f[i]).abs()).fold(0f64, f64::max) / big.max(1e-300);
        let ee = exact.as_ref().map_or(f64::NAN, |(c, ld)| rel(&c[0], *ld));
        let ef = rel(&f64j.0, f64j.1);
        worst = (worst.0.max(if ee.is_nan() { 0.0 } else { ee }), worst.1.max(ef));
        ok &= !(ee > 1e-6);
        if kw.contains_key("v") {
            println!("  column {j:6}: |FD| {big:.2e}, exact Jacobian off by {ee:.1e}, f64 Jacobian off by {ef:.1e}");
        }
    }
    println!(
        "{} columns, D or eps {}: largest relative difference with differences of F (h {h:.0e}): exact Jacobian {:.1e}, f64 Jacobian {:.1e}; {}",
        cols.len(),
        d.hi,
        worst.0,
        worst.1,
        if ok { "ok" } else { "FAIL" }
    );
    ok
}

fn main() {
    let (mut pos, mut kw) = (Vec::new(), HashMap::new());
    for a in std::env::args().skip(1) {
        match a.strip_prefix("--") {
            Some(k) => {
                let (k, v) = k.split_once('=').unwrap_or((k, ""));
                kw.insert(k.to_string(), v.to_string());
            }
            None => pos.push(a),
        }
    }
    let t = std::fs::read_to_string(&pos[0]).unwrap();
    let mut it = t.lines();
    assert_eq!(it.next(), Some("rtshoot 1"));
    let (mut d, mut m, mut nodes, mut z, mut wvar) = (DD::ZERO, 0, vec![], vec![], false);
    for line in it.by_ref() {
        let w: Vec<&str> = line.split_whitespace().collect();
        let num = |i: usize| w[i].parse::<f64>().unwrap();
        match w[0] {
            "D" | "eps" => d = DD { hi: num(1), lo: num(2) },
            "vars" => wvar = w[1] == "W",
            "M" => m = num(1) as usize,
            "nodes" => nodes = (1..w.len()).map(num).collect(),
            "parts" => z = vec![vec![]; num(1) as usize],
            _ => break,
        }
    }
    for line in it {
        for (p, h) in line.split_whitespace().enumerate() {
            z[p].push(f64::from_bits(u64::from_str_radix(h, 16).unwrap()));
        }
    }
    let n = z[0].len();
    z.resize(2, vec![0.0; n]);
    let ok = match m {
        32 => check::<4>(d, nodes, z, &kw, wvar),
        48 => check::<6>(d, nodes, z, &kw, wvar),
        64 => check::<8>(d, nodes, z, &kw, wvar),
        96 => check::<12>(d, nodes, z, &kw, wvar),
        _ => panic!("M = {m}: 32, 48, 64 or 96"),
    };
    std::process::exit(if ok { 0 } else { 1 });
}
