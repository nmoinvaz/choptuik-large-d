//! The smallest singular value of the exact Jacobian at a state, by inverse iteration with its double-double LU:
//! cargo run --profile quick --example sigma_min -- STATE [--kt=] [--kc=] [--ks=] [--iters=8]
//! Prints the LU's smallest and largest pivot and sigma_min estimated by power iteration on (J J^T)^-1 (the estimate falls to sigma_min
//! from above); the Jacobian is the one the solves use (rows as scaled
//! there), so only its change from state to state means anything.
#[path = "../src/eqs.rs"]
#[allow(dead_code)]
mod eqs;
use eqs::Rt;
use multishoot::multidouble::linalg::DDLu;
use multishoot::periodic::{sin_cos_grid, Parity};
use multishoot::{Double, ExtraRow, Plan, Problem, Shooting, DD};
use std::collections::HashMap;

fn run<const B: usize>(d: DD, nodes: Vec<f64>, z: Vec<Vec<f64>>, kw: &HashMap<String, String>, wvar: bool) {
    let g = |k: &str, v: f64| kw.get(k).map_or(v, |s| s.parse::<f64>().unwrap());
    let (kt, kc, ks) = (g("kt", 40.0) as usize, g("kc", 80.0) as usize, g("ks", 80.0) as usize);
    let m = 8 * B;
    let mut sh = Shooting::new(Rt::<B>::new(d, kc, ks, nodes[0], *nodes.last().unwrap()), nodes, kt);
    let terms = (0..m).map(|j| (2 * m + j, sin_cos_grid(Parity::Odd, m, j, 1).1)).collect();
    sh.extra.push(ExtraRow { terms, rhs: DD::ZERO });
    sh.eq.wvar = wvar;
    sh.try_plan_segments(&z[0], &z[1], &Plan { kt, tol: g("plan_tol", 1e-30), hmax: 0.5 }).unwrap();
    let zr: Vec<&[f64]> = z.iter().map(|v| &v[..]).collect();
    let (c, ld) = Problem::<Double>::jacobian(&sh, &zr, true).unwrap();
    let mut it = c.into_iter();
    let (hi, lo) = (it.next().unwrap(), it.next().unwrap());
    let lu = DDLu::factor(sh.len(), ld, hi, lo, true).unwrap();
    println!("eps {} M {}: {} unknowns, pivots {:?}", d.hi, 8 * B, sh.len(), lu.pivot_range());
    let n = sh.len();
    let mut x: Vec<DD> = (0..n).map(|i| DD::from_f64(1.0 + 0.1 * ((i * 7919) % 13) as f64)).collect();
    let norm = |v: &[DD]| v.iter().map(|a| a.hi * a.hi).sum::<f64>().sqrt();
    let s = norm(&x);
    x.iter_mut().for_each(|a| *a = *a / DD::from_f64(s));
    let mut line = String::new();
    // power iteration on (J J^T)^-1 = J^-T J^-1, whose largest eigenvalue is 1 / sigma_min^2: x -> J^-T J^-1 x, normalised
    for _ in 0..(g("iters", 8.0) as usize) {
        lu.solve(&mut x);
        lu.solve_t(&mut x);
        let s = norm(&x);
        line += &format!(" {:.4e}", 1.0 / s.sqrt());
        x.iter_mut().for_each(|a| *a = *a / DD::from_f64(s));
    }
    println!("  sigma_min by inverse iteration on J J^T, after each step:{line}");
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
    match m {
        96 => run::<12>(d, nodes, z, &kw, wvar),
        128 => run::<16>(d, nodes, z, &kw, wvar),
        _ => panic!("M = {m}: 96 or 128"),
    }
}
