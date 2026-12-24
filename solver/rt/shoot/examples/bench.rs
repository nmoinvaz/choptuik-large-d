//! Times of the RT solver's parts at a state: cargo run --profile quick --example bench -- STATE [--kt=] [--kc=] [--ks=]
//! [--plan_tol=] [--full=1] (the double-double Jacobian and its LU as well). Threads by RAYON_NUM_THREADS.
#[path = "../src/eqs.rs"]
#[allow(dead_code)]
mod eqs;
use eqs::Rt;
use multishoot::lane::{Dtn, Du, Fu, Fun, Lane};
use multishoot::multidouble::linalg::DDLu;
use multishoot::periodic::{sin_cos_grid, Parity};
use multishoot::{Double, Equations, ExtraRow, Plan, Problem, Shooting, DD};
use std::collections::HashMap;
use std::time::Instant;

fn time<R>(n: usize, mut f: impl FnMut() -> R) -> (f64, R) {
    let mut best = f64::INFINITY;
    let mut out = None;
    for _ in 0..n {
        let t = Instant::now();
        let r = f();
        best = best.min(t.elapsed().as_secs_f64());
        out = Some(r);
    }
    (best, out.unwrap())
}

fn f64_jac<T: Lane, const B: usize>(name: &str, sh: &Shooting<Rt<B>, B>, z: &[&[f64]], reference: &Option<Vec<f64>>) {
    let (t, r) = time(1, || sh.jacobian_f64::<T>(z, true).unwrap());
    let err = reference.as_ref().map_or(String::new(), |c| {
        let n = c.len();
        let (mut e, mut big) = (0f64, 0f64);
        for i in 0..n {
            e = e.max((c[i] - r.0[i]).abs());
            big = big.max(c[i].abs());
        }
        format!("  max|J~ - J| {:.1e} of {:.1e}", e, big)
    });
    let (t2, _) = time(1, || sh.jacobian_staircase::<T>(z, true).unwrap());
    println!("  f64 Jacobian {name:8} {t:9.3} s; with the staircase LU {t2:9.3} s{err}");
}

fn bench<const B: usize>(d: DD, nodes: Vec<f64>, z: Vec<Vec<f64>>, kw: &HashMap<String, String>) {
    let g = |k: &str, v: f64| kw.get(k).map_or(v, |s| s.parse::<f64>().unwrap());
    let (kt, kc, ks) = (g("kt", 40.0) as usize, g("kc", 80.0) as usize, g("ks", 80.0) as usize);
    let m = 8 * B;
    let mut sh = Shooting::new(Rt::<B>::new(d, kc, ks, nodes[0], *nodes.last().unwrap()), nodes, kt);
    let terms = (0..m).map(|j| (2 * m + j, sin_cos_grid(Parity::Odd, m, j, 1).1)).collect();
    sh.extra.push(ExtraRow { terms, rhs: DD::ZERO });
    let plan = Plan { kt, tol: g("plan_tol", 1e-30), hmax: 0.5 };
    let (tp, _) = time(3, || sh.try_plan_segments(&z[0], &z[1], &plan).unwrap());
    let steps: Vec<usize> = sh.segs.iter().map(|v| v.len() - 1).collect();
    println!("M {m}, {} unknowns, kt {kt}, kc {kc}, ks {ks}, steps {steps:?}, {} threads", sh.len(), rayon::current_num_threads());
    println!("  plan {tp:9.4} s");
    let zr: Vec<&[f64]> = z.iter().map(|v| &v[..]).collect();
    let (t1, f) = time(5, || Problem::<Double>::residual(&sh, &zr, true).unwrap());
    let (t2, _) = time(5, || Problem::<Double>::residual(&sh, &zr, false).unwrap());
    let fm = f.iter().map(|x| x.hi.abs()).fold(0.0, f64::max);
    println!("  residual {t1:9.4} s, serial {t2:9.4} s, max|F| {fm:.2e}");
    let (t3, prep) = time(5, || sh.eq.try_prepare(&z[0], &z[1]).unwrap());
    println!("  prepare {t3:9.4} s");
    let gl = sh.globals::<Double>(&zr);
    let tasks = sh.jac_tasks();
    let mut est = 0.0;
    let mut line = String::new();
    for b in 0..=sh.k() {
        let mine: Vec<_> = tasks.iter().filter(|t| t.0 == b).collect();
        let (t, _) = time(3, || sh.jac_column::<Double>(&zr, &gl, &prep, *mine[5]));
        est += t * mine.len() as f64;
        line += &format!(" {:.2}", 1e3 * t);
    }
    println!("  double-double column by block (ms):{line}; all columns {est:.1} s of one thread");
    let mut reference = None;
    if g("full", 0.0) > 0.0 {
        let (t, (c, ld)) = time(1, || Problem::<Double>::jacobian(&sh, &zr, true).unwrap());
        println!("  double-double Jacobian {t:9.3} s");
        reference = Some(c[0].clone());
        let mut it = c.into_iter();
        let (hi, lo) = (it.next().unwrap(), it.next().unwrap());
        let mut a = Some((hi, lo));
        let (t, lu) = time(1, || {
            let (hi, lo) = a.take().unwrap();
            DDLu::factor(sh.len(), ld, hi, lo, true).unwrap()
        });
        println!("  double-double LU {t:9.3} s, pivots {:?}", lu.pivot_range());
        let (t, _) = time(3, || {
            let mut b = f.clone();
            lu.solve(&mut b);
            b
        });
        println!("  double-double solve {t:9.4} s");
    }
    f64_jac::<Fu, B>("Fu", &sh, &zr, &reference);
    f64_jac::<Fun<4>, B>("Fun<4>", &sh, &zr, &reference);
    f64_jac::<Fun<8>, B>("Fun<8>", &sh, &zr, &reference);
    f64_jac::<Dtn<4>, B>("Dtn<4>", &sh, &zr, &reference);
    f64_jac::<Dtn<8>, B>("Dtn<8>", &sh, &zr, &reference);
    let _ = std::marker::PhantomData::<Du>;
}

fn main() {
    let (mut pos, mut kw) = (Vec::new(), HashMap::new());
    for a in std::env::args().skip(1) {
        match a.strip_prefix("--").and_then(|k| k.split_once('=')) {
            Some((k, v)) => {
                kw.insert(k.to_string(), v.to_string());
            }
            None => pos.push(a),
        }
    }
    let t = std::fs::read_to_string(&pos[0]).unwrap();
    let mut it = t.lines();
    assert_eq!(it.next(), Some("rtshoot 1"));
    let (mut d, mut m, mut nodes, mut z) = (DD::ZERO, 0, vec![], vec![]);
    for line in it.by_ref() {
        let w: Vec<&str> = line.split_whitespace().collect();
        let num = |i: usize| w[i].parse::<f64>().unwrap();
        match w[0] {
            "D" => d = DD { hi: num(1), lo: num(2) },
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
        48 => bench::<6>(d, nodes, z, &kw),
        96 => bench::<12>(d, nodes, z, &kw),
        _ => panic!("M = {m}: 48 or 96"),
    }
}
