//! Times of the RT solver's parts at a state: cargo run --profile quick --example bench -- STATE [--kt=] [--kc=] [--ks=]
//! [--plan_tol=] [--full=1] (the double-double Jacobian and its LU, and the f64 ones' errors) [--fu=1] [--ends=1]
//! [--dtn=1] (more lanes) [--factors=dd] [--mat=dense|fft]. Threads by RAYON_NUM_THREADS.
#[path = "../src/eqs.rs"]
#[allow(dead_code)]
mod eqs;
use eqs::Rt;
use multishoot::lane::{Dtn, Fu, Fun, Lane, DV};
use multishoot::{BlockLanes, Storage};
use multishoot::multidouble::linalg::DDLu;
use multishoot::periodic::{dmat_c, sin_cos_grid, Parity};
use multishoot::{Double, Equations, ExtraRow, Fl, Plan, Problem, Shooting, DD};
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

/// The exact Jacobian (its hi parts, column-major), and the solve of J x = F by its double-double factors
struct Reference {
    c: Vec<f64>,
    x: Vec<DD>,
}

fn f64_jac<T: Lane, const B: usize>(
    name: &str,
    sh: &Shooting<Rt<B>, B>,
    z: &[&[f64]],
    f: &[DD],
    reference: &Option<Reference>,
    lanes: impl Fn(usize) -> BlockLanes,
) {
    let (t, lu) = time(1, || sh.mixed_lu_by::<T>(z, Storage::Staircase, true, &lanes).unwrap());
    let (ts, mut x) = time(3, || {
        let mut x = f.to_vec();
        lu.solve(&mut x);
        x
    });
    println!("  f64 Jacobian {name:16} with its staircase LU {t:9.3} s, solve {ts:8.4} s");
    if let Some(r) = reference {
        let (c, ld) = sh.jacobian_f64_by::<T>(z, true, &lanes).unwrap();
        let line: String = (0..=sh.k())
            .map(|b| {
                let rows = sh.row_block(b)..sh.row_block(b) + 7 * 8 * B;
                let mut e = 0f64;
                for j in 0..sh.len() {
                    for i in rows.clone() {
                        e = e.max((c[j * ld + i] - r.c[j * ld + i]).abs());
                    }
                }
                format!(" {e:.0e}")
            })
            .collect();
        let big = r.x.iter().map(|v| v.hi.abs()).fold(0.0, f64::max);
        for (a, b) in x.iter_mut().zip(&r.x) {
            *a = *a - *b;
        }
        let e = x.iter().map(|v| v.hi.abs()).fold(0.0, f64::max);
        println!("    max|J~ - J| by block:{line}; its step off the exact one's by {:.1e}", e / big);
    }
}

fn bench<const B: usize>(d: DD, nodes: Vec<f64>, z: Vec<Vec<f64>>, kw: &HashMap<String, String>, wvar: bool) {
    let g = |k: &str, v: f64| kw.get(k).map_or(v, |s| s.parse::<f64>().unwrap());
    let (kt, kc, ks) = (g("kt", 40.0) as usize, g("kc", 80.0) as usize, g("ks", 80.0) as usize);
    let m = 8 * B;
    let mut sh = Shooting::new(Rt::<B>::new(d, kc, ks, nodes[0], *nodes.last().unwrap()), nodes, kt);
    let terms = (0..m).map(|j| (2 * m + j, sin_cos_grid(Parity::Odd, m, j, 1).1)).collect();
    sh.extra.push(ExtraRow { terms, rhs: DD::ZERO });
    sh.eq.wvar = wvar;
    sh.eq.dd_factors = kw.get("factors").is_some_and(|v| v == "dd");
    match kw.get("mat").map(|v| v.as_str()) {
        Some("dense") => (sh.eq.de, sh.eq.od) = (dmat_c(Parity::Even), dmat_c(Parity::Odd)),
        Some("fft") => println!("  products by FFT: {:?} {:?}", sh.eq.de.d.use_fft(), sh.eq.od.d.use_fft()),
        _ => {}
    }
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
    let (o, og) = (sh.off_right(), sh.off_global());
    let fld = |i: usize| Fl::<DV, B>::load(&z[0][o + i * m..o + (i + 1) * m], &z[1][o + i * m..o + (i + 1) * m]);
    let mu = DV::splat(DD::new(z[0][og], z[1][og]));
    let (t4, _) = time(5, || sh.eq.cone::<DV>(&[fld(0), fld(1), fld(2), fld(3)], mu, &prep));
    println!("  light cone's series {t4:9.4} s of one thread");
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
    let groups = sh.f64_groups::<Fun<8>>();
    let mut line = String::new();
    let mut est = 0.0;
    for b in 0..=sh.k() {
        let mine: Vec<_> = groups.iter().filter(|t| t[0].0 == b).collect();
        let (t, _) = time(3, || sh.jac_columns_f64::<Fun<8>>(&zr, &gl, &prep, mine[1]));
        est += t * mine.len() as f64;
        line += &format!(" {:.2}", 1e3 * t);
    }
    println!("  eight f64 columns by block (ms):{line}; all columns {est:.1} s of one thread");
    let mut reference = None;
    if g("full", 0.0) > 0.0 {
        let (t, (c, ld)) = time(1, || Problem::<Double>::jacobian(&sh, &zr, true).unwrap());
        println!("  double-double Jacobian {t:9.3} s");
        let c0 = c[0].clone();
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
        let mut x = f.clone();
        lu.solve(&mut x);
        reference = Some(Reference { c: c0, x });
    }
    let inside = |_: usize| BlockLanes::Lanes;
    if g("fu", 0.0) > 0.0 {
        f64_jac::<Fu, B>("Fu", &sh, &zr, &f, &reference, inside);
    }
    f64_jac::<Fun<4>, B>("Fun<4>", &sh, &zr, &f, &reference, inside);
    f64_jac::<Fun<8>, B>("Fun<8>", &sh, &zr, &f, &reference, inside);
    if g("ends", 0.0) > 0.0 {
        let k = sh.k();
        let ends = |l: BlockLanes| move |b: usize| if b == 0 || b == k { l } else { BlockLanes::Lanes };
        f64_jac::<Fun<8>, B>("ends Dtn<4>", &sh, &zr, &f, &reference, ends(BlockLanes::Dtn4));
        f64_jac::<Fun<8>, B>("ends Double", &sh, &zr, &f, &reference, ends(BlockLanes::Double));
    }
    if g("dtn", 0.0) > 0.0 {
        f64_jac::<Dtn<4>, B>("Dtn<4>", &sh, &zr, &f, &reference, inside);
    }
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
        48 => bench::<6>(d, nodes, z, &kw, wvar),
        64 => bench::<8>(d, nodes, z, &kw, wvar),
        96 => bench::<12>(d, nodes, z, &kw, wvar),
        #[cfg(feature = "large-sizes")]
        128 => bench::<16>(d, nodes, z, &kw, wvar),
        #[cfg(feature = "large-sizes")]
        192 => bench::<24>(d, nodes, z, &kw, wvar),
        _ => panic!("M = {m}: 48, 64 or 96, and 128 or 192 with the feature large-sizes"),
    }
}
