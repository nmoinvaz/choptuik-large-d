use axi_collapse::basis::Basis;
use axi_collapse::cone::{Aux, Cone, State, Stepper};
use axi_collapse::eqs::{self, Drop, Jet};
use axi_collapse::grid::drop_inner;
use axi_collapse::mms::{FlatWave, Manufactured};
use axi_collapse::run::{evolve, initial_state, Data, Params};
use std::collections::HashMap;
use std::io::{BufRead, BufWriter, Write};
use std::{env, fs, process};

const USAGE: &str = "usage: axi_collapse COMMAND [--key value ...]
  mms   manufactured solution: --n --nl --m --nr --umax --eps --amp
  flat  standing wave of flat space: --n --nl --m --nr --l --umax
  run   evolve data: --n --nl --m --data pulse|shell --p --eps [--r0 --w] [--per --cfl --rmax --umax --bh --disp]
        [--history FILE] [--snap FILE --ustar U --dtau D]
  sources  read jets from stdin (n r y f f_r f_y f_ry f_yy psi_r psi_y psi_ry psi_yy gam gam_y gam_yy b b_r b_y
        b_ry B), print the five sources
  common: --drop none|shear|laplacian|twist, --weight legendre (the angular functions of n = 2 at any n), --ko";

fn fail(msg: &str) -> ! {
    eprintln!("{msg}");
    process::exit(2)
}

struct Args(HashMap<String, String>);

impl Args {
    fn num(&self, key: &str, default: f64) -> f64 {
        self.0.get(key).map_or(default, |v| {
            v.parse()
                .unwrap_or_else(|_| fail(&format!("--{key}: bad number {v}")))
        })
    }
    fn int(&self, key: &str, default: usize) -> usize {
        self.num(key, default as f64) as usize
    }
    fn text(&self, key: &str, default: &str) -> String {
        self.0
            .get(key)
            .cloned()
            .unwrap_or_else(|| default.to_string())
    }
}

fn cone_of(a: &Args, n: f64, nl: usize, m: usize) -> Cone {
    let weight = match a.text("weight", "gegenbauer").as_str() {
        "gegenbauer" => n,
        "legendre" => 2.0,
        other => fail(&format!("--weight {other}")),
    };
    let drop = match a.text("drop", "none").as_str() {
        "none" => Drop::None,
        "shear" => Drop::Shear,
        "laplacian" => Drop::Laplacian,
        "twist" => Drop::Twist,
        other => fail(&format!("--drop {other}")),
    };
    let mut cone = Cone::new(n, Basis::new(weight, nl, m), drop, a.num("ko", 0.5));
    cone.keep = a.num("keep", cone.keep);
    cone
}

fn uniform(nr: usize, rmax: f64) -> Vec<f64> {
    (0..=nr).map(|i| rmax * i as f64 / nr as f64).collect()
}

/// steps the state to umax with nodes falling inward
fn march(
    cone: &mut Cone,
    st: &mut State,
    umax: f64,
    cfl: f64,
    forcing: Option<&Manufactured>,
    trace: usize,
) -> Aux {
    let mut stepper = Stepper::new();
    let mut aux = Aux::default();
    let (nl, nf) = (cone.basis.s.len, cone.basis.f.len);
    let mut steps = 0;
    while st.u < umax - 1e-12 {
        if drop_inner(st, nl, nf) {
            cone.filter_state(st);
        }
        let h = (1..st.r.len())
            .map(|i| st.r[i] - st.r[i - 1])
            .fold(f64::INFINITY, f64::min);
        let dt = (cfl * h).min(umax - st.u);
        stepper.step(cone, st, dt, forcing.map(|f| f as _), &mut aux);
        steps += 1;
        if trace > 0 && steps % trace == 0 {
            let top = |v: &[f64], nm: usize| -> String {
                (0..nm)
                    .map(|k| {
                        let (i, x) = v.iter().skip(k).step_by(nm).enumerate().fold(
                            (0, 0.0f64),
                            |a, (i, x)| if x.abs() > a.1 { (i, x.abs()) } else { a },
                        );
                        format!("{x:.2e}@{i}")
                    })
                    .collect::<Vec<_>>()
                    .join(" ")
            };
            println!(
                "step {steps} u {:.4} psi {} | f {} | xpsi {} | xf {}",
                st.u,
                top(&st.psi, nl),
                top(&st.f, nf),
                top(&aux.xpsi, nl),
                top(&aux.xf, nf)
            );
        }
        if !st.psi.iter().all(|v| v.is_finite()) {
            break;
        }
    }
    aux
}

fn mms(a: &Args) {
    let n = a.num("n", 2.0);
    let (nl, m, nr) = (a.int("nl", 6), a.int("m", 10), a.int("nr", 80));
    let exact = Manufactured {
        n,
        eps: a.num("eps", 0.3),
        amp: a.num("amp", 0.2),
    };
    let mut cone = cone_of(a, n, nl, m);
    let ny = cone.basis.y.len();
    let nf = cone.basis.f.len;
    let mut r = uniform(nr, a.num("rmax", 3.0));
    // nodes moved inward by a part of a cell, as they are during an evolution
    let shift = a.num("shift", 0.0) * r[1];
    r.iter_mut().skip(1).for_each(|x| *x -= shift);
    let mut st = State {
        u: 0.0,
        psi: vec![0.0; r.len() * nl],
        f: vec![0.0; r.len() * nf],
        r,
    };
    for i in 0..st.r.len() {
        for j in 0..ny {
            let x = exact.fields(0.0, st.r[i], cone.basis.y[j]);
            for k in 0..nl {
                st.psi[i * nl + k] += cone.basis.s.a[k * ny + j] * x.psi.v;
            }
            for k in 0..nf {
                st.f[i * nf + k] += cone.basis.f.a[k * ny + j] * x.f.v;
            }
        }
    }
    let umax = a.num("umax", 1.0);
    march(
        &mut cone,
        &mut st,
        umax,
        a.num("cfl", 0.25),
        Some(&exact),
        a.int("trace", 0),
    );
    // solve the last cone once more for the metric there
    let mut aux = Aux::default();
    let mut rates = axi_collapse::cone::Rates::new();
    cone.eval(&st, Some(&exact), &mut aux, &mut rates);
    let mut err = [0.0f64; 7];
    let mut at = [0.0f64; 7];
    let b = &cone.basis;
    for i in 1..st.r.len() {
        for j in 0..ny {
            let x = exact.fields(st.u, st.r[i], b.y[j]);
            let val = |c: &[f64], set: &axi_collapse::basis::Set| -> f64 {
                (0..set.len)
                    .map(|k| c[i * set.len + k] * set.v[0][j * set.len + k])
                    .sum()
            };
            let got = [
                val(&st.psi, &b.s),
                val(&st.f, &b.f),
                val(&aux.gam, &b.s),
                val(&aux.b, &b.b),
                val(&aux.bb, &b.s),
                val(&aux.xpsi, &b.s),
                val(&aux.xf, &b.f),
            ];
            let y = b.y[j];
            let into = |q: &axi_collapse::mms::J2| {
                q.d[0] - x.bb.v * q.d[1] - (1.0 - y * y) * x.b.v * q.d[2]
            };
            let want = [
                x.psi.v,
                x.f.v,
                x.gam.v,
                x.b.v,
                x.bb.v,
                into(&x.psi),
                into(&x.f),
            ];
            for q in 0..7 {
                let d = (got[q] - want[q]).abs();
                if a.int("dump", 0) == 1
                    && j == ny - 1
                    && (i <= 6 || i + 12 >= st.r.len() || i % 16 == 0)
                    && q == 0
                {
                    let e: Vec<String> = (0..7)
                        .map(|p| format!("{:.2e}", got[p] - want[p]))
                        .collect();
                    println!("node {i} r {:.5} {}", st.r[i], e.join(" "));
                }
                if d > err[q] || d.is_nan() {
                    err[q] = d;
                    at[q] = st.r[i];
                }
            }
        }
    }
    println!(
        "u {:.6} nodes {} psi {:.6e} f {:.6e} gam {:.6e} b {:.6e} B {:.6e} Xpsi {:.6e} Xf {:.6e}",
        st.u,
        st.r.len(),
        err[0],
        err[1],
        err[2],
        err[3],
        err[4],
        err[5],
        err[6]
    );
    if a.int("where", 0) == 1 {
        println!("at r {:?}", at);
    }
}

fn flat(a: &Args) {
    let n = a.num("n", 2.0);
    let (nl, m, nr, l) = (
        a.int("nl", 3),
        a.int("m", 5),
        a.int("nr", 80),
        a.int("l", 2),
    );
    let wave = FlatWave {
        n,
        l,
        k: a.num("k", 3.0),
        amp: 1e-8,
    };
    let mut cone = cone_of(a, n, nl, m);
    let ny = cone.basis.y.len();
    let alpha = cone.basis.alpha;
    let r = uniform(nr, a.num("rmax", 4.0));
    let mut st = State {
        u: 0.0,
        psi: vec![0.0; r.len() * nl],
        f: vec![0.0; r.len() * cone.basis.f.len],
        r,
    };
    for i in 0..st.r.len() {
        for j in 0..ny {
            let v = wave.value(0.0, st.r[i], alpha, cone.basis.y[j]);
            for k in 0..nl {
                st.psi[i * nl + k] += cone.basis.s.a[k * ny + j] * v;
            }
        }
    }
    let umax = a.num("umax", 2.0);
    march(
        &mut cone,
        &mut st,
        umax,
        a.num("cfl", 0.25),
        None,
        a.int("trace", 0),
    );
    let mut err = 0.0f64;
    let mut size = 0.0f64;
    for i in 0..st.r.len() {
        for j in 0..ny {
            let want = wave.value(st.u, st.r[i], alpha, cone.basis.y[j]);
            let got: f64 = (0..nl)
                .map(|k| st.psi[i * nl + k] * cone.basis.s.v[0][j * nl + k])
                .sum();
            let d = (got - want).abs();
            err = if d.is_nan() { f64::NAN } else { err.max(d) };
            size = size.max(want.abs());
        }
    }
    println!("u {:.6} nodes {} rel {:.6e}", st.u, st.r.len(), err / size);
}

/// a small shell of one degree of psi or f, printed at fixed radii for the comparison of resolutions
fn wave(a: &Args) {
    let n = a.num("n", 2.0);
    let (nl, m, nr, l) = (
        a.int("nl", 3),
        a.int("m", 5),
        a.int("nr", 80),
        a.int("l", 2),
    );
    let field = a.text("field", "f");
    let mut cone = cone_of(a, n, nl, m);
    let nf = cone.basis.f.len;
    let rmax = a.num("rmax", 10.0);
    let r = uniform(nr, rmax);
    let mut st = State {
        u: 0.0,
        psi: vec![0.0; r.len() * nl],
        f: vec![0.0; r.len() * nf],
        r,
    };
    for i in 0..st.r.len() {
        let x = st.r[i];
        let v = 1e-7 * (x / 2.0).powi(l as i32) * (-((x - 2.0) / 0.8).powi(2)).exp() / 1e-0;
        let v2 = if x == 0.0 { 0.0 } else { v };
        match field.as_str() {
            "f" => st.f[i * nf + (l - 2) / 2] = v2 * (x / 2.0).powi(2 - (l as i32).min(2)),
            "psi" => st.psi[i * nl + l / 2] = v2,
            other => fail(&format!("--field {other}")),
        }
    }
    let umax = a.num("umax", 6.0);
    let mut aux = Aux::default();
    let mut stepper = Stepper::new();
    cone.filter_state(&mut st);
    let mut mark = 0.0;
    let at = [0.25, 0.5, 1.0, 2.0, 4.0];
    while st.u < umax - 1e-12 {
        if drop_inner(&mut st, nl, nf) {
            cone.filter_state(&mut st);
        }
        let h = (1..st.r.len())
            .map(|i| st.r[i] - st.r[i - 1])
            .fold(f64::INFINITY, f64::min);
        let next = (mark + 1.0f64).min(umax);
        let dt = (a.num("cfl", 0.25) * h).min(next - st.u);
        stepper.step(&mut cone, &mut st, dt, None, &mut aux);
        if st.u >= next - 1e-12 {
            mark = next;
            let (v, nm, k) = if field == "f" {
                (&st.f, nf, (l - 2) / 2)
            } else {
                (&st.psi, nl, l / 2)
            };
            let top = v
                .iter()
                .skip(k)
                .step_by(nm)
                .fold(0.0f64, |m, x| m.max(x.abs()));
            let inside: Vec<f64> = at
                .iter()
                .cloned()
                .filter(|&x| x < *st.r.last().unwrap())
                .collect();
            let vals = axi_collapse::grid::interp8(&st.r, v, nm, &inside);
            let col: Vec<String> = (0..inside.len())
                .map(|i| format!("{:.6e}", vals[i * nm + k]))
                .collect();
            println!("u {:.2} top {:.6e} at {}", st.u, top, col.join(" "));
        }
    }
}

fn run(a: &Args) {
    let n = a.num("n", 2.0);
    let nl = a.int("nl", 1);
    let m = a.int("m", if nl == 1 { 1 } else { nl + nl / 2 + 1 });
    let mut cone = cone_of(a, n, nl, m);
    let d = Params::default();
    let p = Params {
        cfl: a.num("cfl", d.cfl),
        per: a.num("per", d.per),
        theta: a.num("theta", d.theta),
        trig: a.num("trig", d.trig),
        rmax: a.num("rmax", d.rmax),
        umax: a.num("umax", d.umax),
        bh: a.num("bh", d.bh),
        disp: a.num("disp", d.disp),
        rmin: a.num("rmin", d.rmin),
        maxsteps: a.int("maxsteps", d.maxsteps),
        every: a.int("every", d.every),
        ustar: a.num("ustar", d.ustar),
        dtau: a.num("dtau", d.dtau),
    };
    let amp = a.num("p", 0.1);
    let eps = a.num("eps", 0.0);
    let data = match a.text("data", "pulse").as_str() {
        "pulse" => Data::Pulse { p: amp, eps },
        "shell" => Data::Shell {
            p: amp,
            eps,
            r0: a.num("r0", 2.5),
            w: a.num("w", 0.5),
        },
        other => fail(&format!("--data {other}")),
    };
    let st = initial_state(&p, &cone, &data);
    let open = |key: &str| {
        a.0.get(key).map(|f| {
            BufWriter::new(fs::File::create(f).unwrap_or_else(|e| fail(&format!("{f}: {e}"))))
        })
    };
    let mut hist = open("history");
    let mut snap = open("snap");
    let out = evolve(
        &p,
        &mut cone,
        st,
        hist.as_mut().map(|w| w as &mut dyn Write),
        snap.as_mut().map(|w| w as &mut dyn Write),
    );
    println!("verdict {}", out.verdict);
    println!("u {:.15e}", out.u);
    println!("mass {:.10e}", out.mass);
    println!("steps {} regrids {}", out.steps, out.regrids);
    println!("comp {:.6e}", out.comp_top);
    println!("tmax {:.15e} at {:.15e}", out.tmax, out.utmax);
    println!("aspherical {:.6e}", out.aspherical);
    let z: Vec<String> = out.zeros.iter().map(|z| format!("{z:.15e}")).collect();
    println!("zeros {}", z.join(" "));
}

fn sources(a: &Args) {
    let drop = match a.text("drop", "none").as_str() {
        "shear" => Drop::Shear,
        "laplacian" => Drop::Laplacian,
        "twist" => Drop::Twist,
        _ => Drop::None,
    };
    for line in std::io::stdin().lock().lines() {
        let line = line.expect("stdin");
        let v: Vec<f64> = line
            .split_whitespace()
            .map(|x| x.parse().unwrap_or_else(|_| fail("bad number")))
            .collect();
        if v.len() != 20 {
            fail("sources needs 20 numbers a line");
        }
        let n = v[0];
        let j = Jet {
            r: v[1],
            y: v[2],
            f: v[3],
            f_r: v[4],
            f_y: v[5],
            f_ry: v[6],
            f_yy: v[7],
            psi_r: v[8],
            psi_y: v[9],
            psi_ry: v[10],
            psi_yy: v[11],
            gam: v[12],
            gam_y: v[13],
            gam_yy: v[14],
            b: v[15],
            b_r: v[16],
            b_y: v[17],
            b_ry: v[18],
            bb: v[19],
        };
        let ex = eqs::exps(n, &j);
        println!(
            "{:.17e} {:.17e} {:.17e} {:.17e} {:.17e}",
            eqs::gam_r_drop(n, &j, drop),
            eqs::src_b(n, &j),
            eqs::src_bb(n, &j, &ex),
            eqs::src_f(n, &j, &ex, drop),
            eqs::src_psi(n, &j, &ex, drop)
        );
    }
}

fn main() {
    let argv: Vec<String> = env::args().skip(1).collect();
    let Some(cmd) = argv.first() else { fail(USAGE) };
    let mut map = HashMap::new();
    let mut i = 1;
    while i < argv.len() {
        let Some(key) = argv[i].strip_prefix("--") else {
            fail(USAGE)
        };
        let Some(v) = argv.get(i + 1) else {
            fail(USAGE)
        };
        map.insert(key.to_string(), v.clone());
        i += 2;
    }
    let a = Args(map);
    match cmd.as_str() {
        "mms" => mms(&a),
        "flat" => flat(&a),
        "run" => run(&a),
        "wave" => wave(&a),
        "sources" => sources(&a),
        _ => fail(USAGE),
    }
}
