//! Newton's iteration for the convergent center series at finite D.
//!
//!     ladder IN OUT [n=0] [hold=0|1] [threads=1] [steps=12] [tol=1e-12] [f64=0|1]
//!
//! n = D - 2, and n = 0 stands for infinity. It ends with the first whole step below tol. Newton's error after a step s is about s^2, so
//! tol = 1e-6 is enough for 1e-12. f64 = 1 takes the parts in float64 first, about 1/10 of the work. Such steps stall where float64 has no
//! digits left, so the steps after that take double-doubles, and only one of those can end the run.
//!
//! LADDER_NUM=fixed (the default) solves in fixed point of 4 fraction and 2 integer words, LADDER_NUM=od in octo-double,
//! LADDER_NUM=big in binary floating point of 5 limbs (320 bits) and LADDER_NUM=dd in double-double. f64 = 1 needs dd.
//! Fixed point starts again with 4 + 3 or 6 + 4 words when a number passes the integer words, and says which it took.
//! LADDER_WORDS=F,I takes that one size instead: the higher solutions at infinity need more than 6 fraction words, and the first
//! steps of a solve from a leap more than 4 integer words. F + I is at most 19, the largest Big<N> of multidouble. A step that
//! reaches 2^(64 I - 24) ends the run.
//!
//! IN, OUT: "M J a", omega, then for each power j = 0..J the re and im of the K harmonics of Y_j and then of Z_j. Y_(0,1) is real
//! (conv_v.py's state has it imaginary). LADDER_FAULT=1 puts an error into a product (conv_v.py must find it), LADDER_FAULT=2 leaves
//! omega's weights out of the elimination (exit 1), LADDER_FAULT=3 lets a step with float64 parts end the run (exit 1), LADDER_FAULT=4
//! leaves one product out of the float64 parts. LADDER_NOISE adds that much noise to every residual. Exit 1 without convergence, and
//! then nothing is written.
//!
//! LADDER_DRAFT=1 writes a draft once a taken step is below tol although |R| is not small enough, and exits 3. Its first line is
//! "M J a draft". It is a start for a solve with more fraction words, not a solution.

use ladder::ladder::{newton_step, top_of, values, Drive, Fault, Problem, Run, Step, Tables};
use ladder::num::{Binary, Double, DoubleDouble, Fix, Num, OctoDouble};
use ladder::scalar::Scalar;
use ladder::text::{self, Drand48};
use std::io::Write;
use std::time::Instant;

fn usage() -> i32 {
    println!("ladder IN OUT [n=0] [hold=0|1] [threads=1] [steps=12] [tol=1e-12] [f64=0|1]");
    2
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let code = match std::env::var("LADDER_NUM").as_deref() {
        _ if args.len() < 2 => usage(),
        Ok("dd") => solve::<DoubleDouble>(&args).unwrap_or(1),
        Ok("od") => solve::<OctoDouble>(&args).unwrap_or(1),
        Ok("big") => solve::<Binary<5>>(&args).unwrap_or(1),
        Ok("fixed") | Err(_) => fixed(&args),
        Ok(other) => {
            println!("LADDER_NUM={other} is not od, fixed, big or dd");
            2
        }
    };
    std::process::exit(code);
}

fn words(f: usize, i: usize) {
    println!("fixed point of {f} fraction and {i} integer words");
}

/// the one size that LADDER_WORDS=F,I names
fn sized(name: &str, args: &[String]) -> i32 {
    macro_rules! sizes {
        ($($f:literal $i:literal $n:literal),+) => {
            match name {
                $(concat!($f, ",", $i) => {
                    words($f, $i);
                    solve::<Fix<$f, $i, $n>>(args).unwrap_or_else(|| {
                        println!("no convergence, nothing written");
                        1
                    })
                })+
                _ => {
                    println!(
                        "LADDER_WORDS={name} is not one of{}",
                        [$(concat!(" ", $f, ",", $i)),+].concat()
                    );
                    2
                }
            }
        };
    }
    sizes!(4 2 6, 4 3 7, 5 4 9, 6 4 10, 7 4 11, 8 4 12, 9 4 13, 5 8 13, 8 5 13, 10 4 14, 6 8 14, 9 6 15, 10 5 15, 11 4 15, 12 3 15, 10 7 17)
}

/// the fixed point of the first size that holds the solve, from the start each time
fn fixed(args: &[String]) -> i32 {
    let name = env("LADDER_WORDS");
    if !name.is_empty() {
        return sized(&name, args);
    }
    words(4, 2);
    solve::<Fix<4, 2, 6>>(args)
        .or_else(|| {
            words(4, 3);
            solve::<Fix<4, 3, 7>>(args)
        })
        .or_else(|| {
            words(6, 4);
            solve::<Fix<6, 4, 10>>(args)
        })
        .unwrap_or_else(|| {
            println!("no convergence, nothing written");
            1
        })
}

fn env(name: &str) -> String {
    std::env::var(name).unwrap_or_default()
}

/// max |R| over 1 + 2k, without the two rows of the last power that a held solve leaves
fn residual<N: Num>(r1: &[Vec<N::T>], r2: &[Vec<N::T>], held: bool) -> f64 {
    let mut res = 0.0;
    let last = r1.len() - 1;
    for (k, (r1, r2)) in r1.iter().zip(r2).enumerate() {
        for (i, (x, y)) in r1.iter().zip(r2).enumerate() {
            let w = (1 + 2 * k) as f64;
            res = top_of(res, x.to_f64().abs() / w);
            if !(held && k == last && i < 2) {
                res = top_of(res, y.to_f64().abs() / w);
            }
        }
    }
    res
}

/// The first harmonic of Y_(J+1) in the tangent of the held problem (every higher harmonic of Y_(J+1) stays 0, the higher
/// harmonics of Y_0 move to keep it so) for a unit change of A and for a unit change of omega, one line each: the name, then
/// the real and imaginary part with every digit, and the change of L, the sum of the squares of Y_0's parts, which the
/// unit change makes with those higher harmonics.
fn tangent<N: Num>(t: &Tables<N>, y: &[Vec<N::T>], z: &[Vec<N::T>], w: N::T, threads: usize) -> i32 {
    let mut v = Run::of(t, y, z);
    let (r1, r2) = values(t, &mut v, w);
    let mut parts: Vec<Run<N>> = Vec::new();
    parts.resize_with(2 * t.k - 1, Run::new);
    for (name, drive) in [("A", Drive::A), ("omega", Drive::Omega)] {
        let start = Instant::now();
        match newton_step(t, &v, &mut parts, 2, threads, w, &r1, &r2, drive) {
            Ok(d) => {
                let mut dl = N::T::ZERO;
                for (&a, &b) in y[0].iter().zip(&d.y[0]) {
                    dl = dl + a * b;
                }
                println!(
                    "tangent {name} {} {} {}  {} eliminations over {} decades, {} s",
                    N::text(d.g[0]),
                    N::text(d.g[1]),
                    N::text(dl),
                    d.count,
                    text::f(d.grown, 0),
                    text::f(start.elapsed().as_secs_f64(), 1)
                );
                // the rows Y_k of that tangent at the powers k = J - 4, J - 9, ...: what the lower powers read of the same
                // solution
                let count = text::atoi(&env("LADDER_ROWS")).max(0) as usize;
                for k in (1..=t.j).rev().skip(4).step_by(5).take(count) {
                    let row: Vec<String> = d.y[k].iter().map(|x| text::e(x.to_f64(), 17)).collect();
                    println!("row {name} {k} {}", row.join(" "));
                }
            }
            Err(e) => {
                println!("{}", e.0);
                return 1;
            }
        }
    }
    0
}

/// the exit code, or None when a number passed the largest size of the type
fn solve<N: Num>(args: &[String]) -> Option<i32> {
    let arg = |i: usize| args.get(i).map(String::as_str);
    let fault = match text::atoi(&env("LADDER_FAULT")) {
        1 => Fault::Product,
        2 => Fault::Elimination,
        3 => Fault::Accept,
        4 => Fault::Gather,
        _ => Fault::None,
    };
    let noise = text::atof(&env("LADDER_NOISE"));
    let ns = arg(2).unwrap_or("0");
    let held = arg(3).is_some_and(|x| text::atoi(x) != 0);
    let threads = arg(4).map_or(1, |x| text::atoi(x).max(0) as usize);
    let steps = arg(5).map_or(12, |x| text::atoi(x).max(0) as usize);
    let tol = arg(6).map_or(1e-12, text::atof);
    let mut quick = arg(7).is_some_and(|x| text::atoi(x) != 0);

    let Ok(input) = std::fs::read_to_string(&args[0]) else {
        println!("no input");
        return Some(2);
    };
    let mut words = input.split_ascii_whitespace().peekable();
    let mut head = || words.next().unwrap_or("");
    let (Ok(m_), Ok(j), Ok(a)) = (
        head().parse::<usize>(),
        head().parse::<usize>(),
        head().parse::<f64>(),
    ) else {
        println!("no input");
        return Some(2);
    };
    words.next_if_eq(&"draft");
    let n = 2 * m_.div_ceil(2);
    let mut large = false;
    let mut read = || -> Option<N::T> {
        let x = N::parse(words.next()?)?;
        large |= !N::fits(x);
        Some(if large { N::T::ZERO } else { N::narrow(x) })
    };
    let mut y = vec![vec![N::T::ZERO; n]; j + 3];
    let mut z = y.clone();
    let mut read_state = || -> Option<N::T> {
        let w = read()?;
        for k in 0..=j {
            for x in y[k].iter_mut().chain(z[k].iter_mut()) {
                *x = read()?;
            }
        }
        Some(w)
    };
    let Some(mut w) = read_state() else {
        println!("short input");
        return Some(2);
    };
    if large {
        println!("overflow");
        return None;
    }

    let problem = Problem {
        m: m_,
        j,
        a,
        n: (text::atof(ns) != 0.0).then(|| ns.to_string()),
    };
    let Some(tables) = Tables::<N>::new(&problem, fault) else {
        println!("bad n");
        return Some(2);
    };
    if quick && !N::ROUGH {
        println!("float64 parts need LADDER_NUM=dd");
        return Some(2);
    }

    if env("LADDER_TANGENT") == "1" {
        return Some(tangent(&tables, &y, &z, w, threads));
    }
    let o = if held { 2 } else { 0 };
    let m = n - o;
    // part p starts from harmonic p + o; part 1 of a free solve is driven by omega
    let mut parts: Vec<Run<N>> = Vec::new();
    let mut rough: Vec<Run<Double>> = Vec::new();
    let mut rough_tables: Option<Tables<Double>> = None;
    let mut random = Drand48::new();
    let mut done = false;
    let (mut moved, mut earlier, mut before) = (0.0f64, 0.0f64, 0.0f64); // the last two steps, and |R| before the last one
    for it in 0..steps {
        let start = Instant::now();
        let mut v = Run::of(&tables, &y, &z);
        let (mut r1, mut r2) = values(&tables, &mut v, w);
        let most = v.largest();
        if let Some(bits) = N::INTEGER_BITS {
            if most > 2f64.powi(bits - 12) {
                println!(
                    "the iterate's fields reach {}: too large for {} integer words",
                    text::e(most, 1),
                    bits / 64
                );
                return None;
            }
        }
        let mut res = 0.0;
        for (k, (r1, r2)) in r1.iter_mut().zip(&mut r2).enumerate() {
            for (x, y) in r1.iter_mut().zip(r2) {
                res = top_of(
                    res,
                    top_of(x.to_f64().abs(), y.to_f64().abs()) / (1 + 2 * k) as f64,
                );
                if noise != 0.0 {
                    for r in [x, y] {
                        *r = *r + N::T::from_f64(noise * (2.0 * random.draw() - 1.0));
                    }
                }
            }
        }
        // float64 parts while they pay: near a solution, steps that no longer cut |R| or themselves by 10 hand over for
        // good, as do half the steps
        if quick
            && it > 0
            && (2 * it >= steps
                || moved < 1e-9
                || (res < 1e-3 && !(res < 0.1 * before))
                || (moved < 1e-2 && it > 1 && !(moved < 0.1 * earlier)))
        {
            quick = false;
            rough = Vec::new();
        }
        let cheap = quick;
        let d: Step<N::T> = if cheap {
            rough.resize_with(m + 1, Run::new);
            let t = rough_tables.get_or_insert_with(|| {
                Tables::<Double>::new(&problem, fault).expect("n was read before")
            });
            let cut = |a: &[Vec<N::T>]| -> Vec<Vec<f64>> {
                a.iter()
                    .map(|x| x.iter().map(|x| x.to_f64()).collect())
                    .collect()
            };
            let about = v.cast::<Double>(|x| x.to_f64());
            let (r1, r2) = (cut(&r1), cut(&r2));
            let Ok(s) = newton_step(t, &about, &mut rough, o, threads, w.to_f64(), &r1, &r2, Drive::Residual) else {
                unreachable!("floats have no largest size here");
            };
            let widen = |a: &[Vec<f64>]| -> Vec<Vec<N::T>> {
                a.iter()
                    .map(|x| x.iter().map(|&x| N::T::from_f64(x)).collect())
                    .collect()
            };
            Step {
                y: widen(&s.y),
                z: widen(&s.z),
                dw: N::T::from_f64(s.dw),
                g: s.g.map(N::T::from_f64),
                count: s.count,
                grown: s.grown,
            }
        } else {
            parts.resize_with(m + 1, Run::new);
            match newton_step(&tables, &v, &mut parts, o, threads, w, &r1, &r2, Drive::Residual) {
                Ok(d) => d,
                Err(e) => {
                    println!("{}", e.0);
                    return None;
                }
            }
        };
        let size = |x: N::T| x.to_f64().abs();
        let mut big = 0.0;
        for row in &d.y {
            for &x in row {
                big = top_of(big, size(x));
            }
        }
        // limits the step, with omega; the late powers follow the center
        let c0 = d.y[0].iter().fold(1e-300, |c, &x| top_of(c, size(x)));
        // std::min, which keeps its first argument against a NaN
        let less = |a: f64, b: f64| if b < a { b } else { a };
        let lam = less(1.0, less(0.5 / c0, 0.1 / (size(d.dw) + 1e-300)));
        let part = N::T::from_f64(lam);
        let take = |x: N::T| if lam < 1.0 { part * x } else { x };
        for k in 0..=j {
            for i in 0..n {
                y[k][i] = y[k][i] + take(d.y[k][i]);
                z[k][i] = z[k][i] + take(d.z[k][i]);
            }
        }
        w = w + take(d.dw);
        println!(
            "it {it}{}  |R| {}  step {}  center {}  d omega {}  {} eliminations over {} decades, {} s  A {}  omega {}  fields to {}{}",
            if held { " held" } else { "" },
            text::e(res, 2),
            text::e(big, 2),
            text::e(c0, 2),
            text::e(d.dw.to_f64(), 2),
            d.count,
            text::f(d.grown, 0),
            text::f(start.elapsed().as_secs_f64(), 1),
            text::f(y[0][0].to_f64(), 15),
            text::f(w.to_f64(), 15),
            text::e(most, 1),
            if cheap { "  float64 parts" } else { "" },
        );
        if held {
            println!(
                "g {} {}",
                text::e(d.g[0].to_f64(), 15),
                text::e(d.g[1].to_f64(), 15)
            );
        }
        earlier = moved;
        moved = if lam == 1.0 {
            top_of(big, size(d.dw))
        } else {
            1e300
        };
        before = res;
        // a step this large has left the integer words; the other types stop only at infinity or NaN
        let limit = N::INTEGER_BITS.map_or(f64::INFINITY, |bits| 2f64.powi(bits - 24));
        if !(big < limit) {
            let Some(bits) = N::INTEGER_BITS else {
                break;
            };
            println!(
                "the step reaches {}: too large for {} integer words",
                text::e(big, 2),
                bits / 64
            );
            return None;
        }
        // only a step that was taken counts: an estimate from the last two misses errors in rows of large gain
        if moved < tol && (!cheap || fault == Fault::Accept) {
            done = true;
            break;
        }
    }
    drop((parts, rough));
    let mut draft = false;
    if done {
        // small steps alone do not show that the equations hold
        let mut v = Run::of(&tables, &y, &z);
        let (r1, r2) = values(&tables, &mut v, w);
        let res = residual::<N>(&r1, &r2, held);
        println!("solved to |R| {}", text::e(res, 2));
        let finite = cfg!(feature = "mutate_nan") || w.to_f64().is_finite();
        done = res < N::SOLVED && finite;
        draft = !done && finite && env("LADDER_DRAFT") == "1";
    }
    if !done && !draft {
        println!("no convergence, nothing written");
        return Some(1);
    }
    let written = (|| -> std::io::Result<()> {
        let mut out = std::io::BufWriter::new(std::fs::File::create(&args[1])?);
        let mark = if draft { " draft" } else { "" };
        writeln!(out, "{m_} {j} {}{mark}", text::g17(a))?;
        writeln!(out, "{}", N::text(w))?;
        for k in 0..=j {
            for &x in y[k].iter().chain(&z[k]) {
                writeln!(out, "{}", N::text(x))?;
            }
        }
        out.flush()
    })();
    if let Err(e) = written {
        println!("cannot write {}: {e}", args[1]);
        return Some(2);
    }
    if draft {
        println!("a draft is written, not a solution");
        return Some(3);
    }
    Some(0)
}
