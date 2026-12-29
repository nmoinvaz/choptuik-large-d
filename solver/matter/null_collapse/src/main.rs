use null_collapse::run::{run, Params};
use std::{env, fs, process};

fn usage() -> ! {
    eprintln!(
        "usage: null_collapse DATA.txt OUT.csv [--cfl X] [--umax X] [--nzero K] [--grid N] [--every K]\n\
         \x20      [--bh X] [--disp X] [--rmin X] [--maxsteps K] [--eps X] [--dp P] [--adapt N] [--theta X] [--trig X]\n\
         DATA.txt: lines '# n 10' (key value), then rows 'r phi' with r increasing and r[0] = 0"
    );
    process::exit(2)
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.len() < 2 {
        usage();
    }
    let text = fs::read_to_string(&args[0]).unwrap_or_else(|e| {
        eprintln!("{}: {e}", args[0]);
        process::exit(2)
    });
    let mut n = f64::NAN;
    let mut rcut = 0.0;
    let (mut r, mut phi) = (Vec::new(), Vec::new());
    for line in text.lines() {
        let line = line.trim();
        if let Some(rest) = line.strip_prefix('#') {
            let mut it = rest.split_whitespace();
            match it.next() {
                Some("n") => n = it.next().and_then(|v| v.parse().ok()).unwrap_or(f64::NAN),
                Some("rcut") => rcut = it.next().and_then(|v| v.parse().ok()).unwrap_or(0.0),
                _ => {}
            }
        } else if !line.is_empty() {
            let v: Vec<f64> = line.split_whitespace().map(|x| x.parse().expect("number")).collect();
            r.push(v[0]);
            phi.push(v[1]);
        }
    }
    if !n.is_finite() || r.len() < 16 || r[0] != 0.0 {
        eprintln!("data needs '# n <value>', at least 16 rows and r[0] = 0");
        process::exit(2);
    }
    let mut p = Params {
        n,
        cfl: 0.5,
        umax: 1e9,
        nzero: usize::MAX,
        grid: r.len() - 1,
        every: 20,
        bh: 0.9,
        disp: 0.0,
        rmin: 1e-9,
        maxsteps: usize::MAX,
        eps: 1.0,
        adapt: 0.0,
        theta: 0.1,
        trig: 1.6,
        dp: 6,
        rcut,
        dump: Vec::new(),
    };
    let mut i = 2;
    while i < args.len() {
        let v = args.get(i + 1).unwrap_or_else(|| usage());
        let x: f64 = v.parse().unwrap_or_else(|_| usage());
        match args[i].as_str() {
            "--cfl" => p.cfl = x,
            "--umax" => p.umax = x,
            "--nzero" => p.nzero = x as usize,
            "--grid" => p.grid = x as usize,
            "--every" => p.every = x as usize,
            "--bh" => p.bh = x,
            "--disp" => p.disp = x,
            "--rmin" => p.rmin = x,
            "--maxsteps" => p.maxsteps = x as usize,
            "--eps" => p.eps = x,
            "--adapt" => p.adapt = x,
            "--theta" => p.theta = x,
            "--trig" => p.trig = x,
            "--dp" => p.dp = x as usize,
            "--dump" => p.dump.push(x),
            _ => usage(),
        }
        i += 2;
    }
    let out = run(&p, r, phi);
    fs::write(&args[1], &out.rows).expect("write csv");
    for (k, (u, t)) in out.dumps.iter().enumerate() {
        let name = format!("{}.dump{}", args[1], k);
        fs::write(&name, t).expect("write dump");
        println!("dump {name} u {u:.15e}");
    }
    let zs: Vec<String> = out.zeros.iter().map(|z| format!("{z:.15e}")).collect();
    println!("verdict {}", out.verdict);
    println!("u {:.15e}", out.u);
    println!("mbh {:.15e}", out.mbh);
    println!("steps {} regrids {}", out.steps, out.regrids);
    println!("zeros {}", zs.join(" "));
}
