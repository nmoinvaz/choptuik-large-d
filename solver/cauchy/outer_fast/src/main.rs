//! outerfast INPUT [--threads=N]: runs the horizon loop of outer_patch.py on Big<N>, N = ceil(bits / 64)
use outerfast::{io, run};
use std::io::{BufWriter, Write};

macro_rules! dispatch {
    ($n:expr, $map:expr, $out:expr, $($k:literal),*) => {
        match $n {
            $($k => {
                let cfg = io::parse_cfg::<$k>($map)?;
                run::<$k>(&cfg, $out);
                Ok(())
            })*
            n => Err(format!("{n} limbs: supported are 2 to 15")),
        }
    };
}

fn go() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let path = args.iter().find(|a| !a.starts_with("--")).ok_or("usage: outerfast INPUT [--threads=N]")?;
    let threads = args
        .iter()
        .find_map(|a| a.strip_prefix("--threads="))
        .map_or(Ok(1), |t| t.parse::<usize>().map_err(|e| format!("--threads: {e}")))?;
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let map = io::lines(&text);
    let bits: usize = map.get("bits").and_then(|v| v.first()).ok_or("missing bits")?.parse().map_err(|e| format!("bits: {e}"))?;
    let n = bits.div_ceil(64);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .stack_size(64 << 20)
        .build()
        .map_err(|e| e.to_string())?;
    pool.install(|| {
        let mut out = BufWriter::new(std::io::stdout());
        let r = dispatch!(n, &map, &mut out, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
        out.flush().map_err(|e| e.to_string())?;
        r
    })
}

fn main() {
    if let Err(e) = go() {
        eprintln!("outerfast: {e}");
        std::process::exit(2);
    }
}
