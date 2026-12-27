//! Times the Cauchy sums of one solve's shape: g grid points, every power k up to j.
//!
//!   cargo run --release --example conv_bench -- [g=88] [j=2000] [reps=3]

use ladder::kern;
use ladder::num::{Double, DoubleDouble, Num, W};
use multidouble::real::Real;
use std::time::Instant;

fn value(i: usize, l: usize, which: usize) -> f64 {
    let t = (i * 131 + l * 17 + which * 7919) % 1009;
    (t as f64 - 504.0) / 1009.0
}

fn field<N: Num>(nb: usize, s: usize, which: usize) -> Vec<N::Block> {
    let mut f = vec![N::ZERO; nb * s];
    for i in 0..nb * W {
        for l in 0..s {
            let v = N::T::from_f64(value(i, l, which)) / N::T::from_f64(3.0);
            N::set(&mut f[(i / W) * s + l], i % W, v);
        }
    }
    f
}

fn run<N: Num>(name: &str, g: usize, j: usize, reps: usize) {
    let (nb, s) = (g.div_ceil(W), j + 3);
    let x = field::<N>(nb, s, 0);
    let y = field::<N>(nb, s, 1);
    let mut out = vec![N::ZERO; nb];
    for r in 0..reps {
        let mut check = N::T::ZERO;
        let t = Instant::now();
        for k in 0..=j {
            kern::conv::<N>(&mut out, s, k, &[(&x, &y, 0)]);
            check = check + N::get(&out[0], 1);
        }
        let sec = t.elapsed().as_secs_f64();
        let terms = (nb * W) as f64 * ((j + 1) * (j + 2) / 2) as f64;
        println!(
            "rust {name} run {r}: {sec:.4} s, {:.4} ns per term, check {:.17e}",
            sec / terms * 1e9,
            check.to_f64()
        );
    }
}

fn main() {
    let a: Vec<usize> = std::env::args()
        .skip(1)
        .map(|v| v.parse().expect("a number"))
        .collect();
    let at = |i: usize, d: usize| a.get(i).copied().unwrap_or(d);
    run::<DoubleDouble>("dd", at(0, 88), at(1, 2000), at(2, 3));
    run::<Double>("f64", at(0, 88), at(1, 2000), at(2, 3));
}
