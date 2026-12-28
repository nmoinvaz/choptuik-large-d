//! solve_shifted against a planted solution, and the text format of numbers. Each check has a control: the same check
//! on a solution or a token that is 1e-40 (or one bit) off must fail.
use multidouble::big::Big;
use outerfast::{io, solve_shifted};

type B = Big<9>;

fn rng(state: &mut u64) -> f64 {
    *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    ((*state >> 11) as f64 / (1u64 << 53) as f64) - 0.5
}

fn planted(m: usize) -> (Vec<B>, Vec<B>, Vec<B>, Vec<B>) {
    let mut s = 12345u64;
    let a: Vec<B> = (0..m * m).map(|_| B::from_f64(rng(&mut s)) / B::from_f64(3.0)).collect();
    let d: Vec<B> = (0..m).map(|_| B::from_f64(rng(&mut s) * 0.1) + B::ONE).collect();
    let x: Vec<B> = (0..m).map(|_| B::from_f64(rng(&mut s)) / B::from_f64(7.0)).collect();
    let r: Vec<B> = (0..m)
        .map(|i| {
            let ax = B::dot(&a[i * m..(i + 1) * m], &x);
            -(ax + d[i] * x[i])
        })
        .collect();
    (a, d, x, r)
}

fn worst(y: &[B], x: &[B]) -> f64 {
    y.iter().zip(x).map(|(&u, &v)| ((u - v) / v).abs().to_f64()).fold(0.0, f64::max)
}

#[test]
fn solve_matches_the_planted_solution() {
    for m in [3, 8, 30, 70] {
        let (a, d, x, r) = planted(m);
        let y = solve_shifted(&a, &d, &r).unwrap();
        let e = worst(&y, &x);
        assert!(e < 1e-150, "m {m}: relative error {e:e}");
        let mut off = x.clone();
        off[m / 2] = off[m / 2] * (B::ONE + B::from_f64(1e-40));
        assert!(worst(&off, &x) > 1e-45, "control: a 1e-40 change is seen");
    }
}

#[test]
fn numbers_round_trip_through_text() {
    let mut s = 7u64;
    for _ in 0..200 {
        let x = B::from_f64(rng(&mut s)) / B::from_f64(rng(&mut s) + 0.7)
            * B::from_f64(1e-300).ldexp(1000 * (s % 5) as i64);
        let t = io::fmt_big(x);
        assert_eq!(io::parse_big::<9>(&t).unwrap(), x, "{t}");
        let mut bad = t.clone();
        bad.replace_range(2..3, if &t[2..3] == "0" { "1" } else { "0" });
        assert_ne!(io::parse_big::<9>(&bad).unwrap(), x, "control: {bad} differs");
    }
    assert!(io::parse_big::<9>("0p0").unwrap().is_zero());
}
