//! From hp: RUSTFLAGS="-C target-cpu=native" cargo run --locked --profile release-dev --example odd_dmat
//! THREADS sets concurrent callers (default 1). Times exclude setup and give the median wall
//! time for a batch of THREADS products, averaged over 100 batches. Ratio = dense / compact.
//! Append -- --mutate to change the compact diagonal (must fail).
use _hpkernel::odd_dmat::OddD;
use multidouble::field::Fl;
use multidouble::native::{DMat, Fun, V8};
use std::hint::black_box;
use std::time::Instant;

fn bench<const B: usize>(mutate: bool) {
    let m = B * 8;
    let mut seed = 12345_u64;
    let mut sample = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed as i64 as f64) / (1u64 << 63) as f64
    };
    let lag: Vec<_> = (0..2 * m - 1).map(|_| sample()).collect();
    let mut rows: Vec<_> = (0..m * m).map(|i| lag[m - 1 + i / m - i % m]).collect();
    let dense = DMat::<B>::from_rows(&rows, &vec![0.; m * m]);
    rows[m + 1] += 1.;
    assert!(OddD::<B>::from_rows(&rows).is_none());
    rows[m + 1] = rows[0];
    if mutate {
        rows.iter_mut().step_by(m + 1).for_each(|x| *x += 1.);
    }
    let compact = OddD::<B>::from_rows(&rows).unwrap();
    let mut vector = || V8::from_array(std::array::from_fn(|_| sample()));
    let f = Fl(std::array::from_fn(|_| Fun::<4> {
        v: vector(),
        d: std::array::from_fn(|_| vector()),
    }));
    let expected = dense.apply(&f);
    let got = compact.apply(&f);
    for (a, b) in expected.0.iter().zip(got.0) {
        for (x, y) in std::iter::once(a.v)
            .chain(a.d)
            .zip(std::iter::once(b.v).chain(b.d))
        {
            assert_eq!(
                x.to_array().map(f64::to_bits),
                y.to_array().map(f64::to_bits),
                "M={m}"
            );
        }
    }
    let threads: usize = std::env::var("THREADS")
        .unwrap_or_else(|_| "1".into())
        .parse()
        .unwrap();
    assert!(threads > 0);
    let mut times = [[0.; 11]; 2];
    for round in 0..11 {
        for k in 0..2 {
            let mode = (k + round) % 2;
            let run = || {
                for _ in 0..100 {
                    if mode == 0 {
                        black_box(dense.apply(black_box(&f)));
                    } else {
                        black_box(compact.apply(black_box(&f)));
                    }
                }
            };
            let barrier = std::sync::Barrier::new(threads);
            let go = std::sync::Barrier::new(threads);
            let done = std::sync::Barrier::new(threads);
            std::thread::scope(|scope| {
                for _ in 1..threads {
                    scope.spawn(|| {
                        barrier.wait();
                        go.wait();
                        run();
                        done.wait();
                    });
                }
                barrier.wait();
                let start = Instant::now();
                go.wait();
                run();
                done.wait();
                times[mode][round] = start.elapsed().as_secs_f64() * 1e4;
            });
        }
    }
    for t in &mut times {
        t.sort_by(f64::total_cmp);
    }
    println!(
        "M={m} threads={threads} dense {:.3} us compact {:.3} us ratio {:.3}",
        times[0][5],
        times[1][5],
        times[0][5] / times[1][5]
    );
}

fn main() {
    let mutate = std::env::args().any(|s| s == "--mutate");
    bench::<6>(mutate);
    bench::<20>(mutate);
    bench::<40>(mutate);
    bench::<48>(mutate);
}
