//! flow_period: a discretely self-similar solution is a function H(X) that the flow of `flow.rs` turns into -H after half
//! a period h. Newton's method on S pieces of the half period at once, in double-double, by multishoot's closed orbits.
//!
//!   flow_period solve IN OUT [key=value ...]    keys: pieces n0 nn nf jn wn wf x1 xs k rtol it fine d h dh freeze tol rounds
//!   flow_period track IN                        the rate of the field at the center along half a period
//!   flow_period grid key=value ...              the points of a grid (for starts written by other programs)
//!   flow_period constraint IN                   the residual of the field equation that the flow does not use
//!   flow_period lin IN                          the linearization against differences
//!   flow_period multicheck IN [cfl=5 rtol=1e-14] the module's step bound and exact derivatives on a state
//!
//! Controls, which must spoil a known period: mutate=edge (domain edges rounded to f64), mutate=field (the field's source
//! too large by 1e-6), mutate=radius (the spectral radius 4 times too small), and for lin and multicheck mutate=tangent.
mod flow;
mod grid;
mod multi;
use flow::{stage, tangent};
use grid::{f, Cache, Grid, Spec};
use multidouble::dd::DD;
use multidouble::native::DV;
use rayon::prelude::*;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::sync::Arc;
use std::time::Instant;

struct Sol {
    dim: DD,
    h: DD,
    sp: Spec,
    cache: Cache,
    g: Vec<Arc<Grid>>,
    u: Vec<Vec<DD>>,
}
static CFL: std::sync::OnceLock<f64> = std::sync::OnceLock::new();
type Rows = Vec<Vec<(usize, DD)>>;
fn carry(r: &Rows, u: &[DD], m1: usize) -> Vec<DD> {
    let mut o: Vec<DD> = r.iter().map(|w| w.iter().fold(multidouble::dd::DdAcc::zero(), |s, (i, c)| s.add_prod(u[*i], *c)).finish()).collect();
    o.extend_from_slice(&u[m1..]);
    o
}
struct Clock {
    zero: f64,
    t: Vec<(f64, f64)>,
}
impl Clock {
    /// ln(T/R) at the clock s: T/R = int_0^inf exp(-x) 2/g(s + x) dx, the integrand repeating after h
    fn scale(&self, s: f64, h: f64) -> f64 {
        let n = self.t.len();
        let w = |x: f64| {
            let y = (s + x).rem_euclid(h) / h * n as f64;
            let i = (y.floor() as usize).min(n - 1);
            let (a, b) = (self.t[i].1, self.t[(i + 1) % n].1);
            a + (b - a) * (y - i as f64)
        };
        let m = 4000;
        let e = h / m as f64;
        let sum: f64 = (0..=m).map(|i| w(i as f64 * e) * (-(i as f64) * e).exp() * if i == 0 || i == m { 0.5 } else { 1.0 }).sum();
        (sum * e / (1.0 - (-h).exp())).ln()
    }
}
/// a solution on the grid g with its core moved by d in ln X: x -> x + d m(x/c) from the cone (x = 0) inward, where m goes
/// from 0 at the cone to 1 at x = c as z^3 (10 - 15 z + 6 z^2)
fn moved(g: &Grid, old: &Grid, u: &[DD], d: f64, c: f64) -> Vec<DD> {
    let (t, r, e) = (g.sp.x1 / g.sp.xs, g.sp.xs / c, d / g.sp.xs);
    let sum = t + e.abs() * (10.0 * (r * t).abs().powi(3) + 15.0 * (r * t).powi(4) + 6.0 * (r * t).abs().powi(5));
    assert!(sum <= 0.8, "predict refused: the shifted series would diverge (sum of absolute terms {sum:.3} > 0.8 at c {c}, d {d})");
    let (d, c) = (f(d), f(c));
    let to = |x: DD| {
        let z = x / c;
        x + if z.hi >= 1.0 { d } else { d * z * z * z * (f(10.0) - f(15.0) * z + f(6.0) * z * z) }
    };
    let mut o: Vec<DD> = (0..g.m - 1).map(|i| if i == 0 { u[0] } else { old.eval(u, to(g.x[i].ln()).exp()) }).collect();
    // the series: H(q(z)) with q the map above in units of xs
    let (k, xs) = (g.sp.k, f(g.sp.xs));
    let mut q = vec![DD::ZERO; k + 1];
    let r = xs / c;
    q[1] = DD::ONE;
    for (i, a) in [(3, 10.0), (4, -15.0), (5, 6.0)] {
        q[i] = d / xs * f(a) * r.powi(i as i32);
    }
    let mut s = vec![DD::ZERO; k + 1];
    for b in u[old.m - 1..].iter().rev() {
        s = flow::conv(&s, &q);
        s[0] = s[0] + *b;
    }
    o.extend(s);
    o
}
impl Sol {
    fn s(&self) -> usize {
        self.g.len()
    }
    fn maps(&self) -> Vec<Rows> {
        (0..self.s()).map(|j| self.g[j].to(&self.g[(j + 1) % self.s()])).collect()
    }
    fn fit(&mut self, j: usize, fine: f64) -> usize {
        // the core's edge: the first point with |X dphi/dX| > 1/4; the first domain ends at `fine` times it
        let st = stage(&self.g[j], &self.u[j]);
        let g = &self.g[j];
        let c = (0..g.m).find(|i| (st.p[*i] * g.x[*i]).hi.abs() > 0.25).map_or(1.0, |i| g.x[i].hi);
        let lim = (c * fine).min(0.5).ln();
        (2..60).find(|i| self.sp.edge(*i).hi <= lim).unwrap()
    }
    fn regrid(&mut self, fine: f64) -> bool {
        let mut ch = false;
        for j in 0..self.s() {
            let n = self.fit(j, fine);
            if n > self.g[j].j || n + 1 < self.g[j].j {
                let g = self.cache.get(&self.sp, self.dim, n);
                self.u[j] = g.take(&self.g[j], &self.u[j]);
                self.g[j] = g;
                ch = true;
            }
        }
        ch
    }
    fn save(&self, path: &str) {
        let mut o = String::new();
        let sp = &self.sp;
        let _ = writeln!(o, "flow 1\n{:e} {:e}\n{:e} {:e} {}", self.dim.hi, self.dim.lo, self.h.hi, self.h.lo, self.s());
        let _ = writeln!(o, "{} {} {} {} {:e} {:e} {:e} {:e} {}", sp.n0, sp.nn, sp.nf, sp.jn, sp.wn, sp.wf, sp.x1, sp.xs, sp.k);
        for (g, u) in self.g.iter().zip(&self.u) {
            let _ = writeln!(o, "{} {}", g.j, g.mm);
            for v in u {
                let _ = writeln!(o, "{:e} {:e}", v.hi, v.lo);
            }
        }
        std::fs::write(path, o).unwrap();
    }
    fn load(path: &str) -> Sol {
        let s = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}"));
        let mut t = s.split_whitespace().skip(2).map(|v| v.parse::<f64>().unwrap());
        let mut x = || t.next().unwrap();
        let (dim, h, n) = (DD { hi: x(), lo: x() }, DD { hi: x(), lo: x() }, x() as usize);
        let sp = Spec { n0: x() as usize, nn: x() as usize, nf: x() as usize, jn: x() as usize, wn: x(), wf: x(), x1: x(), xs: x(), k: x() as usize };
        let mut c = Cache::default();
        let (mut g, mut u) = (Vec::new(), Vec::new());
        for _ in 0..n {
            let (j, mm) = (x() as usize, x() as usize);
            let q = c.get(&sp, dim, j);
            assert_eq!(q.mm, mm, "grid of the file");
            u.push((0..mm).map(|_| DD { hi: x(), lo: x() }).collect());
            g.push(q);
        }
        Sol { dim, h, sp, cache: c, g, u }
    }
    /// H at any clock s, from the piece before it
    fn at(&self, s: f64, rtol: f64) -> (Arc<Grid>, Vec<DD>) {
        let h = self.h.to_f64();
        let (k, q) = ((s / h).floor(), h / self.s() as f64);
        let t = s - k * h;
        let j = ((t / q + 1e-9).floor() as usize).min(self.s() - 1);
        let d = t - j as f64 * q;
        let u = if d > 1e-9 { multi::evolve(&self.g[j], &self.u[j], d, rtol).0 } else { self.u[j].clone() };
        (self.g[j].clone(), if k.rem_euclid(2.0) == 1.0 { u.iter().map(|v| -*v).collect() } else { u })
    }
    /// the clock at which the field's rate at the center goes through zero upward, as a share of h in [0, 2)
    fn reversal(&self) -> f64 {
        let (n, h) = (4 * self.s(), self.h.to_f64());
        let r = |s: f64| {
            let (g, u) = self.at(s, 1e-8);
            stage(&g, &u).p[0].hi
        };
        let v: Vec<f64> = (0..n).into_par_iter().map(|i| r(i as f64 * h / n as f64)).collect();
        let next = |i: usize| if i + 1 < n { v[i + 1] } else { -v[0] };
        let i = (0..n).find(|i| v[*i] * next(*i) <= 0.0).expect("no reversal at the center");
        let up = next(i) > v[i];
        let (mut a, mut b) = (i as f64 * h / n as f64, (i + 1) as f64 * h / n as f64);
        for _ in 0..30 {
            let c = (a + b) / 2.0;
            if (r(c) > 0.0) == up {
                b = c
            } else {
                a = c
            }
        }
        a / h + if up { 0.0 } else { 1.0 }
    }
    /// the reversal's clock and 2/g(cone) along the half period
    fn clock(&self) -> Clock {
        let (h, q) = (self.h.to_f64(), self.h.to_f64() / self.s() as f64);
        let t: Vec<Vec<(f64, f64)>> = (0..self.s())
            .into_par_iter()
            .map(|j| {
                let (mut y, mut o) = (self.u[j].clone(), Vec::new());
                for i in 0..8 {
                    o.push((j as f64 * q + i as f64 * q / 8.0, 2.0 / stage(&self.g[j], &y).g1.hi));
                    y = multi::evolve(&self.g[j], &y, q / 8.0, 1e-8).0;
                }
                o
            })
            .collect();
        Clock { zero: self.reversal() * h, t: t.concat() }
    }
    /// the same function on another grid and another number of pieces
    fn turn(&self, sp: Spec, dim: DD, h: DD, s: usize, fine: f64, rtol: f64) -> Sol {
        let (s0, t0) = (self.s(), self.h.to_f64());
        let at: Vec<(Arc<Grid>, Vec<DD>)> = (0..s)
            .into_par_iter()
            .map(|j| {
                let c = j as f64 / s as f64 * s0 as f64;
                let q = (c + 1e-9).floor() as usize;
                let g = self.g[q].clone();
                let u = if c - q as f64 > 1e-9 { multi::evolve(&g, &self.u[q], (c - q as f64) * t0 / s0 as f64, rtol).0 } else { self.u[q].clone() };
                (g, u)
            })
            .collect();
        let mut o = Sol { dim, h, sp, cache: Cache::default(), g: Vec::new(), u: Vec::new() };
        for (g, u) in &at {
            let c = o.cache.get(&sp, dim, 14);
            o.u.push(c.take(g, u));
            o.g.push(c);
        }
        for j in 0..s {
            let n = o.fit(j, fine);
            let g = o.cache.get(&sp, dim, n);
            o.u[j] = g.take(&at[j].0, &at[j].1);
            o.g[j] = g;
        }
        o
    }
}
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let kw: HashMap<&str, &str> = a.iter().filter_map(|s| s.split_once('=')).collect();
    let num = |k: &str, d: f64| kw.get(k).map_or(d, |v| v.parse().unwrap());
    let int = |k: &str, d: usize| kw.get(k).map_or(d, |v| v.parse().unwrap());
    CFL.set(num("cfl", 5.0)).unwrap();
    grid::MUTATE.set(kw.get("mutate").unwrap_or(&"").to_string()).unwrap();
    let spec = |s: Spec| Spec {
        n0: int("n0", s.n0),
        nn: int("nn", s.nn),
        nf: int("nf", s.nf),
        jn: int("jn", s.jn),
        wn: num("wn", s.wn),
        wf: num("wf", s.wf),
        x1: num("x1", s.x1),
        xs: num("xs", s.xs),
        k: int("k", s.k),
    };
    let base = Spec { n0: 20, nn: 24, nf: 18, jn: 4, wn: 0.3, wf: 0.4, x1: 0.2, xs: 0.4, k: 50 };
    match a[0].as_str() {
        "solve" => {
            let s = Sol::load(&a[1]);
            let dim = kw.get("d").map_or(s.dim, |d| DD::parse(d).unwrap() - f(2.0));
            let h = kw.get("h").map_or(s.h, |v| DD::parse(v).unwrap()) + f(num("dh", 0.0));
            let (sp, fine, rtol) = (spec(s.sp), num("fine", 0.45), num("rtol", 1e-14));
            let t = Instant::now();
            let mut p = s.turn(sp, dim, h, int("pieces", s.s()), fine, rtol);
            println!("{} D {} start period {} pieces {} {:?} rtol {rtol:e} cfl {} fine {fine} unknowns {:?}", a[1], (dim + f(2.0)).hi, (h * f(2.0)).to_sci(20), p.s(), sp, CFL.get().unwrap(), p.g.iter().map(|g| g.mm).collect::<Vec<_>>());
            let o = multi::Opts { rtol, stable: num("cfl", 5.0), hold: num("freeze", 1e-4), tol: num("tol", 1e-17), it: int("it", 10), fine, rounds: int("rounds", 6) };
            let ok = multi::solve(&mut p, &o);
            p.save(&a[2]);
            println!("{} D {} period {} {} {:.0} s", if ok { "SOLVED" } else { "NOT SOLVED" }, (dim + f(2.0)).hi, (p.h * f(2.0)).to_sci(24), a[2], t.elapsed().as_secs_f64());
            std::process::exit(!ok as i32);
        }
        "predict" => {
            // the polynomial in D through solved states (or, with d=, the line through two at a period p=)
            let s: Vec<Sol> = a[2..].iter().filter(|v| !v.contains('=')).map(|v| Sol::load(v)).collect();
            let (x, at): (Vec<DD>, DD) = match (kw.get("d"), kw.get("p")) {
                (Some(d), None) => (s.iter().map(|s| s.dim).collect(), DD::parse(d).unwrap() - f(2.0)),
                (None, Some(p)) => (s.iter().map(|s| s.h).collect(), DD::parse(p).unwrap() / f(2.0)),
                _ => panic!("predict OUT FILES d=D or p=PERIOD"),
            };
            let w: Vec<DD> = (0..x.len()).map(|i| (0..x.len()).filter(|j| *j != i).fold(DD::ONE, |c, j| c * (at - x[j]) / (x[i] - x[j]))).collect();
            let mut o = Sol::load(a[2..].iter().find(|v| !v.contains('=')).unwrap());
            let mix = |v: Vec<DD>| v.iter().zip(&w).fold(DD::ZERO, |s, (a, b)| s + *a * *b);
            o.h = mix(s.iter().map(|s| s.h).collect());
            o.dim = mix(s.iter().map(|s| s.dim).collect());
            o.cache = Cache::default();
            o.g.clear();
            o.u.clear();
            let (ht, np) = (o.h.to_f64(), s[0].s());
            let clocks: Vec<Clock> = s.iter().map(|s| s.clock()).collect();
            let share = clocks[0].zero / s[0].h.to_f64();
            for j in 0..np {
                // the same clock from the reversal, and the same place between the core and the cone
                let t = (j as f64 / np as f64 - share) * ht;
                let k = (t / ht + 0.5).floor();
                let t = t - k * ht;
                let q: Vec<_> = (0..s.len())
                    .into_par_iter()
                    .map(|i| {
                        let h = s[i].h.to_f64();
                        let c = clocks[i].zero + t + (h - ht) * 0.5 * (2.0 * t / ht).powi(3);
                        let (g, u) = s[i].at(c, 1e-13);
                        (g, u, clocks[i].scale(c, h))
                    })
                    .collect();
                let th = mix(q.iter().map(|q| f(q.2)).collect()).to_f64();
                let n = q.iter().map(|q| q.0.j).max().unwrap() + 1;
                let g = o.cache.get(&o.sp, o.dim, n);
                let sign = if k.rem_euclid(2.0) == 1.0 { -DD::ONE } else { DD::ONE };
                let us: Vec<Vec<DD>> = q.par_iter().map(|q| moved(&g, &q.0, &q.1, q.2 - th, th.min(num("cmin", -1.0)))).collect();
                o.u.push((0..g.mm).map(|i| mix(us.iter().map(|u| u[i]).collect()) * sign).collect());
                o.g.push(g);
            }
            println!("start at D {} period {}", (o.dim + f(2.0)).hi, (o.h * f(2.0)).to_sci(16));
            o.save(&a[1]);
        }
        "track" => {
            // clock s, R = exp(-s), dphi/dX at the center, du/ds R^-1 = 2/g1, q^2 on the cone, for each step
            let s = Sol::load(&a[1]);
            let q = s.h.to_f64() / s.s() as f64;
            for j in 0..s.s() {
                let (mut y, mut t) = (s.u[j].clone(), j as f64 * q);
                let (_, fr) = multi::evolve(&s.g[j], &y, q, num("rtol", 1e-12));
                for w in fr {
                    let st = stage(&s.g[j], &y);
                    let q2 = (s.dim - DD::ONE) * (st.gs1 / st.g1 - DD::ONE);
                    println!("{t:e} {:e} {:e} {:e}", st.p[0].hi, st.g1.hi, q2.hi);
                    y = multi::advance(&s.g[j], &y, f(w * q));
                    t += w * q;
                }
            }
        }
        "constraint" => {
            // the unused field equation: largest residual per domain (rows, from the cone inward) over all pieces, then at the seams
            let s = Sol::load(&a[1]);
            let r: Vec<Vec<(f64, f64)>> = s.g.par_iter().zip(&s.u).map(|(g, u)| flow::constraint(g, u)).collect();
            let edge: Vec<f64> = (0..60).map(|i| s.sp.edge(i).hi).collect();
            let mut top = vec![0.0f64; 62];
            for (x, v) in r.iter().flatten() {
                let i = if *x > edge[0] + 1e-12 { 0 } else { 1 + (0..59).find(|i| *x > edge[i + 1] - 1e-12).unwrap() };
                top[i] = top[i].max(v.abs());
            }
            let j = s.g.iter().map(|g| g.j).max().unwrap();
            println!("ln X  largest residual\nseries {:.1e}", top[0]);
            for i in 0..=j {
                println!("{:.1} to {:.1} {:.1e}", edge[i + 1], edge[i], top[i + 1]);
            }
            println!("largest over all {:.2e}, for ln X > -1.5 {:.2e}", top.iter().fold(0.0, |a: f64, v| a.max(*v)), (0..=j).filter(|i| *i == 0 || edge[*i] > -1.45).map(|i| top[i]).fold(0.0, f64::max));
        }
        "grid" => {
            let (sp, d) = (spec(base), DD::parse(kw["d"]).unwrap() - f(2.0));
            let g = Cache::default().get(&sp, d, int("j", 14));
            println!("{} {} {} {} {:e} {:e} {:e} {:e} {}\n{} {}", sp.n0, sp.nn, sp.nf, sp.jn, sp.wn, sp.wf, sp.x1, sp.xs, sp.k, g.j, g.mm);
            for x in &g.x[..g.m - 1] {
                println!("{:e}", x.hi);
            }
        }
        "multicheck" => std::process::exit(!multi::check(&Sol::load(&a[1]), num("cfl", 5.0), num("rtol", 1e-14)) as i32),
        "lin" => {
            let s = Sol::load(&a[1]);
            let (mut w1, mut w2) = (0.0f64, 0.0f64);
            for (g, u) in s.g.iter().zip(&s.u) {
                let v: Vec<DD> = (0..g.mm).map(|i| f(((i * 7919 + 13) % 101) as f64 / 101.0 - 0.5) * if i >= g.m - 1 { f(0.5f64.powi((i + 1 - g.m) as i32)) } else { DD::ONE }).collect();
                let at = |e: f64| stage(g, &u.iter().zip(&v).map(|(a, b)| *a + *b * f(e)).collect::<Vec<_>>()).out;
                let e = 1e-10;
                let (p, q, st) = (at(e), at(-e), stage(g, u));
                let z: Vec<DV> = v.iter().map(|v| DV::splat(*v)).collect();
                let mut o = vec![DV::zero(); g.mm];
                tangent(g, &st, &z, 1, &mut o);
                for i in 0..g.mm {
                    w1 = w1.max(((p[i] - q[i]) / f(2.0 * e) - o[i].lane(3)).hi.abs());
                    w2 = w2.max(o[i].lane(3).hi.abs());
                }
            }
            println!("largest difference {w1:.2e} of {w2:.2e}");
            std::process::exit((w1 > 1e-12 * w2) as i32);
        }
        c => panic!("unknown command {c}"),
    }
}
