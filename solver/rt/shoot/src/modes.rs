//! `rtshoot modes`: the modes exp(rate t) of a solved state, the zeros of the mode matrix's determinant. Our lambda, per
//! unit of tau, is 4 pi / Delta times the rate, and gamma = 1 / lambda for the growing mode of the first solution. The
//! determinant has poles too (solver/rt/rt_shoot_poles.py), and some zeros break the constraint, which the solver does not
//! impose (solver/rt/rt_shoot_modes.py kinds).
use super::{delta, layout, show, Opts, StateFile};
use crate::eqs::Rt;
use crate::stair;
use multishoot::mode::ModeMatrix;
use multishoot::{Double, Rate, Shooting, DD};
use multisolver::winding::{self, C64};
use rayon::prelude::*;
use std::f64::consts::{PI, TAU};
use std::time::Instant;

/// (ln|det|, arg det)
type LogDet = Result<(f64, f64), String>;

fn rate(l: C64) -> Rate {
    Rate::new(DD::from_f64(l.0), DD::from_f64(l.1))
}

fn list(o: &Opts, k: &str) -> Result<Vec<f64>, String> {
    let one = |v: &str| v.parse::<f64>().map_err(|e| format!("--{k}: {e}"));
    o.kw.get(k).map_or(Ok(vec![]), |v| v.split(',').map(one).collect())
}

fn value<T: std::str::FromStr<Err: std::fmt::Display>>(o: &Opts, k: &str, default: T) -> Result<T, String> {
    o.kw.get(k).map_or(Ok(default), |v| v.parse().map_err(|e| format!("--{k}: {e}")))
}

/// The largest |det / det' - 1| that --scan and --box accept, det' the determinant with a coarser plan of the steps
const AGREE: f64 = 0.5;

fn agreement(worst: f64) -> String {
    let end = if worst < AGREE { "" } else { ": NOT SETTLED, take a smaller --plan_tol" };
    format!("ratio to a coarser plan within {worst:.1e} of 1{end}")
}

/// The mode matrix of a state as a function of the rate
struct Modes<const B: usize> {
    sh: Shooting<Rt<B>, B>,
    /// the same with a coarser plan of the steps: --coarse, or a tolerance 1e4 times larger at 5/6 of the order, since the
    /// tolerance alone can leave the steps as they are
    coarse: Shooting<Rt<B>, B>,
    z: Vec<Vec<f64>>,
    m: usize,
    /// our lambda over the rate
    per_tau: f64,
    /// --poly: the matrix interpolated between real rates, and for --scan and --box the coarser plan's too
    poly: Vec<stair::Interpolant>,
    /// --lu=dense: multidouble's elimination of the whole matrix, a check of the staircase's
    dense: bool,
}

pub fn modes<const B: usize>(s: &StateFile, o: &Opts) -> Result<bool, String> {
    if s.w {
        return Err("modes: a state in W and eps: convert it with --vars=w".into());
    }
    if o.kw.contains_key("vectors") && o.kw.contains_key("beyn") {
        return Err("--vectors and --beyn both write --out: one at a time".into());
    }
    // a plan bounds the last Taylor terms of the state, and at some states 1e-30 leaves too much of a perturbation's
    let mut plan = o.clone();
    if !o.kw.contains_key("kt") {
        plan.kt = 60;
    }
    if !o.kw.contains_key("plan_tol") {
        plan.plan_tol = 1e-38;
    }
    let sh = layout::<B>(s, &plan)?;
    let fine = (plan.kt, plan.plan_tol);
    (plan.kt, plan.plan_tol) = match &list(o, "coarse")?[..] {
        [] => (fine.0 * 5 / 6, fine.1 * 1e4),
        &[order, tol] => (order as usize, tol),
        _ => return Err("--coarse=order,tolerance".into()),
    };
    let coarse = layout::<B>(s, &plan)?;
    let z = s.parts(2);
    println!("modes: D {} M {} mu {:.16} Delta {}", s.d.hi, s.m, z[0][sh.off_global()], show(delta(s)));
    let dense = o.kw.get("lu").is_some_and(|v| v == "dense");
    let mut a = Modes { sh, coarse, z, m: s.m, per_tau: 2.0 * TAU / delta(s).hi, poly: vec![], dense };
    if ["scan", "box", "beyn"].iter().any(|k| o.kw.contains_key(*k)) {
        let steps = |sh: &Shooting<Rt<B>, B>| sh.segs.iter().map(|s| s.len() - 1).sum::<usize>();
        let (n, k) = (steps(&a.sh), steps(&a.coarse));
        println!("  plans: order {} at {:.0e}, {n} steps; the coarser, order {} at {:.0e}, {k} steps", fine.0, fine.1, plan.kt, plan.plan_tol);
        if (fine.0, n) == (plan.kt, k) {
            println!("  the two plans are the same: NOT SETTLED, the ratio would compare nothing");
            return Ok(false);
        }
    }
    a.interpolate(o)?;
    let mut ok = a.scan(o)?;
    ok &= a.zeros(o)?;
    a.vectors(o)?;
    ok &= a.ellipse(o)?;
    ok &= a.count(o)?;
    Ok(ok)
}

impl<const B: usize> Modes<B> {
    fn exact(&self, l: C64, par: bool) -> Result<ModeMatrix, String> {
        self.matrix(&self.sh, l, par)
    }

    fn matrix(&self, sh: &Shooting<Rt<B>, B>, l: C64, par: bool) -> Result<ModeMatrix, String> {
        let z: Vec<&[f64]> = self.z.iter().map(|v| &v[..]).collect();
        if l.1 != 0.0 {
            return sh.mode_matrix(&z, rate(l), par);
        }
        // the same real part in half the time
        let (re, ld) = sh.mode_matrix_real::<Double>(&z, DD::from_f64(l.0), par)?;
        let im = vec![vec![0.0; re[0].len()]; 2];
        Ok(ModeMatrix { n: sh.off_global(), ld, re, im })
    }

    fn logdet(&self, l: C64, par: bool) -> LogDet {
        if self.dense {
            return stair::whole_logdet(self.exact(l, par)?, par);
        }
        self.logdet_of(0, l, par)
    }

    /// Of the plan k, 1 for the coarser one
    fn logdet_of(&self, k: usize, l: C64, par: bool) -> LogDet {
        let m = match self.poly.get(k) {
            Some(p) => {
                let (a, b) = p.span;
                let w = 0.1 * (b - a);
                if !(a - w..=b + w).contains(&l.0) || l.1.abs() > 0.6 {
                    return Err(format!("rate {} {:+}i is outside --span", l.0, l.1));
                }
                p.at(l, par)
            }
            None => self.matrix([&self.sh, &self.coarse][k], l, par)?,
        };
        stair::logdet(m, par)
    }

    /// The rates side by side while there are enough for the threads, then one by one in parallel
    fn each<T: Send>(rates: &[C64], f: impl Fn(C64, bool) -> T + Sync) -> Vec<T> {
        let nt = rayon::current_num_threads();
        let (many, few) = rates.split_at(rates.len() / nt * nt);
        let mut v: Vec<T> = many.par_iter().with_max_len(1).map(|&l| f(l, false)).collect();
        v.extend(few.iter().map(|&l| f(l, true)));
        v
    }

    fn logdets(&self, rates: &[C64]) -> Vec<LogDet> {
        Self::each(rates, |l, par| self.logdet(l, par))
    }

    /// The determinants, and in `worst` the largest |det / det' - 1| so far, det' that of the coarser plan. It compares two
    /// plans and bounds no error
    fn compared(&self, rates: &[C64], worst: &mut f64) -> Vec<LogDet> {
        let fine = self.logdets(rates);
        let coarse = Self::each(rates, |l, par| self.logdet_of(1, l, par));
        let with = |(v, w): (LogDet, LogDet)| {
            let (v, w) = (v?, w?);
            let (a, g) = ((v.0 - w.0).exp(), v.1 - w.1);
            let r = (a * g.cos() - 1.0).hypot(a * g.sin());
            if r.is_nan() || r > *worst {
                *worst = r;
            }
            Ok(v)
        };
        fine.into_iter().zip(coarse).map(with).collect()
    }

    /// --poly=N --span=a,b: the matrix from its values at N real rates of the span, checked against the matrix itself
    fn interpolate(&mut self, o: &Opts) -> Result<(), String> {
        let points = value(o, "poly", 0)?;
        if points == 0 {
            return Ok(());
        }
        let &[a, b] = &list(o, "span")?[..] else { return Err("--poly needs --span=a,b".into()) };
        let w = b - a;
        let tests = [(a + 0.93 * w, w.min(0.55)), (a, (w / 2.0).min(0.3)), (b, 0.0)];
        // one is enough on a short span, for a rate that is known to a few digits
        let tests = &tests[..if w < 0.2 { 1 } else { 3 }];
        let bar = value(o, "poly_bar", 1e-6)?;
        let plans = if o.kw.contains_key("scan") || o.kw.contains_key("box") { 2 } else { 1 };
        for (sh, name) in [(&self.sh, ""), (&self.coarse, " of the coarser plan")].into_iter().take(plans) {
            let t = Instant::now();
            let z: Vec<&[f64]> = self.z.iter().map(|v| &v[..]).collect();
            let real = |x: f64| sh.mode_matrix_real::<Double>(&z, DD::from_f64(x), true);
            let p = stair::Interpolant::new(sh.off_global(), points, (a, b), real)?;
            let mut worst = 0f64;
            for &l in tests {
                let (v, w) = (stair::logdet(p.at(l, true), true)?, stair::logdet(self.matrix(sh, l, true)?, true)?);
                worst = worst.max((v.0 - w.0).hypot((v.1 - w.1 + PI).rem_euclid(TAU) - PI));
            }
            println!("  {points} matrices{name} on {a}..{b}: ln det within {worst:.1e} at {} other rates; {:.0} s", tests.len(), t.elapsed().as_secs_f64());
            if !(worst <= bar) {
                return Err(format!("--poly={points}: {worst:.1e} is over {bar:.0e}, so take more points"));
            }
            self.poly.push(p);
        }
        Ok(())
    }

    /// --scan=a,b,n: the determinant at n real rates; it is real there, and changes its sign at a simple zero
    fn scan(&self, o: &Opts) -> Result<bool, String> {
        let v = list(o, "scan")?;
        if v.is_empty() {
            return Ok(true);
        }
        let &[a, b, n] = &v[..] else { return Err("--scan=a,b,n".into()) };
        let t = Instant::now();
        let rates: Vec<C64> = (0..n as usize).map(|i| (a + (b - a) * i as f64 / (n - 1.0).max(1.0), 0.0)).collect();
        let mut worst = 0.0;
        for (l, v) in rates.iter().zip(self.compared(&rates, &mut worst)) {
            let (ln, arg) = v?;
            println!("  scan {} ln|det| {ln:.9} sign {}", l.0, if arg.abs() < PI / 2.0 { "+" } else { "-" });
        }
        println!("  {} values, {:.1} s, {}", rates.len(), t.elapsed().as_secs_f64(), agreement(worst));
        Ok(worst < AGREE)
    }

    /// The slope of ln|det| in the rate. The determinant grows like e^(c rate), c in the hundreds; e^(-c rate) has no
    /// zeros, so dividing by it moves none
    fn slope(&self, r: f64, h: f64) -> Result<f64, String> {
        let v = self.logdets(&[(r - h, 0.0), (r + h, 0.0)]);
        Ok((v[1].clone()?.0 - v[0].clone()?.0) / (2.0 * h))
    }

    /// --rates=r,r:i,...: a zero from each rate r + i im, by Muller's method
    fn zeros(&self, o: &Opts) -> Result<bool, String> {
        let tol = value(o, "tol", 1e-10)?;
        let mut ok = true;
        for start in o.kw.get("rates").iter().flat_map(|v| v.split(',')) {
            let num = |v: &str| v.parse::<f64>().map_err(|e| format!("--rates: {e}"));
            let (r, i) = match start.split_once(':') {
                Some((a, b)) => (num(a)?, num(b)?),
                None => (num(start)?, 0.0),
            };
            let t = Instant::now();
            let c = self.slope(r, self.poly.first().map_or(0.1, |p| 0.2 * (p.span.1 - p.span.0)))?;
            let f = |l: C64| self.logdet(l, true).map(|(a, g)| (a - c * (l.0 - r), g - c * (l.1 - i)));
            match winding::muller(f, (r, i), 1e-3, tol, 30) {
                Ok((a, b)) => {
                    let (la, lb) = (a * self.per_tau, b * self.per_tau);
                    // how far below its value 1e-3 away the determinant is at the zero
                    let v = self.logdets(&[(a, b), (a + 1e-3, b), (a - 1e-3, b)]);
                    let drop = v[0].clone()?.0 - 0.5 * (v[1].clone()?.0 + v[2].clone()?.0);
                    println!(
                        "  from {start}: rate {a:.16} {b:+.16}i, lambda {la:.15} {lb:+.15}i, 1/lambda {:.15}, det {:.1e}; {:.0} s",
                        1.0 / la,
                        drop.exp(),
                        t.elapsed().as_secs_f64()
                    );
                }
                Err(e) => {
                    println!("  from {start}: {e}");
                    ok = false;
                }
            }
        }
        Ok(ok)
    }

    /// A Newton step in the rate l and the vector v together: u = M^-1 M' v becomes the vector, and the rate falls by
    /// v_j / u_j, j the place of v's largest entry
    fn refined(&self, l: C64, v: &[C64]) -> Result<(C64, Vec<C64>, f64), String> {
        let h = 1e-6;
        let up = stair::product(&self.exact((l.0 + h, l.1), true)?, v).0;
        let dn = stair::product(&self.exact((l.0 - h, l.1), true)?, v).0;
        let slope = |part: fn(&(DD, DD)) -> DD| up.iter().zip(&dn).map(|(a, b)| (part(a) - part(b)).hi / (2.0 * h)).collect();
        let x = stair::solve(self.exact(l, true)?, &[slope(|v| v.0), slope(|v| v.1)], true)?;
        let u: Vec<C64> = (0..v.len()).map(|i| (x[0].0[i] - x[1].1[i], x[0].1[i] + x[1].0[i])).collect();
        let j = (0..v.len()).max_by(|&a, &b| v[a].0.hypot(v[a].1).total_cmp(&v[b].0.hypot(v[b].1))).unwrap();
        let div = |a: C64, b: C64| {
            let s = b.0 * b.0 + b.1 * b.1;
            ((a.0 * b.0 + a.1 * b.1) / s, (a.1 * b.0 - a.0 * b.1) / s)
        };
        let (d, top) = (div(v[j], u[j]), u[j]);
        Ok(((l.0 - d.0, l.1 - d.1), u.into_iter().map(|a| div(a, top)).collect(), d.0.hypot(d.1)))
    }

    /// The real rate where |M v| is smallest for the real vector v, by the secant rule from l, and |M v| / |M' v| there: how
    /// far, as a rate, v is from a mode. It forms products M v only, one per step
    fn best_rate(&self, l: f64, v: &[f64], tol: f64) -> Result<(f64, f64, usize), String> {
        let z: Vec<&[f64]> = self.z.iter().map(|v| &v[..]).collect();
        let mut v = [v.to_vec(), vec![]];
        v.iter_mut().for_each(|v| v.resize(self.sh.len(), 0.0));
        let at = |l: f64| self.sh.mode_jvp::<Double>(&z, &[&v[0], &v[1]], DD::from_f64(l), true);
        let (mut a, mut b) = (l, l + 1e-3);
        let (mut ra, mut n) = (at(a)?, 1);
        loop {
            let rb = at(b)?;
            n += 1;
            let slope: Vec<f64> = rb.iter().zip(&ra).map(|(&x, &y)| (x - y).hi / (b - a)).collect();
            let (r, s): (Vec<f64>, f64) = (rb.iter().map(|x| x.hi).collect(), super::dot(&slope, &slope));
            let step = super::dot(&slope, &r) / s;
            if step.abs() <= tol {
                return Ok((b - step, (super::dot(&r, &r) / s).sqrt(), n));
            }
            if !step.is_finite() || n >= 20 {
                return Err(format!("no best rate in {n} products, the last step {step:.1e}: try --refine=2"));
            }
            (a, b, ra) = (b, b - step, rb);
        }
    }

    /// --vectors=FILE: k and n as u64, then k times a rate and a vector, each by real and imaginary parts. With --refine=N
    /// it takes N Newton steps, prints |M v| over |M| |v| and writes the results to --out. Without it, the best rate of each
    /// real vector
    fn vectors(&self, o: &Opts) -> Result<(), String> {
        let Some(path) = o.kw.get("vectors") else { return Ok(()) };
        let b = std::fs::read(path).map_err(|e| format!("{path}: {e}"))?;
        if b.len() < 16 || b.len() % 8 != 0 {
            return Err(format!("{path}: {} bytes are not a file of vectors", b.len()));
        }
        let word: Vec<u64> = b.chunks_exact(8).map(|c| u64::from_le_bytes(c.try_into().unwrap())).collect();
        let (k, n) = (word[0] as usize, word[1] as usize);
        if n != self.sh.off_global() || word.len() != 2 + k * (2 + 2 * n) {
            return Err(format!("{path}: {k} vectors of {n}, not of {}", self.sh.off_global()));
        }
        let steps: usize = value(o, "refine", 0)?;
        let mut bytes: Vec<u8> = b[..16].to_vec();
        for (q, w) in word[2..].chunks_exact(2 + 2 * n).enumerate() {
            let t = Instant::now();
            let w: Vec<f64> = w.iter().map(|&x| f64::from_bits(x)).collect();
            let top = |v: &[f64]| v.iter().fold(0f64, |a, x| a.max(x.abs()));
            // real up to rounding
            if steps == 0 && w[1].abs() < 1e-14 && top(&w[2 + n..]) < 1e-14 * top(&w[2..2 + n]) {
                let (l, left, products) = self.best_rate(w[0], &w[2..2 + n], value(o, "tol", 1e-10)?)?;
                let la = l * self.per_tau;
                println!("  vector {q}: best rate {l:.16}, lambda {la:.15}, 1/lambda {:.15}, |M v| / |M' v| {left:.1e}; {products} products, {:.0} s", 1.0 / la, t.elapsed().as_secs_f64());
                continue;
            }
            let (mut l, mut v, mut last) = ((w[0], w[1]), w[2..2 + n].iter().copied().zip(w[2 + n..].iter().copied()).collect::<Vec<C64>>(), 0.0);
            for _ in 0..steps {
                (l, v, last) = self.refined(l, &v)?;
            }
            let (r, size) = stair::product(&self.exact(l, true)?, &v);
            let worst = |r: &[(DD, DD)]| r.iter().map(|v| v.0.hi.hypot(v.1.hi)).fold(0.0, f64::max) / size;
            // by the rows of each segment's mismatch, the light cone's last: a pole of M sits in those alone
            let part: Vec<String> = r.chunks(7 * self.m).map(|c| format!("{:.1e}", worst(c))).collect();
            let (la, lb) = (l.0 * self.per_tau, l.1 * self.per_tau);
            println!(
                "  vector {q}: rate {:.16} {:+.16}i, lambda {la:.15} {lb:+.15}i, 1/lambda {:.15}, last step {last:.1e}, |M v| / |M| |v| {:.1e}; {:.0} s",
                l.0,
                l.1,
                1.0 / la,
                worst(&r),
                t.elapsed().as_secs_f64()
            );
            println!("    by segment: {}", part.join(" "));
            let parts = [l.0, l.1].into_iter().chain(v.iter().map(|a| a.0)).chain(v.iter().map(|a| a.1));
            bytes.extend(parts.flat_map(f64::to_le_bytes));
        }
        match o.kw.get("out") {
            Some(out) if steps > 0 => std::fs::write(out, bytes).map_err(|e| format!("{out}: {e}")),
            Some(_) => Err("--out of --vectors needs --refine".into()),
            None => Ok(()),
        }
    }

    /// --beyn=re,im,a,b,n,k: M^-1 V at n points of the ellipse about re + i im with half-axes a and b, V k fixed columns, to
    /// the file --out: n rows, k, points as u64, then per point the rate and the k solutions, each by real and imaginary
    /// parts (Beyn, arXiv:1003.1580). It prints the determinants there, which --beyn with k = 0 does alone
    fn ellipse(&self, o: &Opts) -> Result<bool, String> {
        let e = list(o, "beyn")?;
        if e.is_empty() {
            return Ok(true);
        }
        let &[cr, ci, a, b, points, k] = &e[..] else { return Err("--beyn=re,im,a,b,points,columns".into()) };
        let t = Instant::now();
        let n = self.sh.off_global();
        // splitmix64, as numbers in -1..1
        let mut seed = 1u64;
        let mut next = || {
            seed = seed.wrapping_add(0x9e3779b97f4a7c15);
            let z = (seed ^ (seed >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
            let z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
            ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 52) as f64 - 1.0
        };
        let v: Vec<Vec<f64>> = (0..k as usize).map(|_| (0..n).map(|_| next()).collect()).collect();
        let at = |q: usize| {
            let th = TAU * (q as f64 + 0.5) / points;
            (cr + a * th.cos(), ci + b * th.sin())
        };
        let rates: Vec<C64> = (0..points as usize).map(at).collect();
        // about a real rate the lower half has the conjugate values
        let upper: Vec<C64> = rates.iter().copied().filter(|l| ci != 0.0 || l.1 >= 0.0).collect();
        let mut worst = 0.0;
        for (l, v) in upper.iter().zip(self.compared(&upper, &mut worst)) {
            let (ln, arg) = v?;
            println!("  at {} {:+}i ln|det| {ln:.9} arg {arg:.9}", l.0, l.1);
        }
        println!("  {} values, {:.0} s, {}", upper.len(), t.elapsed().as_secs_f64(), agreement(worst));
        if v.is_empty() {
            return Ok(worst < AGREE);
        }
        let out = o.kw.get("out").ok_or("--beyn needs --out=FILE")?;
        let x = Self::each(&rates, |l, par| stair::solve(self.exact(l, par)?, &v, par));
        let mut bytes: Vec<u8> = [n, v.len(), rates.len()].iter().flat_map(|&v| (v as u64).to_le_bytes()).collect();
        for (l, x) in rates.iter().zip(x) {
            let parts = [l.0, l.1].into_iter().chain(x?.into_iter().flat_map(|(a, b)| a.into_iter().chain(b)));
            bytes.extend(parts.flat_map(f64::to_le_bytes));
        }
        std::fs::write(out, bytes).map_err(|e| format!("{out}: {e}"))?;
        println!("  ellipse about {cr} {ci:+}i, half-axes {a}, {b}: {} points, {} columns; {:.0} s", rates.len(), v.len(), t.elapsed().as_secs_f64());
        Ok(worst < AGREE)
    }

    /// --box=re0,re1,im0,im1: the zeros less the poles in a rectangle, by the argument principle
    fn count(&self, o: &Opts) -> Result<bool, String> {
        let b = list(o, "box")?;
        if b.is_empty() {
            return Ok(true);
        }
        let &[r0, r1, i0, i1] = &b[..] else { return Err("--box=re0,re1,im0,im1".into()) };
        let t = Instant::now();
        // e^(-p(rate)), p a polynomial with real coefficients fitted to ln|det M| on the boundary, has no zeros or poles
        let deg: usize = value(o, "trend", 6)?;
        let (mid, rad) = ((r0 + r1) / 2.0, (0.5 * (r1 - r0)).hypot(i0.abs().max(i1.abs())));
        let powers = |l: C64| -> Vec<C64> {
            let u = ((l.0 - mid) / rad, l.1 / rad);
            std::iter::successors(Some((1.0, 0.0)), |w: &C64| Some((w.0 * u.0 - w.1 * u.1, w.0 * u.1 + w.1 * u.0))).take(deg + 1).collect()
        };
        let (n, w, h) = (4 * (deg + 1), r1 - r0, i1 - i0);
        let edge = |k: usize| match (k as f64 + 0.5) / n as f64 * 2.0 * (w + h) {
            d if d < w => (r0 + d, i0),
            d if d < w + h => (r1, i0 + d - w),
            d if d < 2.0 * w + h => (r1 - (d - w - h), i1),
            d => (r0, i1 - (d - 2.0 * w - h)),
        };
        let pts: Vec<C64> = (0..n).map(edge).collect();
        let mut worst = 0.0;
        let vals: Vec<f64> = self.compared(&pts, &mut worst).into_iter().map(|v| v.map(|v| v.0)).collect::<Result<_, _>>()?;
        let rows: Vec<Vec<f64>> = pts.iter().map(|&l| powers(l).iter().map(|v| v.0).collect()).collect();
        let c = least_squares(&rows, vals.clone());
        let left = rows.iter().zip(&vals).map(|(r, v)| (v - r.iter().zip(&c).map(|(a, b)| a * b).sum::<f64>()).abs()).fold(0.0, f64::max);
        println!("  trend of degree {deg}: ln|det| leaves at most {left:.2} of it; {:.0} s", t.elapsed().as_secs_f64());
        let f = |ls: &[C64]| -> Vec<LogDet> {
            let less = |(v, &l): (LogDet, &C64)| {
                let (a, b) = powers(l).iter().zip(&c).fold((0.0, 0.0), |s, (p, c)| (s.0 + p.0 * c, s.1 + p.1 * c));
                v.map(|(x, g)| (x - a, g - b))
            };
            self.compared(ls, &mut worst).into_iter().zip(ls).map(less).collect()
        };
        let opts = winding::WindOpts { h0: 0.1, ..Default::default() };
        let w = winding::winding_batch(f, &[(r0, i0), (r1, i0), (r1, i1), (r0, i1)], &opts)?;
        let (m, ok) = (w.moment(), w.resolved && worst < AGREE);
        println!(
            "  box {r0}..{r1} + ({i0}..{i1})i: {} zeros less poles ({:.6} turns, {}), their sum {:.6} {:+.6}i; {} values, {:.0} s, {}",
            w.count(),
            w.turns,
            if ok { "resolved" } else { "NOT resolved" },
            m.0,
            m.1,
            w.evals,
            t.elapsed().as_secs_f64(),
            agreement(worst)
        );
        Ok(ok)
    }
}

/// The least-squares solution of a small full-rank system, by Gram-Schmidt twice
fn least_squares(rows: &[Vec<f64>], mut y: Vec<f64>) -> Vec<f64> {
    let n = rows[0].len();
    let mut q: Vec<Vec<f64>> = (0..n).map(|j| rows.iter().map(|r| r[j]).collect()).collect();
    let (mut r, mut c) = (vec![vec![0.0; n]; n], vec![0.0; n]);
    for j in 0..n {
        for _ in 0..2 {
            for i in 0..j {
                let d = super::dot(&q[i], &q[j]);
                r[i][j] += d;
                let (a, b) = q.split_at_mut(j);
                b[0].iter_mut().zip(&a[i]).for_each(|(x, v)| *x -= d * v);
            }
        }
        r[j][j] = super::dot(&q[j], &q[j]).sqrt();
        q[j].iter_mut().for_each(|x| *x /= r[j][j]);
        c[j] = super::dot(&q[j], &y);
        y.iter_mut().zip(&q[j]).for_each(|(x, v)| *x -= c[j] * v);
    }
    for j in (0..n).rev() {
        c[j] /= r[j][j];
        for i in 0..j {
            c[i] -= r[i][j] * c[j];
        }
    }
    c
}

/// `rtshoot jac`: the Jacobian at a state, rounded to f64: n, then n^2 little-endian values by columns
pub fn jacobian<const B: usize>(s: &StateFile, out: &str, o: &Opts) -> Result<(), String> {
    let sh = layout::<B>(s, o)?;
    let z = s.parts(2);
    let z: Vec<&[f64]> = z.iter().map(|v| &v[..]).collect();
    let (j, ld) = sh.jacobian::<Double>(&z, true)?;
    let n = sh.len();
    let columns = j[0].chunks(ld).take(n).flat_map(|c| &c[..n]);
    let b: Vec<u8> = (n as u64).to_le_bytes().into_iter().chain(columns.flat_map(|x| x.to_le_bytes())).collect();
    std::fs::write(out, b).map_err(|e| format!("{out}: {e}"))
}
