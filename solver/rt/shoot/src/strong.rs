//! Newton's method without the weak directions: at each step the right singular directions of J whose singular value is
//! below --cut are left out, and the equations are solved by least squares in the others (a truncated singular value
//! decomposition: P. C. Hansen, BIT 27 (1987) 534). What F has along their left directions stays as a residual, printed
//! as |F|. The unknowns along them keep the start's values. --cut takes a falling list: each stage starts from the
//! solution of the one before, whose error is then only along the directions that come in.
//!
//! The directions are waves focused into the centre (notes/RT_LARGE_D.md): a unit change moves F by less than the cut.
use super::*;
use crate::galerkin::{top, Galerkin};
use multidouble::precision::TransposeSolve;
use multisolver::subspace::Factors;
use rayon::prelude::*;

type Vecs<P> = Vec<Vec<<P as Precision<Native>>::Scalar>>;

fn dot<P: Precision<Native>>(a: &[P::Scalar], b: &[P::Scalar]) -> P::Scalar {
    P::dot(a.iter().copied().zip(b.iter().copied()))
}

fn of<P: Precision<Native>>(x: f64) -> P::Scalar {
    P::from_dd(DD::from_f64(x))
}

fn hi<P: Precision<Native>>(x: P::Scalar) -> f64 {
    P::to_dd(x).hi
}

fn max<P: Precision<Native>>(v: &[P::Scalar]) -> f64 {
    v.iter().map(|&x| hi::<P>(x).abs()).fold(0.0, |a, b| if b.is_nan() || a.is_nan() { f64::NAN } else { a.max(b) })
}

/// x + c y
fn add<P: Precision<Native>>(x: &mut [P::Scalar], c: P::Scalar, y: &[P::Scalar]) {
    x.iter_mut().zip(y).for_each(|(a, &b)| *a = *a + c * b);
}

/// 1 / sqrt(a), by Newton's steps
fn rsqrt<P: Precision<Native>>(a: P::Scalar) -> P::Scalar {
    let mut x = of::<P>(1.0 / hi::<P>(a).sqrt());
    for _ in 0..3 {
        x = x + x * (P::ONE - a * x * x) * of::<P>(0.5);
    }
    x
}

/// the columns made orthonormal, by Gram-Schmidt twice
fn orthonormal<P: Precision<Native>>(v: &mut Vecs<P>) {
    for _ in 0..2 {
        for j in 0..v.len() {
            let (head, tail) = v.split_at_mut(j + 1);
            let q = &mut head[j];
            let s = rsqrt::<P>(dot::<P>(q, q));
            q.iter_mut().for_each(|x| *x = *x * s);
            tail.par_iter_mut().for_each(|x| {
                let c = dot::<P>(q, x);
                add::<P>(x, -c, q);
            });
        }
    }
}

/// x minus its components along the orthonormal columns
fn remove<P: Precision<Native>>(x: &mut [P::Scalar], q: &[Vec<P::Scalar>]) {
    for _ in 0..2 {
        for v in q {
            let c = dot::<P>(v, x);
            add::<P>(x, -c, v);
        }
    }
}

/// Rotations of v that make the columns a orthogonal (the one-sided Jacobi method: M. R. Hestenes, J. SIAM 6 (1958) 51)
fn rotate<P: Precision<Native>>(a: &mut Vecs<P>, v: &mut Vecs<P>) {
    let w = a.len();
    for _ in 0..30 {
        let mut off = 0.0f64;
        for i in 0..w {
            for j in i + 1..w {
                let near = |x: &[P::Scalar], y: &[P::Scalar]| x.iter().zip(y).map(|(&x, &y)| hi::<P>(x) * hi::<P>(y)).sum::<f64>();
                let (x, y, r) = (near(&a[i], &a[i]), near(&a[j], &a[j]), near(&a[i], &a[j]));
                if r.abs() < 1e-13 * (x * y).sqrt() {
                    continue;
                }
                let (p, q, r) = (dot::<P>(&a[i], &a[i]), dot::<P>(&a[j], &a[j]), dot::<P>(&a[i], &a[j]));
                let (p, q, r) = (hi::<P>(p), hi::<P>(q), hi::<P>(r));
                let rel = r.abs() / (p.sqrt() * q.sqrt());
                if !(rel > 1e-12) {
                    continue;
                }
                off = off.max(rel);
                let z = (q - p) / (2.0 * r);
                let t = z.signum() / (z.abs() + (1.0 + z * z).sqrt());
                let t = of::<P>(t);
                let c = rsqrt::<P>(P::ONE + t * t);
                let s = c * t;
                for m in [&mut *a, &mut *v] {
                    let (x, y) = m.split_at_mut(j);
                    for (g, h) in x[i].iter_mut().zip(y[0].iter_mut()) {
                        (*g, *h) = (c * *g - s * *h, s * *g + c * *h);
                    }
                }
            }
        }
        if off < 1e-10 {
            break;
        }
    }
}

/// The right directions followed, the matching left ones and their singular values, ascending. v is the subspace carried
/// from step to step.
fn weak<P: TransposeSolve<Native>>(f: &Factors<P>, v: &mut Vecs<P>, sweeps: usize) -> (Vecs<P>, Vecs<P>, Vec<f64>) {
    let mut a: Vecs<P> = vec![];
    for i in 0..=sweeps {
        orthonormal::<P>(v);
        a = v.par_iter().map(|x| f.solve_t(x)).collect();
        if i < sweeps {
            orthonormal::<P>(&mut a);
            *v = a.par_iter().map(|x| f.solve(x)).collect();
        }
    }
    rotate::<P>(&mut a, v);
    let mut s: Vec<(f64, usize)> = a.iter().enumerate().map(|(i, x)| (1.0 / hi::<P>(dot::<P>(x, x)).sqrt(), i)).collect();
    s.sort_by(|x, y| x.0.total_cmp(&y.0));
    let sorted = |m: &Vecs<P>| {
        let mut q: Vecs<P> = s.iter().map(|x| m[x.1].clone()).collect();
        orthonormal::<P>(&mut q);
        q
    };
    (sorted(v), sorted(&a), s.iter().map(|x| x.0).collect())
}

/// mu's direction left out with the weak ones, the control of the cut
pub const MUT_STRONG: u8 = 5;
/// the constraint's size at the changed state in --dirs, not its change
pub const MUT_DCON: u8 = 6;

/// Newton's method without the weak directions, once per value of --cut, each from the last one's solution.
/// Options: --weak=n directions followed (all those below the cut must be among them), --sweeps=n of inverse iteration,
/// --perturb=e random changes up to e of every coefficient of the start, --stage=PATH the state after each stage. A stage
/// ends when a step is below --tol, or --last with nothing left out (or the rounding's share of it); one that would bring no
/// direction in is passed over. A last cut above the others takes out the residual they leave; the directions left out are then
/// those of the lowest cut.
/// --dirs=PATH writes the directions followed at the solution: the singular value s, whether it is left out, the state's
/// component along it, what a unit change moves Delta by, the residual r on its left side, the step -r / s it would ask for,
/// Delta's change with that, how much a unit change breaks the constraint, and its largest unknowns.
/// --chord=s starts a stage, and writes --dirs, with the Jacobian of the step before, and forms a new one only when that does not
/// end it, and at the first cut below s: a Jacobian formed at a start with an error e shows no singular value below about e^2.
/// --inner=s solves the directions above s again after each step of a cut below s. The square of a step in weak directions is a
/// residual in the strong ones, too large for the next cut.
/// --leap=1 takes the first step of a cut below --inner whole, writes it to --stage and ends unsolved. It is for a start whose
/// steps are all halved: the strong directions are then solved again on a grid with more nodes (regrid), where they are less
/// nonlinear.
/// --pass=e hands over to the next cut once a step is below e. The directions left out turn a little from step to step, so the
/// steps of an early stage can stall above --tol.
/// --dstep=h is the change along a direction for the constraint column of --dirs (1e-6).
/// The control --mutate=strong leaves out mu's direction as well, --mutate=dcon takes that column from the size of the
/// constraint at the changed state, not its change.
pub fn solve_in<P: TransposeSolve<Native>, const B: usize>(s: &StateFile, o: &Opts, np: usize) -> Result<Solved, String> {
    let sh = layout::<B>(s, o)?;
    let num = |k: &str, d: f64| o.kw.get(k).map_or(Ok(d), |v| v.parse::<f64>().map_err(|e| format!("--{k}: {e}")));
    let (w, sweeps) = (num("weak", 64.0)? as usize, num("sweeps", 2.0)? as usize);
    let cuts = o.kw["cut"].split(',').map(|v| v.parse::<f64>().map_err(|e| format!("--cut: {e}"))).collect::<Result<Vec<_>, _>>()?;
    let g = Galerkin::<P, B>::new(&sh, top(o, s.m)?)?;
    let n = g.len();
    let (eps, tol) = (if np == 4 { 1e-62 } else { 1e-31 }, num("tol", 1e-16)?);
    let last = num("last", tol)?;
    let read = |y: &[Vec<f64>]| (0..n).map(|i| P::new(&y.iter().map(|p| p[i]).collect::<Vec<_>>())).collect::<Vec<_>>();
    let parts = |x: &[P::Scalar]| (0..P::PARTS).map(|q| x.iter().map(|&v| P::part(v, q)).collect()).collect::<Vec<Vec<f64>>>();
    let state = |x: &[P::Scalar]| StateFile { z: g.state(&parts(x).iter().map(|v| &v[..]).collect::<Vec<_>>()), ..s.clone() };
    let residual = |x: &[P::Scalar]| g.residual(&parts(x).iter().map(|v| &v[..]).collect::<Vec<_>>(), true);
    let mut x = read(&g.coefficients(&s.parts(np)));
    let mut seed = 1u64;
    let mut random = |scale: f64| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        of::<P>(scale * ((seed >> 11) as f64 / (1u64 << 52) as f64 - 1.0))
    };
    let mut v: Vecs<P> = (0..w).map(|_| (0..n).map(|_| random(1.0)).collect()).collect();
    let e = num("perturb", 0.0)?;
    x.iter_mut().for_each(|a| *a = *a + random(e));
    let (mut done, mut first) = (false, true);
    // the singular values at the end of the last stage, and how many of them it left out
    let (mut seen, mut out): (Vec<f64>, usize) = (vec![], usize::MAX);
    let (mut lowest, mut least) = (f64::INFINITY, 0);
    let near = num("chord", 0.0)?;
    let chord = near != 0.0;
    let mut far = true;
    let inner = num("inner", 0.0)?;
    let leap = num("leap", 0.0)? != 0.0;
    let pass = num("pass", 0.0)?;
    let dstep = num("dstep", 1e-6)?;
    let mut kept = None;
    // the first step's contraction
    let mut theta = None;
    let t = Instant::now();
    for (k, &cut) in cuts.iter().enumerate() {
        if done && seen.iter().filter(|&&x| x < cut).count() == out {
            continue;
        }
        done = false;
        let mut passed = false;
        if far && cut < near {
            (far, kept) = (false, None);
        }
        for it in 0..=o.iter {
            let f = residual(&x)?;
            let old = chord && it == 0 && kept.is_some();
            if !old {
                let y = parts(&x);
                let j = Factors::<P>::new(&g, &y.iter().map(|v| &v[..]).collect::<Vec<_>>(), true)?;
                let found = weak::<P>(&j, &mut v, if first { sweeps + 2 } else { sweeps });
                kept = Some((j, found));
            }
            let (j, (vs, us, sv)) = kept.as_ref().unwrap();
            first = false;
            let count = sv.iter().filter(|&&s| s < cut).count();
            if count == w {
                return Err(format!("all {w} directions are below the cut {cut:e} (largest {:.1e}): raise --weak", sv[w - 1]));
            }
            let (low, next) = (sv[0], sv[count]);
            (seen, out) = (sv.clone(), count);
            let (mut held, mut uw) = (vs[..count].to_vec(), us[..count].to_vec());
            if o.mutate == MUT_STRONG {
                let mut e = vec![P::ZERO; n];
                e[n - 1] = P::ONE;
                uw.push(j.solve_t(&e));
                held.push(e);
                orthonormal::<P>(&mut held);
                orthonormal::<P>(&mut uw);
            }
            // the least-squares step from the residual f without some directions, and its size
            let without = |mut f: Vec<P::Scalar>, held: &[Vec<P::Scalar>], uw: &[Vec<P::Scalar>]| {
                remove::<P>(&mut f, uw);
                let mut dz = j.solve(&f);
                dz.iter_mut().for_each(|a| *a = -*a);
                remove::<P>(&mut dz, held);
                let size = max::<P>(&dz);
                (dz, size)
            };
            let step = |f: Vec<P::Scalar>| without(f, &held, &uw);
            let hold = sv.iter().filter(|&&s| s < inner).count();
            // the residual, after steps in the directions above --inner alone
            let settled = |to: &mut Vec<P::Scalar>| {
                let (mut f, mut past) = (residual(to)?, f64::INFINITY);
                for _ in 0..if cut < inner { 5 } else { 0 } {
                    let (d, size) = without(f.clone(), &vs[..hold], &us[..hold]);
                    if !(size < 0.5 * past) {
                        break;
                    }
                    add::<P>(to, P::ONE, &d);
                    (f, past) = (residual(to)?, size);
                }
                Ok::<_, String>(f)
            };
            let fmax = max::<P>(&f);
            let (mut dz, mut size) = step(f);
            println!("  cut {cut:.0e} step {it}: {count} weak of sigma {low:.1e} up, next {next:.1e}; |F| {fmax:.1e}, |dz| {size:.1e}; Delta {}; {:.0} s",
                show(delta(&state(&x))), t.elapsed().as_secs_f64());
            if size < pass && k + 1 < cuts.len() {
                passed = true;
                break;
            }
            if leap && cut < inner {
                add::<P>(&mut x, P::ONE, &dz);
                break;
            }
            // what the rounding of F leaves in the step
            let floor = (if count == 0 { last } else { tol }).max(100.0 * eps / next);
            // the step is halved until the same J's step from there is shorter (P. Deuflhard, Numer. Math. 22 (1974) 289)
            let mut lam = 1.0;
            let mut trail = vec![];
            while size.is_finite() && lam > 1e-4 {
                let mut to = x.clone();
                add::<P>(&mut to, of::<P>(lam), &dz);
                match settled(&mut to).map(step) {
                    Ok((d, s)) if s <= (1.0 - 0.5 * lam) * size || (lam == 1.0 && size < floor) => {
                        x = to;
                        theta.get_or_insert(s / size);
                        trail.push(format!("{s:.1e}"));
                        done = lam == 1.0 && size < floor;
                        if lam < 1.0 || !(s < 0.5 * size) {
                            break;
                        }
                        (dz, size) = (d, s);
                    }
                    _ if trail.is_empty() => lam *= 0.5,
                    _ => break,
                }
            }
            println!("    scale {lam}, then the steps {}", trail.join(" "));
            // a Jacobian kept from the last stage may be too old for the directions that come in
            if done || (trail.is_empty() && !old) {
                break;
            }
        }
        let r = state(&x);
        println!("stage {cut:.0e} {}: D {} M {}, {out} left out, |F| {:.2e}; Delta {}; {}", if done { "done" } else if passed { "passed on" } else { "NOT done" },
            s.d.hi, s.m, max::<P>(&residual(&x)?), show(delta(&r)), tails(&layout::<B>(&r, o)?, &r));
        if let Some(p) = o.kw.get("stage") {
            r.write(p)?;
        }
        if !done && !passed {
            break;
        }
        if cut < lowest {
            (lowest, least) = (cut, out);
        }
    }
    if done {
        out = least;
    }
    let mut left_out = String::new();
    if out > 0 || o.kw.contains_key("dirs") {
        if kept.is_none() || !chord {
            let y = parts(&x);
            let j = Factors::<P>::new(&g, &y.iter().map(|v| &v[..]).collect::<Vec<_>>(), true)?;
            let found = weak::<P>(&j, &mut v, 0);
            kept = Some((j, found));
        }
        let (_, (q, u, sv)) = kept.as_ref().unwrap();
        let f = residual(&x)?;
        let d0 = delta(&state(&x));
        let c0 = constraints(&sh, &state(&x));
        let mut moves = 0.0;
        let mut text = "sigma,left_out,component,dDelta,residual,missing_step,missing_Delta,dconstraint,unknowns\n".to_string();
        for (i, ((q, u), s)) in q.iter().zip(u).zip(sv).enumerate() {
            let mut to = x.clone();
            add::<P>(&mut to, of::<P>(1e-3), q);
            let mut at: Vec<(f64, usize)> = q.iter().enumerate().map(|(i, &a)| (hi::<P>(a), i)).collect();
            at.sort_by(|a, b| b.0.abs().total_cmp(&a.0.abs()));
            let names: Vec<String> = at[..4].iter().map(|&(a, i)| format!("{:.2} {}", a, g.name(i))).collect();
            let (c, r, pull) = (hi::<P>(dot::<P>(q, &x)), hi::<P>(dot::<P>(u, &f)), (delta(&state(&to)) - d0).hi / 1e-3);
            let mut to = x.clone();
            add::<P>(&mut to, of::<P>(dstep), q);
            let base = if o.mutate == MUT_DCON { vec![DD::ZERO; c0.len()] } else { c0.clone() };
            let breaks = constraints(&sh, &state(&to)).iter().zip(&base).map(|(&a, &b)| (a - b).hi.abs()).fold(0.0, f64::max) / dstep;
            let missing = -r / s * pull;
            moves += if i < out { missing.abs() } else { 0.0 };
            text += &format!("{s:.2e},{},{c:.2e},{pull:.2e},{r:.2e},{:.2e},{missing:.2e},{breaks:.2e},{}\n", u8::from(i < out), -r / s, names.join("; "));
        }
        if out > 0 {
            left_out = format!(" ({out} directions left out, up to s {:.1e}, Delta can move by {moves:.1e})", sv[out - 1]);
        }
        if let Some(p) = o.kw.get("dirs") {
            std::fs::write(p, text).map_err(|e| format!("{p}: {e}"))?;
        }
    }
    Ok((state(&x), done, theta.unwrap_or(0.0), f64::NAN, left_out))
}
