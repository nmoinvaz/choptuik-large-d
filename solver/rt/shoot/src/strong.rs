//! Newton's method without the weak directions: at each step the right singular directions of J whose singular value is
//! below --cut are left out, and the equations are solved by least squares in the others (a truncated singular value
//! decomposition: P. C. Hansen, BIT 27 (1987) 534). What F has along their left directions stays as a residual, printed
//! as `weak`. A rule fixes the unknowns along them: the least sum of squares of the harmonics h, weighted by 10^(tail h).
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
            let (head, tail) = v.split_at_mut(j);
            for q in head.iter() {
                let c = dot::<P>(q, &tail[0]);
                add::<P>(&mut tail[0], -c, q);
            }
            let s = rsqrt::<P>(dot::<P>(&tail[0], &tail[0]));
            tail[0].iter_mut().for_each(|x| *x = *x * s);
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

/// The right directions with singular values below the cut, the matching left ones, and all the singular values found,
/// ascending. v is the subspace carried from step to step.
fn weak<P: TransposeSolve<Native>>(f: &Factors<P>, v: &mut Vecs<P>, sweeps: usize, cut: f64) -> (Vecs<P>, Vecs<P>, Vec<f64>) {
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
    let pick = |m: &Vecs<P>| {
        let mut q: Vecs<P> = s.iter().filter(|x| x.0 < cut).map(|x| m[x.1].clone()).collect();
        orthonormal::<P>(&mut q);
        q
    };
    (pick(v), pick(&a), s.iter().map(|x| x.0).collect())
}

/// The change of x along v that makes the weighted sum of squares of x least
fn least_tail<P: Precision<Native>>(x: &[P::Scalar], v: &Vecs<P>, weight: &[P::Scalar]) -> Vec<P::Scalar> {
    let by = |x: &[P::Scalar]| x.iter().zip(weight).map(|(&a, &w)| a * w).collect::<Vec<_>>();
    // orthonormal columns q of the weighted v, and the same combinations of v
    let (mut q, mut r) = (v.iter().map(|x| by(x)).collect::<Vecs<P>>(), v.clone());
    for _ in 0..2 {
        for j in 0..q.len() {
            for i in 0..j {
                let c = -dot::<P>(&q[i], &q[j]);
                for m in [&mut q, &mut r] {
                    let (a, b) = m.split_at_mut(j);
                    add::<P>(&mut b[0], c, &a[i]);
                }
            }
            let s = rsqrt::<P>(dot::<P>(&q[j], &q[j]));
            for m in [&mut q, &mut r] {
                m[j].iter_mut().for_each(|x| *x = *x * s);
            }
        }
    }
    let y = by(x);
    let mut d = vec![P::ZERO; x.len()];
    for (q, r) in q.iter().zip(&r) {
        add::<P>(&mut d, -dot::<P>(q, &y), r);
    }
    d
}

/// mu's direction left out with the weak ones, the control of the cut
pub const MUT_STRONG: u8 = 3;

/// Newton's method without the weak directions, once per value of --cut, each from the last one's solution.
/// Options: --weak=n directions followed (all those below the cut must be among them), --sweeps=n of inverse iteration,
/// --tail=a the weights 10^(a h) (tail=0 leaves the unknowns along the weak directions as they are), --perturb=e random
/// changes up to e of every coefficient of the start. The control --mutate=strong leaves out mu's direction as well.
pub fn solve_in<P: TransposeSolve<Native>, const B: usize>(s: &StateFile, o: &Opts, np: usize) -> Result<(StateFile, bool), String> {
    let sh = layout::<B>(s, o)?;
    let num = |k: &str, d: f64| o.kw.get(k).map_or(Ok(d), |v| v.parse::<f64>().map_err(|e| format!("--{k}: {e}")));
    let (w, sweeps, tail) = (num("weak", 64.0)? as usize, num("sweeps", 2.0)? as usize, num("tail", 1.0)?);
    let cuts = o.kw["cut"].split(',').map(|v| v.parse::<f64>().map_err(|e| format!("--cut: {e}"))).collect::<Result<Vec<_>, _>>()?;
    let g = Galerkin::<P, B>::new(&sh, top(o, s.m)?)?;
    let n = g.len();
    let tol = num("tol", if np == 4 { 1e-55 } else { 5e-28 })?;
    let read = |y: &[Vec<f64>]| (0..n).map(|i| P::new(&y.iter().map(|p| p[i]).collect::<Vec<_>>())).collect::<Vec<_>>();
    let parts = |x: &[P::Scalar]| (0..P::PARTS).map(|q| x.iter().map(|&v| P::part(v, q)).collect()).collect::<Vec<Vec<f64>>>();
    let state = |x: &[P::Scalar]| StateFile { z: g.state(&parts(x).iter().map(|v| &v[..]).collect::<Vec<_>>()), ..s.clone() };
    let residual = |x: &[P::Scalar]| g.residual(&parts(x).iter().map(|v| &v[..]).collect::<Vec<_>>(), true);
    let weight: Vec<P::Scalar> = (0..n).map(|i| of::<P>(10f64.powf(tail * g.harmonic(i)))).collect();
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
    let mut done = false;
    let mut first = true;
    let t = Instant::now();
    for cut in cuts {
        let mut last = f64::INFINITY;
        done = false;
        for it in 0..=o.iter {
            let f = residual(&x)?;
            let y = parts(&x);
            let j = Factors::<P>::new(&g, &y.iter().map(|v| &v[..]).collect::<Vec<_>>(), true)?;
            let (vw, uw, sv) = weak::<P>(&j, &mut v, if first { sweeps + 2 } else { sweeps }, cut);
            first = false;
            if vw.len() == w {
                return Err(format!("all {w} directions are below the cut {cut:e} (largest {:.1e}): raise --weak", sv[w - 1]));
            }
            let (mut held, mut uw) = (vw.clone(), uw);
            if o.mutate == MUT_STRONG {
                let mut e = vec![P::ZERO; n];
                e[n - 1] = P::ONE;
                uw.push(j.solve_t(&e));
                held.push(e);
                orthonormal::<P>(&mut held);
                orthonormal::<P>(&mut uw);
            }
            let mut r = f.clone();
            remove::<P>(&mut r, &uw);
            let strong = max::<P>(&r);
            println!("  cut {cut:.0e} step {it}: {} weak of sigma {:.1e} up, next {:.1e}; |F| {:.1e}, strong {strong:.1e}; Delta {}; {:.0} s",
                vw.len(), sv[0], sv[vw.len()], max::<P>(&f), show(delta(&state(&x))), t.elapsed().as_secs_f64());
            done = strong < tol;
            if done || it == o.iter || !(strong < 0.1 * last || it < 3) {
                break;
            }
            last = strong;
            let mut dz = j.solve(&r);
            dz.iter_mut().for_each(|a| *a = -*a);
            remove::<P>(&mut dz, &held);
            let newton = max::<P>(&dz);
            if tail > 0.0 && !vw.is_empty() {
                let mut at = x.clone();
                add::<P>(&mut at, P::ONE, &dz);
                add::<P>(&mut dz, P::ONE, &least_tail::<P>(&at, &vw, &weight));
            }
            // halved until the strong residual falls
            let mut lam = 1.0;
            loop {
                let mut to = x.clone();
                add::<P>(&mut to, of::<P>(lam), &dz);
                let ok = residual(&to).is_ok_and(|mut f| {
                    remove::<P>(&mut f, &uw);
                    max::<P>(&f) < strong.max(tol)
                });
                if ok || lam < 1e-3 {
                    println!("    |dz| {newton:.1e}, with the weak part {:.1e}; scale {lam}", max::<P>(&dz));
                    x = to;
                    break;
                }
                lam *= 0.5;
            }
        }
    }
    Ok((state(&x), done))
}
