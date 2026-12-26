//! Newton's method without the weak directions: at each step the right singular directions of J whose singular value is
//! below --cut are left out, and the equations are solved by least squares in the others (a truncated singular value
//! decomposition: P. C. Hansen, BIT 27 (1987) 534). What F has along their left directions stays as a residual, printed
//! as |F|. The unknowns along them keep the start's values. --cut takes a falling list: each stage starts from the
//! solution of the one before, whose error is then only along the directions that come in.
//!
//! The directions are waves focused into the centre (notes/RT_LARGE_D.md): a unit change moves F by less than the cut.
use super::*;
use crate::galerkin::{pairs, top, Galerkin, Held};
use multidouble::dot::dd_matmul;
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
pub fn rsqrt<P: Precision<Native>>(a: P::Scalar) -> P::Scalar {
    let mut x = of::<P>(1.0 / hi::<P>(a).sqrt());
    for _ in 0..3 {
        x = x + x * (P::ONE - a * x * x) * of::<P>(0.5);
    }
    x
}

/// the columns made orthonormal, by Gram-Schmidt twice
fn orthonormal<P: Precision<Native>>(v: &mut Vecs<P>) {
    for _ in 0..2 {
        gram_schmidt::<P>(v);
    }
}

/// The first half, the second one without it, then the second: each column loses the ones before it one by one in their order, as in a
/// loop over the columns, but in few parallel steps
fn gram_schmidt<P: Precision<Native>>(v: &mut [Vec<P::Scalar>]) {
    if v.len() < 2 {
        for q in v {
            let s = rsqrt::<P>(dot::<P>(q, q));
            q.iter_mut().for_each(|x| *x = *x * s);
        }
        return;
    }
    let (a, b) = v.split_at_mut(v.len() / 2);
    gram_schmidt::<P>(a);
    let without = |x: &mut Vec<P::Scalar>| {
        for q in a.iter() {
            let c = dot::<P>(q, x);
            add::<P>(x, -c, q);
        }
    };
    if a.len() * b.len() < 16 {
        b.iter_mut().for_each(without);
    } else {
        b.par_iter_mut().for_each(without);
    }
    gram_schmidt::<P>(b);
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

/// J at a point for `joint_in`: factored in P, in f64 on the points, or in double-double for a P above it
enum At<P: TransposeSolve<Native>> {
    Full(Factors<P>),
    Mixed(MixedLu),
    Down(Factors<Double>),
}

fn lift<P: Precision<Native>>(a: &[DD]) -> Vec<P::Scalar> {
    a.iter().map(|&x| P::from_dd(x)).collect()
}

fn lower<P: Precision<Native>>(a: &[P::Scalar]) -> Vec<DD> {
    a.iter().map(|&x| P::to_dd(x)).collect()
}

impl<P: TransposeSolve<Native>> At<P> {
    /// J^-1 e or J^-T e by the factors of the harmonics' system
    fn solve(&self, e: &[P::Scalar], transposed: bool) -> Vec<P::Scalar> {
        match (self, transposed) {
            (At::Full(f), false) => f.solve(e),
            (At::Full(f), true) => f.solve_t(e),
            (At::Down(f), false) => lift::<P>(&f.solve(&lower::<P>(e))),
            (At::Down(f), true) => lift::<P>(&f.solve_t(&lower::<P>(e))),
            (At::Mixed(_), _) => unreachable!(),
        }
    }
}

/// J^-1 e for e without components along the left directions us, less its components along vs
fn others<P: TransposeSolve<Native>, const B: usize>(g: &Galerkin<P, B>, j: &At<P>, mut e: Vecs<P>, us: &[Vec<P::Scalar>], vs: &[Vec<P::Scalar>]) -> Vecs<P> {
    e.par_iter_mut().for_each(|e| remove::<P>(e, us));
    let mut d = match j {
        At::Mixed(lu) => g.solves(lu, &e, false),
        _ => e.par_iter().map(|e| j.solve(e, false)).collect(),
    };
    d.par_iter_mut().for_each(|d| remove::<P>(d, vs));
    d
}

/// The weak directions from f64 factors, first as two subspaces: v by inverse iteration, carried from step to step, and J'^-T v, J' the matrix
/// of the factors. So J'^-1 e is orthogonal to v for every e orthogonal to the left one, however few the sweeps.
fn subspaces<P: TransposeSolve<Native>, const B: usize>(g: &Galerkin<P, B>, lu: &MixedLu, v: &mut Vecs<P>, sweeps: usize) -> Vecs<P> {
    orthonormal::<P>(v);
    let mut u = g.solves(lu, v, true);
    orthonormal::<P>(&mut u);
    for _ in 0..sweeps {
        *v = g.solves(lu, &u, false);
        orthonormal::<P>(v);
        u = g.solves(lu, v, true);
        orthonormal::<P>(&mut u);
    }
    u
}

/// The singular triplets of the matrix with the columns a, ascending: its left vectors, its right ones and its values
fn small<P: Precision<Native>>(mut a: Vecs<P>) -> (Vecs<P>, Vecs<P>, Vec<f64>) {
    let w = a.len();
    let mut q: Vecs<P> = (0..w).map(|i| (0..w).map(|l| if i == l { P::ONE } else { P::ZERO }).collect()).collect();
    rotate::<P>(&mut a, &mut q);
    let mut s: Vec<(f64, usize)> = a.iter().enumerate().map(|(i, x)| (hi::<P>(dot::<P>(x, x)).sqrt(), i)).collect();
    s.sort_by(|x, y| x.0.total_cmp(&y.0));
    let left = s.iter().map(|x| {
        let size = rsqrt::<P>(dot::<P>(&a[x.1], &a[x.1]));
        a[x.1].iter().map(|&c| c * size).collect()
    });
    (left.collect(), s.iter().map(|x| q[x.1].clone()).collect(), s.iter().map(|x| x.0).collect())
}

/// the columns m times each column of c
fn times<P: Precision<Native>>(m: &Vecs<P>, c: &[Vec<P::Scalar>]) -> Vecs<P> {
    let n = m[0].len();
    if P::PARTS == 2 && !c.is_empty() {
        let (ch, cl) = pairs::<P>(c.iter().flatten());
        let rows: Vec<usize> = (0..n).step_by(256).collect();
        let blocks: Vec<_> = rows.par_iter().map(|&a| {
            let (h, l) = pairs::<P>(m.iter().flat_map(|q| &q[a..n.min(a + 256)]));
            dd_matmul(c.len(), m.len(), h.len() / m.len(), (&ch, &cl), (&h, &l), true)
        }).collect();
        let of = |i: usize| blocks.iter().flat_map(move |(h, l)| {
            let k = i * h.len() / c.len()..(i + 1) * h.len() / c.len();
            h[k.clone()].iter().zip(&l[k]).map(|(&hi, &lo)| P::from_dd(DD { hi, lo }))
        });
        return (0..c.len()).map(|i| of(i).collect()).collect();
    }
    c.par_iter().map(|c| (0..n).map(|i| P::dot(m.iter().zip(c).map(|(m, &c)| (m[i], c)))).collect()).collect()
}

/// The directions of singular values below `cut`, those values and then the values of J' above them, from the subspaces u and v of J', J = J' + E: first J' between them, then J from
/// derivatives of F along the right directions in P, for the values below `exact`, those that E can change. The right ones are corrected so that J takes them into the left ones' span: J on a corrected
/// one is known to order E^2, and is formed again for the values below 1e-15, where that counts.
fn weak_mixed<P: TransposeSolve<Native>, const B: usize>(g: &Galerkin<P, B>, j: &At<P>, along: &(dyn Fn(&Vec<P::Scalar>) -> Result<Vec<P::Scalar>, String> + Sync), (u, v): (&Vecs<P>, &Vecs<P>), cut: f64, exact: f64) -> Result<(Vecs<P>, Vecs<P>, Vec<f64>), String> {
    let back = match j {
        At::Mixed(lu) => g.solves(lu, u, false),
        _ => u.par_iter().map(|u| j.solve(u, false)).collect(),
    };
    let inverse: Vecs<P> = back.par_iter().map(|x| v.iter().map(|q| dot::<P>(q, x)).collect()).collect();
    let (left, right, s) = small::<P>(inverse);
    let first = s.iter().position(|&s| s > 0.5 / cut).unwrap_or(s.len() - 1);
    let ascending = |m: &Vecs<P>| m[first..].iter().rev().cloned().collect::<Vecs<P>>();
    let (mut us, mut vs) = (times::<P>(u, &ascending(&right)), times::<P>(v, &ascending(&left)));
    let mut sv: Vec<f64> = s.iter().rev().map(|s| 1.0 / s).collect();
    let above = sv.split_off(us.len());
    let (u0, v0) = (us.clone(), vs.clone());
    let along = |v: &[Vec<P::Scalar>]| v.par_iter().map(along).collect::<Result<Vecs<P>, String>>();
    let on = |u: &Vecs<P>, jv: &Vecs<P>| jv.par_iter().map(|x| u.iter().map(|q| dot::<P>(q, x)).collect()).collect::<Vecs<P>>();
    for limit in [exact, 1e-15] {
        let again = sv.iter().filter(|&&s| s < limit).count();
        if again == 0 {
            break;
        }
        let jv = along(&vs[..again])?;
        let d = others(g, j, jv.clone(), &u0, &v0);
        vs.par_iter_mut().zip(&d).for_each(|(q, d)| add::<P>(q, -P::ONE, d));
        let mut a = on(&us, &jv);
        for (i, &s) in sv.iter().enumerate().skip(again) {
            let mut e = vec![P::ZERO; us.len()];
            e[i] = of::<P>(s);
            a.push(e);
        }
        let (left, right, s) = small::<P>(a);
        (us, vs, sv) = (times::<P>(&us, &left), times::<P>(&vs, &right), s);
    }
    sv.extend(above);
    Ok((vs, us, sv))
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

/// the solution of the symmetric positive system a x = b, by Cholesky's method with the diagonal scaled to 1
fn cholesky(mut a: Vec<Vec<f64>>, b: &[f64]) -> Vec<f64> {
    let n = b.len();
    let d: Vec<f64> = (0..n).map(|i| 1.0 / a[i][i].sqrt()).collect();
    (0..n).for_each(|i| (0..n).for_each(|j| a[i][j] *= d[i] * d[j]));
    let mut x: Vec<f64> = b.iter().zip(&d).map(|(b, d)| b * d).collect();
    for i in 0..n {
        for j in 0..=i {
            let s: f64 = (0..j).map(|k| a[i][k] * a[j][k]).sum();
            a[i][j] = if i == j { (a[i][i] - s).max(1e-300).sqrt() } else { (a[i][j] - s) / a[j][j] };
        }
        x[i] = (x[i] - (0..i).map(|k| a[i][k] * x[k]).sum::<f64>()) / a[i][i];
    }
    for i in (0..n).rev() {
        x[i] = (x[i] - (i + 1..n).map(|k| a[k][i] * x[k]).sum::<f64>()) / a[i][i];
    }
    x.iter().zip(&d).map(|(x, d)| x * d).collect()
}

/// the control of `joint_in`: the constraint of the fit with one term's sign changed
pub const MUT_JOINT: u8 = 7;
/// the last equation violated in --hold, not the combination that the others leave
pub const MUT_HELD: u8 = 8;

/// Newton's method with the constraint in the weak directions (--noise). The equations fix the directions of singular values
/// above --cut (1e-3). In the span of the others, V c, the step is the least-squares solution of three groups of rows, each over
/// its error:
///   u_i F + s_i c_i over max(s_i --floor, noise), the equations' rows, `noise` from the falling list --noise;
///   C + C' V c over --tau_c, the constraint at the nodes, which the solver does not impose (`tails`);
///   c + V (x - start) over --prior, the distance from the start.
/// The strong directions are solved again after each step in the weak ones, with the same Jacobian: a step d in the weak
/// directions leaves d^2 in the strong rows, far above what the weak rows can take. A new Jacobian is formed when the steps
/// shrink by less than --rate (0.3), and before a stage when they add up to more than s/--curve (1e-8), s the smallest singular
/// value that the stage uses: J's singular values move by about 1e-9 for each unit step, so further away the factors say nothing of s.
/// A stage ends when its step is below --pass and below that length for the next one. At most --iter Jacobians. The SOLVED line gives the error of Delta by the three groups' errors, and
/// what Delta would be with the equations' rows or the constraint's alone.
/// --fast=1 factors J in f64 and forms its part between the weak directions from derivatives along them (`weak_mixed`), for singular values below
/// --exact (1e-8). The last stage factors J in P when the smallest singular value is below --full (1e-14; 0 never does): the f64 path's weak part
/// has errors near 1e-18, and at D = 7.9 its steps at 1e-26 did not shrink.
/// --kick=e moves the start by e along the directions of singular values below 1e-14, in the combination that moves Delta most, and the prior's
/// origin with it: a solve that resolves them brings Delta back, and one that keeps its start's values there does not.
/// --hold=h solves at fixed values of Delta (`galerkin::Held`): mu follows from Delta, and the unknown in its place is R, the size of the one
/// residual that the other unknowns cannot take away. R vanishes at the solution's Delta. It is found by Newton's step and
/// then the secant rule, at most h at a time, until Delta moves by less than --hold_tol (1e-9), at most --probes (12) in all. Then R is taken --enclose (1e-8) on each side
/// of the root, where its signs must differ, and once more at the lower one from a state with random changes up to --perturb (1e-7) of its
/// coefficients, the prior's origin with them: the change of R over its slope is the noise, the least error Delta can have. Without --hold the
/// direction that changes Delta is a weak one near a solution only: at D 7 to 8 a state 3e-5 off gives it singular values up to 1e-2.
/// The control --mutate=held lets the last equation be violated instead.
pub fn joint_in<P: TransposeSolve<Native>, const B: usize>(s: &StateFile, o: &Opts, np: usize) -> Result<Solved, String> {
    let sh = layout::<B>(s, o)?;
    let num = |k: &str, d: f64| o.kw.get(k).map_or(Ok(d), |v| v.parse::<f64>().map_err(|e| format!("--{k}: {e}")));
    let (w, sweeps, cut) = (num("weak", 120.0)? as usize, num("sweeps", 2.0)? as usize, num("cut", 1e-3)?);
    let noises = o.kw["noise"].split(',').map(|v| v.parse::<f64>().map_err(|e| format!("--noise: {e}"))).collect::<Result<Vec<_>, _>>()?;
    let (tau_c, prior, floor) = (num("tau_c", 1e-7)?, num("prior", 1e-5)?, num("floor", 1e-9)?);
    let (rate, tol, pass, curve) = (num("rate", 0.3)?, num("tol", 1e-12)?, num("pass", 1e-8)?, num("curve", 1e-8)?);
    let (exact, full) = (num("exact", 1e-8)?, num("full", 1e-14)?);
    let mut low = f64::INFINITY;
    let fast = o.kw.contains_key("fast");
    let jac = Jac::<B>::new(s, o, &sh)?;
    let (kick, small) = (num("kick", 0.0)?, if np > 2 { 1e-45 } else { 1e-27 });
    let g = Galerkin::<P, B>::new(&sh, top(o, s.m)?)?;
    let n = g.len();
    let (hold, hold_tol, most) = (num("hold", 0.0)?, num("hold_tol", 1e-9)?, num("probes", 12.0)? as usize);
    let (enclose, shake) = (num("enclose", 1e-8)?, num("perturb", 1e-7)?);
    if hold != 0.0 && (fast || o.kw.contains_key("kick")) {
        return Err("--hold: without --fast and --kick".into());
    }
    if fast && n != sh.len() {
        return Err("--fast: every harmonic must be kept".into());
    }
    let read = |y: &[Vec<f64>]| (0..n).map(|i| P::new(&y.iter().map(|p| p[i]).collect::<Vec<_>>())).collect::<Vec<_>>();
    let parts = |x: &[P::Scalar]| (0..P::PARTS).map(|q| x.iter().map(|&v| P::part(v, q)).collect()).collect::<Vec<Vec<f64>>>();
    let held = Held::new(&g);
    // --dd=1 with --prec=q: J factored in double-double, the residual and the derivatives along the weak directions in quad-double
    let dd = o.kw.contains_key("dd");
    if dd && (np != 4 || fast) {
        return Err("--dd: with --prec=q and without --fast".into());
    }
    let state = |x: &[P::Scalar]| StateFile { z: g.state(&parts(&held.whole(x)).iter().map(|v| &v[..]).collect::<Vec<_>>()), ..s.clone() };
    let residual = |x: &[P::Scalar]| held.residual(&parts(x).iter().map(|v| &v[..]).collect::<Vec<_>>(), true);
    let m = 8 * B;
    let limits = |x: &[P::Scalar]| {
        let c: Vec<f64> = constraints(&sh, &state(x)).iter().map(|v| v.hi).collect();
        if o.mutate == MUT_JOINT { c.iter().enumerate().map(|(i, v)| if i % m < m / 2 { *v } else { -v + 1e-3 }).collect() } else { c }
    };
    let mut start = read(&g.coefficients(&s.parts(np)));
    let mut x = start.clone();
    let mut seed = 1u64;
    let gd = Galerkin::<Double, B>::new(&sh, top(o, s.m)?)?;
    let held_dd = Held::new(&gd);
    let down = |x: &[P::Scalar]| -> Result<At<P>, String> {
        held_dd.copy(&held);
        let y = lower::<P>(x);
        let y = [y.iter().map(|v| v.hi).collect::<Vec<_>>(), y.iter().map(|v| v.lo).collect()];
        let f = Factors::<Double>::new(&held_dd, &[&y[0], &y[1]], true)?;
        held.derivative(&held_dd);
        Ok(At::Down(f))
    };
    // J in P or double-double, again while w is far from the left null vector it gives: R w would then be a residual in the other weak rows
    let turned = |x: &[P::Scalar]| -> Result<At<P>, String> {
        for i in 0.. {
            held.next();
            let j = if dd { down(x)? } else { At::Full(Factors::<P>::new(&held, &parts(x).iter().map(|v| &v[..]).collect::<Vec<_>>(), true)?) };
            if hold == 0.0 || o.mutate == MUT_HELD {
                return Ok(j);
            }
            let near = held.turn(|e| j.solve(e, true));
            if near > 0.9 || i == 2 {
                println!("    w within {:.1e} of the left null vector, formed {} times", (1.0 - near * near).max(0.0).sqrt(), i + 1);
                return Ok(j);
            }
        }
        unreachable!()
    };
    let mut v: Vecs<P> = (0..w)
        .map(|_| {
            (0..n)
                .map(|_| {
                    seed ^= seed << 13;
                    seed ^= seed >> 7;
                    seed ^= seed << 17;
                    of::<P>((seed >> 11) as f64 / (1u64 << 52) as f64 - 1.0)
                })
                .collect()
        })
        .collect();
    let max = |c: &[f64]| c.iter().fold(0.0f64, |a, b| a.max(b.abs()));
    let mut vd: Vecs<Double> = v.iter().map(|q| q.iter().map(|&x| P::to_dd(x)).collect()).collect();
    // the strong directions solved from x with the factors at hand: the residual then, and the steps' sizes
    let settle = |x: &mut Vec<P::Scalar>, j: &At<P>, us: &[Vec<P::Scalar>], vs: &[Vec<P::Scalar>]| -> Result<(Vec<P::Scalar>, Vec<String>), String> {
        let (mut f, mut last, mut trail) = (residual(x)?, f64::INFINITY, vec![]);
        let (mut before, mut held, mut halved) = (x.clone(), vec![], 0);
        for _ in 0..12 {
            let mut dz = others(&g, j, vec![f.clone()], us, vs).remove(0);
            dz.iter_mut().for_each(|a| *a = -*a);
            let size = self::max::<P>(&dz);
            trail.push(format!("{size:.0e}"));
            if !(size < 0.5 * last) {
                // a step this large is outside Newton's range: half the last one instead
                if size > 1e2 * last && halved < 6 {
                    halved += 1;
                    x.clone_from(&before);
                    held.iter_mut().for_each(|a| *a = *a * of::<P>(0.5));
                    add::<P>(x, P::ONE, &held);
                    (f, last) = (residual(x)?, 2.0 * last);
                    trail.push("half".into());
                    continue;
                }
                break;
            }
            before.clone_from(x);
            held.clone_from(&dz);
            add::<P>(x, P::ONE, &dz);
            (f, last) = (residual(x)?, size);
            if size < small {
                break;
            }
        }
        Ok((f, trail))
    };
    let t = Instant::now();
    let (mut k, mut done, mut theta, mut note) = (0, false, None, String::new());
    // the last stage that converged with Delta's error below --accept: (state, noise, error)
    let accept = num("accept", 0.0)?;
    let mut kept: Option<(Vec<P::Scalar>, f64, f64)> = None;
    println!("  start Delta {}", show(delta(&state(&x))));
    // (Delta, R) of the values of Delta tried, then the root, R's slope there and the values beside it
    let (mut probes, mut ends, mut beside): (Vec<(f64, f64)>, Option<(f64, f64)>, Vec<(f64, f64)>) = (vec![], None, vec![]);
    let mut below: Option<usize> = None;
    if hold != 0.0 {
        held.start(&mut x, o.mutate == MUT_HELD);
        start.clone_from(&x);
    }
    'jacobians: for it in 0..o.iter {
        let (y, t0) = (parts(&x), t.elapsed().as_secs_f64());
        let y: Vec<&[f64]> = y.iter().map(|v| &v[..]).collect();
        // whether a stage needs J factored in P: the last one, when the f64 factors' own error reaches the smallest singular value
        let whole = |k: usize, low: f64| !fast || k + 1 == noises.len() && low < full;
        let (j, t1, (vs, us, sv)) = if dd {
            let j = turned(&x)?;
            let t1 = t.elapsed().as_secs_f64();
            let At::Down(f) = &j else { unreachable!() };
            let (a, b, _) = weak::<Double>(f, &mut vd, if it == 0 { sweeps + 2 } else { sweeps });
            let up = |a: &Vecs<Double>| {
                let mut a: Vecs<P> = a.iter().map(|q| lift::<P>(q)).collect();
                orthonormal::<P>(&mut a);
                a
            };
            let (v, u) = (up(&a), up(&b));
            let z = g.state(&parts(&held.whole(&x)).iter().map(|v| &v[..]).collect::<Vec<_>>());
            let z: Vec<&[f64]> = z.iter().map(|v| &v[..]).collect();
            let found = weak_mixed(&g, &j, &|q| held.along(&z, q), (&u, &v), cut, exact)?;
            (j, t1, found)
        } else if !whole(k, low) {
            let z = g.state(&y);
            let z: Vec<&[f64]> = z.iter().map(|v| &v[..]).collect();
            let j = At::Mixed(jac.factor(&z[..2], true)?);
            let t1 = t.elapsed().as_secs_f64();
            let At::Mixed(lu) = &j else { unreachable!() };
            // in double-double, whatever P is: they need only fit each other
            let lift = |a: &Vecs<Double>| a.iter().map(|q| lift::<P>(q)).collect::<Vecs<P>>();
            let u = lift(&subspaces(&gd, lu, &mut vd, sweeps.saturating_sub(it)));
            v = lift(&vd);
            if it == 0 && kick == 0.0 {
                // off the strong directions' solution J's weak part is that of the error, so only they are solved
                let (_, trail) = settle(&mut x, &j, &u, &v)?;
                println!("  jacobian 0: strong {}; Delta {}; {:.0} s, the factors at {t1:.0} s", trail.join(" "), show(delta(&state(&x))), t.elapsed().as_secs_f64());
                continue;
            }
            let t2 = t.elapsed().as_secs_f64();
            let found = weak_mixed(&g, &j, &|q| g.along(&z, q), (&u, &v), cut, exact)?;
            println!("  jacobian {it}: factors {:.1} s, subspaces {:.1} s, the small matrix {:.1} s", t1 - t0, t2 - t1, t.elapsed().as_secs_f64() - t2);
            (j, t1, found)
        } else {
            let j = turned(&x)?;
            let t1 = t.elapsed().as_secs_f64();
            let At::Full(f) = &j else { unreachable!() };
            let found = weak::<P>(f, &mut v, if it == 0 { sweeps + 2 } else { sweeps });
            (j, t1, found)
        };
        low = sv[0];
        let count = sv.iter().filter(|&&s| s < cut).count();
        if count == w {
            return Err(format!("all {w} directions are below the cut {cut:e}: raise --weak"));
        }
        let (vs, us, sg) = (&vs[..count], &us[..count], &sv[..count]);
        if let Some(n) = below.filter(|&n| n != count) {
            println!("  WARNING: {count} directions below --cut={cut:e}, {n} at the Jacobian before: a singular value crossed it. A weak direction solved as a strong one stalls the solve: put --cut into the gap");
        }
        below = Some(count);
        // C is quadratic and Delta linear in the unknowns, so these differences are exact
        let h = 1e-2;
        let sides: Vec<(Vec<f64>, f64)> = vs
            .par_iter()
            .map(|q| {
                let at = |h: f64| {
                    let mut to = x.clone();
                    add::<P>(&mut to, of::<P>(h), q);
                    to
                };
                let (a, b) = (at(h), at(-h));
                let c = limits(&a).iter().zip(&limits(&b)).map(|(a, b)| (a - b) / (2.0 * h)).collect();
                (c, (delta(&state(&a)) - delta(&state(&b))).hi / (2.0 * h))
            })
            .collect();
        let by = match j { At::Full(_) => "exact", At::Mixed(_) => "f64", At::Down(_) => "double-double" };
        println!("  jacobian {it}: {count} weak of sigma {:.1e} up, next {:.1e}, {by} factors; Delta {}; {:.0} s, the factors at {t1:.0} s", sv[0], sv[count], show(delta(&state(&x))), t.elapsed().as_secs_f64());
        let list = |v: &[f64]| v.iter().map(|s| format!("{s:.1e}")).collect::<Vec<_>>().join(" ");
        println!("    beside the cut: {} | {}", list(&sv[count.saturating_sub(4)..count]), list(&sv[count..(count + 4).min(sv.len())]));
        println!("    the lowest: {}", sg.iter().step_by(sg.len().div_ceil(16).max(1)).map(|s| format!("{s:.3e}")).collect::<Vec<_>>().join(" "));
        let rise = if hold != 0.0 { held.slope(|e| j.solve(e, false)) } else { f64::NAN };
        if it == 0 && kick != 0.0 {
            // the prior is the distance from the moved start, so nothing remembers the state before
            let low = sg.iter().filter(|&&s| s < 1e-14).count().max(1);
            let size = sides[..low].iter().map(|s| s.1 * s.1).sum::<f64>().sqrt();
            for (q, s) in vs.iter().zip(&sides[..low]) {
                add::<P>(&mut x, of::<P>(kick * s.1 / size), q);
            }
            start.clone_from(&x);
            println!("  moved by {kick:.0e} along {low} directions of sigma up to {:.1e}: Delta {:+.1e}", sg[low - 1], kick * size);
        }
        // how far x may go from the factors' state before the smallest singular value in use has changed by a part of itself
        let range = |k: usize| sv[0].max(noises[k] / prior) / curve;
        let (mut past, mut moved) = (f64::INFINITY, 0.0);
        loop {
            let (f, trail) = settle(&mut x, &j, us, vs)?;
            // the weak ones
            let noise = noises[k];
            let r: Vec<f64> = us.par_iter().map(|u| hi::<P>(dot::<P>(u, &f))).collect();
            let c0 = limits(&x);
            let away: Vec<f64> = vs.iter().map(|q| x.iter().zip(&start).zip(q).map(|((&a, &b), &q)| hi::<P>(a - b) * hi::<P>(q)).sum()).collect();
            // the normal equations of the rows, with each group on or off
            let fit = |rows: f64, limit: f64, near: f64| {
                let mut a = vec![vec![0.0; count]; count];
                let mut b = vec![0.0; count];
                for i in 0..count {
                    let e = rows / (sg[i] * floor).max(noise);
                    let q = near / prior;
                    a[i][i] += (sg[i] * e).powi(2) + q * q;
                    b[i] -= sg[i] * e * r[i] * e + away[i] * q * q;
                    let lim = limit / tau_c;
                    for l in 0..=i {
                        let p: f64 = sides[i].0.iter().zip(&sides[l].0).map(|(a, b)| a * b).sum::<f64>() * lim * lim;
                        a[i][l] += p;
                        if l != i {
                            a[l][i] += p;
                        }
                    }
                    b[i] -= sides[i].0.iter().zip(&c0).map(|(a, b)| a * b).sum::<f64>() * lim * lim;
                }
                let g: Vec<f64> = sides.iter().map(|s| s.1).collect();
                let c = cholesky(a.clone(), &b);
                let e = cholesky(a, &g).iter().zip(&g).map(|(a, b)| a * b).sum::<f64>().sqrt();
                let d: f64 = c.iter().zip(&g).map(|(a, b)| a * b).sum();
                (c, d, e)
            };
            let (c, moves, error) = fit(1.0, 1.0, 1.0);
            let size = max(&c);
            println!("    noise {noise:.0e}: strong {}; C {:.1e}; weak step {size:.1e}, Delta {} {moves:+.1e} +- {error:.1e}; {:.0} s", trail.join(" "), max(&c0), show(delta(&state(&x))), t.elapsed().as_secs_f64());
            if hold != 0.0 {
                let r = hi::<P>(x[n - 1]);
                println!("      R {r:+.4e}, slope {rise:+.3e}, root at {:+.3e}", -r / rise);
            }
            if !size.is_finite() || !(size < 0.5) || kept.is_some() && size > 1e2 * pass && size > 3.0 * past {
                break 'jacobians;
            }
            let end = k + 1 == noises.len();
            let goal = if end { tol } else { pass.min(range(k + 1)).max(1e-9) };
            // the factors are those of a state too far away: known before a stage's first step, seen from the others, which must shrink
            if past.is_infinite() && moved > range(k) || size > 0.5 * past && size > goal {
                break;
            }
            for (q, &c) in vs.iter().zip(&c) {
                add::<P>(&mut x, of::<P>(c), q);
            }
            if past.is_finite() {
                theta.get_or_insert(size / past);
            }
            moved += size;
            if size < goal {
                if end && hold != 0.0 {
                    settle(&mut x, &j, us, vs)?;
                    let (at, r, secs) = (delta(&state(&x)), hi::<P>(x[n - 1]), t.elapsed().as_secs_f64());
                    let mut to = 0.0;
                    match (ends, beside.len()) {
                        (None, _) => {
                            probes.push((at.hi, r));
                            let k = probes.len();
                            let by = if k < 2 { rise } else { (r - probes[k - 2].1) / (at.hi - probes[k - 2].0) };
                            let root = -r / by;
                            println!("    probe {k}: Delta {} R {r:+.4e}, slope {by:.3e}, root at {root:+.3e}; {secs:.0} s", show(at));
                            if k >= 2 && root.abs() < hold_tol {
                                ends = Some((at.hi + root, by));
                                to = root + enclose;
                            } else if k >= most || !root.is_finite() {
                                break 'jacobians;
                            } else {
                                to = root.clamp(-hold.abs(), hold.abs());
                            }
                        }
                        (Some((root, by)), k) => {
                            beside.push((at.hi, r));
                            println!("    beside {}: Delta {} R {r:+.4e}; {secs:.0} s", k + 1, show(at));
                            if k == 0 {
                                to = root - enclose - at.hi;
                            } else if k == 1 {
                                // the same Delta again, from another state
                                for i in 0..n - 1 {
                                    seed ^= seed << 13;
                                    seed ^= seed >> 7;
                                    seed ^= seed << 17;
                                    x[i] = x[i] + of::<P>(shake * ((seed >> 11) as f64 / (1u64 << 52) as f64 - 1.0));
                                }
                                start.clone_from(&x);
                            } else {
                                let (a, b, c) = (beside[0], beside[1], beside[2]);
                                let noise = ((c.1 - b.1) / by).abs();
                                let zero = b.0 - b.1 * (a.0 - b.0) / (a.1 - b.1);
                                let good = a.1 * b.1 < 0.0 && noise < enclose;
                                note = format!(" (held: Delta {zero:.15} between {:.15} and {:.15}, R {:+.1e} and {:+.1e}; noise {noise:.1e}{})", b.0, a.0, b.1, a.1, if good { "" } else { "; NO ENCLOSURE" });
                                done = good;
                                held.shift(&mut x, |e| j.solve(e, false), zero - c.0);
                                break 'jacobians;
                            }
                        }
                    }
                    held.shift(&mut x, |e| j.solve(e, false), to);
                    break;
                }
                if end {
                    let (a, b) = (fit(1.0, 0.0, 1.0), fit(0.0, 1.0, 1.0));
                    note = format!(" (Delta's error by the rows {error:.1e}; the equations alone {:+.1e} +- {:.1e}, the constraint alone {:+.1e} +- {:.1e})", a.1, a.2, b.1, b.2);
                    done = true;
                    break 'jacobians;
                }
                if error < accept && kept.as_ref().is_none_or(|q| error < q.2) {
                    kept = Some((x.clone(), noise, error));
                }
                (k, past) = (k + 1, f64::INFINITY);
                if whole(k, low) && matches!(j, At::Mixed(_)) {
                    break;
                }
                continue;
            }
            if size > rate * past {
                break;
            }
            past = size;
        }
    }
    if let (false, Some((y, noise, error))) = (done, kept) {
        note = format!(" (stage {noise:.0e} kept, a finer one did not converge; Delta's error by the rows {error:.1e})");
        (x, done) = (y, true);
    }
    Ok((state(&x), done, theta.unwrap_or(0.0), f64::NAN, note))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// the halves of `gram_schmidt` against a loop over the columns, bit for bit, and against one that takes them in another order
    #[test]
    fn gram_schmidt_has_the_loops_bits() {
        type P = Double;
        let mut seed = 1u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            of::<P>((seed >> 11) as f64 / (1u64 << 52) as f64 - 1.0)
        };
        let v: Vecs<P> = (0..37).map(|_| (0..90).map(|_| next()).collect()).collect();
        let by_loop = |back: bool| {
            let mut v = v.clone();
            for j in 0..v.len() {
                let order: Vec<usize> = if back { (0..j).rev().collect() } else { (0..j).collect() };
                for i in order {
                    let q = v[i].clone();
                    let c = dot::<P>(&q, &v[j]);
                    add::<P>(&mut v[j], -c, &q);
                }
                let s = rsqrt::<P>(dot::<P>(&v[j], &v[j]));
                v[j].iter_mut().for_each(|x| *x = *x * s);
            }
            v
        };
        let bits = |v: &Vecs<P>| v.iter().flatten().map(|x| (x.hi.to_bits(), x.lo.to_bits())).collect::<Vec<_>>();
        let mut got = v.clone();
        gram_schmidt::<P>(&mut got);
        assert_eq!(bits(&got), bits(&by_loop(false)));
        assert_ne!(bits(&got), bits(&by_loop(true)));
        orthonormal::<P>(&mut got);
        for (i, a) in got.iter().enumerate() {
            for (j, b) in got.iter().enumerate() {
                assert!((hi::<P>(dot::<P>(a, b)) - f64::from(i == j)).abs() < 1e-30);
            }
        }
    }

    /// `times` against its sums one by one, to the rounding of a sum of 37 terms, and its control, two columns of c exchanged
    #[test]
    fn times_is_the_sum_of_the_columns() {
        type P = Double;
        let mut seed = 1u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            of::<P>((seed >> 11) as f64 / (1u64 << 52) as f64 - 1.0) / of::<P>(3.0)
        };
        let m: Vecs<P> = (0..37).map(|_| (0..700).map(|_| next()).collect()).collect();
        let mut c: Vecs<P> = (0..5).map(|_| (0..37).map(|_| next()).collect()).collect();
        let one_by_one: Vecs<P> = c.iter().map(|c| (0..700).map(|i| dot::<P>(&m.iter().map(|m| m[i]).collect::<Vec<_>>(), c)).collect()).collect();
        let off = |a: &Vecs<P>| a.iter().flatten().zip(one_by_one.iter().flatten()).map(|(&x, &y)| hi::<P>(x - y).abs()).fold(0.0, f64::max);
        let got = times::<P>(&m, &c);
        assert_eq!((got.len(), got[0].len()), (5, 700));
        assert!(off(&got) < 1e-30, "{:e}", off(&got));
        c.swap(0, 1);
        assert!(off(&times::<P>(&m, &c)) > 1e-3);
        assert!(times::<P>(&m, &[]).is_empty());
    }
}
