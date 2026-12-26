//! The shooting system in the harmonics of t up to a chosen one: the products still on all M points, the unknowns and
//! the rows projected (S. A. Orszag, J. Atmos. Sci. 28 (1971) 1074; M / 3 is his 2/3 rule). The harmonics above are
//! zero in every unknown. An ingoing wave of harmonic h is focused into the centre by a factor that grows fast with h
//! (notes/RT_LARGE_D.md), so a residual in the grid's top harmonics moves the centre by that factor.
use super::*;
use crate::strong::rsqrt;
use multishoot::periodic::sin_cos_pi_od;
use multisolver::subspace::{weak_subspace, Factors};
use multidouble::dot::dd_matmul;
use multidouble::linalg::ld_for;
use multidouble::od::OD;
use multidouble::precision::TransposeSolve;
use rayon::prelude::*;
use std::sync::RwLock;

/// the high and the low parts of double-doubles
type Pairs = (Vec<f64>, Vec<f64>);

pub fn pairs<'a, P: Precision<Native>>(x: impl Iterator<Item = &'a P::Scalar>) -> Pairs
where
    P::Scalar: 'a,
{
    x.map(|&x| P::to_dd(x)).map(|x| (x.hi, x.lo)).unzip()
}

/// E^T F(E y) = 0, E's columns the orthonormal harmonics of each field
pub struct Galerkin<'a, P: Precision<Native>, const B: usize> {
    sh: &'a Shooting<Rt<B>, B>,
    /// per parity: the harmonics' numbers in half waves of t, and their values, by harmonic then point
    basis: [(Vec<i64>, Vec<Vec<P::Scalar>>); 2],
    /// the values in double-double, and their transpose, for `dd_matmul`
    dd: [[Pairs; 2]; 2],
    /// (first unknown, first coefficient, parity) of each field, of the unknowns and of the rows
    cols: Vec<(usize, usize, usize)>,
    rows: Vec<(usize, usize, usize)>,
    n: usize,
}

impl<'a, P: Precision<Native>, const B: usize> Galerkin<'a, P, B> {
    /// top: the largest harmonic kept, in half waves of t (2 h for h whole waves)
    pub fn new(sh: &'a Shooting<Rt<B>, B>, top: usize) -> Result<Self, String> {
        let m = 8 * B;
        if top < 2 || top > m {
            return Err(format!("--harm: 1 to {}", m / 2));
        }
        let scalar = |x: OD| P::new(&x.x[..P::PARTS]);
        let basis = [0, 1].map(|par| {
            let (mut ks, mut v) = (vec![], vec![]);
            for k in (par..=top).step_by(2) {
                let w = if k == 0 || k == m { 1.0 } else { 2.0 };
                let w = (OD::from_f64(w) / OD::from_f64(m as f64)).sqrt();
                let at = |j: usize| sin_cos_pi_od((k * j) as i64, m as i64);
                ks.push(k as i64);
                v.push((0..m).map(|j| scalar(at(j).1 * w)).collect::<Vec<_>>());
                if k != 0 && k != m {
                    ks.push(-(k as i64));
                    v.push((0..m).map(|j| scalar(at(j).0 * w)).collect());
                }
            }
            (ks, v)
        });
        let field = |f: usize| usize::from(f >= eqs::S4);
        let place = |par: Vec<usize>| {
            let mut at = 0;
            let v: Vec<_> = par.iter().enumerate().map(|(b, &p)| {
                let c = (b * m, at, p);
                at += basis[p].0.len();
                c
            }).collect();
            (v, at)
        };
        let mut pc = vec![0, 0, 1];
        (0..sh.k()).for_each(|_| pc.extend((0..NF).map(field)));
        pc.extend([0, 0, 0, 1]);
        let (cols, nc) = place(pc);
        let (rows, nr) = place((0..NF * (sh.k() + 1)).map(|i| field(i % NF)).collect());
        if nc != nr {
            return Err(format!("{nc} coefficients, {nr} rows"));
        }
        let dd = [0, 1].map(|p| {
            let e: &Vec<Vec<P::Scalar>> = &basis[p].1;
            [pairs::<P>(e.iter().flatten()), pairs::<P>((0..m).flat_map(|j| e.iter().map(move |e| &e[j])))]
        });
        Ok(Galerkin { sh, basis, dd, cols, rows, n: nc + 1 })
    }

    /// The fields of `at` (one tuple a field: where it starts in x, where in the result, its parity), m values each, times the basis
    /// or its transpose
    fn by_dd(&self, at: impl Iterator<Item = (usize, usize, usize)> + Clone, x: &[P::Scalar], transposed: bool, y: &mut [P::Scalar]) {
        for p in [0, 1] {
            let at = at.clone().filter(|a| a.2 == p);
            let (points, kept, fields) = (8 * B, self.basis[p].1.len(), at.clone().count());
            let (from, to) = if transposed { (points, kept) } else { (kept, points) };
            let (h, l) = pairs::<P>(at.clone().flat_map(|(i, _, _)| &x[i..i + from]));
            let e = &self.dd[p][usize::from(transposed)];
            let (h, l) = dd_matmul(fields, from, to, (&h, &l), (&e.0, &e.1), true);
            for (q, (_, i, _)) in at.enumerate() {
                y[i..i + to].iter_mut().zip(h[q * to..].iter().zip(&l[q * to..])).for_each(|(y, (&hi, &lo))| *y = P::from_dd(DD { hi, lo }));
            }
        }
    }

    fn down(&self, at: &[(usize, usize, usize)], x: &[P::Scalar]) -> Vec<P::Scalar> {
        let m = 8 * B;
        let mut y = vec![P::ZERO; self.n];
        y[self.n - 1] = x[x.len() - 1];
        if P::PARTS == 2 {
            self.by_dd(at.iter().copied(), x, true, &mut y);
            return y;
        }
        for &(i, c, p) in at {
            for (k, e) in self.basis[p].1.iter().enumerate() {
                y[c + k] = P::dot(e.iter().copied().zip(x[i..i + m].iter().copied()));
            }
        }
        y
    }

    /// the coefficients of a state's harmonics
    pub fn coefficients(&self, z: &[Vec<f64>]) -> Vec<Vec<f64>> {
        let x: Vec<P::Scalar> = (0..z[0].len()).map(|i| P::new(&z.iter().map(|p| p[i]).collect::<Vec<_>>())).collect();
        split::<P>(&self.down(&self.cols, &x))
    }

    fn up(&self, at: &[(usize, usize, usize)], y: &[P::Scalar]) -> Vec<P::Scalar> {
        let mut x = vec![P::ZERO; self.sh.len()];
        *x.last_mut().unwrap() = y[self.n - 1];
        if P::PARTS == 2 {
            self.by_dd(at.iter().map(|&(i, c, p)| (c, i, p)), y, false, &mut x);
            return x;
        }
        for &(i, c, p) in at {
            let e = &self.basis[p].1;
            for j in 0..8 * B {
                x[i + j] = P::dot((0..e.len()).map(|k| (e[k][j], y[c + k])));
            }
        }
        x
    }

    /// the state of the coefficients
    pub fn state(&self, y: &[&[f64]]) -> Vec<Vec<f64>> {
        let y: Vec<P::Scalar> = (0..self.n).map(|i| P::new(&y.iter().map(|p| p[i]).collect::<Vec<_>>())).collect();
        split::<P>(&self.up(&self.cols, &y))
    }

    /// J v in the harmonics, at the state with the parts z on the points
    pub fn along(&self, z: &[&[f64]], v: &[P::Scalar]) -> Result<Vec<P::Scalar>, String> {
        let v = split::<P>(&self.up(&self.cols, v));
        let f = Jvp::<P>::jvp(self.sh, z, &v.iter().map(|v| &v[..]).collect::<Vec<_>>(), false)?;
        Ok(self.down(&self.rows, &f))
    }

    /// J^-1 b for each b, or J^-T b, from the factors of J on the points. Every harmonic must be kept
    pub fn solves(&self, lu: &MixedLu, b: &[Vec<P::Scalar>], transposed: bool) -> Vec<Vec<P::Scalar>> {
        let (from, to) = if transposed { (&self.cols, &self.rows) } else { (&self.rows, &self.cols) };
        let n = self.n;
        let (mut hi, mut lo) = (vec![0.0; n * b.len()], vec![0.0; n * b.len()]);
        hi.par_chunks_mut(n).zip(lo.par_chunks_mut(n)).zip(b).for_each(|((hi, lo), b)| {
            for ((h, l), v) in hi.iter_mut().zip(lo).zip(self.up(from, b)) {
                let v = P::to_dd(v);
                (*h, *l) = (v.hi, v.lo);
            }
        });
        lu.solve_many(&mut hi, &mut lo, b.len(), transposed, true);
        hi.par_chunks(n).zip(lo.par_chunks(n)).map(|(h, l)| self.down(to, &h.iter().zip(l).map(|(&h, &l)| P::from_dd(DD { hi: h, lo: l })).collect::<Vec<_>>())).collect()
    }

    /// what unknown i is: its place, field and harmonic
    pub fn name(&self, i: usize) -> String {
        let Some(b) = self.cols.iter().rposition(|c| c.1 <= i).filter(|_| i + 1 < self.n) else { return "mu".into() };
        let k = self.basis[self.cols[b].2].0[i - self.cols[b].1];
        let (at, f) = match b {
            0..3 => ("0".into(), ["d2", "d3", "d4"][b]),
            _ if b < 3 + NF * self.sh.k() => {
                (format!("{}", self.sh.nodes[(b - 3) / NF]), ["w", "s2", "d2", "s3", "d3", "s4", "d4"][(b - 3) % NF])
            }
            _ => ("1".into(), ["p2", "m2", "m3", "m4"][b - 3 - NF * self.sh.k()]),
        };
        format!("{f}({at}) harmonic {}", k.abs() as f64 / 2.0)
    }
}

fn join<P: Precision<Native>>(x: &[&[f64]]) -> Vec<P::Scalar> {
    (0..x[0].len()).map(|i| P::new(&x.iter().map(|p| p[i]).collect::<Vec<_>>())).collect()
}

fn split<P: Precision<Native>>(x: &[P::Scalar]) -> Vec<Vec<f64>> {
    (0..P::PARTS).map(|q| x.iter().map(|&v| P::part(v, q)).collect()).collect()
}

impl<P: Precision<Native>, const B: usize> Problem<P> for Galerkin<'_, P, B> {
    fn len(&self) -> usize {
        self.n
    }
    fn residual(&self, y: &[&[f64]], par: bool) -> Result<Vec<P::Scalar>, String> {
        let z = self.state(y);
        let f = self.sh.residual::<P>(&z.iter().map(|v| &v[..]).collect::<Vec<_>>(), par)?;
        Ok(self.down(&self.rows, &f))
    }
    fn jacobian(&self, y: &[&[f64]], par: bool) -> Result<(Vec<Vec<f64>>, usize), String> {
        let z = self.state(y);
        let (c, ld) = self.sh.jacobian::<P>(&z.iter().map(|v| &v[..]).collect::<Vec<_>>(), par)?;
        let (m, l, lr) = (8 * B, self.sh.len(), ld_for(self.n));
        let one = [vec![P::ONE]];
        // each field's columns combined, then their rows
        let fields: Vec<(usize, usize, &[Vec<P::Scalar>])> =
            self.cols.iter().map(|&(i, c, p)| (i, c, &self.basis[p].1[..])).chain([(l - 1, self.n - 1, &one[..])]).collect();
        let jobs: Vec<(usize, usize, &[P::Scalar])> =
            fields.iter().flat_map(|&(i, c, e)| e.iter().enumerate().map(move |(k, v)| (i, c + k, &v[..]))).collect();
        let done: Vec<Vec<P::Scalar>> = jobs
            .par_iter()
            .map(|&(i, _, e)| {
                let mut x = vec![P::ZERO; l];
                for b in (0..l).step_by(m) {
                    let r = b..(b + m).min(l);
                    if (0..e.len()).all(|j| c[0][(i + j) * ld + r.start..(i + j) * ld + r.end].iter().all(|&v| v == 0.0)) {
                        continue;
                    }
                    for a in r {
                        let at = |j: usize| P::new(&c.iter().map(|p| p[(i + j) * ld + a]).collect::<Vec<_>>());
                        x[a] = P::dot(e.iter().enumerate().map(|(j, &v)| (v, at(j))));
                    }
                }
                self.down(&self.rows, &x)
            })
            .collect();
        let mut out = vec![vec![0.0; lr * self.n]; P::PARTS];
        for (&(_, k, _), x) in jobs.iter().zip(&done) {
            for (a, &v) in x.iter().enumerate() {
                (0..P::PARTS).for_each(|q| out[q][k * lr + a] = P::part(v, q));
            }
        }
        Ok((out, lr))
    }
}

/// The system at a fixed Delta = 4 pi mu + 2 pi <d3(0)>: mu follows from the other unknowns, and in its place stands R, with F = R w for
/// a unit vector w. At the left null vector of the other columns, which `turn` finds, R is the one residual they cannot take away.
/// Without `start` it is the system itself.
pub struct Held<'a, 'b, P: Precision<Native>, const B: usize> {
    g: &'b Galerkin<'a, P, B>,
    /// Delta / 4 pi, w, the w of the next Jacobian, and dF/dmu of the last one
    at: RwLock<Option<(P::Scalar, Vec<P::Scalar>, Vec<P::Scalar>, Vec<P::Scalar>)>>,
}

impl<'a, 'b, P: TransposeSolve<Native>, const B: usize> Held<'a, 'b, P, B> {
    pub fn new(g: &'b Galerkin<'a, P, B>) -> Self {
        Held { g, at: RwLock::new(None) }
    }
    /// the coefficient of d3(0)'s mean, and what mu changes by for a unit of it
    fn mean(&self) -> (usize, P::Scalar) {
        (self.g.cols[1].1, P::from_dd(DD::from_f64(-0.5)) * rsqrt::<P>(P::from_dd(DD::from_f64(8.0 * B as f64))))
    }
    /// Delta fixed at x's own, mu's place in x taken by R = 0; w is the last equation, or random until the first `turn`
    pub fn start(&self, x: &mut [P::Scalar], last: bool) {
        let n = self.g.n;
        let (c, by) = self.mean();
        let mut seed = 5u64;
        let mut w: Vec<P::Scalar> = (0..n).map(|i| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            let v = (seed >> 11) as f64 / (1u64 << 52) as f64 - 1.0;
            P::from_dd(DD::from_f64(if !last { v } else if i + 1 == n { 1.0 } else { 0.0 }))
        }).collect();
        unit::<P>(&mut w);
        *self.at.write().unwrap() = Some((x[n - 1] - by * x[c], w.clone(), w, vec![]));
        x[n - 1] = P::ZERO;
    }
    /// w for the next Jacobian: the left null vector, by the factors; and its cosine with the last w
    pub fn turn(&self, solve_t: impl Fn(&[P::Scalar]) -> Vec<P::Scalar>) -> f64 {
        let mut e = vec![P::ZERO; self.g.n];
        e[self.g.n - 1] = -P::ONE;
        let mut w = solve_t(&e);
        unit::<P>(&mut w);
        let mut at = self.at.write().unwrap();
        let a = at.as_mut().unwrap();
        a.2 = w;
        P::to_dd(P::dot(a.1.iter().copied().zip(a.2.iter().copied()))).hi
    }
    pub fn next(&self) {
        if let Some(a) = self.at.write().unwrap().as_mut() {
            a.1 = a.2.clone();
        }
    }
    /// dR/dDelta along the solutions at a fixed Delta, by the factors
    pub fn slope(&self, solve: impl Fn(&[P::Scalar]) -> Vec<P::Scalar>) -> f64 {
        let at = self.at.read().unwrap();
        -P::to_dd(solve(&at.as_ref().unwrap().3)[self.g.n - 1]).hi / (4.0 * std::f64::consts::PI)
    }
    /// Delta changed by d, the other unknowns by the solution's derivative times d
    pub fn shift(&self, x: &mut [P::Scalar], solve: impl Fn(&[P::Scalar]) -> Vec<P::Scalar>, d: f64) {
        let d = P::from_dd(DD::from_f64(d) / (DD::TWO_PI * DD::from_f64(2.0)));
        let mut at = self.at.write().unwrap();
        let a = at.as_mut().unwrap();
        a.0 = a.0 + d;
        x.iter_mut().zip(solve(&a.3)).for_each(|(x, v)| *x = *x - d * v);
    }
    /// the other one's Delta and w, in this precision
    pub fn copy<Q: TransposeSolve<Native>>(&self, other: &Held<Q, B>) {
        let to = |v: Q::Scalar| P::from_dd(Q::to_dd(v));
        *self.at.write().unwrap() = other.at.read().unwrap().as_ref().map(|a| {
            let w: Vec<P::Scalar> = a.1.iter().map(|&v| to(v)).collect();
            (to(a.0), w.clone(), w, vec![])
        });
    }
    /// the other one's dF/dmu
    pub fn derivative<Q: TransposeSolve<Native>>(&self, other: &Held<Q, B>) {
        if let (Some(a), Some(b)) = (self.at.write().unwrap().as_mut(), other.at.read().unwrap().as_ref()) {
            a.3 = b.3.iter().map(|&v| P::from_dd(Q::to_dd(v))).collect();
        }
    }
    /// J v, at the state with the parts z on the points
    pub fn along(&self, z: &[&[f64]], v: &[P::Scalar]) -> Result<Vec<P::Scalar>, String> {
        let at = self.at.read().unwrap();
        let Some(a) = at.as_ref() else { return self.g.along(z, v) };
        let (c, by) = self.mean();
        let (mut u, r) = (v.to_vec(), v[v.len() - 1]);
        *u.last_mut().unwrap() = by * v[c];
        let mut f = self.g.along(z, &u)?;
        f.iter_mut().zip(&a.1).for_each(|(f, &w)| *f = *f - r * w);
        Ok(f)
    }
    /// the system's unknowns
    pub fn whole(&self, x: &[P::Scalar]) -> Vec<P::Scalar> {
        let mut y = x.to_vec();
        if let Some(a) = self.at.read().unwrap().as_ref() {
            let (c, by) = self.mean();
            *y.last_mut().unwrap() = a.0 + by * x[c];
        }
        y
    }
}

fn unit<P: Precision<Native>>(w: &mut [P::Scalar]) {
    let s = rsqrt::<P>(P::dot(w.iter().map(|&v| (v, v))));
    w.iter_mut().for_each(|v| *v = *v * s);
}

impl<P: TransposeSolve<Native>, const B: usize> Problem<P> for Held<'_, '_, P, B> {
    fn len(&self) -> usize {
        self.g.n
    }
    fn residual(&self, x: &[&[f64]], par: bool) -> Result<Vec<P::Scalar>, String> {
        let x = join::<P>(x);
        let mut f = self.g.residual(&split::<P>(&self.whole(&x)).iter().map(|v| &v[..]).collect::<Vec<_>>(), par)?;
        if let Some(a) = self.at.read().unwrap().as_ref() {
            let r = x[x.len() - 1];
            f.iter_mut().zip(&a.1).for_each(|(f, &w)| *f = *f - r * w);
        }
        Ok(f)
    }
    fn jacobian(&self, x: &[&[f64]], par: bool) -> Result<(Vec<Vec<f64>>, usize), String> {
        let y = split::<P>(&self.whole(&join::<P>(x)));
        let (mut out, ld) = self.g.jacobian(&y.iter().map(|v| &v[..]).collect::<Vec<_>>(), par)?;
        if let Some(a) = self.at.write().unwrap().as_mut() {
            let n = self.g.n;
            let (c, by) = self.mean();
            let col = |out: &[Vec<f64>], j: usize| (0..n).map(|i| P::new(&out.iter().map(|p| p[j * ld + i]).collect::<Vec<_>>())).collect::<Vec<_>>();
            let (mu, mean) = (col(&out, n - 1), col(&out, c));
            for i in 0..n {
                let v = mean[i] + by * mu[i];
                for (q, p) in out.iter_mut().enumerate() {
                    (p[c * ld + i], p[(n - 1) * ld + i]) = (P::part(v, q), P::part(-a.1[i], q));
                }
            }
            a.3 = mu;
        }
        Ok((out, ld))
    }
}

/// --harm=h as the half waves of t it keeps (every harmonic by default)
pub fn top(o: &Opts, m: usize) -> Result<usize, String> {
    let h = o.kw.get("harm").map_or(Ok(m as f64 / 2.0), |v| v.parse::<f64>().map_err(|e| format!("--harm: {e}")))?;
    Ok((2.0 * h).round() as usize)
}

/// Newton's method in the harmonics kept, with exact Jacobians in P
pub fn solve_in<P: Precision<Native>, const B: usize>(s: &StateFile, o: &Opts, np: usize) -> Result<Solved, String> {
    let sh = layout::<B>(s, o)?;
    let (tol, bar) = if np == 4 { (1e-55, 1e-45) } else { (5e-28, 1e-24) };
    let g = Galerkin::<P, B>::new(&sh, top(o, s.m)?)?;
    let mut y = g.coefficients(&s.parts(np));
    let t = Instant::now();
    let opts = NewtonOpts { tol, floor_cut: 10.0, max_iter: o.iter, ..Default::default() };
    let r = multisolver::newton::newton::<P, _>(&g, &mut y, &opts)?;
    let list = |v: &[f64]| v.iter().map(|v| format!("{v:.1e}")).collect::<Vec<_>>().join(" ");
    println!("  Newton |F| {}; |dz| {}; scale {}; {:?}; {} unknowns, {:.1} s", list(&r.fnorm), list(&r.dz_bar), list(&r.scale), r.stop, g.n, t.elapsed().as_secs_f64());
    let z = g.state(&y.iter().map(|v| &v[..]).collect::<Vec<_>>());
    Ok((StateFile { z, ..s.clone() }, r.converged || *r.fnorm.last().unwrap() < bar, r.first_contraction(), f64::NAN, String::new()))
}

/// The system in unknowns whose columns of J have a 2-norm between 1/2 and 1 (A. van der Sluis, Numer. Math. 14 (1969) 14)
struct Scaled<'a, 'b, P: Precision<Native>, const B: usize> {
    g: &'a Galerkin<'b, P, B>,
    /// the unknowns over the scaled ones, powers of 2
    scale: Vec<f64>,
}

impl<'a, 'b, P: Precision<Native>, const B: usize> Scaled<'a, 'b, P, B> {
    fn new(g: &'a Galerkin<'b, P, B>, y: &[&[f64]]) -> Result<Self, String> {
        let (c, ld) = g.jacobian(y, true)?;
        let norm = |k: usize| c[0][k * ld..k * ld + g.n].iter().map(|v| v * v).sum::<f64>().sqrt();
        Ok(Scaled { g, scale: (0..g.n).map(|k| (-norm(k).log2().ceil()).exp2()).collect() })
    }
    fn times(&self, y: &[&[f64]], inverse: bool) -> Vec<Vec<f64>> {
        y.iter().map(|p| p.iter().zip(&self.scale).map(|(v, s)| if inverse { v / s } else { v * s }).collect()).collect()
    }
}

impl<P: Precision<Native>, const B: usize> Problem<P> for Scaled<'_, '_, P, B> {
    fn len(&self) -> usize {
        self.g.n
    }
    fn residual(&self, y: &[&[f64]], par: bool) -> Result<Vec<P::Scalar>, String> {
        self.g.residual(&self.times(y, false).iter().map(|v| &v[..]).collect::<Vec<_>>(), par)
    }
    fn jacobian(&self, y: &[&[f64]], par: bool) -> Result<(Vec<Vec<f64>>, usize), String> {
        let (mut c, ld) = self.g.jacobian(&self.times(y, false).iter().map(|v| &v[..]).collect::<Vec<_>>(), par)?;
        for p in &mut c {
            p.chunks_mut(ld).zip(&self.scale).for_each(|(v, s)| v.iter_mut().for_each(|a| *a *= s));
        }
        Ok((c, ld))
    }
}

/// With --scaled=1 of J with its columns scaled to norm 1. Then the size of one more Newton step at the state: |dz| in the unknowns
/// and in the scaled ones, and Delta's part.
fn sigma_in<P: TransposeSolve<Native>, const B: usize>(s: &StateFile, o: &Opts, np: usize) -> Result<(), String> {
    let sh = layout::<B>(s, o)?;
    let int = |k: &str, d: usize| o.kw.get(k).map_or(Ok(d), |v| v.parse::<usize>().map_err(|e| format!("--{k}: {e}")));
    let (w, sweeps, top) = (int("weak", 4)?, int("sweeps", 3)?, top(o, s.m)?);
    let g = Galerkin::<P, B>::new(&sh, top)?;
    let y = g.coefficients(&s.parts(np));
    let at: Vec<&[f64]> = y.iter().map(|v| &v[..]).collect();
    let sc = if o.kw.contains_key("scaled") { Scaled::new(&g, &at)? } else { Scaled { g: &g, scale: vec![1.0; g.n] } };
    let to = sc.times(&at, true);
    let to: Vec<&[f64]> = to.iter().map(|v| &v[..]).collect();
    let f = Factors::<P>::new(&sc, &to, true)?;
    let (v, sv) = weak_subspace(&f, w, sweeps, 1);
    let big = |v: &[f64]| (0..v.len()).max_by(|&a, &b| v[a].abs().total_cmp(&v[b].abs())).unwrap();
    println!("svals {} {} M {} harm {} last {} unknowns {} norm1 {:.2e} smallest {} at {}", pname(s.w), s.d.hi, s.m, top as f64 / 2.0, sh.eq.last, g.n, f.norm1,
        sv.iter().map(|x| format!("{x:.3e}")).collect::<Vec<_>>().join(" "),
        v.iter().map(|x| g.name(big(x))).collect::<Vec<_>>().join(", "));
    let r = sc.residual(&to, true)?;
    let dz: Vec<f64> = f.solve(&r).iter().map(|&v| -P::part(v, 0)).collect();
    let max = |x: &mut dyn Iterator<Item = f64>| x.fold(0.0, |a: f64, v| a.max(v.abs()));
    let full: Vec<f64> = dz.iter().zip(&sc.scale).map(|(v, s)| v * s).collect();
    let moved = |h: f64| {
        let mut z = y.clone();
        z[0].iter_mut().zip(&full).for_each(|(a, d)| *a += h * d);
        delta(&StateFile { z: g.state(&z.iter().map(|v| &v[..]).collect::<Vec<_>>()), ..s.clone() }).hi
    };
    // Delta is linear in the unknowns but for mu, so one step long enough for f64 shows its part
    let h = 1e-6 / max(&mut full.iter().copied());
    println!("step |F| {:.1e}, |dz| {:.1e} at {}, scaled {:.1e} at {}, dDelta {:.1e}", max(&mut r.iter().map(|&v| P::part(v, 0))),
        max(&mut full.iter().copied()), g.name(big(&full)), max(&mut dz.iter().copied()), g.name(big(&dz)), (moved(h) - moved(0.0)) / h);
    Ok(())
}

/// the smallest singular values of the Jacobian and the largest unknown of each one's direction
pub fn sigma<const B: usize>(s: &StateFile, o: &Opts) -> Result<(), String> {
    if o.quad {
        sigma_in::<Quad, B>(s, o, 4)
    } else {
        sigma_in::<Double, B>(s, o, 2)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `up` and `down` in double-double against their sums one by one, and `down` after `up` against the coefficients it began with, with
    /// the harmonics cut and not. A coefficient off by 1e-25 must show.
    #[test]
    fn the_basis_and_its_transpose() {
        let sh = Shooting::new(Rt::<2>::new(DD::from_f64(8.5), 8, 8, 0.1, 0.9), vec![0.1, 0.5, 0.9], 8);
        for top in [10, 16] {
            let g = Galerkin::<Double, 2>::new(&sh, top).unwrap();
            let mut y: Vec<DD> = (0..g.n).map(|i| DD::from_f64((i as f64 + 0.3).sin()) / DD::from_f64(3.0)).collect();
            let x = g.up(&g.cols, &y);
            let back = g.down(&g.cols, &x);
            let off = |a: DD, b: DD| (a - b).hi.abs();
            let worst = |y: &[DD]| {
                g.cols.iter().fold(off(x[x.len() - 1], y[g.n - 1]), |worst, &(i, c, p)| {
                    let e = &g.basis[p].1;
                    let up = |j: usize| <Double as Precision<Native>>::dot((0..e.len()).map(|k| (e[k][j], y[c + k])));
                    let down = |k: usize| <Double as Precision<Native>>::dot(e[k].iter().copied().zip(x[i..i + 16].iter().copied()));
                    let a = (0..16).map(|j| off(x[i + j], up(j))).fold(worst, f64::max);
                    (0..e.len()).map(|k| off(back[c + k], down(k)).max(off(back[c + k], y[c + k]))).fold(a, f64::max)
                })
            };
            assert!(worst(&y) < 1e-30, "{:e}", worst(&y));
            let i = g.cols[4].1 + 3;
            y[i] = y[i] + DD::from_f64(1e-25);
            assert!(worst(&y) > 1e-26);
        }
    }
}
