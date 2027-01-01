//! The determinant of a mode matrix by elimination inside its staircase. A row of the multiple-shooting matrix reaches
//! two neighbouring nodes only, so the pivot's rows and columns stay in a window of 11 M by 14 M of the 63 M by 63 M.
use multidouble::linalg::clu_logdet;
use multishoot::mode::ModeMatrix;
use multishoot::DD;
use rayon::prelude::*;

/// (a + b) in double-double, both parts in, both parts out
#[inline(always)]
fn add(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    let s = a.0 + b.0;
    let v = s - a.0;
    let e = (a.0 - (s - v)) + (b.0 - v);
    let t = a.1 + b.1;
    let w = t - a.1;
    let f = (a.1 - (t - w)) + (b.1 - w);
    let e = e + t;
    let h = s + e;
    let l = (e - (h - s)) + f;
    let r = h + l;
    (r, l - (r - h))
}

/// a b - p, p = a b rounded: by a fused multiply-add where the build has it (a library call elsewhere), or by Dekker's halves
#[inline(always)]
fn error(a: f64, b: f64, p: f64) -> f64 {
    if cfg!(any(target_feature = "fma", target_arch = "aarch64")) {
        a.mul_add(b, -p)
    } else {
        by_halves(a, b, p)
    }
}

#[inline(always)]
fn by_halves(a: f64, b: f64, p: f64) -> f64 {
    let halves = |x: f64| {
        let t = 134217729.0 * x;
        let h = t - (t - x);
        (h, x - h)
    };
    let ((ah, al), (bh, bl)) = (halves(a), halves(b));
    ((ah * bh - p) + ah * bl + al * bh) + al * bl
}

#[inline(always)]
fn mul(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    let p = a.0 * b.0;
    let e = error(a.0, b.0, p) + (a.0 * b.1 + a.1 * b.0);
    let h = p + e;
    (h, e - (h - p))
}

fn inv(a: (f64, f64)) -> (f64, f64) {
    let x = (1.0 / a.0, 0.0);
    let two = |x: (f64, f64)| {
        let r = add((2.0, 0.0), mul((-a.0, -a.1), x));
        mul(x, r)
    };
    two(two(x))
}

type Col<'a> = [&'a mut [f64]; 4];

/// c -= l u for the rows r of one column: l the pivot column's multipliers, u the pivot row's entry. In a real matrix (a
/// real rate) the imaginary parts stay zero
fn update(c: Col, r: std::ops::Range<usize>, l: &[&[f64]; 4], ur: (f64, f64), ui: (f64, f64), real: bool) {
    let [rh, rl, ih, il] = c.map(|v| &mut v[r.clone()]);
    if real {
        update_real(rh, rl, l[0], l[1], ur)
    } else {
        update_complex(rh, rl, ih, il, l, ur, ui)
    }
}

#[inline(never)]
fn update_real(rh: &mut [f64], rl: &mut [f64], ar: &[f64], br: &[f64], u: (f64, f64)) {
    let n = rh.len();
    let (rl, ar, br) = (&mut rl[..n], &ar[..n], &br[..n]);
    for i in 0..n {
        (rh[i], rl[i]) = add((rh[i], rl[i]), mul((-ar[i], -br[i]), u));
    }
}

#[inline(never)]
fn update_complex(rh: &mut [f64], rl: &mut [f64], ih: &mut [f64], il: &mut [f64], l: &[&[f64]; 4], ur: (f64, f64), ui: (f64, f64)) {
    let n = rh.len();
    let (rl, ih, il) = (&mut rl[..n], &mut ih[..n], &mut il[..n]);
    let (ar, br, ai, bi) = (&l[0][..n], &l[1][..n], &l[2][..n], &l[3][..n]);
    for i in 0..n {
        let (x, y) = ((-ar[i], -br[i]), (-ai[i], -bi[i]));
        let r = add(add((rh[i], rl[i]), mul(x, ur)), mul((ai[i], bi[i]), ui));
        let m = add(add((ih[i], il[i]), mul(x, ui)), mul(y, ur));
        (rh[i], rl[i]) = r;
        (ih[i], il[i]) = m;
    }
}

/// (ln|det|, arg det in (-pi, pi]) of the matrix
pub fn logdet(m: ModeMatrix, par: bool) -> Result<(f64, f64), String> {
    eliminate(m, &mut [], par)
}

/// M^-1 v for the real columns v: (real, imaginary) parts of each, rounded to f64
pub fn solve(m: ModeMatrix, v: &[Vec<f64>], par: bool) -> Result<Vec<(Vec<f64>, Vec<f64>)>, String> {
    let zero = vec![0.0; m.n];
    let mut x: Vec<[Vec<f64>; 4]> = v.iter().map(|v| [v.clone(), zero.clone(), zero.clone(), zero.clone()]).collect();
    eliminate(m, &mut x, par)?;
    Ok(x.into_iter().map(|[a, _, b, _]| (a, b)).collect())
}

/// M v in double-double, and the largest row sum of |M_ij| |v_j|
pub fn product(m: &ModeMatrix, v: &[(f64, f64)]) -> (Vec<(DD, DD)>, f64) {
    let (mut r, mut size) = (vec![(DD::ZERO, DD::ZERO); m.n], vec![0f64; m.n]);
    for (j, &(x, y)) in v.iter().enumerate() {
        for i in 0..m.n {
            let (c, d) = m.at(i, j);
            if c.hi != 0.0 || d.hi != 0.0 {
                r[i].0 = r[i].0 + c.mul_f(x) - d.mul_f(y);
                r[i].1 = r[i].1 + c.mul_f(y) + d.mul_f(x);
                size[i] += c.hi.hypot(d.hi) * x.hypot(y);
            }
        }
    }
    (r, size.into_iter().fold(0.0, f64::max))
}

/// Gauss elimination with partial pivoting within the staircase; x is replaced by M^-1 x
fn eliminate(mut m: ModeMatrix, x: &mut [[Vec<f64>; 4]], par: bool) -> Result<(f64, f64), String> {
    let (n, ld) = (m.n, m.ld);
    let [rh, rl] = &mut m.re[..] else { return Err("staircase: 2 real parts".into()) };
    let [ih, il] = &mut m.im[..] else { return Err("staircase: 2 imaginary parts".into()) };
    let real = ih.iter().chain(il.iter()).all(|&v| v == 0.0);
    let mut cols: Vec<Col> = rh
        .chunks_mut(ld)
        .zip(rl.chunks_mut(ld))
        .zip(ih.chunks_mut(ld).zip(il.chunks_mut(ld)))
        .take(n)
        .map(|((a, b), (c, d))| [&mut a[..n], &mut b[..n], &mut c[..n], &mut d[..n]])
        .collect();
    // a row's last column and a column's last row, made monotone: outside them nothing is or becomes nonzero
    let (mut right, mut down) = (vec![0usize; n], vec![0usize; n]);
    for (j, c) in cols.iter().enumerate() {
        for i in 0..n {
            if c[0][i] != 0.0 || c[2][i] != 0.0 {
                right[i] = j;
                down[j] = i;
            }
        }
    }
    for i in 1..n {
        right[i] = right[i].max(right[i - 1]);
        down[i] = down[i].max(down[i - 1]);
    }
    let (mut ln, mut arg) = (0.0, 0.0);
    let mut l: [Vec<f64>; 4] = Default::default();
    let mut diag = Vec::with_capacity(n);
    for j in 0..n {
        let (rows, last) = (down[j] + 1, right[down[j]]);
        let (head, tail) = cols.split_at_mut(j + 1);
        let c = &mut head[j];
        let size = |i: usize| c[0][i].hypot(c[2][i]);
        let p = (j..rows).max_by(|&a, &b| size(a).total_cmp(&size(b))).ok_or("staircase: an empty column")?;
        if !(size(p) > 0.0 && size(p).is_finite()) {
            return Err(format!("staircase: pivot {j} is {}", size(p)));
        }
        if p != j {
            c.iter_mut().for_each(|v| v.swap(p, j));
            arg += std::f64::consts::PI;
        }
        let (pr, pi) = ((c[0][j], c[1][j]), (c[2][j], c[3][j]));
        ln += pr.0.hypot(pi.0).ln();
        arg += pi.0.atan2(pr.0);
        let q = inv(add(mul(pr, pr), mul(pi, pi)));
        let (vr, vi) = (mul(pr, q), mul((-pi.0, -pi.1), q));
        diag.push((vr, vi));
        for v in &mut l {
            v.clear();
            v.resize(rows - j - 1, 0.0);
        }
        for (k, i) in (j + 1..rows).enumerate() {
            let (a, b) = ((c[0][i], c[1][i]), (c[2][i], c[3][i]));
            let r = add(mul(a, vr), mul((-b.0, -b.1), vi));
            let s = add(mul(a, vi), mul(b, vr));
            (l[0][k], l[1][k], l[2][k], l[3][k]) = (r.0, r.1, s.0, s.1);
        }
        let l = [&l[0][..], &l[1][..], &l[2][..], &l[3][..]];
        let one = |c: &mut Col| {
            if p != j {
                c.iter_mut().for_each(|v| v.swap(p, j));
            }
            let (ur, ui) = ((c[0][j], c[1][j]), (c[2][j], c[3][j]));
            if ur.0 != 0.0 || ui.0 != 0.0 {
                update(c.each_mut().map(|v| &mut v[..]), j + 1..rows, &l, ur, ui, real);
            }
        };
        for v in x.iter_mut() {
            one(&mut v.each_mut().map(|p| &mut p[..]));
        }
        let tail = &mut tail[..last - j];
        if par && tail.len() > 200 {
            tail.par_iter_mut().with_min_len(64).for_each(one);
        } else {
            tail.iter_mut().for_each(one);
        }
    }
    for v in x.iter_mut() {
        for j in (0..n).rev() {
            let (r, i) = ((v[0][j], v[1][j]), (v[2][j], v[3][j]));
            let (vr, vi) = diag[j];
            let xr = add(mul(r, vr), mul((-i.0, -i.1), vi));
            let xi = add(mul(r, vi), mul(i, vr));
            (v[0][j], v[1][j], v[2][j], v[3][j]) = (xr.0, xr.1, xi.0, xi.1);
            let c = &cols[j];
            update(v.each_mut().map(|p| &mut p[..]), 0..j, &[&c[0][..j], &c[1][..j], &c[2][..j], &c[3][..j]], xr, xi, real);
        }
    }
    let t = std::f64::consts::TAU;
    let a = arg - t * (arg / t).round();
    Ok((ln, if a <= -std::f64::consts::PI { a + t } else { a }))
}

/// The mode matrix near a rate as a polynomial in the rate, through its values at real Chebyshev points of [a, b], where it
/// is real. For short spans: 16 points on 0.05..1.25 leave 0.5 in ln det at imaginary part 0.55
pub struct Interpolant {
    n: usize,
    ld: usize,
    pub span: (f64, f64),
    points: Vec<f64>,
    /// of each column, its first nonzero row and, for each point, the two parts from there to its last one
    cols: Vec<(usize, Vec<[Vec<f64>; 2]>)>,
}

impl Interpolant {
    /// matrix(rate) gives the two column-major parts and their leading dimension
    pub fn new<F: Fn(f64) -> Result<(Vec<Vec<f64>>, usize), String>>(n: usize, points: usize, span: (f64, f64), matrix: F) -> Result<Self, String> {
        let at = |k: usize| {
            let c = (std::f64::consts::PI * (k as f64 + 0.5) / points as f64).cos();
            0.5 * (span.0 + span.1) - 0.5 * (span.1 - span.0) * c
        };
        let mut s = Interpolant { n, ld: 0, span, points: (0..points).map(at).collect(), cols: vec![(0, vec![]); n] };
        for (k, &x) in s.points.iter().enumerate() {
            let (p, ld) = matrix(x)?;
            s.ld = ld;
            for (j, (first, c)) in s.cols.iter_mut().enumerate() {
                let v = &p[0][j * ld..j * ld + n];
                let a = v.iter().position(|&x| x != 0.0).ok_or("interpolant: an empty column")?;
                let b = v.iter().rposition(|&x| x != 0.0).unwrap();
                if k == 0 {
                    // a margin for entries that vanish at one point
                    *first = a.saturating_sub(8);
                    let e = (b + 9).min(n);
                    c.push([v[*first..e].to_vec(), p[1][j * ld + *first..j * ld + e].to_vec()]);
                } else {
                    let e = *first + c[0][0].len();
                    if a < *first || b >= e {
                        return Err(format!("interpolant: column {j} has other nonzero rows at rate {x}"));
                    }
                    c.push([v[*first..e].to_vec(), p[1][j * ld + *first..j * ld + e].to_vec()]);
                }
            }
        }
        Ok(s)
    }

    /// The matrix at a complex rate, by Lagrange's formula in double-double
    pub fn at(&self, rate: (f64, f64), par: bool) -> ModeMatrix {
        let cmul = |a: [(f64, f64); 2], b: [(f64, f64); 2]| {
            let neg = |x: (f64, f64)| (-x.0, -x.1);
            [add(mul(a[0], b[0]), neg(mul(a[1], b[1]))), add(mul(a[0], b[1]), mul(a[1], b[0]))]
        };
        let diff = |a: f64, b: f64| add((a, 0.0), (-b, 0.0));
        let l: Vec<[(f64, f64); 2]> = (0..self.points.len())
            .map(|k| {
                let mut v = [(1.0, 0.0), (0.0, 0.0)];
                for (_, &x) in self.points.iter().enumerate().filter(|v| v.0 != k) {
                    let d = inv(diff(self.points[k], x));
                    v = cmul(v, [mul(diff(rate.0, x), d), mul((rate.1, 0.0), d)]);
                }
                v
            })
            .collect();
        let (n, ld) = (self.n, self.ld);
        let mut m = ModeMatrix { n, ld, re: vec![vec![0.0; ld * n]; 2], im: vec![vec![0.0; ld * n]; 2] };
        let ([rh, rl], [ih, il]) = (&mut m.re[..], &mut m.im[..]) else { unreachable!() };
        let fill = |((first, c), ((a, b), (d, e))): (&(usize, Vec<[Vec<f64>; 2]>), ((&mut [f64], &mut [f64]), (&mut [f64], &mut [f64])))| {
            let r = *first..*first + c[0][0].len();
            let (a, b, d, e) = (&mut a[r.clone()], &mut b[r.clone()], &mut d[r.clone()], &mut e[r]);
            for (l, v) in l.iter().zip(c) {
                accumulate(a, b, &v[0], &v[1], l[0]);
                accumulate(d, e, &v[0], &v[1], l[1]);
            }
        };
        let parts = rh.chunks_mut(ld).zip(rl.chunks_mut(ld)).zip(ih.chunks_mut(ld).zip(il.chunks_mut(ld)));
        if par {
            self.cols.iter().zip(parts).collect::<Vec<_>>().into_par_iter().with_min_len(32).for_each(fill);
        } else {
            self.cols.iter().zip(parts).for_each(fill);
        }
        m
    }
}

/// c += v s for one column
#[inline(never)]
fn accumulate(ch: &mut [f64], cl: &mut [f64], vh: &[f64], vl: &[f64], s: (f64, f64)) {
    let n = ch.len();
    let (cl, vh, vl) = (&mut cl[..n], &vh[..n], &vl[..n]);
    for i in 0..n {
        (ch[i], cl[i]) = add((ch[i], cl[i]), mul((vh[i], vl[i]), s));
    }
}

/// By multidouble's elimination of the whole matrix. `ModeMatrix::logdet` keeps to the staircase, so it checks nothing here.
pub fn whole_logdet(m: ModeMatrix, par: bool) -> Result<(f64, f64), String> {
    let parts = "ModeMatrix: 2 parts of each kind".to_string();
    let [rh, rl]: [Vec<f64>; 2] = m.re.try_into().map_err(|_| parts.clone())?;
    let [ih, il]: [Vec<f64>; 2] = m.im.try_into().map_err(|_| parts)?;
    let (ln, arg, _, _) = clu_logdet(m.n, m.ld, rh, rl, ih, il, par)?;
    Ok((ln, arg))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A matrix whose rows reach two neighbouring blocks of q, as a multiple-shooting matrix's, with random entries
    fn stairs(q: usize, blocks: usize, real: bool, seed: u64) -> ModeMatrix {
        let (n, ld, mut s) = (q * blocks, (q * blocks).next_multiple_of(8), seed);
        let mut next = || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 52) as f64 - 1.0
        };
        let mut m = ModeMatrix { n, ld, re: vec![vec![0.0; ld * n]; 2], im: vec![vec![0.0; ld * n]; 2] };
        for j in 0..n {
            for i in (j / q).saturating_sub(1) * q..((j / q + 1) * q).min(n) {
                let at = j * m.ld + i;
                (m.re[0][at], m.re[1][at]) = (next(), 1e-17 * next());
                if !real {
                    (m.im[0][at], m.im[1][at]) = (next(), 1e-17 * next());
                }
            }
        }
        m
    }

    #[test]
    fn the_staircase_has_the_whole_matrix_determinant_and_solution() {
        for real in [true, false] {
            let make = || stairs(7, 5, real, 3);
            let (a, b) = (logdet(make(), false).unwrap(), whole_logdet(make(), false).unwrap());
            assert!((a.0 - b.0).abs() < 1e-12 && ((a.1 - b.1) / 2.0).sin().abs() < 1e-12, "{a:?} {b:?}");
            let mut other = make();
            other.re[0][0] *= 1.001;
            assert!((logdet(other, false).unwrap().0 - b.0).abs() > 1e-6);
            let v: Vec<f64> = (0..35).map(|i| (i as f64).sin()).collect();
            let x = &solve(make(), &[v.clone()], false).unwrap()[0];
            let x: Vec<(f64, f64)> = x.0.iter().copied().zip(x.1.iter().copied()).collect();
            let (r, size) = product(&make(), &x);
            assert!(r.iter().zip(&v).all(|(r, v)| (r.0.hi - v).hypot(r.1.hi) < 1e-14 * size));
        }
    }

    #[test]
    fn a_quadratic_matrix_is_its_interpolant_through_three_rates() {
        let (n, m) = (35, [1, 2, 3].map(|s| stairs(7, 5, true, s)));
        let at = |x: f64| {
            let e = |i: usize| (0..3).rev().fold((0.0, 0.0), |s, k| add(mul(s, (x, 0.0)), (m[k].re[0][i], m[k].re[1][i])));
            let v: Vec<(f64, f64)> = (0..m[0].re[0].len()).map(e).collect();
            Ok((vec![v.iter().map(|v| v.0).collect(), v.iter().map(|v| v.1).collect()], m[0].ld))
        };
        let p = Interpolant::new(n, 3, (0.2, 0.8), at).unwrap();
        // at i/2: m0 - m2 / 4 + i m1 / 2
        let a = p.at((0.0, 0.5), false);
        for i in 0..m[0].re[0].len() {
            assert!((a.re[0][i] - (m[0].re[0][i] - 0.25 * m[2].re[0][i])).abs() < 1e-15);
            assert!((a.im[0][i] - 0.5 * m[1].re[0][i]).abs() < 1e-15);
        }
    }

    #[test]
    fn the_products_error_is_exact_without_a_fused_multiply_add() {
        for (a, b) in [(1.0 + f64::EPSILON, 1.0 - f64::EPSILON), (std::f64::consts::PI, -std::f64::consts::E * 1e-9), (3e200, 7e-180)] {
            assert_eq!(by_halves(a, b, a * b), a.mul_add(b, -(a * b)));
        }
    }
}
