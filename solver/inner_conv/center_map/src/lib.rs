//! At D = infinity the field equations are a recursion in the powers of u: the harmonics of Y at the center and omega fix every later
//! coefficient. This returns the coefficient of v^(J+1), v = u/(u + a), which is zero at a solution, with its exact derivatives.
//!
//!     (2k+1 + i nu omega) Y_k = P[c Z]_k,   (2k+2 + i nu omega) Z_k = P[c B]_k,   B_k = 2(k+1) Y_(k+1) + P[E Y]_k,
//!     E = P[Y^2]/2,   2(k+1) c_(k+1) = P[E c]_k
//!
//! P keeps the odd harmonics to M, or the even ones to M + 1. Products are formed on a grid of half a period that has no aliasing.

use multidouble::big::Big;

/// cos and -sin of nu theta_i on the first half of the grid, [part][harmonic][point] and [part][point][harmonic]
struct Table<const N: usize> {
    rows: [Vec<Vec<Big<N>>>; 2],
    cols: [Vec<Vec<Big<N>>>; 2],
}

struct Trig<const N: usize> {
    odd: Table<N>,
    even: Table<N>,
    /// grid points on half a period, theta_i = pi i / g
    g: usize,
}

fn cos_sin<const N: usize>(p: usize, q: usize) -> (Big<N>, Big<N>) {
    let x = pi::<N>() * Big::from_u64(p as u64) / Big::from_u64(q as u64);
    let (mut c, mut s, mut t, mut k) = (Big::ZERO, Big::ZERO, Big::<N>::ONE, 0u64);
    while !t.is_zero() && t.exponent() > -64 * N as i64 - 8 {
        match k % 4 {
            0 => c = c + t,
            1 => s = s + t,
            2 => c = c - t,
            _ => s = s - t,
        }
        k += 1;
        t = (t * x).div_u64(k);
    }
    (c, s)
}

/// Machin's formula
fn pi<const N: usize>() -> Big<N> {
    let atan = |q: u64| {
        let (mut t, mut sum, mut k) = (Big::<N>::ONE.div_u64(q), Big::<N>::ZERO, 0u64);
        while !t.is_zero() && t.exponent() > -64 * N as i64 - 8 {
            let x = t.div_u64(2 * k + 1);
            sum = if k % 2 == 0 { sum + x } else { sum - x };
            t = t.div_u64(q * q);
            k += 1;
        }
        sum
    };
    Big::from_u64(16) * atan(5) - Big::from_u64(4) * atan(239)
}

impl<const N: usize> Trig<N> {
    fn new(m: usize) -> Self {
        let (k, g) = ((m + 1) / 2, (3 * m + 5) / 2);
        let turns: Vec<_> = (0..2 * g).map(|p| cos_sin::<N>(p, g)).collect();
        let half = g / 2 + 1;
        let table = |count: usize, first: usize| {
            let at = |h: usize, i: usize| turns[(first + 2 * h) * i % (2 * g)];
            let cos = |h: usize, i: usize| at(h, i).0;
            let sin = |h: usize, i: usize| -at(h, i).1;
            let by = |f: &dyn Fn(usize, usize) -> Big<N>, n: usize, m: usize| {
                (0..n).map(|a| (0..m).map(|b| f(a, b)).collect()).collect()
            };
            Table {
                rows: [by(&cos, count, half), by(&sin, count, half)],
                cols: [
                    by(&|i, h| cos(h, i), half, count),
                    by(&|i, h| sin(h, i), half, count),
                ],
            }
        };
        Trig {
            odd: table(k, 1),
            even: table(k + 1, 0),
            g,
        }
    }

    /// the harmonics of a function on the grid, real and imaginary parts by turns; theta and pi - theta are taken together
    fn project(&self, f: &[Big<N>], odd: bool) -> Vec<Big<N>> {
        let t = if odd { &self.odd } else { &self.even };
        let pair = |i: usize, minus: bool| match (self.g - i) % self.g {
            j if j == i => f[i],
            j if minus => f[i] - f[j],
            j => f[i] + f[j],
        };
        let n = self.g / 2 + 1;
        let (sum, diff): (Vec<_>, Vec<_>) = (0..n).map(|i| (pair(i, false), pair(i, true))).unzip();
        let (cos, sin) = if odd { (&diff, &sum) } else { (&sum, &diff) };
        let g = self.g as u64;
        t.rows[0]
            .iter()
            .zip(&t.rows[1])
            .flat_map(|(c, s)| [Big::dot(c, cos).div_u64(g), Big::dot(s, sin).div_u64(g)])
            .collect()
    }

    fn grid(&self, h: &[Big<N>], odd: bool) -> Vec<Big<N>> {
        let t = if odd { &self.odd } else { &self.even };
        let part = |p: usize| h.iter().skip(p).step_by(2).copied().collect::<Vec<_>>();
        let (re, im) = (part(0), part(1));
        let mut f = vec![Big::ZERO; self.g];
        for i in 0..=self.g / 2 {
            let (c, s) = (Big::dot(&t.cols[0][i], &re), Big::dot(&t.cols[1][i], &im));
            if i > 0 {
                f[self.g - i] = if odd {
                    (s - c).ldexp(1)
                } else {
                    (c - s).ldexp(1) - h[0]
                };
            }
            f[i] = if odd {
                (c + s).ldexp(1)
            } else {
                (c + s).ldexp(1) - h[0]
            };
        }
        f
    }
}

const Y: usize = 0;
const E: usize = 1;
const C: usize = 2;
const Z: usize = 3;
const B: usize = 4;

/// the grid values of the five fields, [field][point * stride + power], and the last harmonics
struct Run<const N: usize> {
    f: [Vec<Big<N>>; 5],
    s: usize,
    y: Vec<Vec<Big<N>>>,
}

impl<const N: usize> Run<N> {
    fn new(g: usize, j: usize) -> Self {
        let s = j + 3;
        Run {
            f: std::array::from_fn(|_| vec![Big::ZERO; g * s]),
            s,
            y: Vec::new(),
        }
    }
    fn put(&mut self, field: usize, k: usize, v: &[Big<N>]) {
        for (i, x) in v.iter().enumerate() {
            self.f[field][i * self.s + k] = *x;
        }
    }
}

/// sum over l = lo..=k of a_l b_(k-l), point by point
fn conv<const N: usize>(
    a: &Run<N>,
    fa: usize,
    b: &Run<N>,
    fb: usize,
    k: usize,
    lo: usize,
    g: usize,
) -> Vec<Big<N>> {
    if k < lo {
        return vec![Big::ZERO; g];
    }
    let s = a.s;
    (0..g)
        .map(|i| {
            Big::cauchy(
                &a.f[fa][i * s + lo..(i + 1) * s],
                &b.f[fb][i * s..(i + 1) * s],
                k - lo,
            )
        })
        .collect()
}

fn add<const N: usize>(mut a: Vec<Big<N>>, b: &[Big<N>]) -> Vec<Big<N>> {
    for (x, y) in a.iter_mut().zip(b) {
        *x = *x + *y;
    }
    a
}

/// (s + 2k + i nu w) x, and i nu dw x0 more
fn shift<const N: usize>(
    x: &[Big<N>],
    s: usize,
    k: usize,
    w: Big<N>,
    x0: Option<&[Big<N>]>,
) -> Vec<Big<N>> {
    let d = Big::from_u64((s + 2 * k) as u64);
    let mut out = Vec::with_capacity(x.len());
    for h in 0..x.len() / 2 {
        let nu = Big::from_u64(2 * h as u64 + 1);
        let (re, im) = (x[2 * h], x[2 * h + 1]);
        let (mut a, mut b) = (d * re - nu * w * im, d * im + nu * w * re);
        if let Some(x0) = x0 {
            a = a - nu * x0[2 * h + 1];
            b = b + nu * x0[2 * h];
        }
        out.push(a);
        out.push(b);
    }
    out
}

/// one row of the recursion for the values (v none) or for a tangent about v; zk, bk are the values' harmonics of Z_k
#[allow(clippy::too_many_arguments)]
fn row<const N: usize>(
    t: &Trig<N>,
    r: &mut Run<N>,
    v: Option<&Run<N>>,
    k: usize,
    w: Big<N>,
    a: Big<N>,
    dw: bool,
    hz: &[Vec<Big<N>>],
) -> Vec<Big<N>> {
    let g = t.g;
    let half = a.ldexp(-1).div_u64(k as u64 + 1);
    let grid = t.grid(&r.y[k], true);
    r.put(Y, k, &grid);
    let pair = |r: &Run<N>, p: usize, q: usize, lo: usize| match v {
        None => conv(r, p, r, q, k, lo, g),
        Some(v) => add(conv(r, p, v, q, k, lo, g), &conv(v, p, r, q, k, lo, g)),
    };
    let yy = match v {
        None => conv(r, Y, r, Y, k, 0, g)
            .iter()
            .map(|x| x.ldexp(-1))
            .collect(),
        Some(v) => conv(r, Y, v, Y, k, 0, g),
    };
    let e = t.grid(&t.project(&yy, false), false);
    r.put(E, k, &e);
    let c: Vec<_> = t
        .grid(&t.project(&pair(r, E, C, 0), false), false)
        .iter()
        .map(|x| *x * half)
        .collect();
    r.put(C, k + 1, &c);
    let sub = |x: Vec<Big<N>>, y: Vec<Big<N>>| -> Vec<Big<N>> {
        x.iter().zip(&y).map(|(x, y)| *x - *y).collect()
    };
    let (y0, z0) = if dw {
        (v.map(|v| &v.y[k][..]), Some(&hz[k][..]))
    } else {
        (None, None)
    };
    let z = sub(
        shift(&r.y[k], 1, k, w, y0),
        t.project(&pair(r, C, Z, 1), true),
    );
    let grid = t.grid(&z, true);
    r.put(Z, k, &grid);
    let b = sub(shift(&z, 2, k, w, z0), t.project(&pair(r, C, B, 1), true));
    let grid = t.grid(&b, true);
    r.put(B, k, &grid);
    let next = sub(b, t.project(&pair(r, E, Y, 0), true))
        .iter()
        .map(|x| *x * half)
        .collect();
    r.y.push(next);
    z
}

/// sum over i of C(J, i - 1) y_i: the coefficient of v^(J+1)
fn last<const N: usize>(y: &[Vec<Big<N>>], j: usize) -> Vec<f64> {
    let mut weight = vec![Big::<N>::ONE];
    for i in 0..j {
        let next = (weight[i] * Big::from_u64((j - i) as u64)).div_u64(i as u64 + 1);
        weight.push(next);
    }
    (0..y[0].len())
        .map(|h| {
            let col: Vec<_> = (1..=j + 1).map(|i| y[i][h]).collect();
            Big::dot(&weight, &col).to_f64()
        })
        .collect()
}

/// x = [omega, Re a_1, Im a_1, Re a_3, ...] as a sum of `parts` rows; f the 2K numbers of the last coefficient, jac [2K][2K + 1],
/// series [2][J + 1][2K] the coefficients of v^k of Y and Z
unsafe fn eval<const N: usize>(
    m: usize,
    j: usize,
    a: f64,
    parts: usize,
    x: *const f64,
    f: *mut f64,
    jac: *mut f64,
    series: *mut f64,
) {
    let t = Trig::<N>::new(m);
    let n = m + 1;
    let x = std::slice::from_raw_parts(x, parts * (n + 1));
    let at =
        |i: usize| (0..parts).fold(Big::<N>::ZERO, |s, p| s + Big::from_f64(x[p * (n + 1) + i]));
    let (w, a) = (at(0), Big::from_f64(a));
    let one = vec![Big::ONE; t.g];
    let mut v = Run::new(t.g, j);
    v.put(C, 0, &one);
    v.y.push((1..=n).map(at).collect());
    let mut hz = Vec::new();
    for k in 0..=j {
        let z = row(&t, &mut v, None, k, w, a, false, &hz);
        hz.push(z);
    }
    std::slice::from_raw_parts_mut(f, n).copy_from_slice(&last(&v.y, j));
    if !series.is_null() {
        let s = std::slice::from_raw_parts_mut(series, 2 * (j + 1) * n);
        for (field, rows) in [&v.y, &hz].into_iter().enumerate() {
            for k in 0..=j {
                let out = if k == 0 {
                    rows[0].iter().map(|x| x.to_f64()).collect()
                } else {
                    last(rows, k - 1)
                };
                s[(field * (j + 1) + k) * n..][..n].copy_from_slice(&out);
            }
        }
    }
    if jac.is_null() {
        return;
    }
    let jac = std::slice::from_raw_parts_mut(jac, n * (n + 1));
    for p in 0..=n {
        let mut r = Run::new(t.g, j);
        let mut y0 = vec![Big::ZERO; n];
        if p > 0 {
            y0[p - 1] = Big::ONE;
        }
        r.y.push(y0);
        for k in 0..=j {
            row(&t, &mut r, Some(&v), k, w, a, p == 0, &hz);
        }
        for (h, d) in last(&r.y, j).into_iter().enumerate() {
            jac[h * (n + 1) + p] = d;
        }
    }
}

/// # Safety
/// The pointers must hold the sizes that `eval` names.
#[no_mangle]
pub unsafe extern "C" fn center_map(
    limbs: usize,
    m: usize,
    j: usize,
    a: f64,
    parts: usize,
    x: *const f64,
    f: *mut f64,
    jac: *mut f64,
    series: *mut f64,
) -> i32 {
    macro_rules! sizes {
        ($($n:literal),+) => {
            match limbs {
                $($n => eval::<$n>(m, j, a, parts, x, f, jac, series),)+
                _ => return 1,
            }
        };
    }
    sizes!(3, 4, 5, 6, 8, 10, 12, 16);
    0
}
