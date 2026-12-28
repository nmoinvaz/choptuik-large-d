//! The run of `outer_patch.py` from the past light cone to the Cauchy horizon, on multidouble's `Big<N>`.
//!
//! Layout is [point][order]. Every sum of products goes through the accumulator (rounded once). The text format of
//! the input and of the states is in `io`.
use multidouble::big::{Big, BigAcc};
use rayon::prelude::*;
use std::io::Write;

pub mod io;

pub type Family<const N: usize> = Vec<Vec<Big<N>>>;

pub struct Cfg<const N: usize> {
    pub m: usize,
    pub j: usize,
    pub jc: usize,
    pub s0: f64,
    pub send: f64,
    pub ltol: f64,
    pub n: Big<N>,
    pub half: Big<N>,
    pub psign: Option<Big<N>>,
    pub bump: Option<Big<N>>,
    pub a: Vec<Big<N>>,
    pub p: Vec<Big<N>>,
    pub b0: Vec<Big<N>>,
    pub m0: Vec<Big<N>>,
}

fn pow10(x: f64) -> f64 {
    std::hint::black_box(10.0f64).powf(x)
}

/// log10 of |x| as a double, -1e9 for zero
pub fn lg<const N: usize>(x: Big<N>) -> f64 {
    if x.is_zero() {
        return -1e9;
    }
    (x.abs().ln() / Big::<N>::from_u64(10).ln()).to_f64()
}

fn max_abs<const N: usize>(it: impl Iterator<Item = Big<N>>) -> Big<N> {
    it.fold(Big::ZERO, |m, x| if x.abs() > m { x.abs() } else { m })
}

fn big_f64<const N: usize>(it: impl Iterator<Item = Big<N>>) -> f64 {
    max_abs(it).to_f64()
}

fn horner<const N: usize>(c: &[Big<N>], h: Big<N>) -> Big<N> {
    let mut y = c[c.len() - 1];
    for &x in c[..c.len() - 1].iter().rev() {
        y = y * h + x;
    }
    y
}

/// y = (a + diag(d))^-1 (-r) by Gaussian elimination with partial pivoting on |entry| as a double
pub fn solve_shifted<const N: usize>(a: &[Big<N>], d: &[Big<N>], r: &[Big<N>]) -> Vec<Big<N>> {
    let m = d.len();
    let mut a = a.to_vec();
    for i in 0..m {
        a[i * m + i] = a[i * m + i] + d[i];
    }
    let mut y: Vec<Big<N>> = r.iter().map(|&x| -x).collect();
    lu_solve(&mut a, &mut y, m);
    y
}

pub fn lu_solve<const N: usize>(a: &mut [Big<N>], y: &mut [Big<N>], m: usize) {
    for i in 0..m {
        let mut piv = i;
        let mut best = a[i * m + i].to_f64().abs();
        for r in i + 1..m {
            let v = a[r * m + i].to_f64().abs();
            if v > best {
                best = v;
                piv = r;
            }
        }
        if piv != i {
            for c in 0..m {
                a.swap(i * m + c, piv * m + c);
            }
            y.swap(i, piv);
        }
        let rec = a[i * m + i].recip();
        let (top, bot) = a.split_at_mut((i + 1) * m);
        let prow = &top[i * m + i + 1..];
        let (ytop, ybot) = y.split_at_mut(i + 1);
        let yi = ytop[i];
        let upd = |row: &mut [Big<N>], yy: &mut Big<N>| {
            let f = row[i] * rec;
            for (x, &u) in row[i + 1..].iter_mut().zip(prow) {
                *x = *x - f * u;
            }
            *yy = *yy - f * yi;
        };
        if m - i > 24 {
            bot.par_chunks_mut(m).zip(ybot.par_iter_mut()).for_each(|(row, yy)| upd(row, yy));
        } else {
            bot.chunks_mut(m).zip(ybot.iter_mut()).for_each(|(row, yy)| upd(row, yy));
        }
    }
    for i in (0..m).rev() {
        let s = Big::dot(&a[i * m + i + 1..(i + 1) * m], &y[i + 1..]);
        y[i] = (y[i] - s) / a[i * m + i];
    }
}

/// a series per point, one entry per order
struct Pt<const N: usize> {
    b: Vec<Big<N>>,
    m: Vec<Big<N>>,
    k: Vec<Big<N>>,
    p: Vec<Big<N>>,
    g: Vec<Big<N>>,
    w: Vec<Big<N>>,
    q: Vec<Big<N>>,
    pt: Vec<Big<N>>,
    u: Vec<Big<N>>,
    pw: Vec<Big<N>>,
}

/// sum_j p[j] p[k-j], the symmetric half doubled
fn sq<const N: usize>(p: &[Big<N>], k: usize) -> Big<N> {
    let mut acc = BigAcc::<N>::new();
    let mut j = 0;
    while 2 * j < k {
        acc.add_prod(&p[j].ldexp(1), &p[k - j]);
        j += 1;
    }
    if k.is_multiple_of(2) {
        acc.add_prod(&p[k / 2], &p[k / 2]);
    }
    acc.finish()
}

impl<const N: usize> Pt<N> {
    fn new(len: usize) -> Self {
        let z = || vec![Big::<N>::ZERO; len];
        Pt { b: z(), m: z(), k: z(), p: z(), g: z(), w: z(), q: z(), pt: z(), u: z(), pw: z() }
    }

    fn set_g(&mut self, c: &Cfg<N>, k: usize) {
        let one = if k == 0 { Big::ONE } else { Big::ZERO };
        self.g[k] = (c.n - Big::ONE) * (self.b[k] - one);
    }

    /// p2 and w for order k, then the next coefficients of b, m and K (g[k] is set)
    fn advance(&mut self, c: &Cfg<N>, k: usize, first: bool) {
        let mut p2 = sq(&self.p, k);
        if let (Some(f), true, 5) = (c.bump, first, k) {
            p2 = p2 * f;
        }
        self.w[k] = p2.ldexp(1) - self.g[k];
        self.b[k + 1] = Big::cauchy(&self.b, &self.w, k).div_u64(k as u64 + 1);
        let gm = Big::cauchy(&self.g, &self.m, k);
        self.m[k + 1] = (self.m[k] - gm - c.half * (self.p[k] + self.m[k])).div_u64(k as u64 + 1);
        self.k[k + 1] = (self.k[k] - Big::cauchy(&self.k, &self.g, k)).div_u64(k as u64 + 1);
    }
}

fn matvec_par<const N: usize>(a: &[Big<N>], x: &[Big<N>]) -> Vec<Big<N>> {
    let m = x.len();
    (0..m).into_par_iter().map(|i| Big::dot(&a[i * m..(i + 1) * m], x)).collect()
}

/// b, m, K and p in powers of s at the past light cone
pub fn cone_series<const N: usize>(c: &Cfg<N>) -> [Family<N>; 4] {
    let (m, jc) = (c.m, c.jc);
    let nh = c.n.ldexp(-1);
    let mut pts: Vec<Pt<N>> = (0..m)
        .map(|i| {
            let mut s = Pt::new(jc + 1);
            s.b[0] = c.b0[i];
            s.m[0] = c.m0[i];
            s.k[0] = Big::ONE;
            s
        })
        .collect();
    for k in 0..=jc {
        pts.par_iter_mut().for_each(|s| {
            if k > 0 {
                s.advance(c, k - 1, false);
            }
            s.set_g(c, k);
        });
        let r: Vec<Big<N>> = pts
            .par_iter()
            .map(|s| {
                let mut acc = BigAcc::<N>::new();
                acc.add_prod(&-nh, &s.m[k]);
                for i in 1..=k {
                    acc.add_prod(&s.k[i], &s.pt[k - i]);
                    acc.add_prod(&-s.g[i], &s.p[k - i]);
                }
                for j in 1..k {
                    acc.add_prod(&s.k[k + 1 - j], &s.pw[j]);
                }
                acc.finish()
            })
            .collect();
        let kk = Big::<N>::from_u64(k as u64 + 1);
        let d: Vec<Big<N>> = pts.iter().map(|s| (Big::ONE - s.g[0]) * kk - nh).collect();
        let y = solve_shifted(&c.a, &d, &r);
        let pk = y.clone();
        let pt = matvec_par(&c.a, &pk);
        pts.par_iter_mut().zip(y).zip(pt).for_each(|((s, y), pt)| {
            s.p[k] = y;
            s.pw[k] = y * Big::from_u64(k as u64);
            s.pt[k] = pt;
        });
    }
    let take = |f: fn(&Pt<N>) -> &Vec<Big<N>>| pts.iter().map(|s| f(s).clone()).collect::<Family<N>>();
    [take(|s| &s.b), take(|s| &s.m), take(|s| &s.k), take(|s| &s.p)]
}

/// b, m, K and p as Taylor series in s from their values at one s
fn step_series<const N: usize>(c: &Cfg<N>, st: &[Vec<Big<N>>; 4]) -> [Family<N>; 4] {
    let (m, j) = (c.m, c.j);
    let nh = c.n.ldexp(-1);
    let cp = Big::ONE - nh;
    let mut pts: Vec<Pt<N>> = (0..m)
        .map(|i| {
            let mut s = Pt::new(j + 1);
            s.b[0] = st[0][i];
            s.m[0] = st[1][i];
            s.k[0] = st[2][i];
            s.p[0] = st[3][i];
            s
        })
        .collect();
    pts.par_iter_mut().enumerate().for_each(|(i, s)| {
        s.set_g(c, 0);
        s.advance(c, 0, i == 0);
    });
    let mut pk = vec![Big::<N>::ZERO; m];
    for k in 0..j {
        for (x, s) in pk.iter_mut().zip(&pts) {
            *x = s.p[k];
        }
        let pt = matvec_par(&c.a, &pk);
        pts.par_iter_mut().zip(pt).enumerate().for_each(|(i, (s, v))| {
            s.pt[k] = v;
            let mut acc = BigAcc::<N>::new();
            acc.add_prod(&s.k[0], &s.pt[k]);
            for jj in 1..=k {
                acc.add_prod(&s.k[jj], &s.u[k - jj]);
            }
            for jj in 0..=k {
                acc.add_prod(&-s.g[jj], &s.p[k - jj]);
            }
            acc.add_prod(&cp, &s.p[k]);
            acc.add_prod(&-nh, &s.m[k]);
            s.q[k] = acc.finish() / (Big::ONE - s.k[0]);
            s.u[k] = s.pt[k] + s.q[k];
            s.p[k + 1] = s.q[k].div_u64(k as u64 + 1);
            if k + 1 < j {
                s.set_g(c, k + 1);
                s.advance(c, k + 1, i == 0);
            }
        });
    }
    let take = |f: fn(&Pt<N>) -> &Vec<Big<N>>| pts.iter().map(|s| f(s).clone()).collect::<Family<N>>();
    [take(|s| &s.b), take(|s| &s.m), take(|s| &s.k), take(|s| &s.p)]
}

fn at<const N: usize>(f: &Family<N>, k: usize) -> impl Iterator<Item = Big<N>> + '_ {
    f.iter().map(move |s| s[k])
}

/// the equation left out, from the state and the new b's first coefficient
fn check<const N: usize>(c: &Cfg<N>, st: &[Vec<Big<N>>; 4], b_s: &[Big<N>]) -> f64 {
    let pb = matvec_par(&c.p, &st[0]);
    let n1 = c.n - Big::ONE;
    let two = Big::<N>::from_u64(2);
    let v: Vec<Big<N>> = (0..c.m)
        .map(|i| {
            let (b, m, k) = (st[0][i], st[1][i], st[2][i]);
            let g = n1 * (b - Big::ONE);
            b_s[i] - k * (pb[i] + b_s[i]) - b * (two * m * m - g)
        })
        .collect();
    let kmax = big_f64(st[2].iter().copied());
    big_f64(v.into_iter()) / kmax.max(1.0)
}

fn state_of<const N: usize>(f: &[Family<N>; 4], h: Big<N>) -> [Vec<Big<N>>; 4] {
    let one = |fam: &Family<N>| -> Vec<Big<N>> { fam.par_iter().map(|s| horner(s, h)).collect() };
    [one(&f[0]), one(&f[1]), one(&f[2]), one(&f[3])]
}

fn emit<const N: usize>(out: &mut dyn Write, tag: &str, s: Big<N>, steps: usize, worst: f64, st: &[Vec<Big<N>>; 4]) {
    let _ = writeln!(out, "{tag} s={:?} steps={steps} worst={worst:?}", s.to_f64());
    for (name, f) in ["b", "m", "K", "p"].iter().zip(st) {
        let toks: Vec<String> = f.iter().map(|&v| io::fmt_big(v)).collect();
        let _ = writeln!(out, "{name} {}", toks.join(" "));
    }
    let _ = out.flush();
}

/// the miss of the equation left out at which a run stops, as in outer_patch.py
const BROKEN: f64 = 1e-3;

pub fn run<const N: usize>(c: &Cfg<N>, out: &mut dyn Write) {
    let cone = cone_series(c);
    let mut s = Big::<N>::from_f64(c.s0);
    let mut sj = Big::<N>::ONE;
    for _ in 0..c.jc {
        sj = sj * s;
    }
    let last = pow10(cone.iter().map(|f| lg(max_abs(at(f, c.jc).map(|x| x * sj)))).fold(f64::NEG_INFINITY, |a, b| {
        if b > a {
            b
        } else {
            a
        }
    }));
    let maxp = big_f64(at(&cone[3], 0));
    let _ = writeln!(out, "CONE last={last:?} maxp={maxp:?}");
    let mut st = state_of(&cone, s);
    if let Some(f) = c.psign {
        for v in st[3].iter_mut() {
            *v = *v * f;
        }
    }
    let send = Big::<N>::from_f64(c.send);
    let (mut worst, mut steps, mut show) = (0.0f64, 0usize, (2.0 * c.s0).min(1.0));
    while s < send {
        let a = step_series(c, &st);
        let showb = Big::<N>::from_f64(show);
        let lim = if showb < send { showb } else { send };
        let mut h = (lim - s).to_f64();
        for (f, x) in [&a[0], &a[1], &a[3]].into_iter().enumerate() {
            let x0 = if f == 0 { max_abs(at(x, 0).map(|v| v - Big::ONE)) } else { max_abs(at(x, 0)) };
            let l0 = lg(x0);
            for k in [c.j, c.j - 1] {
                let cand = pow10((c.ltol + l0 - lg(max_abs(at(x, k)))) / k as f64);
                if cand < h {
                    h = cand;
                }
            }
        }
        let b_s: Vec<Big<N>> = at(&a[0], 1).collect();
        let now = check(c, &st, &b_s);
        if now.is_nan() || now >= BROKEN {
            let _ = writeln!(out, "STOP {:?} {now:?}", s.to_f64());
            return;
        }
        worst = worst.max(now);
        let hb = Big::<N>::from_f64(h);
        st = state_of(&a, hb);
        s = s + hb;
        steps += 1;
        let _ = writeln!(out, "H {:016x}", h.to_bits());
        if s >= Big::from_f64(show - 1e-12) || s >= send {
            emit(out, "SHOW", s, steps, worst, &st);
            show *= 2.0;
        }
    }
    emit(out, "FINAL", s, steps, worst, &st);
    let _ = writeln!(out, "END");
}
