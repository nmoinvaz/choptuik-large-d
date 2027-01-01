//! The operator matrices of ops.py, the state files, and the numbers' text form.
use crate::lapack::C64;
use multidouble::dd::DD;

/// a row-major double-double matrix, its two parts apart
pub struct Mat {
    pub hi: Vec<f64>,
    pub lo: Vec<f64>,
}

pub struct Ops {
    /// points in y, and stages of the Radau IIA method
    pub n: usize,
    pub s: usize,
    /// the map of ops.py: q = (1 + B) y / (B + y) if B > 0, log(1 + y/|B|) / log(1 + 1/|B|) if B < 0, y if 0
    pub map: f64,
    pub y: Vec<DD>,
    pub d: Mat,
    pub i: Mat,
    pub k: Mat,
    pub e1: Vec<DD>,
    pub a: Vec<DD>,
    pub lam: Vec<C64>,
    pub t: Vec<C64>,
    pub ti: Vec<C64>,
    /// coefficients that --mutate changes
    pub cu: DD,
    pub cv: DD,
}

struct Tokens<'a>(std::str::SplitAsciiWhitespace<'a>, &'a str);

impl Tokens<'_> {
    fn word(&mut self) -> Result<&str, String> {
        self.0.next().ok_or_else(|| format!("{}: short file", self.1))
    }
    fn num<T: std::str::FromStr>(&mut self) -> Result<T, String> {
        let path = self.1;
        let w = self.word()?;
        w.parse().map_err(|_| format!("{path}: not a number: {w}"))
    }
    fn dd(&mut self) -> Result<DD, String> {
        Ok(DD::new(self.num()?, self.num()?))
    }
    fn dds(&mut self, n: usize) -> Result<Vec<DD>, String> {
        (0..n).map(|_| self.dd()).collect()
    }
    fn mat(&mut self, n: usize) -> Result<Mat, String> {
        let v = self.dds(n * n)?;
        Ok(Mat { hi: v.iter().map(|x| x.hi).collect(), lo: v.iter().map(|x| x.lo).collect() })
    }
    fn cplx(&mut self, n: usize) -> Result<Vec<C64>, String> {
        (0..n).map(|_| Ok(C64 { re: self.num()?, im: self.num()? })).collect()
    }
    fn tag(&mut self, tag: &str) -> Result<(), String> {
        let path = self.1;
        if self.word()? != tag || self.num::<u32>()? != 2 {
            return Err(format!("{path}: not a {tag} 2 file"));
        }
        Ok(())
    }
}

pub fn load_ops(path: &str) -> Result<Ops, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let mut f = Tokens(text.split_ascii_whitespace(), path);
    f.tag("ops")?;
    let n: usize = f.num()?;
    let s: usize = f.num()?;
    let map = f.num()?;
    let y = f.dds(n)?;
    let (d, i, k) = (f.mat(n)?, f.mat(n)?, f.mat(n)?);
    Ok(Ops {
        n,
        s,
        map,
        y,
        d,
        i,
        k,
        e1: f.dds(n)?,
        a: f.dds(s * s)?,
        lam: f.cplx(s)?,
        t: f.cplx(s * s)?,
        ti: f.cplx(s * s)?,
        cu: DD::ONE,
        cv: DD::ONE,
    })
}

/// the fields (U, v) at the start of each of S pieces of the half period h
#[derive(Clone)]
pub struct State {
    pub m: usize,
    pub pieces: usize,
    pub map: f64,
    pub h: DD,
    pub w: Vec<Vec<DD>>,
}

impl State {
    pub fn period(&self) -> DD {
        self.h + self.h
    }

    /// the unknowns of Newton's method: the pieces' fields, then h
    pub fn unknowns(&self) -> Vec<Vec<f64>> {
        let all = || self.w.iter().flatten().chain(std::iter::once(&self.h));
        vec![all().map(|x| x.hi).collect(), all().map(|x| x.lo).collect()]
    }

    pub fn with_unknowns(&self, z: &[&[f64]]) -> State {
        let n = self.w[0].len();
        let at = |i: usize| DD::new(z[0][i], z[1][i]);
        State {
            w: (0..self.pieces).map(|k| (0..n).map(|i| at(k * n + i)).collect()).collect(),
            h: at(self.pieces * n),
            ..*self
        }
    }

    pub fn save(&self, path: &str) -> Result<(), String> {
        use std::fmt::Write;
        let mut out = format!("polar 2\n{} {} {}\n", self.m, self.pieces, self.map);
        for x in std::iter::once(&self.h).chain(self.w.iter().flatten()) {
            writeln!(out, "{:e} {:e}", x.hi, x.lo).unwrap();
        }
        if path == "/dev/null" {
            return Ok(());
        }
        let tmp = format!("{path}.tmp");
        std::fs::write(&tmp, out).and_then(|_| std::fs::rename(&tmp, path)).map_err(|e| format!("{path}: {e}"))
    }

    /// carried to the grid of `o` by barycentric interpolation (a starting guess, so in f64)
    pub fn regrid(&mut self, o: &Ops) {
        let (m0, m1) = (self.m, o.n - 1);
        if m0 == m1 && self.map == o.map {
            return;
        }
        let q0: Vec<f64> =
            (0..=m0).map(|j| (std::f64::consts::PI * j as f64 / (2.0 * m0 as f64)).sin().powi(2)).collect();
        let weight: Vec<f64> = (0..=m0)
            .map(|j| (if j % 2 == 1 { -1.0 } else { 1.0 }) * (if j == 0 || j == m0 { 0.5 } else { 1.0 }))
            .collect();
        let b = self.map;
        for p in &mut self.w {
            let mut r = vec![DD::ZERO; 2 * (m1 + 1)];
            for i in 0..=m1 {
                let y = o.y[i].hi;
                let q = if b > 0.0 {
                    (1.0 + b) * y / (b + y)
                } else if b < 0.0 {
                    (-y / b).ln_1p() / (-1.0 / b).ln_1p()
                } else {
                    y
                };
                let hit = q0.iter().position(|&x| (q - x).abs() < 1e-14);
                for c in 0..2 {
                    let old = &p[c * (m0 + 1)..(c + 1) * (m0 + 1)];
                    let v = match hit {
                        Some(j) => old[j].hi,
                        None => {
                            let (mut num, mut den) = (0.0, 0.0);
                            for j in 0..=m0 {
                                let t = weight[j] / (q - q0[j]);
                                den += t;
                                num += t * old[j].hi;
                            }
                            num / den
                        }
                    };
                    r[c * (m1 + 1) + i] = DD::from_f64(v);
                }
            }
            *p = r;
        }
        self.m = m1;
        self.map = o.map;
    }
}

pub fn load_state(path: &str) -> Result<State, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let mut f = Tokens(text.split_ascii_whitespace(), path);
    f.tag("polar")?;
    let m: usize = f.num()?;
    let pieces: usize = f.num()?;
    let map = f.num()?;
    let h = f.dd()?;
    let w = (0..pieces).map(|_| f.dds(2 * (m + 1))).collect::<Result<_, _>>()?;
    Ok(State { m, pieces, map, h, w })
}

/// x to 17 significant digits, as C's %.17g prints a number of ordinary size
pub fn g17(x: f64) -> String {
    let e = if x == 0.0 { 0 } else { x.abs().log10().floor() as i32 };
    if !(-4..17).contains(&e) {
        return format!("{x:.16e}");
    }
    format!("{x:.*}", (16 - e) as usize)
}
