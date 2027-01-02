//! The normal equations of the multiple-shooting system, in float64. The unknowns are the pieces after the first, which form a
//! block tridiagonal matrix, and a border: the first piece, h and (with the same sign after h) mu.
use multidouble::native::V8;

pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len().min(b.len()) / 8 * 8;
    let (mut s, mut t) = (V8::zero(), V8::zero());
    let mut i = 0;
    while i + 16 <= n {
        s = V8::load(&a[i..i + 8]).fma(V8::load(&b[i..i + 8]), s);
        t = V8::load(&a[i + 8..i + 16]).fma(V8::load(&b[i + 8..i + 16]), t);
        i += 16;
    }
    if i < n {
        s = V8::load(&a[i..i + 8]).fma(V8::load(&b[i..i + 8]), s);
    }
    let mut l = [0.0; 8];
    s.add(t).store(&mut l);
    let mut r = l.iter().sum::<f64>();
    for k in n..a.len().min(b.len()) {
        r = a[k].mul_add(b[k], r);
    }
    r
}

/// columns one after another
#[derive(Clone)]
pub struct Mat {
    pub rows: usize,
    pub cols: usize,
    pub a: Vec<f64>,
}
impl Mat {
    pub fn zero(rows: usize, cols: usize) -> Mat {
        Mat { rows, cols, a: vec![0.0; rows * cols] }
    }
    pub fn col(&self, c: usize) -> &[f64] {
        &self.a[c * self.rows..(c + 1) * self.rows]
    }
    pub fn col_mut(&mut self, c: usize) -> &mut [f64] {
        &mut self.a[c * self.rows..(c + 1) * self.rows]
    }
    pub fn at(&mut self, r: usize, c: usize) -> &mut f64 {
        &mut self.a[c * self.rows + r]
    }
    /// self transposed times other
    pub fn tm(&self, o: &Mat) -> Mat {
        let mut p = Mat::zero(self.cols, o.cols);
        for c in 0..o.cols {
            for r in 0..self.cols {
                *p.at(r, c) = dot(self.col(r), o.col(c));
            }
        }
        p
    }
    pub fn mv(&self, v: &[f64]) -> Vec<f64> {
        let mut o = vec![0.0; self.rows];
        for (c, x) in v.iter().enumerate() {
            o.iter_mut().zip(self.col(c)).for_each(|(o, a)| *o += a * x);
        }
        o
    }
    pub fn tv(&self, v: &[f64]) -> Vec<f64> {
        (0..self.cols).map(|c| dot(self.col(c), v)).collect()
    }
}

/// lower triangle by rows
struct Chol {
    n: usize,
    l: Vec<f64>,
}
impl Chol {
    fn new(a: &Mat, shift: f64) -> Option<Chol> {
        let n = a.rows;
        let mut l = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..=i {
                let (ri, rj) = (&l[i * n..i * n + j], &l[j * n..j * n + j]);
                let v = a.a[j * n + i] + if i == j { shift } else { 0.0 } - dot(ri, rj);
                if i == j {
                    if !(v > 0.0) {
                        return None;
                    }
                    l[i * n + i] = v.sqrt();
                } else {
                    l[i * n + j] = v / l[j * n + j];
                }
            }
        }
        Some(Chol { n, l })
    }
    /// x with L x = b, in place
    fn forward(&self, b: &mut [f64]) {
        let n = self.n;
        for i in 0..n {
            b[i] = (b[i] - dot(&self.l[i * n..i * n + i], &b[..i])) / self.l[i * n + i];
        }
    }
    /// x with L' x = b, in place
    fn backward(&self, b: &mut [f64]) {
        let n = self.n;
        for i in (0..n).rev() {
            b[i] /= self.l[i * n + i];
            let x = b[i];
            for (b, l) in b[..i].iter_mut().zip(&self.l[i * n..i * n + i]) {
                *b = l.mul_add(-x, *b);
            }
        }
    }
}

/// the system A x = -g: diag[j] and low[j] (rows of block j + 1, columns of block j) for the pieces after the first, cpl[j]
/// their columns of the border, and the border's own block
pub struct System {
    pub diag: Vec<Mat>,
    pub low: Vec<Mat>,
    pub cpl: Vec<Mat>,
    pub border: Mat,
    /// the gradient J' r
    pub g: Vector,
}
pub struct Factor<'a> {
    sys: &'a System,
    chol: Vec<Chol>,
    /// w[j] = L_{j+1,j}, its columns being the rows of that block
    w: Vec<Mat>,
    y: Vec<Mat>,
    schur: Chol,
}
impl System {
    /// the Cholesky factor of A + shift
    pub fn factor(&self, shift: f64) -> Option<Factor<'_>> {
        let n = self.diag.len();
        let nb = self.border.rows;
        let mut chol: Vec<Chol> = Vec::with_capacity(n);
        let mut w: Vec<Mat> = Vec::with_capacity(n);
        let mut y: Vec<Mat> = Vec::with_capacity(n);
        for j in 0..n {
            let mut d = self.diag[j].clone();
            let mut c = self.cpl[j].clone();
            if j > 0 {
                let v = &w[j - 1];
                let s = v.tm(v);
                d.a.iter_mut().zip(&s.a).for_each(|(a, b)| *a -= b);
                let t = v.tm(&y[j - 1]);
                c.a.iter_mut().zip(&t.a).for_each(|(a, b)| *a -= b);
            }
            let l = Chol::new(&d, shift)?;
            for k in 0..nb {
                l.forward(c.col_mut(k));
            }
            if j + 1 < n {
                // L_{j+1,j} = low L_j^{-T}: each row of low solved forward
                let lo = &self.low[j];
                let mut v = Mat::zero(lo.cols, lo.rows);
                for r in 0..lo.rows {
                    let col = v.col_mut(r);
                    for k in 0..lo.cols {
                        col[k] = lo.a[k * lo.rows + r];
                    }
                    l.forward(col);
                }
                w.push(v);
            }
            chol.push(l);
            y.push(c);
        }
        let mut s = self.border.clone();
        for c in &y {
            let t = c.tm(c);
            s.a.iter_mut().zip(&t.a).for_each(|(a, b)| *a -= b);
        }
        let schur = Chol::new(&s, shift)?;
        Some(Factor { sys: self, chol, w, y, schur })
    }
}
/// a vector of the unknowns: the pieces after the first, and the border
pub type Vector = (Vec<Vec<f64>>, Vec<f64>);
impl Factor<'_> {
    /// x with (A + shift) x = v
    pub fn solve(&self, v: &Vector) -> Vector {
        let n = self.sys.diag.len();
        let mut z: Vec<Vec<f64>> = Vec::with_capacity(n);
        for j in 0..n {
            let mut g = v.0[j].clone();
            if j > 0 {
                let u = self.w[j - 1].tv(&z[j - 1]);
                g.iter_mut().zip(&u).for_each(|(a, b)| *a -= b);
            }
            self.chol[j].forward(&mut g);
            z.push(g);
        }
        let mut b = v.1.clone();
        for j in 0..n {
            let u = self.y[j].tv(&z[j]);
            b.iter_mut().zip(&u).for_each(|(a, b)| *a -= b);
        }
        self.schur.forward(&mut b);
        self.schur.backward(&mut b);
        let mut x: Vec<Vec<f64>> = vec![Vec::new(); n];
        for j in (0..n).rev() {
            let mut r = z[j].clone();
            for (k, bk) in b.iter().enumerate() {
                r.iter_mut().zip(self.y[j].col(k)).for_each(|(r, y)| *r -= y * bk);
            }
            if j + 1 < n {
                // minus L_{j+1,j}' x_{j+1}
                for (i, xi) in x[j + 1].iter().enumerate() {
                    r.iter_mut().zip(self.w[j].col(i)).for_each(|(r, v)| *r -= v * xi);
                }
            }
            self.chol[j].backward(&mut r);
            x[j] = r;
        }
        (x, b)
    }
}
pub fn inner(a: &Vector, b: &Vector) -> f64 {
    a.0.iter().zip(&b.0).map(|(a, b)| dot(a, b)).sum::<f64>() + dot(&a.1, &b.1)
}
/// x + c y
pub fn plus(x: &Vector, c: f64, y: &Vector) -> Vector {
    let add = |x: &Vec<f64>, y: &Vec<f64>| x.iter().zip(y).map(|(x, y)| x + c * y).collect::<Vec<_>>();
    (x.0.iter().zip(&y.0).map(|(x, y)| add(x, y)).collect(), add(&x.1, &y.1))
}
