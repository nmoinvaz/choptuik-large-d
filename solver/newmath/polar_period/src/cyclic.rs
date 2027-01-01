//! The f64 factors of the Newton matrix of all pieces,
//!
//!     M_k d_k - d_{k+1} + c_k dh = f_k (k < S - 1),  M_{S-1} d_{S-1} + d_0 + c_{S-1} dh = f_{S-1},  p . d_0 = f_ph,
//!
//! where d_1, ..., d_{S-1} are eliminated in turn by a QR of the two block rows that hold them. No transfer matrices
//! are multiplied together, so the growth over the half period does not enter.
use crate::lapack::{gemm, Lu, Qr};
use multidouble::dd::DD;
use multisolver::subspace::Inverse;
use multisolver::Double;

/// one eliminated block: R d_k = z_k - from_first d_0 - from_next d_{k+1} - from_h dh
struct Block {
    qr: Qr,
    /// (n, n), empty for the last piece
    from_next: Vec<f64>,
    from_first: Vec<f64>,
    from_h: Vec<f64>,
}

pub struct Cyclic {
    n: usize,
    s: usize,
    blocks: Vec<Block>,
    /// the system left for (d_0, dh)
    last: Lu,
    /// the elimination solves for w times each state, piece by piece
    w: Vec<f64>,
    /// the control --mutate adjoint: the transposed solve applies Q^T where Q belongs
    wrong_adjoint: bool,
}

/// y -= A x for A (x.len() or y.len() rows), column-major
fn subtract(y: &mut [f64], a: &[f64], x: &[f64]) {
    let n = y.len();
    for (j, &xj) in x.iter().enumerate() {
        for (yi, &aij) in y.iter_mut().zip(&a[j * n..(j + 1) * n]) {
            *yi -= aij * xj;
        }
    }
}

/// x -= A^T y
fn subtract_t(x: &mut [f64], a: &[f64], y: &[f64]) {
    let n = y.len();
    for (j, xj) in x.iter_mut().enumerate() {
        *xj -= a[j * n..(j + 1) * n].iter().zip(y).map(|(&a, &b)| a * b).sum::<f64>();
    }
}

impl Cyclic {
    /// `tangents[k]` holds M_k and then c_k, column-major (n, n + 1)
    pub fn new(tangents: &[Vec<f64>], phase: &[f64], w: Vec<f64>, wrong_adjoint: bool) -> Cyclic {
        let n = phase.len();
        let s = tangents.len();
        assert!(s >= 2 && w.len() == s * n);
        let mut ms = vec![vec![0.0; n * n]; s];
        let mut cs = vec![vec![0.0; n]; s];
        for k in 0..s {
            let (inw, outw) = (&w[k * n..(k + 1) * n], &w[(k + 1) % s * n..][..n]);
            for j in 0..n {
                for i in 0..n {
                    ms[k][i + j * n] = outw[i] * tangents[k][i + j * n] / inw[j];
                }
            }
            for i in 0..n {
                cs[k][i] = tangents[k][i + n * n] * outw[i];
            }
        }
        let m = 2 * n;
        let mut above = vec![0.0; n * n];
        for i in 0..n {
            above[i + i * n] = -1.0;
        }
        let mut first = ms[0].clone();
        let mut g = cs[0].clone();
        let mut blocks = Vec::with_capacity(s - 1);
        for k in 1..s {
            let end = k == s - 1;
            let mut a = vec![0.0; m * n];
            for j in 0..n {
                a[j * m..j * m + n].copy_from_slice(&above[j * n..(j + 1) * n]);
                a[j * m + n..(j + 1) * m].copy_from_slice(&ms[k][j * n..(j + 1) * n]);
            }
            let qr = Qr::new(m, n, a);
            // columns: d_{k+1} (n, absent at the end), d_0 (n), dh (1)
            let nx = if end { 0 } else { n };
            let cols = nx + n + 1;
            let mut c = vec![0.0; m * cols];
            for i in 0..nx {
                c[n + i + i * m] = -1.0;
            }
            for j in 0..n {
                c[(nx + j) * m..(nx + j) * m + n].copy_from_slice(&first[j * n..(j + 1) * n]);
            }
            if end {
                for i in 0..n {
                    c[n + i + i * m] += 1.0;
                }
            }
            c[(cols - 1) * m..(cols - 1) * m + n].copy_from_slice(&g);
            c[(cols - 1) * m + n..cols * m].copy_from_slice(&cs[k]);
            qr.apply(&mut c, true);
            let half = |from: usize, count: usize, lower: bool| -> Vec<f64> {
                let at = if lower { n } else { 0 };
                (from..from + count).flat_map(|j| c[j * m + at..j * m + at + n].iter().copied()).collect()
            };
            if !end {
                above = half(0, n, true);
            }
            blocks.push(Block {
                qr,
                from_next: half(0, nx, false),
                from_first: half(nx, n, false),
                from_h: half(cols - 1, 1, false),
            });
            first = half(nx, n, true);
            g = half(cols - 1, 1, true);
        }
        let n1 = n + 1;
        let mut last = vec![0.0; n1 * n1];
        for j in 0..n {
            last[j * n1..j * n1 + n].copy_from_slice(&first[j * n..(j + 1) * n]);
            last[n + j * n1] = phase[j] / w[j];
        }
        last[n * n1..n * n1 + n].copy_from_slice(&g);
        Cyclic { n, s, blocks, last: Lu::new(n1, last), w, wrong_adjoint }
    }

    /// f has S blocks of n and the phase entry; the result is d_0, ..., d_{S-1}, dh
    pub fn solve(&self, f: &[f64]) -> Vec<f64> {
        let (n, s) = (self.n, self.s);
        assert_eq!(f.len(), s * n + 1);
        let mut f = f.to_vec();
        for k in 0..s {
            for i in 0..n {
                f[k * n + i] *= self.w[(k + 1) % s * n + i];
            }
        }
        let mut act = f[..n].to_vec();
        let mut z = Vec::with_capacity(s - 1);
        for k in 1..s {
            let mut c = act;
            c.extend_from_slice(&f[k * n..(k + 1) * n]);
            self.blocks[k - 1].qr.apply(&mut c, true);
            act = c.split_off(n);
            z.push(c);
        }
        act.push(f[s * n]);
        self.last.solve(&mut act, false);
        let mut x = vec![0.0; s * n + 1];
        x[..n].copy_from_slice(&act[..n]);
        let dh = act[n];
        x[s * n] = dh;
        for k in (1..s).rev() {
            let b = &self.blocks[k - 1];
            let mut r = z.pop().expect("a block per piece");
            subtract(&mut r, &b.from_first, &x[..n]);
            if k < s - 1 {
                subtract(&mut r, &b.from_next, &x[(k + 1) * n..(k + 2) * n]);
            }
            for (ri, &h) in r.iter_mut().zip(&b.from_h) {
                *ri -= h * dh;
            }
            b.qr.solve_r(&mut r, false);
            x[k * n..(k + 1) * n].copy_from_slice(&r);
        }
        for (xi, &wi) in x.iter_mut().zip(&self.w) {
            *xi /= wi;
        }
        x
    }

    /// the transposed solve: `solve` run backwards, each of its steps transposed
    pub fn solve_t(&self, b: &[f64]) -> Vec<f64> {
        let (n, s) = (self.n, self.s);
        assert_eq!(b.len(), s * n + 1);
        let mut x = b.to_vec();
        for (xi, &wi) in x.iter_mut().zip(&self.w) {
            *xi /= wi;
        }
        let mut dh = x[s * n];
        let mut z = Vec::with_capacity(s - 1);
        for k in 1..s {
            let block = &self.blocks[k - 1];
            let mut r = x[k * n..(k + 1) * n].to_vec();
            block.qr.solve_r(&mut r, true);
            let (head, tail) = x.split_at_mut((k + 1) * n);
            subtract_t(&mut head[..n], &block.from_first, &r);
            if k < s - 1 {
                subtract_t(&mut tail[..n], &block.from_next, &r);
            }
            dh -= block.from_h.iter().zip(&r).map(|(&a, &c)| a * c).sum::<f64>();
            z.push(r);
        }
        let mut act = x[..n].to_vec();
        act.push(dh);
        self.last.solve(&mut act, true);
        let mut y = vec![0.0; s * n + 1];
        y[s * n] = act[n];
        act.truncate(n);
        for k in (1..s).rev() {
            let mut c = z.pop().expect("a block per piece");
            c.extend_from_slice(&act);
            self.blocks[k - 1].qr.apply(&mut c, self.wrong_adjoint);
            y[k * n..(k + 1) * n].copy_from_slice(&c[n..]);
            c.truncate(n);
            act = c;
        }
        y[..n].copy_from_slice(&act);
        for k in 0..s {
            for i in 0..n {
                y[k * n + i] *= self.w[(k + 1) % s * n + i];
            }
        }
        y
    }

    /// A x for the tangents and phase these factors were made from, for the check of `solve`
    pub fn product(tangents: &[Vec<f64>], phase: &[f64], x: &[f64]) -> Vec<f64> {
        let n = phase.len();
        let s = tangents.len();
        let dh = x[s * n];
        let mut f = Vec::with_capacity(s * n + 1);
        for (k, t) in tangents.iter().enumerate() {
            let mut v = gemm(n, 1, n, &t[..n * n], &x[k * n..(k + 1) * n]);
            for i in 0..n {
                v[i] += t[i + n * n] * dh;
                v[i] += if k + 1 < s { -x[(k + 1) * n + i] } else { x[i] };
            }
            f.extend(v);
        }
        f.push(phase.iter().zip(x).map(|(&a, &b)| a * b).sum());
        f
    }
}

fn high(x: &[DD]) -> Vec<f64> {
    x.iter().map(|v| v.hi).collect()
}

fn wide(x: Vec<f64>) -> Vec<DD> {
    x.into_iter().map(DD::from_f64).collect()
}

impl Inverse<Double> for Cyclic {
    fn order(&self) -> usize {
        self.s * self.n + 1
    }
    fn solve(&self, b: &[DD]) -> Vec<DD> {
        wide(Cyclic::solve(self, &high(b)))
    }
    fn solve_t(&self, b: &[DD]) -> Vec<DD> {
        wide(Cyclic::solve_t(self, &high(b)))
    }
}
