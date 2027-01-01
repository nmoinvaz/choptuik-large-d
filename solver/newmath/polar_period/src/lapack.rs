//! The few BLAS and LAPACK routines of Apple's Accelerate used here, on column-major matrices.

#[cfg(not(target_os = "macos"))]
compile_error!("polar_period links Apple's Accelerate and builds on macOS only");

#[repr(C)]
#[derive(Clone, Copy, Default)]
pub struct C64 {
    pub re: f64,
    pub im: f64,
}

const COL: i32 = 102;
const NO: i32 = 111;
const TR: i32 = 112;
const UPPER: i32 = 121;
const LOWER: i32 = 122;
const NONUNIT: i32 = 131;
const UNIT: i32 = 132;
const LEFT: i32 = 141;

#[link(name = "Accelerate", kind = "framework")]
extern "C" {
    #[link_name = "cblas_dgemm$NEWLAPACK"]
    fn cblas_dgemm(
        order: i32,
        ta: i32,
        tb: i32,
        m: i32,
        n: i32,
        k: i32,
        alpha: f64,
        a: *const f64,
        lda: i32,
        b: *const f64,
        ldb: i32,
        beta: f64,
        c: *mut f64,
        ldc: i32,
    );
    #[link_name = "cblas_dtrsm$NEWLAPACK"]
    fn cblas_dtrsm(
        order: i32,
        side: i32,
        uplo: i32,
        ta: i32,
        diag: i32,
        m: i32,
        n: i32,
        alpha: f64,
        a: *const f64,
        lda: i32,
        b: *mut f64,
        ldb: i32,
    );
    #[link_name = "dgetrf$NEWLAPACK"]
    fn dgetrf(m: *const i32, n: *const i32, a: *mut f64, lda: *const i32, ipiv: *mut i32, info: *mut i32);
    #[link_name = "dgetrs$NEWLAPACK"]
    fn dgetrs(
        trans: *const u8,
        n: *const i32,
        nrhs: *const i32,
        a: *const f64,
        lda: *const i32,
        ipiv: *const i32,
        b: *mut f64,
        ldb: *const i32,
        info: *mut i32,
    );
    #[link_name = "zgetrf$NEWLAPACK"]
    fn zgetrf(m: *const i32, n: *const i32, a: *mut C64, lda: *const i32, ipiv: *mut i32, info: *mut i32);
    #[link_name = "zgetrs$NEWLAPACK"]
    fn zgetrs(
        trans: *const u8,
        n: *const i32,
        nrhs: *const i32,
        a: *const C64,
        lda: *const i32,
        ipiv: *const i32,
        b: *mut C64,
        ldb: *const i32,
        info: *mut i32,
    );
    #[link_name = "dlaswp$NEWLAPACK"]
    fn dlaswp(
        n: *const i32,
        a: *mut f64,
        lda: *const i32,
        k1: *const i32,
        k2: *const i32,
        ipiv: *const i32,
        incx: *const i32,
    );
    #[link_name = "dgeqrf$NEWLAPACK"]
    fn dgeqrf(
        m: *const i32,
        n: *const i32,
        a: *mut f64,
        lda: *const i32,
        tau: *mut f64,
        work: *mut f64,
        lwork: *const i32,
        info: *mut i32,
    );
    #[link_name = "dormqr$NEWLAPACK"]
    fn dormqr(
        side: *const u8,
        trans: *const u8,
        m: *const i32,
        n: *const i32,
        k: *const i32,
        a: *const f64,
        lda: *const i32,
        tau: *const f64,
        c: *mut f64,
        ldc: *const i32,
        work: *mut f64,
        lwork: *const i32,
        info: *mut i32,
    );
}

fn int(n: usize) -> i32 {
    i32::try_from(n).expect("matrix order")
}

/// A B for A (m, k) and B (k, n)
pub fn gemm(m: usize, n: usize, k: usize, a: &[f64], b: &[f64]) -> Vec<f64> {
    assert!(a.len() >= m * k && b.len() >= k * n);
    let mut c = vec![0.0; m * n];
    // SAFETY: the sizes are asserted above
    unsafe {
        cblas_dgemm(
            COL,
            NO,
            NO,
            int(m),
            int(n),
            int(k),
            1.0,
            a.as_ptr(),
            int(m),
            b.as_ptr(),
            int(k),
            0.0,
            c.as_mut_ptr(),
            int(m),
        );
    }
    c
}

/// an LU with its pivots
pub struct Lu {
    n: usize,
    a: Vec<f64>,
    piv: Vec<i32>,
}

impl Lu {
    pub fn new(n: usize, mut a: Vec<f64>) -> Lu {
        assert_eq!(a.len(), n * n);
        let (mut piv, mut info, ni) = (vec![0i32; n], 0, int(n));
        // SAFETY: a is n by n and piv has n entries
        unsafe { dgetrf(&ni, &ni, a.as_mut_ptr(), &ni, piv.as_mut_ptr(), &mut info) };
        assert!(info >= 0, "dgetrf {info}");
        Lu { n, a, piv }
    }

    pub fn solve(&self, b: &mut [f64], transpose: bool) {
        assert_eq!(b.len(), self.n);
        let (n, one, mut info) = (int(self.n), 1, 0);
        let t = if transpose { b'T' } else { b'N' };
        // SAFETY: the factors and b have order n
        unsafe { dgetrs(&t, &n, &one, self.a.as_ptr(), &n, self.piv.as_ptr(), b.as_mut_ptr(), &n, &mut info) };
        assert_eq!(info, 0, "dgetrs");
    }

    /// the last `keep` rows of A^-1 B, for B (n, cols)
    pub fn solve_last_rows(&self, b: &mut [f64], cols: usize, keep: usize) -> Vec<f64> {
        let n = self.n;
        assert!(b.len() == n * cols && keep <= n);
        let (ni, nc, one) = (int(n), int(cols), 1);
        let at = n - keep;
        // SAFETY: b is n by cols, and the block of the back substitution lies inside the factors
        unsafe {
            dlaswp(&nc, b.as_mut_ptr(), &ni, &one, &ni, self.piv.as_ptr(), &one);
            cblas_dtrsm(COL, LEFT, LOWER, NO, UNIT, ni, nc, 1.0, self.a.as_ptr(), ni, b.as_mut_ptr(), ni);
            cblas_dtrsm(
                COL,
                LEFT,
                UPPER,
                NO,
                NONUNIT,
                int(keep),
                nc,
                1.0,
                self.a.as_ptr().add(at + at * n),
                ni,
                b.as_mut_ptr().add(at),
                ni,
            );
        }
        let mut out = vec![0.0; keep * cols];
        for q in 0..cols {
            out[q * keep..(q + 1) * keep].copy_from_slice(&b[at + q * n..n + q * n]);
        }
        out
    }
}

pub struct Zlu {
    n: usize,
    a: Vec<C64>,
    piv: Vec<i32>,
}

impl Zlu {
    pub fn new(n: usize, mut a: Vec<C64>) -> Zlu {
        assert_eq!(a.len(), n * n);
        let (mut piv, mut info, ni) = (vec![0i32; n], 0, int(n));
        // SAFETY: a is n by n and piv has n entries
        unsafe { zgetrf(&ni, &ni, a.as_mut_ptr(), &ni, piv.as_mut_ptr(), &mut info) };
        assert!(info >= 0, "zgetrf {info}");
        Zlu { n, a, piv }
    }

    pub fn solve(&self, b: &mut [C64]) {
        assert_eq!(b.len(), self.n);
        let (n, one, mut info) = (int(self.n), 1, 0);
        // SAFETY: the factors and b have order n
        unsafe { zgetrs(&b'N', &n, &one, self.a.as_ptr(), &n, self.piv.as_ptr(), b.as_mut_ptr(), &n, &mut info) };
        assert_eq!(info, 0, "zgetrs");
    }
}

/// a QR of an (m, n) matrix with m >= n
pub struct Qr {
    m: usize,
    n: usize,
    a: Vec<f64>,
    tau: Vec<f64>,
}

impl Qr {
    pub fn new(m: usize, n: usize, mut a: Vec<f64>) -> Qr {
        assert!(a.len() == m * n && m >= n);
        let (mi, ni, mut info) = (int(m), int(n), 0);
        let lwork = int(64 * n);
        let (mut tau, mut work) = (vec![0.0; n], vec![0.0; 64 * n]);
        // SAFETY: the sizes are those of the buffers
        unsafe { dgeqrf(&mi, &ni, a.as_mut_ptr(), &mi, tau.as_mut_ptr(), work.as_mut_ptr(), &lwork, &mut info) };
        assert_eq!(info, 0, "dgeqrf");
        Qr { m, n, a, tau }
    }

    /// Q^T C (or Q C) in place, for C (m, cols)
    pub fn apply(&self, c: &mut [f64], transpose: bool) {
        let cols = c.len() / self.m;
        assert_eq!(c.len(), cols * self.m);
        let (m, n, nc, mut info) = (int(self.m), int(self.n), int(cols), 0);
        let t = if transpose { b'T' } else { b'N' };
        let lwork = int(64 * cols.max(1));
        let mut work = vec![0.0; 64 * cols.max(1)];
        // SAFETY: C is m by cols and the reflectors are m by n
        unsafe {
            dormqr(
                &b'L',
                &t,
                &m,
                &nc,
                &n,
                self.a.as_ptr(),
                &m,
                self.tau.as_ptr(),
                c.as_mut_ptr(),
                &m,
                work.as_mut_ptr(),
                &lwork,
                &mut info,
            )
        };
        assert_eq!(info, 0, "dormqr");
    }

    /// R^-1 b (or R^-T b) in place, b of length n
    pub fn solve_r(&self, b: &mut [f64], transpose: bool) {
        assert_eq!(b.len(), self.n);
        let (m, n) = (int(self.m), int(self.n));
        let t = if transpose { TR } else { NO };
        // SAFETY: R is the leading n by n of the factors
        unsafe { cblas_dtrsm(COL, LEFT, UPPER, t, NONUNIT, n, 1, 1.0, self.a.as_ptr(), m, b.as_mut_ptr(), n) };
    }
}
