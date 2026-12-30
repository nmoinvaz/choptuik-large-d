//! Angular functions on the S^n of a null cone, even under y -> -y, with n = D - 2 real.
//! Scalars are expanded in C_l^((n-1)/2)(y), the shift b in their derivatives and f in their second derivatives,
//! each scaled to 1 at the pole.

/// Gegenbauer polynomial C_k^alpha(y).
pub fn gegenbauer(k: usize, alpha: f64, y: f64) -> f64 {
    if k == 0 {
        return 1.0;
    }
    let (mut p0, mut p1) = (1.0, 2.0 * alpha * y);
    for j in 2..=k {
        let j = j as f64;
        let p2 = (2.0 * (j + alpha - 1.0) * y * p1 - (j + 2.0 * alpha - 2.0) * p0) / j;
        p0 = p1;
        p1 = p2;
    }
    p1
}

/// d^d/dy^d of C_k^alpha(y) / C_k^alpha(1).
pub fn scaled(k: usize, alpha: f64, y: f64, d: usize) -> f64 {
    if d > k {
        return 0.0;
    }
    let mut c = 1.0;
    for j in 0..d {
        c *= 2.0 * (alpha + j as f64);
    }
    c * gegenbauer(k - d, alpha + d as f64, y) / gegenbauer(k, alpha, 1.0)
}

/// Positive nodes of the 2m-point Gauss rule of weight (1 - y^2)^(alpha - 1/2), weights summing to 1.
pub fn gauss_even(m: usize, alpha: f64) -> (Vec<f64>, Vec<f64>) {
    let k = 2 * m;
    let mut ys = Vec::with_capacity(m);
    for i in 0..m {
        // bisection then Newton between sign changes of C_k
        let mut z =
            (std::f64::consts::PI * (i as f64 + 0.5 * alpha + 0.5) / (k as f64 + alpha)).cos();
        for _ in 0..100 {
            let p = gegenbauer(k, alpha, z);
            let dp = 2.0 * alpha * gegenbauer(k - 1, alpha + 1.0, z);
            let mut dz = p / dp;
            // keep away from roots already found
            let s: f64 = ys
                .iter()
                .map(|&q: &f64| 1.0 / (z - q) + 1.0 / (z + q))
                .sum();
            dz /= 1.0 - dz * s;
            z -= dz;
            if dz.abs() < 1e-16 {
                break;
            }
        }
        ys.push(z.abs());
    }
    ys.sort_by(f64::total_cmp);
    let mut w: Vec<f64> = ys
        .iter()
        .map(|&z| {
            let dp = 2.0 * alpha * gegenbauer(k - 1, alpha + 1.0, z);
            1.0 / ((1.0 - z * z) * dp * dp)
        })
        .collect();
    let s: f64 = w.iter().sum();
    w.iter_mut().for_each(|v| *v /= s);
    (ys, w)
}

/// A set of functions of y on the collocation points, with the projection onto them.
pub struct Set {
    /// number of functions
    pub len: usize,
    /// degree l of the first function; the k-th has l = l0 + 2k
    pub l0: usize,
    /// value, first and second derivative: [d][point * len + k]
    pub v: [Vec<f64>; 3],
    /// projection: coefficient k = sum_j a[k * m + j] g(y_j)
    pub a: Vec<f64>,
}

pub struct Basis {
    pub alpha: f64,
    pub y: Vec<f64>,
    pub w: Vec<f64>,
    /// scalars, l = 0, 2, ..., 2 (nl - 1)
    pub s: Set,
    /// the shift b, l = 2, 4, ...
    pub b: Set,
    /// f, l = 2, 4, ...
    pub f: Set,
}

impl Basis {
    /// nl even degrees on m points; `weight_n` is the n whose angular functions and weight are used.
    pub fn new(weight_n: f64, nl: usize, m: usize) -> Self {
        assert!(nl >= 1 && m >= nl);
        let alpha = 0.5 * (weight_n - 1.0);
        let (y, w) = gauss_even(m, alpha);
        let make = |len: usize, l0: usize, shift: usize| -> Set {
            // functions: the shift-th derivative of C_l, scaled to 1 at the pole
            let k_of = |k: usize| l0 + 2 * k - shift;
            let al = alpha + shift as f64;
            let v: [Vec<f64>; 3] = std::array::from_fn(|d| {
                let mut out = vec![0.0; m * len];
                for j in 0..m {
                    for k in 0..len {
                        out[j * len + k] = scaled(k_of(k), al, y[j], d);
                    }
                }
                out
            });
            let mut a = vec![0.0; len * m];
            for k in 0..len {
                let wt = |j: usize| w[j] * (1.0 - y[j] * y[j]).powi(shift as i32);
                let norm: f64 = (0..m)
                    .map(|j| wt(j) * v[0][j * len + k] * v[0][j * len + k])
                    .sum();
                for j in 0..m {
                    a[k * m + j] = wt(j) * v[0][j * len + k] / norm;
                }
            }
            Set { len, l0, v, a }
        };
        Basis {
            alpha,
            s: make(nl, 0, 0),
            b: make(nl - 1, 2, 1),
            f: make(nl - 1, 2, 2),
            y,
            w,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quadrature_and_projections() {
        for n in [2.0, 1.8, 1.9, 3.0] {
            for (nl, m) in [(1, 1), (3, 5), (5, 8), (9, 14)] {
                let b = Basis::new(n, nl, m);
                // average of y^2 over S^n is 1 / (n + 1)
                let v: f64 = b.y.iter().zip(&b.w).map(|(y, w)| w * y * y).sum();
                assert!(
                    m < 2 || (v - 1.0 / (n + 1.0)).abs() < 1e-13,
                    "n {n} m {m} {v}"
                );
                for set in [&b.s, &b.b, &b.f] {
                    for k in 0..set.len {
                        for i in 0..set.len {
                            let c: f64 = (0..m)
                                .map(|j| set.a[i * m + j] * set.v[0][j * set.len + k])
                                .sum();
                            let want = if i == k { 1.0 } else { 0.0 };
                            assert!((c - want).abs() < 1e-11, "n {n} nl {nl} {i} {k} {c}");
                        }
                    }
                }
            }
        }
    }
}
