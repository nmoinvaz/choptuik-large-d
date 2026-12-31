//! Gauss-Legendre points and the weights of the radial integrals int r^a s(r) dr over one cell.

/// Nodes and weights of the n-point Gauss-Legendre rule on [0, 1].
pub fn legendre01(n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut x = vec![0.0; n];
    let mut w = vec![0.0; n];
    for i in 0..n {
        let mut z = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut dp = 0.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, z);
            for k in 2..=n {
                let k = k as f64;
                let p2 = ((2.0 * k - 1.0) * z * p1 - (k - 1.0) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            dp = n as f64 * (z * p1 - p0) / (z * z - 1.0);
            let dz = p1 / dp;
            z -= dz;
            if dz.abs() < 1e-16 {
                break;
            }
        }
        x[n - 1 - i] = 0.5 * (1.0 + z);
        w[n - 1 - i] = 1.0 / ((1.0 - z * z) * dp * dp);
    }
    (x, w)
}

/// Weights W_q with int_0^1 t^a s(t) dt = sum_q W_q s(t_q), exact for s of degree below t.len().
pub fn power_weights(t: &[f64], a: f64) -> Vec<f64> {
    let n = t.len();
    let mut m = vec![0.0; n * (n + 1)];
    // shifted Legendre moments keep the system well conditioned
    let shifted = |k: usize, s: f64| -> f64 {
        let z = 2.0 * s - 1.0;
        let (mut p0, mut p1) = (1.0, z);
        if k == 0 {
            return 1.0;
        }
        for j in 2..=k {
            let j = j as f64;
            let p2 = ((2.0 * j - 1.0) * z * p1 - (j - 1.0) * p0) / j;
            p0 = p1;
            p1 = p2;
        }
        p1
    };
    for k in 0..n {
        for q in 0..n {
            m[k * (n + 1) + q] = shifted(k, t[q]);
        }
        // int_0^1 t^a P_k(2t - 1) dt = prod_{j<k} (a - j) / prod_{j<=k} (a + 1 + j)
        let mut v = 1.0 / (a + 1.0);
        for j in 0..k {
            v *= (a - j as f64) / (a + 2.0 + j as f64);
        }
        m[k * (n + 1) + n] = v;
    }
    solve(&mut m, n)
}

fn solve(m: &mut [f64], n: usize) -> Vec<f64> {
    let w = n + 1;
    for c in 0..n {
        let p = (c..n)
            .max_by(|&i, &j| m[i * w + c].abs().total_cmp(&m[j * w + c].abs()))
            .unwrap();
        for k in 0..w {
            m.swap(c * w + k, p * w + k);
        }
        for i in c + 1..n {
            let f = m[i * w + c] / m[c * w + c];
            for k in c..w {
                m[i * w + k] -= f * m[c * w + k];
            }
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = m[i * w + n];
        for k in i + 1..n {
            s -= m[i * w + k] * x[k];
        }
        x[i] = s / m[i * w + i];
    }
    x
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn power_weights_integrate_powers() {
        let (t, _) = legendre01(5);
        for a in [0.0, -0.2, 1.8, 3.8] {
            let w = power_weights(&t, a);
            for k in 0..5 {
                let v: f64 = t.iter().zip(&w).map(|(x, w)| w * x.powi(k)).sum();
                assert!(
                    (v - 1.0 / (a + k as f64 + 1.0)).abs() < 1e-13,
                    "a {a} k {k}: {v}"
                );
            }
        }
    }
}
