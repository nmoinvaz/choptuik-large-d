//! One outgoing null cone: from r, psi and f on it, integrate gam, b, B, X f and X psi outward from the regular
//! center and give the rate of change of the state, with the nodes falling inward.

use crate::basis::{Basis, Set};
use crate::eqs::{self, Drop, Jet};
use crate::quad::{legendre01, power_weights};

/// Gauss points per cell, and in the cell at the center.
const Q: usize = 3;
const Q0: usize = 5;
/// fine points that give the weights of r^a on a cell near the center and on the others
const FINE: [usize; 2] = [12, 4];
/// from this cell on, r^a at the Gauss points is as good as the product weights
const FAR: usize = 32;
/// points of the radial interpolation: centered for degrees l <= 2, and for higher degrees ending at the cell's
/// outer node, so that no node depends on one outside it through the stiff centrifugal terms
const ST: usize = 6;
const CAUSAL: usize = 4;

/// Extra sources of the five integrals, for manufactured solutions.
pub trait Forcing {
    fn src(&self, u: f64, r: f64, y: f64) -> [f64; 5];
}

/// State: node radii (r[0] = 0) and the coefficients psi[node * nl + k], f[node * nf + k].
#[derive(Clone, Default)]
pub struct State {
    pub u: f64,
    pub r: Vec<f64>,
    pub psi: Vec<f64>,
    pub f: Vec<f64>,
}

/// What a solve of the cone leaves at the nodes.
#[derive(Clone, Default)]
pub struct Aux {
    pub psir: Vec<f64>,
    pub fr: Vec<f64>,
    pub gam: Vec<f64>,
    pub b: Vec<f64>,
    pub br: Vec<f64>,
    pub bb: Vec<f64>,
    pub xpsi: Vec<f64>,
    pub xf: Vec<f64>,
    /// average over the sphere of the Hawking compactness, and its largest value over y, at each node
    pub comp: Vec<f64>,
    pub comp_max: Vec<f64>,
    /// y where comp_max is reached
    pub comp_y: Vec<f64>,
    /// speed of each node, dr/du
    pub speed: Vec<f64>,
    /// largest gam over r and y and its y
    pub gam_top: (f64, f64),
    /// largest r d gam / dr over r and y, with its r and y
    pub grow: (f64, f64, f64),
}

pub struct Rates {
    pub r: Vec<f64>,
    pub psi: Vec<f64>,
    pub f: Vec<f64>,
}

impl Rates {
    pub fn new() -> Self {
        Rates {
            r: Vec::new(),
            psi: Vec::new(),
            f: Vec::new(),
        }
    }
}

impl Default for Rates {
    fn default() -> Self {
        Self::new()
    }
}

/// Quadrature points of one grid with their interpolation weights from the nodes.
#[derive(Default)]
struct Points {
    r: Vec<f64>,
    /// first node of the stencil and the weights of each point
    start: Vec<usize>,
    lag: Vec<[f64; ST]>,
    /// the same for the stencil that ends at the outer node of the cell, of CAUSAL points or fewer
    inner: Vec<(usize, usize, [f64; CAUSAL])>,
    /// copy of Cone::centered
    centered: usize,
    /// first point of each cell, plus the total
    cell: Vec<usize>,
    /// quadrature weights with r^a included, for a = 0, n, n - 2, n / 2 - 1
    w: [Vec<f64>; 4],
}

#[derive(Default)]
struct Work {
    pts: Points,
    /// values at the quadrature points and collocation points
    v: [Vec<f64>; 17],
    src: Vec<f64>,
    modes: Vec<f64>,
    modes2: Vec<f64>,
    exponentials: Vec<eqs::Exps>,
    ynode: [Vec<f64>; 9],
}

// indices into Work::v
const F_: usize = 0;
const FR: usize = 1;
const FY: usize = 2;
const FRY: usize = 3;
const FYY: usize = 4;
const PR: usize = 5;
const PY: usize = 6;
const PRY: usize = 7;
const PYY: usize = 8;
const GAM: usize = 9;
const GY: usize = 10;
const GYY: usize = 11;
const BV: usize = 12;
const BR: usize = 13;
const BY: usize = 14;
const BRY: usize = 15;
const BB: usize = 16;

pub struct Cone {
    pub n: f64,
    pub basis: Basis,
    pub drop: Drop,
    /// Kreiss-Oliger strength
    pub ko: f64,
    /// node i keeps the degrees l <= 2 and those with l (l + n - 1) <= keep i
    pub keep: f64,
    /// degrees up to this one use the centered stencils
    pub centered: usize,
    xg: Vec<f64>,
    wg: Vec<f64>,
    x0: Vec<f64>,
    pw0: [Vec<f64>; 4],
    /// (position, weight, the Lagrange values of the Q points) on [0, 1], for FINE[0] and FINE[1] points
    fine: [Vec<(f64, f64, [f64; Q])>; 2],
    powers: [f64; 4],
    work: Work,
}

fn lagrange<const K: usize>(x: &[f64], t: f64) -> [f64; K] {
    let mut w = [1.0; K];
    for j in 0..K {
        for m in 0..K {
            if m != j {
                w[j] *= (t - x[m]) / (x[j] - x[m]);
            }
        }
    }
    w
}

/// Lagrange weights on K nodes from `first`, with the denominators formed once for all the points that use them.
#[derive(Clone, Copy)]
struct Stencil<const K: usize> {
    first: usize,
    x: [f64; K],
    scale: [f64; K],
}

impl<const K: usize> Default for Stencil<K> {
    fn default() -> Self {
        Stencil {
            first: 0,
            x: [0.0; K],
            scale: [0.0; K],
        }
    }
}

impl<const K: usize> Stencil<K> {
    fn new(r: &[f64], first: usize) -> Self {
        let x: [f64; K] = std::array::from_fn(|j| r[first + j]);
        let scale = std::array::from_fn(|j| {
            1.0 / (0..K)
                .filter(|&m| m != j)
                .map(|m| x[j] - x[m])
                .product::<f64>()
        });
        Stencil { first, x, scale }
    }

    #[inline]
    fn at(&self, t: f64) -> [f64; K] {
        let mut w = self.scale;
        let mut p = 1.0;
        for j in 0..K {
            w[j] *= p;
            p *= t - self.x[j];
        }
        let mut p = 1.0;
        for j in (0..K).rev() {
            w[j] *= p;
            p *= t - self.x[j];
        }
        w
    }
}

/// weights d_j with f'(x_i) = sum_j d_j f(x_j) on 5 nodes
fn deriv5(x: &[f64], i: usize) -> [f64; 5] {
    let mut d = [0.0; 5];
    for j in 0..5 {
        if j == i {
            d[j] = (0..5)
                .filter(|&m| m != i)
                .map(|m| 1.0 / (x[i] - x[m]))
                .sum();
        } else {
            let mut num = 1.0;
            let mut den = 1.0;
            for m in 0..5 {
                if m != j {
                    den *= x[j] - x[m];
                    if m != i {
                        num *= x[i] - x[m];
                    }
                }
            }
            d[j] = num / den;
        }
    }
    d
}

/// d/dr of each column of f[node * nm + k]
pub fn node_derivative(r: &[f64], f: &[f64], nm: usize, out: &mut Vec<f64>) {
    let w: Vec<(usize, [f64; 5])> = derivative_weights(r);
    apply::<5>(&w, f, nm, out);
}

fn derivative_weights(r: &[f64]) -> Vec<(usize, [f64; 5])> {
    let m = r.len();
    (0..m)
        .map(|i| {
            let s = i.saturating_sub(2).min(m - 5);
            (s, deriv5(&r[s..s + 5], i - s))
        })
        .collect()
}

/// Sixth-order dissipation from the divided difference over seven nodes, so that it vanishes on quintics however
/// the nodes are spaced. On equal spacing it is eps / (64 h) times the sixth difference. None at the center node.
fn dissipation_weights(r: &[f64], eps: f64) -> Vec<(usize, [f64; 7])> {
    let m = r.len();
    let mut out = vec![(0, [0.0; 7]); m];
    for (i, o) in out.iter_mut().enumerate().skip(1) {
        let s = i.saturating_sub(3).min(m - 7);
        let h = (r[s + 6] - r[s]) / 6.0;
        let scale = eps * 720.0 * h.powi(5) / 64.0 / h.powi(6);
        let w = std::array::from_fn(|j| {
            let p: f64 = (0..7)
                .filter(|&a| a != j)
                .map(|a| (r[s + j] - r[s + a]) / h)
                .product();
            scale / p
        });
        *o = (s, w);
    }
    out
}

/// out[i * nm + k] = sum_j w_i[j] f[(s_i + j) * nm + k]
fn apply<const K: usize>(w: &[(usize, [f64; K])], f: &[f64], nm: usize, out: &mut Vec<f64>) {
    out.clear();
    out.resize(w.len() * nm, 0.0);
    add_applied(w, f, nm, out);
}

fn add_applied<const K: usize>(w: &[(usize, [f64; K])], f: &[f64], nm: usize, out: &mut [f64]) {
    for (i, (s, w)) in w.iter().enumerate() {
        for j in 0..K {
            for k in 0..nm {
                out[i * nm + k] += w[j] * f[(s + j) * nm + k];
            }
        }
    }
}

/// out[row * ny + j] = sum_k modes[row * nm + k] v[j * nm + k]
fn synth(modes: &[f64], set: &Set, d: usize, ny: usize, out: &mut Vec<f64>) {
    let nm = set.len;
    let rows = if nm == 0 {
        out.len() / ny
    } else {
        modes.len() / nm
    };
    out.clear();
    out.resize(rows * ny, 0.0);
    if nm == 0 {
        return;
    }
    let v = &set.v[d];
    for (row, o) in modes.chunks_exact(nm).zip(out.chunks_exact_mut(ny)) {
        for j in 0..ny {
            let mut s = 0.0;
            for k in 0..nm {
                s += row[k] * v[j * nm + k];
            }
            o[j] = s;
        }
    }
}

/// out[row * nm + k] = sum_j a[k * ny + j] vals[row * ny + j]
fn project(vals: &[f64], set: &Set, ny: usize, out: &mut Vec<f64>) {
    let nm = set.len;
    let rows = vals.len() / ny;
    out.clear();
    out.resize(rows * nm, 0.0);
    if nm == 0 {
        return;
    }
    for (row, o) in vals.chunks_exact(ny).zip(out.chunks_exact_mut(nm)) {
        for k in 0..nm {
            let a = &set.a[k * ny..(k + 1) * ny];
            let mut s = 0.0;
            for j in 0..ny {
                s += a[j] * row[j];
            }
            o[k] = s;
        }
    }
}

impl Points {
    /// values at the points of the columns of nodes[node * set.len + k]
    fn interp(&self, nodes: &[f64], set: &Set, out: &mut Vec<f64>) {
        let (np, nm) = (self.r.len(), set.len);
        out.clear();
        out.resize(np * nm, 0.0);
        let wide = (0..nm)
            .take_while(|k| set.l0 + 2 * k <= self.centered)
            .count();
        for q in 0..np {
            let s = self.start[q];
            let l = &self.lag[q];
            for j in 0..ST {
                for k in 0..wide {
                    out[q * nm + k] += l[j] * nodes[(s + j) * nm + k];
                }
            }
            if wide < nm {
                let (s, len, l) = &self.inner[q];
                for j in 0..*len {
                    for k in wide..nm {
                        out[q * nm + k] += l[j] * nodes[(s + j) * nm + k];
                    }
                }
            }
        }
    }

    /// running integral from the center of the columns of src[point * nm + k] with the weights of power `p`
    fn integrate(&self, src: &[f64], nm: usize, p: usize, out: &mut Vec<f64>) {
        let cells = self.cell.len() - 1;
        out.clear();
        out.resize((cells + 1) * nm, 0.0);
        let w = &self.w[p];
        for c in 0..cells {
            for k in 0..nm {
                let mut s = out[c * nm + k];
                for q in self.cell[c]..self.cell[c + 1] {
                    s += w[q] * src[q * nm + k];
                }
                out[(c + 1) * nm + k] = s;
            }
        }
    }
}

impl Cone {
    pub fn new(n: f64, basis: Basis, drop: Drop, ko: f64) -> Self {
        let (xg, wg) = legendre01(Q);
        let (x0, _) = legendre01(Q0);
        // the sources of X f and X psi carry 1 / r, so they are integrated as r times the source
        let powers = [0.0, n, n - 2.0, 0.5 * n - 1.0];
        let pw0 = std::array::from_fn(|i| power_weights(&x0, powers[i]));
        let fine = std::array::from_fn(|i| {
            let (t, w) = legendre01(FINE[i]);
            t.iter()
                .zip(&w)
                .map(|(&t, &w)| (t, w, lagrange::<Q>(&xg, t)))
                .collect()
        });
        Cone {
            fine,
            n,
            basis,
            drop,
            ko,
            keep: 8.0,
            centered: 2,
            xg,
            wg,
            x0,
            pw0,
            powers,
            work: Work::default(),
        }
    }

    /// removes from the state the degrees that the nodes next to the center do not keep
    pub fn filter_state(&self, st: &mut State) {
        filter(&self.basis.s, &mut st.psi, (self.n, self.keep));
        filter(&self.basis.f, &mut st.f, (self.n, self.keep));
    }

    fn set_points(&mut self, r: &[f64]) {
        let m = r.len();
        let p = &mut self.work.pts;
        p.centered = self.centered;
        // some degree of the basis is above the centered ones
        let causal = 2 * self.basis.s.len.saturating_sub(1) > self.centered;
        let np = Q0 + Q * (m - 2);
        p.r.clear();
        p.start.clear();
        p.lag.clear();
        p.inner.clear();
        p.cell.clear();
        for w in p.w.iter_mut() {
            w.clear();
        }
        p.r.reserve(np);
        let mut wide = Stencil::<ST>::default();
        for c in 0..m - 1 {
            let h = r[c + 1] - r[c];
            let s = c.saturating_sub(2).min(m - ST);
            if c == 0 || s != wide.first {
                wide = Stencil::new(r, s);
            }
            p.cell.push(p.r.len());
            let count = if c == 0 { Q0 } else { Q };
            let len = CAUSAL.min(c + 2);
            let first = c + 2 - len;
            let short = (causal && len == CAUSAL).then(|| Stencil::<CAUSAL>::new(r, first));
            for q in 0..count {
                let t = if c == 0 {
                    r[0] + h * self.x0[q]
                } else {
                    r[c] + h * self.xg[q]
                };
                p.r.push(t);
                p.start.push(s);
                p.lag.push(wide.at(t));
                if causal {
                    let mut l = [0.0; CAUSAL];
                    match (&short, len) {
                        (Some(st), _) => l = st.at(t),
                        (None, 2) => {
                            l[..2].copy_from_slice(&lagrange::<2>(&r[first..first + 2], t))
                        }
                        (None, _) => {
                            l[..3].copy_from_slice(&lagrange::<3>(&r[first..first + 3], t))
                        }
                    }
                    p.inner.push((first, len, l));
                }
                if c == 0 {
                    for a in 0..4 {
                        p.w[a].push(h.powf(self.powers[a] + 1.0) * self.pw0[a][q]);
                    }
                }
            }
            if c > 0 {
                // the integral over the cell of r^a times the Lagrange polynomial of each point
                for a in 0..4 {
                    let power = self.powers[a];
                    let mut w = [0.0; Q];
                    if power == 0.0 {
                        w.iter_mut().zip(&self.wg).for_each(|(w, g)| *w = h * g);
                    } else if power == 1.0 || power == 2.0 || c >= FAR {
                        // Gauss points are exact for these, and far from the center the power is smooth on a cell
                        for q in 0..Q {
                            let t = p.r[p.r.len() - Q + q];
                            let v = if power == 2.0 { t * t } else { t.powf(power) };
                            w[q] = h * self.wg[q] * v;
                        }
                    } else {
                        for (x, g, l) in &self.fine[usize::from(c >= 8)] {
                            let v = h * g * (r[c] + h * x).powf(power);
                            (0..Q).for_each(|q| w[q] += v * l[q]);
                        }
                    }
                    p.w[a].extend_from_slice(&w);
                }
            }
        }
        p.cell.push(p.r.len());
    }

    /// Solves the cone of the state and returns the rates.
    pub fn eval(
        &mut self,
        st: &State,
        forcing: Option<&dyn Forcing>,
        aux: &mut Aux,
        out: &mut Rates,
    ) {
        let m = st.r.len();
        assert!(m >= 8, "too few nodes");
        self.set_points(&st.r);
        let n = self.n;
        let drop = self.drop;
        let ko = self.ko;
        let near = (n, self.keep);
        let Cone { basis, work, .. } = self;
        let ny = basis.y.len();
        let (nl, nf, nbm) = (basis.s.len, basis.f.len, basis.b.len);
        let Work {
            pts,
            v,
            src,
            modes,
            modes2,
            exponentials,
            ynode,
        } = work;
        let np = pts.r.len();

        let slopes = derivative_weights(&st.r);
        apply(&slopes, &st.psi, nl, &mut aux.psir);
        apply(&slopes, &st.f, nf, &mut aux.fr);

        // f, psi and their derivatives at the points
        pts.interp(&st.f, &basis.f, modes);
        synth_sized(modes, &basis.f, 0, ny, np, &mut v[F_]);
        synth_sized(modes, &basis.f, 1, ny, np, &mut v[FY]);
        synth_sized(modes, &basis.f, 2, ny, np, &mut v[FYY]);
        pts.interp(&aux.fr, &basis.f, modes);
        synth_sized(modes, &basis.f, 0, ny, np, &mut v[FR]);
        synth_sized(modes, &basis.f, 1, ny, np, &mut v[FRY]);
        pts.interp(&st.psi, &basis.s, modes);
        synth(modes, &basis.s, 1, ny, &mut v[PY]);
        synth(modes, &basis.s, 2, ny, &mut v[PYY]);
        pts.interp(&aux.psir, &basis.s, modes);
        synth(modes, &basis.s, 0, ny, &mut v[PR]);
        synth(modes, &basis.s, 1, ny, &mut v[PRY]);

        let extra: Vec<[f64; 5]> = match forcing {
            Some(fc) => (0..np * ny)
                .map(|i| fc.src(st.u, pts.r[i / ny], basis.y[i % ny]))
                .collect(),
            None => Vec::new(),
        };
        let forced = |i: usize, e: usize| if extra.is_empty() { 0.0 } else { extra[i][e] };

        let base = |v: &[Vec<f64>; 17], i: usize| -> Jet {
            Jet {
                r: pts.r[i / ny],
                y: basis.y[i % ny],
                f: v[F_][i],
                f_r: v[FR][i],
                f_y: v[FY][i],
                f_ry: v[FRY][i],
                f_yy: v[FYY][i],
                psi_r: v[PR][i],
                psi_y: v[PY][i],
                psi_ry: v[PRY][i],
                psi_yy: v[PYY][i],
                ..Jet::default()
            }
        };

        // gam
        src.clear();
        src.extend((0..np * ny).map(|i| eqs::gam_r_drop(n, &base(v, i), drop) + forced(i, 0)));
        project(src, &basis.s, ny, modes2);
        pts.integrate(modes2, nl, 0, &mut aux.gam);
        pts.interp(&aux.gam, &basis.s, modes);
        synth(modes, &basis.s, 0, ny, &mut v[GAM]);
        synth(modes, &basis.s, 1, ny, &mut v[GY]);
        synth(modes, &basis.s, 2, ny, &mut v[GYY]);

        if nbm == 0 {
            for x in [&mut aux.br, &mut aux.b] {
                x.clear();
            }
            for q in [BR, BRY, BV, BY] {
                v[q].clear();
                v[q].resize(np * ny, 0.0);
            }
        } else {
            // b, through Q_b = r^{n+2} e^{2(n-1)F - gam} b_r
            src.clear();
            src.extend((0..np * ny).map(|i| {
                let mut j = base(v, i);
                j.gam_y = v[GY][i];
                eqs::src_b(n, &j) + forced(i, 1)
            }));
            project(src, &basis.b, ny, modes2);
            pts.integrate(modes2, nbm, 1, modes);
            // b_r at the nodes
            synth_sized(modes, &basis.b, 0, ny, m, &mut ynode[0]);
            synth_sized(&st.f, &basis.f, 0, ny, m, &mut ynode[1]);
            synth(&aux.gam, &basis.s, 0, ny, &mut ynode[2]);
            for i in 1..m {
                let r = st.r[i];
                let scale = r.powf(-(n + 2.0));
                for j in 0..ny {
                    let s = 1.0 - basis.y[j] * basis.y[j];
                    let k = i * ny + j;
                    ynode[0][k] *= scale * (ynode[2][k] - 2.0 * (n - 1.0) * s * ynode[1][k]).exp();
                }
            }
            {
                let l = lagrange::<ST>(&st.r[1..=ST], 0.0);
                for j in 0..ny {
                    ynode[0][j] = (0..ST).map(|a| l[a] * ynode[0][(a + 1) * ny + j]).sum();
                }
            }
            project(&ynode[0], &basis.b, ny, &mut aux.br);
            // b_r vanishes at the center for every degree but 2
            aux.br.iter_mut().take(nbm).skip(1).for_each(|x| *x = 0.0);
            pts.interp(&aux.br, &basis.b, modes);
            synth_sized(modes, &basis.b, 0, ny, np, &mut v[BR]);
            synth_sized(modes, &basis.b, 1, ny, np, &mut v[BRY]);
            pts.integrate(modes, nbm, 0, &mut aux.b);
            pts.interp(&aux.b, &basis.b, modes);
            synth_sized(modes, &basis.b, 0, ny, np, &mut v[BV]);
            synth_sized(modes, &basis.b, 1, ny, np, &mut v[BY]);
        }
        exponentials.clear();
        exponentials.extend((0..np * ny).map(|i| {
            let mut j = base(v, i);
            j.gam = v[GAM][i];
            eqs::exps(n, &j)
        }));

        // B, through Q_B = r^{n-1} B
        src.clear();
        src.extend((0..np * ny).map(|i| {
            let mut j = base(v, i);
            j.gam = v[GAM][i];
            j.gam_y = v[GY][i];
            j.gam_yy = v[GYY][i];
            j.b = v[BV][i];
            j.b_r = v[BR][i];
            j.b_y = v[BY][i];
            j.b_ry = v[BRY][i];
            eqs::src_bb(n, &j, &exponentials[i]) + forced(i, 2)
        }));
        project(src, &basis.s, ny, modes2);
        pts.integrate(modes2, nl, 2, &mut aux.bb);
        for i in 1..m {
            let scale = st.r[i].powf(1.0 - n);
            for k in 0..nl {
                aux.bb[i * nl + k] *= scale;
            }
        }
        for k in 0..nl {
            aux.bb[k] = if k == 0 { 0.5 } else { 0.0 };
        }
        pts.interp(&aux.bb, &basis.s, modes);
        synth(modes, &basis.s, 0, ny, &mut v[BB]);

        // X f and X psi, through Q = r^{n/2} X
        let full = |v: &[Vec<f64>; 17], i: usize| -> Jet {
            let mut j = base(v, i);
            j.gam = v[GAM][i];
            j.gam_y = v[GY][i];
            j.gam_yy = v[GYY][i];
            j.b = v[BV][i];
            j.b_r = v[BR][i];
            j.b_y = v[BY][i];
            j.b_ry = v[BRY][i];
            j.bb = v[BB][i];
            j
        };
        if nf > 0 {
            src.clear();
            src.extend((0..np * ny).map(|i| {
                let j = full(v, i);
                pts.r[i / ny] * (eqs::src_f(n, &j, &exponentials[i], drop) + forced(i, 3))
            }));
            project(src, &basis.f, ny, modes2);
            pts.integrate(modes2, nf, 3, &mut aux.xf);
        } else {
            aux.xf.clear();
        }
        src.clear();
        src.extend((0..np * ny).map(|i| {
            let j = full(v, i);
            pts.r[i / ny] * (eqs::src_psi(n, &j, &exponentials[i], drop) + forced(i, 4))
        }));
        project(src, &basis.s, ny, modes2);
        pts.integrate(modes2, nl, 3, &mut aux.xpsi);
        for i in 1..m {
            let scale = st.r[i].powf(-0.5 * n);
            for k in 0..nl {
                aux.xpsi[i * nl + k] *= scale;
            }
            for k in 0..nf {
                aux.xf[i * nf + k] *= scale;
            }
        }
        for k in 0..nl {
            aux.xpsi[k] = if k == 0 { 0.5 * aux.psir[0] } else { 0.0 };
        }

        // rates at the nodes: d psi/du = X psi + (B + V) psi_r + S b psi_y with dr/du = V
        synth(&aux.psir, &basis.s, 0, ny, &mut ynode[0]);
        synth(&st.psi, &basis.s, 1, ny, &mut ynode[1]);
        synth_sized(&aux.fr, &basis.f, 0, ny, m, &mut ynode[2]);
        synth_sized(&st.f, &basis.f, 1, ny, m, &mut ynode[3]);
        synth(&aux.xpsi, &basis.s, 0, ny, &mut ynode[4]);
        synth_sized(&aux.xf, &basis.f, 0, ny, m, &mut ynode[5]);
        synth_sized(&aux.b, &basis.b, 0, ny, m, &mut ynode[6]);
        synth(&aux.bb, &basis.s, 0, ny, &mut ynode[7]);
        synth_sized(&aux.b, &basis.b, 1, ny, m, &mut ynode[8]);
        aux.speed.clear();
        aux.speed.resize(m, 0.0);
        for i in 1..m {
            aux.speed[i] = -ynode[7][i * ny..(i + 1) * ny]
                .iter()
                .cloned()
                .fold(f64::NEG_INFINITY, f64::max);
        }
        src.clear();
        src.resize(m * ny, 0.0);
        modes.clear();
        modes.resize(m * ny, 0.0);
        for i in 0..m {
            for j in 0..ny {
                let k = i * ny + j;
                let s = 1.0 - basis.y[j] * basis.y[j];
                let adv = ynode[7][k] + aux.speed[i];
                let tw = s * ynode[6][k];
                src[k] = ynode[4][k] + adv * ynode[0][k] + tw * ynode[1][k];
                modes[k] = ynode[5][k] + adv * ynode[2][k] + tw * ynode[3][k];
            }
        }
        project(src, &basis.s, ny, &mut out.psi);
        project(modes, &basis.f, ny, &mut out.f);
        out.r.clear();
        out.r.extend_from_slice(&aux.speed);

        // where gam rises fastest in ln r; ynode[0] holds psi_r and ynode[2] f_r at the nodes
        aux.grow = (0.0, 0.0, 0.0);
        for i in 1..m {
            for j in 0..ny {
                let jet = Jet {
                    r: st.r[i],
                    y: basis.y[j],
                    psi_r: ynode[0][i * ny + j],
                    f_r: ynode[2][i * ny + j],
                    ..Jet::default()
                };
                let v = st.r[i] * eqs::gam_r(n, &jet);
                if v > aux.grow.0 {
                    aux.grow = (v, st.r[i], basis.y[j]);
                }
            }
        }

        // Hawking compactness, 1 - e^{-gam} (2 B + (2 r / n) div_y (S b))
        synth(&aux.gam, &basis.s, 0, ny, &mut ynode[2]);
        // gam_r >= 0, so the largest gam on each ray is at the edge
        aux.gam_top = (f64::NEG_INFINITY, 0.0);
        for j in 0..ny {
            let v = ynode[2][(m - 1) * ny + j];
            if v > aux.gam_top.0 {
                aux.gam_top = (v, basis.y[j]);
            }
        }
        aux.comp.clear();
        aux.comp.resize(m, 0.0);
        aux.comp_max.clear();
        aux.comp_max.resize(m, 0.0);
        aux.comp_y.clear();
        aux.comp_y.resize(m, 0.0);
        for i in 0..m {
            let mut avg = 0.0;
            let mut top = f64::NEG_INFINITY;
            for j in 0..ny {
                let k = i * ny + j;
                let y = basis.y[j];
                let div = (1.0 - y * y) * ynode[8][k] - n * y * ynode[6][k];
                let c = 1.0 - (-ynode[2][k]).exp() * (2.0 * ynode[7][k] + 2.0 * st.r[i] / n * div);
                avg += basis.w[j] * c;
                if c > top {
                    top = c;
                    aux.comp_y[i] = y;
                }
            }
            aux.comp[i] = avg;
            aux.comp_max[i] = top;
        }

        // dissipation
        if ko > 0.0 && m > 8 {
            let damping = dissipation_weights(&st.r, ko);
            add_applied(&damping, &st.psi, nl, &mut out.psi);
            add_applied(&damping, &st.f, nf, &mut out.f);
        }
        // the angular filter near the center: only l <= max(2, 2 i - 2) at node i
        filter(&basis.s, &mut out.psi, near);
        filter(&basis.f, &mut out.f, near);
        // the center
        for k in 0..nl {
            out.psi[k] = if k == 0 {
                aux.xpsi[0] + aux.bb[0] * aux.psir[0]
            } else {
                0.0
            };
        }
        for k in 0..nf {
            out.f[k] = 0.0;
        }
    }
}

fn synth_sized(modes: &[f64], set: &Set, d: usize, ny: usize, rows: usize, out: &mut Vec<f64>) {
    if set.len == 0 {
        out.clear();
        out.resize(rows * ny, 0.0);
    } else {
        synth(modes, set, d, ny, out);
    }
}

pub fn filter(set: &Set, v: &mut [f64], (n, keep): (f64, f64)) {
    let nm = set.len;
    if nm == 0 {
        return;
    }
    for (i, row) in v.chunks_exact_mut(nm).enumerate().skip(1) {
        for (k, x) in row.iter_mut().enumerate() {
            let l = (set.l0 + 2 * k) as f64;
            if l > 2.0 && l * (l + n - 1.0) > keep * i as f64 {
                *x = 0.0;
            }
        }
    }
}

/// One classical Runge-Kutta step; `first` holds the rates at the start and `aux` the cone there.
pub struct Stepper {
    k: [Rates; 4],
    tmp: State,
    scratch: Aux,
}

impl Stepper {
    pub fn new() -> Self {
        Stepper {
            k: std::array::from_fn(|_| Rates::new()),
            tmp: State::default(),
            scratch: Aux::default(),
        }
    }

    pub fn step(
        &mut self,
        cone: &mut Cone,
        st: &mut State,
        dt: f64,
        forcing: Option<&dyn Forcing>,
        aux: &mut Aux,
    ) {
        cone.eval(st, forcing, aux, &mut self.k[0]);
        for s in 1..4 {
            let c = if s == 3 { dt } else { 0.5 * dt };
            self.tmp.u = st.u + c;
            advance(st, &self.k[s - 1], c, &mut self.tmp);
            let (_, rest) = self.k.split_at_mut(s);
            cone.eval(&self.tmp, forcing, &mut self.scratch, &mut rest[0]);
        }
        let w = [dt / 6.0, dt / 3.0, dt / 3.0, dt / 6.0];
        for (s, k) in self.k.iter().enumerate() {
            add(&mut st.r, &k.r, w[s]);
            add(&mut st.psi, &k.psi, w[s]);
            add(&mut st.f, &k.f, w[s]);
        }
        st.u += dt;
        cone.filter_state(st);
    }
}

impl Default for Stepper {
    fn default() -> Self {
        Self::new()
    }
}

fn add(x: &mut [f64], k: &[f64], w: f64) {
    for (a, b) in x.iter_mut().zip(k) {
        *a += w * b;
    }
}

fn advance(st: &State, k: &Rates, c: f64, out: &mut State) {
    let go = |x: &[f64], d: &[f64], o: &mut Vec<f64>| {
        o.clear();
        o.extend(x.iter().zip(d).map(|(a, b)| a + c * b));
    };
    go(&st.r, &k.r, &mut out.r);
    go(&st.psi, &k.psi, &mut out.psi);
    go(&st.f, &k.f, &mut out.f);
}
