//! dH/ds of the flow and its linearization in float64: the equations of ../../flow_period/src/flow.rs on the grids of
//! ../../flow_period/src/grid.rs, whose matrices are formed in double-double and rounded once.
use crate::grid;
use multidouble::dd::DD;
use multidouble::native::V8;

pub struct Core {
    pub n: usize,
    d: Vec<f64>,
    int: Vec<f64>,
    lp: Vec<f64>,
    pend: Vec<f64>,
    p2: Vec<f64>,
}
pub struct Dom {
    pub lo: usize,
    pub n: usize,
    d: Vec<f64>,
    int: Vec<f64>,
    p: Vec<f64>,
    p2: Vec<f64>,
}
struct Ser {
    r: Vec<f64>,
    e: Vec<f64>,
    iz: f64,
}
pub struct Grid {
    pub sp: grid::Spec,
    pub dim: f64,
    pub j: usize,
    pub m: usize,
    pub mm: usize,
    pub x: Vec<f64>,
    xi: Vec<f64>,
    core: Core,
    doms: Vec<Dom>,
    v: Vec<f64>,
    em: Vec<f64>,
    ephi: Ser,
    eg: Ser,
    pub dd: std::sync::Arc<grid::Grid>,
}
fn low(a: &[DD]) -> Vec<f64> {
    a.iter().map(|v| v.hi).collect()
}
impl Grid {
    pub fn new(g: std::sync::Arc<grid::Grid>) -> Grid {
        let ser = |s: &grid::Ser| Ser { r: low(&s.r), e: low(&s.e), iz: s.iz.hi };
        let c = &g.core;
        Grid {
            sp: g.sp,
            dim: g.dim.hi,
            j: g.j,
            m: g.m,
            mm: g.mm,
            x: low(&g.x),
            xi: low(&g.xi),
            core: Core { n: c.n, d: low(&c.d), int: low(&c.int), lp: low(&c.lp), pend: low(&c.pend), p2: low(&c.p2) },
            doms: g
                .doms
                .iter()
                .map(|d| Dom { lo: d.lo, n: d.log.n, d: low(&d.log.d), int: low(&d.log.int), p: low(&d.log.p), p2: low(&d.log.p2) })
                .collect(),
            v: low(&g.v),
            em: low(&g.em),
            ephi: ser(&g.ephi),
            eg: ser(&g.eg),
            dd: g,
        }
    }
}

/// one evaluation at u: dH/ds and what the linearization needs
pub struct Stage {
    pub out: Vec<f64>,
    pub p: Vec<f64>,
    g: Vec<f64>,
    b: Vec<f64>,
    adv: Vec<f64>,
    d: Vec<f64>,
    inner: Vec<bool>,
    ig: f64,
    w: Vec<f64>,
    gs: Vec<f64>,
    c0: Vec<f64>,
    c1: Vec<f64>,
    c2: Vec<f64>,
    a: Vec<f64>,
    hx0: Vec<f64>,
}
#[inline]
fn dot(a: &[f64], b: &[f64]) -> f64 {
    let mut s = [0.0f64; 4];
    let n = a.len().min(b.len());
    for i in 0..n / 4 {
        for l in 0..4 {
            s[l] = a[4 * i + l].mul_add(b[4 * i + l], s[l]);
        }
    }
    let mut t = (s[0] + s[1]) + (s[2] + s[3]);
    for i in n / 4 * 4..n {
        t = a[i].mul_add(b[i], t);
    }
    t
}
fn mv(a: &[f64], n: usize, z: &[f64], o: &mut [f64]) {
    for i in 0..o.len() {
        o[i] = dot(&a[i * n..(i + 1) * n], z);
    }
}
/// first k+1 coefficients of a product of series
fn conv(a: &[f64], b: &[f64]) -> Vec<f64> {
    (0..a.len()).map(|k| (0..=k).fold(0.0, |s, j| a[k - j].mul_add(b[j], s))).collect()
}
fn sersolve(s: &Ser, h: &[f64], end: f64, v: &[f64]) -> Vec<f64> {
    let k = s.r.len();
    let mut y = vec![0.0; k + 1];
    for j in 0..k {
        y[j + 1] = (h[j] - y[j]) * s.r[j];
    }
    let y0 = (end - dot(v, &y)) * s.iz;
    for j in 0..=k {
        y[j] += y0 * s.e[j];
    }
    y
}
pub fn stage(g: &Grid, u: &[f64]) -> Stage {
    let (m, k, dim) = (g.m, g.sp.k, g.dim);
    let (n1, n2) = (dim - 1.0, dim / 2.0);
    let b = &u[m - 1..];
    let mut h = u[..m].to_vec();
    h[m - 1] = dot(b, &g.v);
    let n0 = g.core.n;
    let (mut p, mut lg, mut gb) = (vec![0.0; m], vec![0.0; m], vec![0.0; m]);
    let (mut phi, mut t) = ([0.0; 64], [0.0; 64]);
    mv(&g.core.lp, n0, &h[..n0], &mut p[..n0]);
    let mut carry = dot(&g.core.pend, &h[..n0]);
    for i in 0..n0 {
        t[i] = g.x[i] * p[i] * p[i] * 2.0;
    }
    mv(&g.core.int, n0, &t[..n0], &mut lg[..n0]);
    for d in &g.doms {
        let (n, lo) = (d.n, d.lo);
        t[0] = carry;
        t[1..n].copy_from_slice(&h[lo + 1..lo + n]);
        mv(&d.p, n, &t[..n], &mut phi[..n]);
        carry = phi[n - 1];
        for i in 1..n {
            p[lo + i] = n2 * (h[lo + i] - phi[i]) * g.xi[lo + i];
        }
        for i in 0..n {
            let w = g.x[lo + i] * p[lo + i];
            t[i] = w * w * 2.0;
        }
        let l0 = lg[lo];
        mv(&d.int, n, &t[..n], &mut lg[lo..lo + n]);
        for i in 0..n {
            lg[lo + i] += l0;
        }
    }
    let phi_end = carry;
    let gg: Vec<f64> = lg.iter().map(|v| v.exp()).collect();
    mv(&g.core.p2, n0, &gg[..n0], &mut gb[..n0]);
    for d in &g.doms {
        let (n, lo) = (d.n, d.lo);
        t[0] = gb[lo];
        t[1..n].copy_from_slice(&gg[lo + 1..lo + n]);
        mv(&d.p2, n, &t[..n], &mut phi[..n]);
        gb[lo + 1..lo + n].copy_from_slice(&phi[1..n]);
    }
    // the series on the cone
    let fs = sersolve(&g.ephi, b, phi_end, &g.v);
    let w: Vec<f64> = (0..=k).map(|i| n2 * (b[i] - fs[i])).collect();
    let w2 = conv(&w, &w);
    let mut l = vec![0.0; k + 1];
    for i in 1..=k {
        l[i] = w2[i - 1] * 2.0 * g.sp.xs / i as f64;
    }
    l[0] = lg[m - 1] - dot(&l, &g.v);
    let mut gs = vec![0.0; k + 1];
    gs[0] = l[0].exp();
    for i in 1..=k {
        let s = (1..=i).fold(0.0, |s, j| (l[j] * j as f64).mul_add(gs[i - j], s));
        gs[i] = s / i as f64;
    }
    let gbs = sersolve(&g.eg, &gs, gb[m - 1], &g.v);
    let g1 = gbs[0];
    let ig = 2.0 / g1;
    let mut a: Vec<f64> = conv(&g.em, &gbs).iter().map(|v| v * 0.5).collect();
    a[0] = 0.0;
    let bs: Vec<f64> = (0..=k).map(|i| (n1 * gs[i] - n2 * gbs[i]) / dim).collect();
    let ew = conv(&g.em, &w);
    let hx0: Vec<f64> = (0..=k).map(|i| if i < k { b[i + 1] * (i + 1) as f64 / g.sp.xs } else { 0.0 }).collect();
    let (x, y) = (conv(&bs, &ew), conv(&a, &hx0));
    let mut out = vec![0.0; g.mm];
    for i in 0..=k {
        out[m - 1 + i] = (x[i] + y[i]) * ig;
    }
    let c0 = conv(&bs, &g.em);
    let c1: Vec<f64> = ew.iter().map(|v| v * n1 / dim).collect();
    let hem = conv(&hx0, &g.em);
    let c2: Vec<f64> = (0..=k).map(|i| hem[i] * 0.5 - ew[i] * 0.5).collect();
    // the points
    let bb: Vec<f64> = (0..m).map(|i| (n1 * gg[i] - n2 * gb[i]) / dim).collect();
    let speed: Vec<f64> = (0..m).map(|i| (gb[i] - g.x[i] * g1) * 0.5).collect();
    let (mut adv, mut der, mut inner) = (speed.clone(), vec![0.0; m], vec![false; m]);
    mv(&g.core.d, n0, &h[..n0], &mut der[..n0]);
    for d in &g.doms {
        let (n, lo) = (d.n, d.lo);
        let side = speed[lo] < 0.0;
        inner[lo] = side;
        let i0 = side as usize;
        mv(&d.d[i0 * n..], n, &h[lo..lo + n], &mut der[lo + i0..lo + n]);
        for i in i0..n {
            adv[lo + i] = speed[lo + i] * g.xi[lo + i];
        }
    }
    for i in 0..m - 1 {
        out[i] = (p[i] * bb[i] + adv[i] * der[i]) * ig;
    }
    Stage { out, p, g: gg, b: bb, adv, d: der, inner, ig, w, gs, c0, c1, c2, a, hx0 }
}

/// W lanes of 8 tangents at one row
pub type Row<const W: usize> = [V8; W];
#[inline(always)]
fn zero<const W: usize>() -> Row<W> {
    [V8::zero(); W]
}
/// s + c z
#[inline(always)]
fn axpy<const W: usize>(c: f64, z: &Row<W>, s: &mut Row<W>) {
    let c = V8::splat(c);
    for l in 0..W {
        s[l] = c.fma(z[l], s[l]);
    }
}
fn mb<const W: usize>(a: &[f64], n: usize, z: &[Row<W>], o: &mut [Row<W>]) {
    for (i, o) in o.iter_mut().enumerate() {
        let mut s = zero::<W>();
        for (c, z) in a[i * n..(i + 1) * n].iter().zip(z) {
            axpy(*c, z, &mut s);
        }
        *o = s;
    }
}
/// adds the first c.len() coefficients of the product of c and z
fn cb<const W: usize>(c: &[f64], z: &[Row<W>], o: &mut [Row<W>]) {
    for (i, o) in o.iter_mut().enumerate().take(c.len()) {
        let mut s = *o;
        for q in 0..=i {
            axpy(c[i - q], &z[q], &mut s);
        }
        *o = s;
    }
}
fn serb<const W: usize>(s: &Ser, h: &[Row<W>], end: &Row<W>, v: &[f64]) -> Vec<Row<W>> {
    let k = s.r.len();
    let mut y = vec![zero::<W>(); k + 1];
    let mut a = zero::<W>();
    for j in 0..k {
        let r = V8::splat(s.r[j]);
        let mut t = zero::<W>();
        for l in 0..W {
            t[l] = h[j][l].sub(y[j][l]).mul(r);
        }
        y[j + 1] = t;
        axpy(v[j + 1], &t, &mut a);
    }
    let mut y0 = zero::<W>();
    for l in 0..W {
        y0[l] = end[l].sub(a[l]).mul(V8::splat(s.iz));
    }
    for j in 0..=k {
        axpy(s.e[j], &y0, &mut y[j]);
    }
    y
}
fn scale<const W: usize>(z: &Row<W>, c: f64) -> Row<W> {
    let c = V8::splat(c);
    std::array::from_fn(|l| z[l].mul(c))
}
/// the linearization at a stage applied to the tangents z (one Row per unknown)
pub fn tangent<const W: usize>(g: &Grid, st: &Stage, z: &[Row<W>], out: &mut [Row<W>]) {
    let (m, k, dim) = (g.m, g.sp.k, g.dim);
    let (n1, n2) = (dim - 1.0, dim / 2.0);
    let mut h = z[..m].to_vec();
    let bz = &z[m - 1..];
    mb(&g.v, k + 1, bz, &mut h[m - 1..]);
    let n0 = g.core.n;
    let (mut p, mut lg, mut gb) = (vec![zero::<W>(); m], vec![zero::<W>(); m], vec![zero::<W>(); m]);
    let mut t = [zero::<W>(); 64];
    let mut r = [zero::<W>(); 64];
    let mut carry = [zero::<W>()];
    mb(&g.core.lp, n0, &h, &mut p[..n0]);
    mb(&g.core.pend, n0, &h, &mut carry);
    for i in 0..n0 {
        t[i] = scale(&p[i], 4.0 * g.x[i] * st.p[i]);
    }
    mb(&g.core.int, n0, &t[..n0], &mut lg[..n0]);
    for d in &g.doms {
        let (n, lo) = (d.n, d.lo);
        t[0] = carry[0];
        t[1..n].copy_from_slice(&h[lo + 1..lo + n]);
        mb(&d.p, n, &t[..n], &mut r[..n]);
        carry[0] = r[n - 1];
        for i in 1..n {
            let mut v = zero::<W>();
            for l in 0..W {
                v[l] = h[lo + i][l].sub(r[i][l]);
            }
            p[lo + i] = scale(&v, n2 * g.xi[lo + i]);
        }
        for i in 0..n {
            t[i] = scale(&p[lo + i], 4.0 * g.x[lo + i] * g.x[lo + i] * st.p[lo + i]);
        }
        mb(&d.int, n, &t[..n], &mut r[..n]);
        for i in 1..n {
            for l in 0..W {
                lg[lo + i][l] = r[i][l].add(lg[lo][l]);
            }
        }
    }
    let lend = lg[m - 1];
    let mut dg = lg;
    for i in 0..m {
        dg[i] = scale(&dg[i], st.g[i]);
    }
    mb(&g.core.p2, n0, &dg, &mut gb[..n0]);
    for d in &g.doms {
        let (n, lo) = (d.n, d.lo);
        t[0] = gb[lo];
        t[1..n].copy_from_slice(&dg[lo + 1..lo + n]);
        mb(&d.p2, n, &t[..n], &mut r[..n]);
        gb[lo + 1..lo + n].copy_from_slice(&r[1..n]);
    }
    // the series
    let mut dw = serb(&g.ephi, bz, &carry[0], &g.v);
    for (a, b) in dw.iter_mut().zip(bz) {
        let mut v = zero::<W>();
        for l in 0..W {
            v[l] = b[l].sub(a[l]);
        }
        *a = scale(&v, n2);
    }
    let mut acc = vec![zero::<W>(); k + 1];
    cb(&st.w, &dw, &mut acc);
    let mut dl = vec![zero::<W>(); k + 1];
    let mut s = zero::<W>();
    for i in 1..=k {
        dl[i] = scale(&acc[i - 1], 4.0 * g.sp.xs / i as f64);
        let v = dl[i];
        axpy(g.v[i], &v, &mut s);
    }
    for l in 0..W {
        dl[0][l] = lend[l].sub(s[l]);
    }
    acc.fill(zero());
    cb(&st.gs, &dl, &mut acc);
    let dgs = acc.clone();
    let dgbs = serb(&g.eg, &dgs, &gb[m - 1], &g.v);
    let dg1 = dgbs[0];
    acc.fill(zero());
    cb(&st.c0, &dw, &mut acc);
    cb(&st.c1, &dgs, &mut acc);
    cb(&st.c2, &dgbs, &mut acc);
    let mut dhx = vec![zero::<W>(); k + 1];
    for i in 0..k {
        dhx[i] = scale(&bz[i + 1], (i + 1) as f64 / g.sp.xs);
    }
    cb(&st.a, &dhx, &mut acc);
    let ig1 = st.ig / 2.0;
    for i in 0..=k {
        let mut v = acc[i];
        axpy(-st.hx0[i] * 0.5, &dg1, &mut v);
        let mut o = scale(&v, st.ig);
        axpy(-st.out[m - 1 + i] * ig1, &dg1, &mut o);
        out[m - 1 + i] = o;
    }
    // the points: derivative first, then the rest
    let mut der = vec![zero::<W>(); m];
    mb(&g.core.d, n0, &h, &mut t[..n0]);
    der[..n0].copy_from_slice(&t[..n0]);
    for d in &g.doms {
        let (n, lo) = (d.n, d.lo);
        let i0 = st.inner[lo] as usize;
        mb(&d.d[i0 * n..], n, &h[lo..lo + n], &mut der[lo + i0..lo + n]);
    }
    for i in 0..m - 1 {
        let on_log = i >= n0 - 1 && !(st.inner[i] && i == n0 - 1);
        let sc = if on_log { g.xi[i] } else { 1.0 };
        let (ba, pa) = (st.b[i], st.p[i] / dim);
        let (c1, c2) = (st.p[i] * n1 / dim, st.d[i] * sc * 0.5);
        let (cx, adv) = (st.d[i] * sc * 0.5 * g.x[i], st.adv[i]);
        let pn = pa * n2;
        let mut s = scale(&p[i], ba);
        axpy(c1, &dg[i], &mut s);
        axpy(c2 - pn, &gb[i], &mut s);
        axpy(adv, &der[i], &mut s);
        axpy(-cx, &dg1, &mut s);
        let mut o = scale(&s, st.ig);
        axpy(-st.out[i] * ig1, &dg1, &mut o);
        out[i] = o;
    }
}
