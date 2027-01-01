//! dH/ds of the flow and its linearization.
use crate::grid::{dot, f, field_eps, mutate, Grid};
use multidouble::dd::{DdAcc, DD};
use multidouble::native::{DDotAcc, DV};

/// one evaluation at u: dH/ds and what the linearization needs
pub struct Stage {
    pub out: Vec<DD>,
    pub p: Vec<DD>,
    g: Vec<DD>,
    gb: Vec<DD>,
    /// ((n-1) G - n/2 gb)/n, the speed (gb - X g1)/2 times 1 (core) or 1/X, the derivative there, and its side
    b: Vec<DD>,
    adv: Vec<DD>,
    d: Vec<DD>,
    inner: Vec<bool>,
    pub g1: DD,
    pub gs1: DD,
    ig: DD,
    w: Vec<DD>,
    gs: Vec<DD>,
    gbs: Vec<DD>,
    c0: Vec<DD>,
    c1: Vec<DD>,
    c2: Vec<DD>,
    a: Vec<DD>,
    hx0: Vec<DD>,
}
impl Stage {
    /// dphi/dX, G and gb at the points, and the series of G and gb on the cone
    pub fn metric(&self) -> [&[DD]; 5] {
        [&self.p, &self.g, &self.gb, &self.gs, &self.gbs]
    }
}
fn mv(a: &[DD], n: usize, z: &[DD], o: &mut [DD]) {
    for i in 0..o.len() {
        o[i] = dot(&a[i * n..(i + 1) * n], z);
    }
}
/// first k+1 coefficients of a product of series
pub fn conv(a: &[DD], b: &[DD]) -> Vec<DD> {
    (0..a.len())
        .map(|k| {
            let mut s = DdAcc::zero();
            for j in 0..=k {
                s = s.add_prod(a[k - j], b[j]);
            }
            s.finish()
        })
        .collect()
}
pub fn stage(g: &Grid, u: &[DD]) -> Stage {
    let (m, k, dim) = (g.m, g.sp.k, g.dim);
    let (n1, n2) = (dim - DD::ONE, dim / f(2.0));
    let b = &u[m - 1..];
    let mut h = u[..m].to_vec();
    h[m - 1] = dot(b, &g.v);
    let n0 = g.core.n;
    let (mut p, mut lg, mut gb, mut phi) = (vec![DD::ZERO; m], vec![DD::ZERO; m], vec![DD::ZERO; m], vec![DD::ZERO; 64]);
    mv(&g.core.lp, n0, &h[..n0], &mut p[..n0]);
    let mut carry = dot(&g.core.pend, &h[..n0]);
    let mut t: Vec<DD> = (0..n0).map(|i| g.x[i] * p[i] * p[i] * f(2.0)).collect();
    mv(&g.core.int, n0, &t, &mut lg[..n0]);
    for d in &g.doms {
        let (n, lo) = (d.log.n, d.lo);
        t.clear();
        t.push(carry);
        t.extend_from_slice(&h[lo + 1..lo + n]);
        phi.resize(n, DD::ZERO);
        mv(&d.log.p, n, &t, &mut phi[..n]);
        carry = phi[n - 1];
        for i in 1..n {
            p[lo + i] = n2 * (h[lo + i] - phi[i]) * g.xi[lo + i];
        }
        for i in 0..n {
            let w = g.x[lo + i] * p[lo + i];
            t[i] = w * w * f(2.0);
        }
        let l0 = lg[lo];
        mv(&d.log.int, n, &t[..n], &mut lg[lo..lo + n]);
        for i in 0..n {
            lg[lo + i] = lg[lo + i] + l0;
        }
    }
    let phi_end = carry;
    let gg: Vec<DD> = lg.iter().map(|v| v.exp()).collect();
    mv(&g.core.p2, n0, &gg[..n0], &mut gb[..n0]);
    for d in &g.doms {
        let (n, lo) = (d.log.n, d.lo);
        t.clear();
        t.push(gb[lo]);
        t.extend_from_slice(&gg[lo + 1..lo + n]);
        phi.resize(n, DD::ZERO);
        mv(&d.log.p2, n, &t, &mut phi[..n]);
        gb[lo + 1..lo + n].copy_from_slice(&phi[1..n]);
    }
    // the series on the cone
    let fs = g.ephi.solve(b, phi_end, &g.v);
    let w: Vec<DD> = (0..=k).map(|i| n2 * (b[i] - fs[i])).collect();
    let w2 = conv(&w, &w);
    let mut l = vec![DD::ZERO; k + 1];
    for i in 1..=k {
        l[i] = w2[i - 1] * f(2.0) * f(g.sp.xs) / f(i as f64);
    }
    l[0] = lg[m - 1] - dot(&l, &g.v);
    let mut gs = vec![DD::ZERO; k + 1];
    gs[0] = l[0].exp();
    for i in 1..=k {
        let mut s = DdAcc::zero();
        for j in 1..=i {
            s = s.add_prod(l[j] * f(j as f64), gs[i - j]);
        }
        gs[i] = s.finish() / f(i as f64);
    }
    let gbs = g.eg.solve(&gs, gb[m - 1], &g.v);
    let g1 = gbs[0];
    let ig = f(2.0) / g1;
    let half = f(0.5);
    let mut a: Vec<DD> = conv(&g.em, &gbs).iter().map(|v| *v * half).collect();
    a[0] = DD::ZERO;
    let wrong = if mutate("field") { f(1.0 + field_eps()) } else { DD::ONE };
    let bs: Vec<DD> = (0..=k).map(|i| (n1 * gs[i] - n2 * gbs[i]) * wrong / dim).collect();
    let ew = conv(&g.em, &w);
    let hx0: Vec<DD> = (0..=k).map(|i| if i < k { b[i + 1] * f((i + 1) as f64) / f(g.sp.xs) } else { DD::ZERO }).collect();
    let (x, y) = (conv(&bs, &ew), conv(&a, &hx0));
    let mut out = vec![DD::ZERO; g.mm];
    for i in 0..=k {
        out[m - 1 + i] = (x[i] + y[i]) * ig;
    }
    let c0 = conv(&bs, &g.em);
    let c1: Vec<DD> = ew.iter().map(|v| *v * n1 / dim).collect();
    let hem = conv(&hx0, &g.em);
    let c2: Vec<DD> = (0..=k).map(|i| hem[i] * half - ew[i] * half).collect();
    // the points
    let bb: Vec<DD> = (0..m).map(|i| (n1 * gg[i] - n2 * gb[i]) * wrong / dim).collect();
    let speed: Vec<DD> = (0..m).map(|i| (gb[i] - g.x[i] * g1) * half).collect();
    let (mut adv, mut der, mut inner) = (speed.clone(), vec![DD::ZERO; m], vec![false; m]);
    mv(&g.core.d, n0, &h[..n0], &mut der[..n0]);
    for d in &g.doms {
        let (n, lo) = (d.log.n, d.lo);
        let side = speed[lo].hi < 0.0;
        inner[lo] = side;
        let i0 = side as usize;
        mv(&d.log.d[i0 * n..], n, &h[lo..lo + n], &mut der[lo + i0..lo + n]);
        for i in i0..n {
            adv[lo + i] = speed[lo + i] * g.xi[lo + i];
        }
    }
    for i in 0..m - 1 {
        out[i] = (p[i] * bb[i] + adv[i] * der[i]) * ig;
    }
    Stage { out, p, g: gg, gb, b: bb, adv, d: der, inner, g1, gs1: gs[0], ig, w, gs, gbs, c0, c1, c2, a, hx0 }
}

/// The equation that the flow does not use, the change of the mass along ingoing light rays: with f = gb/G = |grad r|^2 and
/// D the derivative along such a ray, D ln f = D ln r ((n-1)(1/f - 1) - 2 (D phi/D ln r)^2). Its residual (ln X, value) at
/// the points of each domain, seams twice, and at 9 points of the series.
pub fn constraint(g: &Grid, u: &[DD]) -> Vec<(f64, f64)> {
    let (m, k, dim) = (g.m, g.sp.k, g.dim);
    let st = stage(g, u);
    let e = f(1e-10);
    let at = |c: DD| stage(g, &u.iter().zip(&st.out).map(|(a, b)| *a + *b * c).collect::<Vec<_>>());
    let (hi, lo) = (at(e), at(-e));
    let ds = |a: DD, b: DD| (a - b) / (e * f(2.0));
    let two = f(2.0) / dim;
    // x = ln X, the field's and ln f's derivatives by ln X and s, G/gb, and gb/(X g1)
    let c = |fx: DD, fs: DD, px: DD, ps: DD, q: DD, v: DD| {
        let (df, dp) = (fs + (DD::ONE - v) * fx, ps + (DD::ONE - v) * px);
        (df + v * (dim - DD::ONE) * (q - DD::ONE) - f(2.0) * dp * dp / v).hi
    };
    let mut h = u[..m].to_vec();
    h[m - 1] = dot(&u[m - 1..], &g.v);
    let mut hs = st.out[..m].to_vec();
    hs[m - 1] = dot(&st.out[m - 1..], &g.v);
    let phi: Vec<DD> = (0..m).map(|i| h[i] - two * g.x[i] * st.p[i]).collect();
    let phs: Vec<DD> = (0..m).map(|i| hs[i] - two * g.x[i] * ds(hi.p[i], lo.p[i])).collect();
    let lf: Vec<DD> = (0..m).map(|i| (st.gb[i] / st.g[i]).ln()).collect();
    let lfs: Vec<DD> = (0..m).map(|i| ds((hi.gb[i] / hi.g[i]).ln(), (lo.gb[i] / lo.g[i]).ln())).collect();
    let mut o = Vec::new();
    let mut dom = |lo: usize, n: usize, d: &[DD], core: bool| {
        let (mut fx, mut px) = (vec![DD::ZERO; n], vec![DD::ZERO; n]);
        mv(d, n, &lf[lo..lo + n], &mut fx);
        mv(d, n, &phi[lo..lo + n], &mut px);
        for i in core as usize..n {
            let q = lo + i;
            let x = if core { g.x[q] } else { DD::ONE };
            o.push((g.x[q].ln().hi, c(fx[i] * x, lfs[q], px[i] * x, phs[q], st.g[q] / st.gb[q], st.gb[q] * g.xi[q] / st.g1)));
        }
    };
    dom(0, g.core.n, &g.core.d, true);
    for d in &g.doms {
        dom(d.lo, d.log.n, &d.log.d, false);
    }
    let ev = |c: &dyn Fn(usize) -> DD, z: DD| (0..=k).rev().fold(DD::ZERO, |s, i| s * z + c(i));
    for i in 0..9 {
        let x = -f(g.sp.x1) * f(i as f64 / 8.0);
        let z = x / f(g.sp.xs);
        let b = &u[m - 1..];
        let pc = |i: usize| b[i] - two * st.w[i];
        let (px, ps) = (ev(&|i| st.w[i], z), ev(&|i| st.out[m - 1 + i] - two * ds(hi.w[i], lo.w[i]), z));
        let slope = |c: &dyn Fn(usize) -> DD| ev(&|i| if i < k { c(i + 1) * f((i + 1) as f64) / f(g.sp.xs) } else { DD::ZERO }, z);
        let (gv, bv) = (ev(&|i| st.gs[i], z), ev(&|i| st.gbs[i], z));
        let fx = slope(&|i| st.gbs[i]) / bv - slope(&|i| st.gs[i]) / gv;
        let fs = ev(&|i| ds(hi.gbs[i], lo.gbs[i]), z) / bv - ev(&|i| ds(hi.gs[i], lo.gs[i]), z) / gv;
        let px = px + (slope(&pc) - px);
        o.push((x.hi, c(fx, fs, px, ps, gv / bv, bv / st.g1 * (-x).exp())));
    }
    o
}

fn mb(a: &[DD], n: usize, z: &[DV], w: usize, o: &mut [DV]) {
    let r = o.len() / w;
    for l in 0..w {
        for i in 0..r {
            let mut s = DDotAcc::zero();
            for q in 0..n {
                s = s.add_prod(DV::splat(a[i * n + q]), z[q * w + l]);
            }
            o[i * w + l] = s.finish();
        }
    }
}
fn cb(c: &[DD], z: &[DV], w: usize, o: &mut [DDotAcc]) {
    let k = c.len();
    for l in 0..w {
        for i in 0..k {
            let mut s = o[i * w + l];
            for q in 0..=i {
                s = s.add_prod(DV::splat(c[i - q]), z[q * w + l]);
            }
            o[i * w + l] = s;
        }
    }
}
fn serb(s: &crate::grid::Ser, h: &[DV], end: &[DV], v: &[DD], w: usize) -> Vec<DV> {
    let k = s.r.len();
    let mut y = vec![DV::zero(); (k + 1) * w];
    for l in 0..w {
        let mut a = DDotAcc::zero();
        for j in 0..k {
            let t = (h[j * w + l] - y[j * w + l]) * DV::splat(s.r[j]);
            y[(j + 1) * w + l] = t;
            a = a.add_prod(DV::splat(v[j + 1]), t);
        }
        let y0 = (end[l] - a.finish()) * DV::splat(s.iz);
        for j in 0..=k {
            y[j * w + l] = y[j * w + l] + y0 * DV::splat(s.e[j]);
        }
    }
    y
}
/// the linearization at a stage applied to w lanes of tangents (rows x lanes)
pub fn tangent(g: &Grid, st: &Stage, z: &[DV], w: usize, out: &mut [DV]) {
    let (m, k, dim) = (g.m, g.sp.k, g.dim);
    let (n1, n2) = (dim - DD::ONE, dim / f(2.0));
    let zero = DV::zero();
    let sp = DV::splat;
    let mut h = z[..m * w].to_vec();
    let bz = &z[(m - 1) * w..];
    mb(&g.v, k + 1, bz, w, &mut h[(m - 1) * w..]);
    let n0 = g.core.n;
    let (mut p, mut lg, mut gb) = (vec![zero; m * w], vec![zero; m * w], vec![zero; m * w]);
    let mut t = vec![zero; 64 * w];
    let mut r = vec![zero; 64 * w];
    let mut carry = vec![zero; w];
    mb(&g.core.lp, n0, &h, w, &mut p[..n0 * w]);
    mb(&g.core.pend, n0, &h, w, &mut carry);
    for i in 0..n0 {
        let c = sp(f(4.0) * g.x[i] * st.p[i]);
        for l in 0..w {
            t[i * w + l] = c * p[i * w + l];
        }
    }
    mb(&g.core.int, n0, &t, w, &mut lg[..n0 * w]);
    for d in &g.doms {
        let (n, lo) = (d.log.n, d.lo);
        t[..w].copy_from_slice(&carry);
        t[w..n * w].copy_from_slice(&h[(lo + 1) * w..(lo + n) * w]);
        mb(&d.log.p, n, &t, w, &mut r[..n * w]);
        carry.copy_from_slice(&r[(n - 1) * w..n * w]);
        for i in 1..n {
            let c = sp(n2 * g.xi[lo + i]);
            for l in 0..w {
                p[(lo + i) * w + l] = (h[(lo + i) * w + l] - r[i * w + l]) * c;
            }
        }
        for i in 0..n {
            let c = sp(f(4.0) * g.x[lo + i] * g.x[lo + i] * st.p[lo + i]);
            for l in 0..w {
                t[i * w + l] = c * p[(lo + i) * w + l];
            }
        }
        mb(&d.log.int, n, &t, w, &mut r[..n * w]);
        for i in 1..n {
            for l in 0..w {
                lg[(lo + i) * w + l] = r[i * w + l] + lg[lo * w + l];
            }
        }
    }
    let lend = lg[(m - 1) * w..].to_vec();
    let mut dg = lg;
    for i in 0..m {
        let c = sp(st.g[i]);
        for l in 0..w {
            dg[i * w + l] = dg[i * w + l] * c;
        }
    }
    mb(&g.core.p2, n0, &dg, w, &mut gb[..n0 * w]);
    for d in &g.doms {
        let (n, lo) = (d.log.n, d.lo);
        t[..w].copy_from_slice(&gb[lo * w..(lo + 1) * w]);
        t[w..n * w].copy_from_slice(&dg[(lo + 1) * w..(lo + n) * w]);
        mb(&d.log.p2, n, &t, w, &mut r[..n * w]);
        gb[(lo + 1) * w..(lo + n) * w].copy_from_slice(&r[w..n * w]);
    }
    // the series
    let mut dw = serb(&g.ephi, bz, &carry, &g.v, w);
    for (a, b) in dw.iter_mut().zip(bz) {
        *a = (*b - *a) * sp(n2);
    }
    let nk = (k + 1) * w;
    let mut acc = vec![DDotAcc::zero(); nk];
    cb(&st.w, &dw, w, &mut acc);
    let mut dl = vec![zero; nk];
    for l in 0..w {
        let mut s = DDotAcc::zero();
        for i in 1..=k {
            let v = acc[(i - 1) * w + l].finish() * sp(f(4.0) * f(g.sp.xs) / f(i as f64));
            dl[i * w + l] = v;
            s = s.add_prod(sp(g.v[i]), v);
        }
        dl[l] = lend[l] - s.finish();
    }
    acc.fill(DDotAcc::zero());
    cb(&st.gs, &dl, w, &mut acc);
    let dgs: Vec<DV> = acc.iter().map(|a| a.finish()).collect();
    let dgbs = serb(&g.eg, &dgs, &gb[(m - 1) * w..], &g.v, w);
    let dg1 = dgbs[..w].to_vec();
    acc.fill(DDotAcc::zero());
    cb(&st.c0, &dw, w, &mut acc);
    cb(&st.c1, &dgs, w, &mut acc);
    cb(&st.c2, &dgbs, w, &mut acc);
    let mut dhx = vec![zero; nk];
    for i in 0..k {
        let c = sp(f((i + 1) as f64) / f(g.sp.xs));
        for l in 0..w {
            dhx[i * w + l] = bz[(i + 1) * w + l] * c;
        }
    }
    cb(&st.a, &dhx, w, &mut acc);
    let ig = sp(st.ig);
    let ig1 = st.ig / f(2.0);
    for i in 0..=k {
        let (c, o0) = (sp(st.hx0[i] * f(0.5)), sp(st.out[m - 1 + i] * ig1));
        for l in 0..w {
            let v = acc[i * w + l].finish() - c * dg1[l];
            out[(m - 1 + i) * w + l] = v * ig - o0 * dg1[l];
        }
    }
    // the points: derivative first, then the rest
    mb(&g.core.d, n0, &h, w, &mut t[..n0 * w]);
    let mut der = vec![zero; m * w];
    der[..n0 * w].copy_from_slice(&t[..n0 * w]);
    for d in &g.doms {
        let (n, lo) = (d.log.n, d.lo);
        let i0 = st.inner[lo] as usize;
        let e = (lo + n) * w;
        mb(&d.log.d[i0 * n..], n, &h[lo * w..e], w, &mut der[(lo + i0) * w..e]);
    }
    for i in 0..m - 1 {
        let on_log = i >= n0 - 1 && !(st.inner[i] && i == n0 - 1);
        let sc = if on_log { g.xi[i] } else { DD::ONE };
        let (ba, pa) = (sp(st.b[i]), sp(st.p[i] / dim));
        let (c1, c2) = (sp(st.p[i] * n1 / dim), sp(st.d[i] * sc * f(0.5)));
        let c1 = if mutate("tangent") { c1 * DV::splat_f(1.0 + 1e-6) } else { c1 };
        let (cx, adv, o0) = (sp(st.d[i] * sc * f(0.5) * g.x[i]), sp(st.adv[i]), sp(st.out[i] * ig1));
        let pn = pa * sp(n2);
        for l in 0..w {
            let q = i * w + l;
            let s = DDotAcc::zero().add_prod(p[q], ba).add_prod(dg[q], c1).add_prod(gb[q], c2 - pn).add_prod(der[q], adv).add_prod(-dg1[l], cx);
            out[q] = s.finish() * ig - o0 * dg1[l];
        }
    }
}
