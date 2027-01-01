//! border_second_dd: the evolution of solver/newmath/family_referee.py in double-double, on the fixed schedule of
//! solver/matter/border_second.py (Xe, core, dt per segment).  Commands:
//!   border_second_dd run    --sched F --start F --N n --q hi,lo [--dump F] [--kick q0hi,q0lo,k,a]
//!   border_second_dd final  --sched F --start F --N n --out PREFIX [--kick ...]   the last bracket of PREFIX_hist.csv, dumped
//!   border_second_dd bisect --sched F --start F --N n --lo hi,lo --hi hi,lo --out PREFIX [--kick ...] [--max_iter n]
//! The grids, the fit-free cuts and the zero search follow border_second.py line by line.
use multidouble::dd::DD;
use std::io::Write;

type D = DD;

const HOLE: f64 = 0.95;
const DISP: f64 = 0.05;
const CHUNK: f64 = 0.02;

fn d(x: f64) -> D {
    DD::from_f64(x)
}

fn lt(a: D, b: D) -> bool {
    a.hi < b.hi || (a.hi == b.hi && a.lo < b.lo)
}

fn is_zero(a: D) -> bool {
    a.hi == 0.0 && a.lo == 0.0
}

fn absd(a: D) -> D {
    a.abs()
}

fn inverse(a: &[Vec<D>]) -> Vec<Vec<D>> {
    let n = a.len();
    let mut m: Vec<Vec<D>> = (0..n)
        .map(|i| {
            let mut r = a[i].clone();
            r.extend((0..n).map(|j| if i == j { DD::ONE } else { DD::ZERO }));
            r
        })
        .collect();
    for c in 0..n {
        let p = (c..n).max_by(|&i, &j| m[i][c].hi.abs().partial_cmp(&m[j][c].hi.abs()).unwrap()).unwrap();
        m.swap(c, p);
        let piv = m[c][c];
        for j in 0..2 * n {
            m[c][j] = m[c][j] / piv;
        }
        for i in 0..n {
            if i != c {
                let f = m[i][c];
                if !is_zero(f) {
                    for j in 0..2 * n {
                        let t = f * m[c][j];
                        m[i][j] = m[i][j] - t;
                    }
                }
            }
        }
    }
    m.into_iter().map(|r| r[n..].to_vec()).collect()
}

fn cheb(n: usize) -> (Vec<D>, Vec<Vec<D>>) {
    let pi = DD::TWO_PI.mul_pwr2(0.5);
    let x: Vec<D> = (0..n).map(|j| -(pi * d(j as f64) / d((n - 1) as f64)).cos()).collect();
    let c: Vec<f64> = (0..n)
        .map(|j| (if j == 0 || j == n - 1 { 2.0 } else { 1.0 }) * if j % 2 == 0 { 1.0 } else { -1.0 })
        .collect();
    let mut m = vec![vec![DD::ZERO; n]; n];
    for i in 0..n {
        let mut s = DD::ZERO;
        for j in 0..n {
            if i != j {
                m[i][j] = d(c[i] / c[j]) / (x[i] - x[j]);
                s = s + m[i][j];
            }
        }
        m[i][i] = -s;
    }
    (x, m)
}

struct Csr {
    rows: Vec<Vec<(usize, D)>>,
}

impl Csr {
    fn new(m: &[Vec<D>]) -> Csr {
        Csr { rows: m.iter().map(|r| r.iter().enumerate().filter(|(_, a)| !is_zero(**a)).map(|(j, a)| (j, *a)).collect()).collect() }
    }
    fn mul(&self, x: &[D]) -> Vec<D> {
        self.rows
            .iter()
            .map(|r| {
                let mut s = DD::ZERO;
                for &(j, a) in r {
                    s = s + a * x[j];
                }
                s
            })
            .collect()
    }
}

struct Grid {
    ed: Vec<D>,
    n: Vec<usize>,
    lo: Vec<usize>,
    x: Vec<D>,
    nodes: Vec<Vec<D>>,
    dm: Csr,
    cm: Csr,
    bm: Csr,
    dbm: Csr,
    d0: Vec<D>,
    inn: Vec<usize>,
    out: Vec<usize>,
}

impl Grid {
    fn new(a: f64, ratio: f64, nn: usize, last: f64, nc: usize) -> Grid {
        let e = d(-last).exp();
        let a_dd = d(a);
        let k = ((e.to_f64() / a).ln() / ratio.ln()).round().max(1.0) as u32;
        let mut ed = vec![DD::ZERO];
        for i in 0..=k {
            ed.push(a_dd * (e / a_dd).powr(i as i32, k));
        }
        ed.push(DD::ONE);
        let mut n = vec![nn; k as usize + 1];
        n.push(nc);
        let t: usize = n.iter().sum();
        let mut lo = vec![0usize];
        for i in 0..n.len() - 1 {
            lo.push(lo[i] + n[i]);
        }
        let mut dd = vec![vec![DD::ZERO; t]; t];
        let mut cd = vec![vec![DD::ZERO; t]; t];
        let mut x = vec![];
        let mut nodes = vec![];
        for (di, &nd) in n.iter().enumerate() {
            let at = lo[di];
            let (xc, dc) = cheb(nd);
            let w = ed[di + 1] - ed[di];
            let two_w = d(2.0) / w;
            let mut am = vec![vec![DD::ZERO; nd]; nd];
            for i in 0..nd {
                for j in 0..nd {
                    am[i][j] = dc[i][j] * two_w;
                    dd[at + i][at + j] = am[i][j];
                }
            }
            for j in 0..nd {
                am[0][j] = if j == 0 { DD::ONE } else { DD::ZERO };
            }
            let inv = inverse(&am);
            for i in 0..nd {
                for j in 0..nd {
                    cd[at + i][at + j] = inv[i][j];
                }
                cd[at + i][at] = DD::ZERO;
            }
            if di > 0 {
                let prev = cd[at - 1].clone();
                for i in 0..nd {
                    for j in 0..t {
                        cd[at + i][j] = cd[at + i][j] + prev[j];
                    }
                }
            }
            for i in 0..nd {
                x.push(ed[di] + w * (xc[i] + DD::ONE).mul_pwr2(0.5));
            }
            nodes.push(xc);
        }
        let mut bd = vec![vec![DD::ZERO; t]; t];
        for i in 0..t {
            let s = if x[i].hi > 0.0 { x[i] } else { DD::ONE };
            for j in 0..t {
                bd[i][j] = cd[i][j] / s;
            }
        }
        let n0 = n[0];
        for i in 0..n0 {
            for j in 0..t {
                bd[i][j] = DD::ZERO;
            }
        }
        let mut m0 = vec![vec![DD::ZERO; n0]; n0];
        for i in 0..n0 {
            for j in 0..n0 {
                m0[i][j] = x[i] * dd[i][j] + if i == j { DD::ONE } else { DD::ZERO };
            }
        }
        let inv0 = inverse(&m0);
        for i in 0..n0 {
            for j in 0..n0 {
                bd[i][j] = inv0[i][j];
            }
        }
        let mut dbd = vec![vec![DD::ZERO; t]; t];
        for i in 0..t {
            for k in 0..t {
                if !is_zero(dd[i][k]) {
                    for j in 0..t {
                        if !is_zero(bd[k][j]) {
                            dbd[i][j] = dbd[i][j] + dd[i][k] * bd[k][j];
                        }
                    }
                }
            }
        }
        Grid {
            inn: lo[1..].iter().map(|l| l - 1).collect(),
            out: lo[1..].to_vec(),
            d0: dd[0].clone(),
            dm: Csr::new(&dd),
            cm: Csr::new(&cd),
            bm: Csr::new(&bd),
            dbm: Csr::new(&dbd),
            ed,
            n,
            lo,
            x,
            nodes,
        }
    }

    fn t(&self) -> usize {
        self.x.len()
    }

    fn ggrid(&self, h: &[D]) -> Vec<D> {
        let p = self.dbm.mul(h);
        let arg: Vec<D> = (0..self.t()).map(|i| self.x[i] * p[i] * p[i]).collect();
        self.cm.mul(&arg).into_iter().map(|v| (v + v).exp()).collect()
    }

    fn rhs(&self, h: &[D]) -> Vec<D> {
        let t = self.t();
        let du = self.dm.mul(h);
        let p = self.dbm.mul(h);
        let arg: Vec<D> = (0..t).map(|i| self.x[i] * p[i] * p[i]).collect();
        let g: Vec<D> = self.cm.mul(&arg).into_iter().map(|v| (v + v).exp()).collect();
        let gm = self.bm.mul(&g);
        let gp = self.dbm.mul(&g);
        let gl = gm[t - 1];
        let mut out: Vec<D> = (0..t)
            .map(|i| {
                let v = self.x[i] - gm[i] / gl;
                let f = self.x[i] * gp[i] * p[i] / gl;
                f - v * du[i]
            })
            .collect();
        for (&i, &o) in self.inn.iter().zip(&self.out) {
            out[i] = out[o];
        }
        out
    }

    fn two_m_over_r(&self, h: &[D]) -> Vec<D> {
        let g = self.ggrid(h);
        let gm = self.bm.mul(&g);
        (0..g.len()).map(|i| DD::ONE - gm[i] / g[i]).collect()
    }

    fn largest_2mr(&self, h: &[D]) -> f64 {
        let v = self.two_m_over_r(h);
        v[1..].iter().map(|a| a.to_f64()).fold(f64::NEG_INFINITY, |m, a| if a.is_nan() { f64::INFINITY } else { m.max(a) })
    }

    fn gm1(&self, h: &[D]) -> f64 {
        let g = self.ggrid(h);
        let t = self.t();
        let row = &self.bm.rows[t - 1];
        let mut s = DD::ZERO;
        for &(j, a) in row {
            s = s + a * g[j];
        }
        s.to_f64()
    }

    fn slope(&self, h: &[D]) -> D {
        let mut s = DD::ZERO;
        for (a, b) in self.d0.iter().zip(h) {
            if !is_zero(*a) {
                s = s + *a * *b;
            }
        }
        s
    }

    fn at(&self, h: &[D], z: D) -> D {
        let mut i = 0;
        for (k, e) in self.ed.iter().enumerate() {
            if !lt(z, *e) {
                i = k;
            }
        }
        let i = i.min(self.n.len() - 1);
        let zz = (z - self.ed[i]) / (self.ed[i + 1] - self.ed[i]) * d(2.0) - DD::ONE;
        let nd = self.n[i];
        let xc = &self.nodes[i];
        let (mut num, mut den) = (DD::ZERO, DD::ZERO);
        for j in 0..nd {
            let dj = zz - xc[j];
            if is_zero(dj) {
                return h[self.lo[i] + j];
            }
            let mut wj = if j % 2 == 0 { 1.0 } else { -1.0 };
            if j == 0 || j == nd - 1 {
                wj *= 0.5;
            }
            let c = d(wj) / dj;
            num = num + c * h[self.lo[i] + j];
            den = den + c;
        }
        num / den
    }
}

struct Segment {
    g: Grid,
    dt: f64,
}

impl Segment {
    fn new(core: f64, n: usize, dt: f64) -> Segment {
        Segment { g: Grid::new((0.5 * core).min(0.1), 2.0, n, 0.5, n + 4), dt }
    }

    fn rk4(&self, h: &[D], step: D) -> Vec<D> {
        let g = &self.g;
        let half = step.mul_pwr2(0.5);
        let k1 = g.rhs(h);
        let s2: Vec<D> = h.iter().zip(&k1).map(|(a, k)| *a + half * *k).collect();
        let k2 = g.rhs(&s2);
        let s3: Vec<D> = h.iter().zip(&k2).map(|(a, k)| *a + half * *k).collect();
        let k3 = g.rhs(&s3);
        let s4: Vec<D> = h.iter().zip(&k3).map(|(a, k)| *a + step * *k).collect();
        let k4 = g.rhs(&s4);
        let sixth = step / d(6.0);
        let mut u: Vec<D> = (0..h.len()).map(|i| h[i] + sixth * (k1[i] + (k2[i] + k3[i]).mul_pwr2(2.0) + k4[i])).collect();
        for (&i, &o) in g.inn.iter().zip(&g.out) {
            u[i] = u[o];
        }
        u
    }

    fn advance(&self, h: &[D], tau: D) -> Vec<D> {
        let n = (tau.to_f64() / self.dt).floor().max(0.0);
        let mut h = h.to_vec();
        let dt = d(self.dt);
        for _ in 0..n as usize {
            h = self.rk4(&h, dt);
        }
        let r = tau - d(n) * dt;
        if r.hi > 0.0 {
            self.rk4(&h, r)
        } else {
            h
        }
    }
}

#[derive(PartialEq, Clone, Copy, Debug)]
enum Flag {
    Zero,
    Hole,
    None,
}

struct ZeroRes {
    h: Vec<D>,
    t: f64,
    u: f64,
    top: f64,
    flag: Flag,
}

fn to_zero(seg: &Segment, h0: &[D], r0: f64) -> ZeroRes {
    let (mut t, mut u, mut sign, mut top) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let mut h = h0.to_vec();
    let g = &seg.g;
    let chunk = d(CHUNK);
    let half = d(CHUNK / 2.0);
    while t < 12.0 {
        let mid = seg.advance(&h, half);
        let new = seg.advance(&mid, half);
        let sl = seg.g.slope(&new).to_f64();
        let (gh, gmid, gnew) = (g.gm1(&h), g.gm1(&mid), g.gm1(&new));
        let finite = new.iter().all(|a| a.hi.is_finite() && a.lo.is_finite());
        let tn = if finite { g.largest_2mr(&new) } else { f64::INFINITY };
        if !(tn <= HOLE) {
            return ZeroRes { h, t, u, top: if tn.is_finite() { tn } else { 1.0 }, flag: Flag::Hole };
        }
        top = top.max(tn);
        if sign != 0.0 && sl * sign < 0.0 {
            let (mut a, mut fa, mut b, mut fb) = (DD::ZERO, g.slope(&h), chunk, g.slope(&new));
            for _ in 0..40 {
                let c = b - fb * (b - a) / (fb - fa);
                let fc = g.slope(&seg.advance(&h, c));
                a = b;
                fa = fb;
                b = c;
                fb = fc;
                if absd(b - a).to_f64() < 1e-29 || fb == fa || is_zero(fb) {
                    break;
                }
            }
            let hz = seg.advance(&h, b);
            let bf = b.to_f64();
            let mz = seg.advance(&h, b.mul_pwr2(0.5));
            u += 2.0 * r0 * bf * ((-t).exp() / gh + 4.0 * (-t - bf / 2.0).exp() / g.gm1(&mz) + (-t - bf).exp() / g.gm1(&hz)) / 6.0;
            return ZeroRes { h: hz, t: t + bf, u, top, flag: Flag::Zero };
        }
        u += 2.0 * r0 * CHUNK * ((-t).exp() / gh + 4.0 * (-t - CHUNK / 2.0).exp() / gmid + (-t - CHUNK).exp() / gnew) / 6.0;
        if sign == 0.0 && t > 0.2 {
            sign = if sl >= 0.0 { 1.0 } else { -1.0 };
        }
        h = new;
        t += CHUNK;
    }
    ZeroRes { h, t, u, top, flag: Flag::None }
}

struct Sched {
    entries: Vec<(f64, f64, f64)>,
    segs: Vec<Segment>,
}

impl Sched {
    fn load(path: &str, n: usize) -> Sched {
        let text = std::fs::read_to_string(path).expect("schedule file");
        let entries: Vec<(f64, f64, f64)> = text
            .lines()
            .filter(|l| !l.trim().is_empty())
            .map(|l| {
                let v: Vec<f64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
                (v[0], v[1], v[2])
            })
            .collect();
        let segs = entries.iter().map(|e| Segment::new(e.1, n, e.2)).collect();
        Sched { entries, segs }
    }
    fn at(&self, k: usize) -> usize {
        k.min(self.entries.len() - 1)
    }
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Out {
    Disp,
    Hole,
    Long,
}

struct Run {
    out: Out,
    last: f64,
    t: Vec<f64>,
    u: Vec<f64>,
    top: Vec<f64>,
    h: Vec<Vec<D>>,
}

#[derive(Clone, Copy)]
struct Kick {
    q0: D,
    k: usize,
    a: f64,
}

fn run(sch: &Sched, start: &[D], q: D, kick: Option<Kick>, keep: bool) -> Run {
    let mut r = Run { out: Out::Long, last: 0.0, t: vec![], u: vec![], top: vec![], h: vec![] };
    let mut h: Vec<D> = start.iter().map(|s| q * *s).collect();
    let mut r0 = 1.0f64;
    for k in 0..40 {
        let seg = &sch.segs[sch.at(k)];
        let z = to_zero(seg, &h, r0);
        if z.flag == Flag::Hole {
            r.out = Out::Hole;
            r.last = z.top.min(1.0);
            return r;
        }
        if z.flag == Flag::None {
            r.out = if z.top < 0.5 { Out::Disp } else { Out::Long };
            r.last = z.top;
            return r;
        }
        let mut hz = z.h;
        if let Some(kk) = kick {
            if !lt(q, kk.q0) && k == kk.k {
                let f = d(1.0 + kk.a);
                hz = hz.iter().map(|a| *a * f).collect();
            }
        }
        r.t.push(z.t);
        r.u.push(z.u);
        r.top.push(z.top);
        if keep {
            r.h.push(hz.clone());
        }
        r0 *= (-z.t).exp();
        r.last = seg.g.largest_2mr(&hz);
        if k >= 1 && z.top < DISP {
            r.out = Out::Disp;
            return r;
        }
        let nk = sch.at(k + 1);
        let mut xe = sch.entries[nk].0;
        if k + 1 >= sch.entries.len() {
            xe = 1.0;
        }
        let next = &sch.segs[nk];
        let xed = d(xe);
        h = next.g.x.iter().map(|x| seg.g.at(&hz, xed * *x)).collect();
        r0 *= xe;
    }
    r
}

fn parse_dd(s: &str) -> D {
    let v: Vec<f64> = s.split(',').map(|x| x.parse().unwrap()).collect();
    DD::new(v[0], v[1])
}

fn arg(name: &str) -> Option<String> {
    let key = format!("--{}=", name);
    std::env::args().find(|a| a.starts_with(&key)).map(|a| a[key.len()..].to_string())
}

fn parse_kick() -> Option<Kick> {
    arg("kick").map(|s| {
        let v: Vec<&str> = s.split(',').collect();
        Kick { q0: DD::new(v[0].parse().unwrap(), v[1].parse().unwrap()), k: v[2].parse().unwrap(), a: v[3].parse().unwrap() }
    })
}

fn name(o: Out) -> &'static str {
    match o {
        Out::Disp => "disp",
        Out::Hole => "hole",
        Out::Long => "long",
    }
}

fn load_start(path: &str) -> Vec<D> {
    std::fs::read_to_string(path).expect("start file").lines().filter(|l| !l.trim().is_empty()).map(|l| d(l.trim().parse().unwrap())).collect()
}

fn describe(r: &Run) -> String {
    format!("{} zeros={} last2mr={:.4} top={:?}", name(r.out), r.t.len(), r.last, r.top.iter().map(|x| (x * 1000.0).round() / 1000.0).collect::<Vec<_>>())
}

fn maxdiff(a: &[D], b: &[D]) -> f64 {
    a.iter().zip(b).map(|(x, y)| absd(*x - *y).to_f64()).fold(0.0, f64::max)
}


fn finish(sch: &Sched, start: &[D], kick: Option<Kick>, lo: D, hi: D, prefix: &str) {
    let (ra, rb) = (run(sch, start, lo, kick, true), run(sch, start, hi, kick, true));
    let m = ra.h.len().min(rb.h.len());
    let mut f = std::fs::File::create(format!("{prefix}_diff.csv")).unwrap();
    writeln!(f, "zero,max_abs_H_hi_minus_H_lo,ratio_to_previous").unwrap();
    let mut prev = 0.0;
    for k in 0..m {
        let dk = maxdiff(&ra.h[k], &rb.h[k]);
        writeln!(f, "{},{:.6e},{}", k + 1, dk, if k > 0 && prev > 0.0 { format!("{:.5}", dk / prev) } else { String::new() }).unwrap();
        prev = dk;
    }
    let mut f = std::fs::File::create(format!("{prefix}_sides.csv")).unwrap();
    writeln!(f, "side,q_hi,q_lo,outcome,zeros,u_gaps").unwrap();
    for (nm, q, r) in [("lo", lo, &ra), ("hi", hi, &rb)] {
        writeln!(f, "{nm},{:?},{:?},{},{},{}", q.hi, q.lo, name(r.out), r.t.len(), r.u.iter().map(|x| format!("{:.9e}", x)).collect::<Vec<_>>().join(" ")).unwrap();
    }
    for (nm, r) in [("lo", &ra), ("hi", &rb)] {
        let mut f = std::fs::File::create(format!("{prefix}_states_{nm}.txt")).unwrap();
        for (k, h) in r.h.iter().enumerate() {
            for v in h {
                writeln!(f, "{} {:?} {:?}", k + 1, v.hi, v.lo).unwrap();
            }
        }
    }
    println!("lo {}\nhi {}", describe(&ra), describe(&rb));
}

fn bracket_of(prefix: &str) -> (D, D) {
    let text = std::fs::read_to_string(format!("{prefix}_hist.csv")).expect("hist csv");
    let (mut lo, mut hi): (Option<D>, Option<D>) = (None, None);
    for l in text.lines().skip(1) {
        let v: Vec<&str> = l.split(',').collect();
        let q = DD::new(v[0].parse().unwrap(), v[1].parse().unwrap());
        match v[2] {
            "disp" if lo.map_or(true, |x| lt(x, q)) => lo = Some(q),
            "hole" if hi.map_or(true, |x| lt(q, x)) => hi = Some(q),
            _ => {}
        }
    }
    (lo.expect("no disp run"), hi.expect("no hole run"))
}

fn main() {
    let cmd = std::env::args().nth(1).unwrap_or_default();
    let n: usize = arg("N").map(|s| s.parse().unwrap()).unwrap_or(16);
    let sch = Sched::load(&arg("sched").expect("--sched"), n);
    let start = load_start(&arg("start").expect("--start"));
    assert_eq!(start.len(), sch.segs[0].g.t(), "the start file must hold the first grid's nodes");
    let kick = parse_kick();
    match cmd.as_str() {
        "run" => {
            let q = parse_dd(&arg("q").expect("--q"));
            let r = run(&sch, &start, q, kick, arg("dump").is_some());
            println!("{}", describe(&r));
            println!("t {:?}\nu {:?}", r.t, r.u);
            if let Some(p) = arg("dump") {
                let mut f = std::fs::File::create(p).unwrap();
                for (k, h) in r.h.iter().enumerate() {
                    for v in h {
                        writeln!(f, "{} {:?} {:?}", k + 1, v.hi, v.lo).unwrap();
                    }
                }
            }
        }
        "bisect" => {
            let (mut lo, mut hi) = (parse_dd(&arg("lo").unwrap()), parse_dd(&arg("hi").unwrap()));
            let prefix = arg("out").expect("--out");
            let max_iter: usize = arg("max_iter").map(|s| s.parse().unwrap()).unwrap_or(200);
            let width: f64 = arg("width").map(|s| s.parse().unwrap()).unwrap_or(0.0);
            let mut hist = std::fs::File::create(format!("{prefix}_hist.csv")).unwrap();
            writeln!(hist, "q_hi,q_lo,outcome,zeros,last_2m_over_r,top_2m_over_r_per_zero,u_gap_per_zero").unwrap();
            let mut log = |q: D, r: &Run| {
                let tops: Vec<String> = r.top.iter().map(|x| format!("{:.5}", x)).collect();
                let us: Vec<String> = r.u.iter().map(|x| format!("{:.9e}", x)).collect();
                writeln!(hist, "{:?},{:?},{},{},{:.6},{},{}", q.hi, q.lo, name(r.out), r.t.len(), r.last, tops.join(" "), us.join(" ")).unwrap();
                hist.flush().unwrap();
                println!("q=({:?},{:?}) {}", q.hi, q.lo, describe(r));
                std::io::stdout().flush().unwrap();
            };
            let (ra, rb) = (run(&sch, &start, lo, kick, false), run(&sch, &start, hi, kick, false));
            log(lo, &ra);
            log(hi, &rb);
            if (ra.out, rb.out) != (Out::Disp, Out::Hole) {
                eprintln!("the bracket does not hold a border: {} {}", name(ra.out), name(rb.out));
                std::process::exit(2);
            }
            let par: usize = arg("par").map(|s| s.parse().unwrap()).unwrap_or(1);
            for _ in 0..max_iter {
                let mid = (lo + hi).mul_pwr2(0.5);
                if !(lt(lo, mid) && lt(mid, hi)) || (hi - lo).to_f64() < width {
                    break;
                }
                let mut qs = vec![mid];
                if par >= 3 {
                    qs = vec![(lo + mid).mul_pwr2(0.5), mid, (mid + hi).mul_pwr2(0.5)];
                }
                let runs: Vec<Run> = std::thread::scope(|sc| {
                    let hs: Vec<_> = qs.iter().map(|&q| {
                        let (sch, start) = (&sch, &start);
                        sc.spawn(move || run(sch, start, q, kick, false))
                    }).collect();
                    hs.into_iter().map(|h| h.join().unwrap()).collect()
                });
                for (q, r) in qs.iter().zip(&runs) {
                    log(*q, r);
                    if r.out == Out::Long {
                        eprintln!("run stays long");
                        std::process::exit(3);
                    }
                }
                for (q, r) in qs.iter().zip(&runs) {
                    match r.out {
                        Out::Disp if lt(lo, *q) => lo = *q,
                        Out::Hole if lt(*q, hi) => {
                            hi = *q;
                            break;
                        }
                        _ => {}
                    }
                }
            }
            finish(&sch, &start, kick, lo, hi, &prefix);
            println!("border between ({:?},{:?}) and ({:?},{:?})", lo.hi, lo.lo, hi.hi, hi.lo);
        }
        "final" => {
            let prefix = arg("out").expect("--out");
            let (lo, hi) = bracket_of(&prefix);
            println!("bracket width {:e}", (hi - lo).to_f64());
            finish(&sch, &start, kick, lo, hi, &prefix);
            println!("border between ({:?},{:?}) and ({:?},{:?})", lo.hi, lo.lo, hi.hi, hi.lo);
        }
        _ => {
            eprintln!("usage: border_second_dd run|bisect --sched F --start F --N n ...");
            std::process::exit(1);
        }
    }
}
