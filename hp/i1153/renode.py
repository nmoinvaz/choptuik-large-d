#!/usr/bin/env python3
"""#1153: a converged tilted state re-noded onto one tilted segment with a designed h(theta).

    python3 renode.py STATE.npz OUT_DIR [--delete 0.01] [--eps0 5e-4] [--scan 3e-4,8e-4] [--kmax 80] [--threads 4]
                      [--tag rn] [--model_only] [--mutate sign|zero|del_off] [--allow_unraw]

STATE.npz is a converged state of pilot.py whose tilted segment [0.01, 0.02] has a node at x = 0.01 that
enters the sonic oval below D 3.027 (#1216, notes/LOW_D_CONTINUE.md section 3): the tilt vanishes at a node, so no chart
that keeps the node passes it. The node is deleted, its 4 M unknowns dropped, and the two segments around it become one,
[0.005, 0.02], tilted with x = xi + h(theta) beta(xi), beta = 16 s^2 (1 - s)^2, s = (xi - xa)/(xb - xa) (the kernel's
`Tilt`). The other nodes' unknowns are unchanged, and a node state does not depend on h, so h may be redesigned at any D.

h' is designed from the state's own profile, the rule of `solver/lowd_sonic/band.design_phi` (omega phi_theta = (S(eps0 -
g*) - mean) / bmin, g*(theta) = min over the profile of c - x, S a softplus of width eps0/4) with the amendments of the
#1216 desk study (REPORT.md section 3.3, scripts/design_margin.py): the softplus's threshold raised additively by f until
the margin reaches 0.9 eps0, bmin per angle the least beta over the profile points where c - x < 2 eps0 (at least 0.2),
and the mean removed where g* > 5 eps0 instead of everywhere. The profile is the state's own march in the old chart over
[0.005, 0.02] (kernel Taylor steps along the plan). A designed h is evaluated on that profile (c at the new chart's x
by a cubic spline in x at each angle) before the kernel is asked: the model margin min(c - x + omega x_theta), the model
min x_xi = 1 + h beta' and min(c + x - omega x_theta) (the m denominator). Then the kernel plans the merged segment in
the new chart (Chart, pilot.py), and its own residual F, margin and min(c - x) are logged against the model's.

Checks (bars written before the first run, exit 1 when one fails):
  C1  the old chart's march over [0.01, 0.02] has the logged gap (STATE.json final.gap_min) to 1e-9 relative
  C2  the layout: each kept node's block, the centre block, the horizon block and Delta are those of the old state,
      bit for bit (control --mutate del_off drops the block of the next node instead)
  C3  the designed chart: model margin >= 0.8 eps0 and model min x_xi >= 0.2 (control --mutate sign uses -h, and
      --mutate zero uses h = 0, the untilted march that meets the oval: both must fail)
  C4  the kernel on the new chart: the plan is finite and its margin is at least 0.8 eps0 less 0.1 eps0, the model's
      within 0.1 eps0 of the kernel's
OUT_DIR/<tag>_D<D>_M<M>.npz is the re-noded state (zh, zl, meta with valley, h, hp, design) for pilot.py to solve, and
.json the design record. Solve it with pilot.py (--A is ignored; the chart is the meta's).

A state with a designed chart (meta h, valley) is re-noded the same way at the lower node of its valley (#1302 stage 4:
[0.005, 0.02] becomes [0.0025, 0.02]); the old chart is the meta's, C1 is checked on its valley, and on a stretched grid
(meta map) the profile is at the grid's angles and the design band-limited in s (Profile with g'). --taper is
lowpass's (0, the default, keeps the earlier designs).
"""
import argparse
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path.insert(0, HP)
import numpy as np  # noqa: E402
from scipy.interpolate import CubicSpline  # noqa: E402

import lowD_dd  # noqa: E402
import pilot  # noqa: E402
from hpkernel.driver import load, save  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402

OLD = (0.01, 0.02)


def dbeta(xi, xa, xb):
    s = (xi - xa) / (xb - xa)
    return 32 / (xb - xa) * s * (1 - s) * (1 - 2 * s)


def columns(ch, zh, zl, bs):
    """x[k, j] and c[k, j] along the plan points of the consecutive segments bs of chart ch (x = xi on an x-chart segment,
    xi + h beta on the tilted one), with xi[k]; the first point of each later segment is the shared node and is dropped"""
    M = ch.M
    xis, X, C = [], [], []
    for n, b in enumerate(bs):
        xs = ch.segs[b]
        o = 2 * M + 4 * M * b
        sh, sl = np.array(zh[o:o + 4 * M]), np.array(zl[o:o + 4 * M])
        for j in range(len(xs)):
            if j:
                r = ch.s.integrate(zh, zl, sh, sl, xs[j - 1:j + 1])
                sh, sl = np.asarray(r[0]), np.asarray(r[1])
            elif n:
                continue
            tilted = b == ch.b
            X.append(xs[j] + ch.h * pilot.beta(xs[j], ch.xa, ch.xb) if tilted else np.full(M, xs[j]))
            C.append((sh + sl).reshape(4, M)[3])
            xis.append(xs[j])
    return np.array(xis), np.array(X), np.array(C)


def integ(pt):
    """h from h' = pt on the half grid theta_j = pi j / M (period pi, zero mean, the Nyquist term dropped)"""
    M = len(pt)
    q = np.fft.fftfreq(M, d=1.0 / M)
    G = np.fft.fft(pt)
    f = np.zeros(M, complex)
    nz = (q != 0) & (np.abs(q) != M // 2)
    f[nz] = G[nz] / (1j * 2 * q[nz])
    return np.real(np.fft.ifft(f))


def lowpass(pt, kmax, taper=0.0):
    """pt's harmonics above kmax dropped and, with taper q0 > 0, the rest weighted by exp(-(q / q0)^2) (a chart smooth
    enough for a stretched tau grid, #1302)"""
    M = len(pt)
    q = np.fft.fftfreq(M, d=1.0 / M)
    G = np.fft.fft(pt)
    G[np.abs(q) > kmax] = 0
    if taper:
        G *= np.exp(-(q / taper) ** 2)
    out = np.real(np.fft.ifft(G))
    return out - out.mean()


class Profile:
    """c(x, theta_j) as cubic splines in x of the old chart's march, and the model margins of any chart on it. On a
    stretched grid (gp: g'(s_j) of tau_map's map, theta_j = g(s_j)) the design is band-limited in s, not theta."""

    def __init__(self, xi, X, C, xa, xb, omega, gp=None):
        self.xi, self.X, self.C, self.xa, self.xb, self.omega = xi, X, C, xa, xb, omega
        self.gp = None if gp is None else np.asarray(gp, float)
        self.M = X.shape[1]
        self.sp = [CubicSpline(X[:, j], C[:, j]) for j in range(self.M)]
        self.be, self.db = pilot.beta(xi, xa, xb), dbeta(xi, xa, xb)

    def evaluate(self, h, hp):
        Xn = self.xi[:, None] + h[None, :] * self.be[:, None]
        Cn = np.empty_like(Xn)
        for j in range(self.M):
            Cn[:, j] = self.sp[j](np.clip(Xn[:, j], self.X[0, j], self.X[-1, j]))
        t = self.omega * hp[None, :] * self.be[:, None]
        mp, mm, gap = Cn - Xn + t, Cn + Xn - t, Cn - Xn
        xx = 1 + h[None, :] * self.db[:, None]
        k, j = np.unravel_index(mp.argmin(), mp.shape)
        return dict(margin=float(mp.min()), margin_xi=float(self.xi[k]), margin_theta_index=int(j), gap=float(gap.min()),
                    m_margin=float(mm.min()), min_xxi=float(xx.min()), h_max=float(np.abs(h).max()),
                    omega_hp_peak=float(self.omega * np.abs(hp).max()))

    def design(self, eps0, f=0.0, kmax=80, bfloor=0.2, comp=5.0, taper=0.0):
        """h and h' for the softplus threshold eps0 + f (taper: lowpass's)"""
        gg = self.C - self.X
        g = gg.min(axis=0)
        ee = eps0 + f
        w = ee / 4
        u = (ee - g) / w
        S = w * np.where(u > 30, u, np.log1p(np.exp(np.minimum(u, 30))))
        bm = np.array([self.be[gg[:, j] < 2 * ee].min() if (gg[:, j] < 2 * ee).any() else 1.0 for j in range(self.M)])
        pos = S / (self.omega * np.maximum(bm, bfloor))
        if self.gp is not None:
            pos = pos * self.gp  # dh/ds = dh/dtheta g'
        wgt = np.clip(g - comp * ee, 0, None)
        if wgt.sum() == 0:
            wgt = np.clip(g - g.min(), 0, None)
        pt = lowpass(pos - pos.mean() * wgt / wgt.mean(), kmax, taper)
        return integ(pt), (pt if self.gp is None else pt / self.gp)

    def designed(self, eps0, kmax=80, steps=12, taper=0.0):
        """the design raised by f until the model margin reaches 0.9 eps0 (at most `steps` raises)"""
        f = 0.0
        for _ in range(steps):
            h, hp = self.design(eps0, f, kmax, taper=taper)
            ev = self.evaluate(h, hp)
            if ev["margin"] >= 0.9 * eps0:
                break
            f += 1.5 * (0.9 * eps0 - ev["margin"])
        return h, hp, f, ev


def delete_node(zh, zl, meta, x, mutate=""):
    """the state and meta without the node at x: its 4 M unknowns dropped, its two segments merged into [xa, xb] (a
    placeholder plan); mutate del_off drops the next node's block instead (the control of the layout check)"""
    M, nodes = int(meta["M"]), list(meta["nodes"])
    if meta.get("kfreeze") is not None or meta.get("match_node") is not None:
        raise SystemExit("the state has kfreeze or match_node set: their node indices would shift; not handled")
    i = nodes.index(x)
    if not 0 < i < len(nodes) - 1:
        raise SystemExit(f"node {x} is not interior")
    d = i + 1 if mutate == "del_off" else i
    o = 2 * M + 4 * M * d
    zh2, zl2 = np.concatenate([zh[:o], zh[o + 4 * M:]]), np.concatenate([zl[:o], zl[o + 4 * M:]])
    meta2 = dict(meta)
    meta2["nodes"] = nodes[:i] + nodes[i + 1:]
    segs = [list(g) for g in meta["segs"]]
    meta2["segs"] = segs[:i - 1] + [[nodes[i - 1], nodes[i + 1]]] + segs[i + 1:]
    meta2["valley"] = [nodes[i - 1], nodes[i + 1]]
    for k in ("iv", "A", "kappa", "quad", "secant", "Fs", "it"):
        meta2.pop(k, None)
    return zh2, zl2, meta2, i


def layout_check(zh, zl, zh2, zl2, M, i):
    """C2: every kept node's block, the centre block, the horizon block and Delta of the new state are the old state's"""
    old = lambda n: slice(2 * M + 4 * M * n, 2 * M + 4 * M * (n + 1))  # noqa: E731
    ok = np.array_equal(zh2[:2 * M], zh[:2 * M]) and np.array_equal(zl2[:2 * M], zl[:2 * M])
    nn = (len(zh) - 2 * M - 2 * M - 1) // (4 * M)
    for n in range(nn):
        if n == i:
            continue
        m = n - (n > i)
        ok = ok and np.array_equal(zh2[old(m)], zh[old(n)]) and np.array_equal(zl2[old(m)], zl[old(n)])
    ok = ok and np.array_equal(zh2[-(2 * M + 1):], zh[-(2 * M + 1):]) and np.array_equal(zl2[-(2 * M + 1):], zl[-(2 * M + 1):])
    return bool(ok) and len(zh2) == len(zh) - 4 * M


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("out_dir")
    ap.add_argument("--delete", type=float, default=None, help="the node to delete (default: the valley's lower end)")
    ap.add_argument("--eps0", type=float, default=5e-4)
    ap.add_argument("--scan", default="", help="more eps0 values for the model's table (no kernel)")
    ap.add_argument("--kmax", type=int, default=80)
    ap.add_argument("--taper", type=float, default=0.0)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--tag", default="rn")
    ap.add_argument("--tol_step", type=float, default=1e-30)
    ap.add_argument("--hmax", type=float, default=0.05)
    ap.add_argument("--model_only", action="store_true", help="the model's checks only, no new layout and no kernel plan")
    ap.add_argument("--mutate", default="", choices=["", "sign", "zero", "del_off"])
    ap.add_argument(FLAG, dest="allow_unraw", action="store_true", help=HELP)
    a = ap.parse_args()
    require_raw(os.path.join(a.out_dir, "x"), allow=a.allow_unraw)
    os.makedirs(a.out_dir, exist_ok=True)
    zh, zl, meta, segs_t, iv = pilot.start_state(*load(a.state))
    M, D = int(meta["M"]), float(meta["D"])
    designed = "h" in meta
    old_seg = tuple(meta["valley"]) if designed else OLD
    if a.delete is None:
        a.delete = old_seg[0]
    base = f"{a.tag}{'_' + a.mutate if a.mutate else ''}_D{lowD_dd.dname(D)}_M{M}"
    logf = open(os.path.join(a.out_dir, base + ".log"), "a")

    def log(msg):
        line = f"{time.strftime('%H:%M:%S', time.gmtime())} {msg}"
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()

    t0 = time.time()
    fails = []

    def check(name, ok, msg):
        log(f"{name}: {'pass' if ok else 'FAIL'}: {msg}")
        if not ok:
            fails.append(name)

    log(f"{base}: {a.state}, delete {a.delete}, eps0 {a.eps0:g}, kmax {a.kmax}, taper {a.taper:g}, mutate "
        f"{a.mutate or 'none'}, rev {pilot.git_rev()}" + ("" if meta.get("map") is None else f", grid map {meta['map']}"))
    omega = 2 * np.pi / float(zh[-1] + zl[-1])
    nodes = list(meta["nodes"])
    i = nodes.index(a.delete)
    xa, xb = nodes[i - 1], nodes[i + 1]
    if (nodes[i], nodes[i + 1]) != old_seg:
        raise SystemExit(f"node {a.delete}: the old tilted segment must be {list(old_seg)}")

    # the old chart's march over the merged range
    if designed:
        ch0 = pilot.Chart(zh, zl, meta, a.threads, 0.0, 0.0, 0, a.tol_step, a.hmax, [list(g) for g in meta["segs"]], None,
                          log)
    else:
        ch0 = pilot.Chart(zh, zl, meta, a.threads, float(meta["A"]), float(meta["kappa"]), 0, a.tol_step, a.hmax, segs_t,
                          iv, log)
    t1 = time.time()
    xi, X, C = columns(ch0, zh, zl, [i - 1, i])
    log(f"the old march over [{xa}, {xb}]: {len(xi)} plan points ({time.time() - t1:.0f} s)")
    # C1: the old chart's own margin and gap over its tilted segment against the logged ones
    jpath = os.path.splitext(a.state)[0] + ".json"
    k0 = int(np.searchsorted(xi, old_seg[0], side="right")) - 1
    gap_old = float((C[k0:] - X[k0:]).min())
    mg_old = float((C[k0:] - X[k0:] + omega * ch0.hp[None, :] * pilot.beta(xi[k0:], *old_seg)[:, None]).min())
    if os.path.exists(jpath):
        fin = json.load(open(jpath))["final"]
        check("C1", abs(gap_old - fin["gap_min"]) <= 1e-9 * abs(fin["gap_min"]),
              f"old chart's min(c - x) {gap_old:.6e} vs logged {fin['gap_min']:.6e}; margin {mg_old:.4e} vs {fin['margin_min']:.4e}")
    else:
        log(f"C1 skipped: {jpath} not found (old gap {gap_old:.6e}, margin {mg_old:.4e})")

    # the designed chart on the model
    prof = Profile(xi, X, C, xa, xb, omega, gp=ch0.gp)
    rows = []
    for e in [a.eps0] + [float(v) for v in a.scan.split(",") if v]:
        h, hp, f, ev = prof.designed(e, a.kmax, taper=a.taper)
        rows.append(dict(eps0=e, f=f, **ev))
        log(f"design eps0 {e:g}: raise f {f:.3e}, model margin {ev['margin']:.4e} ({ev['margin'] / e:.2f} eps0) at xi "
            f"{ev['margin_xi']:.5f} theta index {ev['margin_theta_index']}, min(c - x) {ev['gap']:.4e}, min x_xi "
            f"{ev['min_xxi']:.3f}, min(c + x - omega x_theta) {ev['m_margin']:.4e}, max|h| {ev['h_max']:.3e}, "
            f"omega max|h'| {ev['omega_hp_peak']:.3e}")
    h, hp, f, ev = prof.designed(a.eps0, a.kmax, taper=a.taper)
    if a.mutate == "sign":
        h, hp = -h, -hp
    elif a.mutate == "zero":
        h, hp = 0 * h, 0 * hp
    if a.mutate in ("sign", "zero"):
        ev = prof.evaluate(h, hp)
        log(f"control {a.mutate}: model margin {ev['margin']:.4e}, min x_xi {ev['min_xxi']:.3f}")
    check("C3", ev["margin"] >= 0.8 * a.eps0 and ev["min_xxi"] >= 0.2,
          f"model margin {ev['margin']:.4e} (bar {0.8 * a.eps0:.4e}), min x_xi {ev['min_xxi']:.3f} (bar 0.2)")
    if a.mutate in ("sign", "zero"):  # the controls stop here: the kernel is not asked to march a chart that meets the oval
        return 1 if fails else 0
    rec = dict(state=os.path.basename(a.state), D=D, M=M, eps0=a.eps0, kmax=a.kmax, taper=a.taper, f=f, delete=a.delete,
               merged=[xa, xb], grid=meta.get("map"),
               model=ev, scan=rows, mutate=a.mutate or "none", rev=pilot.git_rev())
    if a.model_only:
        json.dump(rec, open(os.path.join(a.out_dir, base + "_model.json"), "w"), indent=1)
        return 1 if fails else 0

    # the new layout and the kernel on the new chart
    zh2, zl2, meta2, _ = delete_node(zh, zl, meta, a.delete, a.mutate)
    check("C2", layout_check(zh, zl, zh2, zl2, M, i), f"{len(zh)} -> {len(zh2)} unknowns, nodes {len(nodes)} -> "
          f"{len(meta2['nodes'])}")
    if fails:
        return 1
    meta2.update(h=[float(v) for v in h], hp=[float(v) for v in hp])
    ch = pilot.Chart(zh2, zl2, meta2, a.threads, 0.0, 0.0, 0, a.tol_step, a.hmax, None, None, log)
    meta2["segs"] = ch.segs
    meta2["design"] = dict(eps0=a.eps0, f=f, kmax=a.kmax, taper=a.taper, model=ev, source=os.path.basename(a.state))
    t1 = time.time()
    F = ch.F(zh2, zl2)
    pr = ch.profile(zh2, zl2)
    steps = len(ch.segs[ch.b]) - 1
    fm = lambda v, f: "-" if v is None else format(v, f)  # noqa: E731
    log(f"kernel on the new chart: {steps} tilted steps, |F| {F:.3e}, margin {fm(pr['margin_min'], '.4e')}, min(c - x) "
        f"{fm(pr['gap_min'], '.4e')}, <c-x> {fm(pr['mean_min'], '.4f')}, end rel {pr['end_rel']:.2e} ({time.time() - t1:.0f} s)")
    if pr["margin_min"] is None or not np.isfinite(F):
        check("C4", False, "the kernel's march on the new chart is not finite")
    else:
        check("C4", pr["margin_min"] >= 0.7 * a.eps0 and abs(pr["margin_min"] - ev["margin"]) <= 0.1 * a.eps0,
              f"kernel margin {pr['margin_min']:.4e} (bar {0.7 * a.eps0:.4e}), model {ev['margin']:.4e}, difference "
              f"{abs(pr['margin_min'] - ev['margin']):.2e} (bar {0.1 * a.eps0:.1e})")
    rec.update(kernel=dict({k: v for k, v in pr.items() if k != "finite"}, F=F, steps=steps), unknowns=len(zh2),
               nodes=meta2["nodes"], wall_s=round(time.time() - t0, 1))
    json.dump(rec, open(os.path.join(a.out_dir, base + ".json"), "w"), indent=1)
    save(os.path.join(a.out_dir, base + ".npz"), zh2, zl2, dict(meta2, Delta=float(zh2[-1])))
    log(f"{base}: written, {'FAILED ' + ' '.join(fails) if fails else 'checks passed'}, {time.time() - t0:.0f} s")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
