"""Momentum-constraint residual E along x on stored states of the l = 1 multiplet in form A (#1127).

For a state z of dss_ell.DSSEll (k_c, NODES_STD, n = D - 2, l = 1, Ks, u0 from its record; RK steps from a map file or
freeze_from at the record's kappa), every shooting segment is re-integrated from its node's stored state by the solver's
own RK4 (the centre series to node 0 in ln x, node to node, the horizon series to the last node in ln(1 - x)), and at
every RK step end the following are formed on the tau grid:
  E = a_tau/a + RH - flux     momentum-constraint residual (a_tau by the spectral derivative at omega = 2 pi/Delta)
  K = q_tau + (p + m)/2 - c (p - m)/(2x)
  R = x dE/dx - [-(n - 1 - 2 L q^2) a^2 E + 2 L a^2 q K]    identity residual of ell_mc_check.py, with dE/dx from the
                                                              solver's own rhs (which truncates to k <= k_c)
  RH, flux as in ell_mc_check.py.
usage (from solver/matter):
  python3 ell_mc_states.py profile REC.jsonl STATE.npy D OUT.npz [--map=MAP.json] [--mutate=psi2]
      per-step max over tau of |E|, |K|, |R|, |x E_x| and the scales max|a_tau/a|, max|RH|; prints per segment.
  python3 ell_mc_states.py diff OUT_A.npz OUT_B.npz
      per segment and at the nodes: max over tau of |E_A - E_B|, and the growth of that difference with x against the
      slope x^-(n-1-2L<q^2>a^2) of the identity.
  python3 ell_mc_states.py planted REC.jsonl STATE.npy D OUT.json [--map=MAP.json] [--eps=1e-5] [--mutate=psi2]
      planted E seeds: the state moved by eps along the unit vector of one a-block (aS, node2.a, node6.a, node10.a); there
      E >> the floor and K is unchanged. Per seed: max|E|, max|K|, max|R|/max|xE_x| over the segments the seed enters (bar
      R/xE_x <= 1e-2; with --mutate=psi2 it must exceed 1e-1), and E(x_end)/E(x_start) against the identity's bounds.
  python3 ell_mc_states.py epscheck REC.jsonl STATE.npy D SVD.npz [--map=MAP.json]
      the E response of null 0, 49-51 and weak 52-55 (from the smallest) at eps 1e-7, 1e-6, 1e-5 (SVD.npz is share's *_svd.npz): stable to 10%.
  python3 ell_mc_states.py weights REC.jsonl STATE.npy D SVD.npz [--map=MAP.json]
      the squared weight of each of the 8 vectors nearest the weak band (null 48-51, weak 52-55, from the smallest) on d,
      c0, the node a-blocks, the node p, m, c, q blocks, mS, aS, qS and Delta; the a-blocks and aS carry the E seeds.
  python3 ell_mc_states.py share REC.jsonl STATE.npy D OUT.json [--map=MAP.json] [--other=STATE2.npy] [--eps=1e-6]
      J (complex step) and its SVD at the state; for the weak and null right singular vectors and for baselines (strong
      band, random, the horizon a-block planted seed) the central-difference response (E(z + eps v) - E(z - eps v))/(2 eps)
      and the same for K, as max over tau at the node ends and per x range; with --other the bands of the difference.
  python3 ell_mc_states.py tail REC.jsonl STATE.npy D SVDTAIL.npz OUT.json [--map=MAP.json] [--epss=1e-7,1e-6,1e-5]
      for a state whose Jacobian was factored elsewhere (SVDTAIL.npz: s and Vt_tail, the last rows of Vt, s descending;
      the tail must reach 8 rows past the weak band). Per vector the central-difference response of E and K per unit
      |dz| at each eps, for: the 4 largest-s null vectors, the smallest null and the middle null, every weak vector, a
      random unit combination of the strong rows in the tail (strong-near), 3 random unit vectors, the seeds aS, mS,
      qS, d, node2.a, node6.a, node10.a. It prints each band vector's squared weight on d, c0, node a, node p/m/c/q,
      mS, aS, qS, Delta.
      Criteria, written before the run on the k_c 127, D 23 state: rho = E_range(v) / E_range(an E seed) for the ranges
      E_in, E_out, E_hor at eps 1e-6. Control: each E seed has E >= 1e2 in its range and E/K >= 1e2 (an E seed, not a K
      one), else exit 1. Verdict per vector: BAD (carries the mass mode) if rho >= 1e-2 in any range, WATCH if
      rho >= 1e-4, else OK. The two bounds are set by the control's size, not by a physical scale.
      Change after the first run: it named seed-aS for all three ranges, whose E_in and E_out are 0 (the horizon block's
      seed acts on the horizon segment only; the nodes' segments start from their own stored states), so rho divided by
      0 and the run stopped before its verdicts. The denominators are now the seed that enters each range: seed-node2.a
      for E_in (x 0.05-0.16), seed-node6.a for E_out, seed-aS for E_hor. The bounds are unchanged. The responses
      had been printed before the stop.
--mutate=psi2 flips the sign of the psi^2 term in the identity (R must then rise; the observed factor is printed by
the caller's controls, see the issue's post).
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, ".."))
from dss_ell import DSSEll, NODES_STD            # noqa: E402

MUTATE = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")


def opts(argv):
    return dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)


def build(recf, st, D, mapf=None):
    rec = [json.loads(l) for l in open(recf) if l.strip() and json.loads(l).get("D") == D][-1]
    z = np.load(st)
    S = DSSEll(kc=rec["kc"], nodes=NODES_STD, n=D - 2, ell=1, Delta_ref=z[-1], Ks=rec["Ks"], u0=rec["u0"],
               rk=rec.get("rk", 1))
    if mapf:
        mp = json.load(open(mapf))["steps_map"]
        S.steps_map = {("log" if k == "log" else tuple(round(float(v), 9) for v in k.strip("()").split(","))): v
                       for k, v in mp.items()}
    else:
        S.freeze_from(z, rec["kappa"])
    return S, z, rec


def quantities(S, x, s, omega, mutate=""):
    """E, K, R, x E_x, a_tau/a, RH on the tau grid at x for the state s (5, 1, N)."""
    n, L = S.n, S.L
    p, m, a, c, q = s
    a2 = a * a
    RH = 0.5 * (p * p + m * m + 2 * L * a2 * q * q + (n - 1) * (1 - a2))
    flux = c * (p * p - m * m) / (2 * x)
    at = S.D(a, omega)
    E = at / a + RH - flux
    K = S.D(q, omega) + 0.5 * (p + m) - c * (p - m) / (2 * x)
    ds = S.rhs(x, s, omega)
    px, mx, ax, cx, qx = ds
    dRH = p * px + m * mx + L * (2 * a * q * q * ax + 2 * a2 * q * qx) - (n - 1) * a * ax
    dflux = cx * (p * p - m * m) / (2 * x) + c * (p * px - m * mx) / x - c * (p * p - m * m) / (2 * x * x)
    dE = S.D(ax, omega) / a - at * ax / (a2) + dRH - dflux
    sg = -1.0 if mutate == "psi2" else 1.0
    rate = -((n - 1) - sg * 2 * L * q * q) * a2
    R = x * dE - (rate * E + 2 * L * a2 * q * K)
    return E, K, R, x * dE, at / a, RH


def record(S, s, xa, xb, omega, kind, steps):
    """RK4 as the solver's own integrators, returning the x of every step end (start included) and the states."""
    xs, ss = [], []
    if kind == "log":
        h = (np.log(xb) - np.log(xa)) / steps
        y = np.log(xa)
        f = lambda y, s: np.exp(y) * S.rhs(np.exp(y), s, omega)
        xof = np.exp
    elif kind == "u":
        ya, yb = np.log(1 - xa), np.log(1 - xb)
        h = (yb - ya) / steps
        y = ya
        f = lambda y, s: -np.exp(y) * S.rhs(1 - np.exp(y), s, omega)
        xof = lambda y: 1 - np.exp(y)
    else:
        h = (xb - xa) / steps
        y = xa
        f = lambda y, s: S.rhs(y, s, omega)
        xof = lambda y: y
    xs.append(xof(y)); ss.append(s)
    for _ in range(steps):
        k1 = f(y, s); k2 = f(y + h / 2, s + h / 2 * k1); k3 = f(y + h / 2, s + h / 2 * k2); k4 = f(y + h, s + h * k3)
        s = s + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); y += h
        xs.append(xof(y)); ss.append(s)
    return np.array(xs), ss


def segments(S, z):
    """(label, kind, xa, xb, steps, start state (5, 1, N)) per shooting segment, from the stored node unknowns."""
    f = S.fields(z)
    om = np.array([2 * np.pi / f["Delta"]])
    out = []
    # centre series to node 0
    ser = S.centre_series(f["d"][None, :], f["c0"][None, :], om)
    s0 = S.trunc(np.stack([S.eval_series(S_, S.x0) for S_ in ser]))
    out.append(("centre-log", "log", S.x0, S.nodes[0], S.steps_map["log"], s0))
    sts = [st[:, None, :] for st in f["states"]]
    for i in range(len(S.nodes) - 1):
        xa, xb = S.nodes[i], S.nodes[i + 1]
        kind = "u" if min(xa, xb) >= 0.4 else "lin"
        out.append((f"node{i}", kind, xa, xb, S._steps(xa, xb), sts[i]))
    ser = S.ssh_series(f["mS"][None, :], f["aS"][None, :], f["qS"][None, :], om)
    sh = S.trunc(np.stack([S.eval_series(S_, S.u0) for S_ in ser]))
    out.append(("horizon", "u", 1 - S.u0, S.nodes[-1], S._steps(1 - S.u0, S.nodes[-1]), sh))
    return out, om


def profile(argv):
    a = [v for v in argv if not v.startswith("--")]
    recf, st, D, outf = a[0], a[1], float(a[2]), a[3]
    o = opts(argv)
    S, z, rec = build(recf, st, D, o.get("map"))
    with np.errstate(all="ignore"):
        F = float(np.linalg.norm(S.residual(z[None, :])[0]))
    same = abs(F - rec["F"]) <= max(1e-2 * rec["F"], 1e-13) and sum(S.steps_map.values()) == rec["steps"]
    print(f"D {D} k_c {rec['kc']}: |F| {F:.6e} (record {rec['F']:.6e}), steps {sum(S.steps_map.values())} "
          f"(record {rec['steps']}): {'the record system' if same else 'NOT the record system'}", flush=True)
    segs, om = segments(S, z)
    X, EM, KM, RM, XE, SC, SH, EA = [], [], [], [], [], [], [], []
    lab = []
    for (name, kind, xa, xb, steps, s0) in segs:
        xs, ss = record(S, s0, xa, xb, om, kind, steps)
        qs = [quantities(S, x, s, om, MUTATE) for x, s in zip(xs, ss)]
        e = np.array([[np.max(np.abs(v)) for v in qq] for qq in qs])
        Es = np.array([qq[0][0] for qq in qs])
        X.append(xs); EM.append(e[:, 0]); KM.append(e[:, 1]); RM.append(e[:, 2]); XE.append(e[:, 3]); SC.append(e[:, 4])
        SH.append(e[:, 5]); EA.append(Es); lab += [name] * len(xs)
        j = np.argmax(e[:, 0])
        print(f"  {name:11s} x {xs[0]:.4g} -> {xs[-1]:.4g}  steps {steps:5d}  max|E| {e[:, 0].max():.3e} (at x {xs[j]:.4g})"
              f"  max|K| {e[:, 1].max():.3e}  max|R| {e[:, 2].max():.3e}  max|xE_x| {e[:, 3].max():.3e}"
              f"  max|a_t/a| {e[:, 4].max():.3e}", flush=True)
    np.savez(outf, x=np.concatenate(X), E=np.concatenate(EM), K=np.concatenate(KM), R=np.concatenate(RM),
             xEx=np.concatenate(XE), atoa=np.concatenate(SC), RH=np.concatenate(SH), seg=np.array(lab),
             Etau=np.concatenate(EA, axis=0), F=F, n=S.n, L=S.L, Delta=float(z[-1]))
    print(f"saved {outf}")
    return 0


def diff(argv):
    A, B = np.load(argv[0]), np.load(argv[1])
    assert A["x"].shape == B["x"].shape and np.allclose(A["x"], B["x"], rtol=1e-12), "not the same x grid"
    dE = np.max(np.abs(A["Etau"] - B["Etau"]), axis=(1, 2)) if A["Etau"].ndim == 3 else np.max(np.abs(A["Etau"] - B["Etau"]), axis=1)
    x, seg = A["x"], A["seg"]
    print(f"{'segment':11s} {'x_start':>9s} {'x_end':>9s} {'max|E_A|':>10s} {'max|E_B|':>10s} {'max|dE|':>10s}")
    for nm in dict.fromkeys(seg):
        mk = seg == nm
        print(f"{nm:11s} {x[mk][0]:9.4g} {x[mk][-1]:9.4g} {A['E'][mk].max():10.3e} {B['E'][mk].max():10.3e} {dE[mk].max():10.3e}")
    return 0


def evalEK(S, z):
    """x, segment labels, E(tau) and K(tau) at every RK step end of every segment, for the state z."""
    segs, om = segments(S, z)
    X, EA, KA, lab = [], [], [], []
    for (name, kind, xa, xb, steps, s0) in segs:
        xs, ss = record(S, s0, xa, xb, om, kind, steps)
        qs = [quantities(S, x, s, om, "") for x, s in zip(xs, ss)]
        X.append(xs); EA.append(np.array([qq[0][0] for qq in qs])); KA.append(np.array([qq[1][0] for qq in qs]))
        lab += [name] * len(xs)
    return np.concatenate(X), np.array(lab), np.concatenate(EA, axis=0), np.concatenate(KA, axis=0)


def ranges(x, lab, dE, dK):
    """max over tau of |dE| per x range, at the segment ends, and max|dK|"""
    ae = np.max(np.abs(dE), axis=1)
    out = dict(E_centre=float(ae[lab == "centre-log"].max()), E_in=float(ae[(x < 0.16) & (lab != "centre-log")].max()),
               E_out=float(ae[(x >= 0.16) & (lab != "horizon")].max()), E_hor=float(ae[lab == "horizon"].max()),
               E_all=float(ae.max()), K=float(np.max(np.abs(dK))))
    return out


def unknown_parts(S):
    """(part, node) per unknown, as i1101_weakdir.unknown_labels: d, c0, node blocks, mS, aS, qS, Delta."""
    sizes, K, L = S.layout()
    names = [("d", -1), ("c0", -1)] + [("node%d.%s" % (i, f), i) for i in range(K) for f in ("p", "m", "a", "c", "q")] \
        + [("mS", K), ("aS", K), ("qS", K)]
    out = []
    for nm, sz in zip([n for n, _ in names], sizes):
        out += [nm] * sz
    out.append("Delta")
    assert len(out) == L
    return np.array(out)


def share(argv):
    a = [v for v in argv if not v.startswith("--")]
    recf, st, D, outf = a[0], a[1], float(a[2]), a[3]
    o = opts(argv)
    eps = float(o.get("eps", "1e-6"))
    S, z, rec = build(recf, st, D, o.get("map"))
    with np.errstate(all="ignore"):
        F, J = S.jacobian(z)
    print(f"|F| {np.linalg.norm(F):.6e} (record {rec['F']:.6e}) J {J.shape}", flush=True)
    U, s, Vt = np.linalg.svd(J)
    L = len(s)
    rs = s / s[0]
    nnull, nweak = int(np.sum(rs < 1e-11)), int(np.sum((rs >= 1e-11) & (rs < 1e-5)))
    print(f"s_max {s[0]:.6e}; null {nnull}, weak {nweak}, strong {L - nnull - nweak}", flush=True)
    res = dict(F=float(np.linalg.norm(F)), s_max=float(s[0]), nnull=nnull, nweak=nweak, eps=eps, vectors=[])
    if "other" in o:
        dz = np.load(o["other"]) - z
        c = Vt @ dz
        bn, bw = np.arange(L - nnull, L), np.arange(L - nnull - nweak, L - nnull)
        bs = np.arange(0, L - nnull - nweak)
        res["other_bands"] = dict(dz=float(np.linalg.norm(dz)), null=float(np.linalg.norm(c[bn])),
                                  weak=float(np.linalg.norm(c[bw])), strong=float(np.linalg.norm(c[bs])),
                                  weak_coords=[float(v) for v in c[bw]])
        print("other - this: |dz| %.3e null %.3e weak %.3e strong %.3e" % (res["other_bands"]["dz"], res["other_bands"]["null"],
              res["other_bands"]["weak"], res["other_bands"]["strong"]), flush=True)
    rng = np.random.default_rng(1127)
    vecs = []                                       # (label, vector, s/s_max)
    for j in range(min(4, nnull)):                  # the 4 largest-s null vectors
        i = L - nnull + j
        vecs.append((f"null[{L - 1 - i}]", Vt[i], rs[i]))
    for i in range(L - nnull - nweak, L - nnull):   # every weak vector
        vecs.append((f"weak[{L - 1 - i}]", Vt[i], rs[i]))
    sb = np.arange(0, L - nnull - nweak)
    for k in range(3):
        w = rng.standard_normal(len(sb)); w /= np.linalg.norm(w); v = Vt[sb].T @ w
        vecs.append((f"strong-random{k}", v, float(np.linalg.norm(J @ v))/s[0]))
    for k in range(3):
        v = rng.standard_normal(L); v /= np.linalg.norm(v)
        vecs.append((f"random{k}", v, float(np.linalg.norm(J @ v)) / s[0]))
    parts = unknown_parts(S)
    for nm in ("aS", "mS", "qS", "d"):
        v = (parts == nm).astype(float); v /= np.linalg.norm(v)
        vecs.append((f"seed-{nm}", v, float(np.linalg.norm(J @ v)) / s[0]))
    x0, lab0, E0, K0 = evalEK(S, z)
    print(f"base: max|E| {np.max(np.abs(E0)):.3e} max|K| {np.max(np.abs(K0)):.3e}", flush=True)
    print(f"{'vector':16s} {'|Jv|/smax':>10s} {'E_centre':>9s} {'E_in':>9s} {'E_out':>9s} {'E_hor':>9s} {'E_all':>9s} {'K':>9s}   (per unit |dz|)", flush=True)
    for (nm, v, rv) in vecs:
        _, _, Ep, Kp = evalEK(S, z + eps * v)
        _, _, Em, Km = evalEK(S, z - eps * v)
        r = ranges(x0, lab0, (Ep - Em) / (2 * eps), (Kp - Km) / (2 * eps))
        r.update(label=nm, jv=float(rv))
        res["vectors"].append(r)
        print(f"{nm:16s} {rv:10.2e} {r['E_centre']:9.2e} {r['E_in']:9.2e} {r['E_out']:9.2e} {r['E_hor']:9.2e} {r['E_all']:9.2e} {r['K']:9.2e}", flush=True)
    json.dump(res, open(outf, "w"), indent=1)
    np.savez(outf.replace(".json", "_svd.npz"), s=s, Vt_tail=Vt[L - 64:], z=z)
    print(f"saved {outf}")
    return 0


def planted(argv):
    a = [v for v in argv if not v.startswith("--")]
    recf, st, D, outf = a[0], a[1], float(a[2]), a[3]
    o = opts(argv)
    eps = float(o.get("eps", "1e-5"))
    S, z, rec = build(recf, st, D, o.get("map"))
    parts = unknown_parts(S)
    n, L = S.n, S.L
    out = []
    print(f"planted seeds, eps {eps}, mutate '{MUTATE}': segment, max|E| start -> end (ratio), identity bounds on the ratio,"
          f" max|K|, max|R|/max|xE_x|", flush=True)
    for nm in ("aS", "node2.a", "node6.a", "node10.a"):
        v = (parts == nm).astype(float); v /= np.linalg.norm(v)
        zz = z + eps * v
        segs, om = segments(S, zz)
        sel = {"aS": ["horizon"], "node2.a": ["node2"], "node6.a": ["node6"], "node10.a": ["node10"]}[nm]
        for (name, kind, xa, xb, steps, s0) in segs:
            if name not in sel:
                continue
            xs, ss = record(S, s0, xa, xb, om, kind, steps)
            q_ = [quantities(S, x, s, om, MUTATE) for x, s in zip(xs, ss)]
            Em = np.array([np.max(np.abs(r[0])) for r in q_]); Km = np.array([np.max(np.abs(r[1])) for r in q_])
            Rm = np.array([np.max(np.abs(r[2])) for r in q_]); XE = np.array([np.max(np.abs(r[3])) for r in q_])
            rate = np.array([(n - 1 - 2 * L * s_[4] ** 2) * s_[2] ** 2 for s_ in ss])   # (steps, 1, N)
            rmax, rmin = rate.max(axis=(1, 2)), rate.min(axis=(1, 2))
            lx = np.log(np.abs(xs))
            dl = np.diff(lx)                       # negative for the inward horizon segment
            bound = lambda r: float(np.sum(0.5 * (r[1:] + r[:-1]) * dl))
            # E(x_end)/E(x_start) = exp(-int rate dlnx) between exp(-int rmax) and exp(-int rmin) for dlnx > 0 or reversed
            lo, hi = sorted([np.exp(-bound(rmax)), np.exp(-bound(rmin))])
            ratio = float(Em[-1] / Em[0])
            r = dict(seed=nm, segment=name, E_start=float(Em[0]), E_end=float(Em[-1]), ratio=ratio, bound_lo=float(lo),
                     bound_hi=float(hi), K=float(Km.max()), R_over_xEx=float(Rm.max() / XE.max()), mutate=MUTATE)
            out.append(r)
            print(f"  {nm:9s} {name:8s} E {Em[0]:.3e} -> {Em[-1]:.3e} ({ratio:.4g})  bounds [{lo:.4g}, {hi:.4g}]"
                  f"  K {Km.max():.2e}  R/xEx {r['R_over_xEx']:.2e}", flush=True)
    json.dump(out, open(outf, "w"), indent=1)
    return 0


def epscheck(argv):
    a = [v for v in argv if not v.startswith("--")]
    recf, st, D, svdf = a[0], a[1], float(a[2]), a[3]
    o = opts(argv)
    S, z, rec = build(recf, st, D, o.get("map"))
    d = np.load(svdf)
    Vt, zs = d["Vt_tail"], d["z"]
    assert np.allclose(zs, z)
    x0, lab0, E0, K0 = evalEK(S, z)
    print(f"{'from smallest':>13s} {'eps':>7s} {'E_centre':>9s} {'E_in':>9s} {'E_out':>9s} {'E_hor':>9s} {'K':>9s}", flush=True)
    for j in (0, 49, 50, 51, 52, 53, 54, 55):    # index from the smallest singular value
        v = Vt[-1 - j]
        rows = []
        for eps in (1e-7, 1e-6, 1e-5):
            _, _, Ep, Kp = evalEK(S, z + eps * v)
            _, _, Em, Km = evalEK(S, z - eps * v)
            r = ranges(x0, lab0, (Ep - Em) / (2 * eps), (Kp - Km) / (2 * eps)); rows.append(r)
            print(f"{j:13d} {eps:7.0e} {r['E_centre']:9.2e} {r['E_in']:9.2e} {r['E_out']:9.2e} {r['E_hor']:9.2e} {r['K']:9.2e}", flush=True)
    return 0


def weights(argv):
    a = [v for v in argv if not v.startswith("--")]
    recf, st, D, svdf = a[0], a[1], float(a[2]), a[3]
    o = opts(argv)
    S, z, rec = build(recf, st, D, o.get("map"))
    parts = unknown_parts(S)
    grp = np.array([("node-a" if q.endswith(".a") else "node-pmcq" if q.startswith("node") else q) for q in parts])
    d = np.load(svdf)
    Vt = d["Vt_tail"]
    names = ["d", "c0", "node-a", "node-pmcq", "mS", "aS", "qS", "Delta"]
    print(f"{'from smallest':>13s} " + " ".join(f"{k:>9s}" for k in names), flush=True)
    for j in (48, 49, 50, 51, 52, 53, 54, 55):
        v = Vt[-1 - j]
        print(f"{j:13d} " + " ".join(f"{float(np.sum(v[grp == k] ** 2)):9.2e}" for k in names), flush=True)
    return 0


def tail(argv):
    a = [v for v in argv if not v.startswith("--")]
    recf, st, D, svdf, outf = a[0], a[1], float(a[2]), a[3], a[4]
    o = opts(argv)
    epss = [float(v) for v in o.get("epss", "1e-7,1e-6,1e-5").split(",")]
    S, z, rec = build(recf, st, D, o.get("map"))
    d = np.load(svdf)
    sv, Vt = d["s"], d["Vt_tail"]
    L, T = len(sv), Vt.shape[0]
    assert L == len(z), (L, len(z))
    rs = sv / sv[0]
    nnull, nweak = int(np.sum(rs < 1e-11)), int(np.sum((rs >= 1e-11) & (rs < 1e-5)))
    assert T >= nnull + nweak + 8, (T, nnull, nweak)
    row = lambda j: Vt[T - 1 - j]                       # j counts from the smallest s
    parts = unknown_parts(S)
    grp = np.array([("node-a" if q.endswith(".a") else "node-pmcq" if q.startswith("node") else q) for q in parts])
    names = ["d", "c0", "node-a", "node-pmcq", "mS", "aS", "qS", "Delta"]
    rng = np.random.default_rng(1127)
    vecs = []                                           # (label, vector, band, which eps)
    for j in (nnull - 1, nnull - 2, nnull - 3, nnull - 4, nnull // 2, 0):
        vecs.append((f"null[{j}]", row(j), "null", "all"))
    for j in range(nnull, nnull + nweak):
        vecs.append((f"weak[{j}]", row(j), "weak", "all"))
    ns = T - nnull - nweak
    w = rng.standard_normal(ns); w /= np.linalg.norm(w)
    vecs.append(("strong-near", sum(w[i] * row(nnull + nweak + i) for i in range(ns)), "strong", "all"))
    for k in range(3):
        v = rng.standard_normal(L); v /= np.linalg.norm(v)
        vecs.append((f"random{k}", v, "random", "mid"))
    for nm in ("aS", "mS", "qS", "d", "node2.a", "node6.a", "node10.a"):
        v = (parts == nm).astype(float); v /= np.linalg.norm(v)
        vecs.append((f"seed-{nm}", v, "seed", "mid"))
    print(f"L {L}: s_max {sv[0]:.6e}, null {nnull}, weak {nweak}; tail rows {T}", flush=True)
    print("squared weights of the band vectors on the unknown groups (index from the smallest):", flush=True)
    print(f"{'vector':14s} " + " ".join(f"{k:>9s}" for k in names), flush=True)
    for (nm, v, band, _) in vecs:
        if band in ("null", "weak", "strong"):
            print(f"{nm:14s} " + " ".join(f"{float(np.sum(v[grp == k] ** 2)):9.2e}" for k in names), flush=True)
    x0, lab0, E0, K0 = evalEK(S, z)
    print(f"base: max|E| {np.max(np.abs(E0)):.3e} max|K| {np.max(np.abs(K0)):.3e}", flush=True)
    mid = epss[len(epss) // 2]
    res = dict(L=L, nnull=nnull, nweak=nweak, epss=epss, mid=mid, vectors=[])
    print(f"{'vector':14s} {'eps':>6s} {'E_centre':>9s} {'E_in':>9s} {'E_out':>9s} {'E_hor':>9s} {'K':>9s}   (per unit |dz|)", flush=True)
    for (nm, v, band, which) in vecs:
        for eps in (epss if which == "all" else [mid]):
            _, _, Ep, Kp = evalEK(S, z + eps * v)
            _, _, Em, Km = evalEK(S, z - eps * v)
            r = ranges(x0, lab0, (Ep - Em) / (2 * eps), (Kp - Km) / (2 * eps))
            r.update(label=nm, band=band, eps=eps)
            res["vectors"].append(r)
            print(f"{nm:14s} {eps:6.0e} {r['E_centre']:9.2e} {r['E_in']:9.2e} {r['E_out']:9.2e} {r['E_hor']:9.2e} {r['K']:9.2e}", flush=True)
    sd = {r["label"]: r for r in res["vectors"] if r["band"] == "seed"}
    pick = dict(E_in="seed-node2.a", E_out="seed-node6.a", E_hor="seed-aS")
    ctrl = True
    for rng_, lab in pick.items():
        ok = sd[lab][rng_] >= 1e2 and sd[lab][rng_] >= 1e2 * sd[lab]["K"]
        ctrl = ctrl and ok
        print(f"control: {lab} {rng_} {sd[lab][rng_]:.3e}, K {sd[lab]['K']:.3e}: {'ok' if ok else 'FAIL'}")
    print(f"{'vector':14s} {'rho_in':>9s} {'rho_out':>9s} {'rho_hor':>9s}  verdict (eps {mid:.0e})")
    for r in res["vectors"]:
        if r["eps"] != mid or r["band"] not in ("null", "weak", "strong"):
            continue
        rho = [r[k] / sd[pick[k]][k] for k in ("E_in", "E_out", "E_hor")]
        r["rho"] = rho
        r["verdict"] = "BAD" if max(rho) >= 1e-2 else "WATCH" if max(rho) >= 1e-4 else "OK"
        print(f"{r['label']:14s} {rho[0]:9.2e} {rho[1]:9.2e} {rho[2]:9.2e}  {r['verdict']}")
    res["control_ok"] = bool(ctrl)
    json.dump(res, open(outf, "w"), indent=1)
    return 0 if ctrl else 1


if __name__ == "__main__":
    cmd = sys.argv[1]
    sys.exit(dict(profile=profile, diff=diff, share=share, planted=planted, epscheck=epscheck, weights=weights, tail=tail)[cmd](sys.argv[2:]))
