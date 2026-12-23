#!/usr/bin/env python3
"""A form-S start built from D = infinity data alone, for the known solution (the control) and for the second zero of S_1.

Inputs of one solution ("known" or "second"):
- (A, omega/omega_inf), S_1's zero: known 2.71918, 1.0000; second 3.66853, 1.09884 (#203: +-1e-4 each, a spread over approximants);
- F_nu, nu = 1, 3, ..., 31: the amplitude expansion's tuned harmonics (solver/inner_amp) at that zero, quadratic in omega between nodes;
- K_1 for nu <= 5 and omega_1: the first-order selection of the M = 5 inner model (solver/inner_pert/first_order_hier.py), and for nu >= 7
  K_1,nu/F_nu extrapolated as a quadratic in nu, which gives the known solution's fitted K_1,7 to 2% (`inputs` prints it);
- Delta(n) = Delta* + Delta_1/n.
The fields are nnlo_seed.py's corrected NNLO with beta~ = sqrt(2 (1 + 1/n)) (F + K_1/(2n)).

    python3 second_seed.py inputs OUT.json --which=known|second --fo=FIRST_ORDER.json --sig=W:FILE[,W:FILE,W:FILE] [--shift=DA,DW]
    python3 second_seed.py inputs OUT.json --which=NAME --zero=SLOPE.json
    python3 second_seed.py seed IN.json GUESS.npz --D=8000 --layout=STATE.npz [--ks=N] [--threads=4] [--ref=STATE.npz]
                                                                               [--mutate=k1]

--zero takes everything from one run of solver/inner_pert/first_order_mp.py `point` at a zero of the M-harmonic selection
rule: (A, omega/omega_inf) and F_nu up to nu = M from its p, omega_1 and K_1,nu from its dx. F_nu past M goes on by the
last ratio F_M/F_(M-2), and K_1,nu/F_nu by the quadratic in nu through its last three values. The amplitude series of
--sig is not needed. --ref=IN.json compares with another inputs file: exit 1 if an F_nu is off by more than 2% or a
K_1,nu by more than 15% at nu <= 7 (--mutate=phase turns the harmonics' cosine parts around and must fail).

--shift moves the control's zero by relative amounts, to give it the second zero's uncertainty. seed writes the state that
`form_s_lastnode.py solvestate --state` and `form_s.py jump --states_s` read; --ref prints the distance from a solved state;
--mutate=k1 drops K_1, and the distance from --ref must then grow by more than 5 times (exit 1 if it does not).
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "solver", "inner_pert"))
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

DINF = mp.mpf("1.6438937454")
ZERO = dict(known=(2.71918, 1.0), second=(3.66853, 1.09884))
NUS = list(range(1, 32, 2))


def harmonics(path, A):
    """F_nu(A) from a sigF file's f[k_nu], nu >= 3"""
    f = json.load(open(path))["f"]
    out = {nu: 0j for nu in NUS}
    for key, (re, im) in f.items():
        k, nu = map(int, key.split("_"))
        if nu in out and nu > 1:
            out[nu] += complex(float(re), float(im)) * A ** k
    out[1] = -0.5j * A
    return out


def lagrange(ws, vs, w):
    return sum(v * math.prod((w - b) / (a - b) for b in ws if b != a) for a, v in zip(ws, vs))


def k1_all(F, dx):
    """K_1,nu: 2 x the first-order profile change of (A, w, B3, C3, B5, C5), and past nu = 5 the quadratic in nu of K_1,nu/F_nu"""
    K = {1: -1j * dx[0], 3: dx[3] - 1j * dx[2], 5: dx[5] - 1j * dx[4]}
    q = [K[nu] / F[nu] for nu in (1, 3, 5)]
    for nu in NUS[3:]:
        K[nu] = F[nu] * lagrange([1, 3, 5], q, nu)
    return K


def from_zero(path, turn=1):
    """(A, omega/omega_inf, F, K_1, Delta_1) of an M-harmonic zero from first_order_mp.py's record"""
    d = json.load(open(path))
    if d.get("mutate"):
        raise SystemExit(f"{path} is a mutated run")
    M, p, dx = d["M"], [float(v) for v in d["p"]], [float(v) for v in d["dx"]]
    F, K = {1: -0.5j * p[0]}, {1: -1j * dx[0]}
    for i, nu in enumerate(range(3, M + 1, 2)):
        F[nu] = (turn * p[2 * i + 3] - 1j * p[2 * i + 2]) / 2
        K[nu] = turn * dx[2 * i + 3] - 1j * dx[2 * i + 2]
    known = sorted(F)
    ratio = F[M] / F[M - 2]
    last = known[-3:]
    q = [K[nu] / F[nu] for nu in last]
    for nu in range(M + 2, NUS[-1] + 1, 2):
        F[nu] = F[nu - 2] * ratio
        K[nu] = F[nu] * lagrange(last, q, nu)
    return p[0], p[1], F, K, float(d["delta1"])


def cmd_inputs(out, o):
    if "zero" in o:
        A, w, F, K, D1 = from_zero(o["zero"], -1 if o.get("mutate") == "phase" else 1)
        D0 = float(DINF) / w
        print(f"{o['which']}: A {A:.6f}, omega/omega_inf {w:.6f}, Delta* {D0:.8f}, Delta_1 {D1:.5f}")
        for nu in NUS[:8]:
            print(f"  nu {nu:2d}: F {F[nu]:.4e}  K_1 {K[nu]:.4e}  K_1/F {K[nu] / F[nu]:.3f}")
        ok = True
        if "ref" in o:
            r = json.load(open(o["ref"]))
            for i, nu in enumerate(NUS[:8]):
                f, k = complex(*r["F"][i]), complex(*r["K1"][i])
                ok &= nu > 7 or (abs(F[nu] / f - 1) < 0.02 and abs(K[nu] / k - 1) < 0.15)
                print(f"  against {os.path.basename(o['ref'])}, nu {nu:2d}: F off by {abs(F[nu] - f):.1e} ({abs(F[nu] / f - 1):.1%}), "
                      f"K_1 by {abs(K[nu] - k):.1e} ({abs(K[nu] / k - 1):.1%})")
            print(f"  Delta* off by {D0 - r['Delta0']:+.2e}, Delta_1 by {D1 - r['Delta1']:+.3f}")
            print("  harmonics 1 to 7 within 2% in F and 15% in K_1: " + ("yes" if ok else "NO"))
        json.dump(dict(which=o["which"], A=A, w=w, Delta0=D0, Delta1=D1, nus=NUS, F=[[F[v].real, F[v].imag] for v in NUS],
                       K1=[[K[v].real, K[v].imag] for v in NUS], source=o), open(out, "w"), indent=1)
        return 0 if ok else 1
    A, w = ZERO[o["which"]]
    da, dw = (float(v) for v in o.get("shift", "0,0").split(","))
    A, w = A * (1 + da), w * (1 + dw)
    nodes = [(float(s.split(":", 1)[0]), s.split(":", 1)[1]) for s in o["sig"].split(",")]
    Fs = [harmonics(p, A) for _, p in nodes]
    F = {nu: lagrange([a for a, _ in nodes], [f[nu] for f in Fs], w) for nu in NUS}
    fo = json.load(open(o["fo"]))
    K = k1_all(F, fo["dx"])
    D0 = float(DINF) / w
    D1 = -D0 * fo["dx"][1] / w
    print(f"{o['which']}: A {A:.6f}, omega/omega_inf {w:.6f}, Delta* {D0:.8f}, Delta_1 {D1:.5f} (first order at x {fo['x']})")
    cf = json.load(open(os.path.join(HERE, "..", "solver", "inner_pert", "data", "closed_form_K.json")))["harmonics"]
    for h in cf[:6]:
        nu = h["nu"]
        print(f"  nu {nu:2d}: F {F[nu]:.4e}  K_1 {K[nu]:.4e}" + (f"   fitted from states: F {complex(*h['F']):.4e}  K_1 "
              f"{complex(*h['K1']):.4e}, off by {abs(K[nu] / complex(*h['K1']) - 1):.1%}" if o["which"] == "known" else ""))
    json.dump(dict(which=o["which"], A=A, w=w, Delta0=D0, Delta1=D1, nus=NUS, F=[[F[v].real, F[v].imag] for v in NUS],
                   K1=[[K[v].real, K[v].imag] for v in NUS], source=o), open(out, "w"), indent=1)


def cmd_seed(inp, out, o):
    import nnlo_seed as NS
    from form_s import blocks_s
    from octo_corrector import load_o, save_o
    js = json.load(open(inp))
    F = np.array([complex(*v) for v in js["F"]])
    a = np.array([[complex(*v) / 2 for v in js["K1"]]])
    if [int(v) for v in NS.CF.nus()] != js["nus"]:
        raise SystemExit("the harmonics of nnlo_closed_form.py are not this file's")
    D_str, thr = o["D"], int(o.get("threads", 4))
    n = float(D_str) - 2
    zl, meta = load_o(o["layout"])
    M, nodes = int(meta["M"]), list(meta["nodes"])
    if abs(float(meta["D"]) - float(D_str)) > 1e-9 or M != 32:
        raise SystemExit("the layout state must be at this D with M = 32")
    ks = int(o.get("ks", meta["ks"]))
    Dl = mp.mpf(js["Delta0"]) + mp.mpf(js["Delta1"]) / n
    sign = NS.state_sign(np.asarray(zl[0]), M)

    def build(scale):
        fl = NS.nnlo_fields(D_str, M, nodes, F, a, scale, Dl)
        return NS.fields_to_s(fl, nodes, Dl, sign)[:2]
    zh, zlo = build({1: 0 if o.get("mutate") == "k1" else 1})
    segs = NS.plan_segs(zh, D_str, meta, nodes, ks, thr)
    s = NS.solver_for(dict(meta, kfreeze=3), D_str, thr, ks=ks, segs=segs)
    nF, v = NS.max_F(s, zh, zlo)
    # the held rows of harmonics 5-13 see the seed's own values, so their part of p1's match is not a residual
    b = blocks_s([v, np.zeros_like(v)], M, len(nodes))
    print(f"{js['which']} at D {D_str}: Delta {mp.nstr(Dl, 14)}, x_l {nodes[-1]:.8f}, ks {ks}, a {meta.get('hmob')}, "
          f"{sum(len(g) - 1 for g in segs)} Taylor steps; max |F| per block (kfreeze 3, no held offset) " + " ".join(f"{q:.1e}" for q in b))
    m = {k: meta[k] for k in ("D", "D_str", "M", "nodes", "kt", "kc", "form", "hmob", "plan_tol") if k in meta}
    m.update(ks=ks, kfreeze=3, parts=8, segs=segs, deg=0, held="5-13 at the seed's values", source=f"second_seed.py {js['which']}",
             seed=js)
    save_o(out, [zh, zlo] + [np.zeros_like(zh) for _ in range(6)], m)
    print(f"saved {out}")
    if "ref" in o:
        zr, mr = load_o(o["ref"])
        r = np.asarray(zr[0]) + np.asarray(zr[1])
        if list(mr["nodes"]) != nodes or int(mr["M"]) != M:
            raise SystemExit("--ref has another layout")
        full, _ = build({1: 1})
        none, _ = build({1: 0})
        d1, d0 = (NS.summary_dist(NS.dist(z, r, M, len(nodes))) for z in (full, none))
        for name, d in (("with K_1", d1), ("without K_1", d0)):
            print(f"  distance from the solved state {name}: " + "  ".join(f"{k} {x:.1e}" for k, x in d.items()))
        ok = (d0 if o.get("mutate") == "k1" else d1)["p1"] * 5 < d0["p1"]
        print("  K_1 cuts p1's distance more than 5 times: " + ("yes" if ok else "NO"))
        return 0 if ok else 1
    return 0


if __name__ == "__main__":
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    if pos[0] == "inputs":
        sys.exit(cmd_inputs(pos[1], opt))
    else:
        sys.exit(cmd_seed(pos[1], pos[2], opt))
