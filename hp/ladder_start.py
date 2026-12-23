#!/usr/bin/env python3
"""A form-S start for one more echoing solution at a D where others are solved (#1326).

    python3 ladder_start.py GUESS.npz --D=200 --solved=IN1.json:STATE1.npz,IN2.json:STATE2.npz[,...] --target=IN.json
            [--ref=STATE.npz] [--deg=N] [--mutate=order]
    python3 ladder_start.py direct GUESS.npz --states=S1.npz,S2.npz,... --A=2.71924,3.66854,...,TARGET [--ref=STATE.npz] [--mutate=order]
            [--fix=SOLVED.npz,GUESS.npz] [--D=D]
    python3 ladder_start.py extrapolate OUT.json --from=IN2.json,IN3.json,IN4.json --A2=29.60 [--check=IN.json]

IN*.json are second_seed.py's `inputs`: a zero of the D = infinity selection rule with its harmonics F_nu. The solutions
have A = 2.72, 3.67, 4.36, 4.94, ..., and at one D their fields change smoothly with A. The start is the target's own D =
infinity field at D plus the correction (solved state minus that solution's D = infinity field, both in form_s.scale_s's
variables), carried to the target's A by the polynomial in A^2 through the solved ones (degree --deg, all of them by
default). No 1/n term of the D = infinity side is used. --ref prints the distance from a solved state of the target.
--mutate=order gives each correction to the wrong solution, and the distance must grow.

direct needs no D = infinity field of the target, only its amplitude A there: each scaled unknown at D is the polynomial in A^2
through the solved states. --fix adds the target's solved state minus its guess at another D, in the scaled unknowns. S1 can be
several states of one solution joined by +: it is then their polynomial in 1/n at --D. TARGET = fit takes the A at which the guess
is nearest to --ref, a solved state of the target.

extrapolate writes the inputs of a zero that has not been computed: F_nu/F_1^nu as the polynomial in A^2 through the
given ones, at A^2 = --A2, and Delta0 the same way. --check compares with a computed one.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402


def weights(xs, x):
    return [float(np.prod([(x - b) / (a - b) for b in xs if b != a])) for a in xs]


def base(js, D_str, M, nodes, sign):
    """the D = infinity field of one zero at D, without its 1/n terms"""
    import nnlo_seed as NS
    F = np.array([complex(*v) for v in js["F"]])
    Dl = mp.mpf(js["Delta0"])
    zh, zl = NS.fields_to_s(NS.nnlo_fields(D_str, M, nodes, F, np.zeros((1, len(F)), complex), {1: 0}, Dl), nodes, Dl, sign)[:2]
    return np.asarray(zh) + np.asarray(zl)


def harm(z, M, n):
    p = z[:M] * np.sqrt(n)
    th = np.pi * np.arange(M) / M
    return {k: 2 / M * complex(p @ np.cos(k * th), p @ np.sin(k * th)) for k in (1, 3, 5, 7, 9)}


def start(out, o):
    import nnlo_seed as NS
    from form_s import resample_s, scale_s, unscale_s
    from octo_corrector import load_o, save_o
    D, n = o["D"], float(o["D"]) - 2
    sts = []
    for item in o["solved"].split(","):
        a, b = item.split(":")
        z, m = load_o(b)
        if abs(float(m["D"]) - float(D)) > 1e-9:
            raise SystemExit(f"{b} is at D {m['D']}")
        if int(m["M"]) != 32:
            z, m = resample_s(z, int(m["M"]), 32, len(m["nodes"])), dict(m, M=32)
        sts.append((json.load(open(a)), np.asarray(z[0]) + np.asarray(z[1]), m))
    M, nodes = int(sts[0][2]["M"]), list(sts[0][2]["nodes"])
    for _, _, m in sts:
        if int(m["M"]) != M or list(m["nodes"]) != nodes:
            raise SystemExit("the states have different layouts: " + str(m["nodes"]) + " against " + str(nodes))
    tgt = json.load(open(o["target"]))
    K = len(nodes)
    cor = [scale_s(z, D, M, K) - scale_s(base(js, D, M, nodes, NS.state_sign(z, M)), D, M, K) for js, z, _ in sts]
    if o.get("mutate") == "order":
        cor = cor[::-1]
    keep = int(o.get("deg", len(sts) - 1)) + 1
    xs = [js["A"] ** 2 for js, _, _ in sts][-keep:]
    w = weights(xs, tgt["A"] ** 2)
    sign = NS.state_sign(sts[-1][1], M)
    y = scale_s(base(tgt, D, M, nodes, sign), D, M, K) + sum(wi * c for wi, c in zip(w, cor[-keep:]))
    z = unscale_s(y, D, M, K)
    h = harm(z, M, n)
    print(f"D {D}, target A_inf {tgt['A']:.5f}, weights {[round(v, 3) for v in w]}: Delta {z[-1]:.6f}, first harmonic {abs(h[1]):.5f}, "
          + " ".join(f"h{k}/h1 {abs(h[k] / h[1]):.4f}" for k in (3, 5, 7)))
    # the phase row asks for no sine part of p1's harmonic 1; the starts carry it to first order already
    print(f"  phase of harmonic 1: {np.angle(h[1]):+.2e}")
    if "ref" in o:
        r = load_o(o["ref"])[0]
        r = np.asarray(r[0]) + np.asarray(r[1])
        hr = harm(r, M, n)
        dy = scale_s(z, D, M, K) - scale_s(r, D, M, K)
        yb = scale_s(base(tgt, D, M, nodes, sign), D, M, K) - scale_s(r, D, M, K)
        print(f"  solved: Delta {r[-1]:.6f}, first harmonic {abs(hr[1]):.5f}, " + " ".join(f"h{k}/h1 {abs(hr[k] / hr[1]):.4f}" for k in (3, 5, 7)))
        print(f"  start minus solved: Delta {z[-1] - r[-1]:+.2e}, first harmonic {abs(h[1]) - abs(hr[1]):+.2e}, largest unknown "
              f"{np.abs(dy[:-1]).max():.2e}; the bare D = infinity field: Delta {yb[-1]:+.2e}, largest unknown {np.abs(yb[:-1]).max():.2e}")
    m = dict(sts[-1][2])
    for k in ("F", "solved", "held", "delta_gain", "delta_bound_first_order", "disc", "ham_check"):
        m.pop(k, None)
    m.update(source="ladder_start.py", solved=False)
    save_o(out, [z] + [np.zeros_like(z)] * 7, m)


def extrapolate(out, o):
    js = [json.load(open(p)) for p in o["from"].split(",")]
    xs, x = [j["A"] ** 2 for j in js], float(o["A2"])
    w = weights(xs, x)
    A = float(np.sqrt(x))
    q = [np.array([complex(*v) for v in j["F"]]) / j["A"] ** np.array(j["nus"], float) for j in js]
    F = sum(wi * v for wi, v in zip(w, q)) * A ** np.array(js[0]["nus"], float)
    F[0] = -0.5j * A
    D0 = 1 / sum(wi / j["Delta0"] for wi, j in zip(w, js))
    print(f"A {A:.5f}: Delta0 {D0:.6f}, " + " ".join(f"F{nu} {f:.4f}" for nu, f in zip(js[0]["nus"][1:4], F[1:4])))
    if "check" in o:
        c = json.load(open(o["check"]))
        Fc = np.array([complex(*v) for v in c["F"]])
        print(f"  computed: A {c['A']:.5f} Delta0 {c['Delta0']:.6f}, " + " ".join(f"F{nu} {f:.4f}" for nu, f in zip(c["nus"][1:4], Fc[1:4]))
              + "; relative error " + " ".join(f"F{nu} {abs(a / b - 1):.1%}" for nu, a, b in zip(c["nus"][1:4], F[1:4], Fc[1:4])))
    json.dump(dict(which="extrapolated", A=A, w=js[0]["Delta0"] * js[0]["w"] / D0, Delta0=D0, Delta1=0.0, nus=js[0]["nus"],
                   F=[[f.real, f.imag] for f in F], K1=[[0.0, 0.0]] * len(F), source=o), open(out, "w"), indent=1)


def direct(out, o):
    """the next solution's state at one D from the solved ones there: each scaled unknown as the polynomial in A^2 (at D = infinity)"""
    from form_s import resample_s, scale_s, unscale_s
    from octo_corrector import load_o, save_o
    from second_walk import plain
    As = o["A"].split(",")
    x, xs = float(As[-1]) ** 2 if As[-1] != "fit" else None, [float(v) ** 2 for v in As[:-1]]
    ys = []
    for p in o["states"].split(","):
        sts = [load_o(q) for q in p.split("+")]
        z, m = sts[0]
        K = len(m["nodes"])
        if len(sts) > 1:
            sts = [(a if int(b["M"]) == 32 else resample_s(a, int(b["M"]), 32, K), dict(b, M=32)) for a, b in sts]
            z, m = plain(sts, o["D"], 32, K), dict(sts[0][1], D=float(o["D"]), D_str=o["D"])
        if int(m["M"]) != 32:
            z, m = resample_s(z, int(m["M"]), 32, K), dict(m, M=32)
        ys.append((scale_s(z[0], float(m["D"]), 32, K), m))
    if len({(float(m["D"]), tuple(m["nodes"])) for _, m in ys}) != 1:
        raise SystemExit("STOP: the states are not on one D and one set of nodes")
    if o.get("mutate") == "order":
        ys = ys[::-1]
    m = ys[-1][1]
    D = float(m["D"])
    at = lambda x: [np.prod([(x - b) / (a - b) for b in xs if b != a]) for a in xs]                         # noqa: E731
    if x is None:
        from scipy.optimize import minimize_scalar
        zr, mr = load_o(o["ref"])
        yr = scale_s(zr[0], D, 32, len(mr["nodes"]))
        far = lambda x: float(np.linalg.norm(sum(c * v for c, (v, _) in zip(at(x), ys)) - yr) / np.linalg.norm(yr))   # noqa: E731
        got = minimize_scalar(far, bounds=(xs[-1] + 3.0, xs[-1] + 8.0), method="bounded", options=dict(xatol=1e-7))
        x = got.x
        print(f"D {D:g}: the solved state fits A = {np.sqrt(x):.5f} (A^2 {x - xs[-1]:.4f} above the last), relative misfit {got.fun:.1e}")
    w = at(x)
    y = sum(c * v for c, (v, _) in zip(w, ys))
    if "fix" in o:
        (zs, ms), (zd, _) = (load_o(p) for p in o["fix"].split(","))
        y = y + scale_s(zs[0], float(ms["D"]), 32, len(ms["nodes"])) - scale_s(zd[0], float(ms["D"]), 32, len(ms["nodes"]))
    th = np.pi * np.arange(32) / 32
    h = lambda v: [2 / 32 * v[:32] @ np.cos(k * th) for k in (1, 3, 5, 7)]                                  # noqa: E731
    print(f"D {D:g}, weights {[round(float(c), 3) for c in w]}: Delta {y[-1]:.6f}, harmonics 1, 3, 5, 7 " + " ".join(f"{v:.4f}" for v in h(y)))
    if "ref" in o:
        zr, mr = load_o(o["ref"])
        d = y - scale_s(zr[0], D, 32, len(mr["nodes"]))
        print(f"  against {os.path.basename(o['ref'])}: Delta {d[-1]:+.2e}, harmonics " + " ".join(f"{v:+.1e}" for v in h(d)) + f", largest {np.abs(d).max():.1e}")
    save_o(out, [unscale_s(y, D, 32, len(m["nodes"]))] + [np.zeros(len(y))] * 7, dict(m, solved=False, source="ladder_start.py direct"))


if __name__ == "__main__":
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    {"extrapolate": lambda: extrapolate(pos[1], opt), "direct": lambda: direct(pos[1], opt)}.get(pos[0], lambda: start(pos[0], opt))()
