#!/usr/bin/env python3
"""aim_three_d4.py: where a collapse goes that starts next to solution 3 at D = 4, strength and aim tuned together (#1331;
notes/AIM_THREE_D4.md).  The collapse, the aim and the bisection are aim_tune.py's with aim_tune_d4.py's constants.  This file makes the
state of solution 3 in a frame wide enough for its past light cone.

    aim_three_d4.py refs --in=SOL --refs12=FILE --out=FILE --w=W [--J=480] [--sol=3] [--modes=40] [--procs=5]
                        [--mutate=period|rates]
                        (the state of solution 3 at a zero, its half-period map and growing modes, stored beside solutions 1 and 2 of
                        --refs12; exit 1 unless the period and the growth rates are the flow program's; --sol=1 is the planted test)
    aim_three_d4.py table --refs=FILE --dir=DIR,... [--out=data]        (CSV files from the border runs)
    aim_three_d4.py border --refs=FILE --name=NAME --out=DIR --sol=S --mode=M --eps=E --J=J --cut=C [...]   (as aim_tune_d4.py border)

SOL is the folder I1326-flow-low-mm5/sol of the raw data.  --w widens the domain the method cuts to by that factor (--cut = 0.55 W in
border): at w = 1 solution 3's domain is a fraction of its past light cone, which fixes its end point.

The state.  The stored slice five before a zero of the central d phi/dr, on LEAD_MARGIN cone radii (the series at the cone is good to
1e-13 up to there; past 1.6 it diverges for solutions 2 and 3), is evolved to the zero, cut to the frame and made a fixed point of the
half-period map within smooth functions.
"""
import csv
import json
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np                      # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE]
import aim_tune_d4 as D4                # noqa: E402

A = D4.A
D4.DELTA[3] = 11.324972345442           # solver/newmath/flow_period.csv, solution 3 at D 4
D4.FILES[3] = "s3_4_G3.txt"
LEAD_MARGIN = 1.4                       # the slice's data in cone radii
WIDE_STATE = 1.35                       # the stored state beyond the frame, for data past it
FD_STEP = {1: 1e-7, 2: 1e-9, 3: 1e-10}   # of the central differences
RATES_CSV = os.path.join(HERE, "..", "newmath", "growth_flow.csv")


def flow_rates(sol):
    """the growing rates of solution sol at D 4 from the flow program, fastest first (the gauge values 0 and rates under 0.5 left out)"""
    with open(RATES_CSV, encoding="utf-8") as h:
        rows = [v for v in csv.DictReader(h) if v["solution"] == str(sol) and v["D"] == "4"]
    return sorted((float(v["rate"]) for v in rows if float(v["rate"]) > 0.5), reverse=True)


def widen(w):
    """set the frame and the live domain to w times aim_tune_d4.py's (also in a fresh worker process)"""
    D4.setup()
    D4.FRAME, D4.LIVE = 20.0 * w, 24.0 * w


def guess(folder, sol, f):
    """the state at the first zero after the slice five before one, on all of the domain left there, and the part frame() keeps"""
    j = D4.before_zero(folder, sol, 5)
    F = D4.data(folder, sol, f, LEAD_MARGIN, j)
    r = A.evolve(f, F, A.CUT, stop_at=1, cutting=False)
    if r["why"] != "zeros":
        raise SystemExit(f"solution {sol}: the slice's run ended in {r['why']}")
    S = r["zeros"][0]["S"]
    lam = D4.frame(f, A.CUT, S, 0.0, 0.0)
    if not lam <= 1:
        raise SystemExit(f"solution {sol}: the frame is {lam:.3f} of the domain left at the zero: take a smaller --w")
    print(f"  frame over the domain left at the zero: {lam:.3f}", flush=True)
    F = f.cut(S, lam)
    return F - F[0]


def jacobian(J, C, S, ex, modes, h):
    """P DM B by central differences.  The map's own noise is about 1e-9, so h is chosen for h times the fastest factor (1e2 for
    solution 1, 4e7 for solution 3) to lie between 1e-5 and 4e-3.  The complex step of aim_tune.py is exact and costs 20 times more."""
    B, P = A.basis(A._flow(J), modes)
    jobs = [(J, C, S + sign * h * B[:, k]) for k in range(modes) for sign in (1, -1)]
    out = [M for M, _ in ex.map(A.half_map, jobs)]
    return P @ np.array([(a - b) / (2 * h) for a, b in zip(out[::2], out[1::2])]).T


def solve(J, C, S, ex, modes, h, steps=25):
    """damped Newton's method for the fixed point of the half-period map within `modes` smooth functions: a step is halved until the
    map runs and its residual falls, and the derivative is kept while full steps contract.  Returns the largest |M(S) - S| on the
    grid, S, the scale ratio and the derivative on the functions."""
    B, P = A.basis(A._flow(J), modes)

    def apply(v):
        try:
            M, lam = A.half_map((J, C, v))
        except RuntimeError:
            return None
        return M, lam, np.abs(P @ (M - v)).max()
    got = apply(S)
    if got is None:
        raise SystemExit("the guess does not reach a zero")
    jac = None
    for it in range(steps):
        M, lam, size = got
        print(f"  step {it}: |M(S) - S| on the functions {size:.2e}, on the grid {np.abs(M - S).max():.2e}, "
              f"Delta {-2 * np.log(lam):.10f}", flush=True)
        if size < 3e-8:
            break
        if jac is None:
            jac = jacobian(J, C, S, ex, modes, h)
        d = B @ np.linalg.solve(np.eye(modes) - jac, P @ (M - S))
        for a in 0.5 ** np.arange(14):
            new = apply(S + a * d)
            if new is not None and new[2] < (1 - a / 4) * size:
                break
        else:
            print("  no step lowers the residual", flush=True)
            break
        if a < 1:
            print(f"    step cut to {a:.4f}", flush=True)
        if a < 1 or new[2] > 0.1 * size:
            jac = None
        S, got = S + a * d, new
    return np.abs(got[0] - S).max(), S, got[1], jacobian(J, C, S, ex, modes, h)


def refs(kw):
    """solution sol's state, modes and rates, added to the file of solutions 1 and 2"""
    from concurrent.futures import ProcessPoolExecutor
    J, sol, w, modes = int(kw.get("J", 480)), int(kw.get("sol", 3)), float(kw["w"]), int(kw.get("modes", 40))
    widen(w)
    C = A.CUT
    f = A._flow(J)
    with ProcessPoolExecutor(int(kw.get("procs", 5)), initializer=widen, initargs=(w,)) as ex:
        size, S, lam, jac = solve(J, C, guess(kw["in"], sol, f), ex, modes, FD_STEP[sol])
    period = D4.DELTA[sol] * (1.001 if kw.get("mutate") == "period" else 1)
    D = -2 * np.log(lam)
    z = A.evolve(f, S, C, stop_at=1, always=True)["zeros"][0]
    gap = z["gap"]
    x = A.cone_x(f, S, C)
    ww = WIDE_STATE
    widen(w * ww)
    wide = A.half_map((J, C, S))[0]
    widen(w)
    inner = f.cut(wide, 1 / ww)
    ev, v = np.linalg.eig(jac)
    order = np.argsort(-np.abs(ev))
    ev, v = ev[order], v[:, order]
    want = flow_rates(sol) if sol > 1 else list(D4.RT_RATES[1])
    if kw.get("mutate") == "rates":
        want = [r * 1.02 for r in want]
    got = [2 * np.log(abs(e)) / D for e in ev[:len(want)]]
    print(f"solution {sol}, J {J}, w {w:g}: past light cone at x {x:.4f} (domain {1 / x:.3f} cone radii), |M(S) - S| {size:.1e}, Delta "
          f"{D:.9f} against {period:.9f} ({D - period:+.1e}), largest phi {np.abs(S).max():.4f}, wide state to {ww:g} domains "
          f"differs inside by {np.abs(inner - inner[0] - S).max():.1e}")
    print("  rates " + " ".join(f"{r:.5f}" for r in got) + " | flow program " + " ".join(f"{r:.5f}" for r in want))
    print("  next factors " + " ".join(f"{e:.4g}" for e in ev[len(want):len(want) + 5]))
    off = max(abs(a / b - 1) for a, b in zip(got, want))
    ok = abs(D - period) < 1e-3 and off < 0.01
    print(f"{'pass' if ok else 'FAIL'}  solution {sol}: Delta within 1e-3 of the stored ({abs(D - period):.1e}) and the {len(want)} growing "
          f"rates within 1 % of the flow program's (largest difference {off:.2%})")
    with np.load(kw["refs12"]) as old:
        out = {k: old[k] for k in old.files}
    B = A.basis(f, modes)[0]
    full = B @ v
    vectors = np.array([(full[:, i] / full[np.abs(full[:, i]).argmax(), i]).real for i in range(max(len(want), 2))])
    if int(out["J"]) != J:      # the file holds one grid: bring solutions 1 and 2 to this one
        g = A._flow(int(out["J"]))
        to = D4.OS.bary(g.x, g.bw, f.x)
        for k in (1, 2):
            if f"S{k}" in out:
                for name in (f"S{k}", f"wide{k}"):
                    out[name] = to @ out[name]
                out[f"v{k}"] = out[f"v{k}"] @ to.T
        out["J"] = J
    out.update({f"S{sol}": S, f"C{sol}": lam / gap, f"x{sol}": x, f"D{sol}": D, f"mu{sol}": ev[:12], f"v{sol}": vectors,
                f"vec{sol}": v, f"w{sol}": w, f"keep{sol}": 1 / ww, f"wide{sol}": wide - wide[0]})
    os.makedirs(os.path.dirname(os.path.abspath(kw["out"])), exist_ok=True)
    np.savez(kw["out"], **out)
    return 0 if ok else 1


def distance(R, k, S):
    """a zero's state against solution k, inside the past light cone, relative to the largest phi of solution k: the state is read at the
    domain that frame() would cut for it at solution k's width.  nan when the run's domain does not reach the cone."""
    D4.FRAME = 20.0 * float(R[f"w{k}"]) if f"w{k}" in R else 20.0
    g, Sk, xr = A._flow(len(S) - 1), R[f"S{k}"], float(R[f"x{k}"])
    gr = A._flow(len(Sk) - 1)
    m = D4.frame(g, 0.0, S, 0.0, 0.0)
    inside = gr.x <= xr
    if not m * xr <= 1:
        return np.nan
    return float(np.abs(D4.OS.bary(g.x, g.bw, m * gr.x[inside]) @ S - Sk[inside]).max() / np.abs(Sk).max())


def read_rows(data, stem):
    with open(os.path.join(data, f"aim_three_d4_{stem}.csv"), encoding="utf-8") as h:
        return list(csv.DictReader(h))


def write_csv(path, rows):
    with open(path, "w", encoding="utf-8", newline="\n") as h:
        h.write("\n".join(rows) + "\n")
    print(f"{os.path.basename(path)}: {len(rows) - 1} rows")


def table(kw):
    """aim_three_d4_runs.csv (one row per border), aim_three_d4_zeros.csv (every zero of both ends, with its distance to solutions 1, 2
    and 3) and aim_three_d4_refs.csv (the modes of the three reference states) from the border runs in the folders of --dir"""
    D4.setup()
    R = dict(np.load(kw["refs"]))
    out = kw.get("out", os.path.join(HERE, "data"))
    os.makedirs(out, exist_ok=True)
    zr = ["run,end,zero,u,gap_ratio,peak,dist_solution1,dist_solution2,dist_solution3,lo_hi_difference,change_from_last_zero"]
    ru = ["run,sol,mode,eps,J,dd,cut,margin,aim,p_lo,p_hi,why_lo,why_hi,mu_max_lo,mu_max_hi,zeros_lo,zeros_hi,zeros_shared,"
          "difference_of_center_field,seconds"]
    for root in kw["dir"].split(","):
        for name in sorted(os.listdir(root)):
            path = os.path.join(root, name, "border.json")
            if not os.path.exists(path):
                continue
            with open(path, encoding="utf-8") as h:
                j = json.load(h)
            head = f"{name},{j['sol']},{j['mode']},{j['eps']},{j['J']},{int(j.get('dd', False))},{j['cut']},{j['margin']},{j['aim'] or ''}"
            if "failed" in j:
                ru.append(f"{head},,,{j['failed']},,,,,,,,")
                continue
            E = {t: A.load_end(root, name, t) for t in ("lo", "hi")}
            shared = j["bracket"][-1]["shared"]
            top = {v["p"]: v["top"] for v in j["steps"]}
            a, b = E["lo"]["record"], E["hi"]["record"]
            u = a[:, 0][a[:, 0] <= b[-1, 0]]
            center = np.abs(a[: len(u), 1] - np.interp(u, b[:, 0], b[:, 1])).max()
            ru.append(f"{head},{j['lo']},{j['hi']},{E['lo']['why']},{E['hi']['why']},{top[j['lo']]:.4f},{top[j['hi']]:.4f},"
                      f"{len(E['lo']['u'])},{len(E['hi']['u'])},{shared},{center:.3e},{j['seconds']:.0f}")
            for t, e in E.items():
                other = E["hi" if t == "lo" else "lo"]
                for i in range(len(e["u"])):
                    d = [distance(R, k, e["S"][i]) for k in (1, 2, 3)]
                    diff = np.abs(e["S"][i] - other["S"][i]).max() if i < len(other["u"]) else np.nan
                    change = np.abs(e["S"][i] - e["S"][i - 1]).max() if i else np.nan
                    ratio = f"{e['gap'][i] / e['gap'][i - 1]:.6f}" if i else ""
                    zr.append(f"{name},{t},{i + 1},{e['u'][i]:.12f},{ratio},{e['peak'][i]:.6f},{d[0]:.6e},{d[1]:.6e},{d[2]:.6e},"
                              f"{diff:.3e},{change:.4e}")
    rf = ["solution,J,width,Delta,mode,factor_re,factor_im,rate,flow_rate"]
    for k in (1, 2, 3):
        D = float(R[f"D{k}"])
        want = flow_rates(k) if k > 1 else list(D4.RT_RATES[1])
        for i, e in enumerate(R[f"mu{k}"][:len(want)]):
            rf.append(f"{k},{int(R['J'])},{float(R[f'w{k}']) if f'w{k}' in R else 1.0:g},{D:.9f},{i + 1},{e.real:.6e},{e.imag:.6e},"
                      f"{2 * np.log(abs(e)) / D:.6f},{want[i]:.6f}")
    for stem, rows in (("runs", ru), ("zeros", zr), ("refs", rf)):
        write_csv(os.path.join(out, f"aim_three_d4_{stem}.csv"), rows)
    return 0


def main(argv):
    kw = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in argv if a.startswith("--"))
    words = [a for a in argv if not a.startswith("--")]
    known = {"in", "refs12", "out", "w", "J", "sol", "procs", "modes", "mutate", "refs", "dir"}
    if words[:1] == ["refs"]:
        if set(kw) - known:
            raise SystemExit(f"unknown option: {sorted(set(kw) - known)}")
        return refs(kw)
    if words[:1] == ["table"]:
        return table(kw)
    if words[:1] == ["border"]:
        return D4.main(argv)
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
