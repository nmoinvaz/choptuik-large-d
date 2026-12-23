#!/usr/bin/env python3
"""The M = 7 inner zero in multiprecision: Newton steps on the D-jumps g of certify_M.py (proof/A_M.md section 1),
evaluated by certify_M.numerics_point (a plain Taylor integrator at 256 bits, order 30, local tolerance 1e-32, from
the optimally truncated series). Numerics, not a certificate: the zero's +- is the last Newton step and the residual.

Why a smaller arc radius first. The start is a double-precision hier.py state. Its higher harmonics are tuned to
hier.py's de-mixed conditions at its outer point, to about 1e-7 relative, and the raw jumps grow with the radius as
e^{1/(2 r^2)} r^{-2<F^2>}. At the matching radius 0.15 of hier.py's M = 7 solves the raw harmonic-7 jump of the start
is about 22, far outside the range where the jumps are linear in the unknowns (hier.py takes raw jumps up to about
1e-4 as linear): the first Newton step there moved B3 by 4e-4 (raw I360-mac, run 1). At 0.12 the same start's largest
raw jump is 3.8e-6 (run 2). So the Newton runs on the system at --rho = --xi1 = 0.12 (ray to 0.12, arc at 0.12, every
condition at its end), and the zero is then checked on the certificate's own system (--rho=0.2 --xi1=0.3 --mixed: the
outer conditions at 0.3, the inner ones at 0.2). Both systems vanish at the same point if the vanishing jumps at one
radius force the whole jump to vanish (lemma 6a(M), Lemma R of B_tail_M7.md 6); the check measures that. At 0.12 the
outer Schur complement is about 1e-16 in raw units, so an inner residual spoils the outer step: full steps alternate
with steps of the higher harmonics alone (--modes=H,full,full,full,H,full,H,full,...; notes/P6_scope.md 8.1).

--M=5 (or 3) runs run, check and structure on that M's system (certify_M.py's, from certify_M.START[M] by default);
compare is M = 7 only. The default is M = 7. Without --rho and --xi1, CERTIFY_M_RHO and CERTIFY_M_XI1 set the
path when they are set (as for certify_M.py), else the defaults below.

    python3 m7_zero_mp.py run [--M=7] [--rho=0.12] [--xi1=RHO] [--mixed] [--p=A,wf,B3,C3,B5,C5,B7,C7] [--modes=H,full]
                              [--auto_h=1e-9] [--max_iters=8] [--resume] --out=data/M7_zero_mp.json
                              --log=RAW/m7_zero_mp.log [--mutate=coupling]
        Newton iterations; modes per iteration, the last one repeated. --mutate=coupling is the control: one coupling
        sign of the right-hand side and its linearization is flipped (certify_M_sys.MUTATE), the start values are not. Mode auto takes the H step after a full step
        and while the higher harmonics' Newton correction (the H step) is above --auto_h (default 1e-9), else the
        full step: far from the zero one H step does not tune them enough for the full step's outer part to be
        right, and two full steps in a row do not converge (the outer Schur complement is near 1e-14). Mode H5
        takes the Newton step on the harmonics from 5 up (B5-C7 at M = 7) with A, w/w_inf, B3, C3 held. Mode nest
        takes the H5 step first, after a full step and while the H5 step is above --auto_h, else the full step.
        Stops at the floor (AGENTS.md, Runs): a full step that cuts max|g| by less than 10x while its max|dz| <=
        1e-12 ends the run. Writes --out after every iteration. --resume continues from --out's last p_out and
        history.
    python3 m7_zero_mp.py check [--M=7] --zero=data/M7_zero_mp.json [--rho=0.2 --xi1=0.3 --mixed]
                                [--mutate=shift [--tilt=f.json]] [--out=f.json] --log=...
        g and the full Newton step at the stored zero on the given system. PASS iff the full Newton step (of the
        system used for the steps, and of the xi1 system) is at most 1e-20 in every coordinate. --mutate=shift moves
        the zero by 1e-18 in A, with the higher harmonics moved along the tilt C of --tilt (a record of --out), so
        that the jumps at xi1 stay linear (A alone by 1e-15 puts the raw harmonic-7 jump at 0.3 near 1e7, and the
        real leg runs into a singularity): must FAIL. One integration (minutes). --out writes certify_M.refine's record
        of one full step there (p_in, p_out, the tilt C, the xi1 system's Dg): a centre for certify_M2_fd.py, the
        chart and the box runs (--centre=f.json [--use_out]).
    python3 m7_zero_mp.py structure --rec=f.json [--it=K] [--mutate=drop]
        the conditioning of a stored Dg (a run's iteration K, default the zero's, or a check --out record; any
        refinement record of certify_M.py): singular values, the Schur complement of each harmonic block with the
        higher harmonics eliminated, the outer Schur complement S = Dg_oo - Dg_oH Dg_HH^-1 Dg_Ho and the leakage
        Dg_oH Dg_HH^-1, at 80 digits from the stored digits (20 in a run's history, 60 in a check record: values
        below about max|Dg| 10^-digits are noise). --mutate=drop zeroes the stored Dg_oH: S must change. Seconds.
    python3 m7_zero_mp.py compare --zero=data/M7_zero_mp.json [--mutate=ref]
        the zero against hier.py's M = 7 zeros (#1002, #1004, B_tail_M7.md 2). PASS iff it lies within 3 standard
        errors of #1002's xi1 0.15 zero (the bar written before the run). --mutate=ref moves that reference by 1e-4 in
        A: must FAIL. Seconds.
"""
import json
import math
import os
from decimal import Decimal
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from flint import arb, arb_mat, ctx  # noqa: E402
import flint  # noqa: E402
import certify_M as CM  # noqa: E402

M = 7                                   # --M sets it
FLOOR_CUT, FLOOR_DZ = 10.0, 1e-12      # AGENTS.md "Runs": the floor rule
CHECK_STEP = 1e-20                      # check: largest full Newton step accepted at the stored zero
SHIFT = "1e-18"                         # check --mutate=shift: the zero moved by this in A (along the tilt)
# hier.py's M = 7 zeros (double precision; (A, w/w_inf), the quoted +- and what it is)
REFS = [
    ("#1002 xi1 0.15 (raw I1002-rpi5, rtol 1e-14, 8+8+8 solves)", 2.719236758, 1.000025616, 1.64e-6,
     "standard error with J's noise"),
    ("#1004 xi1 0.145 (raw I1004-rpi5, 32+8+8 solves)", 2.719237890, 1.000030668, 6.34e-6,
     "standard error with J's noise"),
    ("B_tail_M7.md 2, revised (#974, #977)", 2.71924, 1.000025, 1e-5, "noise estimate"),
    ("B_tail_M7.md 2, affine fit (fit3)", 2.71922, 1.000022, 2e-5, "noise estimate (scatter over sigma_min)"),
]
PRIMARY_K = 3.0                         # compare: PASS iff within 3 standard errors of REFS[0]


def opts_of(argv):
    return {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else True) for a in argv if a.startswith("--")}


def set_path(o, default_rho, default_xi1=None):
    """--rho and --xi1, else CERTIFY_M_RHO and CERTIFY_M_XI1, else the defaults"""
    rho = str(o.get("rho", os.environ.get("CERTIFY_M_RHO", default_rho)))
    xi1 = str(o.get("xi1", os.environ.get("CERTIFY_M_XI1", default_xi1 or rho)))
    os.environ["CERTIFY_M_RHO"], os.environ["CERTIFY_M_XI1"] = rho, xi1
    return CM.path_for(M)


def amax(xs, lo=0, hi=None):
    return max([abs(float(arb(x).mid())) for x in xs[lo:hi]] + [0.0])


def upper_step(g, Dg, lo=4):
    """the Newton step on p[lo:] (lo = 4: the harmonics from 5 up) with p[:lo] held, at KPREC"""
    ctx.prec = CM.KPREC
    S = list(range(lo, len(g)))
    st = arb_mat([[arb(Dg[i][j]) for j in S] for i in S]).solve(arb_mat([[arb(g[i])] for i in S]))
    return [arb(0)] * lo + [-st[k, 0] for k in range(len(S))]


def git_head():
    try:
        return subprocess.run(["git", "-C", HERE, "rev-parse", "--short=10", "HEAD"], capture_output=True,
                              text=True).stdout.strip()
    except OSError:
        return "?"


def evaluate(pstr, log, mixed):
    """g, Dg at pstr (the system for the steps: mixed or xi1), and the xi1 system's g, Dg; with the Newton steps"""
    t0 = time.time()
    if mixed:
        gx, Dgx, steps, g, Dg = CM.numerics_point(M, pstr, log=log, mixed=True)
    else:
        g, Dg, steps = CM.numerics_point(M, pstr, log=log)
        gx, Dgx = g, Dg
    sH, sF = CM.newton_steps(g, Dg, M)
    _, sFx = CM.newton_steps(gx, Dgx, M)
    return {"g": g, "Dg": Dg, "gx": gx, "Dgx": Dgx, "sH": sH, "sF": sF, "sFx": sFx, "steps": steps,
            "sec": time.time() - t0}


def logline(log, msg):
    print(msg, flush=True)
    if log:
        with open(log, "a") as fh:
            fh.write(msg + "\n")


def header(path, mixed):
    return {"M": M, "path": [path[0], CM.ARG[M], path[2], path[3]], "mixed": mixed, "prec": CM.PREC,
            "kprec": CM.KPREC, "num_N": CM.NUM_N, "num_tol": CM.NUM_TOL, "python_flint": flint.__version__,
            "flint": getattr(flint, "__FLINT_VERSION__", "?"), "git": git_head(), "command": " ".join(sys.argv),
            "mutate": sorted(CM.CS.MUTATE)}


def run(o):
    if o.get("mutate", "coupling") != "coupling":
        raise SystemExit("run takes --mutate=coupling only")
    if "mutate" in o:
        CM.CS.MUTATE.add("coupling")
    path = set_path(o, "0.12")
    mixed = "mixed" in o
    out, log = o["out"], o.get("log")
    modes = str(o.get("modes", "H,full")).split(",")
    if not set(modes) <= {"H", "full", "auto", "H5", "nest"} or (set(modes) & {"H5", "nest"} and M < 5):
        raise SystemExit(f"--modes={','.join(modes)}: modes are H, full, auto, H5 and nest (H5 and nest need M >= 5)")
    upper = bool(set(modes) & {"H5", "nest"})
    max_iters = int(o.get("max_iters", 8))
    auto_h = float(o.get("auto_h", 1e-9))
    hist = []
    pstr = o["p"].split(",") if "p" in o else CM.START[M]
    if len(pstr) != M + 1:
        raise SystemExit(f"--p has {len(pstr)} values; M = {M} takes {M + 1}")
    if "resume" in o and os.path.exists(out):
        with open(out) as fh:
            d = json.load(fh)
        assert d["path"] == [path[0], CM.ARG[M], path[2], path[3]] and d["mixed"] == mixed and d["M"] == M, \
            "resume on another system"
        hist = d["history"]
        if d.get("stopped"):
            logline(log, f"resume: {out} already stopped ({d['stopped']}); nothing to do")
            return 0
        pstr = hist[-1]["p_out"]
    logline(log, f"m7_zero_mp run: path {path[0]}, {CM.ARG[M]}, rho {path[2]}, xi1 {path[3]}, mixed {mixed}; "
                 f"modes {modes}; start {pstr}; {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC")
    stopped = None
    for it in range(len(hist), max_iters):
        e = evaluate(pstr, log, mixed)
        gmax, sF, sH = amax(e["g"]), e["sF"], e["sH"]
        rec = {"it": it, "p_in": list(pstr), "g_max": gmax, "g_max_outer": amax(e["g"], 0, 2),
               "g_max_inner": amax(e["g"], 2), "full_step_outer": amax(sF, 0, 2), "full_step_inner": amax(sF, 2),
               "H_step": amax(sH, 2), "full_step_xi1_outer": amax(e["sFx"], 0, 2),
               "full_step_xi1_inner": amax(e["sFx"], 2),
               "g": [x.str(20) for x in e["g"]], "Dg": [[x.str(20) for x in r] for r in e["Dg"]],
               "full_step": [x.str(10) for x in sF], "H_step_vec": [x.str(10) for x in sH],
               "steps": e["steps"], "sec": e["sec"]}
        msg = (f"it {it}: |g| {gmax:.3e} (outer {rec['g_max_outer']:.2e}, inner {rec['g_max_inner']:.2e}); full step "
               f"outer {rec['full_step_outer']:.2e}, inner {rec['full_step_inner']:.2e}; H step {rec['H_step']:.2e}; "
               f"steps {e['steps']}, {e['sec']:.0f} s")
        if upper:
            s5 = upper_step(e["g"], e["Dg"])
            rec["H5_step"], rec["H5_step_vec"] = amax(s5, 4), [x.str(10) for x in s5]
            rec["g_max_upper"] = amax(e["g"], 4)
            msg += f"; H5 step {rec['H5_step']:.2e}, |g| from harmonic 5 up {rec['g_max_upper']:.2e}"
        if hist and hist[-1]["mode"] == "full":
            prev = hist[-1]
            cut = prev["g_max"] / gmax if gmax > 0 else float("inf")
            dz = max(prev["full_step_outer"], prev["full_step_inner"])
            rec["cut"] = cut
            if cut < FLOOR_CUT and dz <= FLOOR_DZ:
                stopped = (f"floor: the full step of it {it - 1} (max|dz| {dz:.2e}) cut max|g| by {cut:.3g} < "
                           f"{FLOOR_CUT:g}")
        if stopped:
            rec["mode"], rec["p_out"] = "none", list(pstr)
        else:
            mode = modes[min(it, len(modes) - 1)]
            if mode == "auto":
                mode = "H" if rec["H_step"] > auto_h or (hist and hist[-1]["mode"] == "full") else "full"
            elif mode == "nest":
                mode = "H5" if rec["H5_step"] > auto_h or (hist and hist[-1]["mode"] == "full") else "full"
            step = sH if mode == "H" else s5 if mode == "H5" else sF
            ctx.prec = CM.KPREC
            p = CM.exact_p(pstr)
            ctx.prec = CM.KPREC
            rec["mode"] = mode
            rec["p_out"] = [(p[i] + step[i]).mid().str(60, radius=False) for i in range(M + 1)]
        hist.append(rec)
        logline(log, msg + f" -> {rec['mode']}" + (f"; {stopped}" if stopped else ""))
        if log:
            with open(log, "a") as fh:
                fh.write("   p_out = " + ", ".join(rec["p_out"]) + "\n")
        save(out, path, mixed, hist, stopped)
        if stopped:
            break
        pstr = rec["p_out"]
    if not stopped:
        logline(log, f"run ended after {len(hist)} iterations without reaching the floor")
    return 0


def save(out, path, mixed, hist, stopped):
    """the record, with the zero: the evaluated iterate with the smallest max|g| after the first full step"""
    cand = [r for r in hist if any(q["mode"] == "full" for q in hist[:r["it"]])] or hist
    best = min(cand, key=lambda r: r["g_max"])
    d = header(path, mixed)
    d.update({"stopped": stopped, "zero": best["p_in"], "zero_it": best["it"], "zero_g_max": best["g_max"],
              "zero_full_step_outer": best["full_step_outer"], "zero_full_step_inner": best["full_step_inner"],
              "note": "numerics, not a certificate: the zero is the evaluated iterate with the smallest max|g|; "
                      "its +- is its full Newton step (the distance to the zero of the linearization) and its "
                      "residual max|g| (raw D-jump units at the path's radii)",
              "history": hist})
    tmp = out + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(d, fh, indent=1)
    os.replace(tmp, out)


def check(o):
    with open(o["zero"]) as fh:
        z = json.load(fh)
    if z["M"] != M:
        raise SystemExit(f"{o['zero']} holds an M = {z['M']} zero: pass --M={z['M']}")
    path = set_path(o, "0.2", "0.3")
    mixed = "mixed" in o
    log = o.get("log")
    pstr = list(z["zero"])
    tag = ""
    if o.get("mutate") == "shift":
        ctx.prec = CM.KPREC
        p = CM.exact_p(pstr)
        ctx.prec = CM.KPREC
        d = [arb(1), arb(0)] + [arb(0)] * (M - 1)
        if "tilt" in o:
            with open(o["tilt"]) as fh:
                d[2:] = [arb(r[0]) for r in json.load(fh)["C"]]     # T e_0: A with the tilt of the harmonics
        pstr = [(p[i] + arb(SHIFT) * d[i]).mid().str(60, radius=False) for i in range(M + 1)]
        tag = f" [mutated: A + {SHIFT}" + (f", along the tilt of {o['tilt']}]" if "tilt" in o else "]")
    logline(log, f"m7_zero_mp check{tag}: zero "
                 f"of {o['zero']} (it {z['zero_it']}, path rho {z['path'][2]}, xi1 {z['path'][3]}) on path rho "
                 f"{path[2]}, xi1 {path[3]}, mixed {mixed}; {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC")
    e = evaluate(pstr, log, mixed)
    r = {"g_max": amax(e["g"]), "full_step_outer": amax(e["sF"], 0, 2), "full_step_inner": amax(e["sF"], 2),
         "xi1_g_max": amax(e["gx"]), "xi1_full_step_outer": amax(e["sFx"], 0, 2),
         "xi1_full_step_inner": amax(e["sFx"], 2), "steps": e["steps"], "sec": e["sec"]}
    worst = max(r["full_step_outer"], r["full_step_inner"], r["xi1_full_step_outer"], r["xi1_full_step_inner"])
    ok = worst <= CHECK_STEP
    xi1 = (f"; xi1 system: |g| {r['xi1_g_max']:.3e}, full step outer {r['xi1_full_step_outer']:.2e}, inner "
           f"{r['xi1_full_step_inner']:.2e}") if mixed else ""
    logline(log, f"   |g| {r['g_max']:.3e}; full step outer {r['full_step_outer']:.2e}, inner "
                 f"{r['full_step_inner']:.2e}{xi1}; steps {e['steps']}, {e['sec']:.0f} s")
    logline(log, f"CHECK {'PASS' if ok else 'FAIL'}: largest full Newton step {worst:.2e} against {CHECK_STEP:g}")
    if "out" in o:
        # the record of certify_M.refine (one 'full' iteration at the stored zero: p_in, p_out = p_in + the full
        # step, the tilt C and the xi1 system's g, Dg), so that certify_M2_fd.py, certify_M2.py chart and the box
        # runs take it as --centre=... [--use_out]
        ctx.prec = CM.KPREC
        p = CM.exact_p(pstr)
        ctx.prec = CM.KPREC
        pout = [(p[i] + e["sF"][i]).mid().str(60, radius=False) for i in range(M + 1)]
        Cm = CM.tilt_from(e["Dgx"], M)
        rec = {"it": 0, "p_in": list(pstr), "mode": "full", "p_out": pout,
               "g": [x.str(20) for x in e["gx"]], "Dg": [[x.str(60) for x in row] for row in e["Dgx"]],
               "mixed": mixed, "g_mixed": [x.str(20) for x in e["g"]],
               "full_step_xi1": [x.str(10) for x in e["sFx"]], "full_step": [x.str(10) for x in e["sF"]],
               "H_step": [x.str(10) for x in e["sH"]], "steps": e["steps"], "sec": e["sec"]}
        d = header(path, mixed)
        d.update({"p_in": list(pstr), "p_out": pout, "C": [[x.str(60) for x in row] for row in Cm],
                  "history": [rec], "zero_file": o["zero"], "mutate": o.get("mutate"), "result": r, "pass": ok,
                  "note": "non-rigorous numerics (certify_M_lohner.numerics_run); m7_zero_mp.py check"})
        with open(o["out"], "w") as fh:
            json.dump(d, fh, indent=1)
    return 0 if ok else 1


def compare(o):
    if M != 7:
        raise SystemExit("compare: hier.py's references are M = 7 zeros only")
    with open(o["zero"]) as fh:
        z = json.load(fh)
    A, wf = float(z["zero"][0]), float(z["zero"][1])
    print(f"multiprecision M = 7 zero ({o['zero']}, it {z['zero_it']}, rho {z['path'][2]}, xi1 {z['path'][3]}):\n"
          f"   A = {Decimal(z['zero'][0]):.20f}, w/w_inf = {Decimal(z['zero'][1]):.20f} (rounded); max|g| "
          f"{z['zero_g_max']:.2e}, full Newton step "
          f"outer {z['zero_full_step_outer']:.1e}, inner {z['zero_full_step_inner']:.1e}")
    ok = True
    for k, (name, rA, rw, pm, kind) in enumerate(REFS):
        if k == 0 and o.get("mutate") == "ref":
            rA += 1e-4
            name += " [mutated: A + 1e-4]"
        dA, dw = A - rA, wf - rw
        nrm = math.sqrt(dA * dA + dw * dw)
        line = (f"   {name}: ({rA}, {rw}) +- {pm:g} ({kind}); difference A {dA:+.3e}, w/w_inf {dw:+.3e}, norm "
                f"{nrm:.3e} = {nrm / pm:.2f} of its +-")
        if k == 0:
            within = nrm <= PRIMARY_K * pm
            ok &= within
            line += f"  [{'within' if within else 'OUTSIDE'} {PRIMARY_K:g} standard errors]"
        print(line)
    print(f"COMPARE {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def structure(o):
    import mpmath as mp
    mp.mp.dps = 80
    with open(o["rec"]) as fh:
        d = json.load(fh)
    hist = d["history"]
    k = int(o.get("it", d.get("zero_it", len(hist) - 1)))
    rows = hist[k]["Dg"]
    mant = [x.strip("[]").split(" +/- ")[0].split("e")[0].lstrip("-").replace(".", "").lstrip("0") for r in rows
            for x in r]
    digits = min(len(x) for x in mant if x)
    ctx.prec = 400                              # parse the stored decimals exactly enough (53 bits would not)
    D = mp.matrix([[mp.mpf(arb(x).mid().str(100, radius=False)) for x in r] for r in rows])
    n = D.rows
    o_, H = [0, 1], list(range(2, n))
    if o.get("mutate") == "drop":
        for i in o_:
            for j in H:
                D[i, j] = 0
    sub = lambda R, C: mp.matrix([[D[i, j] for j in C] for i in R])  # noqa: E731
    sv = lambda A: sorted(mp.svd_r(A, compute_uv=False), reverse=True)  # noqa: E731
    fmt = lambda xs: ", ".join(mp.nstr(x, 3) for x in xs)  # noqa: E731
    s_all = sv(D)
    print(f"{o['rec']} it {k} (path {d.get('path', '?')}; Dg stored to {digits} digits or more): {n} x {n}")
    print(f"   singular values of Dg: {fmt(s_all)}; cond {mp.nstr(s_all[0] / s_all[-1], 3)}")
    for b in range((n - 2) // 2):
        Bk, Hi = [2 + 2 * b, 3 + 2 * b], list(range(4 + 2 * b, n))
        Sk = sub(Bk, Bk) - (sub(Bk, Hi) * mp.inverse(sub(Hi, Hi)) * sub(Hi, Bk) if Hi else 0)
        print(f"   harmonic {2 * b + 3}: block {fmt(sv(sub(Bk, Bk)))}; higher harmonics eliminated {fmt(sv(Sk))}")
    S = sub(o_, o_) - sub(o_, H) * mp.inverse(sub(H, H)) * sub(H, o_)
    L = sub(o_, H) * mp.inverse(sub(H, H))
    print(f"   outer block {fmt(sv(sub(o_, o_)))}; outer Schur complement S {fmt(sv(S))}; leakage max "
          f"{mp.nstr(max(abs(x) for x in L), 3)}" + (" [mutated: Dg_oH dropped]" if o.get("mutate") == "drop" else ""))
    return 0


def main():
    argv = sys.argv[1:]
    if not argv:
        print(__doc__)
        return 2
    o = opts_of(argv)
    global M
    M = int(o.get("M", 7))
    if M not in CM.START or M < 3:
        raise SystemExit(f"--M={M}: certify_M.START has no M-harmonic start for it")
    return {"run": run, "check": check, "compare": compare, "structure": structure}[argv[0]](o)


if __name__ == "__main__":
    sys.exit(main())
