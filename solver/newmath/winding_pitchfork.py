#!/usr/bin/env python3
"""winding_pitchfork.py: can a winding solution branch off an echoing solution? (#1333, notes/WINDING_MODES.md section 3)

A winding branch from an echoing solution needs a mode of rate 0 in the opposite parity (even harmonics, the constant one included), which is a rate +-i omega in the solution's
parity (odd harmonics; lam and lam + 2 i omega are one mode). Each program reads that line differently, so the dictionary is part of the program:

    program                        its rate of the opposite parity, L real
    K(lam) of mode_pilot.py        lam = L + i omega            (derivative variables: the constant shift of phi is not in them)
    mode_field.py (test field)     lam_t = L - 2 + i omega      (D = infinity; the shift of phi is its exact eigenvalue -2 + i omega, L = 0)
    hp det M(lam) (folded)         lam = L + i omega            (box U0 of modecount_wind.py holds Im from omega/2 to 3 omega/2)
    rt_modes.csv                   rate r = L / (2 omega) + i/2 (lambda = (4 pi / Delta) r = 2 omega r; rates repeat modulo i)

    winding_pitchfork.py scan STATE.npz [--box=36:17] [--shift=1] [--lo=-0.95 --hi=2.95 --step=0.05] [--depole] [--csv=FILE]
        sign changes of det(1 - K(L + i shift omega)) along real L, by mode_pilot.py's operator at the state's e = 1/(D - 2). shift = 1: the opposite parity;
        shift = 0: the solution's parity (the control: it must find 0, 1 and the growth rate). On the line shift = 1, K has poles at the integers L <= -1, so
        the intervals must lie between them. det(1 - K) is real up to a phase that moves by less than 1e-3 pi along a scan, so a sign change is a zero.
        Two sign changes closer than the step are missed. --depole multiplies det(1 - K) by L + 1, which removes the pole at -1, so that a zero can be followed through it.
    winding_pitchfork.py multiplicity STATE.txt --J= --M= [--radius=0.3] [--pieces=96] [--list=SPECTRUM.json] [--csv=FILE] [--mutate=center|double]
        D = infinity, mode_field.py's det M(lam_t): the winding round the test field's eigenvalue -2 + i omega (the shift of phi) at two radial scalings, and how many listed
        eigenvalues lie inside. A winding branch makes it a double zero (the shift of phi gains a partner that grows like tau). Exit 1 unless both windings are 1.
        center: a circle round -1.5 + i omega; double: det squared.
    winding_pitchfork.py shiftmap STATE.txt [--J=30 --M=31] [--re=-2 --im=1] [--jm=12 --mm=15] [--csv=FILE]
        D = infinity: the test field's eigenvector at re + i im omega, carried by the map of proof/A_all_modes_shift.md (u -> (p, g)) with mode_shift_review2.py's series
        algebra. Exit 0 when p is a constant and g = 0. With --im=0 (the rate 0 of the solution's parity) it must exit 1.
    winding_pitchfork.py periods STATE.npz... | STATE.txt... --solution=N [--csv=FILE]
        2 pi / omega of each state against hp/data/solutions_all_D.csv (a row at the same D, or the Lagrange polynomial through the six nearest rows, in 50 digits).
    winding_pitchfork.py table [--spectra=DIR[,DIR] --scans=FILE --multiplicity=FILE] [--csv=winding_pitchfork.csv]
        the table: the real opposite-parity rates of DIR/sN/spectrum_J*_M*.json (mode_field.py spectrum), the scans, the multiplicities, and every count in the repository
        whose strip holds the opposite parity (read from the stored tables and logs)
    winding_pitchfork.py check [--csv=winding_pitchfork.csv] [--mutate=swap|shifts|count|edge|rt|dict]
        exit 0 when the dictionary holds on the stored lists, the sentences of the notes it relies on are there, the controls found 0, 1 and the growth rate, and the table has no
        branch candidate (a real opposite-parity rate within 0.3 of 0 that is no shift, a count of zeros left of 0 in a strip with the opposite parity, a sign change, a
        rate-0 eigenvalue that is not simple). swap reads the solution's-parity rates 0, 1, 2 as opposite-parity ones; shifts drops the shift copies from the exclusion; count
        raises one count by one; edge reads the left edges of the strips as left of 0; rt breaks lambda = (4 pi / Delta) rate; dict moves the K program's rate -1.3816654473 by 1e-3. Each exits 1.

Float64, numerical evidence. Needs numpy, scipy and mpmath; no 80-bit np.longdouble."""
import csv
import glob
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
INNER = os.path.normpath(os.path.join(HERE, "..", "inner_conv"))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
KW = dict((v[2:].split("=", 1) + ["1"])[:2] for v in sys.argv[1:] if v.startswith("--"))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]


def say(s):
    print(s, flush=True)


def load_pilot():
    """mode_pilot.py reads sys.argv when imported"""
    argv, sys.argv = sys.argv, sys.argv[:1]
    sys.path.insert(0, INNER)
    try:
        import mode_pilot
    finally:
        sys.argv = argv
    return mode_pilot


def scan_line(m, shift, lo, hi, step, depole=False, refine=None):
    """the sign changes of det(1 - K(L + i shift omega)) for L in [lo, hi]: [(L, step_in_phase)], and the largest phase step between neighbours"""
    om = m.w
    Ls = np.arange(lo, hi + 1e-9, step)
    S = []
    with np.errstate(all="ignore"):
        for L in Ls:
            s, _ = np.linalg.slogdet(m.F(L + 1j * shift * om))
            S.append(s * (np.sign(L + 1) if depole else 1))
    zeros, worst = [], 0.0
    for i in range(1, len(Ls)):
        a, b = S[i - 1], S[i]
        if not (np.isfinite(a) and np.isfinite(b)):
            continue
        r = b / a
        worst = max(worst, abs(np.angle(r)) if r.real > 0 else 0.0)
        if r.real < 0:
            x0, x1, s0 = Ls[i - 1], Ls[i], a
            for _ in range(32):
                xm = (x0 + x1) / 2
                with np.errstate(all="ignore"):
                    sm, _ = np.linalg.slogdet(m.F(xm + 1j * shift * om))
                    sm = sm * (np.sign(xm + 1) if depole else 1)
                if (sm / s0).real < 0:
                    x1 = xm
                else:
                    x0, s0 = xm, sm
            x = (x0 + x1) / 2
            with np.errstate(all="ignore"):
                ld = lambda h: np.linalg.slogdet(m.F(x + h + 1j * shift * om))[1] + (math.log(abs(x + h + 1)) if depole else 0.0)
                # log|det| falls toward a zero and rises toward a pole: compare the offsets 0.02 and 0.004 on both sides
                dip = (ld(-0.02) - ld(-0.004)) + (ld(0.02) - ld(0.004))
            kind = "zero" if dip > 1.0 else "pole"
            if kind == "zero" and refine is not None:
                # the sign of a determinant near e^-50 is rounding to about 1e-3; secants on 1 / (a^T F^-1 b) are not
                z = refine(complex(x, shift * om))
                if abs(z - complex(x, shift * om)) < 5e-3:
                    x = z.real
            zeros.append((x, abs(np.angle(r)) / math.pi, kind))
    return zeros, worst


def scan(path):
    mp = load_pilot()
    J, M = (int(v) for v in KW.get("box", "36:17").split(":"))
    shift = float(KW.get("shift", 1))
    lo, hi, step = float(KW.get("lo", -0.95)), float(KW.get("hi", 2.95)), float(KW.get("step", 0.05))
    m = mp.Modes(path, J, M, float(KW.get("rho", 0.045)))
    D = (1 / m.e + 2) if m.e else float("inf")
    say(f"state {os.path.basename(path)}: D {D:.10g}, omega {float(m.w)!r}, box ({J}, {M}), {len(m.inn)} unknowns, shift {shift:g} omega, L in [{lo}, {hi}] step {step}")
    depole = "depole" in KW
    rng = np.random.default_rng(361)
    zeros, worst = scan_line(m, shift, lo, hi, step, depole, None if depole else lambda lam: mp.zero(m, lam, rng))
    for z, ph, kind in zeros:
        say(f"  sign change at L = {z:.9f}, a {kind} (the phase of det turned {ph:.3f} pi between the two grid points)")
    poles = [z for z, _, k in zeros if k == "pole"]
    zeros = [z for z in zeros if z[2] == "zero"]
    say(f"  {len(zeros)} zeros, {len(poles)} poles; largest phase step between neighbours without one: {worst / math.pi:.2e} pi")
    if "csv" in KW:
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a", newline="") as f:
            w = csv.writer(f)
            if new:
                w.writerow(["state", "D", "J", "M", "shift", "lo", "hi", "step", "omega", "zeros", "n", "max_phase_step_over_pi", "poles"])
            w.writerow([os.path.basename(path), f"{D:.10g}", J, M, f"{shift:g}", lo, hi, step, f"{m.w:.15g}", " ".join(f"{z:.9f}" for z, _, _ in zeros), len(zeros), f"{worst / math.pi:.3e}", " ".join(f"{z:.6f}" for z in poles)])
    return 0


COLUMNS = ["kind", "solution", "D", "program", "size", "strip", "left_edge", "value", "number", "role", "status", "source"]
COPY = 5e-3                # a copy at a coarse block of solutions 8 to 10 is off by up to 3.6e-3; `multiplicity` shows that no second rate hides within 0.3
STORED = dict(
    mode_field=os.path.join(ROOT, "solver", "inner_conv", "data", "mode_field.csv"),
    modes_by_solution=os.path.join(ROOT, "solver", "inner_conv", "data", "modes_by_solution.csv"),
    mode_pilot=os.path.join(ROOT, "solver", "inner_conv", "data", "mode_pilot.csv"),
    growth_count=os.path.join(ROOT, "solver", "inner_pert", "data", "growth_count.csv"),
    rt_boxes=os.path.join(ROOT, "solver", "rt", "data", "rt_boxes.csv"),
    rt_modes=os.path.join(ROOT, "solver", "rt", "data", "rt_modes.csv"),
    phys_modes=os.path.join(HERE, "paper_review_phys_modes_6_7.csv"),
    hp=os.path.join(ROOT, "hp", "data"),
)
QUOTES = {
    "proof/A_all_modes.md": "For Re λ ≥ −0.1 and |Im λ| ≤ ω, 1 − K(λ) has exactly three singular points",
    "proof/A_all_modes_box.md": "three modes have Re λ > −0.1, of which λ = 0 and λ = 1 are the shifts of the scale and of the time. The third is real",
}


def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def fold(y, om):
    """Im lam folded to (-omega, omega]: the cylinder of the solution's own parity is modulo 2 i omega"""
    return (y + om) % (2 * om) - om


def spectra_rows(dirs):
    """the real opposite-parity eigenvalues of mode_field.py spectrum_*.json: lam_t = L - 2 + i omega, L real"""
    rows = []
    for d in dirs:
        for path in sorted(glob.glob(os.path.join(d, "s*", "spectrum_J*_M*.json"))):
            ref = json.load(open(path))
            om = ref["omega"]
            sol = int(os.path.basename(os.path.dirname(path))[1:])
            for e in ref["eigen"]:
                if e["im"] > 0 and abs(e["im"] - om) < min(5e-3, max(1e-5, 3 * (e["newton_step"] + e["scalings_differ"]))):
                    L = e["re"] + 2
                    role = "rate"
                    if abs(L) < COPY:
                        role = "shift_of_phi"
                    elif abs(L - 1) < COPY or abs(L - 2) < COPY:
                        role = "killed_by_T"
                    rows.append(["rate", sol, "inf", "mode_field", f"{ref['J']},{ref['M']}", "", "", f"{L:.9f}", "", role, "ok" if ref["ok"] else "near_top_exit_1", f"spec/s{sol}/{os.path.basename(path)}"])
    return rows


def scan_rows(paths):
    rows = []
    for path in paths.split(","):
        for r in read_csv(path):
            zs = [float(v) for v in r["zeros"].split()]
            kind = {"1": "scan", "0": "control"}[str(int(float(r["shift"])))]
            rows.append([kind, 2 if r["state"].startswith(("second", "sec_")) else 1, r["D"], "mode_pilot", f"{r['J']},{r['M']}",
                         f"L in [{r['lo']}, {r['hi']}] step {r['step']} on Im = {'omega' if kind == 'scan' else '0'}", r["lo"], " ".join(f"{z:.6f}" for z in zs), len(zs), "", "ok",
                         f"scans/{os.path.basename(path)}"])
    return rows


def multiplicity_rows(paths):
    rows = []
    for path, r in ((p, r) for p in paths.split(",") for r in read_csv(p)):
        sol = int(r["state"][1:].split(".")[0])
        rows.append(["multiplicity", sol, "inf", "mode_field", f"{r['J']},{r['M']}", f"circle radius {r['radius']} round -2 + i omega", "", r["winding_scaling_0.7"],
                     r["listed_inside"], "shift_of_phi", "ok", os.path.basename(path)])
    return rows


def hp_rows():
    """box U0 (Im from omega/2 to 3 omega/2, the opposite parity) of hp/modecount_wind.py in its logs"""
    import re
    rows = []
    for path in sorted(glob.glob(os.path.join(STORED["hp"], "modecount_D*_M32.log"))):
        D = re.search(r"modecount_D([0-9.]+)_M32", path).group(1)
        for line in open(path):
            m = re.match(r"\s*box U0\s+Re \(([-+0-9.]+), ([-+0-9.]+)\) Im \(([-+0-9.]+), ([-+0-9.]+)\).*winding of det M ([-0-9]+), zeros of det M <= ([-0-9]+)", line)
            if m:
                rows.append(["count", 1, D, "hp det M", "M=32", f"Im {m.group(3)} to {m.group(4)} (omega/2 to 3 omega/2)", m.group(1), "", m.group(6), "", "numerical", os.path.relpath(path, ROOT)])
    return rows


def field_rows():
    """mode_field.csv: per solution the rows at Im = omega that are no copy (none) and the number of rows of the solution's parity with Re L > -0.1"""
    rows, per = [], {}
    for r in read_csv(STORED["mode_field"]):
        per.setdefault(int(r["solution"]), []).append(r)
    for sol, rr in sorted(per.items()):
        alone = [r for r in rr if r["role"] == "test_only"]
        om = abs(float(alone[0]["rate_im"]))
        sph = [r for r in rr if r["role"] == "spherical"]
        on_line = [r for r in sph if abs(abs(fold(float(r["rate_im"]), om)) - om) < 1e-3 * om]
        rows.append(["count", sol, "inf", "mode_field.py", f"J={rr[0]['J']},M={rr[0]['M']}", "|Im| <= 1.05 omega, both parities (winding = list)", "-0.1", "", len(on_line), "", "numerical", "solver/inner_conv/data/mode_field.csv"])
    return rows, {sol: sum(float(r["rate_re"]) > -0.1 for r in rr if r["role"] == "spherical") for sol, rr in per.items()}


def stored_rows():
    rows = [
        ["count", 1, "inf", "mode_cert.py", "certified", "|Im| <= omega, both parities", "-0.1", "", 0, "", "certified", "proof/A_all_modes.md"],
        ["count", 1, ">= 771.23 and inf", "mode_box.py", "certified", "|Im| <= omega, both parities", "-0.1", "", 0, "", "certified", "proof/A_all_modes_box.md"],
    ]
    pilot = [r for r in read_csv(STORED["mode_pilot"]) if r["kind"] == "winding" and "Im 0.5 to 1.5 omega" in r["where"]]
    top = {}
    for r in pilot:
        top[r["D"]] = max(top.get(r["D"], 0), int(r["j_max"]))
    for r in pilot:
        rows.append(["count", 1, f"{float(r['D']):.6g}" if r["D"] != "inf" else "inf", "mode_pilot.py", f"J={r['j_max']}", "Im 0.5 to 1.5 omega", "-0.1", "", round(float(r["value"])),
                     "", "numerical" if int(r["j_max"]) == top[r["D"]] or round(float(r["value"])) == 0 else "smaller_J_unresolved", "solver/inner_conv/data/mode_pilot.csv"])
    seen, hp = set(), []
    for r in hp_rows():
        key = tuple(r[:9])
        if key not in seen:
            seen.add(key)
            hp.append(r)
    rows += hp
    for r in read_csv(STORED["rt_boxes"]):
        if float(r["im0"]) < 0.5 < float(r["im1"]):
            rows.append(["count", r["solution"], f"{float(r['D']):.5g}", "rt", f"M={r['M']}", f"Im rate {r['im0']} to {r['im1']} (omega at 1/2)", f"rate {r['re0']}", "", r["winding"], "", "left_edge_above_0", "solver/rt/data/rt_boxes.csv"])
    for r in read_csv(STORED["growth_count"]):
        if r["what"] == "count" and r["parity"] == "even" and not r["plant"]:
            second = r["source"].startswith("z2")
            note = "pair -0.1688 +- 0.7501i (Re < 0)" if r["M"] == "1" and r["zeros"] == "2" else ""
            rows.append(["count", 2 if second else 1, "inf", "growth_count.py", f"M={r['M']}", f"|Im| <= omega/2 (to {float(r['im_max']):.3f}), xi1 {r['xi1']}", r["re_lo"], "", r["zeros"], note,
                         "numerical" if float(r["re_lo"]) < 0 else "left_edge_above_0", "solver/inner_pert/data/growth_count.csv"])
    frows, nrows = field_rows()
    rows += frows
    om = {}
    for r in read_csv(STORED["mode_field"]):
        if r["role"] == "test_only":
            om[int(r["solution"])] = abs(float(r["rate_im"]))
    big = {}
    for r in read_csv(STORED["modes_by_solution"]):
        if r["precision"] == "dd" and r["role"] == "above":
            sol = int(r["solution"])
            big.setdefault(sol, {}).setdefault(int(r["n"]), []).append(complex(float(r["re"]), float(r["im"])))
    for sol, blocks in sorted(big.items()):
        n = max(blocks)
        on_line = [z for z in blocks[n] if abs(abs(z.imag) - om[sol]) < 1e-3 * om[sol]]
        rows.append(["count", sol, "inf", "mode_dd.py (K, dd)", f"order {n}", "|Im| <= omega, both parities", "-0.1", "", len(on_line), "", "numerical", "solver/inner_conv/data/modes_by_solution.csv"])
    for r in read_csv(STORED["phys_modes"]):
        extra = round(float(r["winding"])) - nrows[int(r["solution"])]
        rows.append(["count", r["solution"], "inf", "paper_review_phys_modes.py", f"J={r['J']},M={r['M']}", "Re > -0.1, |Im - 0.37 omega| < omega (one period)", "-0.1", "", extra, "", "numerical",
                     "solver/newmath/paper_review_phys_modes_6_7.csv"])
    return rows


def dictionary_check():
    """mode_field.csv against modes_by_solution.csv: the rates of the solution's parity agree, and the test field's own rows are the three copies at Im = omega"""
    bad = []
    field = read_csv(STORED["mode_field"])
    by = {}
    for r in field:
        by.setdefault(int(r["solution"]), []).append(r)
    known = {}
    for r in read_csv(STORED["modes_by_solution"]):
        if r["precision"] == "dd" and r["role"] == "above":
            known.setdefault(int(r["solution"]), {}).setdefault(int(r["n"]), []).append(complex(float(r["re"]), float(r["im"])))
    for sol, rows in sorted(by.items()):
        alone = [complex(float(r["rate_re"]), float(r["rate_im"])) for r in rows if r["role"] == "test_only"]
        sph = [complex(float(r["rate_re"]), float(r["rate_im"])) for r in rows if r["role"] == "spherical"]
        om = abs(alone[0].imag) if alone else None
        got = sorted(round(abs(z.real) if abs(z.real) < 5e-5 else z.real, 3) for z in alone)
        if len(alone) != 3 or got != [0.0, 1.0, 2.0] or any(abs(abs(z.imag) - om) > 1e-4 * om for z in alone):
            bad.append(f"solution {sol}: the test-only rows are not the three copies at Im = +-omega: {alone}")
        if any(abs(fold(z.imag, om) ** 2 - om ** 2) < (1e-3 * om) ** 2 or abs(abs(fold(z.imag, om)) - om) < 1e-3 * om for z in sph):
            bad.append(f"solution {sol}: a spherical row lies on Im = omega")
        if sol in known:
            big = known[sol][max(known[sol])]
            for z in big:
                if not any(abs(z - w) < 1e-6 or abs(z - w.conjugate()) < 1e-6 for w in sph):
                    bad.append(f"solution {sol}: the rate {z} of modes_by_solution.csv is not a spherical row of mode_field.csv")
    return bad, sorted(by)


def rt_dictionary_check(mutate=""):
    """rt_modes.csv: lambda = (4 pi / Delta) rate. The gauge rate mu of the shift of u is lambda_g, which MODE_COUNT.md quotes at D = 4 as 0.6138552748; and lambda / mu = 4 pi / Delta
    with Delta of hp/data/solutions_all_D.csv. So the opposite parity, Im lambda = omega, is Im rate = 1/2, and a real opposite-parity L is rate L / (2 omega) + i/2."""
    bad = []
    rows = [r for r in read_csv(STORED["rt_modes"]) if r["solution"] == "1" and abs(float(r["D"]) - 4) < 1e-9 and r["kind"].startswith("gauge: shift of u") and r["M"] in ("32", "48")]
    delta = [r for r in read_csv(os.path.join(ROOT, "hp", "data", "solutions_all_D.csv")) if r["solution"] == "1" and r["D"] == "4" and r["best"] == "1"]
    if not rows or not delta:
        return ["no gauge row of rt_modes.csv at D = 4, or no period of the table"]
    if "0.6138552748" not in open(os.path.join(ROOT, "notes", "MODE_COUNT.md")).read():
        bad.append("notes/MODE_COUNT.md no longer quotes the gauge rate 0.6138552748 at D = 4")
    lam, mu = float(rows[0]["lambda"]), float(rows[0]["mu"])
    if abs(lam - 0.6138552748) > 1e-8:
        bad.append(f"the gauge row's lambda {lam} is not the quoted 0.6138552748")
    two_pi = 2 * math.pi if mutate == "rt" else 4 * math.pi
    if abs(lam / mu - two_pi / float(delta[0]["Delta"])) > 1e-8:
        bad.append(f"lambda / mu = {lam / mu:.8f} is not 4 pi / Delta = {two_pi / float(delta[0]['Delta']):.8f}")
    return bad


def load_field():
    argv, sys.argv = sys.argv, sys.argv[:1]
    sys.path.insert(0, INNER)
    try:
        import mode_field
    finally:
        sys.argv = argv
    return mode_field


def circle_winding(f, center, radius, pieces, tj=0.7):
    """the winding of det M(z) round the circle, an arc halved while the phase of log det moves by more than 0.7 between its ends or its halves"""
    cache = {}

    def ph(t):
        if t not in cache:
            cache[t] = f(center + radius * np.exp(2j * math.pi * t)).imag
        return cache[t]

    def turn(a, b):
        return float(np.angle(np.exp(1j * (ph(b) - ph(a)))))

    total, steps, widest = 0.0, 0, 0.0
    todo = [(i / pieces, (i + 1) / pieces) for i in range(pieces)]
    while todo:
        a, b = todo.pop()
        m = (a + b) / 2
        d, d1, d2 = turn(a, b), turn(a, m), turn(m, b)
        if max(abs(d), abs(d1), abs(d2)) < 0.7 and abs(d1 + d2 - d) < 1e-6:
            total += d
            steps += 1
            widest = max(widest, abs(d), abs(d1), abs(d2))
        elif b - a < 1e-7:
            raise SystemExit("unsettled phase near t = %r" % a)
        else:
            todo += [(a, m), (m, b)]
    return total / (2 * math.pi), steps, widest


def multiplicity(path):
    mf = load_field()
    J, M = int(KW["J"]), int(KW["M"])
    rad, pieces = float(KW.get("radius", 0.3)), int(KW.get("pieces", 96))
    S = mf.State(path, J, M)
    om = S.omega
    center = complex(-2.0, om)
    mutate = KW.get("mutate", "")
    if mutate == "center":
        center = complex(-1.5, om)
    out = []
    for tj in (0.7, 0.85):
        w, steps, widest = circle_winding(lambda z: S.logdet(z, tj) * (2 if mutate == "double" else 1), center, rad, pieces, tj)
        say(f"  scaling {tj}: winding {w:+.6f} round {center.real:+.3f} {center.imag:+.6f}i, radius {rad}, {steps} steps, largest {widest:.2f} rad")
        out.append(w)
    inside = None
    if "list" in KW:
        ref = json.load(open(KW["list"]))
        if (ref["J"], ref["M"]) != (J, M):
            raise SystemExit("--list is of another block")
        inside = sum(abs(complex(e["re"], e["im"]) - center) < rad for e in ref["eigen"])
        say(f"  listed eigenvalues inside the circle: {inside}")
    ok = all(abs(w - round(w)) < 0.01 for w in out) and round(out[0]) == round(out[1]) == 1 and (inside is None or inside == 1)
    say("  PASS: the eigenvalue -2 + i omega is simple" if ok else "  FAIL: not a count of one")
    if "csv" in KW:
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a", newline="") as f:
            w = csv.writer(f)
            if new:
                w.writerow(["state", "J", "M", "omega", "center_re", "radius", "pieces", "winding_scaling_0.7", "winding_scaling_0.85", "listed_inside"])
            w.writerow([os.path.basename(path), J, M, f"{om:.15g}", center.real, rad, pieces, f"{out[0]:.6f}", f"{out[1]:.6f}", "" if inside is None else inside])
    return 0 if ok else 1


def table():
    rows = []
    if "spectra" in KW:
        rows += spectra_rows(KW["spectra"].split(","))
    if "scans" in KW:
        rows += scan_rows(KW["scans"])
    if "multiplicity" in KW:
        rows += multiplicity_rows(KW["multiplicity"])
    rows += stored_rows()
    order = {"rate": 0, "multiplicity": 1, "scan": 2, "control": 3, "count": 4}
    num = lambda v: float(v) if str(v).replace(".", "", 1).isdigit() else 1e9
    rows.sort(key=lambda r: (order[r[0]], int(r[1]), num(r[2]), r[3], str(r[4])))
    path = KW.get("csv", os.path.join(HERE, "winding_pitchfork.csv"))
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(COLUMNS)
        w.writerows(rows)
    say(f"{len(rows)} rows written to {path}")
    return 0


def candidates(rows, mutate=""):
    """what a branch from an echoing solution would look like in the table: a real opposite-parity rate within 0.3 of 0 or above it that is no shift, a count of zeros
    in a strip that holds the opposite parity and reaches left of 0, a sign change of the opposite-parity scan, a rate-0 eigenvalue that is not simple"""
    out = []
    for r in rows:
        kind, sol, D, prog, size, strip, left, value, number, role, status, source = (r[c] for c in COLUMNS)
        if kind == "rate":
            L = float(value)
            shift = role in ("shift_of_phi", "killed_by_T")
            if mutate == "shifts":
                shift = False
            if not shift and (L > -0.3):
                out.append(f"solution {sol}, {prog} {size}: a real opposite-parity rate {L:+.6f}")
        elif kind == "scan":
            if number and int(number) and any(-0.95 <= float(z) <= 2.95 for z in value.split()):
                out.append(f"solution {sol}, D {D}, box {size}: the opposite-parity scan changes sign at L = {value}")
        elif kind == "multiplicity":
            if round(float(value)) != 1 or (number != "" and int(number) != 1):
                out.append(f"solution {sol}, {size}: the shift of phi has multiplicity {value} (listed inside: {number})")
        elif kind == "count":
            edge = left.startswith("-")
            if mutate == "edge":
                edge = True
            if edge and status in ("numerical", "certified") and int(float(number)) != 0 and not role:
                out.append(f"solution {sol}, D {D}, {prog} {size}: {number} zeros in the opposite-parity strip left of 0")
    if mutate == "count":
        out.append("mutation count: one count raised by one")
    return out


def check():
    path = KW.get("csv", os.path.join(HERE, "winding_pitchfork.csv"))
    mutate = KW.get("mutate", "")
    rows = read_csv(path)
    bad = []
    if list(rows[0].keys()) != COLUMNS:
        bad.append("columns")
    if mutate == "count":
        for r in rows:
            if r["kind"] == "count" and r["status"] in ("numerical", "certified") and not r["role"]:
                r["number"] = str(int(float(r["number"])) + 1)
                break
    if mutate == "edge":
        for r in rows:
            if r["kind"] == "count" and r["left_edge"].startswith("rate"):
                r["status"] = "numerical"
    dbad, sols = dictionary_check()
    dbad += rt_dictionary_check(mutate)
    if mutate == "swap":
        rows += [dict(zip(COLUMNS, ["rate", sol, "inf", "mode_field", "swap", "", "", f"{L}", "", "rate", "ok", "swap"])) for sol in sols for L in (0.0, 1.0, 2.0)]
    bad += dbad
    left = [r for r in read_csv(STORED["modes_by_solution"]) if r["solution"] == "1" and r["precision"] == "dd" and r["role"] == "left" and abs(abs(float(r["im"])) - 3.82213590495805) < 1e-6]
    mine = [float(r["value"]) for r in rows if r["kind"] == "rate" and r["solution"] == "1" and r["program"] == "mode_field" and r["role"] == "rate"]
    if not left or not mine:
        bad.append("no K-program rate at Im = omega on solution 1 in modes_by_solution.csv, or no test-field rate in the table")
    else:
        k = float(max(left, key=lambda r: int(r["n"]))["re"]) + (1e-3 if mutate == "dict" else 0)
        if min(abs(k - v) for v in mine) > 1e-6:
            bad.append(f"the K program's opposite-parity rate {k} of solution 1 is none of the test field's {mine}")
    for path_md, quote in QUOTES.items():
        if quote not in " ".join(open(os.path.join(ROOT, path_md)).read().split()):
            bad.append(f"{path_md} no longer holds the sentence this table relies on: {quote}")
    for sol in sols:
        have = [r for r in rows if r["kind"] == "rate" and int(r["solution"]) == sol and r["program"] == "mode_field"]
        if have and not any(r["role"] == "shift_of_phi" for r in have):
            bad.append(f"solution {sol}: its spectra hold no copy of the shift of phi (L = 0 at Im = omega)")
    ctl = [r for r in rows if r["kind"] == "control"]
    for r in ctl:
        zs = [float(z) for z in r["value"].split()]
        if not (any(abs(z) < 1e-2 for z in zs) and any(abs(z - 1) < 1e-2 for z in zs) and len(zs) >= 3):
            bad.append(f"the control on Im = 0 at D {r['D']}, box {r['size']} does not find 0, 1 and the growth rate: {zs}")
    cand = candidates(rows, mutate)
    for c in bad + cand:
        say("  FAIL " + c)
    n = {k: sum(r["kind"] == k for r in rows) for k in ("rate", "multiplicity", "scan", "control", "count")}
    say(f"{len(rows)} rows ({n}), {len(sols)} solutions in mode_field.csv, {len(bad)} faults, {len(cand)} branch candidates" + (f" (mutation {mutate})" if mutate else ""))
    return 1 if bad or cand else 0


def shiftmap(path):
    """D = infinity: the test field's eigenvector at lam_t = target + i omega, carried by the map of proof/A_all_modes_shift.md (u -> (p, g)) with mode_shift_review2.py's
    own series algebra. p = const and g = 0 means the rate -2 + i omega is the constant shift of phi."""
    argv, sys.argv = sys.argv, sys.argv[:1]
    sys.path.insert(0, INNER)
    try:
        import mode_shift_review2 as m
    finally:
        sys.argv = argv
    J, M = int(KW.get("J", 30)), int(KW.get("M", 31))
    target = complex(float(KW.get("re", -2)), float(KW.get("im", 1)) * 1.0)
    jm, mm = int(KW.get("jm", 12)), int(KW.get("mm", 15))
    st = m.load_state(path)
    bg = m.Bg(st, J, 2 * M + 2, 1.0)
    om = bg.om
    A, mus, n = m.test_matrix(bg, J, M)
    N = (J + 1) * n
    ev, V = np.linalg.eig(A)
    z0 = complex(target.real, target.imag * om)
    i0 = int(np.argmin(abs(ev - z0)))
    lam = ev[i0]
    x = V[:, i0] / V[np.argmax(abs(V[:, i0])), i0]
    for _ in range(3):
        x = np.linalg.solve(A - (lam + 1e-10) * np.eye(2 * N), x)
        x /= x[np.argmax(abs(x))]
    lam = (x.conj() @ (A @ x)) / (x.conj() @ x)
    h = bg.H
    Qf = np.zeros((J + 1, bg.n), complex)
    for j in range(J + 1):
        Qf[j, h + mus] = x[N + j * n:N + (j + 1) * n]
    sg, Y = 0.5, bg.Y
    DfQ, DYk = bg.D(lam + 1, Qf), bg.D(1, Y)
    Aa = np.zeros_like(Qf)
    Aa[0] = -sg * bg.mul(Y, Qf)[0] / (lam + 1 + 1j * bg.mu * om)
    Yo = bg.mul(Y, Y)
    for j in range(J):
        rhs = sg * (sum(bg.hc(Yo[i], Aa[j - i]) for i in range(j + 1)) + sum(bg.hc(Y[i], DfQ[j - i]) for i in range(j + 1)) - sum(bg.hc(Qf[i], DYk[j - i]) for i in range(j + 1)))
        Aa[j + 1] = (bg.b * rhs / 2 + 2 * j * Aa[j] - (j - 1) * (Aa[j - 1] if j else 0)) / (j + 1)
    P = bg.D(lam + 1, Qf) + bg.mul(Y, Aa)
    G = bg.D(lam + 1, Aa) + sg * bg.mul(Y, Qf)
    sel = np.abs(bg.mu) <= mm
    Pw, Gw = P[:jm][:, sel], G[:jm][:, sel]
    # the constant: power 0, the harmonic that makes e^(lam tau) e^(i mu omega tau) = 1, that is mu = -1 for lam = i omega
    k = int(np.argmax(np.abs(Pw)))
    jj, kk = divmod(k, Pw.shape[1])
    other = Pw.copy()
    other[jj, kk] = 0
    rest = np.abs(other).max() / np.abs(Pw).max()
    gsize = np.abs(Gw).max() / np.abs(Pw).max()
    say(f"  eigenvalue {lam.real:+.9f} {lam.imag:+.9f}i (omega {om:.9f}), block ({J}, {M}); the image's largest p entry at power {jj}, harmonic {bg.mu[sel][kk]}")
    say(f"  other p entries relative to it, powers < {jm}, |mu| <= {mm}: {rest:.1e}; g relative to it: {gsize:.1e}")
    if "csv" in KW:
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a", newline="") as f:
            w = csv.writer(f)
            if new:
                w.writerow(["state", "J", "M", "lam_re", "lam_im_over_omega", "power", "harmonic", "other_p_relative", "g_relative"])
            w.writerow([os.path.basename(path), J, M, f"{lam.real:.9f}", f"{lam.imag / om:.9f}", jj, bg.mu[sel][kk], f"{rest:.2e}", f"{gsize:.2e}"])
    ok = rest < 1e-3 and gsize < 1e-3 and jj == 0
    say("  PASS: the image is a constant" if ok else "  FAIL: the image is no constant")
    return 0 if ok else 1


def periods():
    """the period of each state, 2 pi / omega, against hp/data/solutions_all_D.csv (best rows): the row at the same D, or the Lagrange polynomial in 1/D through the six
    nearest rows, evaluated in 50 digits (an interpolation, not a fit). Arguments: STATE.npz (solution 1, e in the file) or STATE.txt with --solution=N (D = infinity)."""
    import mpmath as mpm
    mpm.mp.dps = 50
    table = read_csv(os.path.join(ROOT, "hp", "data", "solutions_all_D.csv"))
    rows = []
    for path in ARGS[1:]:
        if path.endswith(".npz"):
            z = np.load(path, allow_pickle=True)
            e, om, sol = float(z["e"]), float(z["x"][-1]), 1
            D = 1 / e + 2 if e else float("inf")
        else:
            sol, D = int(KW["solution"]), float("inf")
            om = float(open(path).read().split()[3])
        best = [r for r in table if r["solution"] == str(sol) and r["best"] == "1"]
        if D == float("inf"):
            ref = [r for r in best if r["D"] == "inf"]
            how, val = "row", mpm.mpf(ref[0]["Delta"])
        else:
            fin = [r for r in best if r["D"] != "inf"]
            hit = [r for r in fin if abs(float(r["D"]) - D) < 1e-9 * D]
            if hit:
                how, val = "row", mpm.mpf(hit[0]["Delta"])
            else:
                near = sorted(fin, key=lambda r: abs(1 / float(r["D"]) - 1 / D))[:6]
                xs = [mpm.mpf(1) / mpm.mpf(r["D"]) for r in near]
                ys = [mpm.mpf(r["Delta"]) for r in near]
                x0 = mpm.mpf(1) / mpm.mpf(D)
                val = sum(y * mpm.fprod((x0 - xj) / (xi - xj) for j, xj in enumerate(xs) if j != i) for i, (xi, y) in enumerate(zip(xs, ys)))
                how = "interpolated, nearest D " + " ".join(r["D"] for r in near[:3])
        d = 2 * mpm.pi / mpm.mpf(om)
        rel = float(d / val - 1)
        say(f"  {os.path.basename(path)}: solution {sol}, D {D:.10g}, 2 pi / omega {float(d):.13f}, table {float(val):.13f} ({how}), relative {rel:+.1e}")
        rows.append([os.path.basename(path), sol, f"{D:.10g}", f"{float(d):.15f}", f"{float(val):.15f}", how, f"{rel:+.2e}"])
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["state", "solution", "D", "period_of_state", "period_of_table", "how", "relative_difference"])
            w.writerows(rows)
    return 0


def main():
    cmd = ARGS[0] if ARGS else ""
    if cmd == "scan":
        return scan(ARGS[1])
    if cmd == "multiplicity":
        return multiplicity(ARGS[1])
    if cmd == "shiftmap":
        return shiftmap(ARGS[1])
    if cmd == "periods":
        return periods()
    if cmd == "table":
        return table()
    if cmd == "check":
        return check()
    raise SystemExit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
