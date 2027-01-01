#!/usr/bin/env python3
"""Tie the headline numbers quoted in README.md, the paper and the proof notes to the files they come from.

Each check recomputes a quoted number from its source (a data file, a log, a saved run, or arithmetic on other quoted
numbers), compares it at the quoted precision, and confirms that the quoted text is really in the documents. Numbers
are compared as numbers, never as formatted strings. `--selftest` proves every check can fail: it shifts each
recomputed value by one unit in the last quoted digit and demands that the check then rejects it, and it reruns the
checks listed in MUTATIONS with one input changed (rt_delta_d4: Reiterer-Trubowitz's 2K + 1e-20) and demands that they
fail. `--full` adds the slow checks (the Delta_inf fit grid, about 5 minutes).

    python3 check_numbers.py [--selftest] [--full]       # exit status 0 only if every check passes
    python3 check_numbers.py --lowD-tilted [--selftest]   # the low-D figures' new numbers alone (notes/LOWD_FIGURES.md)
    python3 check_numbers.py --order[=15,30,60,100] [--fprec=128,512] [--only=a,b] [--mutate=no_own:a,b]   # see below

Each check starts at 15 digits of mpmath and 53 bits of python-flint (BASE_DPS, BASE_FLINT_PREC), or at the precision its
`@check(dps=, fprec=)` declares, and leaves both as it found them, so no check depends on what the checks before it set. `--order`
reruns every check with each start precision forced (digits by default, bits with --fprec) and exits 1 if any item's value
(repr) differs from the natural run's. `--mutate=no_own:NAME` drops NAME's declaration from the forced runs, the control that
must fail; --selftest runs it for every declaration, and the forced run at 100 digits for every check.
"""
import contextlib
import csv
import functools
import glob
import json
import math
import os
import re
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
DOCS = {name: open(os.path.join(ROOT, name), encoding="utf-8").read()
        for name in ("README.md", "paper/physics/main.tex", "paper/math/main.tex", "proof/A_certify.md", "GAMMA.md",
                     "notes/PLANTED_SELECTION.md", "notes/PROOF_QUEUE.md", "proof/P5_scope.md",
                     "notes/QUAD_DOUBLE.md",
                     "notes/SOLVER_HP.md", "notes/LOW_D.md", "notes/LOWD_FIGURES.md", "notes/INNER_STOKES.md", "notes/FORMULA_FORMS.md", "notes/LARGE_D_WALL.md",
                     "notes/ECHO_ANALOGUES.md", "notes/REVIEW_GHMG25.md", "notes/MODE_COUNT.md", "matter/SIGMA_DSS.md",
                     "notes/HELD_HARMONICS.md", "notes/CONSISTENCY_AUDIT.md", "PROOF.md", "notes/FIRST_ORDER.md",
                     "matter/CSS.md", "matter/SIGMA.md", "ALGORITHM.md", "notes/FACTORED_HORIZON.md", "proof/B_chain.md", "proof/B1_path_review.md", "proof/B1_ustar.md", "proof/B1_ustar_M_second.md", "proof/B1_ustar_E4_review.md", "proof/C_selection.md",
                     "proof/A_M2.md", "proof/D_entire.md", "notes/HARMONY.md", "matter/ELL.md", "proof/A_lemmas_M.md", "notes/LIT_REVIEW.md",
                     "notes/DINF_ANALYTIC.md", "notes/EEG_PROFILE.md", "notes/RT_FORMULATION.md", "proof/A_M.md", "notes/ERR_SCATTER.md", "notes/DINF_WINDOW.md", "notes/FORMULA_REFIT.md", "notes/LADDER_BAND.md",
                     "notes/BIAS.md", "notes/TAYLOR_DISCS.md", "notes/LIT_GAPS_EEG.md", "notes/QUADRATIC_FORMULA.md", "notes/P6_scope.md",
                     "notes/DINF_FITS.md", "notes/PUBLISHED_WORK.md", "proof/A_all_modes_box.md", "notes/FACTORED_FORM_S.md", "notes/RT_LOW_END.md")}

# The README's methods, large-D theory, selection rule and reproduction sections live in these files; a quote checked
# against "README.md" may sit in any of them.
README_PARTS = ("METHODS.md", "LARGE_D.md", "SELECTION.md", "REPRODUCE.md")
for _name in README_PARTS:
    DOCS[_name] = open(os.path.join(ROOT, _name), encoding="utf-8").read()
README_FILES = {n: DOCS[n] for n in ("README.md",) + README_PARTS}
DOCS["README.md"] = "\n".join(README_FILES.values())

# Quotes that stand in more than one of those files. Every file named must hold the quote, and a quote found twice that is
# not listed fails, since an error in one copy would hide behind the other.
README_TWICE = {
    "| 4 | 3.445452402 | 0.37396072 |": ("README.md", "METHODS.md"),
    "| 5 | 3.2217019446 | 0.413126936 |": ("README.md", "METHODS.md"),
    "3.0324": ("README.md", "LARGE_D.md"),
    "0.758/n": ("README.md", "LARGE_D.md"),
    "0.999228": ("LARGE_D.md", "SELECTION.md"),
}


def quoted_in(doc, text):
    if doc != "README.md":
        return text in DOCS[doc]
    found = tuple(n for n, s in README_FILES.items() if text in s)
    return bool(found) and found == README_TWICE.get(text, found[:1])


def chain_fit_rows():
    """the chain's own rows: the chain_fit rows of hp/data/delta_all.csv and those a ladder row outranks at their D (hp/data/delta_replaced.csv)"""
    import csv as _csv
    out = []
    for f in ("delta_all.csv", "delta_replaced.csv"):
        p = os.path.join(ROOT, "hp/data", f)
        if os.path.exists(p):
            out += [r for r in _csv.DictReader(open(p)) if r["kind"] == "chain_fit"]
    return out


def rnd(x, places):
    return float(f"{x:.{places}f}")


CHECKS = []

# Every check starts at the same precision, whatever the checks before it left. A check that needs more declares it with
# check(dps=, fprec=), and nothing a check or a module it imports sets outlives it. --order forces other starts.
BASE_DPS = 15           # mpmath digits
BASE_FLINT_PREC = 53    # python-flint bits
NO_OWN = set()          # checks that start at the base although they declare their own: --order's control for each declaration


@contextlib.contextmanager
def starting_precision(dps=None, fprec=None):
    """mpmath's and python-flint's precision for a block: dps digits and fprec bits, else BASE_DPS and BASE_FLINT_PREC. Both
    are put back as they were when the block ends, however it ends"""
    import mpmath
    try:
        from flint import ctx as fctx
    except ImportError:
        fctx = None
    saved = mpmath.mp.prec, fctx.prec if fctx else None
    mpmath.mp.dps = BASE_DPS if dps is None else dps
    if fctx:
        fctx.prec = BASE_FLINT_PREC if fprec is None else fprec
    try:
        yield
    finally:
        mpmath.mp.prec = saved[0]
        if fctx:
            fctx.prec = saved[1]


def scoped(fn=None, *, dps=None, fprec=None):
    """fn runs under starting_precision, with its declared dps and fprec unless its name is in NO_OWN"""
    def wrap(fn):
        @functools.wraps(fn)
        def run(*args, **kw):
            own = fn.__name__ not in NO_OWN
            with starting_precision(dps if own else None, fprec if own else None):
                return fn(*args, **kw)
        run.own_precision = {k: v for k, v in (("dps", dps), ("fprec", fprec)) if v is not None}
        return run
    return wrap(fn) if fn else wrap


def check(fn=None, **own):
    """register a check; it starts at the base precision, or at its own: check(dps=60) for 60 digits, check(fprec=320) for
    320 bits of python-flint"""
    def register(fn):
        run = scoped(fn, **own)
        CHECKS.append(run)
        return run
    return register(fn) if fn else register


def cut_in(r):
    """the freezing cut c(D) (hp/freezing_cut.py, #1176) that the err of a qd or pinned row of hp/data/delta_all.csv at
    D 67.7 to 73.3 contains, read from the table of the cut and not from the row's err_kind"""
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import freezing_cut
    return freezing_cut.at(float(r["D"]))


def base_kind(r):
    """the err_kind of a row of hp/data/delta_all.csv without the freezing cut's suffix"""
    return r["err_kind"].removesuffix(" + cut")


def delta_all_rows(precut=False):
    """the rows of hp/data/delta_all.csv. precut gives the qd and pinned rows as they were before the freezing cut entered
    their err (#1176): --selftest reruns the checks of the cut with it (MUTATIONS) and demands that they fail"""
    import csv
    rows = list(csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_all.csv"))))
    if precut:
        for r in rows:
            if r["err_kind"].endswith(" + cut"):
                kernel = r["err_kind"] == "kernel + cut"
                r["err"] = "2.4e-23" if kernel else f"{max(float(r['err']) - cut_in(r), 0.0):.1e}"
                r["err_kind"] = base_kind(r)
    return rows


# Each check returns a list of items (label, computed value, quoted value, unit, documents-and-texts).
# An item passes when |computed - quoted| <= unit/2 (the quoted value is the computed one rounded) and every text is
# present in its document.

@check
def lemma_lc_theta():
    """lemma LC's contraction constant, from the certificate's log b8m_lc_K4.log (its JSON line's lip.theta) (#894)"""
    rec = json.loads(open(os.path.join(ROOT, "solver/proof/b8m_lc_K4.log")).readline())
    txt = [("proof/B_chain.md", "give Mv ≤ θv with θ = 0.7355")]
    return [("lemma LC's theta", rec["lip"]["theta"], 0.7355, 1e-4, txt),
            ("lemma LC's floored entries", rec["lip"]["floored"], 1204, 1,
             [("proof/B_chain.md", "1204 entries are at this floor")])]


@check
def b7_chain():
    """proof/B_chain.md 8.2-8.3: Lemma P's enclosure (b7_box.json, b7_adjoint.json) and B7's constants (b7_ift.json for
    d0 = 1e7, the logs of d0 = 0 and 1e6); bounds are the computed value rounded outward (#1158)"""
    D = os.path.join(ROOT, "solver/proof")
    box, adj, ift = (json.load(open(os.path.join(D, f"b7_{n}.json"))) for n in ("box", "adjoint", "ift"))
    first = open(os.path.join(D, "b7_ift.log")).readline()
    ell0 = float(re.search(r"l~0 part ([0-9.e+-]+),", first).group(1))
    lnc7 = {}
    for d0 in ("0", "1e6"):
        m = re.search(r"C7 = ([0-9.e+]+) = e\^([0-9.]+)", open(os.path.join(D, f"b7_ift_d0_{d0}.log")).read())
        lnc7[d0] = (float(m.group(1)), float(m.group(2)))
    B = "proof/B_chain.md"
    up = lambda x, k: math.ceil(x * 10 ** k) / 10 ** k
    return [("chi's relative radius", adj["chi_rad_rel"], 1.95e-4, 1e-6, [(B, "relative radius 1.95×10⁻⁴)")]),
            ("box state radius", box["state_rad"], 8.3e-9, 1e-10, [(B, "state radius 8.3×10⁻⁹;")]),
            ("sup of the l-tilde norm", up(ift["lnorm"], 9), 1.626e-6, 1e-9, [(B, "\\le 1.626\\times10^{-6}")]),
            ("its l-tilde0 part", ell0, 1.139e-6, 1e-9, [(B, "ℓ̃₀ part 1.139×10⁻⁶")]),
            ("derivative bound", up(ift["dl"], 1), 162.6, 0.1, [(B, "\\le 162.6")]),
            ("norm of J(X)^-1", up(ift["invJ"], 1), 44.4, 0.1, [(B, "‖J(X)⁻¹‖ ≤ 44.4.")]),
            ("min of |J_D| on the boundary", ift["minbd"], 2.63e-11, 1e-13, [(B, "≥ 2.63×10⁻¹¹ (from")]),
            ("ln n0", ift["ln_n0"], 89.75, 0.01, [(B, "n₀ = e^{89.75}")]),
            ("C7 / 1e29", ift["C7"] / 1e29, 2.90, 0.01, [(B, "C₇ = 2.90×10²⁹ = e^{67.84}")]),
            ("ln C7", ift["lnC7"], 67.84, 0.01, [(B, "C₇ = 2.90×10²⁹ = e^{67.84}")]),
            ("C7 for d0 = 0", lnc7["0"][0] / 1e29, 2.8265, 1e-4, [(B, "C₇ = 2.8265×10²⁹ and 2.8318×10²⁹")]),
            ("C7 for d0 = 1e6", lnc7["1e6"][0] / 1e29, 2.8318, 1e-4, [(B, "C₇ = 2.8265×10²⁹ and 2.8318×10²⁹")]),
            ("ln C7 of both, rounded up", up(max(v[1] for v in lnc7.values()), 2), 67.82, 0.01,
             [(B, "both below e^{67.82}")])]


@check
def b7_flow_chain():
    """proof/B_chain.md 16: the exact-flow chain at u* = 0.00850084 (b5_flow_u0.0085.json, b5_jump_flow_u0.0085.json,
    b7_ift_flow_u0.0085.json); bounds are rounded outward (#366)"""
    B = "proof/B_chain.md"
    flow, jump, ift = (json.load(open(os.path.join(ROOT, "solver/proof", f"{n}_u0.0085.json"))) for n in ("b5_flow", "b5_jump_flow", "b7_ift_flow"))
    up = lambda x, k: math.ceil(x * 10 ** k) / 10 ** k
    return [("ln n0", ift["ln_n0"], 84.60, 0.01,
             [(B, "n₀ = e^{84.60}"), ("proof/C_selection.md", "n₀ = e^{84.60}")]),
            ("ln C7", up(ift["lnC7"], 2), 62.71, 0.01,
             [(B, "e^{62.71}/n"), ("proof/C_selection.md", "e^{62.71}/n")]),
            ("C7 / 1e27", up(ift["C7"] / 1e27, 4), 1.7136, 1e-4, [(B, "C₇ = 1.7136×10²⁷ = e^{62.709}")]),
            ("ln C_E", up(jump["lnCE"], 3), 71.757, 1e-3, [(B, "C_E = e^{71.757}")]),
            ("the flow's sum of x_Phi", up(flow["xPhi_sum"], 1), 8605.2, 0.1, [(B, "Σ_μ x_{Φ,μ} = **8605.2**")])]


@check
def b7_path_chain():
    """proof/B_chain.md 17.6 and proof/B1_path_review.md: the thresholds of the path chain at u* = 0.00919681
    and from its second implementation, whose threshold must not be above it; bounds are rounded outward (#366)"""
    B, R = "proof/B_chain.md", "proof/B1_path_review.md"
    ift, ift2 = (json.load(open(os.path.join(ROOT, "solver/proof", f"{n}_u0.00919681.json"))) for n in ("b7_ift_cont_path_Kf_L79", "b5_path_review_ift"))
    up = lambda x, k: math.ceil(x * 10 ** k) / 10 ** k
    return [("ln n0", max(ift["ln_n0"], ift2["ln_n0"]), 79.55, 0.01,
             [(B, "n₀ = e^{79.55}"), ("proof/C_selection.md", "n₀ = e^{79.55}")]),
            ("ln C7", up(max(ift["lnC7"], ift2["lnC7"]), 2), 58.29, 0.01,
             [(B, "e^{58.29}/n"), ("proof/C_selection.md", "e^{58.29}/n")]),
            ("ln n0, second implementation", ift2["ln_n0"], 79.40, 0.01, [(R, "n₀ = e^{79.40}")]),
            ("ln C7, second implementation", ift2["lnC7"], 58.103, 1e-3, [(R, "C₇ = e^{58.103}")])]


@check
def b1_ustar_chain():
    """proof/B1_ustar.md: Theorem B(1)'s threshold where it is quoted, from chain E7's records (u* = 0.01359556, lemma S's tight ball, R_Phi per
    panel). It is the largest of the ln n its records assume, B7's, the one from which J1's split closes, and (M)'s by both programs; bounds
    are rounded outward (#366)"""
    U, S = "proof/B1_ustar.md", "proof/B1_ustar_M_second.md"
    rec = lambda n: json.load(open(os.path.join(ROOT, "solver/proof", f"b1_ustar_{n}.json")))
    ift, path = rec("E7_ift"), rec("E7_b5_path")
    m1, m2 = (next(r for r in rec(n)["rows"] if r["chain"] == "E7") for n in ("E7_M_rev", "E7_M_second"))
    n0 = max((path[0] if isinstance(path, list) else path)["n0exp"], ift["ln_n0"], rec("E7_jscan")["split"]["ln_n"], m1["ln_n1"], m2["ln_n1"])
    c = next(r for r in rec("M_second")["rows"] if r["chain"] == "C")
    up = lambda x, k: math.ceil(x * 10 ** k) / 10 ** k
    return [("ln n0", n0, 62.5, 0.01, [(U, "n₀ = e^{62.5}"), ("proof/B_chain.md", "n₀ = e^{62.5}"), ("README.md", "n ≥ e<sup>62.5</sup>"),
                                       ("PROOF.md", "n ≥ e^{62.5}"), ("proof/C_selection.md", "n₀ = e^{62.5}")]),
            ("ln C7", up(ift["lnC7"], 2), 41.12, 0.01, [(U, "C₇ = e^{41.12}"), ("proof/B_chain.md", "e^{41.12}/n"), ("README.md", "e<sup>41.12</sup>/n"),
                                                        ("PROOF.md", "≤ e^{41.12}/n"), ("proof/C_selection.md", "≤ e^{41.12}/n")]),
            ("(M)'s growth exponent at E7, second program", up(m2["G"], 2), 24.81, 0.01, [(U, "G 24.81")]),
            ("(M)'s growth exponent at C, second program", up(c["G"], 2), 22.83, 0.01, [(S, "22.83; 27.93")]),
            ("(M)'s ln(bound / half ball) at C, second program", up(c["ln_ratio"], 2), -26.48, 0.01, [(S, "−26.48; −23.48")])]


@check
def data_points():
    rows = [r for r in list(open(os.path.join(ROOT, "hp/data/delta_dd.csv")))[1:] if ",lowD" not in r]
    D = [float(r.split(",")[0]) for r in rows]
    txt = [("README.md", "Δ is computed at 1199 points from D = 8.25 to 67.77"),
           ("README.md", "The 857 points up to D = 61.03 fit")]
    fit = [d for d in D if d <= 61.03]
    return [("double-double points", len(D), 1199, 1, txt),
            ("lowest D", min(D), 8.25, 0.01, txt),
            ("highest D", max(D), 67.77, 0.01, txt),
            ("points up to the fits' end", len(fit), 857, 1, txt),
            ("the fits' end", max(fit), 61.03, 0.01, txt)] + solve_times_counts()


def solve_times_counts():
    """notes/SOLVER_HP.md, "How long each D took": the continuation points of hp/data/solve_times.csv, their solve times and the total"""
    import csv
    s = [float(r["seconds"]) for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/solve_times.csv"))) if r["kind"] == "largeD_point"]
    t = [("notes/SOLVER_HP.md", "Newton solve takes 6–130 s, 10.5 h for all 1218 points")]
    return [("continuation points in solve_times.csv", len(s), 1218, 1, t), ("their shortest solve (s)", min(s), 6, 1, t),
            ("their longest solve (s)", max(s), 130, 10, t), ("their total (h)", sum(s) / 3600, 10.5, 0.1, t)]


@check
def formula_dd():
    """README, first graph and "One formula": the rational formula (solver/formula_all.py) against the double-double
    points above the f64 fit's end (hp/data/delta_dd.csv), D = 30.2-67.77"""
    sys.path.insert(0, os.path.join(ROOT, "solver"))
    cwd = os.getcwd()
    os.chdir(os.path.join(ROOT, "solver", "data"))         # formula_all's loaders read the scan files from here
    try:
        import formula_all
        rows = [r.split(",") for r in list(open(os.path.join(ROOT, "hp/data/delta_dd.csv")))[1:]]
        miss = lambda lo, hi: max(abs(formula_all.delta(float(c[0])) - (float(c[1]) + float(c[2]))) for c in rows  # noqa: E731
                                  if lo <= float(c[0]) <= hi and ",lowD" not in ",".join(c))
        err = miss(30.2001, 99.0)
        bands = (miss(8.25, 21.0), miss(21.0, 30.0), miss(30.0, 61.03))
    finally:
        os.chdir(cwd)
    txt = [("README.md", "above D = 30.2 it matches them to 5.8×10⁻⁸"),
           ("notes/FORMULA_FORMS.md", "| 30.2 – 67.77, never seen by the fit | ≤ 5.8×10⁻⁸ |")]
    t2 = [("notes/FORMULA_FORMS.md", "2.7×10⁻⁹ or better on 8.25 ≤ D ≤ 21, 7.5×10⁻⁹ up to D = 30, and 5.8×10⁻⁸ from there to")]
    return [("formula against the double-double points, D 30.2-67.77", err, 5.8e-8, 1e-9, txt),
            ("formula against the double-double points, D 8.25-21", bands[0], 2.7e-9, 1e-10, t2),
            ("formula against the double-double points, D 21-30", bands[1], 7.5e-9, 1e-10, t2),
            ("formula against the double-double points, D 30-61.03", bands[2], 5.8e-8, 1e-9, t2)]


@check
def t79_values():
    """README "Values": Delta and gamma at D = 5, 6, 7, 8 from T79 (hp/data/delta_dd_lowD.csv: Delta at the best M,
    gamma at M = 48), and the M 48 -> 64 changes the text quotes"""
    rows = [r.rstrip("\n").split(",") for r in open(os.path.join(ROOT, "hp/data/delta_dd_lowD.csv")) if r[:1].isdigit()]
    best = {float(c[0]): c for c in rows if c[8] == "1"}
    m64 = {float(c[0]): c for c in rows if c[1] == "64"}
    m96 = {float(c[0]): c for c in rows if c[1] == "96"}
    gam = {float(c[0]): float(c[10]) for c in rows if c[1] == "48" and c[10]}
    delta = lambda D: float(best[D][2]) + float(best[D][3])  # noqa: E731
    txt = [("README.md", "| 5 | 3.2217019446 | 0.413126936 |"), ("README.md", "| 6 | 3.009483220493 | 0.430079481 |"),
           ("README.md", "| 7 | 2.84275320647 | 0.439991242 |"), ("README.md", "| 8 | 2.71179005444440 | 0.446716389 |"),
           ("README.md", "change from M = 48 to 64 is 8.7×10⁻¹² at D = 5, 3×10⁻¹⁴ at 6 and 10⁻²⁰ at 8")]
    return [("Delta(5)", delta(5.0), 3.2217019446, 1e-10, txt), ("Delta(6)", delta(6.0), 3.009483220493, 1e-12, txt),
            ("Delta(7)", delta(7.0), 2.84275320647, 1e-11, txt), ("Delta(8)", delta(8.0), 2.71179005444440, 1e-14, txt),
            ("gamma(5)", gam[5.0], 0.413126936, 1e-9, txt), ("gamma(6)", gam[6.0], 0.430079481, 1e-9, txt),
            ("gamma(7)", gam[7.0], 0.439991242, 1e-9, txt), ("gamma(8)", gam[8.0], 0.446716389, 1e-9, txt),
            ("M 48 -> 64 at D 5", abs(float(m64[5.0][7])), 8.7e-12, 1e-13, txt),
            ("M 48 -> 64 at D 6", abs(float(m64[6.0][7])), 3e-14, 1e-14, txt),
            ("M 48 -> 64 at D 8", math.log10(abs(float(m64[8.0][7]))), -20, 1, txt),
            ("M 64 -> 96 at D 5-7, largest", max(abs(float(m96[D][7])) for D in (5.0, 6.0, 7.0)), 5.2e-14, 1e-15,
             [("README.md", "M = 96 values, 5.2×10⁻¹⁴ or less from M = 64's")])]


@check
def d5_two_codes():
    """README, D = 5 in the comparison with Ecker et al.: the f64 value and its estimate (solver/data_all.py low_d(),
    kc 31, 39, 47 extrapolated geometrically), the double-double values at M = 48 and 64 (hp/compare/dd_D5.log), and
    the gaps between them that the text quotes"""
    sys.path.insert(0, os.path.join(ROOT, "solver"))
    cwd = os.getcwd()
    os.chdir(os.path.join(ROOT, "solver", "data"))         # low_d reads the scan files from here
    try:
        import data_all
        f64, est, _ = data_all.low_d()[5.0]
    finally:
        os.chdir(cwd)
    log = open(os.path.join(ROOT, "hp/compare/dd_D5.log")).read()
    dd = {int(m.group(1)): float(m.group(2)) + float(m.group(3))
          for m in re.finditer(r"^D 5\.0 M (\d+): Delta ([0-9.]+) \(\+([-0-9.e]+)\)", log, re.M)}
    t1 = [("notes/PUBLISHED_WORK.md", "mode count (3.221701945 ± 7×10⁻¹¹, the size of that extrapolation step")]
    t2 = [("notes/PUBLISHED_WORK.md", "collocation points (3.22170194461806,\n    3.22170194462672), which agree with each other to 10⁻¹¹")]
    t3 = [("notes/PUBLISHED_WORK.md", "comes from two independent codes, which agree to 2×10⁻¹⁰")]
    t4 = [("notes/PUBLISHED_WORK.md", "The f64 value lies 1.5×10⁻¹⁰ above the M = 64 value,\n    about twice its estimate")]
    return [("f64 Delta(5)", f64, 3.221701945, 1e-9, t1),
            ("f64 Delta(5) estimate, the extrapolation step", est, 7e-11, 1e-11, t1),
            ("double-double Delta(5) at M 48", dd[48], 3.22170194461806, 1e-14, t2),
            ("double-double Delta(5) at M 64", dd[64], 3.22170194462672, 1e-14, t2),
            ("double-double M 48 - 64 (log10)", math.log10(abs(dd[48] - dd[64])), -11, 1, t2),
            ("largest gap of the two codes, M 48 and 64", max(abs(f64 - dd[48]), abs(f64 - dd[64])), 2e-10, 1e-10, t3),
            ("f64 above double-double M 64", f64 - dd[64], 1.5e-10, 1e-11, t4),
            ("that gap over the f64 estimate", (f64 - dd[64]) / est, 2, 1, t4)]


@check
def qd_values():
    """README, the quad-double Newton: Delta at D = 68.5, 69.5, 70.5 (hp/data/delta_qd.csv, hp/export_qd.py) to the
    double-double digits quoted, and the largest two-start spread there, the difference of the exact sums"""
    rows = {float(c[0]): c for c in (r.rstrip("\n").split(",") for r in open(os.path.join(ROOT, "hp/data/delta_qd.csv"))) if c[0][:1].isdigit()}
    txt = [("notes/SOLVER_HP.md", "Δ(68.5) =\n  1.7899636306159916 − 1.016822×10⁻¹⁶, Δ(69.5) = 1.7879302979617628 + 7.083175×10⁻¹⁷ and Δ(70.5) = 1.7859529321182939 +\n  1.087438×10⁻¹⁶"),
           ("notes/SOLVER_HP.md", "to 3×10⁻²⁸")]
    out = []
    for D, hi, lo in ((68.5, 1.7899636306159916, -1.016822e-16), (69.5, 1.7879302979617628, 7.083175e-17), (70.5, 1.7859529321182939, 1.087438e-16)):
        c = rows[D]
        out += [(f"Delta({D}) hi", float(c[1]), hi, 4e-16, txt), (f"Delta({D}) lo", float(c[2]), lo, 1e-22, txt)]
    out.append(("largest two-start spread at 68.5-70.5", max(float(rows[D][6]) for D in (68.5, 69.5, 70.5)), 3e-28, 0.5e-28, txt))
    return out


@check
def lowD_305():
    """README "Below D = 4": T45's lowest point, D = 3.05 at M = 384, its step from M = 320, and T82's D = 3.045
    (hp/data/delta_dd_lowD.csv, hp/export_lowD.py reading the raw-data folder T82-win)"""
    rows = [r.rstrip("\n").split(",") for r in open(os.path.join(ROOT, "hp/data/delta_dd_lowD.csv")) if r[:1].isdigit()]
    r = [c for c in rows if float(c[0]) == 3.05 and c[1] == "384"][0]
    txt = [("notes/LOW_D.md", "run reached D = 3.05 at M = 320/384, Δ = 2.4849271637881, where the step from M = 320 to 384 is 2.1×10⁻¹¹"),
           ("notes/LOW_D.md", "and the step from 320 to 384 is 2.1×10⁻¹¹, 56 times smaller")]
    step = float(r[7])
    prev = [c for c in rows if float(c[0]) == 3.05 and c[1] == "320"][0]
    r2 = [c for c in rows if float(c[0]) == 3.045 and c[1] == "384"][0]
    t2 = [("notes/LOW_D.md", "reached D = 3.045 at M = 320/384, Δ = 2.4464747274662, with the step from M = 320 to 384 6.7×10⁻¹¹, 3.2 times the step at 3.05")]
    return [("D 3.05 Delta", float(r[2]) + float(r[3]), 2.4849271637881, 1e-13, txt),
            ("D 3.05 step 320 -> 384", abs(step), 2.1e-11, 1e-12, txt),
            ("ratio of the steps 256/320 and 320/384", abs(float(prev[7]) / step), 56, 1, txt),
            ("D 3.045 Delta (T82)", float(r2[2]) + float(r2[3]), 2.4464747274662, 1e-13, t2),
            ("D 3.045 step 320 -> 384", abs(float(r2[7])), 6.7e-11, 1e-12, t2),
            ("ratio of the 3.045 and 3.05 steps 320 -> 384", abs(float(r2[7]) / step), 3.2, 0.1, t2)] + lowD_summary(rows)


def lowD_summary(rows):
    """notes/LOW_D.md Summary, "Since this status": the lowest D of hp/data/delta_dd_lowD.csv, the M it reaches there and the step from the
    next lower M, and D = 4 at M 192. rows are the data rows of that file split at the commas (column 7 is change_from_lower_M)"""
    L = "notes/LOW_D.md"
    low = min(float(c[0]) for c in rows)
    at = [c for c in rows if float(c[0]) == low]
    top = max(at, key=lambda c: int(c[1]))
    d4 = max((c for c in rows if float(c[0]) == 4.0), key=lambda c: int(c[1]))
    t1 = [(L, "the double-double points reach D = 3.04315 (M = 512, 9.1e-13 from M = 384;\n  `hp/data/delta_all.csv`, sections 11–17)")]
    t2 = [(L, "D = 4 is converged at M = 192 (1.1e-22 from M = 160)")]
    prev = max((c for c in at if int(c[1]) < int(top[1])), key=lambda c: int(c[1]))
    return [("lowest D of delta_dd_lowD.csv", low, 3.04315, 1e-5, t1), ("M of the lowest D's best row", int(top[1]), 512, 1, t1),
            ("step from the M below to the best M at the lowest D", abs(float(top[7])), 9.1e-13, 0.1e-13, t1),
            ("the M below the best at the lowest D", int(prev[1]), 384, 1, t1),
            ("highest M at D = 4", int(d4[1]), 192, 1, t2), ("step from M 160 at D = 4", abs(float(d4[7])), 1.1e-22, 0.1e-22, t2)] + tilted_counts() + mchange_floor()


def tilted_counts():
    """notes/LOWD_FIGURES.md 1: the rows, D values and resolved best rows of hp/data/delta_tilted_lowD.csv and their D range"""
    import csv
    tl = list(csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_tilted_lowD.csv"))))
    t = [("notes/LOWD_FIGURES.md", "tilted march, D 3.00884375–3.043: 113 rows, 103 D values, 4 of them resolved")]
    D = [float(r["D"]) for r in tl]
    return [("tilted rows", len(tl), 113, 1, t), ("tilted D values", len(set(D)), 103, 1, t),
            ("tilted best rows that are resolved", sum(r["best"] == "1" and r["resolved"] == "1" for r in tl), 4, 1, t),
            ("tilted lowest D", min(D), 3.00884375, 1e-8, t), ("tilted highest D", max(D), 3.043, 1e-3, t)]


def mchange_floor():
    """notes/LOWD_FIGURES.md 1: the M 320 -> 384 changes from the floor-limited solves, hp/data/delta_mchange_floor_lowD.csv
    (hp/export_mchange_floor.py), their interpolation error and the floor's spread"""
    import csv
    rows = {r["D"]: r for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_mchange_floor_lowD.csv")))}
    f = "notes/LOWD_FIGURES.md"
    a, b, c = rows["3.015"], rows["3.01475"], rows["3.0145"]
    t = [(f, "−4.277×10⁻⁷ at D 3.015 (from its M 320 row), −4.597×10⁻⁷ at D 3.01475")]
    return [("floor M change at D 3.015", float(a["change_from_lower_M"]), -4.277e-7, 1e-10, t),
            ("floor M change at D 3.01475", float(b["change_from_lower_M"]), -4.597e-7, 1e-10, t),
            ("floor M change at D 3.0145", float(c["change_from_lower_M"]), -4.643e-7, 1e-10,
             [(f, "−4.643×10⁻⁷ at D 3.0145 (from its M 320 row)")]),
            ("its interpolation error", float(b["interp_err"]), 2.4e-10, 1e-11, [(f, "bracketing rows\nis 2.4×10⁻¹⁰")]),
            ("the floor's spread", max(float(r["floor_spread"]) for r in rows.values()), 8.0e-12, 1e-13,
             [(f, "Δ moves at most 8.0×10⁻¹² over the states")])]


@check
def lowD_limits():
    """notes/LOWD_FIGURES.md, "Two readings of the limit D → 3", and Eq. (110) in the README: our polynomial in sqrt(D - 3) (hp/plot_lowD_values.C_DELTA)
    against Ecker et al.'s power law and scaling exponent (hp/data/published_lowD_limits.json) at D = 3.04375, 3.02
    and 3.005, and the T105 point's Delta (hp/data/delta_dd_lowD.csv at D = 3.04375, the best M)"""
    import json
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    from plot_lowD_values import C_DELTA, formula
    lim = json.load(open(os.path.join(ROOT, "hp/data/published_lowD_limits.json")))
    e, sc, p305 = lim["EEGJ2026_eq110"], lim["EEGJ2026_scaling"], lim["EEGJ2026_D3.05"]
    pw = lambda D: e["a"] * (D - 3) ** e["alpha"]  # noqa: E731
    sl = lambda D: p305["Delta"] / (p305["D"] - 3) ** sc["alpha"] * (D - 3) ** sc["alpha"]  # noqa: E731
    txt = [("notes/LOWD_FIGURES.md", "| 2.4364 | 2.4265 | 2.3826 |"), ("notes/LOWD_FIGURES.md", "| 3.02 | 2.20 | 2.16 | 1.88 |"), ("notes/LOWD_FIGURES.md", "| 3.005 | 1.96 | 1.75 | 1.24 |")]
    rows = [r.rstrip("\n").split(",") for r in open(os.path.join(ROOT, "hp/data/delta_dd_lowD.csv")) if r[:1].isdigit()]
    t105 = sorted([c for c in rows if float(c[0]) == 3.04375], key=lambda c: int(c[1]))
    out = [("ours at 3.04375", formula(C_DELTA, 3.04375), 2.4364, 1e-4, txt),
           ("power law at 3.04375", pw(3.04375), 2.4265, 1e-4, txt),
           ("ours at 3.02", formula(C_DELTA, 3.02), 2.20, 0.01, txt),
           ("power law at 3.02", pw(3.02), 2.16, 0.01, txt),
           ("ours at 3.005", formula(C_DELTA, 3.005), 1.96, 0.01, txt),
           ("power law at 3.005", pw(3.005), 1.75, 0.01, txt),
           ("exponent 0.3 at 3.04375", sl(3.04375), 2.3826, 1e-4, txt),
           ("exponent 0.3 at 3.02", sl(3.02), 1.88, 0.01, txt),
           ("exponent 0.3 at 3.005", sl(3.005), 1.24, 0.01, txt),
           ("Eq. (110) as quoted", e["a"], 3.88, 1e-9, [("README.md", "Δ ≈ 3.88 (D − 3)^0.15")]),
           ("Bland 2007 point, thesis Table 4.4", lim["Bland2007_D3.02"]["Delta"], 2.083, 1e-9, [("notes/LOWD_FIGURES.md", "Δ = 2.083 ± 0.024")])]
    if t105:
        out.append(("T105 Delta at 3.04375 (M %s)" % t105[-1][1], float(t105[-1][2]) + float(t105[-1][3]), 2.436459, 1e-6,
                    [("notes/LOWD_FIGURES.md", "the T105 leg, M = 384, Δ = 2.436459")]))
    return out


# The published gamma, Delta and wiggle periods below D = 14 (#620, #629), as copied from the papers' arXiv sources and
# Bland's thesis (its page images): ref, D,
# quantity, lower and upper end (equal unless a range), uncertainty. A frozen copy of hp/compare_gamma_published.py's
# rows, which guards the CSV against later edits; that copy's fidelity to the papers is the producer's --verify.
PUBLISHED_GAMMA = """
GCD1999 6 gamma 0.424 0.424 none_stated; GCD1999 6 gamma_mass 1.27 1.27 none_stated
GCD1999 6 Delta 3.03 3.03 none_stated; Birukou2002 4 gamma 0.36 0.36 none_stated
Birukou2002 4 gamma 0.35 0.35 none_stated; Birukou2002 5 gamma 0.41 0.41 none_stated
Birukou2002 5 gamma 0.52 0.52 none_stated; Birukou2002 5 gamma 0.49 0.49 none_stated
Birukou2002 6 gamma 0.44 0.44 none_stated; Birukou2002 6 gamma 0.41 0.41 none_stated
Husain2003 4 gamma 0.370 0.375 range; Husain2003 4 gamma 0.37 0.38 range; Husain2003 4 gamma 0.37 0.39 range
Husain2003 4 gamma 0.36 0.38 range; Husain2003 4 gamma 0.37 0.38 range; Husain2003 4 gamma 0.36 0.38 range
Husain2003 4 gamma 0.37 0.40 range; Husain2003 4 gamma 0.3738 0.3738 none_stated
Husain2003 4 Delta 3.5 3.5 none_stated; SO2005 4 Delta 3.37 3.37 2%; SO2005 4 gamma 0.372 0.372 1%
SO2005 5 Delta 3.19 3.19 2%; SO2005 5 gamma 0.408 0.408 2%; SO2005 5 Delta_half 1.6 1.6 none_stated
SO2005 6 Delta 3.01 3.01 2%; SO2005 6 gamma 0.422 0.422 2%; SO2005 7 Delta 2.83 2.83 2%
SO2005 7 gamma 0.429 0.429 2%; SO2005 7 Delta_half 1.41 1.41 none_stated; SO2005 8 Delta 2.70 2.70 3%
SO2005 8 gamma 0.436 0.436 2%; SO2005 9 Delta 2.61 2.61 3%; SO2005 9 gamma 0.442 0.442 2%
SO2005 10 Delta 2.55 2.55 3%; SO2005 10 gamma 0.447 0.447 3%; SO2005 11 Delta 2.51 2.51 3%
SO2005 11 gamma 0.44 0.44 3%; Bland2005 3.5 gamma 0.349 0.349 +-0.003; Bland2005 4 gamma 0.374 0.374 +-0.002
Bland2005 4 Delta 3.40 3.40 +-0.1; Bland2005 5 gamma 0.412 0.412 +-0.004; Bland2005 5 Delta 3.10 3.10 +-0.1
Bland2005 6 gamma 0.430 0.430 +-0.003; Bland2005 6 Delta 2.98 2.98 +-0.1; Bland2005 7 gamma 0.441 0.441 +-0.004
Bland2005 7 Delta 2.96 2.96 +-0.1; Bland2005 8 gamma 0.446 0.446 +-0.004; Bland2005 8 Delta 2.77 2.77 +-0.1
Bland2005 9 gamma 0.453 0.453 +-0.003; Bland2005 9 Delta 2.63 2.63 +-0.1; Bland2005 10 gamma 0.456 0.456 +-0.004
Bland2005 10 Delta 2.50 2.50 +-0.1; Bland2005 11 gamma 0.459 0.459 +-0.004; Bland2005 11 Delta 2.46 2.46 +-0.1
Bland2005 12 gamma 0.462 0.462 +-0.005; Bland2005 12 Delta 2.44 2.44 +-0.1; Bland2005 13 gamma 0.463 0.463 +-0.004
Bland2005 13 Delta 2.40 2.40 +-0.1; Bland2005 14 gamma 0.465 0.465 +-0.004; BK2007 5 gamma 0.4131 0.4131 +-0.0001
BK2007 5 Delta 3.225 3.225 +-0.003; BK2007 5 gamma 0.4130 0.4130 +-0.0001; BK2007 5 Delta 3.2264 3.2264 +-0.0005
BK2007 5 gamma 0.4130 0.4130 +-0.0001; BK2007 5 Delta 3.2230 3.2230 +-0.0006; BK2007 5 gamma 0.4131 0.4131 +-0.0001
BK2007 5 Delta 3.2223 3.2223 +-0.0006; BK2007 5 gamma 0.4131 0.4131 +-0.0001; BK2007 5 Delta 3.2264 3.2264 +-0.0004
BK2007 5 gamma 0.4131 0.4131 +-0.0001; BK2007 5 Delta 3.2246 3.2246 +-0.0005; BK2007 5 gamma 0.4131 0.4131 +-0.0003
BK2007 5 gamma 0.4133 0.4133 +-0.0004; TK2011 4 gamma 0.378 0.378 +-0.002; TK2011 4 T 4.4 4.4 +-0.3
TK2011 4 gamma 0.379 0.379 +-0.002; TK2011 4 T 4.4 4.4 +-0.2; TK2011 5 gamma 0.413 0.413 +-0.002
TK2011 5 T 3.9 3.9 +-0.8; TK2011 5 gamma 0.416 0.416 +-0.002; TK2011 5 T 3.7 3.7 +-0.4
TK2011 6 gamma 0.429 0.429 +-0.003; TK2011 6 T 3.4 3.4 +-0.3; TK2011 6 gamma 0.428 0.428 +-0.002
TK2011 6 T 3.3 3.3 +-0.2; TK2011 7 gamma 0.440 0.440 +-0.005; TK2011 7 T 3.1 3.1 +-0.1
TK2011 7 gamma 0.440 0.440 +-0.006; TK2011 7 T 3.1 3.1 +-0.4; TK2011 8 gamma 0.44 0.44 +-0.02
TK2011 8 T 3.0 3.0 +-0.1; PVG2022 5 gamma 0.415 0.415 none_stated; PVG2022 5 Delta_half 1.6 1.6 none_stated
PVG2022 5 gamma 0.413 0.413 none_stated; PVG2022 5 gamma 0.4131 0.4131 none_stated
PVG2022 5 T_log10 1.7 1.7 none_stated; PVG2022 5 gamma 0.41 0.41 none_stated
Bland2007 4.5 gamma 0.3984 0.3984 +-0.0014; Bland2007 5 gamma 0.4119 0.4119 +-0.0037; Bland2007 6 gamma 0.4302 0.4302 +-0.0042
Bland2007 7 gamma 0.4405 0.4405 +-0.0058; Bland2007 8 gamma 0.4459 0.4459 +-0.0054; Bland2007 9 gamma 0.4524 0.4524 +-0.0054
Bland2007 10 gamma 0.4562 0.4562 +-0.0060; Bland2007 11 gamma 0.4588 0.4588 +-0.0053; Bland2007 12 gamma 0.4616 0.4616 +-0.0067
Bland2007 13 gamma 0.4639 0.4639 +-0.0089; Bland2007 14 gamma 0.4645 0.4645 +-0.0052; Bland2007 4.5 Delta 3.30 3.30 +-0.1
Bland2007 5 Delta 3.10 3.10 +-0.1; Bland2007 6 Delta 2.98 2.98 +-0.1; Bland2007 7 Delta 2.96 2.96 +-0.1
Bland2007 8 Delta 2.77 2.77 +-0.1; Bland2007 9 Delta 2.63 2.63 +-0.1; Bland2007 10 Delta 2.50 2.50 +-0.1
Bland2007 11 Delta 2.46 2.46 +-0.1; Bland2007 12 Delta 2.44 2.44 +-0.1; Bland2007 13 Delta 2.40 2.40 +-0.1
"""

PUBLISHED_GAMMA_NOTE = {   # notes/REVIEW_GHMG25.md section 8: values, within their uncertainty, largest |diff| and its unit
    "GCD1999": ("| Garfinkle, Cutler & Duncan 1999 | 3 | 0 | 2.05×10⁻² (Δ(6)) |", 3, 0, 2.05e-2, 1e-4),
    "Birukou2002": ("| Birukou et al. 2002 | 7 | 1 | 1.07×10⁻¹ (γ(5), Gaussian data) |", 7, 1, 1.07e-1, 1e-3),
    "Husain2003": ("| Husain et al. 2003 | 9 | 7 | 5.45×10⁻² (Δ(4), Λ = −5, \"a rough estimate\") |", 9, 7, 5.45e-2, 1e-4),
    "SO2005": ("| Sorkin & Oren 2005 | 18 | 12 | 7.55×10⁻² (Δ(4)) |", 18, 12, 7.55e-2, 1e-4),
    "Bland2005": ("| Bland et al. 2005 | 22 | 19 | 1.22×10⁻¹ (Δ(5)) |", 22, 19, 1.22e-1, 1e-3),
    "BK2007": ("| Bland & Kunstatter 2007 | 14 | 7 | 4.70×10⁻³ (Δ(5), N = 512 and 1536) |", 14, 7, 4.70e-3, 1e-5),
    "TK2011": ("| Taves & Kunstatter 2011 | 18 | 12 | 2.07×10⁻¹ (T(4)) |", 18, 12, 2.07e-1, 1e-3),
    "PVG2022": ("| Porto Veronese & Gundlach 2022 | 6 | 5 | 1.09×10⁻² (Δ_Ψ(5)) |", 6, 5, 1.09e-2, 1e-4),
    "Bland2007": ("| Bland, thesis 2007 | 21 | 19 | 1.22×10⁻¹ (Δ(5)) |", 21, 19, 1.22e-1, 1e-3),
}


@check
def published_gamma():
    """notes/REVIEW_GHMG25.md, section 8 and D1, D8 and row 13: hp/data/gamma_published_compare.csv
    (hp/compare_gamma_published.py). Every published value and stated uncertainty against PUBLISHED_GAMMA, to one unit of
    its last printed digit; our value against the data files; diff and within recomputed; the counts the note quotes."""
    import csv
    num = lambda s: float(s.strip("+-%")) if re.fullmatch(r"[+-]*[0-9.]+%?", s.strip()) else float("nan")  # noqa: E731
    unit = lambda s: 10.0 ** -len(s.strip("+-%").partition(".")[2])  # noqa: E731
    want, seen = {}, {}
    for e in (e.split() for e in PUBLISHED_GAMMA.replace("\n", ";").split(";") if e.strip()):
        k = (e[0], float(e[1]), e[2])
        want[k + (seen.get(k, 0),)] = e[3:]
        seen[k] = seen.get(k, 0) + 1
    # ours, read here from the data files and not through the producer
    gam = {}
    for r in csv.DictReader(l for l in open(os.path.join(ROOT, "hp/data/delta_dd_lowD.csv")) if not l.startswith("#")):
        if r["gamma"]:
            gam.setdefault(float(r["D"]), {})[int(r["M"])] = float(r["gamma"])
    gam = {D: byM[max(byM)] for D, byM in gam.items()}
    for fn in ("hp/data/gamma_dd.jsonl", "hp/data/local/gamma_dd.jsonl"):
        for l in open(os.path.join(ROOT, fn)):
            j = json.loads(l)
            if "gamma" in j:
                gam.setdefault(j["D"], j["gamma"])
    dl = {float(r["D"]): sum(float(r[f"Delta_q{i}"] or 0) for i in range(4))
          for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_all.csv")))}
    f = {"gamma": lambda D: gam[D], "gamma_mass": lambda D: (D - 3) * gam[D], "Delta": lambda D: dl[D],
         "Delta_half": lambda D: dl[D] / 2, "T": lambda D: dl[D] / (2 * gam[D]),
         "T_log10": lambda D: dl[D] / (2 * math.log(10) * gam[D])}
    rows = list(csv.DictReader(open(os.path.join(ROOT, "hp/data/gamma_published_compare.csv"))))
    out, seen, bad_ours, bad_diff, bad_within, by_ref, diffs = [], {}, 0, 0, 0, {}, {}
    for r in rows:
        k = (r["published_ref"], float(r["D"]), r["quantity"])
        n = seen.get(k, 0)
        seen[k] = n + 1
        lo, hi, unc = want.get(k + (n,), ("nan", "nan", "none_stated"))
        lab = f"{k[0]} {k[2]}({r['D']}) #{n + 1}"
        out.append((lab, num(r["published_lo"]), num(lo), unit(lo), []))
        if hi != lo:
            out.append((lab + " upper end", num(r["published_hi"]), num(hi), unit(hi), []))
        if unc not in ("none_stated", "range"):
            out.append((lab + " uncertainty", num(r["published_unc"]), num(unc), unit(unc), []))
        v = (num(lo) + num(hi)) / 2
        ua = ((num(hi) - num(lo)) / 2 if unc == "range" else 0.5 * unit(lo) if unc == "none_stated" else
              num(unc) / 100 * v if unc.endswith("%") else num(unc))
        ours = float(r["ours"])
        bad_ours += not abs(ours - f[k[2]](k[1])) <= 1e-10
        d = ours - v
        bad_diff += not abs(float(r["diff"]) - d) <= 0.5 * 10 ** (math.floor(math.log10(abs(d))) - 2) * (1 + 1e-6)
        bad_within += (r["within"] == "yes") != (abs(d) <= ua * (1 + 1e-9))
        c = by_ref.setdefault(k[0], [0, 0, 0.0])
        c[0] += 1
        c[1] += abs(d) <= ua * (1 + 1e-9)
        c[2] = max(c[2], abs(d))
        diffs.setdefault(k, []).append(d)
    out += [("rows of the CSV", len(rows), 118, 1, [("notes/REVIEW_GHMG25.md", "(118 values)")]),
            ("entries of PUBLISHED_GAMMA", len(want), 118, 1, []),
            ("rows whose ours differs from the data files by more than 1e-10", bad_ours, 0, 1, []),
            ("rows whose diff is not ours minus the published value", bad_diff, 0, 1, []),
            ("rows whose within is not |diff| <= the uncertainty", bad_within, 0, 1, [])]
    note = "notes/REVIEW_GHMG25.md"
    for ref, (text, n, k, m, u) in PUBLISHED_GAMMA_NOTE.items():
        c = by_ref.get(ref, [0, 0, float("nan")])
        out += [(f"{ref} values", c[0], n, 1, [(note, text)]), (f"{ref} within", c[1], k, 1, [(note, text)]),
                (f"{ref} largest |diff|", c[2], m, u, [(note, text)])]
    g6 = diffs[("GCD1999", 6.0, "gamma")][0]
    bland = max(abs(d) for (ref, D, q), ds in diffs.items() if ref == "Bland2005" and q == "gamma" and D >= 4 for d in ds)
    out += [("D1: gamma(6) above 0.424", g6, 0.0061, 1e-4, [(note, "0.0061 (1.4%) higher")]),
            ("D1: the same, percent", 100 * g6 / 0.424, 1.4, 0.1, [(note, "0.0061 (1.4%) higher")]),
            ("D8: Bland-Kunstatter Delta(5) above ours", -diffs[("BK2007", 5.0, "Delta")][0], 3.3e-3, 1e-4,
             [(note, "(hep-th/0702226v1, Eq. (3)) is 3.3×10⁻³ above")]),
            ("row 13: our Delta(5)/2", f["Delta_half"](5.0), 1.611, 1e-3, [(note, "our Δ(5)/2 = 1.611")]),
            ("row 13: our residual period Delta/(2 ln(10) gamma) at D 5", f["T_log10"](5.0), 1.6934, 1e-4,
             [(note, "gives Δ_res = Δ/(2 ln(10) γ) = 1.6934")]),
            ("Bland et al. gamma at D 4-14, largest |diff|", bland, 1.31e-3, 1e-5, [(note, "by at most 1.31×10⁻³ (D = 9)")]),
            ("Bland et al. gamma(3.5) above ours", -diffs[("Bland2005", 3.5, "gamma")][0], 0.0266, 1e-4,
             [(note, "is 0.0266 above our 0.3223856 (M = 128)")])]
    return out


@check
def published_matter():
    """matter/published_compare.csv (solver/matter/compare_published_matter.py): the matter models' published values
    against ours. Each published value against matter/published_values.csv; ours against the repository's data files
    where it is read from them (the raw rows are checked by the script's --check); diff and within recomputed; the
    counts per reference."""
    import csv
    src = [r for r in csv.DictReader(l for l in open(os.path.join(ROOT, "matter/published_values.csv"))
                                     if not l.startswith("#"))]
    rows = list(csv.DictReader(open(os.path.join(ROOT, "matter/published_compare.csv"))))
    bad_pub = bad_ours = bad_diff = bad_within = 0
    by_ref = {}
    for s, r in zip(src, rows):
        bad_pub += s["published"] != r["published"] or s["unc_abs"] != r["unc_abs"]
        ours, pub, ua = float(r["ours"]), float(r["published"]), float(r["unc_abs"])
        if not r["ours_source"].startswith("raw:"):
            rec = [json.loads(l) for l in open(os.path.join(ROOT, r["ours_source"])) if l.strip()]
            v = [float(j[s["ours_key"]]) for j in rec if abs(float(j["D"]) - float(r["D"])) < 1e-9
                 and abs(float(j.get("kappa", r["kappa"])) - float(r["kappa"])) < 1e-9]
            bad_ours += not v or abs(v[0] - ours) > 1e-11 * abs(ours)
        d = ours - pub
        bad_diff += abs(float(r["diff"]) - d) > 5e-4 * abs(d) + 1e-15
        bad_within += (r["within"] == "yes") != (abs(d) <= ua)
        c = by_ref.setdefault(r["published_ref"], [0, 0])
        c[0] += 1
        c[1] += r["within"] == "yes"
    out = [("rows of matter/published_compare.csv", len(rows), 27, 1, []),
           ("rows of matter/published_values.csv", len(src), 27, 1, []),
           ("rows whose published side differs from published_values.csv", bad_pub, 0, 1, []),
           ("rows whose ours differs from the data files", bad_ours, 0, 1, []),
           ("rows whose diff is not ours minus the published value", bad_diff, 0, 1, []),
           ("rows whose within is not |diff| <= unc_abs", bad_within, 0, 1, [])]
    for ref, (n, k) in {"HE97": (3, 3), "HE95a": (3, 2), "HE95b": (2, 0), "HHS96": (5, 3), "AGH12": (14, 1)}.items():
        c = by_ref.get(ref, [0, 0])
        out += [(f"{ref} values", c[0], n, 1, []), (f"{ref} within", c[1], k, 1, [])]
    return out


@check
def echo_shapes():
    """README "What repeats with that period": the first-harmonic power fractions, the deviations from the sinusoid and
    the centre amplitudes of hp/data/echo_shapes.csv (hp/plot_echo.py on stored states of the raw-data repository)"""
    rows = [r.rstrip("\n").split(",") for r in open(os.path.join(ROOT, "hp/data/echo_shapes.csv")) if r[:1].isdigit()]
    by = {float(r[0]): r for r in rows}
    txt = [("README.md", "| 45 – 73.27 | 99.2% to 99.4% | on the harmonic to within 0.14 of the peak"),
           ("README.md", "| 16.76 | 98% | skewed |"), ("README.md", "| 8 | 94% | skewed |"),
           ("README.md", "| 4 | 76% | sharpened, a deviation of 1.60 |"),
           ("README.md", "| 3.044 | 37% | a narrow pulse on a flat floor, with a centre amplitude of 674 against 0.32 at D = 73.27 |")]
    frac = lambda D: 100 * float(by[D][4])  # noqa: E731
    dev = lambda D: float(by[D][5])  # noqa: E731
    return [("first harmonic at 45.05 (%)", frac(45.050722), 99.2, 0.1, txt),
            ("first harmonic at 73.27 (%)", frac(73.265722), 99.4, 0.1, txt),
            ("largest deviation from D 45 up", max(dev(45.050722), dev(60.962646), dev(73.265722)), 0.14, 0.01, txt),
            ("first harmonic at 16.76 (%)", frac(16.76), 98, 1, txt),
            ("first harmonic at 8 (%)", frac(8.0), 94, 1, txt),
            ("first harmonic at 4 (%)", frac(4.0), 76, 1, txt),
            ("deviation at 4", dev(4.0), 1.60, 0.01, txt),
            ("first harmonic at 3.044 (%)", frac(3.044375), 37, 1, txt),
            ("centre amplitude at 3.044", float(by[3.044375][3]), 674, 1, txt),
            ("centre amplitude at 73.27", float(by[73.265722][3]), 0.32, 0.01, txt)]


@check
def hopf_law():
    """notes/ECHO_ANALOGUES.md, "The tests of C.1": the amplitude law and the shape law of hp/hopf_amp_mode.py's
    amplitude_law() on hp/data/echo_shapes.csv (the three states at D >= 40)"""
    import contextlib
    import io
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import hopf_amp_mode as H
    with contextlib.redirect_stdout(io.StringIO()):
        law = H.amplitude_law()
    f, rows = law["fits"], [r for r in law["rows"] if r["D"] >= 40]
    a, b = f["A_sqrtD_limit"], f["A_sqrtD_slope_1_over_D"]
    misfit = max(abs(r["A_sqrtD"] - (a + b / r["D"])) for r in rows)
    ratio = [r["rest"] / r["deviation"] ** 2 for r in rows]
    N = "notes/ECHO_ANALOGUES.md"
    txt = [(N, "gives A√D = 2.867, 2.790, 2.754"), (N, "A√D = 2.574 + 13.2/D to 2e-4, so A²D → 6.62 at 1/D = 0"),
           (N, "A raw power fit gives A ∝ D^−0.58"),
           (N, "0.0064, 0.0058, falling like D^−0.66, and 0.143, 0.129, 0.123, falling like D^−0.33"),
           (N, "fraction / deviation² = 0.383 to 0.385"), (N, "would be −0.044, −0.033, −0.027 at these D")]
    out = [("A sqrt(D) at %.2f" % r["D"], r["A_sqrtD"], q, 0.001, txt) for r, q in zip(rows, (2.867, 2.790, 2.754))]
    out += [("A sqrt(D) limit", a, 2.574, 0.001, txt), ("its 1/D slope", b, 13.2, 0.1, txt), ("line misfit", misfit, 2e-4, 1e-4, txt),
            ("A^2 D limit", a * a, 6.62, 0.01, txt), ("A exponent", f["A_exponent"], -0.58, 0.01, txt),
            ("power-fraction exponent", f["rest_exponent"], -0.66, 0.01, txt),
            ("deviation exponent", f["deviation_exponent"], -0.33, 0.01, txt)]
    out += [("power fraction at %.2f" % r["D"], r["rest"], q, 0.0001, txt) for r, q in zip(rows, (0.0079, 0.0064, 0.0058))]
    out += [("deviation at %.2f" % r["D"], r["deviation"], q, 0.001, txt) for r, q in zip(rows, (0.143, 0.129, 0.123))]
    out += [("fraction / deviation^2, least", min(ratio), 0.383, 0.001, txt), ("fraction / deviation^2, largest", max(ratio), 0.385, 0.001, txt)]
    out += [("-2/D at %.2f" % r["D"], -2 / r["D"], q, 0.001, txt) for r, q in zip(rows, (-0.044, -0.033, -0.027))]
    return out


@check
def formula_table():
    """notes/FORMULA_FORMS.md "The rational formula": every tabulated coefficient
    equals the stored one (solver/data/formula_coefficients.json) in units of its last printed digit"""
    C = json.load(open(os.path.join(ROOT, "solver/data/formula_coefficients.json")))
    want = {"a": C["a"], "b": ["1"] + C["b"], "e": C["e"], "f": ["1"] + C["f"]}

    def parse(cell):
        s = cell.replace("$", "").replace("(fixed)", "").replace("−", "-").replace("\\times10^{", "e").replace("}", "")
        s = re.sub(r"\s*×\s*10([⁰¹²³⁴⁵⁶⁷⁸⁹]+)", lambda m: "e" + m.group(1).translate(str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹", "0123456789")), s)
        s = s.strip()
        return s if s else None

    def units_off(printed, exact):
        """|printed - exact| in units of the printed mantissa's last digit"""
        m = re.match(r"([+-]?)(\d+)(?:\.(\d+))?(?:e([+-]?\d+))?$", printed)
        frac, ex = (m.group(3) or ""), int(m.group(4) or 0)
        return abs(float(printed) - float(exact)) / 10.0 ** (ex - len(frac))

    out = []
    F = "notes/FORMULA_FORMS.md"
    sec = DOCS[F][DOCS[F].index("## The rational formula: coefficients"):].split("\n## ", 1)[0]
    for doc, text, pat in ((F, sec, r"^\| (\d) \| ([^|]*) \| ([^|]*) \| ([^|]*) \| ([^|]*) \|$"),):
        rows = [m for m in (re.match(pat, l) for l in text.split("\n")) if m]
        rows = [m for m in rows if parse(m.group(2)) and re.match(r"[+-]\d\.\d{6,}", parse(m.group(2)))]
        worst, n = 0.0, 0
        for m in rows:
            k = int(m.group(1))
            for col, key in ((2, "a"), (3, "b"), (4, "e"), (5, "f")):
                v = parse(m.group(col))
                if v is None:
                    continue
                n += 1
                worst = max(worst, units_off(v, want[key][k]) if k < len(want[key]) else float("inf"))
        out.append((f"{doc}: {n} tabulated coefficients, worst distance in last-digit units", worst, 0.0, 1.0, [(doc, "1.6438975180")]))
        out.append((f"{doc}: tabulated coefficients counted", n, 23, 1, [(doc, "1.6438975180")]))
    return out


@check
def formula_refit():
    """README "The formula": the weighted sum of squares of the stored Delta and gamma formulas on the fitted range
    4-30.2, that of the exact least-squares minimizer (formula_all.exact_refit: mpmath, 100 digits, no BLAS, so the same
    on every machine), and the minimizer's distance from the stored formula; the stored fit stops 12 % (Delta) and
    1.3 % (gamma) above the minimum. The double-precision refit of formula_all.refit_distance stops at a point that
    depends on the BLAS library, so it is not checked (#183). The planted exact rational fit is recovered to 1e-15 and
    the exact fit does not depend on its start (1 = yes)"""
    sys.path.insert(0, os.path.join(ROOT, "solver"))
    cwd = os.getcwd()
    os.chdir(os.path.join(ROOT, "solver", "data"))
    try:
        import formula_all
        r = formula_all.exact_refit()
        planted = formula_all.planted_exact()
        spread = formula_all.exact_restart_spread()
    finally:
        os.chdir(cwd)
    return [("weighted sum of squares of the stored Delta formula on 4-30.2", r["S_delta_stored"], 0.0496184, 1e-7, []),
            ("weighted sum of squares of the exact Delta minimizer", r["S_delta_exact"], 0.0444435, 1e-7, []),
            ("weighted sum of squares of the stored gamma formula on 4-30.2", r["S_gamma_stored"], 2.2424, 1e-4, []),
            ("weighted sum of squares of the exact gamma minimizer", r["S_gamma_exact"], 2.2128, 1e-4, []),
            ("exact Delta minimizer - stored Delta, largest on 4-30.2", r["delta_fit_range"], 9.8e-9, 1e-10,
             [("notes/FORMULA_FORMS.md", "differs from the stored Δ by 9.8×10⁻⁹ on the fitted range")]),
            ("exact Delta minimizer - stored Delta at D = 61", r["delta_61"], 1.76e-7, 1e-9, []),
            ("exact Delta minimizer - stored Delta at D = 80", r["delta_80"], 3.36e-7, 1e-9, []),
            ("exact gamma minimizer - stored gamma, largest on 4-30.2", r["gamma_fit_range"], 2.49e-8, 1e-10, []),
            ("planted exact rational fits recovered to 1e-15 (1 = yes)", float(planted <= 1e-15), 1, 0.1, []),
            ("exact Delta fit from a start moved by 5 % agrees to 1e-30 (1 = yes)", float(spread <= 1e-30), 1, 0.1, [])]


@check
def ratio_law_drift():
    """PROOF.md, proof/D_entire.md and notes/HARMONY.md: the ratio law of sigma_k at omega_inf drifts past k = 12. The type
    estimate |kappa_est(k)| = 1/|sigma_k/sigma_{k+1} - sigma_{k-1}/sigma_k| (solver/harmony/stokes/second_zero.py's
    1/increment) from the stored sigma_k (solver/inner_amp/scan45J1500, K = 45, J = 1500) is 1.70, 1.81 and 1.93 at
    k = 12, 16 and 21, so 1.675 is an effective type at intermediate k (#340)"""
    import mpmath as mp
    mp.mp.dps = 40
    d = json.load(open(os.path.join(ROOT, "solver/inner_amp/scan45J1500/sigF_w1.0000_K45_J1500_p1280.json")))
    sig = [mp.mpc(mp.mpf(a), mp.mpf(b)) for a, b in d["sigma_str"]]
    est = lambda k: float(abs(1 / (sig[k] / sig[k + 1] - sig[k - 1] / sig[k])))  # noqa: E731
    txt = [("PROOF.md", "1.70, 1.81 and 1.93 at k = 12, 16 and 21"),
           ("proof/D_entire.md", "is 1.70, 1.81 and 1.93 at k = 12, 16 and 21"),
           ("notes/HARMONY.md", "|κ_est| is 1.70, 1.81 and 1.93 at k = 12, 16 and 21")]
    return [("|kappa_est| at k = 12", est(12), 1.70, 0.01, txt), ("|kappa_est| at k = 16", est(16), 1.81, 0.01, txt),
            ("|kappa_est| at k = 21", est(21), 1.93, 0.01, txt)]


@check
def css_critical():
    """README "What is known about the selection" (the free complex scalar's critical solution), LARGE_D.md's D = 4 line
    (#378): kappa_c(D) and the kappa = 0 CSS's oscillatory pair from
    matter/css_critical.csv (solver/matter/export_css_critical.py, raw I377-mac, I376-mac and I95-mac), the D range of the
    imaginary-sector counts with no growing mode, and the gap of the CSS's gamma to HE95b's text (matter/published_compare.csv)"""
    rows = list(csv.DictReader(open(os.path.join(ROOT, "matter/css_critical.csv"))))
    kc = {r["D"]: float(r["re"]) for r in rows if r["kind"] == "kappa_c"}
    inf = next(r for r in rows if r["kind"] == "pair_inf")
    osc = [r for r in rows if r["kind"] == "css_osc"]
    d4 = next(r for r in osc if r["D"] == "4.0")
    stable = sorted({float(r["D"]) for r in rows if r["kind"] == "imag" and r["verdict"] == "stable"})
    unshown = {float(r["D"]) for r in rows if r["kind"] == "imag"} - set(stable)
    pc = next(r for r in csv.DictReader(open(os.path.join(ROOT, "matter/published_compare.csv")))
              if r["model"] == "free complex scalar" and r["quantity"] == "gamma" and r["published"] == "0.387111")
    R = "README.md"
    kt = [(R, "κ_c = 0.0757 at D = 4, 0.110 at D = 40 and 0.114 at D = ∞")]
    it = [(R, "D checked, 4 to 67: its imaginary sector")]
    ot = [(R, "up to 80, and at D = ∞, where it is λ = 0.537 ± 7.932i")]
    gt = [(R, "Its γ = 0.3871055 is 5.5×10⁻⁶ below their 0.387111 ± 0.000003, 1.8 times their stated error")]
    d4t = [(R, "the oscillatory pair 0.2586698 ± 3.5022488i")]
    return [("kappa_c(D = 4)", kc["4.0"], 0.0757, 1e-4, kt), ("kappa_c(D = 40)", kc["40.0"], 0.110, 1e-3, kt),
            ("kappa_c(D = inf)", kc["inf"], 0.114, 1e-3, kt),
            ("Re of the kappa = 0 pair at D = inf", float(inf["re"]), 0.537, 1e-3, ot),
            ("Im of the kappa = 0 pair at D = inf", float(inf["im"]), 7.932, 1e-3, ot),
            ("highest D of the CSS box counts", max(float(r["D"]) for r in osc), 80, 1, ot),
            ("CSS box counts without the unstable pair", sum(r["verdict"] != "unstable" for r in osc), 0, 1, ot),
            ("Re of the kappa = 0 pair at D = 4", float(d4["re"]), 0.2586698, 1e-7, d4t),
            ("Im of the kappa = 0 pair at D = 4", float(d4["im"]), 3.5022488, 1e-7, d4t),
            ("lowest D with no growing imaginary mode", stable[0], 4, 1, it),
            ("highest D with no growing imaginary mode", stable[-1], 67, 1, it),
            ("D counted with no count showing the imaginary sector stable", len(unshown), 0, 1, it),
            ("gamma below HE95b's text", -float(pc["diff"]), 5.5e-6, 1e-7, gt),
            ("that gap over HE95b's stated error", -float(pc["diff"]) / float(pc["unc_abs"]), 1.8, 0.1, gt),
            ("HE95b's gamma", float(pc["published"]), 0.387111, 1e-6, gt), ("HE95b's stated error", float(pc["unc_abs"]), 3e-6, 1e-6, gt)]


@check
def other_matter_css():
    """README "Other matter at large D", the axion-dilaton and complex scalar paragraph, and matter/CSS.md (#350): the D = 4
    omega and gamma (solver/matter/data/css_gamma_k1.jsonl; css_bg_k0.jsonl for the free complex scalar's omega), gamma at
    D = 80, the 1/n coefficient of gamma with lambda_inf = 2 imposed (css_fit_k1.json, c1_fixed2, the highest fit, over 4
    since gamma = 1/lambda), and the pattern of the free fits' table (about threefold per added power, 1e-5 at the top).
    The free complex scalar's gamma 0.3871055 is read from raw I377-mac in published_values.csv, not from this repository"""
    d = os.path.join(ROOT, "solver/matter/data")
    k1 = {r["D"]: r for r in (json.loads(l) for l in open(os.path.join(d, "css_gamma_k1.jsonl")))}
    k0 = {r["D"]: r for r in (json.loads(l) for l in open(os.path.join(d, "css_bg_k0.jsonl")))}
    fit = json.load(open(os.path.join(d, "css_fit_k1.json")))
    top = fit["lam_minus_2_table"]["20"]                      # D >= 20, K = 3..7
    R, C = "README.md", "matter/CSS.md"
    ad = [(R, "ω = 1.176952724 and γ = 0.2641066 for the axion–dilaton")]
    return [("axion-dilaton omega(D = 4)", k1[4.0]["omega"], 1.176952724, 1e-9, ad + [(C, "ω = 1.1769527242, z₊ = 2.6090934730")]),
            ("axion-dilaton gamma(D = 4)", k1[4.0]["gamma"], 0.2641066, 1e-7, ad + [(C, "gives γ = 0.2641066000 (HHS: 0.2641066)")]),
            ("free complex scalar omega(D = 4)", k0[4.0]["omega"], 1.9154447, 1e-7,
             [(R, "ω = 1.9154447 and the oscillatory pair"), (C, "ω = 1.9154446899")]),
            ("axion-dilaton gamma(D = 80)", k1[80.0]["gamma"], 0.4896024, 1e-7, [(C, "γ = 0.4896024")]),
            ("axion-dilaton gamma(D = 80), README", k1[80.0]["gamma"], 0.490, 1e-3, [(R, "γ rises from 0.264 to 0.490")]),
            ("axion-dilaton gamma(D = 4), README", k1[4.0]["gamma"], 0.264, 1e-3, [(R, "γ rises from 0.264 to 0.490")]),
            ("gamma's 1/n coefficient with lambda_inf = 2 imposed", fit["c1_fixed2"][2] / 4, 0.900, 1e-3,
             [(R, "γ = 1/2 − 0.900/n"), (C, "\\frac{0.900}{n}")]),
            ("free fits' lambda_inf - 2: factor per added power (D >= 20, K = 3 to 7)", (top[0] / top[4]) ** 0.25, 3, 1,
             [(R, "threefold per added power of 1/n"), (C, "divides λ∞ − 2 by about 3")]),
            ("free fits' lambda_inf - 2 at the top of the table, log10", math.log10(top[4]), -5, 1,
             [(R, "Free fits put λ∞ − 2 at 10⁻⁵ and falling about")])]


@check
def other_matter_ell():
    """README "Other matter at large D", the scalar multiplet with l = 1 paragraph, and matter/ELL.md (#350): the l = 0
    agreement of the adapted solver (solver/matter/data/ell0_validation.jsonl), the sensitivity |dDelta/dF| and the step
    in D past D = 9 (march_l1kc23hi.jsonl), the free fits of lambda_inf (ell_fit.json: range, delta = lambda_1 - lambda_0
    times n, the windowed limits and the gamma bracket they give) and the peak of Delta in the table"""
    d = os.path.join(ROOT, "solver/matter/data")
    R, E = "README.md", "matter/ELL.md"
    val = [json.loads(l) for l in open(os.path.join(d, "ell0_validation.jsonl"))]
    march = [json.loads(l) for l in open(os.path.join(d, "march_l1kc23hi.jsonl"))]
    ef = json.load(open(os.path.join(d, "ell_fit.json")))
    lo_free = min(f["lam_inf"] for f in ef["fits"])
    hi_free = max(f["lam_inf"] for f in ef["fits"])
    dl = {D: lam - ef["lam0"][str(D)] for D, lam in zip(ef["D"], ef["lam"])}     # lambda_1 - lambda_0 at D = 5..9
    c_lo, c_hi = ef["delta_fits"][3]["c"], ef["delta_fits"][6]["c"]               # n = 6-7 two-term, n = 5-7 three-term
    rows = {}
    for line in open(os.path.join(d, "l1_kc23r.jsonl")):
        r = json.loads(line)
        rows[r["D"]] = r
    peak = max([json.loads(open(os.path.join(d, "l1_D4_kc47.jsonl")).readline())["Delta"]] + [r["Delta"] for r in rows.values()])
    br = [(R, "0.09–0.31 (γ ≈ 0.43–0.48)")]
    dn = [(R, "falls roughly like 5.6/n"), (E, "δ falls like ~5.6/n")]
    # the D 8.71 row compares lambda_0 with its stored value and has no stored 4-field Delta to agree with
    return [("l = 0 validation: |Delta - stored Delta| <= 9e-14 at D = 4 and 8 (1 = yes)",
             float(max(abs(r["Delta"] - r["Delta_seed"]) for r in val if r["D"] in (4.0, 8.0)) <= 9e-14), 1, 0.1,
             [(R, "(Δ to 9×10⁻¹⁴)"), (E, "(≤ 9×10⁻¹⁴)")]),
            ("l = 1: |dDelta/dF| at D = 9.05", march[0]["dDelta_dF"], 4e5, 1e5, [(R, "|dΔ/dF| ≈ 4×10⁵")]),
            ("l = 1: step in D of the march past D = 9", march[0]["step"], 0.05, 0.01, [(R, "steps of 0.05 in D")]),
            ("l = 1: lowest free lambda_inf", lo_free, 0.55, 0.01, [(R, "from 0.55 to 3.95"), (E, "ranges from 0.55 to 3.95")]),
            ("l = 1: highest free lambda_inf", hi_free, 3.95, 0.01, [(R, "from 0.55 to 3.95"), (E, "ranges from 0.55 to 3.95")]),
            ("l = 1: n (lambda_1 - lambda_0) at D = 8", 6 * dl[8.0], 5.6, 0.2, dn),
            ("l = 1: n (lambda_1 - lambda_0) at D = 9", 7 * dl[9.0], 5.6, 0.2, dn),
            ("l = 1: lambda_1inf - lambda_0inf, n = 6-7, c + a/n", c_lo, 0.09, 0.01, br + [(E, "\\in (0.09,\\ 0.31)")]),
            ("l = 1: lambda_1inf - lambda_0inf, n = 5-7, c + a/n + b/n^2", c_hi, 0.31, 0.01, br + [(E, "\\in (0.09,\\ 0.31)")]),
            ("l = 1: gamma bracket, upper end 1 / (2 + c)", 1 / (2 + c_lo), 0.48, 0.01, br + [(E, "\\in (0.43,\\ 0.48)")]),
            ("l = 1: gamma bracket, lower end 1 / (2 + c)", 1 / (2 + c_hi), 0.43, 0.01, br + [(E, "\\in (0.43,\\ 0.48)")]),
            ("l = 1: peak of Delta over D = 4-9", peak, 0.988, 1e-3, [(R, "Δ peaks near 0.988 at D ≈ 9")])]


@check
def other_matter_sigma():
    """README "Other matter at large D", the sigma-model paragraphs, and matter/SIGMA.md, SIGMA_DSS.md (#350): gamma of
    the CSS branch at D = 4, eta = 0.14 and lambda at eta = 0.17 (solver/matter/data/sigma_d4.jsonl), the ground state's
    D = infinity amplitude extrapolated from the finite-D scan (sigma_f0scan_eta0.1400.jsonl: the polynomial fits in 1/n of
    degree 3, 4, 5), eta_c from the DSS band (sigdss_etac_d4.json), the offsets from the l = 1 multiplet (sigdss_diff.json)
    and the largest 1/lambda_inf of the free fits to D <= 9 (sigdss_fit_lam_eta*.json). The ground state's D = infinity zero
    1.9225686 has no stored data file; the lower end of the gamma_inf range, README 0.36, is 1/2.736 = 0.3655 there"""
    d = os.path.join(ROOT, "solver/matter/data")
    R, S, DS = "README.md", "matter/SIGMA.md", "matter/SIGMA_DSS.md"
    f1 = {round(r["eta"], 6): r for r in (json.loads(l) for l in open(os.path.join(d, "sigma_d4.jsonl")))
          if r["branch"] == "f1" and "lam" in r}
    scan = [json.loads(l) for l in open(os.path.join(d, "sigma_f0scan_eta0.1400.jsonl"))]
    n = [r["n"] for r in scan]
    A = [r["A"] for r in scan]
    import numpy as np
    ainf = []
    for m in (3, 4, 5):
        X = np.vander(1.0 / np.array(n), m + 1, increasing=True)
        ainf.append(float(np.linalg.lstsq(X, np.array(A), rcond=None)[0][0]))
    etac = json.load(open(os.path.join(d, "sigdss_etac_d4.json")))["fits"]["0.195"]["eta_c"]
    diff = json.load(open(os.path.join(d, "sigdss_diff.json")))
    g1, g3 = diff["eta = 1"]["dgamma"], diff["eta = 0.3"]["dgamma"]
    fr = [f["free_inf"] for fn in ("sigdss_fit_lam_eta1.json", "sigdss_fit_lam_eta0.3.json")
          for f in json.load(open(os.path.join(d, fn)))["fits"]]
    ai = [(S, "A∞ = 1.92257, 1.92282, 1.92247 for m = 3, 4, 5")]
    return [("sigma CSS branch: gamma at D = 4, eta = 0.14", f1[0.14]["gamma"], 0.188, 1e-3, [(R, "γ rises from 0.188 at D = 4")]),
            ("sigma CSS branch: lambda at D = 4, eta = 0.17", f1[0.17]["lam"], 5.1428, 1e-4, [(S, "**λ = 5.1428 at η = 0.17**")]),
            ("sigma CSS branch: lambda at D = 4, eta = 0.17, README", f1[0.17]["lam"], 5.14, 0.01, [(R, "λ ≈ 5.14, γ ≈ 0.18")]),
            ("sigma f0: A_inf from the degree-3 fit in 1/n", ainf[0], 1.92257, 1e-5, ai),
            ("sigma f0: A_inf from the degree-4 fit", ainf[1], 1.92282, 1e-5, ai),
            ("sigma f0: A_inf from the degree-5 fit", ainf[2], 1.92247, 1e-5, ai),
            ("sigma f0: A_inf, median of the three fits", sorted(ainf)[1], 1.9226, 1e-4, [(R, "1.9226 ± 0.0003")]),
            ("sigma DSS band: eta_c at D = 4 (fit to the band above 0.195)", etac, 0.170, 1e-3,
             [(R, "η_c = 0.170"), (DS, "η_c = 0.170")]),
            ("sigma DSS: mean of gamma(eta = 1) - gamma(l = 1) over D = 4-9", sum(g1) / 6, -0.003, 1e-3,
             [(R, "about −0.003 at η = 1 and −0.015 to −0.017 at η = 0.3")]),
            ("sigma DSS: gamma(eta = 0.3) - gamma(l = 1) at D = 6", g3[2], -0.015, 1e-3,
             [(R, "about −0.003 at η = 1 and −0.015 to −0.017 at η = 0.3")]),
            ("sigma DSS: gamma(eta = 0.3) - gamma(l = 1) at D = 8", g3[4], -0.017, 1e-3,
             [(R, "about −0.003 at η = 1 and −0.015 to −0.017 at η = 0.3")]),
            ("sigma DSS: gamma_inf upper end, 1 / smallest free lambda_inf", 1 / min(fr), 0.57, 0.01,
             [(R, "give γ∞ from 0.37 to 0.57")]),
            ("sigma DSS: gamma_inf lower end, 1 / largest free lambda_inf", 1 / max(fr), 0.37, 0.01,
             [(R, "give γ∞ from 0.37 to 0.57")])]


@check
def formula_cut():
    """README "The formula" and notes/FORMULA_FORMS.md "The 57-term fit": the cut-plane series of
    hp/data/formula_cut_refit_ns-18.2_K56_allrows.json and its 49-term comparison fit (_K48_; hp/formula_cut_refit.py,
    256 bits, #1206 Amendment 10): rows, coefficients, the largest residual in units of the rows' errors,
    Delta_inf = sum (-1)^k c_k recomputed from the coefficients, the cut's lower end, the leave-one-out record of the 118
    full solves, the six low-D solves' z, and the two fits' Delta(3)"""
    import json
    from mpmath import mp
    J = {K: json.load(open(os.path.join(ROOT, f"hp/data/formula_cut_refit_ns-18.2_K{K}_allrows.json"))) for K in (48, 56)}
    with mp.workdps(60):
        dinf = sum((-1) ** k * mp.mpf(c) for k, c in enumerate(J[56]["c"]))
        tail = float(dinf - mp.mpf("1.6438937451")), float(mp.mpf("1.6438937451253575137") - mp.mpf("1.6438937451"))
    loo = J[56]["loo_by_range"]
    z = max(abs(r["z"]) for r in J[56]["lowD"]["rows"])                            # the formula of record, not _K48_
    walk = [r for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/formula_cut_score.csv"))) if "/h22/" in r["source"]]
    t = lambda *x: [("README.md", y) for y in x]
    tf = lambda *x: [("notes/FORMULA_FORMS.md", y) for y in x]
    fit = tf("It reproduces all 1411 points within 1.15 times their errors and gives Δ∞ = 1.6438937451253575137",
             "lower end, D = −16.2, is where")
    co = t("Its 57 coefficients are in") + tf("The 49-term fit beside it")
    acc = tf("1.5×10⁻²³. It matches the six newest solves below D = 3.031 within 0.18 of their errors.")
    ext = tf("at the 58 walk points from D = 3.00915625 to 3.0109375 it lies 3.2×10⁻⁵ to 8.9×10⁻⁵ below the solves") + t(
        "from D = 3.031 to 5×10⁴")
    bar = tf("by 3.7\n  in rms", "105 of 118 within three times that gap")
    d3 = t("the two fits give 1.47 and 1.99 there")
    return [("rows of the fit", J[56]["rows"], 1411, 0.5, fit),
            ("largest |r|/sigma", J[56]["max_abs_residual_over_sigma"], 1.15, 0.01, fit),
            ("Delta_inf past 1.6438937451, from the coefficients", tail[0], tail[1], 1e-19, fit),
            ("the cut's lower end", J[56]["D_cut"][0], -16.2, 0.05, fit),
            ("coefficients", len(J[56]["c"]), 57, 0.5, co), ("coefficients of the comparison fit", len(J[48]["c"]), 49, 0.5, co),
            ("largest leave-one-out miss", loo["all"]["max_abs_miss"], 1.5e-23, 0.1e-23, acc),
            ("largest |z| of the six low-D solves", z, 0.18, 0.01, acc),
            ("walk rows scored", len(walk), 58, 0.5, ext),
            ("lowest walk D scored", min(float(r["D"]) for r in walk), 3.00915625, 1e-9, ext),
            ("highest walk D scored", max(float(r["D"]) for r in walk), 3.0109375, 1e-9, ext),
            ("smallest |P - Delta| at the walk", min(abs(float(r["miss"])) for r in walk), 3.2e-5, 0.1e-5, ext),
            ("largest |P - Delta| at the walk", max(abs(float(r["miss"])) for r in walk), 8.9e-5, 0.1e-5, ext),
            ("walk rows within the fit sd", sum(abs(float(r["miss"])) <= float(r["sd_fit"]) for r in walk), 58, 0.5, ext), ("low-D solves scored", len(J[56]["lowD"]["rows"]), 6, 0.5, acc),
            ("rms r at D 170-216", loo["170-216"]["rms_r"], 3.7, 0.1, bar),
            ("leave-one-out rows within 3", loo["all"]["frac_abs_r_le_3"] * loo["all"]["n"], 105, 0.5, bar),
            ("leave-one-out rows", loo["all"]["n"], 118, 0.5, bar),
            ("Delta(3) of the 57-term fit", float(J[56]["Delta_3"]), 1.47, 0.01, d3),
            ("Delta(3) of the 49-term fit", float(J[48]["Delta_3"]), 1.99, 0.01, d3)]


@check
def f64_dinf_range():
    """README "Main results": the f64 limit 1.64395 ± 0.00008, the centre of the range of the free limit c0 over the
    fits with chi2/dof <= 1 on D <= 30.2 and its half-width rounded up at the quoted digit (solver/final_fit.py
    --range, limit_range); the range's ends and the number of fits are those notes/CONSISTENCY_AUDIT.md quotes"""
    sys.path.insert(0, os.path.join(ROOT, "solver"))
    cwd = os.getcwd()
    os.chdir(os.path.join(ROOT, "solver", "data"))         # step_converged reads the scan files from here
    try:
        import final_fit
        D, y, s, _ = final_fit.step_converged()
        rows, ok = final_fit.limit_range(D, y, s)
    finally:
        os.chdir(cwd)
    lo, hi = min(ok), max(ok)
    up = math.ceil(round((hi - lo) / 2 / 1e-5, 6)) * 1e-5
    txt = [("notes/DINF_FITS.md", "The f64 points gave 1.64395 ± 0.00008, the centre and\nhalf-width, rounded up, of the range"),
           ("notes/DINF_FITS.md", "(variable 1/D, 1/(D − 1) or 1/(D − 2), degree 8–11,\nfrom D ≥ 10 or 12 to 30.2, χ²/dof ≤ 1)")]
    audit = [("notes/CONSISTENCY_AUDIT.md", "the range 1.643882–1.644027 of the free limit c₀ over the 19 of 24 fits")]
    return [("fit choices", len(rows), 24, 1, audit),
            ("fits with chi2/dof <= 1", len(ok), 19, 1, audit),
            ("f64 range, low end", lo, 1.643882, 1e-6, audit),
            ("f64 range, high end", hi, 1.644027, 1e-6, audit),
            ("f64 range, centre", (lo + hi) / 2, 1.64395, 1e-5, txt),
            ("f64 range, half-width rounded up", up, 0.00008, 1e-5, txt),
            ("1.64395 ± 0.00008 contains the range (1 = yes)", float(1.64395 - 0.00008 <= lo and hi <= 1.64395 + 0.00008),
             1, 0.1, txt)]


@check
def f64_dinf_exact():
    """notes/CONSISTENCY_AUDIT.md "The float64 route of the range" (#1180): the 24 fits of f64_dinf_range in exact rational
    arithmetic and through la.lstsq, and the c0 of final_fit.weighted_series against them (solver/final_fit_exact.py). The
    float64 route's own figures (platform-dependent) are in the note, not checked here."""
    sys.path.insert(0, os.path.join(ROOT, "solver"))
    sys.path.insert(0, os.path.join(ROOT, "solver", "proof"))
    cwd = os.getcwd()
    os.chdir(os.path.join(ROOT, "solver", "data"))         # step_converged reads the scan files from here
    try:
        import final_fit_exact
        rows = final_fit_exact.fits()
    finally:
        os.chdir(cwd)
    kept = [r for r in rows if r[7] <= 1.0]
    N = "notes/CONSISTENCY_AUDIT.md"
    ex = [("%s" % N, "| exact rational | 1.643881897 – 1.644027463 |")]
    la = [(N, "| `la.lstsq` | 1.643881897 – 1.644027463 | 4.1×10⁻¹⁰ |")]
    return [("exact range, low end", min(r[5] for r in kept), 1.643881897, 1e-9, ex),
            ("exact range, high end", max(r[5] for r in kept), 1.644027463, 1e-9, ex),
            ("la.lstsq range, low end", min(r[4] for r in kept), 1.643881897, 1e-9, la),
            ("la.lstsq range, high end", max(r[4] for r in kept), 1.644027463, 1e-9, la),
            ("largest |c0 la - exact| of the 24 fits", max(abs(r[4] - r[5]) for r in rows), 4.1e-10, 1e-10, la),
            ("fits kept in the exact route", len(kept), 19, 1, [(N, "Every route keeps the same 19 fits")]),
            ("fits whose weighted_series c0 equals la's bit for bit", sum(r[9] == r[4] for r in rows), 24, 1,
             [(N, "equal the la column")])]


@check
def series_input_kinds(drop=None, series_row=False):
    """notes/LARGE_D_WALL.md "Track C" (#1178 E1): track C is fitted on delta_all.csv's dd and qd rows and the chain_fit rows (kept in
    delta_replaced.csv), and each of the three
    kinds is in the input track_c.load_real returns. The qd rows fell out of it for two weeks when their err_kind changed, because the
    selection tested a string; dd_parts.in_series tests the row's kind. drop=<kind> removes that kind from the table first: --selftest
    reruns this check with the qd rows removed (MUTATIONS) and demands that it fail. series_row=True puts a row of kind series back into
    the table that the notes' claim about that kind is read from: --selftest demands that this fail as well"""
    import csv
    from collections import Counter
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import track_c
    rows = [r for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_all.csv"))) if r["kind"] != drop]
    try:
        # the table track C reads: delta_all.csv and the replaced chain_fit rows of delta_replaced.csv
        n = Counter(v[2] for v in track_c.load_real(rows + [r for r in track_c.replaced_chain_rows() if r["kind"] != drop]).values())
    except ValueError:                                   # dd_fits_mp.clean has nothing to clean without dd rows: no input at all
        n = Counter()
    t = [("notes/LARGE_D_WALL.md", "delta_all.csv's dd and qd rows and the chain_fit rows up to D 245.64")]
    out = [(f"the series input has {k} rows", float(n[k] > 0), 1, 0.1, t) for k in ("dd", "qd", "chain_fit")]
    return out + series_table_rows(rows + [dict(rows[0], kind="series")] if series_row else rows)


def series_table_rows(rows):
    """notes/LARGE_D_WALL.md "Track C", "In the table": track C's series is the `row` rows of hp/data/delta_series.csv (every 10 from D 250 to
    400); hp/data/delta_all.csv has no row of kind series, and hp/data/delta_replaced.csv keeps the 12 it held (D 260 to 390)"""
    import csv
    W = "notes/LARGE_D_WALL.md"
    rep = [float(r["D"]) for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_replaced.csv"))) if r["kind"] == "series"]
    ser = sorted(float(r["D"]) for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_series.csv"))) if r["use"] == "row")
    step = [b - a for a, b in zip(ser, ser[1:])]
    tr = [(W, "every 10 from D 250 to 400 (#804)")]
    t12 = [(W, "`hp/data/delta_all.csv` held 12\n  of them"), (W, "`hp/data/delta_replaced.csv` keeps the 12")]
    tl = [(W, "D 260 to 390 where no full solve was made")]
    return [("rows of kind series in delta_all.csv", sum(r["kind"] == "series" for r in rows), 0, 1,
             [(W, "No row of that kind is left"), (W, "`hp/data/delta_all.csv` held 12\n  of them")]),
            ("rows of kind series in delta_replaced.csv", len(rep), 12, 1, t12),
            ("lowest D of those", min(rep), 260, 1, tl), ("highest D of those", max(rep), 390, 1, tl),
            ("lowest D of delta_series.csv's row rows", ser[0], 250, 1, tr), ("highest D of delta_series.csv's row rows", ser[-1], 400, 1, tr),
            ("smallest step between delta_series.csv's row rows", min(step), 10, 1, tr),
            ("largest step between delta_series.csv's row rows", max(step), 10, 1, tr)]


@check
def delta_table_size(pad=0):
    """hp/data/delta_all.csv and hp/data/delta_err_terms.csv stay under 524288 bytes (512 KB): GitHub renders a CSV as a table only up to
    that size (docs.github.com, "Working with non-code files": "Our rendering only works for files up to 512KB"), and the err_terms
    columns were moved out of delta_all.csv for that reason (#1178). pad=<bytes> adds that to delta_all.csv's size: --selftest reruns this
    check with pad 100000 (MUTATIONS) and demands that it fail"""
    t = [("notes/ERR_SCATTER.md", "Our rendering only works for files up to 512KB")]
    out = []
    for f, extra in (("hp/data/delta_all.csv", pad), ("hp/data/delta_err_terms.csv", 0)):
        n = os.path.getsize(os.path.join(ROOT, f)) + extra
        out.append((f"{f} is at most 524288 bytes ({n} bytes)", float(n <= 524288), 1, 0.1, t))
    return out


@check
def dd_unconverged():
    """notes/ERR_SCATTER.md "The unconverged rule" (#1178 M4): the continuation rows of hp/data/delta_dd.csv whose own dDelta_est exceeded
    the checks' size carry the size plus |dDelta_est| (err_kind "unconverged", hp/err_rules.py); after it no row's |dDelta_est| is above its err"""
    import csv
    rows = [r for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_dd.csv"))) if r["err_kind"].startswith(("check", "unconverged"))]
    est = lambda r: abs(float(r["dDelta_est"])) if r["dDelta_est"] else 0.0                   # noqa: E731
    unc = [r for r in rows if r["err_kind"] == "unconverged"]
    up6 = [float(r["D"]) for r in unc if r["run"] == "up6"]
    N = "notes/ERR_SCATTER.md"
    t = [(N, "It applies to 35 of the 1199 rows, 34 in up6")]
    return [("continuation rows", len(rows), 1199, 1, t),
            ("unconverged rows", len(unc), 35, 1, t),
            ("in up6", len(up6), 34, 1, t),
            ("up6's lowest D", min(up6, default=0.0), 26.899206, 1e-6, [(N, "(D 26.899206 to 35.19795, accepted at")]),
            ("up6's highest D", max(up6, default=0.0), 35.19795, 1e-5, [(N, "(D 26.899206 to 35.19795, accepted at")]),
            ("the other row's D", next((float(r["D"]) for r in unc if r["run"] != "up6"), 0.0), 60.962646, 1e-6, [(N, "(D 60.962646, where the")]),
            ("smallest unconverged err", min((float(r["Delta_err"]) for r in unc), default=0.0), 2e-16, 1e-17, [(N, "their err is 2e-16 to 9.2e-15")]),
            ("largest unconverged err", max((float(r["Delta_err"]) for r in unc), default=0.0), 9.2e-15, 1e-16, [(N, "their err is 2e-16 to 9.2e-15")]),
            ("rows with |dDelta_est| above err", sum(est(r) > float(r["Delta_err"]) for r in rows), 0, 1, [(N, "After it no row has |dDelta_est| above its err")]),
            ("rows with no dDelta_est below D 26.83", sum(1 for r in rows if not r["dDelta_est"]), 131, 1, [(N, "rows below D 26.83 record no dDelta_est")])]


@check
def lowD_37_steps():
    """README "Below D = 4" and notes/LOW_D.md 3: Delta(3.7) and its M steps, from the clean rows of hp/data/delta_dd_lowD.csv. At M 64
    the row is the 0.0025..0.9 nodes' record; the 0.01..0.7 nodes' record, whose series tails are 5e-7 and 4e-6 and which is 4.1e-8
    off, is a polluted row (hp/export_lowD.py TAIL_MAX, #1178 E2)"""
    import csv
    rows = {int(r["M"]): r for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_dd_lowD.csv")))
            if float(r["D"]) == 3.7 and r["status"] == "clean"}
    step = lambda M: float(rows[M]["change_from_lower_M"])                    # noqa: E731
    t = [("notes/LOW_D.md", "-9.35e-7, -2.83e-8 (ratio 0.030")]
    r = [("notes/PUBLISHED_WORK.md", "Δ(3.7) = 3.46520048 ± 3×10⁻⁸")]
    return [("Delta(3.7) at M 80", float(rows[80]["Delta_hi"]) + float(rows[80]["Delta_lo"]), 3.46520048, 1e-8, r),
            ("its last M step, M 64 to 80", abs(step(80)), 3e-8, 1e-8, r),
            ("M 48 to 64", step(64), -9.35e-7, 1e-9, t),
            ("M 64 to 80", step(80), -2.83e-8, 1e-10, t),
            ("M 64's record is the one with series tails below 1e-12",
             float(max(float(rows[64]["tail_c"]), float(rows[64]["tail_h"])) < 1e-12), 1, 0.1, t)]


@check
def lowD_tilted(shift=0.0, tilted_L=True):
    """notes/LOWD_FIGURES.md, "The values figure" to "The local exponent": the numbers of the low-D figures
    that the tilted march (#1153) and the M 384 changes moved (hp/lowD_tilted_report.py; hp/data/delta_tilted_lowD.csv), with
    the series comparison of notes/LOWD_FIGURES.md. `python3 check_numbers.py --lowD-tilted [--selftest]` runs it alone.
    shift adds that to the stored Delta at D 3.02 and tilted_L=False draws the local exponent from the double-double table
    alone: --selftest reruns this check with each (MUTATIONS) and demands that it fail"""
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import lowD_tilted_report as R
    N = {k: v[0] for k, v in R.numbers(shift=shift, tilted_L=tilted_L).items()}
    F = "notes/LOWD_FIGURES.md"
    t = lambda *s: [(F, x) for x in s]
    tf = lambda *s: [("notes/LOWD_FIGURES.md", x) for x in s]
    left = tf("All 42 points of the double-double table are filled")
    gap = tf("2.0×10⁻⁵ at D = 3.043, 4.1×10⁻⁵ at 3.04, 2.5×10⁻⁴ at 3.03 and 1.2×10⁻³ at 3.02")
    step = tf("1.0×10⁻¹⁰ at D = 3.043, 4.0×10⁻⁹ at 3.028 and 1.4×10⁻⁸ at 3.024")
    near = t("is Δ = 2.2033 (M = 320)", "0.046 (2.1%) above their power law", "0.32 (17%) above the exponent 0.3",
             "It lies 0.12 below our Δ(3.02), 5.0 of his error bars")
    ser = [("notes/LOWD_FIGURES.md", x) for x in ("gave 2.2033449 at D 3.02 and 2.3132683 at",
                                                  "the measured values are 4.0×10⁻⁵ and 5.6×10⁻⁷ below them")]
    ex = t("falls to 0.072 at D = 3.008859375", "it rises to 0.163 near D = 3.1", "lower bound at every point from D = 3.049 down", "follows it to 6.8×10⁻³",
           "measured 0.1442 at D = 3.04275 and 0.1410 at 3.0394 are within 2×10⁻⁴ of the formula's 0.1443 and 0.1412")
    res = tf("four are: D = 3.026, 3.028, 3.0425 and 3.043")
    return [("double-double points", N["double-double D values, D <= 4"], 42, 1, left),
            ("double-double points resolved", N["double-double D values resolved"], 42, 1, left),
            ("tilted points", N["tilted D values"], 103, 1, tf("Of the 103 points of the tilted march")),
            ("tilted points resolved", N["tilted D values resolved"], 4, 1, res),
            ("resolved tilted D, first", N["tilted resolved D #1"], 3.026, 1e-3, res),
            ("resolved tilted D, second", N["tilted resolved D #2"], 3.028, 1e-3, res),
            ("resolved tilted D, third", N["tilted resolved D #3"], 3.0425, 1e-4, res),
            ("resolved tilted D, fourth", N["tilted resolved D #4"], 3.043, 1e-3, res),
            ("lowest D", N["lowest D"], 3.00884375, 1e-8, tf("D = 3.00884375–3.043, four are")),
            ("formula - Delta at 3.043", -N["formula - Delta at 3.043"], 2.0e-5, 1e-6, gap),
            ("formula - Delta at 3.04", -N["formula - Delta at 3.04"], 4.1e-5, 1e-6, gap),
            ("Delta at 3.02", N["Delta at 3.02"], 2.2033, 1e-4, near),
            ("M of Delta at 3.02", N["M of Delta at 3.02"], 320, 1, near),
            ("Delta(3.02) over Eq. (110), absolute", N["Delta(3.02) - Eq. (110)"], 0.046, 1e-3, near),
            ("Delta(3.02) over Eq. (110), relative", N["Delta(3.02) / Eq. (110) - 1"], 0.021, 1e-3, near),
            ("Delta(3.02) over the exponent 0.3, relative", N["Delta(3.02) / exponent 0.3 - 1"], 0.17, 1e-2, near),
            ("Delta(3.02) over Bland", N["Delta(3.02) - Bland"], 0.12, 1e-2, near),
            ("that in his error bars", N["(Delta(3.02) - Bland) / his error"], 5.0, 0.1, near),
            ("formula - Delta at 3.03", -N["formula - Delta at 3.03"], 2.5e-4, 1e-5, gap),
            ("formula - Delta at 3.02", -N["formula - Delta at 3.02"], 1.2e-3, 1e-4, gap),
            ("M 320 to 384 at 3.043", N["M 320 -> 384 at 3.043"], 1.0e-10, 1e-11, step),
            ("M 320 to 384 at 3.028", N["M 320 -> 384 at 3.028"], 4.0e-9, 1e-10, step),
            ("M 320 to 384 at 3.024", N["M 320 -> 384 at 3.024"], 1.4e-8, 1e-9, step),
            ("series sum at 3.02", N["series sum at 3.02"], 2.2033449, 1e-7, ser),
            ("series sum at 3.03", N["series sum at 3.03"], 2.3132683, 1e-7, ser),
            ("series sum minus Delta at 3.02", N["series sum - Delta at 3.02"], 4.0e-5, 1e-6, ser),
            ("series sum minus Delta at 3.03", N["series sum - Delta at 3.03"], 5.6e-7, 1e-8, ser),
            ("the 3.02 difference is inside the tail estimate", float(N["series sum - Delta at 3.02"] <= N["series tail estimate at 3.02"]), 1, 0.1, ser),
            ("the 3.03 difference is inside the tail estimate", float(N["series sum - Delta at 3.03"] <= N["series tail estimate at 3.03"] * 1.001), 1, 0.1, ser),
            ("local exponent, lowest point", N["L at the lowest midpoint"], 0.072, 1e-3, ex),
            ("D of the lowest point", N["D of the lowest midpoint"], 3.008859375, 1e-9, ex),
            ("local exponent, peak", N["L peak"], 0.163, 1e-3, ex),
            ("D of the peak", N["D of the L peak"], 3.1, 0.1, ex),
            ("L stays below 0.15 up to", N["L falls below 0.15 at midpoints D <="], 3.049, 1e-3, ex),
            ("largest |measured - formula|", N["largest |L - formula|"], 6.8e-3, 1e-4, ex),
            ("L at 3.04275", N["L at 3.04275"], 0.1442, 1e-4, ex),
            ("formula L at 3.04275", N["formula L at 3.04275"], 0.1443, 1e-4, ex),
            ("L at 3.039375", N["L at 3.039375"], 0.1410, 1e-4, ex),
            ("formula L at 3.039375", N["formula L at 3.039375"], 0.1412, 1e-4, ex),
            ("both within 2e-4 of the formula", max(abs(N["L - formula at 3.04275"]), abs(N["L - formula at 3.039375"])), 2e-4, 1e-4, ex)]


@check
def lowD_formula_bound():
    """README, the low-D figure's caption: the sqrt(D - 3) formula (hp/plot_lowD_values.py C_DELTA) against every point
    of hp/data/delta_dd_lowD.csv at its largest M, D <= 4"""
    import csv
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import plot_lowD_values as P
    rows = [r for r in csv.DictReader(l for l in open(os.path.join(ROOT, "hp/data/delta_dd_lowD.csv")) if not l.startswith("#"))]
    best = {}
    for r in rows:
        D, M = float(r["D"]), int(r["M"])
        if D <= 4.0 and (D not in best or M > best[D][0]):
            best[D] = (M, float(r["Delta_hi"]) + float(r["Delta_lo"] or 0))
    err = sorted(abs(P.formula(P.C_DELTA, D) - v) for D, (M, v) in best.items())
    return [("worst point against the sqrt(D - 3) formula, D <= 4", err[-1], 1.9e-5, 1e-6, [("notes/LOWD_FIGURES.md", "lies within 1.9×10⁻⁵ of the √(D − 3) formula")]),
            ("seventh worst point (the rest)", err[-7], 8e-6, 1e-6, [("notes/LOWD_FIGURES.md", "the rest within 8×10⁻⁶")])]


@check
def gamma_formula_dd():
    """README "gamma": the rational gamma formula (the stored coefficients) against the double-double gamma points
    (hp/data/gamma_dd.jsonl) for D <= 30 and at D = 61"""
    sys.path.insert(0, os.path.join(ROOT, "solver"))
    import formula_all
    rows = [json.loads(l) for l in open(os.path.join(ROOT, "hp/data/gamma_dd.jsonl"))]
    g = [(r["D"], r["gamma"]) for r in rows if "gamma" in r]
    e30 = max(abs(float(formula_all.gamma(D)) - v) for D, v in g if D <= 30)
    e61 = max(abs(float(formula_all.gamma(D)) - v) for D, v in g if 60 <= D <= 61.1)
    txt = [("README.md", "The rational γ formula is within 1.2×10⁻⁹"), ("README.md", "off by 1.0×10⁻⁷ at D = 61")]
    return [("gamma formula against the double-double gamma, D <= 30", e30, 1.2e-9, 1e-10, txt), ("the same at D = 61", e61, 1.0e-7, 1e-8, txt)]


@check(dps=60)
def loader_exact():
    """hp/dd_fits_mp.load_points must return hi + lo of every CSV row exactly. The CSV stores repr() of each double;
    reading those strings as decimals at 60 digits moves a point by up to 2e-16 (notes/NUMERICS_REVIEW.md F7,
    notes/LOADER_FIX.md). The control reads them that way here and must be caught by the same comparison."""
    from fractions import Fraction
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import dd_fits_mp as F
    mp = F.mp

    def exact(x):                                    # an mpf as a Fraction, exactly
        man, exp = x.man_exp
        return Fraction(man) * Fraction(2) ** exp

    pts, _ = F.load_points()
    rows = [c for c in (r.strip().split(",") for r in list(open(os.path.join(ROOT, "hp/data/delta_dd.csv")))[1:])
            if not c[6].startswith("lowD")]       # load_points reads the continuation rows only
    want = {round(float(c[0]), 6): Fraction(float(c[1])) + Fraction(float(c[2])) for c in rows}
    n_bad = sum(exact(pts[k]) != v for k, v in want.items()) + len(set(pts) ^ set(want))
    old = {round(float(c[0]), 6): mp.mpf(c[1]) + mp.mpf(c[2]) for c in rows}     # the parse before the fix
    n_old = sum(exact(old[k]) != v for k, v in want.items())
    return [("CSV rows whose loaded value differs from the exact hi + lo", n_bad, 0, 1, []),
            ("control: the decimal-string parse is caught (rows differing > 0)", int(n_old > 0), 1, 1, [])]


@check
def parts_exact():
    """The stored parts of a Delta (repr() of an f64 in delta_all.csv, delta_qd.csv, delta_series.csv) are read as the doubles,
    not as their decimal text (hp/dd_parts.py, notes/DD_PARTS.md). Planted rows with a known exact sum come back exactly, the
    text reading misses them by 1e-17 or more (the control), and no file outside the JSON sites reads a part as text."""
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import dd_parts
    return [(label, int(not ok), 0, 1, []) for label, ok, _ in dd_parts.check(root=ROOT)]


@check
def gamma_points():
    pts = {}
    for fn in ("hp/data/gamma_dd.jsonl", "hp/data/local/gamma_dd.jsonl"):
        for line in open(os.path.join(ROOT, fn)):
            r = json.loads(line)
            if r.get("lam"):
                pts[round(r["D"], 4)] = r["lam"]
    txt = [("README.md", "67 points, D = 8.25–61")]
    return [("gamma points", len(pts), 67, 1, txt),
            ("gamma lowest D", min(pts), 8.25, 0.01, txt),
            ("gamma highest D", max(pts), 61, 1, txt)] + gamma_all_counts()


def gamma_all_counts():
    """notes/ERR_SCATTER.md "The gamma table": the rows of hp/data/gamma_all.csv by kind, and those without an err"""
    import csv
    g = list(csv.DictReader(open(os.path.join(ROOT, "hp/data/gamma_all.csv"))))
    N = "notes/ERR_SCATTER.md"
    t = [(N, "211 rows (32 low-D,\n16 at high M between D 3.125 and 3.475, 3 tau-mapped, 41 on the tilted states, 17 on the stretched grid, 67\ncontinuation D"),
         (N, "35 large-D rows")]
    n = lambda k: sum(r["kind"] == k for r in g)                                          # noqa: E731
    return [("gamma_all.csv rows", len(g), 211, 1, t), ("gamma_all.csv low-D rows", n("lowD"), 32, 1, t),
            ("gamma_all.csv high-M rows", n("highM"), 16, 1, t),
            ("gamma_all.csv tau rows", n("tau"), 3, 1, t), ("gamma_all.csv stretched rows", n("stretched"), 17, 1, t),
            ("gamma_all.csv continuation rows", n("dd"), 67, 1, t), ("gamma_all.csv large-D rows", n("form_s"), 35, 1, t),
            ("gamma_all.csv high-M rows with gamma dM", sum(r["kind"] == "highM" and bool(r["err"]) for r in g), 8, 1,
             [(N, "6 low-D rows, 8 high-M rows")]),
            ("gamma_all.csv rows without an err", sum(not r["err"] for r in g), 178, 1, [(N, "not an error bar for gamma: 178 of the 211 rows")])]


@check
def gamma_tau_3044(path=None):
    """hp/data/gamma_tau_lowD.csv (#1094): gamma(D = 3.044375) on the tau-mapped grid at M' 96, 128 and 160, read here
    from the data file and not through hp/export_lowD.py: the M' 160 value, the change from M' 128 (the table's err), the
    change from M' 96 to 128 and their ratio, and gamma = 1/lambda of the M' 160 record. No document quotes them yet."""
    import csv
    path = path or os.path.join(ROOT, "hp/data/gamma_tau_lowD.csv")
    rows = sorted(csv.DictReader(open(path)), key=lambda r: int(r["Mp"]))
    g = {int(r["Mp"]): float(r["gamma"]) for r in rows}
    d160, d128 = g[160] - g[128], g[128] - g[96]
    return [("gamma(3.044375), M' 160", g[160], 0.15793474012, 1e-11, []),
            ("gamma change M' 128 to 160", d160, -3.9e-10, 1e-11, []),
            ("gamma change M' 96 to 128", d128, -2.874e-8, 1e-11, []),
            ("ratio of those changes", abs(d128 / d160), 73, 1, []),
            ("lambda * gamma, M' 160", float(rows[-1]["lam"]) * g[160], 1.0, 1e-12, [])]


DINF, BAR = 1.6438937454, 3.0e-9
RANGE = (1.6438937450, 1.6438937506)   # the 48 fits of the window to D 67.767091 (hp/data/planted_dinf_w67.json, "real")
BIAS = 2.405e-9   # the correction applied to the centre of the 48-fit range (README, "Is the period analytic in 1/D?"): the planted test's o
W67 = "hp/data/planted_dinf_w67.json"


def planted_offsets():
    """Centre minus planted limit at the window to D 67.767091: seed 1 of the plants T1-T5 (hp/data/planted_dinf_w67.json), the
    independent test's N1-N3 (hp/review/rv2_planted_w67.log), and the largest |centre - o - L| of the ten held-out runs."""
    t = json.load(open(os.path.join(ROOT, W67)))
    rep = [t["runs"][f"T{i}_s1"]["centre_minus_L"] for i in range(1, 6)]
    held = max(abs(t["runs"][f"T{i}_s{s}"]["centre_minus_L"] - t["o"]) for i in range(1, 6) for s in (2, 3))
    log = open(os.path.join(ROOT, "hp/review/rv2_planted_w67.log"), encoding="utf-8").read()
    rev = {m.group(1): float(m.group(2)) for m in re.finditer(r"^(N[0-9]) .*?centre off by ([+-][0-9.e+-]+);", log, re.M)}
    return rep, rev, held


@check
def dinf_quotes():
    """Delta_inf is the centre of the 48-fit range (the fits to D <= 65.0 and 67.767091) less the planted-truth offset o of
    hp/planted_dinf_w67.py; the bar B holds every graded plant (T1-T5, the independent test's N1-N3) and the fit range but its
    top 2.2e-9; every quote of Delta_inf in the README and the papers carries the same value and bar."""
    rep, rev, held = planted_offsets()
    t = json.load(open(os.path.join(ROOT, W67)))
    lo, hi = float(t["real"]["lo"]), float(t["real"]["hi"])
    centre = (lo + hi) / 2
    readme = [("notes/DINF_FITS.md", "1.6438937450–1.6438937506")]
    # the spread of the 24 fits of each upper end, the old window's (D <= 61.03) from the stored run of dinf_budget.py on it
    old = float(re.search(r"D <= 61\.03 \(all data\)\s+24 fits:.*?spread ([0-9.e+-]+)",
                          open(os.path.join(ROOT, "hp/data/loader_fix/R8_dinf_budget.log"), encoding="utf-8").read()).group(1))
    items = [("fit range, low end", lo, RANGE[0], 1e-10, readme), ("fit range, high end", hi, RANGE[1], 1e-10, readme),
             ("centre of the fit range", centre, 1.6438937478, 1e-10, [("notes/DINF_FITS.md", "centred on 1.6438937478")]),
             ("planted offset, seed 1, lowest of T1-T5", min(rep), 1.7e-9, 0.1e-9, [("notes/DINF_FITS.md", "centre comes out 1.7–2.6×10⁻⁹ too high")]),
             ("planted offset, seed 1, highest of T1-T5", max(rep), 2.6e-9, 0.1e-9, [("notes/DINF_FITS.md", "centre comes out 1.7–2.6×10⁻⁹ too high")]),
             ("correction o = the mean planted offset", t["o"], BIAS, 1e-12, [("notes/DINF_FITS.md", "the centre less 2.4×10⁻⁹:")]),
             ("correction, quoted", BIAS, 2.4e-9, 0.1e-9, [("notes/DINF_FITS.md", "2.4×10⁻⁹ on")]),
             ("correction within the measured offsets", min(max(BIAS, min(rep)), max(rep)), BIAS, 1e-12, []),
             ("Delta_inf = centre less the correction", centre - BIAS, DINF, 1e-10, readme),
             ("bar reaches the bottom of the fit range", max(DINF - BAR, RANGE[0]), RANGE[0], 1e-12, []),
             ("fit range above the bar (quoted 2.2e-9)", RANGE[1] - (DINF + BAR), 2.2e-9, 0.1e-9, [("notes/DINF_FITS.md", "except its top 2.2×10⁻⁹")]),
             ("bar contains every graded plant", max(BAR, max(abs(o - BIAS) for o in rep + [rev[k] for k in ("N1", "N2", "N3")])), BAR, 1e-12, []),
             ("largest deviation of the seed-1 offsets from o", max(abs(o - BIAS) for o in rep), 7e-10, 1e-10, [("notes/DINF_FITS.md", "(7×10⁻¹⁰), rounded up to one figure")]),
             ("largest |centre - o - L| of the ten held-out runs", held, 8.6e-10, 0.1e-10, [("notes/DINF_FITS.md", "at most 8.6×10⁻¹⁰ away")]),
             ("independent test N1: centre about the planted limit", rev["N1"], 3.4e-9, 0.1e-9, [("notes/DINF_FITS.md", "3.4×10⁻⁹, −1.6×10⁻¹⁰ and +5×10⁻¹¹ above it")]),
             ("independent test N2", rev["N2"], -1.6e-10, 0.1e-10, [("notes/DINF_FITS.md", "3.4×10⁻⁹, −1.6×10⁻¹⁰ and +5×10⁻¹¹ above it")]),
             ("independent test N3", rev["N3"], 5e-11, 1e-11, [("notes/DINF_FITS.md", "3.4×10⁻⁹, −1.6×10⁻¹⁰ and +5×10⁻¹¹ above it")]),
             ("independent test: the worst |centre - o - L| of N1-N3", max(abs(rev[k] - BIAS) for k in ("N1", "N2", "N3")), 2.6e-9, 0.1e-9,
              [("notes/DINF_FITS.md", "the farthest 2.6×10⁻⁹ from it")]),
             ("independent test N4 (ten times N3's error): centre below the planted limit", -rev["N4"], 1.8e-8, 0.1e-8, [("notes/DINF_FITS.md", "puts the centre 1.8×10⁻⁸ below the")]),
             ("spread of the 24 fits of upper end D <= 61.03", old, 1.2e-8, 0.1e-8, [("notes/DINF_FITS.md", "spread 1.2×10⁻⁸ on D ≤ 61.03")]),
             ("spread of the 24 fits of upper end D <= 65.0", t["real"]["spread_65.0"], 5.5e-9, 0.1e-9, [("notes/DINF_FITS.md", "5.5×10⁻⁹ on D ≤ 65.0")]),
             ("spread of the 24 fits of upper end D <= 67.767091", t["real"]["spread_67.767091"], 2.3e-9, 0.1e-9, [("notes/DINF_FITS.md", "2.3×10⁻⁹ on D ≤ 67.77")])]
    pat = re.compile(r"1\.6438937454\s*(?:±|\\pm)\s*([0-9.]+)(?:\s*(?:×|\\times)\s*10\^?\{?([⁻\-−]?[0-9⁰¹²³⁴⁵⁶⁷⁸⁹]+)\}?)?")
    old_q = re.compile(r"1\.64389375\s*(?:±|\\pm)|1\.643893746")
    sup = str.maketrans("⁻⁰¹²³⁴⁵⁶⁷⁸⁹−", "-0123456789-")
    for doc in ("README.md", "paper/physics/main.tex", "paper/math/main.tex"):
        for m in pat.finditer(DOCS[doc]):
            v = float(m.group(1)) * (10 ** int(m.group(2).translate(sup)) if m.group(2) else 1)
            items.append((f"bar quoted in {doc}: '{m.group(0)}'", BAR, v, 1e-10, []))
        items.append((f"old quote (1.64389375 ± or 1.643893746) left in {doc}", len(old_q.findall(DOCS[doc])), 0, 1, []))
    return items


@check
def planted_grid(extra_row=None):
    """hp/planted_dinf.py draws its noise along the real D grid, so the offsets of hp/data/planted_dinf.log (README,
    "0.79–0.88×10⁻⁸") hold for that grid only: the 857 rows of D <= 61.03 that the 48 fits of hp/dinf_budget.py read. The
    grid must be the logged one (row count and SHA-256 of its D list), and the fingerprint must react to a row more, a row
    less, an uncut table, and not to a row above 61.03. extra_row puts one more row into the table: --selftest reruns this
    check with it (MUTATIONS) and demands that it fail."""
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import planted_dinf
    return [(label, int(not ok), 0, 1, []) for label, ok in planted_dinf.grid_checks(extra_row)]


@check
def planted_grid_w67(extra_row=None):
    """hp/planted_dinf_w67.py (#1189 part 1): the planted test of the Delta_inf bar at the fit window to D 67.767091, notes/DINF_WINDOW.md.
    Its D grid must be the logged one (1199 rows, SHA-256 of the D list) and the fingerprint must react to a row more, a row less, the
    old window's rows, and not to a row above the end; and hp/data/planted_dinf_w67.json holds the verdict that the note quotes: PASS,
    bar B 3.0e-9, correction 2.405e-9, G1 and G2 in all ten held-out runs, every control fired. extra_row puts one more row into the
    table: --selftest reruns this check with it (MUTATIONS) and demands that it fail."""
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import planted_dinf_w67
    out = [(label, int(not ok), 0, 1, []) for label, ok in planted_dinf_w67.grid_checks(extra_row)]
    r = json.load(open(os.path.join(ROOT, "hp/data/planted_dinf_w67.json")))
    t = [("notes/DINF_WINDOW.md", "B = 3.0×10⁻⁹"), ("notes/DINF_WINDOW.md", "G1 and G2 hold in 10 of 10")]
    return out + [("the bar B of the planted test at the window to D 67.77", r["B"], 3.0e-9, 1e-10, t),
                  ("the correction o (mean planted offset)", r["o"], 2.405e-9, 1e-12, [("notes/DINF_WINDOW.md", "+2.405×10⁻⁹")]),
                  ("held-out runs that break G1 or G2", len(r["heldout_fails"]), 0, 1, t),
                  ("the verdict is PASS (1 = yes)", int(r["verdict"] == "PASS"), 1, 1, t),
                  ("every control of the test fired (1 = yes)", int(all(r["controls"].values())), 1, 1, t)]


@check
def rv2_window():
    """hp/review/rv2_planted.py --window=67.767091 (#1189), notes/DINF_WINDOW.md "The second test at the window": the second planted test of the
    Delta_inf bar, its truth the README's rational formula, at the fit window to D 67.77. Read from hp/review/rv2_planted_w67.log: the centre
    of the 48 limits about the planted limit for N1, N2, N3, the control C1 outside its range, and the verdict SURVIVES (|centre - o - L| <= B
    with o = 2.405e-9, B = 3.0e-9 of the planted_dinf_w67 test)"""
    import re
    log = open(os.path.join(ROOT, "hp/review/rv2_planted_w67.log"), encoding="utf-8").read()
    t = [("notes/DINF_WINDOW.md", "SURVIVES")]
    out = []
    for name, want in (("N1 real residual pattern", 3.42e-9), ("N2 iid per-band noise", -1.57e-10), ("N3 N1 + 3e-15 above 60.1", 5.4e-11)):
        m = re.search(re.escape(name) + r".*?centre off by ([+-][\d.e+-]+);.*?; (inside|OUTSIDE)", log)
        out += [(f"{name}: centre about the planted limit", float(m.group(1)), want, 1e-11 if abs(want) > 1e-10 else 1e-12, t),
                (f"{name}: planted limit inside the range (1 = yes)", int(m.group(2) == "inside"), 1, 1, t)]
    m = re.search(r"C1 control.*?; (inside|OUTSIDE)", log)
    out.append(("C1 control falls outside the range (1 = yes)", int(m.group(1) == "OUTSIDE"), 1, 1, t))
    out.append(("the verdict is SURVIVES (1 = yes)", int("VERDICT: SURVIVES" in log), 1, 1, t))
    return out


@check
def ladder_fit_band(shift=None):
    """hp/data/ladder_fit_band.csv (#1177 step 3, option C), notes/LADDER_BAND.md: the ladder fit's value and E at the D of the band D 253-260's
    weak rows against the Delta table: the 133 rows the table holds (kind ladder_fit), the 138 chain_fit rows kept in delta_replaced.csv, E from
    7.0e-20 to 1.33e-19, and at the fourteen D with a direct solve (use "check") |direct - fit| against E and the solve's err_sum: the largest
    1.9e-22, every one inside its E, and the file predicted from the ladder records the table holds. The same fit's rows at D 260 to 390 (the
    12 series rows it replaced) and at D 400, 2828.43 and 5656.85 (held-bias rows), and the open D 1414 (item 4): E, the replaced row's distance
    from the fit and its share of its own err. Below the fit's lowest record (D 250): the direct solve at D 245.637 as a check, and the 8 weak-pivot
    rows of D 246.26 to 249.87 that take the fit's value (E, each row's distance from it and its share of its own err); and mm5's solves at
    D 228.131 and 216.131 as checks with the 34 spread rows of D 217.13 to 245.14 that take the fit's value, the table's chain_fit rows from D 216.13 up. shift moves the first check's fit by 1e-18: --selftest reruns this check with it (MUTATIONS) and
    demands that it fail."""
    import csv
    import mpmath as mp
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import export_delta_all as X
    L = "notes/LADDER_BAND.md"
    tab = list(csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_all.csv"))))
    rep = list(csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_replaced.csv"))))
    band = list(csv.DictReader(open(os.path.join(ROOT, "hp/data/ladder_fit_band.csv"))))
    by = {r["D"]: r for r in tab}
    rows = [r for r in band if r["use"] == "row"]
    E = [float(r["E"]) for r in rows if 253 < float(r["D"]) < 260]
    last = lambda q, n: 10.0 ** (math.floor(math.log10(abs(q))) - n)      # noqa: E731  the unit of q's last printed digit, n + 1 digits
    quoted = {"228.13125": ("| 228.131 | −4.35×10⁻²⁰ | 1.35×10⁻¹⁸ | 5.6×10⁻²⁰ |", -4.35e-20, 1.35e-18),
              "216.13125": ("| 216.131 | −2.10×10⁻¹⁹ | 3.99×10⁻¹⁸ | 5.3×10⁻²⁰ |", -2.1e-19, 3.99e-18),
              "330.0": ("| 330 | −1.63×10⁻²³ | 2.12×10⁻²² | 1.9×10⁻²⁰ |", -1.63e-23, 2.12e-22),
              "245.6366177558899": ("| 245.637 | −1.62×10⁻²¹ | 2.72×10⁻¹⁹ | 2.6×10⁻²⁰ |", -1.62e-21, 2.72e-19),
              "253.06821491606533": ("| 253.068 | −1.12×10⁻²² | 1.35×10⁻¹⁹ | 1.5×10⁻²¹ |", -1.12e-22, 1.35e-19),
              "256.5686101485725": ("| 256.569 | −1.71×10⁻²² | 9.64×10⁻²⁰ | 3.6×10⁻²² |", -1.71e-22, 9.64e-20),
              "255.05502977642467": ("| 255.055 | −1.53×10⁻²² | 1.12×10⁻¹⁹ | 1.4×10⁻²⁰ |", -1.53e-22, 1.12e-19),
              "258.06797467813294": ("| 258.068 | −1.82×10⁻²² | 8.33×10⁻²⁰ | 8.7×10⁻²¹ |", -1.82e-22, 8.33e-20),
              "259.0": ("| 259.0 | −1.85×10⁻²² | 7.60×10⁻²⁰ | 2.9×10⁻²¹ |", -1.85e-22, 7.6e-20),
              "259.89943950473935": ("| 259.8994 | −1.86×10⁻²² | 6.96×10⁻²⁰ | 6.3×10⁻²¹ |", -1.86e-22, 6.96e-20),
              "259.903": ("| 259.903 | −1.86×10⁻²² | 6.95×10⁻²⁰ | 6.3×10⁻²¹ |", -1.86e-22, 6.95e-20),
              "263.0": ("| 263 | −1.79×10⁻²² | 5.10×10⁻²⁰ | 1.2×10⁻²⁰ |", -1.79e-22, 5.1e-20),
              "265.08": ("| 265.08 | −1.68×10⁻²² | 4.13×10⁻²⁰ | 9.2×10⁻²¹ |", -1.68e-22, 4.13e-20),
              "267.0": ("| 267 | −1.55×10⁻²² | 3.38×10⁻²⁰ | 2.4×10⁻²⁰ |", -1.55e-22, 3.38e-20)}
    items = [("ladder_fit rows of D 253 to 260 in the table", sum(r["kind"] == "ladder_fit" and 253 < float(r["D"]) < 260 for r in tab), 133, 1, [(L, "The other 133 take the ladder fit's value")]),
             ("rows of the file with use row", len(rows), 196, 1, []),
             ("chain_fit rows of D 253 to 260 kept in delta_replaced.csv", sum(r["kind"] == "chain_fit" and float(r["D"]) > 253 for r in rep), 138, 1, [(L, "The 138 chain_fit rows they replace")]),
             ("smallest E of the rows of D 253 to 260", min(E), 7.0e-20, 0.1e-20, [(L, "E from 7.0×10⁻²⁰ at D 259.899")]),
             ("largest E of the rows of D 253 to 260", max(E), 1.33e-19, 0.01e-19, [(L, "1.33×10⁻¹⁹ at D 253.210")]),
             ("the file's ladder fingerprint equals the table's (1 = yes)", int(band[0]["input"] == X.ladder_input(tab)), 1, 1, [])]
    diffs, inside = [], []
    with mp.workdps(60):
        for r in band:
            if r["use"] != "check":
                continue
            t = by[r["D"]] if r["D"] in by else next(x for x in tab if abs(float(x["D"]) - float(r["D"])) < 1e-9)
            fit = mp.mpf(r["Delta"]) + (mp.mpf("1e-18") if shift and not diffs else 0)
            d = float(mp.mpf(t["Delta"]) - fit)
            diffs.append(d)
            inside.append(abs(d) <= float(r["E"]) and t["kind"] == "direct")
            txt, qd, qe = quoted[next(k for k in quoted if abs(float(k) - float(r["D"])) < 1e-9)]
            items += [(f"direct - fit at D {float(r['D']):g}", d, qd, last(qd, 2), [(L, txt)]),
                      (f"its E at D {float(r['D']):g}", float(r["E"]), qe, last(qe, 2), [(L, txt)])]
    items += [("the largest |direct - fit| at the eleven checks from D 253", max(abs(d) for d, r in zip(diffs, [x for x in band if x["use"] == "check"]) if float(r["D"]) > 250), 1.9e-22, 0.1e-22, [(L, "The largest |direct − fit| is 1.9×10⁻²²"), ("README.md", "from it by at most 1.9×10⁻²²")]),
              ("every |direct - fit| inside its E, at a direct row (1 = yes)", int(all(inside)), 1, 1, [])]
    near = [float(r["err"]) for r in tab if r["kind"] == "direct" and 253 <= float(r["D"]) <= 267]
    items += [("full solves from D 253.07 to 267", len(near), 10, 1, [("README.md", "on the ten from D = 253.07 to 267")]),
              ("their smallest err_sum", min(near), 3.6e-22, 0.05e-22, [("README.md", "3.6×10⁻²² to 2.4×10⁻²⁰ on the ten")]),
              ("their largest err_sum", max(near), 2.4e-20, 0.05e-20, [("README.md", "3.6×10⁻²² to 2.4×10⁻²⁰ on the ten")])]
    # item 4: the series rows (D 260 to 390) and the held-bias rows (D 400, 2828.43, 5656.85) the fit took over, and the open D 1414
    ser = [r for r in rep if r["kind"] == "series"]
    sD = [r["D"] for r in ser]
    bfit = {r["D"]: r for r in band}                 # the fit's value and E at every D of the file, a row, a check or open
    with mp.workdps(60):
        sd = [float(mp.mpf(r["Delta"]) - mp.mpf(bfit[r["D"]]["Delta"])) for r in ser]
    sshare = [d / float(r["err"]) for d, r in zip(sd, ser)]
    sE = [float(bfit[D]["E"]) for D in sD]
    items += [("ladder_fit rows of D 260 to 390 in the table", sum(r["kind"] == "ladder_fit" and 260 <= float(r["D"]) <= 390 for r in tab), 11, 1,
               [(L, "11 of them kind `ladder_fit`"), ("README.md", "the 12 series rows")]),
              ("series rows kept in delta_replaced.csv", len(ser), 12, 1, [(L, "The 12 rows of kind series, D 260 to 390")]),
              ("rows kept in delta_replaced.csv", len(rep), 358, 1, [(L, "358 rows in all")]),
              ("held-bias rows kept in delta_replaced.csv", sum(r["kind"] == "direct" for r in rep), 3, 1,
               [(L, "and so do the held-bias direct rows at D 400, 2828.43 and 5656.85"), ("README.md", "D = 400, 2828.43 and 5656.85")]),
              ("smallest E at the series D", min(sE), 1.3e-23, 0.05e-23, [(L, "6.9×10⁻²⁰ at D 260 and 1.3×10⁻²³ at D 390")]),
              ("largest E at the series D", max(sE), 6.9e-20, 0.1e-20, [(L, "6.9×10⁻²⁰ at D 260 and 1.3×10⁻²³ at D 390")]),
              ("smallest series row - fit", min(sd), 7.0e-12, 0.1e-12, [(L, "7.0×10⁻¹² at D 260 to 2.1×10⁻¹¹ at D 390")]),
              ("largest series row - fit", max(sd), 2.1e-11, 0.1e-11, [(L, "7.0×10⁻¹² at D 260 to 2.1×10⁻¹¹ at D 390")]),
              ("largest share of a series row's own err", max(sshare), 0.08, 0.01, [(L, "at most 0.08 of its own err at every D"),
               ("README.md", "at most 0.08 of that error from the fit")])]
    held = {"400.0": ("| 400 | +1.70×10⁻¹¹ | 8.7×10⁻¹⁰ | 0.02 | 8.9×10⁻²⁴ |", 1.70e-11, 8.7e-10, 0.02, 8.9e-24),
            "1414.0": ("| 1414 (open) | −3.00×10⁻¹⁰ | 5.3×10⁻¹⁰ | 0.57 | 8.2×10⁻²⁶ |", -3.00e-10, 5.3e-10, 0.57, 8.2e-26),
            "2828.4271247461903": ("| 2828.43 | −4.50×10⁻¹⁰ | 5.1×10⁻¹⁰ | 0.88 | 9.0×10⁻²⁶ |", -4.50e-10, 5.1e-10, 0.88, 9.0e-26),
            "5656.854249492381": ("| 5656.85 | −5.38×10⁻¹⁰ | 5.1×10⁻¹⁰ | 1.06 | 7.0×10⁻²⁶ |", -5.38e-10, 5.1e-10, 1.06, 7.0e-26)}
    fit = {r["D"]: r for r in band if r["use"] in ("row", "open")}
    old = {r["D"]: r for r in rep if r["kind"] == "direct"}
    old["1414.0"] = by["1414.0"]
    for D, (txt, qd, qerr, qshare, qE) in held.items():
        with mp.workdps(60):
            d = float(mp.mpf(old[D]["Delta"]) - mp.mpf(fit[D]["Delta"]))
        e = float(old[D]["err"])
        items += [(f"held-bias row - fit at D {float(D):g}", d, qd, last(qd, 2), [(L, txt)]),
                  (f"the held-bias row's err at D {float(D):g}", e, qerr, last(qerr, 1), [(L, txt)]),
                  (f"its share of its own err at D {float(D):g}", abs(d) / e, qshare, 0.01, [(L, txt)] + ([(L, "the held-bias row lies 1.06 of its own err from the fit")] if D.startswith("5656") else [])
                   + ([(L, "the row lies 0.88 of its err from it")] if D.startswith("2828") else [])),
                  (f"E of the fit at D {float(D):g}", float(fit[D]["E"]), qE, last(qE, 1), [(L, txt)])]
    # below the fit's lowest record (D 250): mm5's solve at D 245.637 and the 8 weak-pivot rows between it and D 250
    p1 = by["245.6366177558899"]
    old1 = next(r for r in rep if r["D"] == "245.6366177558899")
    low = [r for r in rep if r["kind"] == "chain_fit" and 246 < float(r["D"]) < 250]
    with mp.workdps(60):
        ld = [float(mp.mpf(r["Delta"]) - mp.mpf(bfit[r["D"]]["Delta"])) for r in low]
        d1 = float(mp.mpf(old1["Delta"]) - mp.mpf(p1["Delta"]))
    lshare = [abs(d) / float(r["err"]) for d, r in zip(ld, low)]
    lE = [float(bfit[r["D"]]["E"]) for r in low]
    items += [("its err_sum at D 245.637", float(p1["err"]), 2.6e-20, 0.1e-20, [(L, quoted["245.6366177558899"][0])]),
              ("the replaced chain row at D 245.637 minus the direct row", d1, -2.36e-11, 0.01e-11,
               [(L, "lay 2.36×10⁻¹¹ from the direct solve, 0.59 of its own err")]),
              ("its share of its own err (4.0e-11)", abs(d1) / float(old1["err"]), 0.59, 0.01, [(L, "lay 2.36×10⁻¹¹ from the direct solve, 0.59 of its own err")]),
              ("ladder_fit rows of D 246 to 250 in the table", sum(r["kind"] == "ladder_fit" and 246 < float(r["D"]) < 250 for r in tab), 8, 1,
               [(L, "the 8 weak-pivot rows of D 246.26 to 249.87"), ("README.md", "the 8 weak-pivot rows")]),
              ("chain_fit rows of D 246 to 250 kept in delta_replaced.csv", len(low), 8, 1, [(L, "the 8 weak-pivot rows of D 246.26 to 249.87")]),
              ("smallest E of those 8 rows", min(lE), 1.8e-19, 0.1e-19, [(L, "E of the fit is 1.8×10⁻¹⁹ to 2.6×10⁻¹⁹ there")]),
              ("largest E of those 8 rows", max(lE), 2.6e-19, 0.1e-19, [(L, "E of the fit is 1.8×10⁻¹⁹ to 2.6×10⁻¹⁹ there")]),
              ("smallest |row - fit| of those 8 rows", min(abs(d) for d in ld), 6.0e-11, 0.1e-11, [(L, "from 6.0×10⁻¹¹ to 4.9×10⁻⁹")]),
              ("largest |row - fit| of those 8 rows", max(abs(d) for d in ld), 4.9e-9, 0.1e-9, [(L, "from 6.0×10⁻¹¹ to 4.9×10⁻⁹")]),
              ("smallest share of the row's own err", min(lshare), 0.06, 0.01, [(L, "0.06 to 0.48 of their own err")]),
              ("largest share of the row's own err", max(lshare), 0.48, 0.01, [(L, "0.06 to 0.48 of their own err")])]
    # D 250.17 to 252.61: above the lowest record, inside the fit's data
    up = [r for r in rep if r["kind"] == "chain_fit" and 250 < float(r["D"]) < 253]
    with mp.workdps(60):
        ud = [float(mp.mpf(r["Delta"]) - mp.mpf(bfit[r["D"]]["Delta"])) for r in up]
    ushare = [abs(d) / float(r["err"]) for d, r in zip(ud, up)]
    uE = [float(bfit[r["D"]]["E"]) for r in up]
    allE = [float(r["E"]) for r in rows if 216 < float(r["D"]) < 260]
    items += [("ladder_fit rows of D 250 to 253 in the table", sum(r["kind"] == "ladder_fit" and 250 < float(r["D"]) < 253 for r in tab), 7, 1,
               [(L, "7 weak-pivot rows of D 250.17 to 252.61"), ("README.md", "at the 7 of D = 250.17 to 252.61")]),
              ("chain_fit rows of D 250 to 253 kept in delta_replaced.csv", len(up), 7, 1, [(L, "7 weak-pivot rows of D 250.17 to 252.61")]),
              ("smallest E of those 7 rows", min(uE), 1.4e-19, 0.1e-19, [(L, "E of the fit is 1.4×10⁻¹⁹ to 1.8×10⁻¹⁹ there")]),
              ("largest E of those 7 rows", max(uE), 1.8e-19, 0.1e-19, [(L, "E of the fit is 1.4×10⁻¹⁹ to 1.8×10⁻¹⁹ there")]),
              ("smallest |row - fit| of those 7 rows", min(abs(d) for d in ud), 1.8e-9, 0.1e-9, [(L, "from 1.8×10⁻⁹ to 3.0×10⁻⁷")]),
              ("largest |row - fit| of those 7 rows", max(abs(d) for d in ud), 3.0e-7, 0.1e-7, [(L, "from 1.8×10⁻⁹ to 3.0×10⁻⁷")]),
              ("smallest share of the row's own err, those 7", min(ushare), 0.04, 0.01, [(L, "0.04 to 0.50 of their own err")]),
              ("largest share of the row's own err, those 7", max(ushare), 0.50, 0.01, [(L, "0.04 to 0.50 of their own err")]),
              ("ladder_fit rows of D 216 to 260 in the table", sum(r["kind"] == "ladder_fit" and 216 < float(r["D"]) < 260 for r in tab), 182, 1,
               [("README.md", "by the ladder fit's value at the other 182")]),
              ("chain_fit rows of D 216 to 260 kept in delta_replaced.csv", sum(r["kind"] == "chain_fit" and 216 < float(r["D"]) < 260 for r in rep), 190, 1,
               [("README.md", "259.9 its 190 rows are replaced")]),
              ("smallest E of the rows of D 216 to 260", min(allE), 7.0e-20, 0.1e-20, [("README.md", "7.0×10⁻²⁰ to 3.6×10⁻¹⁸")]),
              ("largest E of the rows of D 216 to 260", max(allE), 3.6e-18, 0.1e-18, [("README.md", "7.0×10⁻²⁰ to 3.6×10⁻¹⁸")])]
    # D 216.13 to 245.14: mm5's P2 and P3 as checks, the 34 spread rows between them and D 245.64 take the fit's value
    spread = [r for r in rep if r["kind"] == "chain_fit" and 216 < float(r["D"]) < 245.5 and r["D"] not in ("228.13125", "216.13125")]
    with mp.workdps(60):
        sp_d = [float(mp.mpf(r["Delta"]) - mp.mpf(bfit[r["D"]]["Delta"])) for r in spread]
        old23 = {D: next(r for r in rep if r["D"] == D and r["kind"] == "chain_fit") for D in ("228.13125", "216.13125")}
        o_d = {D: float(mp.mpf(r["Delta"]) - mp.mpf(by[D]["Delta"])) for D, r in old23.items()}
    sp_sh = [abs(d) / float(r["err"]) for d, r in zip(sp_d, spread)]
    sp_E = [float(bfit[r["D"]]["E"]) for r in spread]
    items += [("ladder_fit rows of D 217 to 246 in the table", sum(r["kind"] == "ladder_fit" and 216 < float(r["D"]) < 246 for r in tab), 34, 1,
               [(L, "the 34 spread rows of D 217.13 to 245.14"), ("README.md", "the 34 rows of D = 217.13 to 245.14")]),
              ("chain_fit rows of D 216 to 246 kept in delta_replaced.csv", sum(r["kind"] == "chain_fit" and 216 < float(r["D"]) < 245.5 for r in rep), 36, 1,
               [(L, "the 36 chain_fit rows of D 216.13 to 245.14")]),
              ("smallest E of those 34 rows", min(sp_E), 2.9e-19, 0.1e-19, [(L, "E of the fit is 2.9×10⁻¹⁹ to 3.6×10⁻¹⁸ there")]),
              ("largest E of those 34 rows", max(sp_E), 3.6e-18, 0.1e-18, [(L, "E of the fit is 2.9×10⁻¹⁹ to 3.6×10⁻¹⁸ there")]),
              ("smallest |row - fit| of those 34 rows", min(abs(d) for d in sp_d), 2.9e-13, 0.1e-13, [(L, "from 2.9×10⁻¹³ to 4.4×10⁻¹²")]),
              ("largest |row - fit| of those 34 rows", max(abs(d) for d in sp_d), 4.4e-12, 0.1e-12, [(L, "from 2.9×10⁻¹³ to 4.4×10⁻¹²")]),
              ("smallest share of the row's own err, those 34", min(sp_sh), 0.008, 0.001, [(L, "0.008 to 0.115 of their own err")]),
              ("largest share of the row's own err, those 34", max(sp_sh), 0.115, 0.001, [(L, "0.008 to 0.115 of their own err")]),
              ("the replaced chain row at D 228.131 minus the direct row", o_d["228.13125"], 4.09e-12, 0.01e-12, [(L, "lay 4.09×10⁻¹² and 3.06×10⁻¹² from the solves")]),
              ("the replaced chain row at D 216.131 minus the direct row", o_d["216.13125"], 3.06e-12, 0.01e-12, [(L, "lay 4.09×10⁻¹² and 3.06×10⁻¹² from the solves")]),
              ("its share of its own err (3.9e-11) at D 228.131", abs(o_d["228.13125"]) / float(old23["228.13125"]["err"]), 0.105, 0.001, [(L, "0.105 and 0.090 of their own err")]),
              ("its share of its own err (3.4e-11) at D 216.131", abs(o_d["216.13125"]) / float(old23["216.13125"]["err"]), 0.090, 0.001, [(L, "0.105 and 0.090 of their own err")]),
              ("its err_sum at D 228.131", float(by["228.13125"]["err"]), 5.6e-20, 0.1e-20, [("README.md", "5.6×10⁻²⁰ at D = 228.13")]),
              ("its err_sum at D 216.131", float(by["216.13125"]["err"]), 5.3e-20, 0.1e-20, [("README.md", "5.3×10⁻²⁰ at D = 216.13")])]
    return items


@check
def formula_refit_dd(shift=None):
    """hp/formula_refit.py (#1189 part 2), notes/FORMULA_REFIT.md: the 11 constants of the README's rational form for Delta refitted on
    the dd rows of delta_all.csv from D 10 (hp/data/formula_refit_dlo10.json). Recomputed here from the stored constants: the largest
    |formula - computed| over D 30.2-67.78 (1.72e-12) and over 10 <= D <= 30.2 (1.53e-11), and the stored constants' 5.84e-8 over
    D 30.2-67.78. shift multiplies the constant a4 by 1 + shift: --selftest reruns this check with 1e-6 (MUTATIONS) and demands that
    it fail."""
    import csv
    from mpmath import mp, mpf, polyval
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    mp.dps = 60
    d = json.load(open(os.path.join(ROOT, "hp/data/formula_refit_dlo10.json")))
    c = d["constants"]["a"] + d["constants"]["b"]
    if shift:
        c[4] *= 1 + shift
    stored = json.load(open(os.path.join(ROOT, "solver/data/formula_coefficients.json")))
    c0 = [float(x) for x in stored["a"]] + [float(x) for x in stored["b"]]

    def f(cc, D):
        e = 1 / (mpf(D) - 2)
        return polyval([mpf(x) for x in cc[8::-1]], e) / (1 + mpf(cc[9]) * e + mpf(cc[10]) * e ** 2)

    err, err0 = {"lo": 0.0, "hi": 0.0}, 0.0
    for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_all.csv"))):
        D = float(r["D"])
        if r["kind"] != "dd" or not 10 <= D <= 67.78:
            continue
        y = sum((mpf(float(r[f"Delta_q{i}"])) for i in range(4) if r[f"Delta_q{i}"] != ""), mpf(0))
        k = "hi" if D > 30.2 else "lo"
        err[k] = max(err[k], float(abs(f(c, D) - y)))
        if k == "hi":
            err0 = max(err0, float(abs(f(c0, D) - y)))
    t = [("notes/FORMULA_REFIT.md", "1.72×10⁻¹²"), ("notes/FORMULA_REFIT.md", "1.53×10⁻¹¹")]
    return [("refit: largest error over D 30.2-67.78", err["hi"], 1.72e-12, 1e-14, t),
            ("refit: largest error over D 10-30.2", err["lo"], 1.53e-11, 1e-13, t),
            ("stored constants: largest error over D 30.2-67.78", err0, 5.84e-8, 1e-10, [("notes/FORMULA_REFIT.md", "5.84×10⁻⁸")]),
            ("held-out D 49.022384: formula - computed", d["held_out"]["49.0"][1], 1.11e-12, 1e-14, [("notes/FORMULA_REFIT.md", "+1.11×10⁻¹²")])]


QFN = "notes/QUADRATIC_FORMULA.md"


@contextlib.contextmanager
def quadform_imports():
    """solver/quadform's formula, algfit, cut_compare and summarize imported afresh and on their own (solver/formula.py is called formula too);
    sys.modules, sys.path, sys.argv (algfit reads its flags from argv[2:]) and flint's precision are put back after"""
    from flint import ctx
    qf = os.path.join(ROOT, "solver", "quadform")
    names = ("formula", "algfit", "cut_compare", "summarize")
    saved = {n: sys.modules.pop(n) for n in names if n in sys.modules}
    argv, prec = sys.argv, ctx.prec
    sys.path.insert(0, qf)
    sys.argv = ["cut_compare"]
    try:
        yield
    finally:
        for n in names:
            sys.modules.pop(n, None)
        sys.modules.update(saved)
        sys.path.remove(qf)
        sys.argv = argv
        ctx.prec = prec


def quadform_recompute(mutate=None):
    """solver/quadform/cut_compare.compute() on the points of hp/data/delta_all.csv (the three refits of the cut series left out), and the
    rows that the loader's amendment drops. mutate first changes a copy of the table: renamed (the err_kind of the continuation rows of D 26.9
    to 39.9 as the loader of 18 November would have read it), lifts (the err of the dd rows at D <= 6 1000 times larger, as before the
    lifts), extra_row (one more dd row)"""
    import csv
    import io
    import shutil
    import tempfile
    from flint import ctx
    with quadform_imports():
        import cut_compare as C
        A = C.A
        ctx.prec = A.PREC                       # load_points adds the parts of a double-double exactly
        Q = json.load(open(os.path.join(ROOT, "solver", "quadform", "data", "formula_q24.json")))
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            if mutate:
                with open(os.path.join(ROOT, "hp", "data", "delta_all.csv"), newline="") as f:
                    rd = csv.DictReader(f)
                    rows, cols = list(rd), rd.fieldnames
                for r in rows:
                    if mutate == "renamed" and r["kind"] == "dd" and (r["err_kind"] == "unconverged" or r["err_kind"].startswith("check ")):
                        r["err_kind"] = "renamed"
                    if mutate == "lifts" and r["kind"] == "dd" and float(r["D"]) <= 6 + 1e-9:
                        r["err"] = repr(float(r["err"]) * 1e3)
                if mutate == "extra_row":
                    rows.append(dict(next(r for r in rows if r["kind"] == "dd"), D="40.123456"))
                with open(os.path.join(tmp, "delta_all.csv"), "w", newline="") as f:
                    w = csv.DictWriter(f, fieldnames=cols)
                    w.writeheader()
                    w.writerows(rows)
                shutil.copy(os.path.join(ROOT, "hp", "data", "delta_replaced.csv"), tmp)      # the chain rows a direct solve outranks
                A.ARGS["table"] = tmp
            allp = A.load_points()
            res = C.compute(allp, Q, refits=False)
            A.ARGS["no_amend"] = "1"
            raw = A.load_points()
        kept = {p[0] for p in allp}
        res["amend_drops"] = [p[0] for p in raw if p[0] not in kept]
        res["points_all"], res["points_no_amend"] = len(allp), len(raw)
        return res


def quadform_leaves(a, b, tol=1e-9, path=""):
    """the leaves of two JSON values that differ (numbers: by more than tol relative), as paths"""
    if isinstance(a, dict) and isinstance(b, dict):
        return [p for k in sorted(set(a) | set(b)) for p in (quadform_leaves(a[k], b[k], tol, f"{path}/{k}") if k in a and k in b else [f"{path}/{k}"])]
    if isinstance(a, list) and isinstance(b, list):
        return [f"{path}: length"] if len(a) != len(b) else [p for i, (x, y) in enumerate(zip(a, b)) for p in quadform_leaves(x, y, tol, f"{path}[{i}]")]
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        return [] if abs(a - b) <= tol * max(abs(a), abs(b)) else [path]
    return [] if a == b else [path]


@check
def quadform_cut_compare(shift=None, mutate=None, dated=None):
    """notes/QUADRATIC_FORMULA.md (#1271): the 24-constant quadratic and the cut-plane series on the points to D 67.77, from
    solver/quadform/data/cut_compare.json (the table of 12 December, with D 3.04335, 3.1, 3.1125, 3.11875, 3.125 and 3.15 at M 512, D 3.2 at M 384, and D 3.35, 3.4, 3.425, 3.475 and 3.5 at M 320) and solver/quadform/data/table_459180e6/cut_compare.json
    (the table of 18 November, commit 459180e6; both made by solver/quadform/cut_compare.py, the second with --table). Every number the note
    quotes from them is an item with the phrase that holds it. The numbers that need no refit are made again from hp/data/delta_all.csv
    through cut_compare.compute (the loader and the quadratic's float64 evaluation are shared with the script that wrote the file, so this
    finds a stale file, not a wrong script; --full reruns the script), together with the counts the note gives of the table's rows.
    shift multiplies the quadratic's chi2/dof in the file by 1 + shift, dated names the file of the dated numbers, and mutate changes the
    table the numbers are made again from (quadform_recompute): --selftest reruns this check with each (MUTATIONS) and demands that it fail"""
    qf = os.path.join(ROOT, "solver", "quadform", "data")
    T = json.load(open(os.path.join(qf, "cut_compare.json")))
    O = json.load(open(os.path.join(qf, dated or os.path.join("table_459180e6", "cut_compare.json"))))
    rowof = lambda J, name: next(r for r in J["rows"] if r["name"].startswith(name))  # noqa: E731
    if shift:
        rowof(T, "quadratic")["chi2dof"] *= 1 + shift
    lowT, highT, lowO = T["quadratic_fit_by_range"]["D <= 6"], T["quadratic_fit_by_range"]["D > 6"], O["quadratic_fit_by_range"]["D <= 6"]
    uT, uO = T["quadratic_unseen_by_kind"], O["quadratic_unseen_by_kind"]
    quoted = [
            ('cut_compare.json: points to D 67.77', T["points"], 1237, 1, 'it has 1237 points to D 67.77 where it had 1235'),
            ('cut_compare.json: points to D 67.77 (18 Nov)', O["points"], 1235, 1, 'it has 1237 points to D 67.77 where it had 1235'),
            ('cut_compare.json: points at D <= 6 (18 Nov)', lowO["n"], 49, 1, '(49 then, 50 now)'),
            ('cut_compare.json: points at D <= 6', lowT["n"], 50, 1, '(49 then, 50 now)'),
            ('cut_compare.json: smallest err at D <= 6 (18 Nov)', lowO["err_range"][0], 1e-15, 1e-16, 'was 1.0×10⁻¹⁵ to 5.2×10⁻⁹ on the 18 November table'),
            ('cut_compare.json: largest err at D <= 6 (18 Nov)', lowO["err_range"][1], 5.2e-09, 1e-10, 'was 1.0×10⁻¹⁵ to 5.2×10⁻⁹ on the 18 November table'),
            ('cut_compare.json: smallest err at D <= 6', lowT["err_range"][0], 1e-15, 1e-16, 'is 1.0×10⁻¹⁵ to 9.1×10⁻¹³ on the 11 December one'),
            ('cut_compare.json: largest err at D <= 6', lowT["err_range"][1], 9.1e-13, 1e-14, 'is 1.0×10⁻¹⁵ to 9.1×10⁻¹³ on the 11 December one'),
            ('cut_compare.json: points (18 Nov)', O["points"], 1235, 1, 'every one of 1235 points within 3.04σ (χ²/dof 0.18)'),
            ('cut_compare.json: quadratic max miss/sigma (18 Nov)', rowof(O, "quadratic")["max_over_sigma"], 3.04, 0.01, 'every one of 1235 points within 3.04σ (χ²/dof 0.18)'),
            ('cut_compare.json: quadratic chi2/dof (18 Nov)', rowof(O, "quadratic")["chi2dof"], 0.18, 0.01, 'every one of 1235 points within 3.04σ (χ²/dof 0.18)'),
            ('cut_compare.json: points beyond 5 sigma at D <= 6', lowT["over_5_sigma"], 48, 1, '48 of the 50 points at D 3.04 to 6.0 are 11σ to 2.8×10⁴σ off'),
            ('cut_compare.json: points at D <= 6', lowT["n"], 50, 1, '48 of the 50 points at D 3.04 to 6.0 are 11σ to 2.8×10⁴σ off'),
            ('cut_compare.json: smallest miss/sigma beyond 5', lowT["over_5_sigma_range"][0], 11, 1, '48 of the 50 points at D 3.04 to 6.0 are 11σ to 2.8×10⁴σ off'),
            ('cut_compare.json: largest miss/sigma beyond 5', lowT["over_5_sigma_range"][1], 28000, 1000, '48 of the 50 points at D 3.04 to 6.0 are 11σ to 2.8×10⁴σ off'),
            ('cut_compare.json: quadratic chi2/dof', rowof(T, "quadratic")["chi2dof"], 1300000, 100000, '(χ²/dof 1.3×10⁶ over 1237 points)'),
            ('cut_compare.json: points', T["points"], 1237, 1, '(χ²/dof 1.3×10⁶ over 1237 points)'),
            ('cut_compare.json: points above D 6', highT["n"], 1187, 1, 'the 1187 points above D 6 are within 1.33σ'),
            ('cut_compare.json: largest miss/sigma above D 6', highT["max_over_sigma"], 1.33, 0.01, 'the 1187 points above D 6 are within 1.33σ'),
            ('cut_compare.json: qd rows above 67.77 (18 Nov)', uO["qd"]["n"], 46, 1, 'the 46 quad-double values at D 67.8–73 within 1.1×10⁻¹⁵, the chain to D 245.64 within 2.4×10⁻¹¹ (0.6 of its err)'),
            ('cut_compare.json: qd largest miss (18 Nov)', uO["qd"]["max_miss"], 1.1e-15, 1e-16, 'the 46 quad-double values at D 67.8–73 within 1.1×10⁻¹⁵, the chain to D 245.64 within 2.4×10⁻¹¹ (0.6 of its err)'),
            ('cut_compare.json: chain largest miss (18 Nov)', uO["chain_fit"]["max_miss"], 2.4e-11, 1e-12, 'the 46 quad-double values at D 67.8–73 within 1.1×10⁻¹⁵, the chain to D 245.64 within 2.4×10⁻¹¹ (0.6 of its err)'),
            ('cut_compare.json: chain largest miss/err (18 Nov)', uO["chain_fit"]["worst_over_sigma"], 0.6, 0.1, 'the 46 quad-double values at D 67.8–73 within 1.1×10⁻¹⁵, the chain to D 245.64 within 2.4×10⁻¹¹ (0.6 of its err)'),
            ('cut_compare.json: qd rows above 67.77', uT["qd"]["n"], 55, 1, 'the 55 quad-double values within 1.8×10⁻¹⁵, the chain the same'),
            ('cut_compare.json: qd largest miss', uT["qd"]["max_miss"], 1.8e-15, 1e-16, 'the 55 quad-double values within 1.8×10⁻¹⁵, the chain the same'),
            ('cut_compare.json: points at D <= 6', lowT["n"], 50, 1, 'Of its 50 points at D 3.04 to 6.0, 48 are beyond 5σ.'),
            ('cut_compare.json: points beyond 5 sigma at D <= 6', lowT["over_5_sigma"], 48, 1, 'Of its 50 points at D 3.04 to 6.0, 48 are beyond 5σ.'),
            ('cut_compare.json: smallest miss/sigma beyond 5', lowT["over_5_sigma_range"][0], 11, 1, 'They are 11σ to 2.8×10⁴σ from the formula'),
            ('cut_compare.json: largest miss/sigma beyond 5', lowT["over_5_sigma_range"][1], 28000, 1000, 'They are 11σ to 2.8×10⁴σ from the formula'),
            ('cut_compare.json: smallest miss beyond 5 sigma', lowT["over_5_sigma_miss_range"][0], 1.1e-14, 1e-15, 'which misses them by 1.1×10⁻¹⁴ to 1.1×10⁻¹⁰'),
            ('cut_compare.json: largest miss beyond 5 sigma', lowT["over_5_sigma_miss_range"][1], 1.1e-10, 1e-11, 'which misses them by 1.1×10⁻¹⁴ to 1.1×10⁻¹⁰'),
            ('cut_compare.json: smallest err beyond 5 sigma', lowT["over_5_sigma_err_range"][0], 1e-15, 1e-16, 'against err of 1.0×10⁻¹⁵ to 9.1×10⁻¹³'),
            ('cut_compare.json: largest err beyond 5 sigma', lowT["over_5_sigma_err_range"][1], 9.1e-13, 1e-14, 'against err of 1.0×10⁻¹⁵ to 9.1×10⁻¹³'),
            ('cut_compare.json: largest miss at D <= 6', lowT["max_miss"], 1.1e-10, 1e-11, 'The largest miss over the 50 is 1.1×10⁻¹⁰ (at D 3.05625) and the largest in units of err is 2.8×10⁴σ (at D 3.06875).'),
            ('cut_compare.json: its D', lowT["max_miss_at"], 3.05625, 1e-05, 'The largest miss over the 50 is 1.1×10⁻¹⁰ (at D 3.05625) and the largest in units of err is 2.8×10⁴σ (at D 3.06875).'),
            ('cut_compare.json: largest miss/sigma at D <= 6', lowT["max_over_sigma"], 28000, 1000, 'The largest miss over the 50 is 1.1×10⁻¹⁰ (at D 3.05625) and the largest in units of err is 2.8×10⁴σ (at D 3.06875).'),
            ('cut_compare.json: its D', lowT["max_over_sigma_at"], 3.06875, 1e-05, 'The largest miss over the 50 is 1.1×10⁻¹⁰ (at D 3.05625) and the largest in units of err is 2.8×10⁴σ (at D 3.06875).'),
            ('cut_compare.json: points above D 6', highT["n"], 1187, 1, 'The 1187 points above D 6 are within 1.33σ.'),
            ('cut_compare.json: largest miss/sigma above D 6', highT["max_over_sigma"], 1.33, 0.01, 'The 1187 points above D 6 are within 1.33σ.'),
            ('cut_compare.json: sum of (miss/sigma)^2 at D <= 6', lowT["sum_over_sigma_sq"], 1500000000, 100000000, 'Σ(miss/σ)² is 1.5×10⁹ at D ≤ 6 and 115 above it'),
            ('cut_compare.json: sum of (miss/sigma)^2 above D 6', highT["sum_over_sigma_sq"], 115, 1, 'Σ(miss/σ)² is 1.5×10⁹ at D ≤ 6 and 115 above it'),
            ('cut_compare.json: quadratic chi2/dof', rowof(T, "quadratic")["chi2dof"], 1300000, 100000, 'so the χ²/dof of 1.3×10⁶ is the points at D ≤ 6'),
            ('cut_compare.json: points beyond 5 sigma at D <= 6 (18 Nov)', lowO["over_5_sigma"], 0, 1, 'The 18 November table had 0 points beyond 5σ at D ≤ 6 (the worst was 1.23σ)'),
            ('cut_compare.json: largest miss/sigma at D <= 6 (18 Nov)', lowO["max_over_sigma"], 1.23, 0.01, 'The 18 November table had 0 points beyond 5σ at D ≤ 6 (the worst was 1.23σ)'),
            ('cut_compare.json: largest miss at D <= 6 (18 Nov)', lowO["max_miss"], 6.9e-10, 1e-11, 'its largest miss at D ≤ 6 was 6.9×10⁻¹⁰ (at D 3.72) on the 18 November table'),
            ('cut_compare.json: its D (18 Nov)', lowO["max_miss_at"], 3.72, 0.01, 'its largest miss at D ≤ 6 was 6.9×10⁻¹⁰ (at D 3.72) on the 18 November table'),
            ('cut_compare.json: K = 28 chi2/dof', rowof(T, "cut series, refitted, K = 28")["chi2dof"], 73000, 1000, 'neither is the cut-plane series refitted with 29 constants (χ²/dof 7.3×10⁴, 3.0×10³σ, section 5)'),
            ('cut_compare.json: K = 28 largest miss/sigma', rowof(T, "cut series, refitted, K = 28")["max_over_sigma"], 3000, 100, 'neither is the cut-plane series refitted with 29 constants (χ²/dof 7.3×10⁴, 3.0×10³σ, section 5)'),
            ('cut_compare.json: pinned rows beyond 5 sigma (18 Nov)', uO["pinned"]["over_5_sigma"], 11, 1, '11 pinned rows at D 73.07 to 73.26 lay beyond 5 and up to 48 of their quoted err'),
            ('cut_compare.json: their largest miss/sigma (18 Nov)', uO["pinned"]["worst_over_sigma"], 48, 1, '11 pinned rows at D 73.07 to 73.26 lay beyond 5 and up to 48 of their quoted err'),
            ('cut_compare.json: first D beyond 5 sigma (18 Nov)', uO["pinned"]["over_5_sigma_D"][0], 73.07, 0.01, '11 pinned rows at D 73.07 to 73.26 lay beyond 5 and up to 48 of their quoted err'),
            ('cut_compare.json: last D beyond 5 sigma (18 Nov)', uO["pinned"]["over_5_sigma_D"][1], 73.26, 0.01, '11 pinned rows at D 73.07 to 73.26 lay beyond 5 and up to 48 of their quoted err'),
            ('cut_compare.json: their largest miss (18 Nov)', uO["pinned"]["max_miss"], 5.3e-13, 1e-14, 'from the 24-constant formula, up to 5.3×10⁻¹³'),
            ('cut_compare.json: qd largest miss (18 Nov)', uO["qd"]["max_miss"], 1.1e-15, 1e-16, 'agreed with it to 1.1×10⁻¹⁵'),
            ('cut_compare.json: pinned rows beyond 5 sigma', uT["pinned"]["over_5_sigma"], 9, 1, '9 pinned rows at D 73.07 to 73.26 lie beyond 5 and up to 44 of their err from it'),
            ('cut_compare.json: their largest miss/sigma', uT["pinned"]["worst_over_sigma"], 44, 1, '9 pinned rows at D 73.07 to 73.26 lie beyond 5 and up to 44 of their err from it'),
            ('cut_compare.json: first D beyond 5 sigma', uT["pinned"]["over_5_sigma_D"][0], 73.07, 0.01, '9 pinned rows at D 73.07 to 73.26 lie beyond 5 and up to 44 of their err from it'),
            ('cut_compare.json: last D beyond 5 sigma', uT["pinned"]["over_5_sigma_D"][1], 73.26, 0.01, '9 pinned rows at D 73.07 to 73.26 lie beyond 5 and up to 44 of their err from it'),
            ('cut_compare.json: their largest miss', uT["pinned"]["max_miss"], 5.3e-13, 1e-14, 'of their err from it, up to 5.3×10⁻¹³'),
            ('cut_compare.json: qd rows above 67.77', uT["qd"]["n"], 55, 1, 'and its 55 quad-double rows up to D 73.0 agree with it to 1.8×10⁻¹⁵'),
            ('cut_compare.json: qd largest miss', uT["qd"]["max_miss"], 1.8e-15, 1e-16, 'and its 55 quad-double rows up to D 73.0 agree with it to 1.8×10⁻¹⁵'),
            ('cut_compare.json: chain rows', uT["chain_fit"]["n"], 190, 1, 'Its 190 chain rows at D 75 to 245.64 are within their err on both tables (largest 0.6 of it)'),
            ('cut_compare.json: chain largest miss/err', uT["chain_fit"]["worst_over_sigma"], 0.6, 0.1, 'Its 190 chain rows at D 75 to 245.64 are within their err on both tables (largest 0.6 of it)'),
            ('cut_compare.json: chain largest miss/err (18 Nov)', uO["chain_fit"]["worst_over_sigma"], 0.6, 0.1, 'Its 190 chain rows at D 75 to 245.64 are within their err on both tables (largest 0.6 of it)'),
            ('cut_compare.json: stored cut series chi2/dof (18 Nov)', rowof(O, "cut series, stored")["chi2dof"], 543, 1, 'had χ²/dof 543 on the 18 November table and has 4.9×10⁷ on the 11 December one'),
            ('cut_compare.json: stored cut series chi2/dof', rowof(T, "cut series, stored")["chi2dof"], 49000000, 1000000, 'had χ²/dof 543 on the 18 November table and has 4.9×10⁷ on the 11 December one'),
            ('cut_compare.json: K = 28 chi2/dof (18 Nov)', rowof(O, "cut series, refitted, K = 28")["chi2dof"], 0.18, 0.01, 'it had χ²/dof 0.18 on the 18 November table and has 7.3×10⁴ on the 11 December one'),
            ('cut_compare.json: K = 28 chi2/dof', rowof(T, "cut series, refitted, K = 28")["chi2dof"], 73000, 1000, 'it had χ²/dof 0.18 on the 18 November table and has 7.3×10⁴ on the 11 December one'),
            ('cut_compare.json: K = 23: chi2/dof (18 Nov)', rowof(O, "cut series, refitted, K = 23")["chi2dof"], 101, 1, '| cut-plane series, K = 23 | 24 | 101 | 117 | 4.8×10⁻¹² | 6.4×10⁻¹¹ |'),
            ('cut_compare.json: K = 23: largest miss/sigma (18 Nov)', rowof(O, "cut series, refitted, K = 23")["max_over_sigma"], 117, 1, '| cut-plane series, K = 23 | 24 | 101 | 117 | 4.8×10⁻¹² | 6.4×10⁻¹¹ |'),
            ('cut_compare.json: K = 23: unseen D 67.77-130 (18 Nov)', list(rowof(O, "cut series, refitted, K = 23")["held"].values())[0]["max_miss"], 4.8e-12, 1e-13, '| cut-plane series, K = 23 | 24 | 101 | 117 | 4.8×10⁻¹² | 6.4×10⁻¹¹ |'),
            ('cut_compare.json: K = 23: unseen D 130-245.64 (18 Nov)', list(rowof(O, "cut series, refitted, K = 23")["held"].values())[1]["max_miss"], 6.4e-11, 1e-12, '| cut-plane series, K = 23 | 24 | 101 | 117 | 4.8×10⁻¹² | 6.4×10⁻¹¹ |'),
            ('cut_compare.json: K = 25: chi2/dof (18 Nov)', rowof(O, "cut series, refitted, K = 25")["chi2dof"], 7.35, 0.01, '| cut-plane series, K = 25 | 26 | 7.35 | 40.3 | 5.8×10⁻¹³ | 1.8×10⁻¹¹ |'),
            ('cut_compare.json: K = 25: largest miss/sigma (18 Nov)', rowof(O, "cut series, refitted, K = 25")["max_over_sigma"], 40.3, 0.1, '| cut-plane series, K = 25 | 26 | 7.35 | 40.3 | 5.8×10⁻¹³ | 1.8×10⁻¹¹ |'),
            ('cut_compare.json: K = 25: unseen D 67.77-130 (18 Nov)', list(rowof(O, "cut series, refitted, K = 25")["held"].values())[0]["max_miss"], 5.8e-13, 1e-14, '| cut-plane series, K = 25 | 26 | 7.35 | 40.3 | 5.8×10⁻¹³ | 1.8×10⁻¹¹ |'),
            ('cut_compare.json: K = 25: unseen D 130-245.64 (18 Nov)', list(rowof(O, "cut series, refitted, K = 25")["held"].values())[1]["max_miss"], 1.8e-11, 1e-12, '| cut-plane series, K = 25 | 26 | 7.35 | 40.3 | 5.8×10⁻¹³ | 1.8×10⁻¹¹ |'),
            ('cut_compare.json: K = 28: chi2/dof (18 Nov)', rowof(O, "cut series, refitted, K = 28")["chi2dof"], 0.18, 0.01, '| cut-plane series, K = 28 | 29 | 0.18 | 3.78 | 2.6×10⁻¹² | 4.0×10⁻¹¹ |'),
            ('cut_compare.json: K = 28: largest miss/sigma (18 Nov)', rowof(O, "cut series, refitted, K = 28")["max_over_sigma"], 3.78, 0.01, '| cut-plane series, K = 28 | 29 | 0.18 | 3.78 | 2.6×10⁻¹² | 4.0×10⁻¹¹ |'),
            ('cut_compare.json: K = 28: unseen D 67.77-130 (18 Nov)', list(rowof(O, "cut series, refitted, K = 28")["held"].values())[0]["max_miss"], 2.6e-12, 1e-13, '| cut-plane series, K = 28 | 29 | 0.18 | 3.78 | 2.6×10⁻¹² | 4.0×10⁻¹¹ |'),
            ('cut_compare.json: K = 28: unseen D 130-245.64 (18 Nov)', list(rowof(O, "cut series, refitted, K = 28")["held"].values())[1]["max_miss"], 4e-11, 1e-12, '| cut-plane series, K = 28 | 29 | 0.18 | 3.78 | 2.6×10⁻¹² | 4.0×10⁻¹¹ |'),
            ('cut_compare.json: quadratic: chi2/dof (18 Nov)', rowof(O, "quadratic")["chi2dof"], 0.181, 0.001, '| quadratic (7, 7, 8), in float64 | 24 | 0.181 | 3.04 | 6.8×10⁻¹³ | 2.4×10⁻¹¹ |'),
            ('cut_compare.json: quadratic: largest miss/sigma (18 Nov)', rowof(O, "quadratic")["max_over_sigma"], 3.04, 0.01, '| quadratic (7, 7, 8), in float64 | 24 | 0.181 | 3.04 | 6.8×10⁻¹³ | 2.4×10⁻¹¹ |'),
            ('cut_compare.json: quadratic: unseen D 67.77-130 (18 Nov)', list(rowof(O, "quadratic")["held"].values())[0]["max_miss"], 6.8e-13, 1e-14, '| quadratic (7, 7, 8), in float64 | 24 | 0.181 | 3.04 | 6.8×10⁻¹³ | 2.4×10⁻¹¹ |'),
            ('cut_compare.json: quadratic: unseen D 130-245.64 (18 Nov)', list(rowof(O, "quadratic")["held"].values())[1]["max_miss"], 2.4e-11, 1e-12, '| quadratic (7, 7, 8), in float64 | 24 | 0.181 | 3.04 | 6.8×10⁻¹³ | 2.4×10⁻¹¹ |'),
            ('cut_compare.json: K = 23: chi2/dof', rowof(T, "cut series, refitted, K = 23")["chi2dof"], 200000000, 10000000, '| cut-plane series, K = 23 | 24 | 2.0×10⁸ | 1.2×10⁵ | 5.8×10⁻⁹ | 2.9×10⁻⁸ |'),
            ('cut_compare.json: K = 23: largest miss/sigma', rowof(T, "cut series, refitted, K = 23")["max_over_sigma"], 120000, 10000, '| cut-plane series, K = 23 | 24 | 2.0×10⁸ | 1.2×10⁵ | 5.8×10⁻⁹ | 2.9×10⁻⁸ |'),
            ('cut_compare.json: K = 23: unseen D 67.77-130', list(rowof(T, "cut series, refitted, K = 23")["held"].values())[0]["max_miss"], 5.8e-09, 1e-10, '| cut-plane series, K = 23 | 24 | 2.0×10⁸ | 1.2×10⁵ | 5.8×10⁻⁹ | 2.9×10⁻⁸ |'),
            ('cut_compare.json: K = 23: unseen D 130-245.64', list(rowof(T, "cut series, refitted, K = 23")["held"].values())[1]["max_miss"], 2.9e-08, 1e-09, '| cut-plane series, K = 23 | 24 | 2.0×10⁸ | 1.2×10⁵ | 5.8×10⁻⁹ | 2.9×10⁻⁸ |'),
            ('cut_compare.json: K = 25: chi2/dof', rowof(T, "cut series, refitted, K = 25")["chi2dof"], 7800000, 100000, '| cut-plane series, K = 25 | 26 | 7.8×10⁶ | 2.7×10⁴ | 2.1×10⁻⁹ | 1.2×10⁻⁸ |'),
            ('cut_compare.json: K = 25: largest miss/sigma', rowof(T, "cut series, refitted, K = 25")["max_over_sigma"], 27000, 1000, '| cut-plane series, K = 25 | 26 | 7.8×10⁶ | 2.7×10⁴ | 2.1×10⁻⁹ | 1.2×10⁻⁸ |'),
            ('cut_compare.json: K = 25: unseen D 67.77-130', list(rowof(T, "cut series, refitted, K = 25")["held"].values())[0]["max_miss"], 2.1e-09, 1e-10, '| cut-plane series, K = 25 | 26 | 7.8×10⁶ | 2.7×10⁴ | 2.1×10⁻⁹ | 1.2×10⁻⁸ |'),
            ('cut_compare.json: K = 25: unseen D 130-245.64', list(rowof(T, "cut series, refitted, K = 25")["held"].values())[1]["max_miss"], 1.2e-08, 1e-09, '| cut-plane series, K = 25 | 26 | 7.8×10⁶ | 2.7×10⁴ | 2.1×10⁻⁹ | 1.2×10⁻⁸ |'),
            ('cut_compare.json: K = 28: chi2/dof', rowof(T, "cut series, refitted, K = 28")["chi2dof"], 73000, 1000, '| cut-plane series, K = 28 | 29 | 7.3×10⁴ | 3.0×10³ | 5.0×10⁻¹⁰ | 3.5×10⁻⁹ |'),
            ('cut_compare.json: K = 28: largest miss/sigma', rowof(T, "cut series, refitted, K = 28")["max_over_sigma"], 3000, 100, '| cut-plane series, K = 28 | 29 | 7.3×10⁴ | 3.0×10³ | 5.0×10⁻¹⁰ | 3.5×10⁻⁹ |'),
            ('cut_compare.json: K = 28: unseen D 67.77-130', list(rowof(T, "cut series, refitted, K = 28")["held"].values())[0]["max_miss"], 5e-10, 1e-11, '| cut-plane series, K = 28 | 29 | 7.3×10⁴ | 3.0×10³ | 5.0×10⁻¹⁰ | 3.5×10⁻⁹ |'),
            ('cut_compare.json: K = 28: unseen D 130-245.64', list(rowof(T, "cut series, refitted, K = 28")["held"].values())[1]["max_miss"], 3.5e-09, 1e-10, '| cut-plane series, K = 28 | 29 | 7.3×10⁴ | 3.0×10³ | 5.0×10⁻¹⁰ | 3.5×10⁻⁹ |'),
            ('cut_compare.json: quadratic: chi2/dof', rowof(T, "quadratic")["chi2dof"], 1300000, 100000, '| quadratic (7, 7, 8), in float64 | 24 | 1.3×10⁶ | 2.8×10⁴ | 6.8×10⁻¹³ | 2.4×10⁻¹¹ |'),
            ('cut_compare.json: quadratic: largest miss/sigma', rowof(T, "quadratic")["max_over_sigma"], 28000, 1000, '| quadratic (7, 7, 8), in float64 | 24 | 1.3×10⁶ | 2.8×10⁴ | 6.8×10⁻¹³ | 2.4×10⁻¹¹ |'),
            ('cut_compare.json: quadratic: unseen D 67.77-130', list(rowof(T, "quadratic")["held"].values())[0]["max_miss"], 6.8e-13, 1e-14, '| quadratic (7, 7, 8), in float64 | 24 | 1.3×10⁶ | 2.8×10⁴ | 6.8×10⁻¹³ | 2.4×10⁻¹¹ |'),
            ('cut_compare.json: quadratic: unseen D 130-245.64', list(rowof(T, "quadratic")["held"].values())[1]["max_miss"], 2.4e-11, 1e-12, '| quadratic (7, 7, 8), in float64 | 24 | 1.3×10⁶ | 2.8×10⁴ | 6.8×10⁻¹³ | 2.4×10⁻¹¹ |'),
            ('cut_compare.json: qd rows above 67.77 (18 Nov)', uO["qd"]["n"], 46, 1, 'it is within 1.1×10⁻¹⁵ of all 46 quad-double rows (D 67.8 to 73)'),
            ('cut_compare.json: qd largest miss (18 Nov)', uO["qd"]["max_miss"], 1.1e-15, 1e-16, 'it is within 1.1×10⁻¹⁵ of all 46 quad-double rows (D 67.8 to 73)'),
            ('cut_compare.json: chain rows (18 Nov)', uO["chain_fit"]["n"], 190, 1, 'and within 0.6 of the err of all 190 chain rows up to D 245.64'),
            ('cut_compare.json: chain largest miss/err (18 Nov)', uO["chain_fit"]["worst_over_sigma"], 0.6, 0.1, 'and within 0.6 of the err of all 190 chain rows up to D 245.64'),
            ('cut_compare.json: chain largest miss (18 Nov)', uO["chain_fit"]["max_miss"], 2.4e-11, 1e-12, 'up to D 245.64 (largest miss 2.4×10⁻¹¹, at D 245.64)'),
            ('cut_compare.json: float64 miss in D 3.04-4 (18 Nov)', O["quadratic_max_miss_f64_by_range"]["3.04-4"], 6.9e-10, 1e-11, "float64's are 6.9×10⁻¹⁰, 7.8×10⁻¹¹, 1.3×10⁻¹⁵ and 6.0×10⁻¹⁵"),
            ('cut_compare.json: float64 miss in D 4-8.25 (18 Nov)', O["quadratic_max_miss_f64_by_range"]["4-8.25"], 7.8e-11, 1e-12, "float64's are 6.9×10⁻¹⁰, 7.8×10⁻¹¹, 1.3×10⁻¹⁵ and 6.0×10⁻¹⁵"),
            ('cut_compare.json: float64 miss in D 8.25-30.2 (18 Nov)', O["quadratic_max_miss_f64_by_range"]["8.25-30.2"], 1.3e-15, 1e-16, "float64's are 6.9×10⁻¹⁰, 7.8×10⁻¹¹, 1.3×10⁻¹⁵ and 6.0×10⁻¹⁵"),
            ('cut_compare.json: float64 miss in D 30.2-67.77 (18 Nov)', O["quadratic_max_miss_f64_by_range"]["30.2-67.77"], 6e-15, 1e-16, "float64's are 6.9×10⁻¹⁰, 7.8×10⁻¹¹, 1.3×10⁻¹⁵ and 6.0×10⁻¹⁵"),
            ('cut_compare.json: qd largest miss', uT["qd"]["max_miss"], 1.8e-15, 1e-16, 'it is within 1.8×10⁻¹⁵ of all 55 quad-double rows (D 67.8 to 73)'),
            ('cut_compare.json: qd rows above 67.77', uT["qd"]["n"], 55, 1, 'it is within 1.8×10⁻¹⁵ of all 55 quad-double rows (D 67.8 to 73)'),
            ('cut_compare.json: chain rows', uT["chain_fit"]["n"], 190, 1, 'within 0.6 of the err of all 190 chain rows (largest miss 2.4×10⁻¹¹, at D 245.64)'),
            ('cut_compare.json: chain largest miss/err', uT["chain_fit"]["worst_over_sigma"], 0.6, 0.1, 'within 0.6 of the err of all 190 chain rows (largest miss 2.4×10⁻¹¹, at D 245.64)'),
            ('cut_compare.json: chain largest miss', uT["chain_fit"]["max_miss"], 2.4e-11, 1e-12, 'within 0.6 of the err of all 190 chain rows (largest miss 2.4×10⁻¹¹, at D 245.64)'),
            ('cut_compare.json: float64 miss in D 3.04-4', T["quadratic_max_miss_f64_by_range"]["3.04-4"], 1.1e-10, 1e-11, '1.1×10⁻¹⁰ below D 4, 5.7×10⁻¹² on 4–8.25, 1.3×10⁻¹⁵ on 8.25–30.2 and 6.0×10⁻¹⁵ on 30.2–67.77'),
            ('cut_compare.json: float64 miss in D 4-8.25', T["quadratic_max_miss_f64_by_range"]["4-8.25"], 5.7e-12, 1e-13, '1.1×10⁻¹⁰ below D 4, 5.7×10⁻¹² on 4–8.25, 1.3×10⁻¹⁵ on 8.25–30.2 and 6.0×10⁻¹⁵ on 30.2–67.77'),
            ('cut_compare.json: float64 miss in D 8.25-30.2', T["quadratic_max_miss_f64_by_range"]["8.25-30.2"], 1.3e-15, 1e-16, '1.1×10⁻¹⁰ below D 4, 5.7×10⁻¹² on 4–8.25, 1.3×10⁻¹⁵ on 8.25–30.2 and 6.0×10⁻¹⁵ on 30.2–67.77'),
            ('cut_compare.json: float64 miss in D 30.2-67.77', T["quadratic_max_miss_f64_by_range"]["30.2-67.77"], 6e-15, 1e-16, '1.1×10⁻¹⁰ below D 4, 5.7×10⁻¹² on 4–8.25, 1.3×10⁻¹⁵ on 8.25–30.2 and 6.0×10⁻¹⁵ on 30.2–67.77'),
            ('cut_compare.json: K = 28 chi2/dof', rowof(T, "cut series, refitted, K = 28")["chi2dof"], 73000, 1000, '(K = 28: χ²/dof 7.3×10⁴ against 1.3×10⁶)'),
            ('cut_compare.json: quadratic chi2/dof', rowof(T, "quadratic")["chi2dof"], 1300000, 100000, '(K = 28: χ²/dof 7.3×10⁴ against 1.3×10⁶)'),
            ('cut_compare.json: largest miss/sigma above D 6', highT["max_over_sigma"], 1.33, 0.01, 'it is within 1.33σ of the 1187 above D 6'),
            ('cut_compare.json: points above D 6', highT["n"], 1187, 1, 'it is within 1.33σ of the 1187 above D 6'),
    ]
    items = [(label, val, q, unit, [(QFN, text)]) for label, val, q, unit, text in quoted]
    # the file against the table of today
    rec = quadform_recompute(mutate)
    same = lambda J, *names: {k: J[k] for k in names}  # noqa: E731
    keys = ("points", "quadratic_unseen_by_kind", "quadratic_fit_by_range", "quadratic_max_miss_f64_by_range")
    mine = {**same(rec, *keys), "rows": [r for r in rec["rows"]]}
    theirs = {**same(T, *keys), "rows": [rowof(T, r["name"]) for r in rec["rows"]]}
    items += [("cut_compare.json: leaves of data/cut_compare.json (the cut series' refits left out) that differ from the numbers made again from the table",
               len(quadform_leaves(theirs, mine)), 0, 1, []),
              ("cut_compare.json: points to D 67.77 made again from the table", rec["points"], T["points"], 1, []),
              ("cut_compare.json: points of the table in all", rec["points_all"], 2316, 1, [(QFN, "2316 points are left")]),
              ("cut_compare.json: points the loader's amendment drops", len(rec["amend_drops"]), 1, 1, [(QFN, "the loader's rule still drops one row")]),
              ("cut_compare.json: the D of the row it drops", rec["amend_drops"][0] if rec["amend_drops"] else float("nan"), 67.742203, 1e-6,
               [(QFN, "the quad-double row at D 67.742203")]),
              ("cut_compare.json: points to D 67.77 without the amendment", rec["points"] + len([d for d in rec["amend_drops"] if d <= 67.77 + 1e-9]), 1238,
               1, [(QFN, "would have 1238 without the rule")])]
    # the continuation rows of D 26.9 to 39.9 that carry their new err_kinds (a copy of the table when mutated is not read here)
    drop = set(json.load(open(os.path.join(qf, "cleaned_drop.json")))["dropped"])
    cont = [r for r in delta_all_rows() if r["kind"] == "dd" and round(float(r["D"]), 6) not in drop and float(r["D"]) <= 245.64 + 1e-9
            and (r["err_kind"] == "unconverged" or r["err_kind"].startswith("check "))]
    ds = [float(r["D"]) for r in cont]
    ph = "62 continuation rows at D 26.9 to 39.9 (15 `unconverged`, 42 `check envelope` and 5 `check envelope extrapolated`)"
    items += [(label, val, q, unit, [(QFN, ph)]) for label, val, q, unit in
              [("delta_all.csv: continuation rows under the renamed err_kinds", len(cont), 62, 1),
               ("delta_all.csv: of them unconverged", sum(r["err_kind"] == "unconverged" for r in cont), 15, 1),
               ("delta_all.csv: of them check envelope", sum(r["err_kind"].startswith("check ") and not r["err_kind"].endswith("extrapolated") for r in cont), 42, 1),
               ("delta_all.csv: of them check envelope extrapolated", sum(r["err_kind"].endswith("extrapolated") for r in cont), 5, 1),
               ("delta_all.csv: their lowest D", min(ds), 26.9, 0.1), ("delta_all.csv: their highest D", max(ds), 39.9, 0.1)]]
    return items


@check
def quadform_tables(shift=None, folder=None):
    """notes/QUADRATIC_FORMULA.md (#1271), sections 3 to 5: the tables of A, B and C and the 11-constant tables that
    solver/quadform/summarize.py --note prints for data/table_459180e6/ (the table of 18 November, commit 459180e6) and for data/ (the
    table of 11 December), each printed line in the note, and the numbers the note quotes from the formula files, the three experiments'
    files and their controls (solver/quadform/algfit.py, formula.py). The quoted cells of the tables are compared as lines, so a moved
    number is a missing line. shift multiplies the 24-constant refit's chi2/dof by 1 + shift, and folder names the folder the 11
    December tables are printed from: --selftest reruns this check with each (MUTATIONS) and demands that it fail"""
    qf = os.path.join(ROOT, "solver", "quadform")
    D = lambda *p: json.load(open(os.path.join(qf, *p)))  # noqa: E731
    dold = os.path.join("data", "table_459180e6")
    fO, fT, sT = D("data", "formula_q11_uniform.json"), D("data", "formula_q11_uniform_refit_1211.json"), D("data", "formula_q11_refit_1211.json")
    qO, qT = D("data", "formula_q24.json"), D("data", "formula_q24_refit_1211.json")
    if shift:
        qT["chi2dof"] *= 1 + shift
    BO, BT, BP, BP7 = D(dold, "B_real.json"), D("data", "B_real.json"), D("data", "B_T_pole.json"), D("data", "B_T_pole7.json")
    CO, CT, CP = D(dold, "C_real.json"), D("data", "C_real.json"), D("data", "C_T_pole7.json")
    AO, AT, AC = D(dold, "A_real.json"), D("data", "A_real.json"), D("data", "A_T_cut.json")
    AR, AS = D("data", "A_real_mutate_root.json"), D("data", "A_real_mutate_shift.json")
    ranges = lambda F, k: [v for r, v in F["max_miss_by_range"][k].items() if r != "3.04-4"]  # noqa: E731
    mx, mn = (lambda F, k: max(ranges(F, k))), (lambda F, k: min(ranges(F, k)))  # noqa: E731
    near3 = lambda B: [r for r in B["rows"] if r["bp_upper"] is not None and 2.9 < r["bp_upper"] < 3.04]  # noqa: E731
    bp = lambda B: [r["bp_upper"] for r in near3(B)]  # noqa: E731
    dl = lambda B: [r["delta_at_upper"] for r in near3(B) if r.get("delta_at_upper") is not None]  # noqa: E731
    qs = lambda A: [v["quadratic_score"] for v in A["verdicts"].values() if isinstance(v, dict)]  # noqa: E731
    truth = {"T_cut": float(D("..", "..", "hp", "data", "formula_cut.json")["Delta_inf"]), "T_pow": 1.6438937, "T_pole7": 1.6438937,
             "T_pole": float(D("..", "data", "formula_coefficients.json")["a"][0])}

    def plants(where):                          # the forms with chi2/dof <= 4: their number and their largest miss of the planted limit
        out = {}
        for n, t in truth.items():
            v = [float(r["dinf"]) for r in D(where, f"B_{n}.json")["rows"] if r["chi2dof"] <= 4]
            out[n] = (len(v), max((abs(x - t) for x in v), default=0.0))
        return out
    PO, PT = plants(dold), plants(folder or "data")
    uT = D("data", "cut_compare.json")["quadratic_unseen_by_kind"]
    quoted = [
            ("quadform data: 11 constants: the quadratic's largest miss from D 4 (18 Nov)", mx(fO, "quadratic (2,2,5)"), 1.8e-09, 1e-10, '18 November table: every point within 1.8×10⁻⁹, against 5.1×10⁻⁸ for the best rational function'),
            ("quadform data: 11 constants: the rational's (18 Nov)", mx(fO, "rational [6/4]"), 5.1e-08, 1e-09, '18 November table: every point within 1.8×10⁻⁹, against 5.1×10⁻⁸ for the best rational function'),
            ('quadform data: 11 constants refit: points', fT["points"], 2275, 1, '11 December table, refitted (2275 points): within 1.9×10⁻⁹, against 5.1×10⁻⁸'),
            ("quadform data: 11 constants refit: the quadratic's largest miss from D 4", mx(fT, "quadratic (2,2,5)"), 1.9e-09, 1e-10, '11 December table, refitted (2275 points): within 1.9×10⁻⁹, against 5.1×10⁻⁸'),
            ("quadform data: 11 constants refit: the rational's", mx(fT, "rational [6/4]"), 5.1e-08, 1e-09, '11 December table, refitted (2275 points): within 1.9×10⁻⁹, against 5.1×10⁻⁸'),
            ('quadform data: branch point range, smallest (18 Nov)', min(bp(BO)), 2.99, 0.001, 'found from the points alone at D = 2.990 to 3.003 by all 18 forms (18 November table)'),
            ('quadform data: branch point range, largest (18 Nov)', max(bp(BO)), 3.003, 0.001, 'found from the points alone at D = 2.990 to 3.003 by all 18 forms (18 November table)'),
            ('quadform data: branch point forms (18 Nov)', len(bp(BO)), 18, 1, 'found from the points alone at D = 2.990 to 3.003 by all 18 forms (18 November table)'),
            ('quadform data: branch point range, smallest', min(bp(BT)), 2.993, 0.001, 'and at D = 2.993 to 3.010 by all 18 forms (11 December table)'),
            ('quadform data: branch point range, largest', max(bp(BT)), 3.01, 0.001, 'and at D = 2.993 to 3.010 by all 18 forms (11 December table)'),
            ('quadform data: branch point forms', len(bp(BT)), 18, 1, 'and at D = 2.993 to 3.010 by all 18 forms (11 December table)'),
            ('quadform data: Delta at the branch point, smallest (18 Nov)', min(dl(BO)), 1.4, 0.01, '1.40 to 2.03 (18 November table), 1.50 to 2.12 (11 December table)'),
            ('quadform data: Delta at the branch point, largest (18 Nov)', max(dl(BO)), 2.03, 0.01, '1.40 to 2.03 (18 November table), 1.50 to 2.12 (11 December table)'),
            ('quadform data: Delta at the branch point, smallest', min(dl(BT)), 1.5, 0.01, '1.40 to 2.03 (18 November table), 1.50 to 2.12 (11 December table)'),
            ('quadform data: Delta at the branch point, largest', max(dl(BT)), 2.12, 0.01, '1.40 to 2.03 (18 November table), 1.50 to 2.12 (11 December table)'),
            ("quadform data: A's window (18 Nov)", AO["n_window"], 210, 1, '(210 points on the 18 November table, 211 on the 11 December one)'),
            ("quadform data: A's window", AT["n_window"], 211, 1, '(210 points on the 18 November table, 211 on the 11 December one)'),
            ("quadform data: A's held-out points", AT["n_held"], 2064, 1, '(2064 points on both)'),
            ("quadform data: A's held-out points (18 Nov)", AO["n_held"], 2064, 1, '(2064 points on both)'),
            ("quadform data: A's window", AT["n_window"], 211, 1, "All 211 points of A's window have σ at the floor of 10⁻¹⁵"),
            ('quadform data: A on T_cut: ratio at N = 9', AC["verdicts"]["uniform:N9"]["ratio"], 1.2, 0.1, '(ratios 1.2, 11 and 20 at N = 9, 11 and 13'),
            ('quadform data: A on T_cut: ratio at N = 11', AC["verdicts"]["uniform:N11"]["ratio"], 11, 1, '(ratios 1.2, 11 and 20 at N = 9, 11 and 13'),
            ('quadform data: A on T_cut: ratio at N = 13', AC["verdicts"]["uniform:N13"]["ratio"], 20, 1, '(ratios 1.2, 11 and 20 at N = 9, 11 and 13'),
            ("quadform data: A's control, other root: smallest quadratic score", min(qs(AR)), 2.3, 0.1, 'with the other root the quadratic scores are 2.3 to 2.8'),
            ("quadform data: A's control, other root: largest quadratic score", max(qs(AR)), 2.8, 0.1, 'with the other root the quadratic scores are 2.3 to 2.8'),
            ("quadform data: A's control, shifted D: largest quadratic score", max(qs(AS)), 9.9e-05, 1e-06, 'every score is 9.9×10⁻⁵'),
            ('quadform data: B accepts on T_pole', BP["accepted"], 1, 1, '1 on T_pole, 4 on T_pole7'),
            ('quadform data: B accepts on T_pole7', BP7["accepted"], 4, 1, '1 on T_pole, 4 on T_pole7'),
            ('quadform data: B: points (18 Nov)', BO["n"], 2314, 1, 'all 2314 points 3.04 ≤ D ≤ 245.64 (2316 on the 11 December table)'),
            ('quadform data: B: points', BT["n"], 2316, 1, 'all 2314 points 3.04 ≤ D ≤ 245.64 (2316 on the 11 December table)'),
            ('quadform data: C: points (18 Nov)', CO["n"], 1235, 1, '(1235 points on the 18 November table, 1237 on the 11 December one)'),
            ('quadform data: C: points', CT["n"], 1237, 1, '(1235 points on the 18 November table, 1237 on the 11 December one)'),
            ('quadform data: C on T_pole7: N of the rational form within 3.47 sigma', CP["first"]["rational"]["N"], 14, 1, "T_pole7's rational form passes (N = 14, [7/6], 3.38σ)"),
            ('quadform data: C on T_pole7: its largest miss/sigma', CP["first"]["rational"]["max_over_sigma"], 3.38, 0.01, "T_pole7's rational form passes (N = 14, [7/6], 3.38σ)"),
            ('quadform data: B real: best chi2/dof', min(r["chi2dof"] for r in BT["rows"]), 10.5, 0.1, '(8,8,7) at N = 25, has χ²/dof 10.5'),
            ('quadform data: B real: smallest branch point', min(bp(BT)), 2.993, 0.001, 'the real points have one at 2.993 to 3.010, with Δ there at 1.50 to 2.12, over all 18 forms'),
            ('quadform data: B real: largest branch point', max(bp(BT)), 3.01, 0.001, 'the real points have one at 2.993 to 3.010, with Δ there at 1.50 to 2.12, over all 18 forms'),
            ('quadform data: B real: smallest Delta there', min(dl(BT)), 1.5, 0.01, 'the real points have one at 2.993 to 3.010, with Δ there at 1.50 to 2.12, over all 18 forms'),
            ('quadform data: B real: largest Delta there', max(dl(BT)), 2.12, 0.01, 'the real points have one at 2.993 to 3.010, with Δ there at 1.50 to 2.12, over all 18 forms'),
            ('quadform data: B on T_pole: its branch point', bp(BP)[0], 2.9086, 0.0001, 'reports a branch point at 2.9086 too'),
            ('quadform data: B real: smallest chi2/dof', min(r["chi2dof"] for r in BT["rows"]), 10.5, 0.1, "The real forms' χ²/dof is 10.5 to 8.1×10¹⁴"),
            ('quadform data: B real: largest chi2/dof', max(r["chi2dof"] for r in BT["rows"]), 810000000000000, 10000000000000, "The real forms' χ²/dof is 10.5 to 8.1×10¹⁴"),
            ('quadform data: C real (18 Nov): smallest N = 24 quadratic max miss/sigma', min(r["max_over_sigma"] for r in CO["rows"] if r["N"] == 24 and r["cls"] == "quadratic"), 2.76, 0.01, 'All three forms at N = 24 do it (2.76σ to 2.80σ)'),
            ('quadform data: C real (18 Nov): largest', max(r["max_over_sigma"] for r in CO["rows"] if r["N"] == 24 and r["cls"] == "quadratic"), 2.8, 0.01, 'All three forms at N = 24 do it (2.76σ to 2.80σ)'),
            ('quadform data: C real: the (7,7,8) form at N = 24, max miss/sigma', next(r for r in CT["rows"] if r["N"] == 24 and r["form"] == "(7,7,8)")["max_over_sigma"], 428, 1, 'The (7,7,8) form at N = 24 is 428σ off (χ²/dof 2.4×10³)'),
            ('quadform data: C real: its chi2/dof', next(r for r in CT["rows"] if r["N"] == 24 and r["form"] == "(7,7,8)")["chi2dof"], 2400, 100, 'The (7,7,8) form at N = 24 is 428σ off (χ²/dof 2.4×10³)'),
            ('quadform data: C real: N = 28 quadratic forms, smallest chi2/dof', min(r["chi2dof"] for r in [r for r in CT["rows"] if r["N"] == 28 and r["cls"] == "quadratic"]), 0.1, 0.1, 'have χ²/dof 0.1 to 0.4 and are 4.6σ to 6.1σ off'),
            ('quadform data: C real: N = 28 quadratic forms, largest chi2/dof', max(r["chi2dof"] for r in [r for r in CT["rows"] if r["N"] == 28 and r["cls"] == "quadratic"]), 0.4, 0.1, 'have χ²/dof 0.1 to 0.4 and are 4.6σ to 6.1σ off'),
            ('quadform data: C real: N = 28 quadratic forms, smallest max miss/sigma', min(r["max_over_sigma"] for r in [r for r in CT["rows"] if r["N"] == 28 and r["cls"] == "quadratic"]), 4.6, 0.1, 'have χ²/dof 0.1 to 0.4 and are 4.6σ to 6.1σ off'),
            ('quadform data: C real: N = 28 quadratic forms, largest max miss/sigma', max(r["max_over_sigma"] for r in [r for r in CT["rows"] if r["N"] == 28 and r["cls"] == "quadratic"]), 6.1, 0.1, 'have χ²/dof 0.1 to 0.4 and are 4.6σ to 6.1σ off'),
            ('quadform data: 11 constants refit: rational / quadratic at 4-8.25', mx(fT, "rational [6/4]") / mx(fT, "quadratic (2,2,5)"), 27, 1, 'the quadratic is 27 times tighter than the rational'),
            ('quadform data: 11 constants: rational / quadratic at 4-8.25 (18 Nov)', mx(fO, "rational [6/4]") / mx(fO, "quadratic (2,2,5)"), 28, 1, '(the 18 November refit: 28 times)'),
            ('quadform data: 11 constants: rational / quadratic at 4-8.25 (18 Nov)', mx(fO, "rational [6/4]") / mx(fO, "quadratic (2,2,5)"), 28, 1, '28 times tighter at the worst range'),
            ('quadform data: 11 constants: rational / quadratic at 4-8.25 (18 Nov)', mx(fO, "rational [6/4]") / mx(fO, "quadratic (2,2,5)"), 28, 1, 'At 11 constants it is 28 times tighter than a rational'),
            ('quadform data: 11 constants refit: rational / quadratic at 4-8.25', mx(fT, "rational [6/4]") / mx(fT, "quadratic (2,2,5)"), 27, 1, '(27 times on the 11 December table)'),
            ("quadform data: 11 constants, 1/sigma refit: quadratic's smallest miss from D 4", mn(sT, "quadratic (3,2,4)"), 2.5e-10, 1e-11, 'the quadratic misses by 2.5×10⁻¹⁰ to 2.0×10⁻⁸ from D 4 up and 1.2×10⁻² below it'),
            ("quadform data: 11 constants, 1/sigma refit: quadratic's largest miss from D 4", mx(sT, "quadratic (3,2,4)"), 2e-08, 1e-09, 'the quadratic misses by 2.5×10⁻¹⁰ to 2.0×10⁻⁸ from D 4 up and 1.2×10⁻² below it'),
            ("quadform data: 11 constants, 1/sigma refit: quadratic's miss below D 4", sT["max_miss_by_range"]["quadratic (3,2,4)"]["3.04-4"], 0.012, 0.001, 'the quadratic misses by 2.5×10⁻¹⁰ to 2.0×10⁻⁸ from D 4 up and 1.2×10⁻² below it'),
            ("quadform data: 11 constants, 1/sigma refit: rational's smallest miss from D 4", mn(sT, "rational [6/4]"), 3.6e-09, 1e-10, 'the rational by 3.6×10⁻⁹ to 2.7×10⁻⁷ from D 4 up and 7.6×10⁻² below it'),
            ("quadform data: 11 constants, 1/sigma refit: rational's largest miss from D 4", mx(sT, "rational [6/4]"), 2.7e-07, 1e-08, 'the rational by 3.6×10⁻⁹ to 2.7×10⁻⁷ from D 4 up and 7.6×10⁻² below it'),
            ("quadform data: 11 constants, 1/sigma refit: rational's miss below D 4", sT["max_miss_by_range"]["rational [6/4]"]["3.04-4"], 0.076, 0.001, 'the rational by 3.6×10⁻⁹ to 2.7×10⁻⁷ from D 4 up and 7.6×10⁻² below it'),
            ('quadform data: 24 constants, ball arithmetic: chi2/dof (18 Nov)', qO["chi2dof"], 0.116, 0.001, 'had χ²/dof 0.116 and 2.76σ on the 18 November table'),
            ('quadform data: 24 constants, ball arithmetic: max miss/sigma (18 Nov)', qO["max_over_sigma"], 2.76, 0.01, 'had χ²/dof 0.116 and 2.76σ on the 18 November table'),
            ('quadform data: 24 constants, ball arithmetic: miss in D 3.04-4 (18 Nov)', qO["max_miss_by_range"]["quadratic (7,7,8)"]["3.04-4"], 6.9e-10, 1e-11, 'were 6.9×10⁻¹⁰ below D 4, 7.8×10⁻¹¹ on 4–8.25, 5.4×10⁻¹⁶ on 8.25–30.2 and 5.5×10⁻¹⁵ on 30.2–67.77'),
            ('quadform data: 24 constants, ball arithmetic: miss in D 4-8.25 (18 Nov)', qO["max_miss_by_range"]["quadratic (7,7,8)"]["4-8.25"], 7.8e-11, 1e-12, 'were 6.9×10⁻¹⁰ below D 4, 7.8×10⁻¹¹ on 4–8.25, 5.4×10⁻¹⁶ on 8.25–30.2 and 5.5×10⁻¹⁵ on 30.2–67.77'),
            ('quadform data: 24 constants, ball arithmetic: miss in D 8.25-30.2 (18 Nov)', qO["max_miss_by_range"]["quadratic (7,7,8)"]["8.25-30.2"], 5.4e-16, 1e-17, 'were 6.9×10⁻¹⁰ below D 4, 7.8×10⁻¹¹ on 4–8.25, 5.4×10⁻¹⁶ on 8.25–30.2 and 5.5×10⁻¹⁵ on 30.2–67.77'),
            ('quadform data: 24 constants, ball arithmetic: miss in D 30.2-67.77 (18 Nov)', qO["max_miss_by_range"]["quadratic (7,7,8)"]["30.2-67.77"], 5.5e-15, 1e-16, 'were 6.9×10⁻¹⁰ below D 4, 7.8×10⁻¹¹ on 4–8.25, 5.4×10⁻¹⁶ on 8.25–30.2 and 5.5×10⁻¹⁵ on 30.2–67.77'),
            ('quadform data: 24 constants refit: chi2/dof', qT["chi2dof"], 2400, 100, 'has χ²/dof 2.4×10³ and 428σ'),
            ('quadform data: 24 constants refit: max miss/sigma', qT["max_over_sigma"], 428, 1, 'has χ²/dof 2.4×10³ and 428σ'),
            ('quadform data: Delta_inf of the (7,7,7) form (18 Nov)', float(next(r for r in BO["rows"] if r["form"] == "(7,7,7)")["dinf"]), 1.643893745128, 1e-12, '1.643893745128 (18 November table), 1.643893745328 (11 December table)'),
            ('quadform data: Delta_inf of the (7,7,7) form', float(next(r for r in BT["rows"] if r["form"] == "(7,7,7)")["dinf"]), 1.643893745328, 1e-12, '1.643893745128 (18 November table), 1.643893745328 (11 December table)'),
            ('quadform data: Delta_inf of the 24-constant fit (18 Nov)', float(qO["Delta_inf"]), 1.643893745129, 1e-12, '1.643893745129 (18 November fit, `data/formula_q24.json`), 1.643893744804 (refit on the 11 December table)'),
            ('quadform data: Delta_inf of the 24-constant refit', float(qT["Delta_inf"]), 1.643893744804, 1e-12, '1.643893745129 (18 November fit, `data/formula_q24.json`), 1.643893744804 (refit on the 11 December table)'),
            ('quadform data: Delta_inf of the forms with N >= 21, smallest (18 Nov)', min(float(r["dinf"]) for r in BO["rows"] if r["N"] >= 21), 1.643893745012, 1e-12, '1.643893745012 to 1.643893745128 (18 November table), 1.643893745038 to 1.643893746790 (11 December table)'),
            ('quadform data: Delta_inf of the forms with N >= 21, largest (18 Nov)', max(float(r["dinf"]) for r in BO["rows"] if r["N"] >= 21), 1.643893745128, 1e-12, '1.643893745012 to 1.643893745128 (18 November table), 1.643893745038 to 1.643893746790 (11 December table)'),
            ('quadform data: Delta_inf of the forms with N >= 21, smallest', min(float(r["dinf"]) for r in BT["rows"] if r["N"] >= 21), 1.643893745038, 1e-12, '1.643893745012 to 1.643893745128 (18 November table), 1.643893745038 to 1.643893746790 (11 December table)'),
            ('quadform data: Delta_inf of the forms with N >= 21, largest', max(float(r["dinf"]) for r in BT["rows"] if r["N"] >= 21), 1.64389374679, 1e-12, '1.643893745012 to 1.643893745128 (18 November table), 1.643893745038 to 1.643893746790 (11 December table)'),
            ('quadform data: Delta_inf spread of the forms with N >= 21', max(float(r["dinf"]) for r in BT["rows"] if r["N"] >= 21) - min(float(r["dinf"]) for r in BT["rows"] if r["N"] >= 21), 1.8e-09, 1e-10, 'the real forms with N ≥ 21 agree to 1.8×10⁻⁹'),
            ('quadform data: Delta_inf spread of the forms with N >= 21 (18 Nov)', max(float(r["dinf"]) for r in BO["rows"] if r["N"] >= 21) - min(float(r["dinf"]) for r in BO["rows"] if r["N"] >= 21), 1.2e-10, 1e-11, 'the forms agreed to 1.2×10⁻¹⁰'),
            ('quadform data: planted Delta_inf T_pole7: largest miss (18 Nov)', PO["T_pole7"][1], 4.6e-11, 1e-12, 'T_pole7 4.6×10⁻¹¹ from 13'),
            ('quadform data: planted Delta_inf T_pole7: forms (18 Nov)', PO["T_pole7"][0], 13, 1, 'T_pole7 4.6×10⁻¹¹ from 13'),
            ('quadform data: planted Delta_inf T_pole: largest miss (18 Nov)', PO["T_pole"][1], 2.8e-12, 1e-13, 'T_pole 2.8×10⁻¹² from 3'),
            ('quadform data: planted Delta_inf T_pole: forms (18 Nov)', PO["T_pole"][0], 3, 1, 'T_pole 2.8×10⁻¹² from 3'),
            ('quadform data: planted Delta_inf T_pow: largest miss (18 Nov)', PO["T_pow"][1], 5e-13, 1e-13, 'T_pow 5×10⁻¹³ from 7'),
            ('quadform data: planted Delta_inf T_pow: forms (18 Nov)', PO["T_pow"][0], 7, 1, 'T_pow 5×10⁻¹³ from 7'),
            ('quadform data: planted Delta_inf T_cut: largest miss (18 Nov)', PO["T_cut"][1], 7e-11, 1e-12, 'T_cut 7.0×10⁻¹¹ from one form'),
            ('quadform data: planted Delta_inf T_pole7: largest miss', PT["T_pole7"][1], 3.3e-11, 1e-12, 'T_pole7 3.3×10⁻¹¹ from 14'),
            ('quadform data: planted Delta_inf T_pole7: forms', PT["T_pole7"][0], 14, 1, 'T_pole7 3.3×10⁻¹¹ from 14'),
            ('quadform data: planted Delta_inf T_pole: largest miss', PT["T_pole"][1], 1e-13, 1e-14, 'T_pole 1.0×10⁻¹³ from 2'),
            ('quadform data: planted Delta_inf T_pole: forms', PT["T_pole"][0], 2, 1, 'T_pole 1.0×10⁻¹³ from 2'),
            ('quadform data: planted Delta_inf T_pow: largest miss', PT["T_pow"][1], 5.3e-12, 1e-13, 'T_pow 5.3×10⁻¹² from 4'),
            ('quadform data: planted Delta_inf T_pow: forms', PT["T_pow"][0], 4, 1, 'T_pow 5.3×10⁻¹² from 4'),
            ('quadform data: planted Delta_inf: forms with chi2/dof <= 4, in all (18 Nov)', sum(v[0] for v in PO.values()), 24, 1, 'the 24 forms with χ²/dof ≤ 4 return the planted limit within 7.0×10⁻¹¹'),
            ('quadform data: planted Delta_inf: largest miss (18 Nov)', max(v[1] for v in PO.values()), 7e-11, 1e-12, 'the 24 forms with χ²/dof ≤ 4 return the planted limit within 7.0×10⁻¹¹'),
            ('quadform data: planted Delta_inf: forms with chi2/dof <= 4, in all', sum(v[0] for v in PT.values()), 20, 1, 'the 20 such forms return it within 3.3×10⁻¹¹'),
            ('quadform data: planted Delta_inf: largest miss', max(v[1] for v in PT.values()), 3.3e-11, 1e-12, 'the 20 such forms return it within 3.3×10⁻¹¹'),
            ('quadform data: quad-double largest miss in float64 steps', uT["qd"]["max_miss"] / 2 ** -52, 8, 1, 'so the largest quad-double miss, 1.8×10⁻¹⁵, is 8 steps and is good to about one'),
            ('quadform data: float64 step at 1.6', 2 ** -52, 2.2e-16, 1e-17, 'which come in steps of 2.2×10⁻¹⁶'),
    ]
    items = [(label, val, q, unit, [(QFN, text)]) for label, val, q, unit, text in quoted]
    note = DOCS[QFN]
    with quadform_imports():
        import summarize
        for tag, where in (("18 November", dold), ("11 December", folder or "data")):
            for k, t in summarize.note_tables(where).items():
                items += [(f"summarize.py --note, {tag}, table {k}, line {i}", int(ln in note), 1, 1, [(QFN, ln)]) for i, ln in enumerate(t.split("\n"))]
        for tag, name in (("18 November", "formula_q11_uniform.json"), ("11 December", "formula_q11_uniform_refit_1211.json")):
            items += [(f"summarize.py --note, {tag}, table of {name}, line {i}", int(ln in note), 1, 1, [(QFN, ln)])
                      for i, ln in enumerate(summarize.note_F11(name).split("\n"))]
    return items


@check
def omega_quotes():
    w = 2 * math.pi / DINF
    dw = 2 * math.pi * BAR / DINF ** 2
    ref = 2 * math.pi / 1.64389375   # the codes' reference value (README Theorem A(M = 1))
    items = [("omega_inf = 2 pi / Delta_inf", w, 3.822135904, 1e-9, [("README.md", "3.822135904")]),
             ("the codes' reference 2 pi / 1.64389375 differs from 2 pi / Delta_inf by (relative)", abs(ref - w) / w, 2.8e-9, 0.1e-9,
              [("README.md", "2.8×10⁻⁹ relative.")])]
    pat = re.compile(r"3\.822135904\s*(?:±|\\pm)\s*([0-9.]+)(?:\s*(?:×|\\times)\s*10\^?\{?([⁻\-−]?[0-9⁰¹²³⁴⁵⁶⁷⁸⁹]+)\}?)?")
    sup = str.maketrans("⁻⁰¹²³⁴⁵⁶⁷⁸⁹−", "-0123456789-")
    for doc in ("README.md", "paper/physics/main.tex", "paper/math/main.tex"):
        for m in pat.finditer(DOCS[doc]):
            v = float(m.group(1)) * (10 ** int(m.group(2).translate(sup)) if m.group(2) else 1)
            # an error bar may be rounded up, never down: accept dw <= quoted <= dw rounded up to one figure
            up = math.ceil(dw / 10 ** math.floor(math.log10(dw))) * 10 ** math.floor(math.log10(dw))
            ok = dw <= v <= up * (1 + 1e-9)
            items.append((f"omega bar in {doc}: '{m.group(0)}' (2 pi bar / Delta^2 = {dw:.2e}; allowed {dw:.2e}..{up:.0e})",
                          v if ok else float("nan"), v, 1e-9, []))
    return items


@check
def selection_range():
    """The selection rule's estimator range from the D = infinity inner problem (notes/PLANTED_SELECTION.md section 14.9,
    the headline of solver/inner_amp/planted_checks_k22.json, the union of the K = 21 headline and the K = 22 range),
    the K = 22, 21, 20, 19, 18, 17 and 16 ranges alone, the unions of each pair of neighbouring orders, and the Delta_inf
    range the headline gives with the finite-D value 1.6438937454 (dinf_quotes): Delta = 1.6438937454 / (omega* / omega_inf)."""
    c22 = json.load(open(os.path.join(ROOT, "solver/inner_amp/planted_checks_k22.json")))["K22 combine"]
    lo, hi = c22["headline"]
    lo22, hi22 = c22["range22"]
    c21 = json.load(open(os.path.join(ROOT, "solver/inner_amp/planted_checks_k21.json")))["K21 combine"]
    lo21, hi21 = c21["range21"]
    c20 = json.load(open(os.path.join(ROOT, "solver/inner_amp/planted_checks_k20.json")))["K20 combine"]
    lo20, hi20 = c20["range20"]
    c19 = json.load(open(os.path.join(ROOT, "solver/inner_amp/planted_checks_k19.json")))["K19 combine"]
    lo19, hi19 = c19["range19"]
    c = json.load(open(os.path.join(ROOT, "solver/inner_amp/planted_checks_k18.json")))["K18 combine"]
    lo18, hi18 = c["range18"]
    lo17, hi17 = json.load(open(os.path.join(ROOT, "solver/inner_amp/planted_checks_k17.json")))["K17 combine"]["range17"]
    lo16, hi16 = json.load(open(os.path.join(ROOT, "solver/inner_amp/planted_checks_k16.json")))["K16 combine"]["range16"]
    dlo, dhi = DINF / hi, DINF / lo
    txt = [("README.md", "ω*/ω∞ = 0.999975–1.00005, Δ∞ = 1.64387 ± 0.00006 (1.64381–1.64393)")]
    t22 = [("README.md", "the twenty-two-order estimator range is 0.9999988–1.0000004"),
           ("notes/PLANTED_SELECTION.md", "  0.9999988–1.0000004.**"),
           ("notes/PROOF_QUEUE.md", "K = 22 range 0.9999988–1.0000004")]
    t21 = [("README.md", "family, the ring-free sums) is 0.999998–1.000002 ([notes/PLANTED_SELECTION.md]"),
           ("notes/PLANTED_SELECTION.md", "**The hull is 0.999998–1.000002.**"),
           ("notes/PROOF_QUEUE.md", "K = 21 range 0.999998–1.000002")]
    t20 = [("notes/PLANTED_SELECTION.md", "**The hull is 0.999997–1.000002.**"),
           ("notes/PROOF_QUEUE.md", "K = 20 range 0.999997–1.000002")]
    t19 = [("notes/PLANTED_SELECTION.md", "**The hull is 0.999996–1.000004.**"),
           ("notes/PROOF_QUEUE.md", "K = 19 range 0.999996–1.000004")]
    t18 = [("notes/PLANTED_SELECTION.md", "**The hull is 0.999992–1.000004.**")]
    t17 = [("notes/PLANTED_SELECTION.md", "**The hull is 0.999990–1.000009.**")]
    t16 = [("notes/PLANTED_SELECTION.md", "**The hull is 0.999980–1.000014.**")]
    t2_22 = [("README.md", "(the last two orders alone give 0.9999984–1.0000016)"),
             ("notes/PLANTED_SELECTION.md", "the last two orders alone, reported as context by item 7, is 0.9999984–1.0000016")]
    t2_21 = [("notes/PLANTED_SELECTION.md", "the last two orders alone, reported as context by item 7, is 0.999997–1.000002")]
    t2 = [("notes/PLANTED_SELECTION.md", "the last two orders alone, reported as context by item 7, is 0.999996–1.000004")]
    t2_19 = [("notes/PLANTED_SELECTION.md", "the range from the last two orders alone, reported as context by item 7, is 0.999992–1.000004")]
    t2_18 = [("notes/PLANTED_SELECTION.md", "the range from the last two orders alone, reported as context by item 7, is 0.999990–1.000009")]
    t2_17 = [("notes/PLANTED_SELECTION.md", "the range from the last two orders alone, reported as context by item 7, is 0.999980–1.000014")]
    return [("selection range, lower end", lo, 0.999975, 1e-6, txt),
            ("selection range, upper end", hi, 1.00005, 1e-5, txt),
            ("K = 22 range, lower end", lo22, 0.9999988, 1e-7, t22),
            ("K = 22 range, upper end", hi22, 1.0000004, 1e-7, t22),
            ("K = 21 and 22 union, lower end", min(lo21, lo22), 0.9999984, 1e-7, t2_22),
            ("K = 21 and 22 union, upper end", max(hi21, hi22), 1.0000016, 1e-7, t2_22),
            ("K = 21 range, lower end", lo21, 0.999998, 1e-6, t21),
            ("K = 21 range, upper end", hi21, 1.000002, 1e-6, t21),
            ("K = 20 range, lower end", lo20, 0.999997, 1e-6, t20),
            ("K = 20 range, upper end", hi20, 1.000002, 1e-6, t20),
            ("K = 19 range, lower end", lo19, 0.999996, 1e-6, t19),
            ("K = 19 range, upper end", hi19, 1.000004, 1e-6, t19),
            ("K = 18 range, lower end", lo18, 0.999992, 1e-6, t18),
            ("K = 18 range, upper end", hi18, 1.000004, 1e-6, t18),
            ("K = 17 range, lower end", lo17, 0.999990, 1e-6, t17),
            ("K = 17 range, upper end", hi17, 1.000009, 1e-6, t17),
            ("K = 16 range, lower end", lo16, 0.999980, 1e-6, t16),
            ("K = 16 range, upper end", hi16, 1.000014, 1e-6, t16),
            ("K = 20 and 21 union, lower end", min(lo20, lo21), 0.999997, 1e-6, t2_21),
            ("K = 20 and 21 union, upper end", max(hi20, hi21), 1.000002, 1e-6, t2_21),
            ("K = 19 and 20 union, lower end", min(lo19, lo20), 0.999996, 1e-6, t2),
            ("K = 19 and 20 union, upper end", max(hi19, hi20), 1.000004, 1e-6, t2),
            ("K = 18 and 19 union, lower end", min(lo18, lo19), 0.999992, 1e-6, t2_19),
            ("K = 18 and 19 union, upper end", max(hi18, hi19), 1.000004, 1e-6, t2_19),
            ("K = 17 and 18 union, lower end", min(lo17, lo18), 0.999990, 1e-6, t2_18),
            ("K = 17 and 18 union, upper end", max(hi17, hi18), 1.000009, 1e-6, t2_18),
            ("K = 16 and 17 union, lower end", min(lo16, lo17), 0.999980, 1e-6, t2_17),
            ("K = 16 and 17 union, upper end", max(hi16, hi17), 1.000014, 1e-6, t2_17),
            ("Delta_inf range, lower end", dlo, 1.64381, 1e-5, txt),
            ("Delta_inf range, upper end", dhi, 1.64393, 1e-5, txt),
            ("Delta_inf range, centre", (dlo + dhi) / 2, 1.64387, 1e-5, txt),
            ("Delta_inf range, half-width", (dhi - dlo) / 2, 0.00006, 1e-5, txt)]


@check
def pilot_agreement():
    """The two sigma_19 pilots at wf 1.00, (a) J 1000 / 960 bits and (b) J 1250 / 1280 bits (notes/PLANTED_SELECTION.md
    section 11.0, solver/inner_amp/pilot_agreement.py): |sigma_19(a) - sigma_19(b)| over (a)'s err19, the pilot gate
    that fired, and over |sigma_19|."""
    d = os.path.join(ROOT, "solver/inner_amp")
    a = json.load(open(os.path.join(d, "scan39J1000/sigF_w1.0000_K39_J1000_p960.json")))
    b = json.load(open(os.path.join(d, "scan39J1250/sigF_w1.0000_K39_J1250_p1280.json")))
    sa, sb = (complex(float(r["sigma_str"][19][0]), float(r["sigma_str"][19][1])) for r in (a, b))
    diff = abs(sa - sb)
    t = [("notes/PLANTED_SELECTION.md", "a ratio of 1.21"), ("proof/P5_scope.md", "1.21 times that fit error"),
         ("notes/PROOF_QUEUE.md", "agreement gate by 1.21 at σ₁₉")]
    t2 = [("notes/PLANTED_SELECTION.md", "The difference is 1.3×10⁻¹¹ of |σ₁₉|"),
          ("proof/P5_scope.md", "differs from it by 1.3×10⁻¹¹ of |σ₁₉|")]
    out = [("sigma_19 pilot gate ratio", diff / a["sigma_err"][19], 1.21, 0.01, t),
           ("sigma_19 pilot difference, relative", diff / abs(sa), 1.3e-11, 1e-12, t2)]
    # T91's attribution pilot (d), J 1250 / 960 bits, and the amended err19 (section 11.0's amendment of 2026-10-29)
    sys.path.insert(0, d)
    import mpmath as mp
    import pilot_agreement
    with mp.workdps(pilot_agreement.DPS):
        r = pilot_agreement.attribution(39)
    sys.path.pop(0)
    P = "notes/PLANTED_SELECTION.md"
    out += [("sigma_19 J effect |a - d|", r["ad19"], 1.85e-27, 0.01e-27,
             [(P, "puts σ₁₉ at 1.85×10⁻²⁷ from (a)"), (P, "4.5×10⁻²⁸, 1.85×10⁻²⁷ (the J effect)"),
              ("notes/PROOF_QUEUE.md", "a J effect of 1.85×10⁻²⁷")]),
            ("sigma_19 precision effect |d - b|", r["db19"], 1.94e-27, 0.01e-27,
             [(P, "1.94×10⁻²⁷ from (b), with its own plateau error"), (P, "differ at σ₁₉ by 1.94×10⁻²⁷ with both"),
              (P, "4×10⁻³³, 1.94×10⁻²⁷ (the precision effect)"), ("notes/PROOF_QUEUE.md", "a precision effect of 1.94×10⁻²⁷")]),
            ("sigma_19 (d) plateau error", r["err_d19"], 1.85e-27, 0.01e-27,
             [(P, "with its own plateau error 1.85×10⁻²⁷"), (P, "err19 1.85×10⁻²⁷ (7.35×10⁻¹²")]),
            ("sigma_19 (d) plateau error, relative", r["err_d19"] / r["mag_a19"], 7.35e-12, 0.01e-12, [(P, "(7.35×10⁻¹²")]),
            ("J effect over (a)'s plateau error", r["ad19"] / r["err_a19"], 2 / 3, 0.1,
             [(P, "each move σ₁₉ by about two thirds of (a)'s plateau error")]),
            ("precision effect over (a)'s plateau error", r["db19"] / r["err_a19"], 2 / 3, 0.1,
             [(P, "each move σ₁₉ by about two thirds of (a)'s plateau error")]),
            ("sigma_16 (d) - (b) over (b)'s plateau step", r["db16"] / r["err_b16"], 1.0, 0.001,
             [(P, "differ at σ₁₆ by 2.94×10⁻²⁶, exactly (b)'s plateau step")]),
            ("sigma_16 (d) - (b)", r["db16"], 2.94e-26, 0.01e-26, [(P, "|d − b|: 2.94×10⁻²⁶, 2×10⁻³³")]),
            ("sigma_17 (d) - (b)", r["db17"], 2e-33, 1e-33, [(P, "to 2×10⁻³³ and 4×10⁻³³ at σ₁₇")]),
            ("sigma_18 (d) - (b)", r["db18"], 4e-33, 1e-33, [(P, "to 2×10⁻³³ and 4×10⁻³³ at σ₁₇")]),
            ("sigma_16..18 (a) - (d)", r["ad16"], 5.4e-27, 0.1e-27, [(P, "|a − d| at σ₁₆…σ₁₉: 5.4×10⁻²⁷, 1.6×10⁻²⁷, 4.5×10⁻²⁸")]),
            ("sigma_17 (a) - (d)", r["ad17"], 1.6e-27, 0.1e-27, [(P, "5.4×10⁻²⁷, 1.6×10⁻²⁷, 4.5×10⁻²⁸")]),
            ("sigma_18 (a) - (d)", r["ad18"], 4.5e-28, 0.1e-28, [(P, "1.6×10⁻²⁷, 4.5×10⁻²⁸, 1.85×10⁻²⁷")]),
            ("neighbour families picking a different Mf at order 33", r["ndiff33"], 16, 0.5,
             [(P, "at order 33 all 16 neighbour families pick Mf 8")]),
            ("neighbour families at order 33", r["nfam33"], 16, 0.5, [(P, "all 16 neighbour families pick Mf 8")]),
            ("tuning constants (d) vs (b) at order 33", r["fdb33"], 1.9e-5, 0.1e-5, [(P, "differ by 1.9×10⁻⁵ of themselves at order 33")]),
            ("tuning constants (d) vs (b) at order 37", r["fdb37"], 3.1e-2, 0.1e-2, [(P, "and 3.1×10⁻² at order 37")]),
            ("tuning constants (a) vs (d) at order 33", r["fad33"], 0.77, 0.01, [(P, "differ by 77% of themselves at order 33")]),
            ("(d) and (b) equal at sigma_12..15", float(r["exact_12_15"]), 1, 0.5, [(P, "agree exactly at σ₁₂…σ₁₅")]),
            ("amended err19 at wf 1.00", r["err_amended"], 6.17e-27, 0.01e-27,
             [(P, "err19 = 6.17×10⁻²⁷, 2.45×10⁻¹¹ of |σ₁₉|"), (P, "6.17×10⁻²⁷; the amended item 1(a)")]),
            ("amended err19 at wf 1.00, relative", r["err_amended_rel"], 2.45e-11, 0.01e-11, [(P, "2.45×10⁻¹¹ of |σ₁₉|, passing 1(a) by 4.1")]),
            ("amended err19 margin under 1e-10", r["margin_amended"], 4.1, 0.1, [(P, "passing 1(a) by 4.1")]),
            ("T91 minutes", r["seconds_d"] / 60, 293, 1, [(P, "J 1250 at 960 bits, 293 min")])]
    return out


@check
def k20_gate():
    """T89's two sigma_20 runs at wf 1.00, (a) K 41, J 1250, 1280 bits and (b) J 1500, 1280 bits (notes/PLANTED_SELECTION.md
    section 12.0, the files in solver/inner_amp/scan41J1250 and scan41J1500 from the raw-data repository's T89-mac):
    err20 from sigma_err_fit.py (a1 from the 960-bit scan39J1000 file), the pilot difference, the sigma_16 difference
    against (a)'s plateau error, the strings equal to T88's pilot (b), the hours."""
    d = os.path.join(ROOT, "solver/inner_amp")
    sys.path.insert(0, d)
    import sigma_err_fit as SF
    sys.path.pop(0)
    a = json.load(open(os.path.join(d, "scan41J1250/sigF_w1.0000_K41_J1250_p1280.json")))
    b = json.load(open(os.path.join(d, "scan41J1500/sigF_w1.0000_K41_J1500_p1280.json")))
    p = json.load(open(os.path.join(d, "scan39J1000/sigF_w1.0000_K39_J1000_p960.json")))
    t88 = json.load(open(os.path.join(d, "scan39J1250/sigF_w1.0000_K39_J1250_p1280.json")))
    a1 = SF.a1_of(p)
    ra, rb = SF.recompute(a, a1), SF.recompute(b, a1)
    sa, ea = ra[20][1], ra[20][2]
    sb, eb = rb[20][1], rb[20][2]
    diff = float(abs(sa - sb))
    d16 = float(abs(ra[16][1] - rb[16][1]))
    equal = sum(a["sigma_str"][k] == t88["sigma_str"][k] for k in range(20))
    P = "notes/PLANTED_SELECTION.md"
    return [("err20 of (a)", ea, 1.335e-29, 0.001e-29, [(P, "err20(a) = 1.335×10⁻²⁹")]),
            ("err20 of (a), relative", ea / float(abs(sa)), 7.18e-13, 0.01e-13, [(P, "7.18×10⁻¹³ of |σ₂₀|")]),
            ("err20 margin under 1e-10", 1e-10 / (ea / float(abs(sa))), 139, 1, [(P, "a margin of 139")]),
            ("sigma_20 pilot difference", diff, 1.524e-31, 0.001e-31, [(P, "|σ₂₀(a) − σ₂₀(b)| = 1.524×10⁻³¹")]),
            ("sigma_20 pilot difference over err20(a)", diff / ea, 0.011, 0.001, [(P, "0.011 of (a)'s err20")]),
            ("err20 of (b)", eb, 6.431e-32, 0.001e-32, [(P, "(b)'s err20 = 6.431×10⁻³²")]),
            ("sigma_16 difference of (a) and (b)", d16, 2.98e-26, 0.01e-26, [(P, "differ by 2.98×10⁻²⁶")]),
            ("sigma_16 difference over (a)'s plateau error", d16 / ra[16][2], 1.01, 0.01,
             [(P, "1.01 times (a)'s plateau error")]),
            ("sigma_0..19 strings equal to T88's pilot (b)", equal, 20, 0.5, [(P, "20 of 20 strings")]),
            ("T89 (a) hours", a["seconds"] / 3600, 12.4, 0.1, [(P, "(a) 12.4 h")]),
            ("T89 (b) hours", b["seconds"] / 3600, 13.0, 0.1, [(P, "(b) 13.0 h")])]


@check
def k19_amend2():
    """notes/PLANTED_SELECTION.md section 11.0, the second amendment of item 1 (2026-10-31), and section 12.0's amendment: the
    (a') converge run's err19 at the nodes (solver/inner_amp/planted_checks_k19.json, "K19 converge under (a')") and the
    sigma_8, sigma_11 differences of the 1280-bit node files (scan41J1250) from the 960-bit scan39J1000 values over that
    file's plateau errors (sigma_err_fit.py recomputes the 1280-bit values' errors; the ratios use the 960-bit errors)."""
    d = os.path.join(ROOT, "solver/inner_amp")
    sys.path.insert(0, d)
    import sigma_err_fit as SF
    sys.path.pop(0)
    import mpmath as mp
    P = "notes/PLANTED_SELECTION.md"
    c = json.load(open(os.path.join(d, "planted_checks_k19.json")))["K19 converge under (a')"]["nodes"]
    n99 = c["0.99"]
    out = [("(a') plateau error at wf 0.99", n99["err19_plateau"], 2.07e-26, 0.01e-26, [(P, "err19 = 2.07×10⁻²⁶ (the 960-bit")]),
           ("(a') pilot difference at wf 0.99", n99["pilot_d19"], 2.02e-26, 0.01e-26, [(P, "+ 2.02×10⁻²⁶ (the pilot difference)")]),
           ("(a') err19 at wf 0.99", n99["err19"], 4.09e-26, 0.01e-26, [(P, "= 4.09×10⁻²⁶ is 1.59×10⁻¹⁰ of |σ₁₉|")]),
           ("(a') err19 at wf 0.99, relative", n99["err19_rel"], 1.59e-10, 0.01e-10, [(P, "is 1.59×10⁻¹⁰ of |σ₁₉|")]),
           ("(a') margin at wf 0.99", 1e-10 / n99["err19_rel"], 0.63, 0.01, [(P, "a margin of 0.63")]),
           ("(a') relative err19 at wf 1.00", c["1.0"]["err19_rel"], 2.45e-11, 0.01e-11, [(P, "wf 1.00 (2.45×10⁻¹¹) and 1.01 (5.75×10⁻¹²)")]),
           ("(a') relative err19 at wf 1.01", c["1.01"]["err19_rel"], 5.75e-12, 0.01e-12, [(P, "wf 1.00 (2.45×10⁻¹¹) and 1.01 (5.75×10⁻¹²)")])]
    mp.mp.dps = 60
    rat = {}
    for w in ("0.9900", "1.0000", "1.0100"):
        p960 = json.load(open(os.path.join(d, f"scan39J1000/sigF_w{w}_K39_J1000_p960.json")))
        n = json.load(open(os.path.join(d, f"scan41J1250/sigF_w{w}_K41_J1250_p1280.json")))
        r = SF.recompute(n, SF.a1_of(p960))
        for k in range(1, 19):
            s0 = mp.mpc(mp.mpf(p960["sigma_str"][k][0]), mp.mpf(p960["sigma_str"][k][1]))
            rat[(w, k)] = float(abs(r[k][1] - s0)) / p960["sigma_err"][k]
    s11 = "the ratio is 1.00, 0.99 and 1.17 at σ₁₁ (wf 0.99, 1.00, 1.01) and 0.01, 0.01 and 1.01 at σ₈"
    out += [("sigma_11 ratio at wf 0.99", rat[("0.9900", 11)], 1.00, 0.01, [(P, s11)]),
            ("sigma_11 ratio at wf 1.00", rat[("1.0000", 11)], 0.99, 0.01, [(P, s11)]),
            ("sigma_11 ratio at wf 1.01", rat[("1.0100", 11)], 1.17, 0.01, [(P, s11), (P, "σ₁₁ differs from `scan39J1000`'s by 1.17 times")]),
            ("sigma_8 ratio at wf 0.99", rat[("0.9900", 8)], 0.01, 0.01, [(P, s11)]),
            ("sigma_8 ratio at wf 1.00", rat[("1.0000", 8)], 0.01, 0.01, [(P, s11)]),
            ("sigma_8 ratio at wf 1.01", rat[("1.0100", 8)], 1.01, 0.01, [(P, s11), (P, "and σ₈ by 1.01 times")]),
            ("largest ratio at another order", max(v for (w, k), v in rat.items() if k not in (8, 11)), 0.74, 0.01,
             [(P, "one at most 0.74")])]
    return out


@check
def k21_gate():
    """T94's pilot (a) at wf 1.00, K 43, J 1250, 1280 bits (notes/PLANTED_SELECTION.md section 13.0's gate reading; the
    file in solver/inner_amp/scan43J1250 from the raw-data repository's T94-mac at 630fbda): err21 from sigma_err_fit.py
    (a1 from the 960-bit scan39J1000 file), its margin under 1e-10, the strings equal to the K 41 file, |sigma_21| against
    P5's K = 20 bound (the wf 1.0 node line of solver/proof/logs/entire_cert_K21.log, the unrounded bound; proof/P5_scope.md)."""
    import re
    d = os.path.join(ROOT, "solver/inner_amp")
    sys.path.insert(0, d)
    import sigma_err_fit as SF
    sys.path.pop(0)
    a = json.load(open(os.path.join(d, "scan43J1250/sigF_w1.0000_K43_J1250_p1280.json")))
    p = json.load(open(os.path.join(d, "scan39J1000/sigF_w1.0000_K39_J1000_p960.json")))
    L = open(os.path.join(ROOT, "solver/proof/logs/entire_cert_K21.log")).read()
    r20 = float(re.search(r"wf 1\.0: k <= 20 \(.*?\): ([0-9.]+);", L).group(1))
    k41 = json.load(open(os.path.join(d, "scan41J1250/sigF_w1.0000_K41_J1250_p1280.json")))
    ra = SF.recompute(a, SF.a1_of(p))
    sa, ea = float(abs(ra[21][1])), ra[21][2]
    equal = sum(a["sigma_str"][k] == k41["sigma_str"][k] for k in range(21))
    P, Q = "notes/PLANTED_SELECTION.md", "proof/P5_scope.md"
    return [("err21 of (a)", ea, 1.351e-30, 0.001e-30, [(P, "err21(a) = 1.351×10⁻³⁰")]),
            ("err21 of (a), relative", ea / sa, 1.02e-12, 0.01e-12, [(P, "1.02×10⁻¹² of |σ₂₁|"), (Q, "1.02×10⁻¹² of |σ₂₁|")]),
            ("err21 margin under 1e-10", 1e-10 / (ea / sa), 98, 1, [(P, "a margin of 98")]),
            ("sigma_0..20 strings of (a) equal to the K 41 file", equal, 21, 0.5, [(P, "21 of 21 strings; its run log")]),
            ("|sigma_21| at wf 1.00", sa, 1.32e-18, 0.01e-18, [(P, "|σ₂₁(a)| = 1.32×10⁻¹⁸"), (Q, "|σ₂₁| = 1.32×10⁻¹⁸")]),
            ("sigma_21 over the K = 20 bound at wf 1.00", r20, 0.899, 0.001,
             [(P, "0.899 of P5's"), (Q, "0.899 of the K = 20 bound")])]

@check(dps=60)
def k21_hedge_nodes():
    """win2's J 1500 node files at wf 0.99 and 1.01 (K 43, 1280 bits; solver/inner_amp/scan43J1500 from the raw-data
    repository's T94-win2 at 2e49f99), the context of notes/PLANTED_SELECTION.md section 13.2: err21 from sigma_err_fit.py
    (a1 from the 960-bit scan39J1000 files), sigma_21 against the J 1250 node files, the strings equal to the K 41 files,
    the run times."""
    d = os.path.join(ROOT, "solver/inner_amp")
    sys.path.insert(0, d)
    import sigma_err_fit as SF
    sys.path.pop(0)
    P = "notes/PLANTED_SELECTION.md"
    out = []
    for w, e, ue, dlt, h, te in (("0.9900", 2.10e-13, 0.01e-13, 7.1e-14, 17.7, "err21 = 2.10×10⁻¹³ and"),
                                 ("1.0100", 2.30e-15, 0.01e-15, 1.5e-14, 17.1, "2.30×10⁻¹⁵ of |σ₂₁|")):
        f15 = json.load(open(os.path.join(d, f"scan43J1500/sigF_w{w}_K43_J1500_p1280.json")))
        f12 = json.load(open(os.path.join(d, f"scan43J1250/sigF_w{w}_K43_J1250_p1280.json")))
        k41 = json.load(open(os.path.join(d, f"scan41J1250/sigF_w{w}_K41_J1250_p1280.json")))
        a1 = SF.a1_of(json.load(open(os.path.join(d, f"scan39J1000/sigF_w{w}_K39_J1000_p960.json"))))
        r15 = {t[0]: t for t in SF.recompute(f15, a1)}
        r12 = {t[0]: t for t in SF.recompute(f12, a1)}
        s15, s12 = r15[21][1], r12[21][1]
        equal = sum(f15["sigma_str"][k] == k41["sigma_str"][k] for k in range(21))
        out += [(f"J 1500 node wf {w}: err21 relative", float(r15[21][2] / abs(s15)), e, ue, [(P, te)]),
                (f"J 1500 node wf {w}: sigma_21 against the J 1250 node", float(abs(s15 - s12) / abs(s12)), dlt, 0.1e-14,
                 [(P, "by 7.1×10⁻¹⁴ and 1.5×10⁻¹⁴ of |σ₂₁|")]),
                (f"J 1500 node wf {w}: strings equal to the K 41 file", equal, 8, 0.5,
                 [(P, "8 of 21 strings equal the K 41 J 1250 files' at each node")]),
                (f"J 1500 node wf {w}: hours", f15["seconds"] / 3600, h, 0.1, [(P, "after 17.7 and 17.1 h")])]
    return out


@check
def large_d_walls():
    """notes/QUAD_DOUBLE.md 12.7: the fitted exponents, the crossings of the horizon series' off-solution radius with the
    layouts' matching distances, the observed walls and the linear zero (hp/data/large_d_walls.json, written by
    hp/wall_model.py from the raw-data repository's T84-mac, T85-mac and T101-mac records)."""
    J = json.load(open(os.path.join(ROOT, "hp/data/large_d_walls.json")))
    f, c, w = J["fits"], J["cross"], J["walls"]
    Q = "notes/QUAD_DOUBLE.md"
    return [("R exponent, 4e-9 off", f["1e-04"]["p"], -0.80, 0.01, [(Q, "| 4×10⁻⁹ | -0.80 |")]),
            ("R exponent, on the solution", f["0e+00"]["p"], -0.34, 0.01, [(Q, "| on the solution | -0.34 |")]),
            ("crossing u0 0.20, 4e-9 off", c["0.8"]["1e-04"], 83, 1, [(Q, "crossings for 4×10⁻⁹ and 4×10⁻⁷ off (83 and 57)")]),
            ("crossing u0 0.20, 4e-7 off", c["0.8"]["1e-02"], 57, 1, [(Q, "crossings for 4×10⁻⁹ and 4×10⁻⁷ off (83 and 57)")]),
            ("crossing u0 0.30, 4e-13 off", c["0.7"]["1e-08"], 80, 1, [(Q, "crossing 80) could bind")]),
            ("crossing u0 0.15, 4e-9 off", c["0.85"]["1e-04"], 118, 1, [(Q, "| 4×10⁻⁹ | -0.80 | 0.172 | 0.098 | 50 | 83 | 118 |")]),
            ("wall, 0.8 layout", w["0.8 pinned"], 78.1, 0.1, [(Q, "the 0.8 layout stopped at 78.1 with")]),
            ("wall, 0.7 plain", w["0.7 plain"], 67.8, 0.1, [(Q, "stopped at 67.8 (plain, its floor)")]),
            ("wall, 0.7 pinned", w["0.7 pinned"], 73.3, 0.1, [(Q, "and 73.3 (pinned, the floor and the basin")]),
            ("walls, 0.85 layout", w["0.85 pinned"], 76.5, 0.1, [(Q, "left the branch at 76.5 and 78.6 along")]),
            ("walls, 0.85 ladder", w["0.85 ladder"], 78.6, 0.1, [(Q, "left the branch at 76.5 and 78.6 along")]),
            ("linear zero, 4e-9 off", f["1e-04"]["D_zero_linear"], 128, 1, [(Q, "puts R at zero near D 128 for 4×10⁻⁹ off")])]


@check
def pole_c_orders():
    """notes/QUAD_DOUBLE.md 13.6's addendum: the pole constant C(R136) at 100 and 250 series orders over D 40-60, and
    its rise from 200 to 250 orders (hp/data/pole_c_orders.csv, written by hp/pole_c_orders.py from the raw-data
    repository's I538-mac and I546-win summaries; #546)."""
    import csv
    rows = [r for r in csv.DictReader(l for l in open(os.path.join(ROOT, "hp/data/pole_c_orders.csv"))
                                      if not l.startswith("#"))]
    C = {(float(r["D"]), int(r["orders"])): float(r["C_R136"]) for r in rows}
    Ds = sorted({d for d, _ in C})
    c100 = [C[(d, 100)] for d in Ds]
    c250 = [C[(d, 250)] for d in Ds]
    rise = [C[(d, 250)] - C[(d, 200)] for d in Ds]
    Q, W = "notes/QUAD_DOUBLE.md", "notes/LARGE_D_WALL.md"
    t100 = [(Q, "C(R136) is 0.869–0.918\nat 100 orders")]
    t250 = [(Q, "0.947–0.958 at 250"), (W, "to 0.947–0.958 at 250")]
    trise = [(Q, "to 250 orders it is still 0.004–0.009")]
    return [("C(R136) at 100 orders, least (D 40-60)", min(c100), 0.869, 0.001, t100),
            ("C(R136) at 100 orders, most", max(c100), 0.918, 0.001, t100),
            ("C(R136) at 250 orders, least", min(c250), 0.947, 0.001, t250),
            ("C(R136) at 250 orders, most", max(c250), 0.958, 0.001, t250),
            ("C(R136) rise from 200 to 250 orders, least", min(rise), 0.004, 0.001, trise),
            ("C(R136) rise from 200 to 250 orders, most", max(rise), 0.009, 0.001, trise)]


@check
def dropoffs():
    """notes/LARGE_D_WALL.md (from the README), "Where the drop-offs are": u*kappa's slope and crossings (hp/data/dropoffs.json, written by hp/plot_dropoffs.py
    from the raw-data repository's T76 records): the full system's fit n^38.9 crossing 1 at D 59.9, u*kappa at 67.74, the
    pinned systems' predicted crossings and quad-double's."""
    J = json.load(open(os.path.join(ROOT, "hp/data/dropoffs.json")))
    R = "notes/LARGE_D_WALL.md"      # the drop-offs text moved there from the README on 2026-11-04
    return [("u kappa slope", J["slope"], 38.9, 0.1, [(R, "grows\n  like n^38.9 and reaches 1 at D = 59.9")]),
            ("u kappa = 1, double-double, full system", J["cross_dd"], 59.9, 0.1,
             [(R, "u·κ = 1 at 59.9, 1.7 at 60.7"), (R, "like n^38.9 and reaches 1 at D = 59.9")]),
            ("u kappa at 67.74", J["u_kappa_67_74"], 168, 1, [(R, "(u·κ = 168 at 67.74)"), (R, "it is 1.7 at the stall at 60.96 and 168 at 67.74")]),
            ("u kappa = 1, pin 9", J["pinned"]["9"]["D_cross"], 79, 1, [(R, "u·κ reaches 1 at D = 79 with harmonics 11–13 held")]),
            ("u kappa = 1, pin 7", J["pinned"]["7"]["D_cross"], 94, 1, [(R, "94 with 9–13 held")]),
            ("u kappa = 1, pin 5", J["pinned"]["5"]["D_cross"], 113, 1, [(R, "113 with 7–13 held")]),
            ("u kappa = 1, quad-double, full system", J["cross_qd"], 372, 1, [(R, "372 for the full system in quad-double")]),
            ("u kappa at the 60.96 stall", J["u_kappa_60_97"], 1.7, 0.1, [(R, "was 1.7 at the stall")]),
            ("u kappa = 1.7 by the fit", 2 + (J["cross_dd"] - 2) * J["u_kappa_60_97"] ** (1 / J["slope"]), 60.7, 0.1,
             [(R, "1.7 at 60.7")]),
            ("u kappa at 35.02, every harmonic", [v for v in J["all_harmonics"] if abs(v["D"] - 35.0248) < 1e-3][0]["uk"], 0.010, 0.001, [(R, "u·κ was only 0.010 at\n35.02")]),
            ("basin kappa at 35.02", [v for v in J["all_harmonics"] if abs(v["D"] - 35.0248) < 1e-3][0]["kappa"], 26, 1, [(R, "at 26 against its limit of 2")])]

@check
def k21_stages():
    """notes/PLANTED_SELECTION.md sections 13.2-13.10: the K = 21 stages ("K21 converge", "K21 plants check", "K21 real",
    "K21 ring test", "K21 calib", "K21 recomplete", "K21 project", "K21 combine" in solver/inner_amp/planted_checks_k21.json
    and the record "N0 scan43J1250" in planted_results_k21.jsonl), with the README's twenty-one-order bullet and the
    mathematics paper's sentence on sigma_21."""
    d = os.path.join(ROOT, "solver/inner_amp")
    sys.path.insert(0, d)
    import planted_k14 as K14
    sys.path.pop(0)
    import mpmath as mp
    P, R = "notes/PLANTED_SELECTION.md", "README.md"
    c = json.load(open(os.path.join(d, "planted_checks_k21.json")))
    cv, pc, rl, rt, cal, rc, pj, cb = (c[k] for k in ("K21 converge", "K21 plants check", "K21 real", "K21 ring test", "K21 calib",
                                                      "K21 recomplete", "K21 project", "K21 combine"))
    out = [("pilot difference at sigma_21", cv["pilot_d21"], 1.59e-31, 0.01e-31, [(P, "err21 = plateau + 1.59×10⁻³¹"), (P, "|σ₂₁(a) − σ₂₁(b)| = 1.59×10⁻³¹, is 0.118")]),
           ("pilot difference at sigma_21 (README)", cv["pilot_d21"], 1.6e-31, 0.05e-31, [(R, "run 1.6×10⁻³¹ away")]),
           ("pilot difference over (a)'s plateau err21", cv["pilot"]["d21_over_err21a"], 0.118, 0.001, [(P, "|σ₂₁(a) − σ₂₁(b)| = 1.59×10⁻³¹, is 0.118")])]
    for w, e, r, m, pl, d2 in (("0.99", 1.40e-30, 1.03e-12, 97, 1.24e-30, 0.0070), ("1.0", 1.51e-30, 1.14e-12, 88, 1.35e-30, 0.0070),
                               ("1.01", 1.63e-30, 1.26e-12, 79, 1.47e-30, 0.0069)):
        n = cv["nodes"][w]
        cell = f"{e / 1e-30:.2f}×10⁻³⁰ ({r / 1e-12:.2f}×10⁻¹², {m})"
        out += [(f"err21 at wf {w}", n["err21"], e, 0.01e-30, [(P, cell)]), (f"relative err21 at wf {w}", n["err21_rel"], r, 0.01e-12, [(P, cell)]),
                (f"margin at wf {w} (K = 21)", 1e-10 / n["err21_rel"], m, 1, [(P, cell)]),
                (f"plateau err21 at wf {w}", n["err21_plateau"], pl, 0.01e-30, [(P, "1.24, 1.35 and 1.47×10⁻³⁰")]),
                (f"ratio-law second difference at k = 19, wf {w}", cv["ratiolaw_d2"][w][-1], d2, 0.0001, [(P, f"| {d2:.4f} |")])]
    mp.mp.dps = 40
    a = json.load(open(os.path.join(d, "scan43J1250/sigF_w1.0000_K43_J1250_p1280.json")))
    sg = K14.sigmas(a)
    q = complex(sg[20] / sg[21])
    out += [("sigma_20 / sigma_21 at wf 1.00, real part", q.real, 10.25, 0.01, [(P, "σ₂₀/σ₂₁ = 10.25 − 9.63i")]),
            ("sigma_20 / sigma_21 at wf 1.00, imaginary part", q.imag, -9.63, 0.01, [(P, "σ₂₀/σ₂₁ = 10.25 − 9.63i")])]
    sp = cv["spread"]
    out += [("spread of sigma_21 in wf", sp["21"]["half_range_rel"] * 100, 6.4, 0.1, [(P, "σ₂₁ changes by 6.4% of itself")]),
            ("spread of sigma_19 in wf (13.2)", sp["19"]["half_range_rel"] * 100, 6.2, 0.1, [(P, "(6.2%, 6.3% for σ₁₉, σ₂₀)")]),
            ("spread of sigma_20 in wf (13.2)", sp["20"]["half_range_rel"] * 100, 6.3, 0.1, [(P, "(6.2%, 6.3% for σ₁₉, σ₂₀)")]),
            ("err21 over the wf change", sp["21"]["err_over_d1"], 1.92e-11, 0.01e-11, [(P, "1.92×10⁻¹¹ of that change")]),
            ("err19 over the wf change (13.2)", sp["19"]["err_over_d1"], 8.68e-12, 0.01e-12, [(P, "(8.68×10⁻¹² at σ₁₉, 1.24×10⁻¹¹ at σ₂₀)")]),
            ("err20 over the wf change (13.2)", sp["20"]["err_over_d1"], 1.24e-11, 0.01e-11, [(P, "(8.68×10⁻¹² at σ₁₉, 1.24×10⁻¹¹ at σ₂₀)")])]
    recs = {x["name"]: x for x in (json.loads(l) for l in open(os.path.join(d, "planted_results_k21.jsonl")) if l.strip())}
    plants = [x for x in recs.values() if not x["name"].startswith(("N0", "C1", "C2"))]
    out += [("plants at K = 21", sum(pc["families"].values()), 51, 0.5, [(P, "51 plants at K = 19, 20, 21 (12.2 min in all)")]),
            ("plants' minutes at K = 21", sum(x["seconds"] for x in plants) / 60, 12.2, 0.1, [(P, "51 plants at K = 19, 20, 21 (12.2 min in all)")]),
            ("N1 worst error at K = 21", pc["n1_worst"], 3.5e-7, 0.1e-7, [(P, "Padé and G to 3.5×10⁻⁷ at worst")])]
    e = rl["est"]
    rows = {"arg": "| arg crossing | 1.0000004 | 1.0000009 | 1.0000015 |", "ratio": "| ratio | 0.999992 | 0.999988 | 0.999986 |",
            "G": "| G (production κ̄) | 1.0000001 | 1.0000001 | 0.9999995 |", "aitken": "| Aitken, k − 2 … k | 0.9999997 | 0.9999991 | 1.0000009 |"}
    for K, vals in (("21", {"arg": (1.0000004, 1e-7), "ratio": (0.999992, 1e-6), "G": (1.0000001, 1e-7), "aitken": (0.9999997, 1e-7)}),
                    ("20", {"arg": (1.0000009, 1e-7), "ratio": (0.999988, 1e-6), "G": (1.0000001, 1e-7), "aitken": (0.9999991, 1e-7)}),
                    ("19", {"arg": (1.0000015, 1e-7), "ratio": (0.999986, 1e-6), "G": (0.9999995, 1e-7), "aitken": (1.0000009, 1e-7)})):
        for est, (qv, u) in vals.items():
            out.append((f"{est} at K = {K} (section 13.4)", e[K][est], qv, u, [(P, rows[est])]))
    out += [("arg crossing at K = 21 (README)", e["21"]["arg"], 1.0000004, 1e-7, [(R, "The arg crossing falls to 1.0000004")]),
            ("G at K = 21 (README)", e["21"]["G"], 1.0000001, 1e-7, [(R, "the factored series stays at 1.0000001")])]
    rec = recs["N0 scan43J1250"]
    pr = rec["est"]["21"]["pade_central_range"]
    out += [("central Pade range at K = 21, low", pr[0], 0.9999987, 1e-7, [(P, "[3/17]–[16/4]: 0.9999987–1.0000001 (mid 0.9999994)")]),
            ("central Pade range at K = 21, high", pr[1], 1.0000001, 1e-7, [(P, "[3/17]–[16/4]: 0.9999987–1.0000001 (mid 0.9999994)")]),
            ("central Pade mid at K = 21", rec["est"]["21"]["pade_central_mid"], 0.9999994, 1e-7, [(P, "[3/17]–[16/4]: 0.9999987–1.0000001 (mid 0.9999994)")]),
            ("[3/17] below 1 at K = 21, in 1e-6", (1 - pr[0]) * 1e6, 1.3, 0.1, [(P, "**[3/17] is 1.3×10⁻⁶ below 1**"), (R, "([3/17] is 1.3×10⁻⁶ below)")])]
    ag = {int(k): v for k, v in rec["est"]["21"]["arg"].items()}
    out += [("arg crossing at k = 18 (section 13.4)", ag[18], 1.0000024, 1e-7, [(P, "1.0000024, 1.0000015, 1.0000009, 1.0000004 for k = 18–21")]),
            ("shrink of arg_k - 1, 18 to 19 (13.4)", (ag[19] - 1) / (ag[18] - 1), 0.63, 0.01, [(P, "shrank by ×0.63 from k = 18 to 19")]),
            ("shrink of arg_k - 1, 19 to 20 (13.4)", (ag[20] - 1) / (ag[19] - 1), 0.57, 0.01, [(P, "×0.57 from 19 to 20 and ×0.51 from 20 to 21")]),
            ("shrink of arg_k - 1, 20 to 21", (ag[21] - 1) / (ag[20] - 1), 0.51, 0.01, [(P, "×0.57 from 19 to 20 and ×0.51 from 20 to 21")]),
            ("G over 1 at K = 21", (e["21"]["G"] - 1) * 1e7, 0.6, 0.1, [(P, "0.6×10⁻⁷ over it")]),
            ("last two differences of arg_k (13.4)", abs(ag[20] - ag[19]) * 1e6, 0.65, 0.01, [(P, "are 0.65×10⁻⁶, then 0.42×10⁻⁶")]),
            ("last difference of arg_k (13.4)", abs(ag[21] - ag[20]) * 1e6, 0.42, 0.01, [(P, "are 0.65×10⁻⁶, then 0.42×10⁻⁶")])]
    sz = rt["simple-zero law from tau_19, tau_20"]["tau21_rel"]
    out += [("simple-zero law at K = 21, best node", min(sz), 3.2e-6, 0.1e-6, [(P, "misses τ₂₁ by 3.2–6.0×10⁻⁶")]),
            ("simple-zero law at K = 21, worst node", max(sz), 6.0e-6, 0.1e-6, [(P, "misses τ₂₁ by 3.2–6.0×10⁻⁶")])]
    for name, lo, hi, u, sub in (("C20-BP [3/17]", 1.4e-6, 1.5e-6, 0.1e-6, "| 1.4–1.5×10⁻⁶ | 6.4–8.0×10⁻⁵ |"),
                                 ("C20-BP [4/16]", 4.0e-7, 4.2e-7, 0.1e-7, "| 4.0–4.2×10⁻⁷ | 1.9–2.1×10⁻⁵ |"),
                                 ("C20-BP [5/15]", 4.0e-7, 4.1e-7, 0.1e-7, "| 4.0–4.1×10⁻⁷ | 1.8–2.2×10⁻⁵ |"),
                                 ("C20-BP [6/14]", 3.0e-8, 3.3e-8, 0.1e-8, "| 3.0–3.3×10⁻⁸ | 1.5–1.6×10⁻⁶ |"),
                                 ("C20-BP [8/12]", 6.1e-9, 6.4e-9, 0.1e-9, "| 6.1–6.4×10⁻⁹ | 2.7–3.4×10⁻⁷ |"),
                                 ("C20-BP [9/11]", 6.1e-10, 7.6e-10, 0.1e-10, "| 6.1–7.6×10⁻¹⁰ | 2.7–3.7×10⁻⁸ |"),
                                 ("C19-BP [4/15]", 0.8e-6, 1.4e-6, 0.1e-6, "| 0.8–1.4×10⁻⁶ | 1.3–3.7×10⁻⁵ |")):
        v = rt[name]["sigma21_rel"]
        out += [(f"{name} sigma_21 error, best node", min(v), lo, u, [(P, sub)]),
                (f"{name} sigma_21 error, worst node", max(v), hi, u, [(P, sub)])]
    v = rt["C20-BP [7/13]"]["sigma21_rel"]
    out += [("C20-BP [7/13] sigma_21 error, best node", min(v), 0.85e-8, 0.01e-8, [(P, "| 0.85–1.1×10⁻⁸ | 4.6–4.9×10⁻⁷ |")]),
            ("C20-BP [7/13] sigma_21 error, worst node", max(v), 1.1e-8, 0.1e-8, [(P, "| 0.85–1.1×10⁻⁸ | 4.6–4.9×10⁻⁷ |")])]
    RF20 = ("C20-BP [6/14]", "C20-BP [7/13]", "C20-BP [8/12]", "C20-BP [9/11]", "C20-BP [10/10]")
    FAM25 = RF20 + ("C19-BP [6/13]", "C19-BP [7/12]", "C19-BP [8/11]", "C19-BP [9/10]", "C18-BP [6/12]", "C18-BP [7/11]", "C18-BP [8/10]",
                    "C18-BP [9/9]", "C17-BP [6/11]", "C17-BP [7/10]", "C17-BP [8/9]", "C16-BP [6/10]", "C16-BP [7/9]", "C16-BP [8/8]",
                    "C15-BP [6/9]", "C15-BP [7/8]", "C14-BP [5/9]", "C14-BP [6/8]", "C13-BP [5/8]", "C13-BP [6/7]")
    rings = {n: v for n, v in rt.items() if isinstance(v, dict) and v.get("ring") and not v.get("context")}
    both = "All ten rings of the K = 20 generation are rejected under both readings of item 4"
    out += [("C19-BP [4/15] rejected by D-bracket alone at K = 21", int(rt["C19-BP [4/15]"]["extra_detectors"] == ["D-bracket"]), 1, 0.5, []),
            ("K = 20 rings counted", len(rings), 10, 0.5, [(P, both)]),
            ("K = 20 rings rejected under the primary reading", sum(1 for v in rings.values() if not v["survives"]), 10, 0.5, [(P, both)]),
            ("K = 20 rings surviving without D-bracket", sum(1 for v in rings.values() if v["survives_without_bracket"]), 0, 0.5, [(P, both)]),
            ("ring-free C20-BP sums, best sigma_21 prediction", min(min(rt[n]["sigma21_rel"]) for n in RF20), 6e-10, 1e-10,
             [(P, "predicted σ₂₁ to 6×10⁻¹⁰–3×10⁻⁸"), (R, "predicted it to 6×10⁻¹⁰–3×10⁻⁸")]),
            ("ring-free C20-BP sums, worst sigma_21 prediction", max(max(rt[n]["sigma21_rel"]) for n in RF20), 3e-8, 1e-8,
             [(P, "predicted σ₂₁ to 6×10⁻¹⁰–3×10⁻⁸"), (R, "predicted it to 6×10⁻¹⁰–3×10⁻⁸")]),
            ("BP family of 25: rejected by D-bracket alone", sum(1 for n in FAM25 if rt[n]["extra_detectors"] == ["D-bracket"]), 6, 0.5,
             [(P, "rejects six ring-free sums and the context ring")]),
            ("BP family of 25: survivors", sum(1 for n in FAM25 if rt[n]["survives"]), 13, 0.5, [(P, "the other thirteen sums of the family of twenty-five survive")])]
    z = lambda fam, est: cal["21"][fam]["cells"][est]["zero"]
    arc_arg = [(P, "−0.01…+0.02 → 0.999998–1.000002"), (R, "the arg crossing puts it at 0.999998–1.000002")]
    out += [("arc plants, arg, zero low (K = 21)", z("all 28 arc plants", "arg")[0], 0.999998, 1e-6, arc_arg),
            ("arc plants, arg, zero high (K = 21)", z("all 28 arc plants", "arg")[1], 1.000002, 1e-6, arc_arg),
            ("arc plants, arg error low (K = 21)", cal["21"]["all 28 arc plants"]["cells"]["arg"]["lo"] * 1e4, -0.01, 0.01, [(P, "−0.01…+0.02 → 0.999998–1.000002")]),
            ("arc plants, arg error high (K = 21)", cal["21"]["all 28 arc plants"]["cells"]["arg"]["hi"] * 1e4, 0.02, 0.01, [(P, "−0.01…+0.02 → 0.999998–1.000002")]),
            ("BP family (25), arg, zero low", z("BP family (25)", "arg")[0], 0.999999, 1e-6, [(P, "0.00…+0.02 → 0.999999–1.000000")]),
            ("BP family (25), arg, zero high", z("BP family (25)", "arg")[1], 1.000000, 1e-6, [(P, "0.00…+0.02 → 0.999999–1.000000")]),
            ("arc plants, ratio, zero low (K = 21)", z("all 28 arc plants", "ratio")[0], 1.000002, 1e-6, [(P, "−0.35…−0.10 → 1.000002–1.000027")]),
            ("arc plants, ratio, zero high (K = 21)", z("all 28 arc plants", "ratio")[1], 1.000027, 1e-6, [(P, "−0.35…−0.10 → 1.000002–1.000027")]),
            ("arc plants, Pade, zero low (K = 21)", z("all 28 arc plants", "pade")[0], 0.999998, 1e-6, [(P, "0.00…+0.02 → 0.999998–0.999999")]),
            ("arc plants, Pade, zero high (K = 21)", z("all 28 arc plants", "pade")[1], 0.999999, 1e-6, [(P, "0.00…+0.02 → 0.999998–0.999999")]),
            ("BP family (25), Pade, zero low", z("BP family (25)", "pade")[0], 0.999988, 1e-6, [(P, "−0.21…+0.11 → 0.999988–1.000020")]),
            ("BP family (25), Pade, zero high", z("BP family (25)", "pade")[1], 1.000020, 1e-6, [(P, "−0.21…+0.11 → 0.999988–1.000020")]),
            ("BP family (25), G, zero high", z("BP family (25)", "G")[1], 1.000001, 1e-6, [(P, "−0.01…+0.01 → 0.999999–1.000001")])]
    dv = cal["sigma_dev_summary"]
    arc = [dv[f] for f in ("P-ARC wt", "P-ARC-B chord", "P-ARC-B mirror", "P-ARC-B beta2")]
    dev = "by 2.2–3.9% and 3.0–5.6% (worst node)"
    out += [("arc plants' sigma_20 deviation, least (13.6)", min(x["sigma20"][0] for x in arc) * 100, 2.2, 0.1, [(P, dev)]),
            ("arc plants' sigma_20 deviation, most (13.6)", max(x["sigma20"][1] for x in arc) * 100, 3.9, 0.1, [(P, dev)]),
            ("arc plants' sigma_21 deviation, least", min(x["sigma21"][0] for x in arc) * 100, 3.0, 0.1, [(P, dev)]),
            ("arc plants' sigma_21 deviation, most", max(x["sigma21"][1] for x in arc) * 100, 5.6, 0.1, [(P, dev)]),
            ("C-EXP sigma_21 deviation", dv["C-EXP"]["sigma21"][1] * 100, 2.1, 0.1, [(P, "and 2.1%, the REFIT plants' by 1.5–21% and 1.7–27%")]),
            ("REFIT sigma_21 deviation, most", dv["REFIT"]["sigma21"][1] * 100, 27, 1, [(P, "and 2.1%, the REFIT plants' by 1.5–21% and 1.7–27%")])]
    for name, zq, u, pole, nz in (("C21-BP [3/18]", 0.99999997, 1e-8, 1.73, 9), ("C21-BP [4/17]", 0.99999999, 1e-8, 1.74, 8),
                                  ("C21-BP [6/15]", 1.000000009, 1e-9, 1.78, 1), ("C21-BP [7/14]", 1.000000004, 1e-9, 1.80, 1),
                                  ("C21-BP [8/13]", 0.999999998, 1e-9, 1.88, 1), ("C21-BP [9/12]", 1.000000002, 1e-9, 1.83, 1),
                                  ("C21-BP [10/11]", 1.000000002, 1e-9, 1.83, 1)):
        r = rc[name]
        digits = {1e-8: 8, 1e-9: 9}[u]
        out += [(f"{name} zero", r["truth"], zq, u, [(P, f"| {name} | {zq:.{digits}f} |")]),
                (f"{name} largest pole", max(r["max_pole"].values()), pole, 0.01, []),
                (f"{name} zeros in |x| < 12", r["zeros_lt_12"], nz, 0.5, []),
                (f"{name} type rule", int(bool(r["type_rule"])), 1, 0.5, [])]
    out += [("C21-BP [5/16] type rule fails", int(bool(rc["C21-BP [5/16]"]["type_rule"])), 0, 0.5, [(P, "| C21-BP [5/16] | 0.99097 | 12 / 34 / 54 | fails")]),
            ("C21-BP [5/16] zeros in |x| < 7.3", rc["C21-BP [5/16]"]["zeros_lt_7.3"], 12, 0.5, [(P, "| C21-BP [5/16] | 0.99097 | 12 / 34 / 54 | fails")])]
    W = [rc[f"C21-W{i}"]["truth"] for i in (1, 2, 3)]
    A = [rc[f"C21-ARC {k}"] for k in ("arc", "chord", "mirror", "beta2")]
    out += [("C21-W zeros, low", min(W), 0.999925, 1e-6, [(P, "| 0.999925–0.999944 | 5–6 / 19 / – |")]),
            ("C21-W zeros, high", max(W), 0.999944, 1e-6, [(P, "| 0.999925–0.999944 | 5–6 / 19 / – |")]),
            ("C21-ARC zeros, low", min(x["truth"] for x in A), 0.99996, 1e-5, [(P, "| 0.99996–0.99999 | 0–4 / 17–19 / – |")]),
            ("C21-ARC zeros, high", max(x["truth"] for x in A), 0.99999, 1e-5, [(P, "| 0.99996–0.99999 | 0–4 / 17–19 / – |")]),
            ("C21-ARC best omega_t, low", min(float(x["best_wt"]) for x in A), 0.99908, 1e-5, [(P, "best ω_t 0.99908–1.00059")]),
            ("C21-ARC best omega_t, high", max(float(x["best_wt"]) for x in A), 1.00059, 1e-5, [(P, "best ω_t 0.99908–1.00059")]),
            ("C21-ARC L2 floor, low", min(x["L2_floor"] for x in A), 2.0e-3, 0.1e-3, [(P, "L2 floor 2.0–5.2×10⁻³")]),
            ("C21-ARC L2 floor, high", max(x["L2_floor"] for x in A), 5.2e-3, 0.1e-3, [(P, "L2 floor 2.0–5.2×10⁻³")])]
    h = pj["hyp"]
    out += [("projection for a zero at 1 (K = 21)", h["1.0"]["pred21"] - 1, 0.50e-6, 0.01e-6, [(P, "predicts arg₂₁ − 1 = +0.50×10⁻⁶ for ω* = 1")]),
            ("projection for a zero at 0.999997", h["0.999997"]["pred21"] - 1, 0.31e-6, 0.01e-6, [(P, "+0.31×10⁻⁶ for")]),
            ("projection for a zero at 0.999975 (K = 21)", h["0.999975"]["pred21"] - 1, 0.23e-6, 0.01e-6, [(P, "0.999997 and +0.23×10⁻⁶ for 0.999975")]),
            ("real arg_21 - 1", pj["arg"]["21"] - 1, 0.44e-6, 0.01e-6, [(P, "the real value is +0.44×10⁻⁶")]),
            ("miss, zero at 1 (K = 21)", abs(h["1.0"]["miss"]), 0.05e-6, 0.01e-6, [(P, "0.05×10⁻⁶ from the first")]),
            ("miss, zero at 0.999997", abs(h["0.999997"]["miss"]), 0.13e-6, 0.01e-6, [(P, "0.13×10⁻⁶ from the second")]),
            ("miss, zero at 0.999975 (K = 21)", abs(h["0.999975"]["miss"]), 0.21e-6, 0.01e-6, [(P, "and 0.21×10⁻⁶ from the third")]),
            ("model error (K = 21)", pj["model_err"], 2.7e-6, 0.1e-6, [(P, "The model's own error is 2.7×10⁻⁶")]),
            ("back-test, least (K = 21)", min(pj["back_real_max"].values()), 0.4e-6, 0.1e-6, [(P, "0.4–2.7×10⁻⁶ depending on ω*")]),
            ("back-test, most (K = 21)", max(pj["back_real_max"].values()), 2.7e-6, 0.1e-6, [(P, "0.4–2.7×10⁻⁶ depending on ω*")]),
            ("plant misses, low (K = 21)", min(p["miss"] for p in pj["plants"]), -1.1e-6, 0.1e-6, [(P, "−1.1×10⁻⁶…+0.1×10⁻⁶")]),
            ("plant misses, high (K = 21)", max(p["miss"] for p in pj["plants"]), 0.1e-6, 0.1e-6, [(P, "−1.1×10⁻⁶…+0.1×10⁻⁶")]),
            ("trend per order, k = 4-21", pj["trend_4_21"]["per_order"], 0.543, 0.001, [(P, "×0.543 per order (×0.542 over k = 4–20)")]),
            ("trend per order, k = 4-20 (13.8)", pj["trend_4_20"]["per_order"], 0.542, 0.001, [(P, "×0.543 per order (×0.542 over k = 4–20)")]),
            ("trend's arg_21 - 1", pj["trend_4_20"]["at21"], 0.42e-6, 0.01e-6, [(P, "puts arg₂₁ − 1 at 0.42×10⁻⁶")]),
            ("noise shift of arg_21", max(abs(x) for x in pj["noise_shift"]), 1.0e-9, 0.1e-9, [(P, "moves by at most 1.0×10⁻⁹")]),
            ("projection decisive (K = 21)", int(bool(pj["decisive"])), 0, 0.5, [])]
    rf = list(cb["ring_free"].values())
    r20 = json.load(open(os.path.join(d, "planted_checks_k20.json")))["K20 combine"]["range20"]
    r19 = json.load(open(os.path.join(d, "planted_checks_k19.json")))["K19 combine"]["range19"]
    rfs = [(P, "the ring-free completions, 0.999999998–1.000000009"), (R, "0.999999998–1.000000009. Calibrated on the planted functions")]
    out += [("K = 21 hull, low", cb["range21"][0], 0.999998, 1e-6, [(P, "**The hull is 0.999998–1.000002.**")]),
            ("K = 21 hull, high", cb["range21"][1], 1.000002, 1e-6, [(P, "**The hull is 0.999998–1.000002.**")]),
            ("K = 20 hull, low (13.9)", r20[0], 0.999997, 1e-6, [(P, "The K = 21 range lies inside the K = 20 one (0.999997–1.000002)")]),
            ("ring-free completions, low (K = 21)", min(rf), 0.999999998, 1e-9, rfs),
            ("ring-free completions, high (K = 21)", max(rf), 1.000000009, 1e-9, rfs),
            ("ring-free completions counted (K = 21)", len(rf), 5, 0.5, [(P, "C21-BP [6/15], [7/14], [8/13], [9/12], [10/11],")]),
            ("headline, low (K = 21)", cb["headline"][0], 0.999975, 1e-6, [(P, "**0.999975–1.000050, unchanged.**")]),
            ("headline, high (K = 21)", cb["headline"][1], 1.000050, 1e-6, [(P, "**0.999975–1.000050, unchanged.**")]),
            ("headline overlap (K = 21)", int(bool(cb["overlap_k20"])), 1, 0.5, []),
            ("last two orders, low (K = 21)", min(r20[0], cb["range21"][0]), 0.999997, 1e-6, [(P, "the last two orders alone, reported as context by item 7, is 0.999997–1.000002")]),
            ("last two orders, high (K = 21)", max(r20[1], cb["range21"][1]), 1.000002, 1e-6, [(P, "the last two orders alone, reported as context by item 7, is 0.999997–1.000002")]),
            ("K = 19 to 21, low", min(r19[0], r20[0], cb["range21"][0]), 0.999996, 1e-6, [(P, "0.999996–1.000004. An estimator range, not a bound."), (P, "and K = 19–21 would give 0.999996–1.000004.")]),
            ("K = 19 to 21, high", max(r19[1], r20[1], cb["range21"][1]), 1.000004, 1e-6, [(P, "0.999996–1.000004. An estimator range, not a bound."), (P, "and K = 19–21 would give 0.999996–1.000004.")]),
            ("K = 21 hull width", (cb["range21"][1] - cb["range21"][0]) * 1e5, 0.3, 0.1, [(P, "a width of 0.3×10⁻⁵ against 0.5×10⁻⁵ at K = 20")]),
            ("K = 20 hull width (13.10)", (r20[1] - r20[0]) * 1e5, 0.5, 0.1, [(P, "a width of 0.3×10⁻⁵ against 0.5×10⁻⁵ at K = 20")]),
            ("G production at K = 21", cb["G_minima"]["21"]["production"], 1.0000001, 1e-7, [(P, "production 1.0000001 at K = 21 (1.0000001 at K = 20)")]),
            ("G production at K = 20 (13.9)", cb["G_minima"]["20"]["production"], 1.0000001, 1e-7, [(P, "production 1.0000001 at K = 21 (1.0000001 at K = 20)")]),
            ("G minima span at K = 21, low", cb["G_minima"]["21"]["span"][0], 1.0000000, 1e-7, [(P, "factor 5 of the best, 1.0000000–1.0000001 (1.000000–1.000003 at K = 20)")]),
            ("G minima span at K = 21, high", cb["G_minima"]["21"]["span"][1], 1.0000001, 1e-7, [(P, "factor 5 of the best, 1.0000000–1.0000001 (1.000000–1.000003 at K = 20)")]),
            ("G minima span at K = 20, high (13.9)", cb["G_minima"]["20"]["span"][1], 1.000003, 1e-6, [(P, "factor 5 of the best, 1.0000000–1.0000001 (1.000000–1.000003 at K = 20)")]),
            ("G global minimum at K = 21", cb["G_minima"]["21"]["global"], 1.0000001, 1e-7, [(P, "its global minimum 1.0000001 (1.000000)")]),
            ("G global minimum at K = 20 (13.9)", cb["G_minima"]["20"]["global"], 1.000000, 1e-6, [(P, "its global minimum 1.0000001 (1.000000)")])]
    nodes = cv["nodes"]
    conv = [(P, "σ₂₁ is converged to 1.0–1.3×10⁻¹² relative"), (R, "1.0–1.3×10⁻¹² relative at the three ω")]
    out += [("relative err21 at wf 0.99 (verdict)", nodes["0.99"]["err21_rel"], 1.0e-12, 0.1e-12, conv),
            ("relative err21 at wf 1.01 (verdict)", nodes["1.01"]["err21_rel"], 1.3e-12, 0.1e-12, conv),
            ("margins at K = 21, least", min(1e-10 / nodes[w]["err21_rel"] for w in nodes), 79, 1, [(P, "with margins of 79–97 under item 1")]),
            ("margins at K = 21, most", max(1e-10 / nodes[w]["err21_rel"] for w in nodes), 97, 1, [(P, "with margins of 79–97 under item 1")])]
    return out


@check
def k22_stages():
    """notes/PLANTED_SELECTION.md sections 14.2-14.10: the K = 22 stages ("K22 converge" ... "K22 combine" in
    solver/inner_amp/planted_checks_k22.json and the record "N0 scan45J1250" in planted_results_k22.jsonl), with the
    README's twenty-second-order paragraph and the mathematics paper's sentence on sigma_22."""
    d = os.path.join(ROOT, "solver/inner_amp")
    sys.path.insert(0, d)
    import planted_k14 as K14
    sys.path.pop(0)
    import mpmath as mp
    P, R = "notes/PLANTED_SELECTION.md", "README.md"
    c = json.load(open(os.path.join(d, "planted_checks_k22.json")))
    cv, pc, rl, rt, cal, rc, pj, cb = (c[k] for k in ("K22 converge", "K22 plants check", "K22 real", "K22 ring test", "K22 calib",
                                                      "K22 recomplete", "K22 project", "K22 combine"))
    out = [("pilot difference at sigma_22", cv["pilot_d22"], 8.99e-33, 0.01e-33, [(P, "err22 = plateau + 8.99×10⁻³³")]),
           ("pilot difference at sigma_22 (README)", cv["pilot_d22"], 9.0e-33, 0.1e-33, [(R, "with the J = 1500 run 9.0×10⁻³³ away")]),
           ("pilot difference over (a)'s plateau err22", cv["pilot"]["d22_over_err22a"], 0.069, 0.001, [(P, "is 0.069 of (a)'s")])]
    for w, e, r, m, pl in (("0.99", 1.28e-31, 1.38e-12, 73, 1.19e-31), ("1.0", 1.39e-31, 1.53e-12, 65, 1.30e-31), ("1.01", 1.50e-31, 1.70e-12, 59, 1.41e-31)):
        n = cv["nodes"][w]
        cell = f"{e / 1e-31:.2f}×10⁻³¹ ({r / 1e-12:.2f}×10⁻¹², {m})"
        out += [(f"err22 at wf {w}", n["err22"], e, 0.01e-31, [(P, cell)]), (f"relative err22 at wf {w}", n["err22_rel"], r, 0.01e-12, [(P, cell)]),
                (f"margin at wf {w} (K = 22)", 1e-10 / n["err22_rel"], m, 1, [(P, cell)]),
                (f"plateau err22 at wf {w}", n["err22_plateau"], pl, 0.01e-31, [(P, "The plateau errors are 1.19, 1.30 and 1.41×10⁻³¹")]),
                (f"ratio-law second difference at k = 20, wf {w}", cv["ratiolaw_d2"][w][-1], 0.0066, 0.0001, [(P, "| 0.0066 |")]),
                (f"sigma_0..21 bitwise at wf {w}", int(bool(n["ref_bitwise"])), 1, 0.5, [(P, "bitwise equal, 22/22")])]
    lowr = {k: v[0] / v[1] for k, v in cv["pilot"]["low"].items()}
    out += [("pilot (b) sigma_19 over (a)'s plateau error", lowr["19"], 0.013, 0.001, [(P, "0.013, 0.011 and 0.118")]),
            ("pilot (b) sigma_20 over (a)'s plateau error", lowr["20"], 0.011, 0.001, [(P, "0.013, 0.011 and 0.118")]),
            ("pilot (b) sigma_21 over (a)'s plateau error", lowr["21"], 0.118, 0.001, [(P, "0.013, 0.011 and 0.118")])]
    mp.mp.dps = 40
    sg = K14.sigmas(json.load(open(os.path.join(d, "scan45J1250/sigF_w1.0000_K45_J1250_p1280.json"))))
    q = complex(sg[21] / sg[22])
    out += [("sigma_21 / sigma_22 at wf 1.00, real part", q.real, 10.67, 0.01, [(P, "σ₂₁/σ₂₂ = 10.67 − 9.93i")]),
            ("sigma_21 / sigma_22 at wf 1.00, imaginary part", q.imag, -9.93, 0.01, [(P, "σ₂₁/σ₂₂ = 10.67 − 9.93i")])]
    sp = cv["spread"]
    out += [("spread of sigma_22 in wf", sp["22"]["half_range_rel"] * 100, 6.5, 0.1, [(P, "σ₂₂ changes by 6.5% of itself")]),
            ("spread of sigma_20 in wf (14.2)", sp["20"]["half_range_rel"] * 100, 6.3, 0.1, [(P, "(6.3%, 6.4% for σ₂₀, σ₂₁)")]),
            ("spread of sigma_21 in wf (14.2)", sp["21"]["half_range_rel"] * 100, 6.4, 0.1, [(P, "(6.3%, 6.4% for σ₂₀, σ₂₁)")]),
            ("err22 over the wf change", sp["22"]["err_over_d1"], 2.55e-11, 0.01e-11, [(P, "2.55×10⁻¹¹ of that change")]),
            ("err20 over the wf change (14.2)", sp["20"]["err_over_d1"], 1.24e-11, 0.01e-11, [(P, "(1.24×10⁻¹¹ at σ₂₀, 1.73×10⁻¹¹ at σ₂₁)")]),
            ("err21 over the wf change (14.2)", sp["21"]["err_over_d1"], 1.73e-11, 0.01e-11, [(P, "(1.24×10⁻¹¹ at σ₂₀, 1.73×10⁻¹¹ at σ₂₁)")])]
    recs = {x["name"]: x for x in (json.loads(l) for l in open(os.path.join(d, "planted_results_k22.jsonl")) if l.strip())}
    plants = [x for x in recs.values() if not x["name"].startswith(("N0", "C1", "C2"))]
    out += [("plants at K = 22", sum(pc["families"].values()), 51, 0.5, [(P, "51 plants at K = 20, 21, 22 (10.2 min in all)")]),
            ("plants' minutes at K = 22", sum(x["seconds"] for x in plants) / 60, 10.2, 0.1, [(P, "51 plants at K = 20, 21, 22 (10.2 min in all)")]),
            ("plants' reproduction at K = 22, worst (win2's float64 value)", pc["repro_worst"][0], 1.4e-12, 0.1e-12, [(P, "records to 1.4×10⁻¹² at worst")]),
            ("plants' reproduction at K = 22 within its bound", int(pc["repro_worst"][0] <= 1e-9), 1, 0.5, [(P, "not a bound: a rerun on another machine prints another value of that size")]),
            ("N1 worst error at K = 22", pc["n1_worst"], 3.5e-7, 0.1e-7, [(P, "Padé and G to 3.5×10⁻⁷ at worst")])]
    e = rl["est"]
    rows = {"arg": "| arg crossing | 1.0000002 | 1.0000004 | 1.0000009 |", "ratio": "| ratio | 0.999996 | 0.999992 | 0.999988 |",
            "G": "| G (production κ̄) | 1.0000000 | 1.0000001 | 1.0000001 |", "aitken": "| Aitken, k − 2 … k | 1.0000000 | 0.9999997 | 0.9999991 |"}
    for K, vals in (("22", {"arg": (1.0000002, 1e-7), "ratio": (0.999996, 1e-6), "G": (1.0000000, 1e-7), "aitken": (1.0000000, 1e-7)}),
                    ("21", {"arg": (1.0000004, 1e-7), "ratio": (0.999992, 1e-6), "G": (1.0000001, 1e-7), "aitken": (0.9999997, 1e-7)}),
                    ("20", {"arg": (1.0000009, 1e-7), "ratio": (0.999988, 1e-6), "G": (1.0000001, 1e-7), "aitken": (0.9999991, 1e-7)})):
        for est, (qv, u) in vals.items():
            out.append((f"{est} at K = {K} (section 14.4)", e[K][est], qv, u, [(P, rows[est])]))
    rec = recs["N0 scan45J1250"]["est"]["22"]
    pr, vals = rec["pade_central_range"], rec["pade_central_vals"]
    pc_text = [(P, "[3/18]–[17/4]: 0.9999998–1.0000000 (mid 0.9999999)")]
    ag = {int(k): v for k, v in rec["arg"].items()}
    out += [("arg crossing at K = 22 (README)", e["22"]["arg"], 1.0000002, 1e-7, [(R, "The arg crossing falls to 1.0000002")]),
            ("G at K = 22 (README)", e["22"]["G"], 0.99999999, 1e-8, [(R, "the factored series to 0.99999999")]),
            ("G below 1 at K = 22, in 1e-9", (1 - e["22"]["G"]) * 1e9, 7, 1, [(P, "7×10⁻⁹ below 1")]),
            ("central Pade range at K = 22, low", pr[0], 0.9999998, 1e-7, pc_text),
            ("central Pade range at K = 22, high", pr[1], 1.0000000, 1e-7, pc_text),
            ("central Pade mid at K = 22", rec["pade_central_mid"], 0.9999999, 1e-7, pc_text),
            ("[3/18] below 1 at K = 22, in 1e-7", (1 - vals[0]) * 1e7, 2.1, 0.1, [(P, "is 2.1×10⁻⁷ below"), (R, "([3/18] is 2.1×10⁻⁷ below)")]),
            ("[4/17]-[17/4] within 5e-8 of 1 (1 = yes)", float(max(abs(v - 1) for v in vals[1:]) <= 5e-8), 1, 0.5,
             [(P, "lie within 5×10⁻⁸ of 1"), (R, "lie within 5×10⁻⁸ of 1")]),
            ("shrink of arg_k - 1, 20 to 21 (14.4)", (ag[21] - 1) / (ag[20] - 1), 0.51, 0.01, [(P, "shrank by ×0.51 from k = 20 to 21")]),
            ("shrink of arg_k - 1, 21 to 22", (ag[22] - 1) / (ag[21] - 1), 0.52, 0.01, [(P, "×0.52 from 21 to 22")]),
            ("last two differences of arg_k (14.4)", abs(ag[21] - ag[20]) * 1e6, 0.42, 0.01, [(P, "are 0.42×10⁻⁶, then 0.21×10⁻⁶")]),
            ("last difference of arg_k (14.4)", abs(ag[22] - ag[21]) * 1e6, 0.21, 0.01, [(P, "are 0.42×10⁻⁶, then 0.21×10⁻⁶")])]
    sz = rt["simple-zero law from tau_20, tau_21"]["tau22_rel"]
    out += [("simple-zero law at K = 22, best node", min(sz), 3.8e-6, 0.1e-6, [(P, "misses τ₂₂ by 3.8–4.1×10⁻⁶")]),
            ("simple-zero law at K = 22, worst node", max(sz), 4.1e-6, 0.1e-6, [(P, "misses τ₂₂ by 3.8–4.1×10⁻⁶")])]
    for name, lo, hi, u, sub in (("C21-BP [4/17]", 5.0e-7, 6.0e-7, 0.1e-7, "| 5.0–6.0×10⁻⁷ | 1.4×10⁻⁵ |"),
                                 ("C21-BP [6/15]", 2.6e-8, 2.8e-8, 0.1e-8, "| 2.6–2.8×10⁻⁸ | 6.2–8.0×10⁻⁷ |"),
                                 ("C21-BP [8/13]", 4.5e-9, 5.4e-9, 0.1e-9, "| 4.5–5.4×10⁻⁹ | 1.3×10⁻⁷ |"),
                                 ("C21-BP [9/12]", 4.4e-10, 6.6e-10, 0.1e-10, "| 4.4–6.6×10⁻¹⁰ | 1.2–1.9×10⁻⁸ |"),
                                 ("C21-BP [10/11]", 3.5e-10, 8.7e-10, 0.1e-10, "| 3.5–8.7×10⁻¹⁰ | 0.84–2.5×10⁻⁸ |")):
        v = rt[name]["sigma22_rel"]
        out += [(f"{name} sigma_22 error, best node", min(v), lo, u, [(P, sub)]), (f"{name} sigma_22 error, worst node", max(v), hi, u, [(P, sub)])]
    RF21 = ("C21-BP [6/15]", "C21-BP [7/14]", "C21-BP [8/13]", "C21-BP [9/12]", "C21-BP [10/11]")
    FAM30 = RF21 + ("C20-BP [6/14]", "C20-BP [7/13]", "C20-BP [8/12]", "C20-BP [9/11]", "C20-BP [10/10]", "C19-BP [6/13]", "C19-BP [7/12]",
                    "C19-BP [8/11]", "C19-BP [9/10]", "C18-BP [6/12]", "C18-BP [7/11]", "C18-BP [8/10]", "C18-BP [9/9]", "C17-BP [6/11]",
                    "C17-BP [7/10]", "C17-BP [8/9]", "C16-BP [6/10]", "C16-BP [7/9]", "C16-BP [8/8]", "C15-BP [6/9]", "C15-BP [7/8]",
                    "C14-BP [5/9]", "C14-BP [6/8]", "C13-BP [5/8]", "C13-BP [6/7]")
    rings = {n: v for n, v in rt.items() if isinstance(v, dict) and v.get("ring") and n != "C21-BP [5/16]"}
    both = "All nine rings of the K = 21 generation are rejected under both readings of item 4"
    rfp = [(P, "predicted σ₂₂ to 3.5×10⁻¹⁰–2.8×10⁻⁸"), (R, "predicted it to 3.5×10⁻¹⁰–2.8×10⁻⁸")]
    out += [("K = 21 rings counted", len(rings), 9, 0.5, [(P, both), (R, "All nine rings built from σ₀…σ₂₁ are")]),
            ("K = 21 rings rejected under the primary reading", sum(1 for v in rings.values() if not v["survives"]), 9, 0.5, [(P, both)]),
            ("K = 21 rings surviving without D-bracket", sum(1 for v in rings.values() if v["survives_without_bracket"]), 0, 0.5, [(P, both)]),
            ("C21-BP [5/16] rejected under both readings", int(not rt["C21-BP [5/16]"]["survives"] and not rt["C21-BP [5/16]"]["survives_without_bracket"]), 1, 0.5, []),
            ("rings' smallest sigma_22 misprediction", min(min(v["sigma22_rel"]) for v in rings.values()), 5e-7, 1e-7, [(R, "they mispredict σ₂₂ by 5×10⁻⁷–10⁻²")]),
            ("ring-free C21-BP sums, best sigma_22 prediction", min(min(rt[n]["sigma22_rel"]) for n in RF21), 3.5e-10, 0.1e-10, rfp),
            ("ring-free C21-BP sums, worst sigma_22 prediction", max(max(rt[n]["sigma22_rel"]) for n in RF21), 2.8e-8, 0.1e-8, rfp),
            ("BP family of 30: rejected by D-bracket alone", sum(1 for n in FAM30 if rt[n]["extra_detectors"] == ["D-bracket"]), 4, 0.5,
             [(P, "rejects four ring-free sums of the family of thirty")]),
            ("BP family of 30: survivors", sum(1 for n in FAM30 if rt[n]["survives"]), 21, 0.5, [(P, "the other twenty-one survive")])]
    z = lambda fam, est: cal["22"][fam]["cells"][est]["zero"]  # noqa: E731
    err6 = lambda fam, est, k: cal["22"][fam]["cells"][est][k] * 1e6  # noqa: E731
    arc_arg = [(P, "+0.1…+1.4 → 0.9999988–1.0000002"), (R, "the arg crossing puts it at 0.9999988–1.0000002")]
    out += [("arc plants, arg, zero low (K = 22)", z("all 28 arc plants", "arg")[0], 0.9999988, 1e-7, arc_arg),
            ("arc plants, arg, zero high (K = 22)", z("all 28 arc plants", "arg")[1], 1.0000002, 1e-7, arc_arg),
            ("arc plants, arg error low (K = 22)", err6("all 28 arc plants", "arg", "lo"), 0.1, 0.1, arc_arg[:1]),
            ("arc plants, arg error high (K = 22)", err6("all 28 arc plants", "arg", "hi"), 1.4, 0.1, arc_arg[:1]),
            ("BP family (30), arg, zero low", z("BP family (30)", "arg")[0], 0.9999995, 1e-7, [(P, "−0.1…+0.8 → 0.9999995–1.0000004")]),
            ("BP family (30), arg, zero high", z("BP family (30)", "arg")[1], 1.0000004, 1e-7, [(P, "−0.1…+0.8 → 0.9999995–1.0000004")]),
            ("arc plants, ratio, zero low (K = 22)", z("all 28 arc plants", "ratio")[0], 0.9999657, 1e-7, [(P, "−12.4…+30.1 → 0.9999657–1.0000081")]),
            ("arc plants, ratio, zero high (K = 22)", z("all 28 arc plants", "ratio")[1], 1.0000081, 1e-7, [(P, "−12.4…+30.1 → 0.9999657–1.0000081")]),
            ("arc plants, Pade, zero high (K = 22)", z("all 28 arc plants", "pade")[1], 1.0000010, 1e-7, [(P, "−1.1…+0.6 → 0.9999993–1.0000010")]),
            ("BP family (30), Pade, zero high", z("BP family (30)", "pade")[1], 1.0000050, 1e-7, [(P, "−5.1…+6.6 → 0.9999933–1.0000050")])]
    dv = cal["sigma_dev_summary"]
    arc = [dv[f] for f in ("P-ARC wt", "P-ARC-B chord", "P-ARC-B mirror", "P-ARC-B beta2")]
    dev = [(P, "by 3.0–5.6% and 4.0–7.9% (worst node)")]
    out += [("arc plants' sigma_21 deviation, least (14.6)", min(x["sigma21"][0] for x in arc) * 100, 3.0, 0.1, dev),
            ("arc plants' sigma_21 deviation, most (14.6)", max(x["sigma21"][1] for x in arc) * 100, 5.6, 0.1, dev),
            ("arc plants' sigma_22 deviation, least", min(x["sigma22"][0] for x in arc) * 100, 4.0, 0.1, dev),
            ("arc plants' sigma_22 deviation, most", max(x["sigma22"][1] for x in arc) * 100, 7.9, 0.1, dev),
            ("C-EXP sigma_22 deviation", dv["C-EXP"]["sigma22"][1] * 100, 3.5, 0.1, [(P, "C-EXP's by 2.1% and")]),
            ("REFIT sigma_22 deviation, most", dv["REFIT"]["sigma22"][1] * 100, 33, 1, [(P, "the REFIT plants' by 1.7–27% and 2.0–33%")])]
    for name, zq, u, pole, nz in (("C22-BP [3/19]", 1.000000007, 1e-9, 1.74, 9), ("C22-BP [4/18]", 0.999999986, 1e-9, 1.80, 7),
                                  ("C22-BP [5/17]", 1.000000023, 1e-9, 1.84, 4), ("C22-BP [6/16]", 1.0000000044, 1e-10, 1.79, 1),
                                  ("C22-BP [7/15]", 1.0000000046, 1e-10, 1.86, 1), ("C22-BP [8/14]", 1.0000000019, 1e-10, 1.82, 1),
                                  ("C22-BP [9/13]", 1.0000000029, 1e-10, 1.84, 1), ("C22-BP [10/12]", 1.0000000031, 1e-10, 1.84, 1),
                                  ("C22-BP [11/11]", 1.0000000031, 1e-10, 1.84, 1)):
        r = rc[name]
        digits = {1e-9: 9, 1e-10: 10}[u]
        out += [(f"{name} zero", r["truth"], zq, u, [(P, f"| {name} | {zq:.{digits}f} |")]),
                (f"{name} largest pole", max(r["max_pole"].values()), pole, 0.01, [(P, f"| {name} | {zq:.{digits}f} | 0 / {nz} /")]),
                (f"{name} zeros in |x| < 12", r["zeros_lt_12"], nz, 0.5, [(P, f"| {name} | {zq:.{digits}f} | 0 / {nz} /")]),
                (f"{name} type rule", int(bool(r["type_rule"])), 1, 0.5, [])]
    W = [rc[f"C22-W{i}"]["truth"] for i in (1, 2, 3)]
    A = [rc[f"C22-ARC {k}"] for k in ("arc", "chord", "mirror", "beta2")]
    out += [("C22-W zeros, low", min(W), 0.999949, 1e-6, [(P, "| 0.999949–0.999963 | 3–5 / 20 / – |")]),
            ("C22-W zeros, high", max(W), 0.999963, 1e-6, [(P, "| 0.999949–0.999963 | 3–5 / 20 / – |")]),
            ("C22-ARC zeros, low", min(x["truth"] for x in A), 0.999976, 1e-6, [(P, "| 0.999976–0.999991 | 0–3 / 17–20 / – |")]),
            ("C22-ARC zeros, high", max(x["truth"] for x in A), 0.999991, 1e-6, [(P, "| 0.999976–0.999991 | 0–3 / 17–20 / – |")]),
            ("C22-ARC best omega_t, low", min(float(x["best_wt"]) for x in A), 0.99847, 1e-5, [(P, "best ω_t 0.99847–1.00095")]),
            ("C22-ARC best omega_t, high", max(float(x["best_wt"]) for x in A), 1.00095, 1e-5, [(P, "best ω_t 0.99847–1.00095")]),
            ("C22-ARC L2 floor, low", min(x["L2_floor"] for x in A), 2.6e-3, 0.1e-3, [(P, "L2 floor 2.6–7.6×10⁻³")]),
            ("C22-ARC L2 floor, high", max(x["L2_floor"] for x in A), 7.6e-3, 0.1e-3, [(P, "L2 floor 2.6–7.6×10⁻³")])]
    h = pj["hyp"]
    out += [("projection for a zero at 1 (K = 22)", (h["1.0"]["pred22"] - 1) * 1e7, 2.27, 0.01, [(P, "predicts arg₂₂ − 1 = +2.27×10⁻⁷ for ω* = 1")]),
            ("projection for a zero at 0.999998", (h["0.999998"]["pred22"] - 1) * 1e7, 0.82, 0.01, [(P, "+0.82×10⁻⁷ for 0.999998")]),
            ("projection for a zero at 0.999975 (K = 22)", (h["0.999975"]["pred22"] - 1) * 1e7, 0.27, 0.01, [(P, "+0.27×10⁻⁷ for 0.999975")]),
            ("real arg_22 - 1", (pj["arg"]["22"] - 1) * 1e7, 2.30, 0.01, [(P, "the real value is +2.30×10⁻⁷")]),
            ("miss, zero at 1 (K = 22)", abs(h["1.0"]["miss"]) * 1e9, 2.5, 0.1, [(P, "2.5×10⁻⁹")]),
            ("miss, zero at 0.999998", abs(h["0.999998"]["miss"]) * 1e7, 1.47, 0.01, [(P, "1.47×10⁻⁷ from the second")]),
            ("miss, zero at 0.999975 (K = 22)", abs(h["0.999975"]["miss"]) * 1e7, 2.03, 0.01, [(P, "2.03×10⁻⁷ from the third")]),
            ("model error (K = 22)", pj["model_err"], 3.9e-6, 0.1e-6, [(P, "The model's own error is 3.9×10⁻⁶")]),
            ("back-test, least (K = 22)", min(pj["back_real_max"].values()), 0.25e-6, 0.01e-6, [(P, "0.25–1.1×10⁻⁶ depending on ω*")]),
            ("back-test, most (K = 22)", max(pj["back_real_max"].values()), 1.1e-6, 0.1e-6, [(P, "0.25–1.1×10⁻⁶ depending on ω*")]),
            ("plant misses, low (K = 22)", min(p["miss"] for p in pj["plants"]), -3.9e-6, 0.1e-6, [(P, "−3.9×10⁻⁶…+0.4×10⁻⁶")]),
            ("plant misses, high (K = 22)", max(p["miss"] for p in pj["plants"]), 0.4e-6, 0.1e-6, [(P, "−3.9×10⁻⁶…+0.4×10⁻⁶")]),
            ("three times the model error", 3 * pj["model_err"], 1.2e-5, 0.1e-5, [(P, "three times that, 1.2×10⁻⁵")]),
            ("ratio of the two misses", abs(h["0.999998"]["miss"]) / abs(h["1.0"]["miss"]), 58, 1, [(P, "ω* = 1 is 58 times")]),
            ("model error over the second miss", pj["model_err"] / abs(h["0.999998"]["miss"]), 26, 1, [(P, "is 26 times the second")]),
            ("trend per order, k = 4-22", pj["trend_4_22"]["per_order"], 0.543, 0.001, [(P, "falls ×0.543 per\norder") if False else (P, "×0.543 per")]),
            ("trend's arg_22 - 1", pj["trend_4_21"]["at22"] * 1e7, 2.29, 0.01, [(P, "put arg₂₂ − 1 at 2.29×10⁻⁷")]),
            ("trend's distance from arg_22", (pj["arg"]["22"] - 1 - pj["trend_4_21"]["at22"]) * 1e9, 0.7, 0.1, [(P, "0.7×10⁻⁹ from where it is")]),
            ("noise shift of arg_22", max(abs(x) for x in pj["noise_shift"]), 1.2e-9, 0.1e-9, [(P, "moves by at most 1.2×10⁻⁹")]),
            ("projection decisive (K = 22)", int(bool(pj["decisive"])), 0, 0.5, [])]
    rf = list(cb["ring_free"].values())
    r21 = json.load(open(os.path.join(d, "planted_checks_k21.json")))["K21 combine"]["range21"]
    r20 = json.load(open(os.path.join(d, "planted_checks_k20.json")))["K20 combine"]["range20"]
    rfs = [(P, "the ring-free completions, 1.0000000019–1.0000000046"), (R, "1.0000000019–1.0000000046. Calibrated on the planted")]
    out += [("K = 22 hull, low", cb["range22"][0], 0.9999988, 1e-7, [(P, "  0.9999988–1.0000004.**")]),
            ("K = 22 hull, high", cb["range22"][1], 1.0000004, 1e-7, [(P, "  0.9999988–1.0000004.**")]),
            ("K = 22 arc range, low", cb["arc"][0], 0.9999988, 1e-7, [(P, "over the arc plants, 0.9999988–1.0000002")]),
            ("K = 22 BP range, high", cb["bp"][1], 1.0000004, 1e-7, [(P, "thirty, 0.9999995–1.0000004")]),
            ("K = 21 hull at seven digits, low", r21[0], 0.9999984, 1e-7, [(P, "inside the K = 21 one (0.9999984–1.0000016)")]),
            ("K = 21 hull at seven digits, high", r21[1], 1.0000016, 1e-7, [(P, "inside the K = 21 one (0.9999984–1.0000016)")]),
            ("ring-free completions, low (K = 22)", min(rf), 1.0000000019, 1e-10, rfs),
            ("ring-free completions, high (K = 22)", max(rf), 1.0000000046, 1e-10, rfs),
            ("ring-free completions counted (K = 22)", len(rf), 6, 0.5, [(P, "C22-BP [6/16], [7/15], [8/14], [9/13], [10/12], [11/11],")]),
            ("headline, low (K = 22)", cb["headline"][0], 0.999975, 1e-6, [(P, "**0.999975–1.000050, unchanged.**")]),
            ("headline, high (K = 22)", cb["headline"][1], 1.000050, 1e-6, [(P, "**0.999975–1.000050, unchanged.**")]),
            ("headline overlap (K = 22)", int(bool(cb["overlap_k21"])), 1, 0.5, []),
            ("K = 20 to 22, low", min(r20[0], r21[0], cb["range22"][0]), 0.9999971, 1e-7, [(P, "would give 0.9999971–1.0000017")]),
            ("K = 20 to 22, high", max(r20[1], r21[1], cb["range22"][1]), 1.0000017, 1e-7, [(P, "would give 0.9999971–1.0000017")]),
            ("K = 22 hull width", (cb["range22"][1] - cb["range22"][0]) * 1e6, 1.6, 0.1, [(P, "a width of 1.6×10⁻⁶ against")]),
            ("K = 21 hull width (14.10)", (r21[1] - r21[0]) * 1e6, 3.2, 0.1, [(P, "3.2×10⁻⁶ at K = 21")]),
            ("G production at K = 22", cb["G_minima"]["22"]["production"], 0.99999999, 1e-8, [(P, "production 0.99999999 at K = 22")]),
            ("G production at K = 21 (14.9)", cb["G_minima"]["21"]["production"], 1.00000006, 1e-8, [(P, "(1.00000006 at K = 21)")]),
            ("G minima span at K = 22, low", cb["G_minima"]["22"]["span"][0], 0.99999990, 1e-8, [(P, "0.99999990–1.00000000 (0.99999997–1.00000007 at K = 21)")]),
            ("G minima span at K = 22, high", cb["G_minima"]["22"]["span"][1], 1.00000000, 1e-8, [(P, "0.99999990–1.00000000 (0.99999997–1.00000007 at K = 21)")]),
            ("G minima span at K = 21, low (14.9)", cb["G_minima"]["21"]["span"][0], 0.99999997, 1e-8, [(P, "0.99999990–1.00000000 (0.99999997–1.00000007 at K = 21)")]),
            ("G minima span at K = 21, high (14.9)", cb["G_minima"]["21"]["span"][1], 1.00000007, 1e-8, [(P, "0.99999990–1.00000000 (0.99999997–1.00000007 at K = 21)")]),
            ("G global minimum at K = 22", cb["G_minima"]["22"]["global"], 0.99999990, 1e-8, [(P, "its global minimum 0.99999990")])]
    nodes = cv["nodes"]
    conv = [(P, "σ₂₂ is converged to 1.4–1.7×10⁻¹² relative"), (R, "1.4–1.7×10⁻¹² relative at the three ω")]
    out += [("relative err22 at wf 0.99 (verdict)", nodes["0.99"]["err22_rel"], 1.4e-12, 0.1e-12, conv),
            ("relative err22 at wf 1.01 (verdict)", nodes["1.01"]["err22_rel"], 1.7e-12, 0.1e-12, conv),
            ("margins at K = 22, least", min(1e-10 / nodes[w]["err22_rel"] for w in nodes), 59, 1, [(P, "with margins of 59–73 under item 1")]),
            ("margins at K = 22, most", max(1e-10 / nodes[w]["err22_rel"] for w in nodes), 73, 1, [(P, "with margins of 59–73 under item 1")])]
    return out


@check
def p5_sigma22():
    """proof/P5_scope.md item 3: sigma_22 at the nodes against the type bound (solver/proof/logs/entire_cert_K22.log,
    from `entire_cert.py 22 --scan ../inner_amp/scan45J1250`), |sigma_22| and its fit errors from sigma_err_fit.py on the
    K 45 files (a1 from the 960-bit scan39J1000 files; notes/PLANTED_SELECTION.md section 14.0's stage-1 reading), the
    k <= 12 calibration's ratio at k = 22, the K = 22 recalibration and its prediction for sigma_23."""
    import re
    P, Q, N = "proof/P5_scope.md", "notes/PROOF_QUEUE.md", "notes/PLANTED_SELECTION.md"
    d = os.path.join(ROOT, "solver/inner_amp")
    sys.path.insert(0, d)
    import sigma_err_fit as SF
    sys.path.pop(0)
    L = open(os.path.join(ROOT, "solver/proof/logs/entire_cert_K22.log")).read()
    node = {m.group(1): (float(m.group(2)), float(m.group(3)))
            for m in re.finditer(r"wf (\S+): k <= 21 \(.*?\): ([0-9.]+); k <= 12 \(.*?\): ([0-9.]+)", L)}
    cal = re.search(r"\|sigma_k\| Gamma\(k \+ ([0-9.]+)\) / ([0-9.]+)\^k for k = 4\.\.22:.*C = max = ([0-9.]+)", L)
    pred = re.search(r"k 23: ([0-9.e+-]+),", L)
    rel = {}
    for w in ("0.9900", "1.0000", "1.0100"):
        a = json.load(open(os.path.join(d, f"scan45J1250/sigF_w{w}_K45_J1250_p1280.json")))
        p = json.load(open(os.path.join(d, f"scan39J1000/sigF_w{w}_K39_J1000_p960.json")))
        r = SF.recompute(a, SF.a1_of(p))
        rel[w] = (float(abs(r[22][1])), r[22][2])
    sa, ea = rel["1.0000"]
    k12 = "1.050, 1.027, 1.003 at wf 0.99, 1.00, 1.01"
    cs = "(a = 1.7609, b = 4.81, C = 86.8)"
    both = "0.898 and 0.894 of each node's own K = 21 bound"
    return [("|sigma_22| at wf 1.00", sa, 9.08e-20, 0.01e-20, [(P, "|σ₂₂| = 9.08×10⁻²⁰")]),
            ("err22 of (a)", ea, 1.297e-31, 0.001e-31, [(N, "err22 = 1.297×10⁻³¹ = 1.43×10⁻¹²")]),
            ("err22 of (a), relative", ea / sa, 1.43e-12, 0.01e-12,
             [(N, "err22 = 1.297×10⁻³¹ = 1.43×10⁻¹²"), (P, "1.43×10⁻¹² of |σ₂₂|")]),
            ("err22 margin under 1e-10", 1e-10 / (ea / sa), 70, 1, [(N, "a margin of 70")]),
            ("err22 at wf 0.99, relative", rel["0.9900"][1] / rel["0.9900"][0], 1.28e-12, 0.01e-12, [(N, "1.28×10⁻¹² (wf 0.99)")]),
            ("err22 at wf 1.01, relative", rel["1.0100"][1] / rel["1.0100"][0], 1.59e-12, 0.01e-12, [(N, "1.59×10⁻¹² (wf 1.01)")]),
            ("sigma_22 over the K = 21 bound at wf 1.00", node["1.0"][0], 0.896, 0.001, [(P, "0.896 of the K = 21 bound")]),
            ("sigma_22 over the K = 21 bound at wf 0.99", node["0.99"][0], 0.898, 0.001, [(P, both)]),
            ("sigma_22 over the K = 21 bound at wf 1.01", node["1.01"][0], 0.894, 0.001, [(P, both)]),
            ("k <= 12 calibration's ratio at k = 22, wf 0.99", node["0.99"][1], 1.050, 0.001,
             [(P, k12), (Q, "1.050, 1.027, 1.003: above 1 at all three nodes")]),
            ("k <= 12 calibration's ratio at k = 22, wf 1.00", node["1.0"][1], 1.027, 0.001, [(P, k12)]),
            ("k <= 12 calibration's ratio at k = 22, wf 1.01", node["1.01"][1], 1.003, 0.001, [(P, k12)]),
            ("K = 22 calibration a", float(cal.group(2)), 1.7609, 0.0001, [(P, cs)]),
            ("K = 22 calibration b", float(cal.group(1)), 4.81, 0.01, [(P, cs)]),
            ("K = 22 calibration C", float(cal.group(3)), 86.8, 0.1, [(P, cs)]),
            ("predicted bound on sigma_23", float(pred.group(1)), 6.74e-21, 0.01e-21, [(P, "|σ₂₃| ≤ 6.74×10⁻²¹")])]

@check
def p5_sigma21():
    """proof/P5_scope.md item 3: sigma_21 at the nodes against the type bound (solver/proof/logs/entire_cert_K21.log,
    from `entire_cert.py 21 --scan ../inner_amp/scan43J1250`), the k <= 12 calibration's ratio at k = 21, the K = 21
    recalibration and its prediction for sigma_22."""
    import re
    P, Q = "proof/P5_scope.md", "notes/PROOF_QUEUE.md"
    L = open(os.path.join(ROOT, "solver/proof/logs/entire_cert_K21.log")).read()
    node = {m.group(1): (float(m.group(2)), float(m.group(3)))
            for m in re.finditer(r"wf (\S+): k <= 20 \(.*?\): ([0-9.]+); k <= 12 \(.*?\): ([0-9.]+)", L)}
    cal = re.search(r"\|sigma_k\| Gamma\(k \+ ([0-9.]+)\) / ([0-9.]+)\^k for k = 4\.\.21:.*C = max = ([0-9.]+)", L)
    pred = re.search(r"k 22: ([0-9.e+-]+),", L)
    k12 = "1.016, 0.996, 0.975 at wf 0.99, 1.00, 1.01"
    cs = "(a = 1.7497, b = 4.72, C = 73.1)"
    return [("sigma_21 over the K = 20 bound at wf 0.99", node["0.99"][0], 0.901, 0.001, [(P, "0.901 and 0.896 of each node's own K = 20 bound")]),
            ("sigma_21 over the K = 20 bound at wf 1.01", node["1.01"][0], 0.896, 0.001, [(P, "0.901 and 0.896 of each node's own K = 20 bound")]),
            ("k <= 12 calibration's ratio at k = 21, wf 0.99", node["0.99"][1], 1.016, 0.001, [(P, k12), (Q, "1.016 at the 0.99 node at k = 21")]),
            ("k <= 12 calibration's ratio at k = 21, wf 1.00", node["1.0"][1], 0.996, 0.001, [(P, k12)]),
            ("k <= 12 calibration's ratio at k = 21, wf 1.01", node["1.01"][1], 0.975, 0.001, [(P, k12)]),
            ("K = 21 calibration a", float(cal.group(2)), 1.7497, 0.0001, [(P, cs)]),
            ("K = 21 calibration b", float(cal.group(1)), 4.72, 0.01, [(P, cs)]),
            ("K = 21 calibration C", float(cal.group(3)), 73.1, 0.1, [(P, cs)]),
            ("predicted bound on sigma_22", float(pred.group(1)), 1.01e-19, 0.01e-19, [(P, "|σ₂₂| ≤ 1.01×10⁻¹⁹")])]

@check
def p5_sigma20():
    """proof/P5_scope.md item 3: sigma_20 against the type bound (solver/proof/logs/entire_cert_K20.log, from
    `entire_cert.py 20 --scan ../inner_amp/scan41J1250`), and its fit error from sigma_err_fit.py (section 12.0's gate)."""
    import re
    P = "proof/P5_scope.md"
    L = open(os.path.join(ROOT, "solver/proof/logs/entire_cert_K20.log")).read()
    node = {m.group(1): (float(m.group(2)), float(m.group(3)))
            for m in re.finditer(r"wf (\S+): k <= 19 \(.*?\): ([0-9.]+); k <= 12 \(.*?\): ([0-9.]+)", L)}
    cal = re.search(r"\|sigma_k\| Gamma\(k \+ ([0-9.]+)\) / ([0-9.]+)\^k for k = 4\.\.20:.*C = max = ([0-9.]+)", L)
    pred = re.search(r"k 21: ([0-9.e+-]+),", L)
    d = os.path.join(ROOT, "solver/inner_amp")
    sys.path.insert(0, d)
    import sigma_err_fit as SF
    sys.path.pop(0)
    a = json.load(open(os.path.join(d, "scan41J1250/sigF_w1.0000_K41_J1250_p1280.json")))
    p = json.load(open(os.path.join(d, "scan39J1000/sigF_w1.0000_K39_J1000_p960.json")))
    r = SF.recompute(a, SF.a1_of(p))
    s20, e20 = float(abs(r[20][1])), r[20][2]
    k12 = "0.988, 0.971, 0.953 at wf 0.99, 1.00, 1.01"
    cs = "(a = 1.7386, b = 4.63, C = 62.0)"
    return [("sigma_20 over the K = 19 bound at wf 1.00", node["1.0"][0], 0.901, 0.001, [(P, "0.901 of the K = 19 bound")]),
            ("sigma_20 over the K = 19 bound at wf 0.99", node["0.99"][0], 0.905, 0.001, [(P, "0.905 and 0.896 of each node's own K = 19 bound")]),
            ("sigma_20 over the K = 19 bound at wf 1.01", node["1.01"][0], 0.896, 0.001, [(P, "0.905 and 0.896 of each node's own K = 19 bound")]),
            ("k <= 12 calibration's ratio at k = 20, wf 0.99", node["0.99"][1], 0.988, 0.001, [(P, k12)]),
            ("k <= 12 calibration's ratio at k = 20, wf 1.00", node["1.0"][1], 0.971, 0.001, [(P, k12)]),
            ("k <= 12 calibration's ratio at k = 20, wf 1.01", node["1.01"][1], 0.953, 0.001, [(P, k12)]),
            ("K = 20 calibration a", float(cal.group(2)), 1.7386, 0.0001, [(P, cs)]),
            ("K = 20 calibration b", float(cal.group(1)), 4.63, 0.01, [(P, cs)]),
            ("K = 20 calibration C", float(cal.group(3)), 62.0, 0.1, [(P, cs)]),
            ("predicted bound on sigma_21", float(pred.group(1)), 1.47e-18, 0.01e-18, [(P, "|σ₂₁| ≤ 1.47×10⁻¹⁸")]),
            ("|sigma_20| at wf 1.00", s20, 1.86e-17, 0.01e-17, [(P, "|σ₂₀| = 1.86×10⁻¹⁷ at ω∞")]),
            ("sigma_20 fit error at wf 1.00, relative", e20 / s20, 7.2e-13, 0.1e-13, [(P, "7.2×10⁻¹³ of |σ₂₀|")])]


@check
def k19_converge_nodes():
    """notes/PLANTED_SELECTION.md sections 11.1 and 11.2: the converge stage under the second amendment ("K19 converge" in
    solver/inner_amp/planted_checks_k19.json), the 960-bit plateau errors of the (a') run, the sigma_0..18 relative
    differences (scan41J1250 against scan39J1000), the node runs' minutes, and the plants stage's checks and records."""
    d = os.path.join(ROOT, "solver/inner_amp")
    sys.path.insert(0, d)
    import planted_k14 as K14
    sys.path.pop(0)
    import mpmath as mp
    P = "notes/PLANTED_SELECTION.md"
    c = json.load(open(os.path.join(d, "planted_checks_k19.json")))
    n, a = c["K19 converge"], c["K19 converge under (a')"]
    out = [("J 1500 pilot difference at sigma_19", n["pilot_j1500_d19"], 1.57e-30, 0.01e-30, [(P, "err19 = plateau + 1.57×10⁻³⁰")])]
    for w, e, r, m, pl, p9, q in (("0.99", 1.16e-28, 4.49e-13, 223, 1.14e-28, 2.07e-26, 181), ("1.0", 1.26e-28, 5.01e-13, 199, 1.25e-28, 2.79e-27, 22),
                                  ("1.01", 1.38e-28, 5.60e-13, 179, 1.36e-28, 1.20e-27, 9)):
        x, y = n["nodes"][w], a["nodes"][w]
        cell = f"{e / 1e-28:.2f}×10⁻²⁸ ({r / 1e-13:.2f}×10⁻¹³, {m})"
        out += [(f"err19 at wf {w} under (a'')", x["err19"], e, 0.01e-28, [(P, cell)]),
                (f"relative err19 at wf {w} under (a'')", x["err19_rel"], r, 0.01e-13, [(P, cell)]),
                (f"margin at wf {w} under (a'')", 1e-10 / x["err19_rel"], m, 1, [(P, cell)]),
                (f"1280-bit plateau error at wf {w}", x["err19_plateau"], pl, 0.01e-28, [(P, "1.14, 1.25 and 1.36×10⁻²⁸")]),
                (f"960-bit plateau error at wf {w}", y["err19_plateau"], p9, 0.01 * p9 / float(f"{p9:.2e}".split("e")[0]) if False else 0.01e-26 if w == "0.99" else 0.01e-27,
                 [(P, "2.07×10⁻²⁶, 2.79×10⁻²⁷ and 1.20×10⁻²⁷")]),
                (f"960 over 1280 plateau error at wf {w}", y["err19_plateau"] / x["err19_plateau"], q, 1, [(P, "(181, 22 and 9 times larger)")])]
    for w, v in (("0.99", 0.0079), ("1.0", 0.0078), ("1.01", 0.0078)):
        out.append((f"ratio-law second difference at k = 17, wf {w}", n["ratiolaw_d2"][w][-1], v, 0.0001, [(P, f"| {v:.4f} |")]))
    sp = n["spread"]
    out += [("spread of sigma_19 in wf", sp["19"]["half_range_rel"] * 100, 6.2, 0.1, [(P, "σ₁₉ changes by 6.2% of itself")]),
            ("spread of sigma_17 in wf", sp["17"]["half_range_rel"] * 100, 6.0, 0.1, [(P, "(6.0%, 6.1% for σ₁₇, σ₁₈)")]),
            ("spread of sigma_18 in wf", sp["18"]["half_range_rel"] * 100, 6.1, 0.1, [(P, "(6.0%, 6.1% for σ₁₇, σ₁₈)")]),
            ("err19 over the wf change", sp["19"]["err_over_d1"], 8.78e-12, 0.01e-12, [(P, "8.78×10⁻¹² of that change")]),
            ("err17 over the wf change", sp["17"]["err_over_d1"], 3.65e-12, 0.01e-12, [(P, "(3.65×10⁻¹² at σ₁₇, 5.96×10⁻¹² at σ₁₈)")]),
            ("err18 over the wf change", sp["18"]["err_over_d1"], 5.96e-12, 0.01e-12, [(P, "(3.65×10⁻¹² at σ₁₇, 5.96×10⁻¹² at σ₁₈)")])]
    mp.mp.dps = 50
    p960, nd = K14.raw_scan(os.path.join(d, "scan39J1000"), "*_p960.json"), K14.raw_scan(os.path.join(d, "scan41J1250"), "*.json")
    mx = max(float(abs(K14.sigmas(nd[w])[k] - K14.sigmas(p960[w])[k]) / abs(K14.sigmas(p960[w])[k])) for w in p960 for k in range(1, 19))
    out.append(("largest relative sigma_0..18 difference, 1280 against 960 bits", mx, 1.7e-13, 0.1e-13, [(P, "at most 1.7×10⁻¹³ of")]))
    for w in ("0.9900", "1.0100"):
        f = json.load(open(os.path.join(d, f"scan41J1250/sigF_w{w}_K41_J1250_p1280.json")))
        out.append((f"node run minutes at wf {w}", f["seconds"] / 60, 1460, 1, [(P, "took 1460 min each")]))
    pc = c["K19 plants check"]
    recs = [json.loads(l) for l in open(os.path.join(d, "planted_results_k19.jsonl")) if l.strip()]
    pl = [r for r in recs if not r["name"].startswith(("N0", "C13", "C14", "C15", "C16", "C17", "C18", "C19"))]
    out += [("plants at K = 19", sum(pc["families"].values()), 51, 0.5, [(P, "51 plants at K = 17, 18, 19 (11.8 min in all)")]),
            ("plants' minutes", sum(r["seconds"] for r in pl) / 60, 11.8, 0.1, [(P, "51 plants at K = 17, 18, 19 (11.8 min in all)")]),
            ("N1 worst error at K = 19", pc["n1_worst"], 3.5e-7, 0.1e-7, [(P, "Padé and G to 3.5×10⁻⁷ at worst")]),
            ("plants reproduce the K = 18 records", pc["repro_worst"][0], 0.0, 1e-12, [(P, "equal the stored K = 18 records exactly")])]
    return out


@check
def k19_real():
    """notes/PLANTED_SELECTION.md section 11.3: the real estimates at K = 17, 18, 19 ("K19 real" in
    solver/inner_amp/planted_checks_k19.json and the record "N0 scan41J1250" in planted_results_k19.jsonl) and item 3's
    noise comparison (the third amendment)."""
    d = os.path.join(ROOT, "solver/inner_amp")
    P = "notes/PLANTED_SELECTION.md"
    c = json.load(open(os.path.join(d, "planted_checks_k19.json")))["K19 real"]
    rec = {r["name"]: r for r in (json.loads(l) for l in open(os.path.join(d, "planted_results_k19.jsonl")) if l.strip())}["N0 scan41J1250"]
    e = c["est"]
    out = []
    for K, vals in (("19", {"arg": (1.0000015, 1e-7), "ratio": (0.999986, 1e-6), "pade": (1.0000029, 1e-7), "G": (0.9999995, 1e-7), "aitken": (1.0000009, 1e-7)}),
                    ("18", {"arg": (1.0000024, 1e-7), "ratio": (0.999966, 1e-6), "pade": (0.9999995, 1e-7), "G": (0.9999987, 1e-7), "aitken": (1.0000011, 1e-7)}),
                    ("17", {"arg": (1.0000046, 1e-7), "ratio": (0.999912, 1e-6), "pade": (0.999990, 1e-6), "G": (1.0000026, 1e-7), "aitken": (0.9999925, 1e-7)})):
        row = {"arg": "| arg crossing | 1.0000015 | 1.0000024 | 1.0000046 |", "ratio": "| ratio | 0.999986 | 0.999966 | 0.999912 |",
               "pade": "(mid 1.0000029) | [3/14]–[13/4]: 0.999997–1.000002 (mid 0.9999995) | [3/13]–[12/4]: 0.999978–1.000002 (mid 0.999990) |",
               "G": "| G (production κ̄) | 0.9999995 | 0.9999987 | 1.0000026 |", "aitken": "| Aitken, k − 2 … k | 1.0000009 | 1.0000011 | 0.9999925 |"}
        for est, (q, u) in vals.items():
            out.append((f"{est} at K = {K}", e[K][est], q, u, [(P, row[est])]))
    pr = rec["est"]["19"]["pade_central_range"]
    out += [("central Pade range at K = 19, low", pr[0], 0.9999996, 1e-7, [(P, "[3/15]–[14/4]: 0.9999996–1.0000061")]),
            ("central Pade range at K = 19, high", pr[1], 1.0000061, 1e-7, [(P, "[3/15]–[14/4]: 0.9999996–1.0000061")])]
    a = {int(k): v for k, v in rec["est"]["19"]["arg"].items()}
    out += [("arg_16 - 1 over arg_15 - 1", 0, 0, 1, [])] if False else []
    out += [("arg crossing at k = 16", a[16], 1.0000104, 1e-7, [(P, "1.0000104, 1.0000046, 1.0000024, 1.0000015 for k = 16–19")]),
            ("shrink of arg_k - 1, 16 to 17", (a[17] - 1) / (a[16] - 1), 0.44, 0.01, [(P, "×0.44 from k = 16 to 17")]),
            ("shrink of arg_k - 1, 17 to 18", (a[18] - 1) / (a[17] - 1), 0.53, 0.01, [(P, "×0.53 from 17 to 18")]),
            ("shrink of arg_k - 1, 18 to 19", (a[19] - 1) / (a[18] - 1), 0.63, 0.01, [(P, "×0.63 from 18 to 19")]),
            ("last two differences of arg_k", abs(a[18] - a[17]) * 1e6, 2.2, 0.1, [(P, "are 2.2×10⁻⁶, then 0.9×10⁻⁶")]),
            ("last difference of arg_k", (a[18] - a[19]) * 1e6, 0.9, 0.1, [(P, "are 2.2×10⁻⁶, then 0.9×10⁻⁶")])]
    nc = c["noise_comparison"]
    out += [("largest noise ratio, K = 17", nc["17"]["worst_ratio"][0], 0.61, 0.01, [(P, "0.61 at most over all (arg₁₁)")]),
            ("largest noise ratio, K = 18", nc["18"]["worst_ratio"][0], 0.61, 0.01, [(P, "0.61 at most over all (arg₁₁)")]),
            ("largest difference at K = 17", nc["17"]["largest_difference"][1], 9.3e-9, 0.1e-9, [(P, "at most 9.3×10⁻⁹ (K = 17,")]),
            ("largest difference at K = 18", nc["18"]["largest_difference"][1], 3.3e-8, 0.1e-8, [(P, "`pade10/6`) and 3.3×10⁻⁸ (K = 18")]),
            ("largest ratio-estimate noise ratio", max(v["ratio"] for K in ("17", "18") for k, v in nc[K]["rows"].items() if k.startswith("ratio")), 0.58, 0.01, [(P, "0.58 at most for")]),
            ("largest Pade noise ratio", max(v["ratio"] for K in ("17", "18") for k, v in nc[K]["rows"].items() if k.startswith("pade")), 0.07, 0.01, [(P, "0.01–0.07 of the noise rms for every Padé crossing")]),
            ("G noise ratio at K = 17", nc["17"]["rows"]["G"]["ratio"], 0.03, 0.01, [(P, "0.03 and 0.05 for G")]),
            ("G noise ratio at K = 18", nc["18"]["rows"]["G"]["ratio"], 0.05, 0.01, [(P, "0.03 and 0.05 for G")])]
    return out


@check
def k19_stages():
    """notes/PLANTED_SELECTION.md sections 11.4-11.9: the ring test, calibration, next generation, projection and
    combination at K = 19 ("K19 ring test", "K19 calib", "K19 recomplete", "K19 project", "K19 combine" in
    solver/inner_amp/planted_checks_k19.json) and the verdict's numbers."""
    d = os.path.join(ROOT, "solver/inner_amp")
    P = "notes/PLANTED_SELECTION.md"
    c = json.load(open(os.path.join(d, "planted_checks_k19.json")))
    rt, cal, rc, pj, cb = c["K19 ring test"], c["K19 calib"], c["K19 recomplete"], c["K19 project"], c["K19 combine"]
    out = []
    # 11.4 the ring test
    sz = rt["simple-zero law from tau_17, tau_18"]["tau19_rel"]
    out += [("simple-zero law, best node", min(sz), 1.6e-5, 0.1e-5, [(P, "misses τ₁₉ by 1.6–2.9×10⁻⁵")]),
            ("simple-zero law, worst node", max(sz), 2.9e-5, 0.1e-5, [(P, "misses τ₁₉ by 1.6–2.9×10⁻⁵")])]
    for name, hi, u, sub in (("C18-BP [3/15]", 3.3e-6, 0.1e-6, "by 3.3×10⁻⁶, 5.5×10⁻⁷ and 3.2×10⁻⁷ at worst"),
                             ("C18-BP [4/14]", 5.5e-7, 0.1e-7, "by 3.3×10⁻⁶, 5.5×10⁻⁷ and 3.2×10⁻⁷ at worst"),
                             ("C18-BP [5/13]", 3.2e-7, 0.1e-7, "by 3.3×10⁻⁶, 5.5×10⁻⁷ and 3.2×10⁻⁷ at worst"),
                             ("C17-BP [6/11]", 6.1e-7, 0.1e-7, "| C17-BP [6/11] | 1.0000004 | 0 / 1 / 10 | 6.0–6.1×10⁻⁷ |")):
        out.append((f"{name} sigma_19 error, worst node", max(rt[name]["sigma19_rel"]), hi, u, [(P, sub)]))
        out.append((f"{name} rejected", int(not rt[name]["survives"]), 1, 0.5, []))
    free = [rt[n]["sigma19_rel"] for n in ("C18-BP [6/12]", "C18-BP [7/11]", "C18-BP [8/10]", "C18-BP [9/9]")]
    out += [("ring-free C18-BP sums, best sigma_19 prediction", min(min(f) for f in free), 4e-9, 1e-9, [(P, "predicted σ₁₉ to 4×10⁻⁹–6×10⁻⁸")]),
            ("ring-free C18-BP sums, worst sigma_19 prediction", max(max(f) for f in free), 6e-8, 1e-8, [(P, "predicted σ₁₉ to 4×10⁻⁹–6×10⁻⁸")]),
            ("ring-free C18-BP sums surviving", sum(rt[n]["survives"] for n in ("C18-BP [6/12]", "C18-BP [7/11]", "C18-BP [8/10]", "C18-BP [9/9]")), 4, 0.5, []),
            ("K = 18 rings rejected", sum(1 for n, v in rt.items() if isinstance(v, dict) and v.get("ring") and not v["survives"]), 10, 0.5,
             [(P, "All ten rings of the K = 18 generation are rejected by σ₁₉ under both readings")]),
            ("K = 18 rings surviving without D-bracket", sum(1 for n, v in rt.items() if isinstance(v, dict) and v.get("ring") and v["survives_without_bracket"]), 0, 0.5, [])]
    # 11.5 calibration
    z = lambda fam, e: cal["19"][fam]["cells"][e]["zero"]
    out += [("arc plants, arg, zero low", z("all 28 arc plants", "arg")[0], 0.999996, 1e-6, [(P, "−0.03…+0.05 → 0.999996–1.000004")]),
            ("arc plants, arg, zero high", z("all 28 arc plants", "arg")[1], 1.000004, 1e-6, [(P, "−0.03…+0.05 → 0.999996–1.000004")]),
            ("BP family, arg, zero low", z("BP family (16)", "arg")[0], 0.999996, 1e-6, [(P, "+0.01…+0.06 → 0.999996–1.000000")]),
            ("BP family, arg, zero high", z("BP family (16)", "arg")[1], 1.000000, 1e-6, [(P, "+0.01…+0.06 → 0.999996–1.000000")]),
            ("arc plants, ratio, zero low", z("all 28 arc plants", "ratio")[0], 1.000006, 1e-6, [(P, "−0.87…−0.20 → 1.000006–1.000072")]),
            ("arc plants, ratio, zero high", z("all 28 arc plants", "ratio")[1], 1.000072, 1e-6, [(P, "−0.87…−0.20 → 1.000006–1.000072")]),
            ("arc plants, Pade, zero low", z("all 28 arc plants", "pade")[0], 0.999995, 1e-6, [(P, "−0.01…+0.08 → 0.999995–1.000004")]),
            ("arc plants, Pade, zero high", z("all 28 arc plants", "pade")[1], 1.000004, 1e-6, [(P, "−0.01…+0.08 → 0.999995–1.000004")]),
            ("BP family, Pade, zero low", z("BP family (16)", "pade")[0], 0.999983, 1e-6, [(P, "−0.35…+0.20 → 0.999983–1.000038")]),
            ("BP family, Pade, zero high", z("BP family (16)", "pade")[1], 1.000038, 1e-6, [(P, "−0.35…+0.20 → 0.999983–1.000038")]),
            ("BP family, G, zero high", z("BP family (16)", "G")[1], 1.000003, 1e-6, [(P, "−0.03…+0.01 → 0.999999–1.000003")]),
            ("arc plants, arg error low", cal["19"]["all 28 arc plants"]["cells"]["arg"]["lo"] * 1e4, -0.03, 0.01, [(P, "−0.03…+0.05 → 0.999996–1.000004")]),
            ("arc plants, arg error high", cal["19"]["all 28 arc plants"]["cells"]["arg"]["hi"] * 1e4, 0.05, 0.01, [(P, "−0.03…+0.05 → 0.999996–1.000004")]),
            ("K = 18 arc calibration reproduced, low", cal["18"]["all 28 arc plants"]["cells"]["arg"]["zero"][0], 0.999992, 1e-6, [(P, "section 10.5 (arc 0.999992–1.000002, BP family of twelve")]),
            ("K = 18 arc calibration reproduced, high", cal["18"]["all 28 arc plants"]["cells"]["arg"]["zero"][1], 1.000002, 1e-6, [(P, "section 10.5 (arc 0.999992–1.000002, BP family of twelve")])]
    dv = cal["sigma_dev_summary"]
    arc = [dv[f] for f in ("P-ARC wt", "P-ARC-B chord", "P-ARC-B mirror", "P-ARC-B beta2")]
    out += [("arc plants' sigma_18 deviation, least", min(x["sigma18"][0] for x in arc) * 100, 0.5, 0.1, [(P, "by 0.5–1.8% and 1.4–2.7% (worst node)")]),
            ("arc plants' sigma_18 deviation, most", max(x["sigma18"][1] for x in arc) * 100, 1.8, 0.1, [(P, "by 0.5–1.8% and 1.4–2.7% (worst node)")]),
            ("arc plants' sigma_19 deviation, least", min(x["sigma19"][0] for x in arc) * 100, 1.4, 0.1, [(P, "by 0.5–1.8% and 1.4–2.7% (worst node)")]),
            ("arc plants' sigma_19 deviation, most", max(x["sigma19"][1] for x in arc) * 100, 2.7, 0.1, [(P, "by 0.5–1.8% and 1.4–2.7% (worst node)")])]
    # 11.6 the next generation
    for name, zq, u, pole, nz in (("C19-BP [3/16]", 0.9999994, 1e-7, 1.70, 9), ("C19-BP [4/15]", 1.00000003, 1e-8, 1.74, 5), ("C19-BP [5/14]", 1.00000007, 1e-8, 1.72, 4),
                                  ("C19-BP [6/13]", 1.00000009, 1e-8, 1.75, 1), ("C19-BP [7/12]", 0.99999998, 1e-8, 1.78, 1), ("C19-BP [8/11]", 0.99999999, 1e-8, 1.78, 1),
                                  ("C19-BP [9/10]", 0.99999999, 1e-8, 1.79, 1)):
        r = rc[name]
        out += [(f"{name} zero", r["truth"], zq, u, [(P, f"| {name} | {zq:.{8 if u == 1e-8 else 7}f} |")]),
                (f"{name} largest pole", max(r["max_pole"].values()), pole, 0.01, []),
                (f"{name} zeros in |x| < 12", r["zeros_lt_12"], nz, 0.5, []),
                (f"{name} type rule", int(bool(r["type_rule"])), 1, 0.5, [])]
    W = [rc[f"C19-W{i}"]["truth"] for i in (1, 2, 3)]
    A = [rc[f"C19-ARC {k}"] for k in ("arc", "chord", "mirror", "beta2")]
    out += [("C19-W zeros, low", min(W), 1.00010, 1e-5, [(P, "| 1.00010–1.00016 | 7 / 18 / – |")]),
            ("C19-W zeros, high", max(W), 1.00016, 1e-5, [(P, "| 1.00010–1.00016 | 7 / 18 / – |")]),
            ("C19-ARC zeros, low", min(a["truth"] for a in A), 0.99993, 1e-5, [(P, "| 0.99993–1.00001 | 2–5 / 16 / – |")]),
            ("C19-ARC zeros, high", max(a["truth"] for a in A), 1.00001, 1e-5, [(P, "| 0.99993–1.00001 | 2–5 / 16 / – |")]),
            ("C19-ARC best omega_t, low", min(float(a["best_wt"]) for a in A), 0.99996, 1e-5, [(P, "best ω_t 0.99996–1.00032")]),
            ("C19-ARC best omega_t, high", max(float(a["best_wt"]) for a in A), 1.00032, 1e-5, [(P, "best ω_t 0.99996–1.00032")]),
            ("C19-ARC L2 floor, low", min(a["L2_floor"] for a in A), 1.1e-3, 0.1e-3, [(P, "L2 floor 1.1–2.5×10⁻³")]),
            ("C19-ARC L2 floor, high", max(a["L2_floor"] for a in A), 2.5e-3, 0.1e-3, [(P, "L2 floor 1.1–2.5×10⁻³")])]
    # 11.7 the projection
    h = pj["hyp"]
    out += [("projection for a zero at 1", h["1.0"]["pred19"] - 1, 1.27e-6, 0.01e-6, [(P, "predicts arg₁₉ − 1 = +1.27×10⁻⁶ for ω* = 1")]),
            ("projection for a zero at 0.999992", h["0.999992"]["pred19"] - 1, 0.62e-6, 0.01e-6, [(P, "+0.62×10⁻⁶ for")]),
            ("projection for a zero at 0.999975", h["0.999975"]["pred19"] - 1, 0.41e-6, 0.01e-6, [(P, "0.999992 and +0.41×10⁻⁶ for 0.999975")]),
            ("real arg_19 - 1", pj["arg"]["19"] - 1, 1.52e-6, 0.01e-6, [(P, "the real value is +1.52×10⁻⁶")]),
            ("miss, zero at 1", abs(h["1.0"]["miss"]), 0.25e-6, 0.01e-6, [(P, "0.25×10⁻⁶ from the first")]),
            ("miss, zero at 0.999992", abs(h["0.999992"]["miss"]), 0.90e-6, 0.01e-6, [(P, "0.90×10⁻⁶ from the second")]),
            ("miss, zero at 0.999975", abs(h["0.999975"]["miss"]), 1.11e-6, 0.01e-6, [(P, "and 1.11×10⁻⁶ from the third")]),
            ("model error", pj["model_err"], 3.4e-6, 0.1e-6, [(P, "The model's own error is 3.4×10⁻⁶")]),
            ("back-test, least", min(pj["back_real_max"].values()), 2.7e-6, 0.1e-6, [(P, "2.7–3.4×10⁻⁶ depending on ω*")]),
            ("plant misses, low", min(p["miss"] for p in pj["plants"]), -2.6e-6, 0.1e-6, [(P, "−2.6…+0.9×10⁻⁶")]),
            ("plant misses, high", max(p["miss"] for p in pj["plants"]), 0.9e-6, 0.1e-6, [(P, "−2.6…+0.9×10⁻⁶")]),
            ("trend per order, k = 4-19", pj["trend_4_19"]["per_order"], 0.540, 0.001, [(P, "falls ×0.540 per order (×0.539 over")]),
            ("trend per order, k = 4-18", pj["trend_4_18"]["per_order"], 0.539, 0.001, [(P, "falls ×0.540 per order (×0.539 over")]),
            ("trend's arg_19 - 1", pj["trend_4_18"]["at19"], 1.3e-6, 0.1e-6, [(P, "puts arg₁₉ − 1 at 1.3×10⁻⁶")]),
            ("noise shift of arg_19", max(abs(x) for x in pj["noise_shift"]), 2.6e-10, 0.1e-10, [(P, "moves by at most 2.6×10⁻¹⁰")]),
            ("projection decisive", int(bool(pj["decisive"])), 0, 0.5, [])]
    # 11.8 combination and 11.9 verdict
    rf = list(cb["ring_free"].values())
    k18 = (min(cal["18"]["all 28 arc plants"]["cells"]["arg"]["zero"][0], cal["18"]["BP family (12)"]["cells"]["arg"]["zero"][0]),
           max(cal["18"]["all 28 arc plants"]["cells"]["arg"]["zero"][1], cal["18"]["BP family (12)"]["cells"]["arg"]["zero"][1]))
    out += [("K = 19 hull, low", cb["range19"][0], 0.999996, 1e-6, [(P, "**The hull is 0.999996–1.000004.**")]),
            ("K = 19 hull, high", cb["range19"][1], 1.000004, 1e-6, [(P, "**The hull is 0.999996–1.000004.**")]),
            ("ring-free completions, low", min(rf), 0.99999998, 1e-8, [(P, "the ring-free completions, 0.99999998–1.00000009")]),
            ("ring-free completions, high", max(rf), 1.00000009, 1e-8, [(P, "the ring-free completions, 0.99999998–1.00000009")]),
            ("ring-free completions counted", len(rf), 4, 0.5, [(P, "C19-BP [6/13], [7/12], [8/11], [9/10],")]),
            ("headline, low", cb["headline"][0], 0.999975, 1e-6, [(P, "**0.999975–1.000050, unchanged.**")]),
            ("headline, high", cb["headline"][1], 1.000050, 1e-6, [(P, "**0.999975–1.000050, unchanged.**")]),
            ("headline overlap", int(bool(cb["overlap_k18"])), 1, 0.5, []),
            ("last two orders, low", min(k18[0], cb["range19"][0]), 0.999992, 1e-6, [(P, "reported as context by item 7, is 0.999992–1.000004")]),
            ("last two orders, high", max(k18[1], cb["range19"][1]), 1.000004, 1e-6, [(P, "reported as context by item 7, is 0.999992–1.000004")]),
            ("K = 19 hull width", (cb["range19"][1] - cb["range19"][0]) * 1e5, 0.8, 0.1, [(P, "a width of 0.8×10⁻⁵ against 1.2×10⁻⁵ at K = 18")]),
            ("K = 18 hull width", (k18[1] - k18[0]) * 1e5, 1.2, 0.1, [(P, "a width of 0.8×10⁻⁵ against 1.2×10⁻⁵ at K = 18")]),
            ("G production at K = 19", cb["G_minima"]["19"]["production"], 0.9999995, 1e-7, [(P, "production 0.9999995 at K = 19 (0.9999987 at K = 18)")]),
            ("G production at K = 18", cb["G_minima"]["18"]["production"], 0.9999987, 1e-7, [(P, "production 0.9999995 at K = 19 (0.9999987 at K = 18)")]),
            ("G minima span at K = 19, low", cb["G_minima"]["19"]["span"][0], 0.999998, 1e-6, [(P, "factor 5 of the best, 0.999998–1.000001 (0.999999–1.000010 at K = 18)")]),
            ("G minima span at K = 19, high", cb["G_minima"]["19"]["span"][1], 1.000001, 1e-6, [(P, "factor 5 of the best, 0.999998–1.000001 (0.999999–1.000010 at K = 18)")]),
            ("G minima span at K = 18, high", cb["G_minima"]["18"]["span"][1], 1.000010, 1e-6, [(P, "factor 5 of the best, 0.999998–1.000001 (0.999999–1.000010 at K = 18)")]),
            ("G global minimum at K = 19", cb["G_minima"]["19"]["global"], 0.999998, 1e-6, [(P, "its global minimum 0.999998 (1.000010)")]),
            ("G global minimum at K = 18", cb["G_minima"]["18"]["global"], 1.000010, 1e-6, [(P, "its global minimum 0.999998 (1.000010)")])]
    cv = c["K19 converge"]["nodes"]
    out += [("err19 relative at wf 0.99 (verdict)", cv["0.99"]["err19_rel"], 4.5e-13, 0.1e-13, [(P, "σ₁₉ is converged to 4.5–5.6×10⁻¹³ relative")]),
            ("err19 relative at wf 1.01 (verdict)", cv["1.01"]["err19_rel"], 5.6e-13, 0.1e-13, [(P, "σ₁₉ is converged to 4.5–5.6×10⁻¹³ relative")])]
    return out


@check
def k20_stages():
    """notes/PLANTED_SELECTION.md sections 12.2-12.10: the K = 20 stages ("K20 converge", "K20 plants check", "K20 real",
    "K20 ring test", "K20 calib", "K20 recomplete", "K20 project", "K20 combine" in solver/inner_amp/planted_checks_k20.json
    and the record "N0 scan41J1250" in planted_results_k20.jsonl)."""
    d = os.path.join(ROOT, "solver/inner_amp")
    sys.path.insert(0, d)
    import planted_k14 as K14
    sys.path.pop(0)
    import mpmath as mp
    P = "notes/PLANTED_SELECTION.md"
    c = json.load(open(os.path.join(d, "planted_checks_k20.json")))
    cv, pc, rl, rt, cal, rc, pj, cb = (c[k] for k in ("K20 converge", "K20 plants check", "K20 real", "K20 ring test", "K20 calib",
                                                      "K20 recomplete", "K20 project", "K20 combine"))
    out = [("pilot difference at sigma_20", cv["pilot_d20"], 1.52e-31, 0.01e-31, [(P, "err20 = plateau + 1.52×10⁻³¹"), (P, "|σ₂₀(a) − σ₂₀(b)| = 1.52×10⁻³¹, is 0.011")]),
           ("pilot difference over (a)'s plateau err20", cv["pilot"]["d20_over_err20a"], 0.011, 0.001, [(P, "|σ₂₀(a) − σ₂₀(b)| = 1.52×10⁻³¹, is 0.011")])]
    for w, e, r, m, pl, d2 in (("0.99", 1.24e-29, 6.50e-13, 154, 1.22e-29, 0.0074), ("1.0", 1.35e-29, 7.26e-13, 138, 1.33e-29, 0.0074),
                               ("1.01", 1.47e-29, 8.10e-13, 123, 1.46e-29, 0.0073)):
        n = cv["nodes"][w]
        cell = f"{e / 1e-29:.2f}×10⁻²⁹ ({r / 1e-13:.2f}×10⁻¹³, {m})"
        out += [(f"err20 at wf {w}", n["err20"], e, 0.01e-29, [(P, cell)]), (f"relative err20 at wf {w}", n["err20_rel"], r, 0.01e-13, [(P, cell)]),
                (f"margin at wf {w}", 1e-10 / n["err20_rel"], m, 1, [(P, cell)]),
                (f"plateau err20 at wf {w}", n["err20_plateau"], pl, 0.01e-29, [(P, "1.22, 1.33 and 1.46×10⁻²⁹")]),
                (f"ratio-law second difference at k = 18, wf {w}", cv["ratiolaw_d2"][w][-1], d2, 0.0001, [(P, f"| {d2:.4f} |")])]
    mp.mp.dps = 40
    a = json.load(open(os.path.join(d, "scan41J1250/sigF_w1.0000_K41_J1250_p1280.json")))
    sg = K14.sigmas(a)
    q = complex(sg[19] / sg[20])
    out += [("sigma_19 / sigma_20 at wf 1.00, real part", q.real, 9.82, 0.01, [(P, "σ₁₉/σ₂₀ = 9.82 − 9.32i")]),
            ("sigma_19 / sigma_20 at wf 1.00, imaginary part", q.imag, -9.32, 0.01, [(P, "σ₁₉/σ₂₀ = 9.82 − 9.32i")])]
    sp = cv["spread"]
    out += [("spread of sigma_20 in wf", sp["20"]["half_range_rel"] * 100, 6.3, 0.1, [(P, "σ₂₀ changes by 6.3% of itself")]),
            ("spread of sigma_18 in wf", sp["18"]["half_range_rel"] * 100, 6.1, 0.1, [(P, "(6.1%, 6.2% for σ₁₈, σ₁₉)")]),
            ("spread of sigma_19 in wf", sp["19"]["half_range_rel"] * 100, 6.2, 0.1, [(P, "(6.1%, 6.2% for σ₁₈, σ₁₉)")]),
            ("err20 over the wf change", sp["20"]["err_over_d1"], 1.25e-11, 0.01e-11, [(P, "1.25×10⁻¹¹ of that change")]),
            ("err18 over the wf change", sp["18"]["err_over_d1"], 5.96e-12, 0.01e-12, [(P, "(5.96×10⁻¹² at σ₁₈, 8.68×10⁻¹² at σ₁₉)")]),
            ("err19 over the wf change", sp["19"]["err_over_d1"], 8.68e-12, 0.01e-12, [(P, "(5.96×10⁻¹² at σ₁₈, 8.68×10⁻¹² at σ₁₉)")])]
    recs = {x["name"]: x for x in (json.loads(l) for l in open(os.path.join(d, "planted_results_k20.jsonl")) if l.strip())}
    plants = [x for x in recs.values() if not x["name"].startswith(("N0", "C1", "C2"))]
    out += [("plants at K = 20", sum(pc["families"].values()), 51, 0.5, [(P, "51 plants at K = 18, 19, 20 (13.5 min in all)")]),
            ("plants' minutes at K = 20", sum(x["seconds"] for x in plants) / 60, 13.5, 0.1, [(P, "51 plants at K = 18, 19, 20 (13.5 min in all)")]),
            ("N1 worst error at K = 20", pc["n1_worst"], 3.5e-7, 0.1e-7, [(P, "Padé and G to 3.5×10⁻⁷ at worst")])]
    e = rl["est"]
    rows = {"arg": "| arg crossing | 1.0000009 | 1.0000015 | 1.0000024 |", "ratio": "| ratio | 0.999988 | 0.999986 | 0.999966 |",
            "G": "| G (production κ̄) | 1.0000001 | 0.9999995 | 0.9999987 |", "aitken": "| Aitken, k − 2 … k | 0.9999991 | 1.0000009 | 1.0000011 |"}
    for K, vals in (("20", {"arg": (1.0000009, 1e-7), "ratio": (0.999988, 1e-6), "G": (1.0000001, 1e-7), "aitken": (0.9999991, 1e-7)}),
                    ("19", {"arg": (1.0000015, 1e-7), "ratio": (0.999986, 1e-6), "G": (0.9999995, 1e-7), "aitken": (1.0000009, 1e-7)}),
                    ("18", {"arg": (1.0000024, 1e-7), "ratio": (0.999966, 1e-6), "G": (0.9999987, 1e-7), "aitken": (1.0000011, 1e-7)})):
        for est, (qv, u) in vals.items():
            out.append((f"{est} at K = {K} (section 12.4)", e[K][est], qv, u, [(P, rows[est])]))
    rec = recs["N0 scan41J1250"]
    pr = rec["est"]["20"]["pade_central_range"]
    out += [("central Pade range at K = 20, low", pr[0], 0.9999999, 1e-7, [(P, "[3/16]–[15/4]: 0.9999999–1.0000002 (mid 1.0000000)")]),
            ("central Pade range at K = 20, high", pr[1], 1.0000002, 1e-7, [(P, "[3/16]–[15/4]: 0.9999999–1.0000002 (mid 1.0000000)")]),
            ("central Pade mid at K = 20", rec["est"]["20"]["pade_central_mid"], 1.0000000, 1e-7, [(P, "[3/16]–[15/4]: 0.9999999–1.0000002 (mid 1.0000000)")])]
    ag = {int(k): v for k, v in rec["est"]["20"]["arg"].items()}
    out += [("arg crossing at k = 17 (section 12.4)", ag[17], 1.0000046, 1e-7, [(P, "1.0000046, 1.0000024, 1.0000015, 1.0000009 for k = 17–20")]),
            ("shrink of arg_k - 1, 17 to 18 (12.4)", (ag[18] - 1) / (ag[17] - 1), 0.53, 0.01, [(P, "shrank by ×0.53 from k = 17 to 18")]),
            ("shrink of arg_k - 1, 18 to 19 (12.4)", (ag[19] - 1) / (ag[18] - 1), 0.63, 0.01, [(P, "×0.63 from 18 to 19 and ×0.57 from 19 to 20")]),
            ("shrink of arg_k - 1, 19 to 20", (ag[20] - 1) / (ag[19] - 1), 0.57, 0.01, [(P, "×0.63 from 18 to 19 and ×0.57 from 19 to 20")]),
            ("G over 1 at K = 20", (e["20"]["G"] - 1) * 1e7, 1.5, 0.1, [(P, "1.5×10⁻⁷ over it")]),
            ("last two differences of arg_k (12.4)", abs(ag[19] - ag[18]) * 1e6, 0.89, 0.01, [(P, "are 0.89×10⁻⁶, then 0.65×10⁻⁶")]),
            ("last difference of arg_k (12.4)", abs(ag[20] - ag[19]) * 1e6, 0.65, 0.01, [(P, "are 0.89×10⁻⁶, then 0.65×10⁻⁶")])]
    sz = rt["simple-zero law from tau_18, tau_19"]["tau20_rel"]
    out += [("simple-zero law at K = 20, best node", min(sz), 3.2e-6, 0.1e-6, [(P, "misses τ₂₀ by 3.2–6.3×10⁻⁶")]),
            ("simple-zero law at K = 20, worst node", max(sz), 6.3e-6, 0.1e-6, [(P, "misses τ₂₀ by 3.2–6.3×10⁻⁶")])]
    for name, lo, hi, u, sub in (("C19-BP [3/16]", None, 2.2e-6, 0.1e-6, "| 2.2×10⁻⁶ | 1.8–2.1×10⁻⁴ |"),
                                 ("C19-BP [4/15]", 0.6e-7, 1.3e-7, 0.1e-7, "| 0.6–1.3×10⁻⁷ | 0.5–1.2×10⁻⁵ |"),
                                 ("C19-BP [5/14]", 2.5e-7, 2.9e-7, 0.1e-7, "| 2.5–2.9×10⁻⁷ | 2.3–2.4×10⁻⁵ |"),
                                 ("C19-BP [6/13]", 4.6e-8, 5.4e-8, 0.1e-8, "| 4.6–5.4×10⁻⁸ | 4.4–4.5×10⁻⁶ |"),
                                 ("C19-BP [7/12]", 0.7e-8, 1.1e-8, 0.1e-8, "| 0.7–1.1×10⁻⁸ | 6.5–8.7×10⁻⁷ |"),
                                 ("C19-BP [8/11]", 4.7e-9, 5.2e-9, 0.1e-9, "| 4.7–5.2×10⁻⁹ | 4.2–4.5×10⁻⁷ |"),
                                 ("C19-BP [9/10]", 0.8e-9, 1.3e-9, 0.1e-9, "| 0.8–1.3×10⁻⁹ | 0.8–1.0×10⁻⁷ |")):
        v = rt[name]["sigma20_rel"]
        if lo is not None:
            out.append((f"{name} sigma_20 error, best node", min(v), lo, u, [(P, sub)]))
        out.append((f"{name} sigma_20 error, worst node", max(v), hi, u, [(P, sub)]))
    out += [("K = 19 rings rejected under the primary reading", sum(1 for n, v in rt.items() if isinstance(v, dict) and v.get("ring") and not v["survives"]), 10, 0.5,
             [(P, "All ten rings of the K = 19 generation are rejected under the primary reading of item 4")]),
            ("K = 19 rings surviving without D-bracket", sum(1 for n, v in rt.items() if isinstance(v, dict) and v.get("ring") and v["survives_without_bracket"]), 1, 0.5,
             [(P, "C19-BP [4/15] is rejected by D-bracket alone and survives under the second reading")]),
            ("C19-BP [4/15] rejected by D-bracket alone", int(rt["C19-BP [4/15]"]["extra_detectors"] == ["D-bracket"]), 1, 0.5, []),
            ("ring-free C19-BP sums, best sigma_20 prediction", min(min(rt[n]["sigma20_rel"]) for n in ("C19-BP [6/13]", "C19-BP [7/12]", "C19-BP [8/11]", "C19-BP [9/10]")), 8e-10, 1e-10,
             [(P, "predicted σ₂₀ to 8×10⁻¹⁰–5×10⁻⁸")]),
            ("ring-free C19-BP sums, worst sigma_20 prediction", max(max(rt[n]["sigma20_rel"]) for n in ("C19-BP [6/13]", "C19-BP [7/12]", "C19-BP [8/11]", "C19-BP [9/10]")), 5e-8, 1e-8,
             [(P, "predicted σ₂₀ to 8×10⁻¹⁰–5×10⁻⁸")])]
    z = lambda fam, est: cal["20"][fam]["cells"][est]["zero"]
    out += [("arc plants, arg, zero low (K = 20)", z("all 28 arc plants", "arg")[0], 0.999997, 1e-6, [(P, "0.00…+0.04 → 0.999997–1.000001")]),
            ("arc plants, arg, zero high (K = 20)", z("all 28 arc plants", "arg")[1], 1.000001, 1e-6, [(P, "0.00…+0.04 → 0.999997–1.000001")]),
            ("arc plants, arg error high (K = 20)", cal["20"]["all 28 arc plants"]["cells"]["arg"]["hi"] * 1e4, 0.04, 0.01, [(P, "0.00…+0.04 → 0.999997–1.000001")]),
            ("BP family (20), arg, zero low", z("BP family (20)", "arg")[0], 0.999998, 1e-6, [(P, "−0.01…+0.03 → 0.999998–1.000002")]),
            ("BP family (20), arg, zero high", z("BP family (20)", "arg")[1], 1.000002, 1e-6, [(P, "−0.01…+0.03 → 0.999998–1.000002")]),
            ("arc plants, ratio, zero low (K = 20)", z("all 28 arc plants", "ratio")[0], 0.999930, 1e-6, [(P, "−0.28…+0.58 → 0.999930–1.000016")]),
            ("arc plants, ratio, zero high (K = 20)", z("all 28 arc plants", "ratio")[1], 1.000016, 1e-6, [(P, "−0.28…+0.58 → 0.999930–1.000016")]),
            ("arc plants, Pade, zero low (K = 20)", z("all 28 arc plants", "pade")[0], 0.999998, 1e-6, [(P, "−0.01…+0.02 → 0.999998–1.000001")]),
            ("arc plants, Pade, zero high (K = 20)", z("all 28 arc plants", "pade")[1], 1.000001, 1e-6, [(P, "−0.01…+0.02 → 0.999998–1.000001")]),
            ("BP family (20), Pade, zero low", z("BP family (20)", "pade")[0], 0.999953, 1e-6, [(P, "−0.28…+0.47 → 0.999953–1.000028")]),
            ("BP family (20), Pade, zero high", z("BP family (20)", "pade")[1], 1.000028, 1e-6, [(P, "−0.28…+0.47 → 0.999953–1.000028")]),
            ("BP family (20), G, zero high", z("BP family (20)", "G")[1], 1.000002, 1e-6, [(P, "−0.01…+0.01 → 0.999999–1.000002")])]
    dv = cal["sigma_dev_summary"]
    arc = [dv[f] for f in ("P-ARC wt", "P-ARC-B chord", "P-ARC-B mirror", "P-ARC-B beta2")]
    out += [("arc plants' sigma_19 deviation, least (12.6)", min(x["sigma19"][0] for x in arc) * 100, 1.4, 0.1, [(P, "by 1.4–2.7% and 2.2–3.9% (worst node)")]),
            ("arc plants' sigma_19 deviation, most (12.6)", max(x["sigma19"][1] for x in arc) * 100, 2.7, 0.1, [(P, "by 1.4–2.7% and 2.2–3.9% (worst node)")]),
            ("arc plants' sigma_20 deviation, least", min(x["sigma20"][0] for x in arc) * 100, 2.2, 0.1, [(P, "by 1.4–2.7% and 2.2–3.9% (worst node)")]),
            ("arc plants' sigma_20 deviation, most", max(x["sigma20"][1] for x in arc) * 100, 3.9, 0.1, [(P, "by 1.4–2.7% and 2.2–3.9% (worst node)")]),
            ("C-EXP sigma_20 deviation", dv["C-EXP"]["sigma20"][1] * 100, 1.1, 0.1, [(P, "C-EXP's by 0.55%\n  and 1.1%".split("\\n")[0] if False else "and 1.1%, the REFIT plants' by 0.9–16% and 1.5–21%")]),
            ("REFIT sigma_20 deviation, most", dv["REFIT"]["sigma20"][1] * 100, 21, 1, [(P, "and 1.1%, the REFIT plants' by 0.9–16% and 1.5–21%")])]
    for name, zq, u, pole, nz in (("C20-BP [3/17]", 0.9999998, 1e-7, 1.71, 9), ("C20-BP [4/16]", 1.00000001, 1e-8, 1.73, 6), ("C20-BP [5/15]", 1.00000001, 1e-8, 1.73, 6),
                                  ("C20-BP [6/14]", 1.000000028, 1e-9, 1.77, 1), ("C20-BP [7/13]", 1.000000000, 1e-9, 1.78, 1), ("C20-BP [8/12]", 0.999999997, 1e-9, 1.79, 1),
                                  ("C20-BP [9/11]", 1.000000001, 1e-9, 1.81, 1), ("C20-BP [10/10]", 1.000000001, 1e-9, 1.81, 1)):
        r = rc[name]
        digits = {1e-7: 7, 1e-8: 8, 1e-9: 9}[u]
        out += [(f"{name} zero", r["truth"], zq, u, [(P, f"| {name} | {zq:.{digits}f} |")]),
                (f"{name} largest pole", max(r["max_pole"].values()), pole, 0.01, []),
                (f"{name} zeros in |x| < 12", r["zeros_lt_12"], nz, 0.5, []),
                (f"{name} type rule", int(bool(r["type_rule"])), 1, 0.5, [])]
    W = [rc[f"C20-W{i}"]["truth"] for i in (1, 2, 3)]
    A = [rc[f"C20-ARC {k}"] for k in ("arc", "chord", "mirror", "beta2")]
    out += [("C20-W zeros, low", min(W), 0.999965, 1e-6, [(P, "| 0.999965–0.999970 | 6–7 / 18 / – |")]),
            ("C20-W zeros, high", max(W), 0.999970, 1e-6, [(P, "| 0.999965–0.999970 | 6–7 / 18 / – |")]),
            ("C20-ARC zeros, low", min(x["truth"] for x in A), 0.99995, 1e-5, [(P, "| 0.99995–0.99999 | 0–5 / 16–18 / – |")]),
            ("C20-ARC zeros, high", max(x["truth"] for x in A), 0.99999, 1e-5, [(P, "| 0.99995–0.99999 | 0–5 / 16–18 / – |")]),
            ("C20-ARC best omega_t, low", min(float(x["best_wt"]) for x in A), 0.99957, 1e-5, [(P, "best ω_t 0.99957–1.00040")]),
            ("C20-ARC best omega_t, high", max(float(x["best_wt"]) for x in A), 1.00040, 1e-5, [(P, "best ω_t 0.99957–1.00040")]),
            ("C20-ARC L2 floor, low", min(x["L2_floor"] for x in A), 1.5e-3, 0.1e-3, [(P, "L2 floor 1.5–3.6×10⁻³")]),
            ("C20-ARC L2 floor, high", max(x["L2_floor"] for x in A), 3.6e-3, 0.1e-3, [(P, "L2 floor 1.5–3.6×10⁻³")])]
    h = pj["hyp"]
    out += [("projection for a zero at 1 (K = 20)", h["1.0"]["pred20"] - 1, 0.96e-6, 0.01e-6, [(P, "predicts arg₂₀ − 1 = +0.96×10⁻⁶ for ω* = 1")]),
            ("projection for a zero at 0.999996", h["0.999996"]["pred20"] - 1, 0.76e-6, 0.01e-6, [(P, "+0.76×10⁻⁶ for")]),
            ("projection for a zero at 0.999975 (K = 20)", h["0.999975"]["pred20"] - 1, 0.66e-6, 0.01e-6, [(P, "0.999996 and +0.66×10⁻⁶ for 0.999975")]),
            ("real arg_20 - 1", pj["arg"]["20"] - 1, 0.87e-6, 0.01e-6, [(P, "the real value is +0.87×10⁻⁶")]),
            ("miss, zero at 1 (K = 20)", abs(h["1.0"]["miss"]), 0.09e-6, 0.01e-6, [(P, "0.09×10⁻⁶ from the first")]),
            ("miss, zero at 0.999996", abs(h["0.999996"]["miss"]), 0.11e-6, 0.01e-6, [(P, "0.11×10⁻⁶ from the second")]),
            ("miss, zero at 0.999975 (K = 20)", abs(h["0.999975"]["miss"]), 0.21e-6, 0.01e-6, [(P, "and 0.21×10⁻⁶ from the third")]),
            ("model error (K = 20)", pj["model_err"], 1.7e-5, 0.1e-5, [(P, "The model's own error is 1.7×10⁻⁵")]),
            ("back-test, least (K = 20)", min(pj["back_real_max"].values()), 1.1e-6, 0.1e-6, [(P, "1.1–2.7×10⁻⁶ depending on ω*")]),
            ("back-test, most (K = 20)", max(pj["back_real_max"].values()), 2.7e-6, 0.1e-6, [(P, "1.1–2.7×10⁻⁶ depending on ω*")]),
            ("plant misses, low (K = 20)", min(p["miss"] for p in pj["plants"]), -1.7e-5, 0.1e-5, [(P, "−1.7×10⁻⁵…+1.0×10⁻⁶")]),
            ("plant misses, high (K = 20)", max(p["miss"] for p in pj["plants"]), 1.0e-6, 0.1e-6, [(P, "−1.7×10⁻⁵…+1.0×10⁻⁶")]),
            ("trend per order, k = 4-20", pj["trend_4_20"]["per_order"], 0.542, 0.001, [(P, "falls\n×0.542 per order".split("\\n")[0] if False else "×0.542 per order (×0.540 over k = 4–19)")]),
            ("trend per order, k = 4-19 (12.8)", pj["trend_4_19"]["per_order"], 0.540, 0.001, [(P, "×0.542 per order (×0.540 over k = 4–19)")]),
            ("trend's arg_20 - 1", pj["trend_4_19"]["at20"], 0.74e-6, 0.01e-6, [(P, "puts arg₂₀ − 1 at 0.74×10⁻⁶")]),
            ("noise shift of arg_20", max(abs(x) for x in pj["noise_shift"]), 4.2e-10, 0.1e-10, [(P, "moves by at most 4.2×10⁻¹⁰")]),
            ("projection decisive (K = 20)", int(bool(pj["decisive"])), 0, 0.5, [])]
    rf = list(cb["ring_free"].values())
    k19 = json.load(open(os.path.join(d, "planted_checks_k19.json")))
    r19 = k19["K19 combine"]["range19"]
    c18 = k19["K19 calib"]["18"]
    k18 = (min(c18["all 28 arc plants"]["cells"]["arg"]["zero"][0], c18["BP family (12)"]["cells"]["arg"]["zero"][0]),
           max(c18["all 28 arc plants"]["cells"]["arg"]["zero"][1], c18["BP family (12)"]["cells"]["arg"]["zero"][1]))
    out += [("K = 20 hull, low", cb["range20"][0], 0.999997, 1e-6, [(P, "**The hull is 0.999997–1.000002.**")]),
            ("K = 20 hull, high", cb["range20"][1], 1.000002, 1e-6, [(P, "**The hull is 0.999997–1.000002.**")]),
            ("ring-free completions at K = 20, low", min(rf), 0.999999997, 1e-9, [(P, "the ring-free completions, 0.999999997–1.000000028")]),
            ("ring-free completions at K = 20, high", max(rf), 1.000000028, 1e-9, [(P, "the ring-free completions, 0.999999997–1.000000028")]),
            ("ring-free completions counted at K = 20", len(rf), 5, 0.5, [(P, "C20-BP [6/14], [7/13], [8/12], [9/11], [10/10],")]),
            ("headline overlap at K = 20", int(bool(cb["overlap_k19"])), 1, 0.5, []),
            ("last two orders at K = 20, low", min(r19[0], cb["range20"][0]), 0.999996, 1e-6, [(P, "reported as context by item 7, is 0.999996–1.000004")]),
            ("last two orders at K = 20, high", max(r19[1], cb["range20"][1]), 1.000004, 1e-6, [(P, "reported as context by item 7, is 0.999996–1.000004")]),
            ("K = 18-20 union, low", min(k18[0], r19[0], cb["range20"][0]), 0.999992, 1e-6, [(P, "K = 18–20 would give\n  0.999992–1.000004".split("\\n")[0] if False else "K = 18–20 would give 0.999992–1.000004")]),
            ("K = 20 hull width", (cb["range20"][1] - cb["range20"][0]) * 1e5, 0.5, 0.1, [(P, "a width of 0.5×10⁻⁵ against 0.8×10⁻⁵ at K = 19")]),
            ("K = 19 hull width (12.10)", (r19[1] - r19[0]) * 1e5, 0.8, 0.1, [(P, "a width of 0.5×10⁻⁵ against 0.8×10⁻⁵ at K = 19")]),
            ("G production at K = 20", cb["G_minima"]["20"]["production"], 1.0000001, 1e-7, [(P, "production 1.0000001 at K = 20 (0.9999995 at K = 19)")]),
            ("G production at K = 19 (12.9)", cb["G_minima"]["19"]["production"], 0.9999995, 1e-7, [(P, "production 1.0000001 at K = 20 (0.9999995 at K = 19)")]),
            ("G minima span at K = 20, low", cb["G_minima"]["20"]["span"][0], 1.000000, 1e-6, [(P, "factor 5 of the best, 1.000000–1.000003 (0.999998–1.000001 at K = 19)")]),
            ("G minima span at K = 20, high", cb["G_minima"]["20"]["span"][1], 1.000003, 1e-6, [(P, "factor 5 of the best, 1.000000–1.000003 (0.999998–1.000001 at K = 19)")]),
            ("G global minimum at K = 20", cb["G_minima"]["20"]["global"], 1.000000, 1e-6, [(P, "its global minimum 1.000000 (0.999998)")]),
            ("G global minimum at K = 19 (12.9)", cb["G_minima"]["19"]["global"], 0.999998, 1e-6, [(P, "its global minimum 1.000000 (0.999998)")]),
            ("relative err20 at wf 0.99 (verdict)", cv["nodes"]["0.99"]["err20_rel"], 6.5e-13, 0.1e-13, [(P, "σ₂₀ is converged to 6.5–8.1×10⁻¹³ relative")]),
            ("relative err20 at wf 1.01 (verdict)", cv["nodes"]["1.01"]["err20_rel"], 8.1e-13, 0.1e-13, [(P, "σ₂₀ is converged to 6.5–8.1×10⁻¹³ relative")]),
            ("margins at K = 20, least", min(1e-10 / cv["nodes"][w]["err20_rel"] for w in cv["nodes"]), 123, 1, [(P, "with margins of 123–154 under item 1")]),
            ("margins at K = 20, most", max(1e-10 / cv["nodes"][w]["err20_rel"] for w in cv["nodes"]), 154, 1, [(P, "with margins of 123–154 under item 1")])]
    return out


@check
def homega():
    """proof/P5_scope.md section 4.2 item 2's result: the (H_omega) interpolation measurement on the five nodes
    (solver/proof/logs/homega_interp.json, from `homega_interp.py real` in solver/proof/)."""
    P, Q = "proof/P5_scope.md", "notes/PROOF_QUEUE.md"
    rows = json.load(open(os.path.join(ROOT, "solver/proof/logs/homega_interp.json")))["rows"]
    r19, r1 = rows[19], rows[1]
    k1e6 = next(r["k"] for r in rows if r["k"] >= 1 and max(r["m2m"], r["m2p"]) > 1e-6)
    hi = [r["R34"] for r in rows if r["k"] >= 11]
    incons = [r["k"] for r in rows if not r["consistent"]]
    return [("three-node midpoint error at k = 19, 0.995", r19["m2m"], 1.52e-5, 0.01e-5, [(P, "1.52×10⁻⁵ and 1.55×10⁻⁵ of σ₁₉")]),
            ("three-node midpoint error at k = 19, 1.005", r19["m2p"], 1.55e-5, 0.01e-5, [(P, "1.52×10⁻⁵ and 1.55×10⁻⁵ of σ₁₉")]),
            ("three-node midpoint error at k = 19, rounded", r19["m2m"], 1.5e-5, 0.1e-5,
             [(P, "midpoint error 1.5×10⁻⁵ of σ₁₉"), (Q, "halfway between the nodes is 1.5×10⁻⁵ of σ₁₉")]),
            ("three-node midpoint error at k = 1", r1["m2m"], 9.2e-8, 0.1e-8, [(P, "rises from 9.2×10⁻⁸ of σ₁")]),
            ("first k with the midpoint error above 1e-6", k1e6, 5, 1, [(P, "above 10⁻⁶ from k = 5 on")]),
            ("four-node centre error at k = 1", r1["m3"], 5.5e-10, 0.1e-10, [(P, "5.5×10⁻¹⁰ of σ₁")]),
            ("four-node centre error at k = 19", r19["m3"], 1.66e-7, 0.01e-7, [(P, "1.66×10⁻⁷ of σ₁₉")]),
            ("radius |a3/a4| at k = 19", r19["R34"], 61.8, 0.1, [(P, "61.8 at k = 19")]),
            ("radius in omega at k = 19", 0.01 * r19["R34"], 0.62, 0.01, [(P, "|ω/ω∞ − 1| ≈ 0.62"), (P, "the radius of analyticity 0.62 in ω/ω∞")]),
            ("radius |a3/a4| over k = 11..19, min", min(hi), 62, 1, [(P, "62–71 node spacings for k = 11…19")]),
            ("radius |a3/a4| over k = 11..19, max", max(hi), 71, 1, [(P, "62–71 node spacings for k = 11…19")]),
            ("sqrt|a2/a4| at k = 19", r19["R24"], 54.3, 0.1, [(P, "54.3 against 61.8 at k = 19")]),
            ("inconsistent orders (sum of 10^k)", sum(10 ** k for k in incons), 11001, 1,
             [(P, "inconsistent only at k = 0, where σ₀ is constant"), (P, "at k = 3, 4). Under that picture")]),
            ("nodes for the radius-1e-4 box at k = 19", r19["nbox"], 3, 1, [(P, "needs **3 nodes** at every k ≤ 19"), (Q, "a box of radius 10⁻⁴ needs 3 nodes")]),
            ("nodes for the radius-1e-4 box, every consistent k", max(r["nbox"] for r in rows if r["consistent"]), 3, 1,
             [(P, "needs **3 nodes** at every k ≤ 19")])]


@check
def first_order():
    """The 1/n coefficients from the O(1/n) inner problem (notes/FIRST_ORDER.md): omega_1, Delta_1 = -2 pi omega_1 /
    omega*^2 and lambda_1 in the M-harmonic truncations (M = 5: the mean of the three runs), and the fitted values."""
    d = os.path.join(ROOT, "solver/inner_pert/data")
    def run(name):
        return json.load(open(os.path.join(d, name + ".json")))
    r1, r3 = run("first_order_hier_M1_xi0.2"), run("first_order_hier_M3_xi0.2")
    r5 = [run(n) for n in ("first_order_hier_M5_xi0.2", "first_order_hier_M5_xi0.19", "first_order_hier_M5_xi0.2_rtol1e-13")]
    mean = lambda k: sum(r[k] for r in r5) / len(r5)
    D1 = lambda r: -2 * math.pi * r["omega1"] / r["omega"] ** 2
    fit = open(os.path.join(ROOT, "solver/inner_pert/logs/first_order_fits.log")).read()
    m = re.search(r"Delta_1 in \[([0-9.]+), ([0-9.]+)\], omega_1 in \[(-[0-9.]+), (-[0-9.]+)\]", fit)
    t = [("README.md", "| ω₁ | −21.05 | −23.71 | −24.1485 | −24.123 |"), ("README.md", "| Δ₁ | 15.00 | 9.886 | 10.402 | 10.375 |"),
         ("README.md", "| λ₁ | 7.76 | 3.080 | 3.023 | 3.0324 |")]
    return [("omega_1, M = 1", r1["omega1"], -21.05, 1e-2, t[:1]), ("omega_1, M = 3", r3["omega1"], -23.71, 1e-2, t[:1]),
            ("omega_1, M = 5", mean("omega1"), -24.1485, 1e-4, t[:1]),
            ("Delta_1, M = 1", D1(r1), 15.00, 1e-2, t[1:2]), ("Delta_1, M = 3", D1(r3), 9.886, 1e-3, t[1:2]),
            ("Delta_1, M = 5", sum(D1(r) for r in r5) / 3, 10.402, 1e-3, t[1:2]),
            ("lambda_1, M = 1", r1["lam1"], 7.76, 1e-2, t[2:]), ("lambda_1, M = 3", r3["lam1"], 3.080, 1e-3, t[2:]),
            ("lambda_1, M = 5", mean("lam1"), 3.023, 1e-3, t[2:]),
            ("fitted Delta_1", (float(m.group(1)) + float(m.group(2))) / 2, 10.375, 1e-3, t[1:2]),
            ("fitted omega_1", (float(m.group(3)) + float(m.group(4))) / 2, -24.123, 1e-3, t[:1])]


@check
def gamma_slope():
    line = next(l for l in open(os.path.join(ROOT, "hp/data/local/gamma_compare.txt"))
                if l.startswith("D >= 30") and "fixed and 9 powers" in l)
    a1 = float(re.search(r"a1 = ([0-9.]+)", line).group(1))
    return [("lambda = 2 + a1/n (D >= 30, 9 powers, lambda_inf = 2 fixed)", a1, 3.0324, 1e-4,
             [("README.md", "3.0324"), ("GAMMA.md", "3.0324")]),
            ("gamma = 1/2 - (a1/4)/n", a1 / 4, 0.758, 1e-3, [("README.md", "0.758/n")])]


@check(dps=60)
def gamma_large_limit(shift="0", log="0"):
    """GAMMA.md 1.2 and README: lambda(infinity) and the 1/n coefficients from the large-D readings (hp/data/gamma_form_s.csv),
    by Neville's scheme and Newton's divided differences here, where hp/gamma_form_s_fit.py solves linear systems. The spread
    is over all readings and all but one of the ends. A term of size 1 outside the series is read the same way: the size at
    which its spread equals the readings' own, times its shift, is the most it could hide. shift moves the reading at the
    highest D and log adds log * log(n)/n^2 to every reading: the controls"""
    import csv
    import mpmath as mp
    rows = list(csv.DictReader(open(os.path.join(ROOT, "hp/data/gamma_form_s.csv"))))
    pts = [(1 / (mp.mpf(r["D"]) - 2), mp.mpf(r["lam"]) - 2) for r in rows if float(r["D"]) >= 250]
    pts = [(x, y + mp.mpf(log) * -mp.log(x) * x ** 2 + (mp.mpf(shift) if i == len(pts) - 1 else 0)) for i, (x, y) in enumerate(pts)]

    def at0(p):
        x, t = [a for a, _ in p], [b for _, b in p]
        for k in range(1, len(p)):
            t = [(x[i] * t[i + 1] - x[i + k] * t[i]) / (x[i] - x[i + k]) for i in range(len(t) - 1)]
        return t[0]

    def four(p):
        return [at0(q) for q in (p, p[1:], p[:-1], p[1:-1])]
    own = four(pts)
    spread = max(own) - min(own)
    x, d = [a for a, _ in pts], [b for _, b in pts]
    for k in range(1, len(pts)):
        for i in range(len(pts) - 1, k - 1, -1):
            d[i] = (d[i] - d[i - 1]) / (x[i] - x[i - k])
    c = [mp.mpf(0)]
    for i in range(len(pts) - 1, -1, -1):                      # c <- c (x - x_i) + d_i
        c = [(c[j - 1] if j else 0) - (x[i] * c[j] if j < len(c) else 0) + (d[i] if j == 0 else 0) for j in range(len(c) + 1)]
    hide, size = 0, {}
    for name, f in (("3/2", lambda u: u ** 1.5), ("5/2", lambda u: u ** 2.5), ("log1", lambda u: -mp.log(u) * u),
                    ("log2", lambda u: -mp.log(u) * u ** 2), ("log3", lambda u: -mp.log(u) * u ** 3)):
        v = four([(u, f(u)) for u, _ in pts])
        size[name] = spread / (max(v) - min(v))
        hide = max(hide, abs(v[0]) * size[name])
    G, R = "GAMMA.md", "README.md"
    ser = [(R, "λ = 2 + 3.0324521676/n − 34.381300/n² + …"), (G, "\\lambda = 2 + \\frac{3.0324521676}{n} - \\frac{34.381300}{n^2} + \\frac{525.829}{n^3}")]
    lim = [(G, "λ∞ = 2 to about 10⁻²³, and γ∞ = 1/2 to about 3×10⁻²⁴"), (R, "γ∞ = 1/2 to about 3×10⁻²⁴"), ("LARGE_D.md", "data: 1/2 to 3×10⁻²⁴")]
    return [("large-D gamma readings", len(rows), 35, 1, [(R, "35 points, D = 74–32,000"), (G, "35 values from D 74 to 32000")]),
            ("lambda_inf - 2, all readings, in 1e-24", float(own[0] * 10 ** 24), 2.0, 0.1, [(G, "gives λ∞ − 2 = 2.0×10⁻²⁴")]),
            ("its largest change over the four fits, in 1e-24", float(max(abs(v - own[0]) for v in own) * 10 ** 24), 5.1, 0.1, [(G, "moves it by at most 5.1×10⁻²⁴")]),
            ("lambda_1", float(c[1]), 3.0324521676, 1e-10, ser), ("lambda_2", float(c[2]), -34.381300, 1e-6, ser),
            ("lambda_3", float(c[3]), 525.829, 1e-3, ser),
            ("gamma's 1/n coefficient", float(-c[1] / 4), -0.7581130419, 1e-10, [(G, "\\frac{0.7581130419}{n}")]),
            ("log(n)/n^2 hidden, in 1e-14", float(size["log2"] * 10 ** 14), 3, 1, [(G, "log(n)/n² of size 3×10⁻¹⁴")]),
            ("n^(-3/2) hidden, in 1e-16", float(size["3/2"] * 10 ** 16), 5, 1, [(G, "n^(−3/2) of 5×10⁻¹⁶")]),
            ("largest hidden shift of lambda_inf, in 1e-23", float(hide * 10 ** 23), 1.1, 0.1, [(G, "above 1.1×10⁻²³")] + lim)]


@check
def gamma_large_forecasts(swap=False):
    """GAMMA.md 1.2: the forecasts of hp/data/gamma_form_s_forecast.csv against the readings of hp/data/gamma_form_s.csv: how many
    readings had one, how many fell inside their bar, and the largest miss against the 1e-15 bars. swap scores each forecast
    against the next reading"""
    import csv
    from decimal import Decimal
    lam = {r["D"]: Decimal(r["lam"]) for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/gamma_form_s.csv")))}
    if swap:
        lam = dict(zip(lam, list(lam.values())[1:] + list(lam.values())[:1]))
    fc = [(lam[r["D"]] - Decimal(r["lam"]), Decimal(r["bar"])) for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/gamma_form_s_forecast.csv"))) if r["D"] in lam]
    tight = [abs(m) for m, b in fc if b == Decimal("1e-15")]
    G = "GAMMA.md"
    return [("forecasts of large-D gamma readings", len(fc), 21, 1, [(G, "holds 21 forecasts\nfor 17 of the 35 readings")]),
            ("of them inside their bar", sum(abs(m) <= b for m, b in fc), 20, 1, [(G, "20 fell inside the bar")]),
            ("forecasts with a bar of 1e-15", len(tight), 11, 1, [(G, "Eleven of the\nbars were 10⁻¹⁵")]),
            ("their largest miss, in 1e-18", float(max(tight) * 10 ** 18), 4.8, 0.1, [(G, "largest miss against them was 4.8×10⁻¹⁸")])]


def _gamma_fit_rows():
    """(D, lam) of the double-double gamma rows, one point per 0.5 in D, |F| <= 1e-20 (hp/data/gamma_dd.jsonl, hp/data/local/gamma_dd.jsonl)"""
    import numpy as np
    rows = {}
    for fn in ("hp/data/gamma_dd.jsonl", "hp/data/local/gamma_dd.jsonl"):
        for line in open(os.path.join(ROOT, fn)):
            r = json.loads(line)
            if r.get("lam"):
                rows[round(r["D"], 6)] = r
    good = []
    for d in sorted(rows):
        if rows[d]["F"] <= 1e-20 and all(abs(d - e) >= 0.5 for e in good):
            good.append(d)
    return np.array(good), np.array([rows[d]["lam"] for d in good])


GAMMA_FIT_TXT = [("GAMMA.md", "| 2.4×10⁻⁴ | 6.7×10⁻⁵ | 1.9×10⁻⁵ | 5.5×10⁻⁶ | (1.6 ± 3.1)×10⁻⁶ |")]
GAMMA_FIT_Q = ((4, 2.4e-4, 1e-5), (5, 6.7e-5, 1e-6), (6, 1.9e-5, 1e-6), (7, 5.5e-6, 1e-7), (8, 1.6e-6, 1e-7))


def _gamma_fit_items(fit, how):
    return [(f"lambda_inf - 2, D >= 30, {k} powers ({how})", fit[k][0], q, u, GAMMA_FIT_TXT) for k, q, u in GAMMA_FIT_Q] + \
           [(f"standard error of lambda_inf - 2, D >= 30, 8 powers (s >= 3e-11) ({how})", fit[8][1], 3.1e-6, 1e-7, GAMMA_FIT_TXT)]


@check
def gamma_free_fit():
    """README: lambda_inf - 2 of the free fits in powers of 1/n to D >= 30 (four to eight powers) and the standard error of the last,
    from the double-double gamma rows. Recomputed here by mpmath at 60 digits on the exact columns (n0/n)^p, with no float64 anywhere
    (neither numpy's lstsq nor an SVD: cond(A'A) is 2e17 at 8 powers, past float64's 1e16, so the last digit of a float64 error is
    rounding: 2.2e-6 stored, 2.4e-6 on numpy 2.5.4 when it was inv(A'A); the exact value is 3.06e-6). The error is s sqrt((A'A)^-1_00)
    with s the larger of the rms residual over the degrees of freedom and the 3e-11 scatter of four states at D = 61.02, the rule of
    gamma_compare.fit_lam, which goes through la.lstsq (gamma_free_fit_la). The fit is one point per 0.5 in D, |F| <= 1e-20."""
    import mpmath as mp
    mp.mp.dps = 60
    D, lam = _gamma_fit_rows()
    m = D >= 30
    n = D[m] - 2
    b = mp.matrix([mp.mpf(float(v)) for v in lam[m]])
    fit = {}
    for k in range(4, 9):
        A = mp.matrix(int(m.sum()), k + 1)
        for i in range(int(m.sum())):
            u = mp.mpf(float(n.min())) / mp.mpf(float(n[i]))
            for p in range(k + 1):
                A[i, p] = u ** p
        x, _ = mp.qr_solve(A, b)
        r = b - A * x
        s = max(mp.sqrt(sum(v ** 2 for v in r) / (int(m.sum()) - k - 1)), mp.mpf("3e-11"))
        fit[k] = (float(x[0] - 2), float(s * mp.sqrt(((A.T * A) ** -1)[0, 0])))
    return _gamma_fit_items(fit, "mpmath, exact columns")


@check
def gamma_free_fit_la():
    """the same numbers through the path that hp/gamma_compare.py takes (#1167): la.lstsq (multidouble 6.7.0's dd_lstsq, Householder QR
    and refinement in double-double, rounded once to float64) on float64 columns, the powers correctly rounded (la.fpow), with the
    standard error from its (A'A)^-1. Needs multidouble (requirements-dd.txt): without it the check is skipped with a notice"""
    import numpy as np
    sys.path.insert(0, os.path.join(ROOT, "solver", "proof"))
    import la
    try:
        la.multidouble()
    except ImportError as e:
        print(f"gamma_free_fit_la: skipped, {e}")
        return []
    D, lam = _gamma_fit_rows()
    m = D >= 30
    n = D[m] - 2
    fit = {}
    for k in range(4, 9):
        u = n.min() / n
        A = np.stack([np.ones(m.sum())] + [np.array([la.fpow(float(x), float(p)) for x in u]) for p in range(1, k + 1)], 1)
        f = la.lstsq(A, lam[m], cov=True)
        s = max(np.sqrt((f.resid ** 2).sum() / (m.sum() - k - 1)), 3e-11)
        fit[k] = (f.x[0] - 2, s * np.sqrt(f.cov[0, 0]))
    return _gamma_fit_items(fit, "la.lstsq, float64 columns")


@check
def five_harmonics():
    log = open(os.path.join(ROOT, "solver/inner_stokes/logs/hier_M5_full_schur.log")).read()
    x = re.findall(r"x \[([0-9.]+), ([0-9.]+),", log)[-1]
    A, wf = float(x[0]), float(x[1])
    return [("M = 5 omega/omega_inf", wf, 0.999228, 1e-6, [("README.md", "0.999228")]),
            ("M = 5 amplitude", A, 2.71858, 1e-5, [("notes/INNER_STOKES.md", "A = 2.71858")]),
            ("M = 5 Delta = Delta_inf / wf", DINF / wf, 1.64516, 1e-5, [("README.md", "Δ = 1.64516")]),
            ("M = 5 offset in Delta, percent", (1 / wf - 1) * 100, 0.077, 1e-3, [("README.md", "0.077% above")])]


@check
def certificate():
    sys.path.insert(0, os.path.join(ROOT, "solver", "proof"))
    import mutation_controls as MC
    from flint import arb
    import krawczyk as KR
    d = json.load(open(MC.RUNS))
    ok, K, margins = MC.assemble(d)
    items = [("Krawczyk margin in A (1e-9 box)", margins[0], 7.925e-10, 1e-13, [("proof/A_certify.md", "7.925×10⁻¹⁰")]),
             ("Krawczyk margin in omega", margins[1], 9.247e-10, 1e-13, [("proof/A_certify.md", "9.247×10⁻¹⁰")]),
             ("test passes on the 1e-9 box", int(ok), 1, 1, [])]
    # the quoted zero enclosure: the 1.3e-10 sub-box test (J over the 1e-9 box encloses J over any sub-box)
    lo = ("2.54214804760473", "0.776994013601194")
    hi = ("2.54214804762839", "0.776994013618254")
    txt = [("proof/A_certify.md", f"A \\in [{lo[0]},\\ {hi[0]}]")]
    Kp = sub_box_K(d, "1.3e-10", MC, KR, arb)
    for i, nm in enumerate(("A", "omega/omega_inf")):
        inside = bool(Kp[i].lower() >= arb(lo[i]) and Kp[i].upper() <= arb(hi[i]))
        items.append((f"quoted {nm} enclosure contains K(X') (outward rounding)", int(inside), 1, 1, txt))
    return items


@check
def lemma6b1():
    """proof/A_certify.md section 12: the disc covering of lemma 6b_1 (saved check of lemma6b1_cover.py)"""
    d = json.load(open(os.path.join(ROOT, "solver/proof/lemma6b1_check_1e-9.json")))
    discs = sum(r["discs"] for r in d["rows"])
    lam = max(r["Lam"] for r in d["rows"])
    steps = sum(r["steps"] for r in d["rows"]) + sum(leg["steps"] for leg in d["ray"])
    txt = [("proof/A_certify.md", "178 discs in 12 rows; contraction ≤ 0.439")]
    # the contraction is quoted as an upper bound: it may be rounded up, never down
    q = 0.439
    lam_ok = lam <= q and q - lam < 1e-3
    return [("lemma 6b1 discs", discs, 178, 1, txt),
            ("lemma 6b1 rows", len(d["rows"]), 12, 1, txt),
            (f"lemma 6b1 max contraction {lam:.6f} (quoted rounded up)", q if lam_ok else float("nan"), q, 1e-3, txt),
            ("lemma 6b1 Lohner steps (rows and ray)", steps, 6073, 1, [("proof/A_certify.md", "6073 Lohner steps")]),
            ("lemma 6b1 check passes", int(d["ok"]), 1, 1, [])]


def sub_box_K(d, h, MC, KR, arb):
    from flint import ctx
    ctx.prec = 320
    xhat = [arb(d["A"]), arb(d["wf"])]
    Dm1, Dp1 = MC.parse_acb(d["point"]["Dm1"]), MC.parse_acb(d["point"]["Dp1"])
    dDm1 = [MC.parse_acb(p) for p in d["box"]["dDm1"]]
    dDp1 = [MC.parse_acb(p) for p in d["box"]["dDp1"]]
    N, xs = KR.normalization(xhat, d["xi1"], prec=320)
    g_hat, JX = KR.g_from_states(Dm1, Dp1, dDm1, dDp1, N, xs)
    ok, K, _ = KR.krawczyk(xhat, g_hat, JX, [arb(h), arb(h)])
    assert ok, "the sub-box test must pass"
    return K


@check(dps=60)
def short_forms():
    """README "The formula", the shorter-forms table: the 40-61 three-term series and its margin, recomputed (a fast
    row: one range, one fit; the whole table takes about 15 minutes with short_forms.py)."""
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import dd_fits_mp as F
    import short_forms as S
    pts, _ = F.load_points()
    Ds = F.clean(pts, sorted(d for d in pts if 10 <= d <= 61.03), verbose=False)
    Dl = [d for d in Ds if 40 <= d <= 61]
    ev, _, _ = F.fit(pts, Dl, "1/D", 2)
    c = [float(v) for v in S.series_coeffs(ev, 3)]
    err = float(S.error_in_range(pts, Ds, ev, 40, 61))
    txt = [("notes/FORMULA_FORMS.md", "| 40–61 | 10⁻⁴ | 3 | 1.6450284 + 10.19239/D − 18.04099/D² | 5.7×10⁻⁶ |")]
    return [("40-61 c0", c[0], 1.6450284, 1e-7, txt), ("40-61 c1", c[1], 10.19239, 1e-5, txt),
            ("40-61 c2", c[2], -18.04099, 1e-5, txt), ("40-61 margin", err, 5.7e-6, 1e-7, txt)]


@check
def gamma_35():
    """README "Below D = 4": gamma(3.5) at M = 128 and its change from M = 96, from hp/data/delta_dd_lowD.csv (#628)"""
    import csv
    g = {int(r["M"]): float(r["gamma"]) for r in csv.DictReader(l for l in open(os.path.join(ROOT, "hp/data/delta_dd_lowD.csv"))
                                                                  if not l.startswith("#"))
         if abs(float(r["D"]) - 3.5) < 1e-9 and r["gamma"]}
    txt = [("notes/PUBLISHED_WORK.md", "At D = 3.5 the double-double solver gives γ = 0.3223856, which moves by 3.8×10⁻⁹ from M = 96 to 128")]
    return [("gamma(3.5) at M 128", g[128], 0.3223856, 1e-7, txt),
            ("gamma(3.5), M 96 to 128", g[128] - g[96], 3.8e-9, 1e-10, txt)]


@check
def solver_limits():
    """README, "How far each solver reaches": each solver's reach in hp/data/delta_all.csv, the quad-double corrector's
    last chain row, the fold's D* (hp/data/fold_259.csv) and the largest weak-pivot err (hp/plot_solver_limits.py)"""
    import csv
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import plot_solver_limits as P
    by, err = P.rows_by_solver()
    N = "README.md"
    return [("double-double's lowest D", min(by["dd"]), 3.043, 0.001, [(N, "reaches from D = 3.043 to 67.77")]),
            ("double-double's highest D", max(by["dd"]), 67.77, 0.01, [(N, "reaches from D = 3.043 to 67.77")]),
            ("the pinned runs' highest D", max(by["pinned"]), 73.27, 0.01, [(N, "and the pinned runs to 73.27")]),
            ("the quad-double corrector's last chain row", max(by["chain_q"]), 214.5, 0.1,
             [(N, "quad-double corrector from D 74 to 214.5")]),
            ("the chain's first row", min(by["chain_q"]), 74, 1, [(N, "quad-double corrector from D 74 to 214.5")]),
            ("the octo-double chain's reach", max(by["chain_o"]), 259.899, 0.001, [(N, "octo-double corrector carries it to 259.899")]),
            ("the fold's D*", P.fold_dstar(), 259.90, 0.01, [(N, "the fold of the discrete system at D* = 259.90")]),
            ("the largest weak-pivot err", max(e for _, e in err["chain_o"]), 1.5, 0.1, [(N, "rises to 1.5 at the fold")])]


@check
def chain_reach():
    """the README's reach of the large-D chain: a chain_fit row of hp/data/delta_all.csv at that D (#603)"""
    import csv
    rows = chain_fit_rows()
    D = max(float(r["D"]) for r in rows)
    txt = [("README.md", "an octo-double corrector carries it to 259.899")]
    return [("the chain's reach in the README, its highest chain_fit row", D, 259.899, 0.001, txt)]


@check
def jet_634():
    """notes/LARGE_D_WALL.md, "The chain's series past D 236" (#634): the stored predictions against the converged
    states, the series' changes under injected noise, a moved base and quad-double, the attempts' first moves, and the
    singularity's place (hp/data/jet_634.json, written by hp/jet_singularity.py summary from the raw-data repository's
    I634-mac and I603-win2 folders). Each value is compared as a mantissa at its quoted power of ten."""
    J = json.load(open(os.path.join(ROOT, "hp/data/jet_634.json")))
    W = "notes/LARGE_D_WALL.md"
    p, v = J["preds"], J["variants"]["245.1366"]
    m = lambda x, e: x / 10.0 ** e  # noqa: E731

    def rel(tag, k):
        return v[tag]["rel"][str(k)]
    acc = [a for a in J["attempts"] if a["accepted"] and a["a"] > 0.9]
    ref = {round(a["D0"], 2): a for a in J["attempts"] if not a["accepted"]}
    r13 = [r["radius_12"] for r in J["records"] if r["D0"] < 236.7]
    r14 = [r["radius_12"] for r in J["records"] if r["D0"] > 236.7]
    L = J["locate"]["236.6312"]
    B = J["records_beyond"]
    Bd = {round(r["D0"], 2): r for r in B}
    t_pred = [(W, "All 27 predictions err by 1.1×10⁻³¹ to 1.7×10⁻²⁹ at a ≥ 0.93")]
    t_tab = [(W, "| 5 | 1.876×10⁻¹² | 3.3×10⁻¹¹ | 5.3×10⁻²⁶ | 1.7×10⁻²⁶ | 5.3×10² | 3.9×10¹³⁹ |")]
    items = [
        ("predictions", p["n"], 27, 1, t_pred),
        ("prediction error at a >= 0.93, least", m(p["err_a1_min"], -31), 1.1, 0.1, t_pred),
        ("prediction error at a >= 0.93, most", m(p["err_a1_max"], -29), 1.7, 0.1, t_pred),
        ("prediction error at a <= 0.61, least", m(p["err_small_min"], -36), 2.5, 0.1, [(W, "by 2.5×10⁻³⁶ to 2.0×10⁻³⁵ at a ≤ 0.61")]),
        ("prediction error at a <= 0.61, most", m(p["err_small_max"], -35), 2.0, 0.1, [(W, "by 2.5×10⁻³⁶ to 2.0×10⁻³⁵ at a ≤ 0.61")]),
        ("middle orders' terms at a >= 0.93, least", m(p["mid_a1_min"], -14), 5.9, 0.1, [(W, "are 5.9×10⁻¹⁴ to\n4.35×10⁻¹³ at a ≥ 0.93")]),
        ("middle orders' terms at a >= 0.93, most", m(p["mid_a1_max"], -13), 4.35, 0.01, [(W, "are 5.9×10⁻¹⁴ to\n4.35×10⁻¹³ at a ≥ 0.93")]),
        ("least factor below the middle orders", m(p["factor_min"], 16), 2.6, 0.1, [(W, "within 1/(2.6×10¹⁶) of them")]),
        ("reproduced norms at D 236.63", J["repro"]["236.6312_N24"]["equal"], 25, 1, [(W, "equals the record at all 25 orders")]),
        ("injected noise, order 1", m(rel("inject_1e-80_1", 1), -19), 4.4, 0.1, [(W, "| 1 | −1.69×10⁻⁴ | 4.4×10⁻¹⁹ | 9.9×10⁻³⁴ |")]),
        ("injected noise, order 5", m(rel("inject_1e-80_1", 5), -11), 3.3, 0.1, t_tab),
        ("injected noise, order 8", m(rel("inject_1e-80_1", 8), -11), 3.6, 0.1, [(W, "| 8 | 6.73×10⁻¹⁵ | 3.6×10⁻¹¹ |")]),
        ("base at 1.6e-60, order 5", m(rel("pert_1e-74_1", 5), -26), 5.3, 0.1, t_tab),
        ("base at 1.6e-60, order 8", m(rel("pert_1e-74_1", 8), -25), 5.7, 0.1, [(W, "| 8 | 6.73×10⁻¹⁵ | 3.6×10⁻¹¹ | 5.7×10⁻²⁵ |")]),
        ("base at 5.0e-61, order 5", m(rel("pert_1e-74_2", 5), -26), 1.7, 0.1, t_tab),
        ("base at 1.6e-32, order 5", m(rel("pert_1e-60_1", 5), 2), 5.3, 0.1, t_tab),
        ("quad-double, order 1", m(rel("qd", 1), 17), 6.5, 0.1, [(W, "It is wrong by 6.5×10¹⁷ at order 1")]),
        ("quad-double, order 5", m(rel("qd", 5), 139), 3.9, 0.1, t_tab),
        ("residual of the base moved at 1e-74, seed 1", m(v["pert_1e-74_1"]["info"]["dF_max"], -60), 1.6, 0.1, [(W, "base at max\\|F\\| 1.6×10⁻⁶⁰")]),
        ("move at 1e-74, seed 1", m(v["pert_1e-74_1"]["info"]["dz_max"], -48), 5.6, 0.1, [(W, "the move is 5.6×10⁻⁴⁸ (seed 1)")]),
        ("move at 1e-74, seed 2", m(v["pert_1e-74_2"]["info"]["dz_max"], -48), 1.8, 0.1, [(W, "or 1.8×10⁻⁴⁸\n  (seed 2)")]),
        ("move at 1e-60", m(v["pert_1e-60_1"]["info"]["dz_max"], -34), 5.6, 0.1, [(W, "10⁻⁶⁰ the move is 5.6×10⁻³⁴ and the residual 1.6×10⁻³²")]),
        ("residual at 1e-60", m(v["pert_1e-60_1"]["info"]["dF_max"], -32), 1.6, 0.1, [(W, "10⁻⁶⁰ the move is 5.6×10⁻³⁴ and the residual 1.6×10⁻³²")]),
        ("accepted first moves, least", m(min(a["dz"] for a in acc), -31), 1.1, 0.1, [(W, "| accepted at a > 0.9 (13) | 1.1×10⁻³¹ to 1.7×10⁻²⁹ |")]),
        ("accepted first moves, most", m(max(a["dz"] for a in acc), -29), 1.7, 0.1, [(W, "| accepted at a > 0.9 (13) | 1.1×10⁻³¹ to 1.7×10⁻²⁹ |")]),
        ("accepted attempts at a > 0.9", len(acc), 13, 1, [(W, "| accepted at a > 0.9 (13) |")]),
        ("refused at D 236.13, first move", m(ref[236.13]["dz"], -31), 7.7, 0.1, [(W, "| refused, base D 236.13, a = 1 | 7.7×10⁻³¹ |")]),
        ("refused at D 240.12, first move", m(ref[240.12]["dz"], -33), 4.9, 0.1, [(W, "| refused, base D 240.12, a = 0.763 | 4.9×10⁻³³ |")]),
        ("refused at D 244.64, after the first move", m(ref[244.64]["F1"], -24), 1.4, 0.1, [(W, "| refused, base D 244.64, a = 1 | 6.2×10⁻³⁰ | 2.6×10⁻³³ | 1.4×10⁻²⁴ |")]),
        ("root test to D 236.63, least", min(r13), 7.1, 0.1, [(W, "7.1 to 7.9 at the 13 bases from D 225.13 to 236.63")]),
        ("root test to D 236.63, most", max(r13), 7.9, 0.1, [(W, "7.1 to 7.9 at the 13 bases from D 225.13 to 236.63")]),
        ("root test from D 237.13, least", min(r14), 7.3, 0.1, [(W, "7.3 to 9.7 at the 14 bases from D 237.13 to\n245.14")]),
        ("root test from D 237.13, most", max(r14), 9.7, 0.1, [(W, "7.3 to 9.7 at the 14 bases from D 237.13 to\n245.14")]),
        ("rows with a stable pole at D 236.63", L["rows_found"], 17, 1, [(W, "Of the 24 rows with the largest |z_8|, 17 have a stable Padé pole")]),
        ("their |s|, least", L["rows_abs"][0], 8.3, 0.1, [(W, "at |s| = 8.3 to 9.7 (median 8.75)")]),
        ("their |s|, median", L["rows_abs"][1], 8.75, 0.01, [(W, "at |s| = 8.3 to 9.7 (median 8.75)")]),
        ("their |s|, most", L["rows_abs"][2], 9.7, 0.1, [(W, "at |s| = 8.3 to 9.7 (median 8.75)")]),
        ("their argument, median", L["rows_arg"][1], 86.6, 0.1, [(W, "59° to 113° (median 86.6°)")]),
        ("their argument, least", L["rows_arg"][0], 59, 1, [(W, "59° to 113° (median 86.6°)")]),
        ("their argument, most", L["rows_arg"][2], 113, 1, [(W, "59° to 113° (median 86.6°)")]),
        ("accepted steps' convergence, least", m(min(a["F_conv"] for a in J["attempts"] if a["accepted"]), -96), 2.85, 0.01,
         [(W, "#603's accepted steps converged to\n  2.85×10⁻⁹⁶ to 2.6×10⁻⁶²")]),
        ("accepted steps' convergence, most", m(max(a["F_conv"] for a in J["attempts"] if a["accepted"]), -62), 2.6, 0.1,
         [(W, "#603's accepted steps converged to\n  2.85×10⁻⁹⁶ to 2.6×10⁻⁶²")]),
        ("quad-double's rounding as an injection", m(1e-80 * rel("qd", 1) / rel("inject_1e-80_1", 1), -44), 1.5, 0.1,
         [(W, "Quad-double rounds like an injection of\n  1.5×10⁻⁴⁴")]),
        ("octo-double's rounding as an injection", m(2.0 ** -212 * 1e-80 * rel("qd", 1) / rel("inject_1e-80_1", 1), -108), 2, 1,
         [(W, "rounds like one of about 2×10⁻¹⁰⁸")]),
        ("octo-double's rounding in z_5..z_8", m(max(rel("inject_1e-80_1", k) for k in (5, 6, 7, 8)) * 2.0 ** -212 * rel("qd", 1)
                                                 / rel("inject_1e-80_1", 1), -39), 8, 1, [(W, "That would move z_5 to z_8 by\n  8×10⁻³⁹ at most")]),
        ("od series at D 245.14, norms equal to the record", J["od_vs_record"]["245.1366"]["equal"]
         + J["od_vs_record"]["245.1366"]["pivots_equal"], 10, 1, [(W, "Its od series at D 245.14 equals #603's record at orders 0 to 8 bit for bit")]),
        ("od series at D 243.64, norms equal to the record", J["od_vs_record"]["243.6366"]["equal"]
         + J["od_vs_record"]["243.6366"]["pivots_equal"], 10, 1, [(W, "At D 243.64 the od series equals\n#603's record at orders 0 to 8 bit for bit")]),
        ("driver against anm_run.py at D 236.63", int(J["driver"]["236.6312"]), 1, 1,
         [(W, "At D 236.63 the driver's od series equals `anm_run.py`'s 24-order series in every part of every entry")]),
        ("move at D 236.63", m(J["variants"]["236.6312"]["pert_1e-74_1"]["info"]["dz_max"], -51), 1.2, 0.1,
         [(W, "moves that base by 1.2×10⁻⁵¹ and leaves max|F| at 9.4×10⁻⁶⁹")]),
        ("residual at D 236.63", m(J["variants"]["236.6312"]["pert_1e-74_1"]["info"]["dF_max"], -69), 9.4, 0.1,
         [(W, "moves that base by 1.2×10⁻⁵¹ and leaves max|F| at 9.4×10⁻⁶⁹")]),
        ("change at D 236.63", m(J["variants"]["236.6312"]["pert_1e-74_1"]["rel_max_5_8"], -35), 1.1, 0.1,
         [(W, "z_8 by 1.1×10⁻³⁵ at most")]),
        ("quad-double at D 236.63, order 1", m(J["variants"]["236.6312"]["qd"]["rel"]["1"], 15), 1.6, 0.1,
         [(W, "the quad-double series is wrong by 1.6×10¹⁵ at order 1")]),
        ("quad-double at D 243.64, order 1", m(J["variants"]["243.6366"]["qd"]["rel"]["1"], 16), 1.4, 0.1,
         [(W, "is wrong by 1.4×10¹⁶ at order 1")]),
        ("change per unit residual at D 236.63", m(J["variants"]["236.6312"]["pert_1e-74_1"]["rel_max_5_8"]
                                                  / J["variants"]["236.6312"]["pert_1e-74_1"]["info"]["dF_max"], 33), 1.2, 0.1,
         [(W, "1.2×10³³ at D 236.63 to 3.7×10³⁵ at D 245.14")]),
        ("change per unit residual at D 245.14", m(v["pert_1e-74_1"]["rel_max_5_8"] / v["pert_1e-74_1"]["info"]["dF_max"], 35), 3.7, 0.1,
         [(W, "1.2×10³³ at D 236.63 to 3.7×10³⁵ at D 245.14")]),
        ("D 245.14, rows with a stable pole (16 orders)", J["locate"]["245.1366"]["rows_found"], 24, 1,
         [(W, "For the same 24 rows, they give stable Padé poles")]),
        ("D 245.14, |s| least (16 orders)", J["locate"]["245.1366"]["rows_abs"][0], 5.6, 0.1, [(W, "at |s| = 5.6 to 7.0 (median 6.7)")]),
        ("D 245.14, |s| median (16 orders)", J["locate"]["245.1366"]["rows_abs"][1], 6.7, 0.1, [(W, "at |s| = 5.6 to 7.0 (median 6.7)")]),
        ("D 245.14, |s| most (16 orders)", J["locate"]["245.1366"]["rows_abs"][2], 7.0, 0.1, [(W, "at |s| = 5.6 to 7.0 (median 6.7)")]),
        ("D 245.14, argument least", J["locate"]["245.1366"]["rows_arg"][0], 9, 1, [(W, "arguments 9° to 107°\n(median 42°)")]),
        ("D 245.14, argument median", J["locate"]["245.1366"]["rows_arg"][1], 42, 1, [(W, "arguments 9° to 107°\n(median 42°)")]),
        ("D 245.14, argument most", J["locate"]["245.1366"]["rows_arg"][2], 107, 1, [(W, "arguments 9° to 107°\n(median 42°)")]),
        ("D 245.14, root tests least", min(J["locate"]["245.1366"]["root_rows"]), 6.1, 0.1, [(W, "root tests of 6.1 to 8.0")]),
        ("D 245.14, root tests most", max(J["locate"]["245.1366"]["root_rows"]), 8.0, 0.1, [(W, "root tests of 6.1 to 8.0")]),
        ("D 245.14, 16 orders equal to the record", J["repro"]["245.1366_N16"]["equal"], 17, 1, [(W, "they equal the record's 17\nnorms")]),
        ("D 236.63 at 16 orders, |s| least", J["locate"]["236.6312"]["rows_abs_16"][0], 5.3, 0.1, [(W, "D 236.63's series gives 5.3 to 6.3 (median\n5.7)")]),
        ("D 236.63 at 16 orders, |s| median", J["locate"]["236.6312"]["rows_abs_16"][1], 5.7, 0.1, [(W, "D 236.63's series gives 5.3 to 6.3 (median\n5.7)")]),
        ("D 236.63 at 16 orders, |s| most", J["locate"]["236.6312"]["rows_abs_16"][2], 6.3, 0.1, [(W, "D 236.63's series gives 5.3 to 6.3 (median\n5.7)")]),
        ("D 236.63 at 16 orders, argument median", J["locate"]["236.6312"]["rows_arg_16"][1], 88, 1, [(W, "at a median of 88°")]),
        ("records past D 245.64, root test to D 251.89, least", min(r["radius_12"] for r in B if r["D0"] < 251.9), 7.2, 0.1,
         [(W, "The root test over orders 12 to 24 stays 7.2 to 8.5 to D 251.89")]),
        ("records past D 245.64, root test to D 251.89, most", max(r["radius_12"] for r in B if r["D0"] < 251.9), 8.5, 0.1,
         [(W, "The root test over orders 12 to 24 stays 7.2 to 8.5 to D 251.89")]),
        ("root test at D 252.25", Bd[252.25]["radius_12"], 6.5, 0.1, [(W, "to 6.5 at D 252.25")]),
        ("root test at D 252.61", Bd[252.61]["radius_12"], 6.0, 0.1, [(W, "6.0 at D 252.61 and 5.3 to 5.6 from D 253.07 to 253.53")]),
        ("root test from D 253.07, least", min(r["radius_12"] for r in B if r["D0"] > 253), 5.3, 0.1,
         [(W, "6.0 at D 252.61 and 5.3 to 5.6 from D 253.07 to 253.53")]),
        ("root test from D 253.07, most", max(r["radius_12"] for r in B if r["D0"] > 253), 5.6, 0.1,
         [(W, "6.0 at D 252.61 and 5.3 to 5.6 from D 253.07 to 253.53")]),
        ("|z_4| at D 245.64", m(Bd[245.64]["z"][3], -11), 1.9, 0.1, [(W, "|z_4| grows from 1.9×10⁻¹¹ to 4.8×10⁻⁷")]),
        ("|z_4| at D 253.53", m(Bd[253.53]["z"][3], -7), 4.8, 0.1, [(W, "|z_4| grows from 1.9×10⁻¹¹ to 4.8×10⁻⁷")]),
        ("|z_3| at D 245.64", m(Bd[245.64]["z"][2], -9), 4.0, 0.1, [(W, "|z_3| from 4.0×10⁻⁹ to 2.1×10⁻⁶")]),
        ("|z_3| at D 253.53", m(Bd[253.53]["z"][2], -6), 2.1, 0.1, [(W, "|z_3| from 4.0×10⁻⁹ to 2.1×10⁻⁶")]),
        ("|z_2| at D 253.53", m(Bd[253.53]["z"][1], -6), 4.9, 0.1, [(W, "|z_2| from 1.1×10⁻⁶ to\n4.9×10⁻⁶")]),
        ("accepted steps from D 253.07, least", min(x for r in B if r["D0"] > 253 for x in r["a_accepted"]), 0.11, 0.01,
         [(W, "the accepted steps fall to 0.11 to 0.18")]),
        ("accepted steps from D 253.07, most", max(x for r in B if r["D0"] > 253 for x in r["a_accepted"]), 0.18, 0.01,
         [(W, "the accepted steps fall to 0.11 to 0.18")]),
        ("polish at D 245.14, start", m(J["polish"]["245.1366"]["F_start"], -67), 2.0, 0.1,
         [(W, "from max|F| 2.0×10⁻⁶⁷ to\n  7.9×10⁻⁹³ in two Newton steps, a move of 9.3×10⁻⁵³")]),
        ("polish at D 245.14, end", m(J["polish"]["245.1366"]["F_final"], -93), 7.9, 0.1,
         [(W, "from max|F| 2.0×10⁻⁶⁷ to\n  7.9×10⁻⁹³ in two Newton steps, a move of 9.3×10⁻⁵³")]),
        ("polish at D 245.14, Newton steps", J["polish"]["245.1366"]["n_steps"], 2, 1, [(W, "7.9×10⁻⁹³ in two Newton steps")]),
        ("polish at D 245.14, first move", m(J["polish"]["245.1366"]["moves"][0], -53), 9.3, 0.1, [(W, "a move of 9.3×10⁻⁵³")]),
        ("polish at D 245.14, change of z_5..z_8", m(v["polish"]["rel_max_5_8"], -31), 1.0, 0.1,
         [(W, "Its z_5 to z_8 differ from the stored base's by 1.0×10⁻³¹ at\n  most")]),
        ("Delta's root test at D 236.63", L["delta"]["root_radius"], 7.4, 0.1, [(W, "Δ's own series has no stable pole within 50, and its root test gives 7.4")]),
    ]
    return items


@check(dps=60)
def lam_gauge_table():
    """notes/MODE_COUNT.md section 10: lam_g(D) from hp/data/lam_gauge.csv (hp/lam_gauge.py table), the D = 4 check
    against Reiterer and Trubowitz's constants (as solver/rt/mu_check.py holds them), the identity's three D (the CSV's
    lam_RT), the same-D spreads, the fit's top and the frontier, the extrema of mu and n(1 - lam_g), and the reference
    fit's residuals and the superseded I461 states' offsets (hp/lam_gauge_fit.py; the slow fit selection is
    full_lam_gauge)."""
    import csv
    import mpmath as mp
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    dps = mp.mp.dps
    import lam_gauge_fit as LF
    mp.mp.dps = dps
    N = "notes/MODE_COUNT.md"
    with mp.workdps(60):
        rows = list(csv.DictReader(x for x in open(os.path.join(ROOT, "hp/data/lam_gauge.csv")) if not x.startswith("#")))
        bb = [r for r in rows if r["role"] == "backbone"]
        at = lambda D: [r for r in bb if abs(float(r["D"]) - D) < 1e-6][0]
        src = open(os.path.join(ROOT, "solver/rt/mu_check.py")).read()
        mu_rt = mp.mpf(re.search(r'MU_RT = mp.mpf\("([0-9.]+)"\)', src).group(1))
        k_rt = mp.mpf(re.search(r'K_RT = mp.mpf\("([0-9.]+)"\)', src).group(1))
        l4 = mp.mpf(at(4.0)["lam_g"])
        d4 = float(l4 - 4 * mp.pi * mu_rt / (2 * k_rt))
        ident = []
        for D in (15.0, 20.043653, 40.020065):
            r = [x for x in rows if x["lam_RT"] and abs(float(x["D"]) - D) < 1e-6][0]
            ident.append(float(abs(mp.mpf(r["lam_g"]) - mp.mpf(r["lam_RT"])) / mp.mpf(r["lam_g"])))
        top = bb[-1]
        ltop = mp.mpf(top["lam_g"])
        ntop = mp.mpf(top["D_str"]) - 2
        # the top of section 10.4's fit (lam_gauge_fit.DMAX), which the README quotes
        fit = at(float(LF.DMAX))
        lfit = mp.mpf(fit["lam_g"])
        nfit = mp.mpf(fit["D_str"]) - 2
        past = len([r for r in bb if mp.mpf(r["D_str"] or r["D"]) > LF.DMAX])
        nl = lambda r: (mp.mpf(r["D_str"] or r["D"]) - 2) * (1 - mp.mpf(r["lam_g"]))
        mumin = min((r for r in bb if 30 < float(r["D"]) < 50), key=lambda r: mp.mpf(r["mu"]))
        mumax = max((r for r in bb if float(r["D"]) > 50), key=lambda r: mp.mpf(r["mu"]))
        nlmax = max(bb, key=nl)
        # 0 where mu stays above its D 38 minimum past D 50, so that the item fails rather than raises
        below = next((float(r["D"]) for r in bb if float(r["D"]) > 50 and mp.mpf(r["mu"]) < mp.mpf(mumin["mu"])), 0.0)
        groups = {}
        for r in rows:
            groups.setdefault(round(float(r["D"]), 6), []).append(r)
        spread = lambda g: float(max(mp.mpf(r["lam_g"]) for r in g) - min(mp.mpf(r["lam_g"]) for r in g))
        multi = [g for g in groups.values() if len(g) > 1]
        ch603 = [g for g in multi if {r["kind"] for r in g} == {"chain"} and any("I603-" in r["state"] for r in g)]
        ch461 = [g for g in multi if {r["kind"] for r in g} == {"chain"} and all("I461-" in r["state"] for r in g)]
        chain = max(spread(g) for g in ch603)
        chain461 = max((spread(g) for g in ch461), default=0.0)
        pins = [g for g in multi if {r["kind"] for r in g} == {"pinned"}]
        pinned = max(spread(g) for g in pins)
        m4 = {r["M"]: mp.mpf(r["lam_g"]) for r in rows if "d4hm15_D4.0000" in r["state"]}
    with mp.workdps(40):
        pts = LF.backbone()
        ts = [1 / (D - 2) for D, _ in pts]
        c, _ = LF.lsq(ts, [y for _, y in pts], LF.REF_DEG, fixed0=mp.mpf(1))
        res = [(float(D), float(y - mp.polyval(c[::-1], t))) for (D, y), t in zip(pts, ts)]
        sup = [(float(D), float(e)) for D, e, _ in LF.superseded(c)]
    rms = lambda v: (sum(x * x for x in v) / len(v)) ** 0.5
    low = [rms([e for D, e in res if lo <= D < hi]) for lo, hi in LF.BANDS if hi <= 226]
    high = rms([e for D, e in res if D >= 226])
    worst = max(res, key=lambda x: abs(x[1]))
    early = max(abs(e) for D, e in sup if D <= 238.76)
    late = [e for D, e in sup if D > 238.76]
    t_res = [(N, "have an rms of 1.7×10⁻¹⁴ to"), (N, "6.8×10⁻¹⁴ in every band of D below 226, and 2.1×10⁻¹³ above it")]
    t_sup = [(N, "are off by −5.1×10⁻¹² to 2.5×10⁻¹⁰"), (N, "those up to D = 238.76 are within 1.2×10⁻¹²")]
    t_fit = [(N, "D = 4 to 0.97115850 at D = 244.64, the top of 10.4's fit")]
    t_top = [(N, "and to 0.97285094 at D = 259.74, #603's last chain state")]
    t_min = [(N, "local minimum near D = 38.02\n(0.12910162 there)")]
    t_max = [(N, "maximum near D = 256.01 (0.13031003)")]
    t_nl = [(N, "n(1 − λ_g) one near D = 258.60 (7.0321072)")]
    t_ch = [(N, "| 14 | 3.8×10⁻¹³ at D = 237.13 |")]
    t_461 = [(N, "| 9 | 6.0×10⁻²⁰ at D = 223.13 |")]
    t_pin = [(N, "| 161 | 1.6×10⁻¹⁴ |")]
    return [("lam_g at D 4", float(l4), 0.6138552748, 1e-10, [(N, "rises from 0.6138552748 at"), (N, "Martín-García give (arXiv:2507.07636), 0.6138552748")]),
            ("lam_g(4) - 4 pi mu_RT/(2 K_RT)", d4, 2.7e-27, 1e-28,
             [(N, "against 4πμ_RT/(2K_RT) | 2.7×10⁻²⁷ |"), (N, "constants to 2.7×10⁻²⁷")]),
            ("identity D 15", ident[0], 2.5e-23, 1e-24, [(N, "| 2.5×10⁻²³ relative |")]),
            ("identity D 20.04", ident[1], 1.7e-21, 1e-22, [(N, "| 1.7×10⁻²¹ relative |")]),
            ("identity D 40.02", ident[2], 3.8e-16, 1e-17, [(N, "| 3.8×10⁻¹⁶ relative |")]),
            ("lam_g at the fit's top", float(lfit), 0.97115850, 1e-8, t_fit + [(N, "It rises to 0.97115850 at D = 244.64")]),
            ("the fit's top D", float(fit["D"]), 244.64, 0.01, t_fit + [(N, "10.4's fit stops at D = 244.64")]),
            ("n(1 - lam_g) at the fit's top", float(nfit * (1 - lfit)), 6.998004, 1e-6, [(N, "| 6.998004 |")]),
            ("chain states past the fit's top", past, 97, 1, [(N, "so the 97 chain states past it")]),
            ("lam_g at the frontier", float(ltop), 0.97285094, 1e-8, t_top),
            ("the frontier's D", float(top["D"]), 259.74, 0.01, t_top + [(N, "from D = 4 to 259.74")]),
            ("n(1 - lam_g) at the frontier", float(ntop * (1 - ltop)), 6.9974954, 1e-7, [(N, "| 6.9974954 |")]),
            ("mu at the frontier", float(mp.mpf(top["mu"])), 0.12743554, 1e-8, [(N, "0.12743554 at D = 259.74")]),
            ("states in the table", len(rows), 1621, 1, [(N, "holds 1621 stored states")]),
            ("backbone D", len(bb), 1371, 1, [(N, "at each of 1371 D")]),
            ("D of the mu minimum", float(mumin["D"]), 38.02, 0.01, t_min),
            ("mu at its minimum", float(mp.mpf(mumin["mu"])), 0.12910162, 1e-8, t_min),
            ("D of the mu maximum past 50", float(mumax["D"]), 256.01, 0.01, t_max),
            ("mu at that maximum", float(mp.mpf(mumax["mu"])), 0.13031003, 1e-8, t_max),
            ("D of the n(1 - lam_g) maximum", float(nlmax["D"]), 258.60, 0.01, t_nl),
            ("n(1 - lam_g) at its maximum", float(nl(nlmax)), 7.0321072, 1e-7, t_nl),
            ("first D past 50 with mu below its D 38 minimum", below, 259.05, 0.01,
             [(N, "value from D = 259.05 on")]),
            ("chain spread, #603 against I461", chain, 3.8e-13, 1e-14, t_ch),
            ("chain D, #603 against I461", len(ch603), 14, 1, t_ch),
            ("chain spread, I461 crawlB3 against crawlG", chain461, 6.0e-20, 1e-21, t_461),
            ("chain D, I461 crawlB3 against crawlG", len(ch461), 9, 1, t_461),
            ("pinned spread, 5 against 7", pinned, 1.6e-14, 1e-15, t_pin),
            ("pinned D", len(pins), 161, 1, t_pin),
            ("D 4, M 160 against 192", float(m4["160"] - m4["192"]), 1.6e-23, 1e-24,
             [(N, "M = 160 against 192 there: 1.6×10⁻²³")]),
            ("reference fit, smallest band rms below 226", min(low), 1.7e-14, 1e-15, t_res),
            ("reference fit, largest band rms below 226", max(low), 6.8e-14, 1e-15, t_res),
            ("reference fit, rms above 226", high, 2.1e-13, 1e-14, t_res),
            ("reference fit, largest residual", abs(worst[1]), 7.5e-13, 1e-14, [(N, "the largest, 7.5×10⁻¹³, at the last state")]),
            ("superseded, up to 238.76", early, 1.2e-12, 1e-13, t_sup),
            ("superseded, first offset past 238.76", late[0], -5.1e-12, 1e-13, t_sup),
            ("superseded, largest offset", max(late), 2.5e-10, 1e-11, t_sup)]


@check(dps=60)
def chain_dM_table():
    """notes/QUAD_DOUBLE.md 13.31: Delta and lam_g of the chain's pinned system at M = 48 against M = 32
    (hp/data/chain_dM.csv, hp/chain_dM.py table; #636), and its plants (hp/chain_dM.py PLANTED)"""
    import csv
    import mpmath as mp
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    N = "notes/QUAD_DOUBLE.md"
    rows = list(csv.DictReader(x for x in open(os.path.join(ROOT, "hp/data/chain_dM.csv")) if not x.startswith("#")))

    def at(role, rule, D, mutate=""):
        return [r for r in rows if r["role"] == role and r["rule"] == rule and r["mutate"] == mutate
                and abs(float(r["D"]) - D) < 1e-3][0]
    with mp.workdps(50):
        p20 = at("planted", "polish", 20.043653)
        # gamma_dd.py --M48's record at D 20.043653 (raw I271-macm3/gamma_dd.jsonl): Delta, Delta_lo, M48 Delta_diff
        known20 = sum(mp.mpf(x) for x in (2.1111402926144796, -2.625407535122099e-17, 1.6728161489881694e-20))  # floats
        off20 = float(mp.mpf(p20["Delta48"]) - known20)
    t80, p80 = at("planted", "tol", 80.0), at("planted", "polish", 80.0)
    src = open(os.path.join(ROOT, "hp/chain_dM.py")).read()
    known80 = float(re.search(r'name="chain80".*?dM=([-0-9.e]+)', src, re.S).group(1))
    t_pl = [(N, "| dd20: `up2_D20.0437`, no cut")]
    items = [("dd20: Delta(M 48) - Delta(M 32)", float(p20["dDelta_stored"]), 1.673e-20, 1e-23, t_pl + [(N, "| Δ(M 48) − Δ(M 32) = +1.673×10⁻²⁰ |")]),
             ("dd20: our Delta(M 48) below the record's", -off20, 4.4e-27, 1e-28, [(N, "| 4.4×10⁻²⁷ below the record's |")]),
             ("chain80, stop at tol: dDelta", float(t80["dDelta_stored"]), -5.647e-25, 1e-28, [(N, "| −2.376×10⁻²⁵ | −5.647×10⁻²⁵ | 10⁻²⁷ | fail |")]),
             ("chain80, stop at tol: max|F| at M 48", float(t80["F48"]), 6.0e-31, 1e-32, [(N, "The corrector stopped at max |F| 6.0×10⁻³¹")]),
             ("chain80, stop at tol: est", float(t80["est48"]), 3.3e-25, 1e-26, [(N, "One more Newton step moved Δ by\n  +3.3×10⁻²⁵ there")]),
             ("chain80, polish: dDelta", float(p80["dDelta_stored"]), -2.308e-25, 1e-28, [(N, "| −2.376×10⁻²⁵ | −2.308×10⁻²⁵ | 10⁻²⁷ | fail |"), (N, "| −2.309×10⁻²⁵ | −2.308×10⁻²⁵ | 10⁻²⁷ | pass |")]),
             ("chain80, polish: est", float(p80["est48"]), -2.6e-58, 1e-59, [(N, "it is −2.6×10⁻⁵⁸ at D 80")]),
             ("chain80: the plant's value on this build", known80, -2.309e-25, 1e-28, [(N, "Its M 48 difference is −2.309×10⁻²⁵ here")])]
    # the chain table: (role, D, the row's first cell, max|F| at M 32 and M 48, est, dDelta, dlam, their units)
    table = [("planted", 80.0, "| 80 (the plant) | `T138-win2/chain` |", 4.6e-52, 8.1e-52, -2.6e-58, -2.340e-25, 3.925e-26, 1e-29),
             ("chain", 100.0, "| 100 | `T138-win2/chain` |", 3.2e-49, 3.1e-49, 6.8e-58, 2.874e-25, 2.337e-26, 1e-29),
             ("chain", 150.0, "| 150 | `T138-win2/chain` |", 2.8e-41, 2.1e-41, 5.2e-51, 3.106e-25, 3.426e-27, 1e-30),
             ("chain", 200.0, "| 200, at the floor | `T138-win2/chain_o` |", 9.8e-29, 9.8e-29, -5.4e-21, -2.235e-19, 2.748e-22, 1e-25)]
    sup = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")

    def u(x, d):
        m, e = f"{x:.{d}e}".split("e")
        return f"{m.replace('-', '−')}×10{str(int(e)).translate(sup)}"
    for role, D, head, f32, f48, est, dd, dl, ul in table:
        r = at(role, "polish", D)
        cells = (f"{head} {u(f32, 1)} / {u(f48, 1)} | {'+' if est > 0 else ''}{u(est, 1)} | {'+' if dd > 0 else ''}{u(dd, 3)} | "
                 f"{'+' if dl > 0 else ''}{u(dl, 3)} |")
        txt = [(N, cells)]
        items += [(f"D {D}: max|F| at M 32", float(r["F32"]), f32, abs(f32) / 10, txt),
                  (f"D {D}: max|F| at M 48", float(r["F48"]), f48, abs(f48) / 10, txt),
                  (f"D {D}: est at M 48", float(r["est48"]), est, abs(est) / 10, txt),
                  (f"D {D}: Delta(M 48) - Delta(M 32)", float(r["dDelta"]), dd, abs(dd) / 1e3, txt),
                  (f"D {D}: lam_g(M 48) - lam_g(M 32)", float(r["dlam"]), dl, ul, txt)]
    da = chain_fit_rows()
    de = [float(r["err"]) for r in da if r["err"]]
    t_err = [(N, "all 343 chain_fit rows (1.4×10⁻¹⁵ to 1.5), so every row\nkeeps its err")]
    items += [("chain_fit rows with an err", len(de), 343, 1, t_err), ("smallest chain_fit err", min(de), 1.4e-15, 1e-16, t_err),
              ("largest chain_fit err", max(de), 1.5, 0.1, t_err),
              ("chain_fit rows without an err", len(da) - len(de), 0, 1, t_err)]
    with mp.workdps(50):
        offD = float(mp.mpf(at("controls", "polish", 20.043653, "D")["Delta48"]) - known20)
    items.append(("dd20 under --mutate=D: Delta(M 48) - the record's", offD, -4.307e-15, 1e-18,
                  [(N, "lies −4.307×10⁻¹⁵ from the record's, the plant fails")]))
    ramp = {r["eps"]: r for r in csv.DictReader(x for x in open(os.path.join(ROOT, "hp/data/chain_dM_ramp.csv"))
                                                if not x.startswith("#"))}
    move = float(mp.mpf(ramp["1e-12"]["c0_highest"]) - mp.mpf(ramp["0"]["c0_highest"]))
    t_ramp = [(N, "moves the top of their c₀ range by\n3.0×10⁻¹²")]
    items += [("ramp of 1e-12: the free c0's top moves", move, 3.0e-12, 1e-13, t_ramp),
              ("ramp 0: 1 - the free c0's top", 1 - float(ramp["0"]["c0_highest"]), 8.6e-11, 1e-12,
               [(N, "put c₀ below 1 by 8.6×10⁻¹¹ (notes/MODE_COUNT.md 10.5)")])]
    r240 = at("chain", "floor", 240.1244140625)
    t240 = [(N, "| 240.12, at the floor, against the stored state | `I603-win2/chain` | octo-double / 8.9×10⁻²⁸ | +7.1×10⁻²¹ | "
                "−1.602×10⁻²¹ | −4.697×10⁻²⁵ |")]
    items += [("D 240: max|F| at M 48", float(r240["F48"]), 8.9e-28, 1e-29, t240 + [(N, "max |F| 8.9×10⁻²⁸, with the LU's")]),
              ("D 240: est at M 48", float(r240["est48"]), 7.1e-21, 1e-22, t240),
              ("D 240: Delta(M 48) - Delta(stored)", float(r240["dDelta_stored"]), -1.602e-21, 1e-24, t240),
              ("D 240: lam_g(M 48) - lam_g(stored)", float(r240["dlam_stored"]), -4.697e-25, 1e-28, t240),
              ("D 240: M 48 start", float(r240["F48_start"]), 1.4e24, 1e23, [(N, "start from 1.4×10²⁴ to 5.0×10⁻¹⁹")]),
              ("D 240: M 48 start re-seeded", float(r240["F48_reseeded"]), 5.0e-19, 1e-20, [(N, "start from 1.4×10²⁴ to 5.0×10⁻¹⁹")])]
    r200 = at("chain", "polish", 200.0)
    items += [("D 200: the quad-double path's move at M 32", float(r200["M32_moved"]), 2.61e-19, 1e-21,
               [(N, "+2.61×10⁻¹⁹ from the stored state")]),
              ("D 200: M 48 against the stored state", float(r200["dDelta_stored"]), 3.74e-20, 1e-22,
               [(N, "solution lies +3.74×10⁻²⁰ from the stored state")]),
              ("D 200: M 48 start", float(r200["F48_start"]), 2.3e15, 1e14, [(N, "start from 2.3×10¹⁵ to 1.0×10⁻¹⁸")]),
              ("D 200: M 48 start re-seeded", float(r200["F48_reseeded"]), 1.0e-18, 1e-19, [(N, "start from 2.3×10¹⁵ to 1.0×10⁻¹⁸")])]
    t_tail = [(N, "the M = 32 states is 4.4×10⁻¹⁴ at D 80, 1.4×10⁻¹⁴ at D 100 and 2.1×10⁻¹⁵ at D 150")]
    items += [("tau tail k >= 28, D 80", float(p80["tail32_k28"]), 4.4e-14, 1e-15, t_tail),
              ("tau tail k >= 28, D 100", float(at("chain", "polish", 100.0)["tail32_k28"]), 1.4e-14, 1e-15, t_tail),
              ("tau tail k >= 28, D 150", float(at("chain", "polish", 150.0)["tail32_k28"]), 2.1e-15, 1e-16, t_tail),
              ("tau tail k >= 28, D 20", float(p20["tail32_k28"]), 7.1e-10, 1e-11, [(N, "dd20 plant) the tail is 7.1×10⁻¹⁰, and Δ moves only 1.7×10⁻²⁰")])]
    # D 61.026449: lam_g of the kfreeze-23 states at M 48 and M 64 (I252-mac), hp/data/lam_gauge.csv
    lg = list(csv.DictReader(x for x in open(os.path.join(ROOT, "hp/data/lam_gauge.csv")) if not x.startswith("#")))
    with mp.workdps(50):
        k23 = {r["M"]: mp.mpf(r["lam_g"]) for r in lg if "I252-mac/states/modecount_state_D61.0264_M" in r["state"]
               and r["state"].endswith(("M48_kf23_from_I212.npz", "M64_kf23.npz"))}
        d23 = float(abs(k23["48"] - k23["64"]))
    items.append(("D 61.03: kfreeze-23 lam_g, M 48 against M 64", d23, 6.5e-18, 1e-19, [(N, "λ_g moves 6.5×10⁻¹⁸")]))
    return items


@scoped
def full_lam_gauge():
    """notes/MODE_COUNT.md section 10.4: the fit selection on the real backbone and the planted test's T1, T6 and its
    control (hp/lam_gauge_fit.py; about a minute)."""
    import mpmath as mp
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    dps = mp.mp.dps
    import lam_gauge_fit as LF
    mp.mp.dps = dps
    N = "notes/MODE_COUNT.md"
    with mp.workdps(40):
        pts = LF.backbone()
        grid = [D for D, _ in pts]
        free, con = LF.fits(pts), LF.fits(pts, fixed0=mp.mpf(1))
        fs = {k: [float(x) for x in LF.summary(free, k)] for k in (0, 1, 2)}
        cs = {k: [float(x) for x in LF.summary(con, k)] for k in (1, 2, 3)}
        nf, nc = sum(f["sel"] for f in free), sum(f["sel"] for f in con)
        t1 = LF.planted_points("T1", grid)
        p_free, p_con = LF.fits(t1), LF.fits(t1, fixed0=mp.mpf(1))
        p0, p1 = LF.summary(p_free, 0), LF.summary(p_con, 1)
        q1 = LF.summary(LF.fits(LF.planted_points("T1", grid, sigma=5e-14), fixed0=mp.mpf(1)), 1)
        t6 = LF.summary(LF.fits(LF.planted_points("T6", grid)), 0)
        mu = LF.summary(LF.fits(LF.planted_points("T1", grid, c0=1 + mp.mpf("1e-5"))), 0)
    half = lambda v: float((v[2] - v[1]) / 2)
    t_c0 = [(N, "| c₀ | 0.99999999941 ± 9.2×10⁻⁸ | 1 |")]
    t_rng = [(N, "give c₀ from 0.99999981663 to 0.999999999914"), (N, "so 1 lies 8.6×10⁻¹¹ above the range")]
    t_con = [(N, "| c₁ | −7.41656 ± 1.6×10⁻⁴ | −7.4165644 ± 4.4×10⁻⁶ |"), (N, "| c₂ | 107.51 ± 0.12 | 107.5086 ± 0.0069 |"),
             (N, "| c₃ | | −1530 ± 5 |"), (N, "\\lambda_g = 1 - \\frac{7.4165644}{n} + \\frac{107.5086}{n^2} - \\frac{1530}{n^3}"),
             (N, "tends to 1 as 1 − 7.4165644/n + 107.5086/n² − 1530/n³")]
    return [("free c0, median", fs[0][0], 0.99999999941, 1e-11, t_c0),
            ("free c0, half-width", (fs[0][2] - fs[0][1]) / 2, 9.2e-8, 1e-9, t_c0 + [(N, "c₀ = 1 to 9.2×10⁻⁸")]),
            ("free c0, lowest", fs[0][1], 0.99999981663, 1e-11, t_rng),
            ("free c0, highest", fs[0][2], 0.999999999914, 1e-12, t_rng),
            ("1 - highest free c0", 1 - fs[0][2], 8.6e-11, 1e-12, t_rng),
            ("free fits kept", nf, 36, 1, [(N, "| c₀ free (36 fits) | c₀ = 1 (31 fits) |")]),
            ("c0 = 1 fits kept", nc, 31, 1, [(N, "| c₀ free (36 fits) | c₀ = 1 (31 fits) |")]),
            ("free c1", fs[1][0], -7.41656, 1e-5, t_con), ("free c1 half-width", (fs[1][2] - fs[1][1]) / 2, 1.6e-4, 1e-5, t_con),
            ("free c2", fs[2][0], 107.51, 0.01, t_con), ("free c2 half-width", (fs[2][2] - fs[2][1]) / 2, 0.12, 0.01, t_con),
            ("c1 at c0 = 1", cs[1][0], -7.4165644, 1e-7, t_con),
            ("c1 half-width", (cs[1][2] - cs[1][1]) / 2, 4.4e-6, 1e-7, t_con + [(N, "fit choices of 4.4×10⁻⁶, 0.0069 and 5")]),
            ("c2 at c0 = 1", cs[2][0], 107.5086, 1e-4, t_con),
            ("c2 half-width", (cs[2][2] - cs[2][1]) / 2, 0.0069, 1e-4, t_con),
            ("c3 at c0 = 1", cs[3][0], -1530, 10, t_con),
            ("c3 half-width", (cs[3][2] - cs[3][1]) / 2, 5, 1, t_con),
            ("T1 free c0 half-width", half(p0), 2.0e-7, 1e-8, [(N, "| 1 ± 2.0×10⁻⁷, holds 1 |")]),
            ("T1 c1 half-width", half(p1), 6.8e-6, 1e-7, [(N, "| −7.4 ± 6.8×10⁻⁶, holds −7.4 |")]),
            ("T1 c1 half-width, sigma 5e-14", half(q1), 3.4e-7, 1e-8, [(N, "| −7.4 ± 3.4×10⁻⁷, holds −7.4 |")]),
            ("T6 free c0", float(t6[0]), 1.000021, 1e-6, [(N, "| 1.000021 ± 1.6×10⁻⁵, 1 outside |")]),
            ("T6 free c0 half-width", half(t6), 1.6e-5, 1e-6, [(N, "| 1.000021 ± 1.6×10⁻⁵, 1 outside |")]),
            ("control: lowest c0", float(mu[1]), 1.0000100, 1e-7, [(N, "| 1.0000100 to 1.0000104, 1 outside")]),
            ("control: highest c0", float(mu[2]), 1.0000104, 1e-7, [(N, "| 1.0000100 to 1.0000104, 1 outside")])]


@check
def sigma_ms():
    """matter/SIGMA_DSS.md section 11: the sigma-model's Delta(eta) at D = 4 on the multishoot kernel (#639), from
    matter/sigma_ms/data/delta_eta.csv (tables.py), fit_min.json (fit_min.py), planted.csv (the planted check), planted_band.json and
    qd_floor.csv (qd_floor.py)"""
    S = "matter/SIGMA_DSS.md"
    d = os.path.join(ROOT, "matter/sigma_ms/data")
    import csv as _csv
    rows = {r["eta"]: r for r in _csv.DictReader(open(os.path.join(d, "delta_eta.csv")))}
    pl = {r["mutate"]: r for r in _csv.DictReader(open(os.path.join(d, "planted.csv"))) if r["M"] == "8"}
    fit = json.load(open(os.path.join(d, "fit_min.json")))
    sup = lambda x: x.replace("-", "−").translate(str.maketrans("0123456789−", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻"))  # noqa: E731
    sci = lambda v, p: (lambda m, e: f"{'−' if v < 0 else ''}{abs(float(m)):.{p}f}×10{sup(str(int(e)))}")(*f"{v:.{p}e}".split("e"))  # noqa: E731
    out = []
    table = {"5": "5", "6": "6", "7": "7", "8.5": "8.5", "10": "10", "14": "14", "20": "20", "inf": "∞"}
    for e, lab in table.items():
        r = rows[e]
        d32, d48, k39 = float(r["Delta_M32"]), float(r["Delta_M48"]), float(r["Delta_kc39"])
        dm, dk, kk = float(r["M48_minus_M32"]), float(r["best_minus_kc39"]), float(r["kc39_minus_kc23"])
        line = (f"| {lab} | {d32:.11f} | {d48:.11f} | {sci(dm, 2)} | {k39:.10f} | {sci(dk, 1)} | {sci(kk, 2)} |")
        t = [(S, line)]
        out += [(f"Delta({lab}), M 32", d32, float(f"{d32:.11f}"), 1e-11, t),
                (f"Delta({lab}), M 48", d48, float(f"{d48:.11f}"), 1e-11, t),
                (f"Delta({lab}), M 48 - 32", dm, float(f"{dm:.2e}"), 10 ** (math.floor(math.log10(abs(dm))) - 2), t),
                (f"Delta({lab}), sigdss k_c 39", k39, float(f"{k39:.10f}"), 1e-10, t),
                (f"Delta({lab}), M 48 - k_c 39", dk, float(f"{dk:.1e}"), 10 ** (math.floor(math.log10(abs(dk))) - 1), t),
                (f"Delta({lab}), k_c 39 - 23", kk, float(f"{kk:.2e}"), 10 ** (math.floor(math.log10(abs(kk))) - 2), t)]
    m64 = {e: float(rows[e]["M64_minus_M48"]) for e in rows if rows[e].get("M64_minus_M48")}
    t64 = [(S, f"M = 48 → 64 changes it by {sci(m64['inf'], 1)} at η = ∞ and {sci(m64['7'], 1)} at η = 7")]
    out += [("M 48 -> 64 at inf", m64["inf"], 2.5e-11, 0.1e-11, t64), ("M 48 -> 64 at 7", m64["7"], 9.5e-12, 0.1e-12, t64)]
    # the ratio of the M changes at eta = 7 and inf, and the fit's shift scaled by it (an estimate, as the notes say)
    rat = {e: m64[e] / float(rows[e]["M48_minus_M32"]) for e in ("7", "inf")}
    tr = [(S, "is −4.3×10⁻⁴ times the M = 32 → 48 one at both η = 7 and"),
          (S, "−7×10⁻⁷ in η_min and +9×10⁻¹² in Δ_min")]
    out += [("M change ratio at 7", rat["7"], -4.3e-4, 0.1e-4, tr), ("M change ratio at inf", rat["inf"], -4.3e-4, 0.1e-4, tr),
            ("projected eta_min shift", rat["7"] * fit["result"]["resolution_eta"], -7e-7, 1e-7, tr),
            ("projected Delta_min shift", rat["7"] * fit["result"]["resolution_Delta"], 9e-12, 1e-12, tr)]
    n, g, sh, dc, qs = pl["none"], pl["gamma"], pl["sigma_h"], pl["dropcol"], pl["qd_state"]
    tp = [(S, "to max |F| = 6.8×10⁻³²"), (S, "Newton reaches |F| = 9.9×10⁻³² in 7 steps, with max |z − z*| = 1.5×10⁻²⁹"),
          (S, "Δ − Δ* = 1.5×10⁻²⁹. Each of four controls")]
    out += [("planted max |F(z*)|", float(n["F_star"]), 6.8e-32, 0.1e-32, tp),
            ("planted Newton |F|", float(n["dd_F_last"]), 9.9e-32, 0.1e-32, tp),
            ("planted Newton steps", int(n["dd_newton_steps"]), 7, 1, tp),
            ("planted max |z - z*|", float(n["dd_err"]), 1.5e-29, 0.1e-29, tp),
            ("planted Delta - Delta*", float(n["dd_dDelta"]), 1.5e-29, 0.1e-29, tp),
            ("control gamma", float(g["dd_dDelta"]), -6.2e-12, 0.1e-12, [(S, "| Δ − Δ* = −6.2×10⁻¹² |")]),
            ("control sigma_h", float(sh["dd_dDelta"]), 1.3e-10, 0.1e-10, [(S, "| Δ − Δ* = 1.3×10⁻¹⁰ |")]),
            ("control dropcol", float(dc["dd_F_last"]), 1.65e-28, 0.01e-28, [(S, r"\|F\| = 1.65×10⁻²⁸ after 10 steps")]),
            ("control qd_state", float(qs["qd_F_last"]), 5.8e-33, 0.1e-33, [(S, r"\|F\| stops at 5.8×10⁻³³")]),
            ("planted quad-double |F|", float(n["qd_F_last"]), 1.3e-58, 0.1e-58, [(S, "reaches |F| = 1.3×10⁻⁵⁸")]),
            ("planted quad-double minus double-double", abs(float(n["qd_dDelta_dd"])), 1.7e-29, 0.1e-29,
             [(S, "within 1.7×10⁻²⁹ of the")])]
    p16 = [r for r in _csv.DictReader(open(os.path.join(d, "planted.csv"))) if r["M"] == "16" and r["mutate"] == "none"][0]
    t16 = [(S, "7 Newton steps, max |z − z*| = 2.0×10⁻²⁹, Δ − Δ* = −7.0×10⁻³⁰")]
    out += [("planted M 16 steps", int(p16["dd_newton_steps"]), 7, 1, t16),
            ("planted M 16 max |z - z*|", float(p16["dd_err"]), 2.0e-29, 0.1e-29, t16),
            ("planted M 16 Delta - Delta*", float(p16["dd_dDelta"]), -7.0e-30, 0.1e-30, t16)]
    band = json.load(open(os.path.join(d, "planted_band.json")))["D"]
    tb = [(S, r"max \|z − z\*\| 1.4×10⁻²⁹, \|ΔΔ\| 1.4×10⁻²⁹")]
    out += [("planted band D max |z - z*|", band["err"], 1.4e-29, 0.1e-29, tb),
            ("planted band D |Delta Delta|", abs(band["dDelta"]), 1.4e-29, 0.1e-29, tb)]
    qf = {(r["kernel"], r["state"]): r for r in _csv.DictReader(open(os.path.join(d, "qd_floor.csv")))}
    old, new = "4.2.1", "10.11.0"
    for lab, kernel, col, vals in [
            ("residual on multidouble 4.2.1, all rows", old, "F", (1.1e-58, 2.3e-41)),
            ("residual on multidouble 10.11.0, all rows", new, "F", (2.3e-41, 1.0e-58)),
            ("centre series' block, constants exact", new, "F_centre_exact", (6.1e-35, 6.1e-35)),
            ("centre series' block, D in double-double, the rest exact", new, "F_centre_D_dd", (1.8e-36, 1.8e-36))]:
        tq = [(S, f"| {lab} | {sci(vals[0], 1)} | {sci(vals[1], 1)} |")]
        out += [(f"{lab}, state of {st}", float(qf[kernel, st][col]), v, 10 ** (math.floor(math.log10(v)) - 1), tq)
                for st, v in zip((old, new), vals)]
    f32, f48, res = fit["32"]["summary"], fit["48"]["summary"], fit["result"]
    tf = [(S, "| η_min | 6.97851 | 6.98019 | 6.9801938 to 6.9801973 |"),
          (S, "| Δ_min | 0.45980938351 | 0.45980936174 | within 8×10⁻¹² |"),
          ("README.md", "minimum at η = 6.98019, with Δ = 0.45980936174"),
          ("notes/REVIEW_GHMG25.md", "minimum at η = 6.98019, Δ_min = 0.45980936174")]
    out += [("eta_min, M 32", f32["eta_min"], 6.97851, 1e-5, tf), ("eta_min, M 48", f48["eta_min"], 6.98019, 1e-5, tf),
            ("eta_min spread low", f48["spread_eta"][0], 6.9801938, 1e-7, tf),
            ("eta_min spread high", f48["spread_eta"][1], 6.9801973, 1e-7, tf),
            ("Delta_min, M 32", float(f32["Delta_min"]), 0.45980938351, 1e-11, tf),
            ("Delta_min, M 48", float(f48["Delta_min"]), 0.45980936174, 1e-11, tf),
            ("Delta_min spread", max(abs(x) for x in f48["spread_Delta"]), 8e-12, 1e-12, tf),
            ("fit residual, M 48", f48["residual"], 1.9e-16, 0.1e-16, [(S, "largest residual is 1.9×10⁻¹⁶")]),
            ("eta_min, M 48 - 32", res["resolution_eta"], 1.7e-3, 0.1e-3, [(S, "1.7×10⁻³ in η_min and −2.2×10⁻⁸ in Δ_min")]),
            ("Delta_min, M 48 - 32", res["resolution_Delta"], -2.2e-8, 0.1e-8, [(S, "1.7×10⁻³ in η_min and −2.2×10⁻⁸ in Δ_min")])]
    return out


@check
def sigma_lam():
    """matter/SIGMA_DSS.md section 11: the growth rates on the multishoot kernel (#918), from
    matter/sigma_ms/data/lam_D.csv (mode_table.py): the table's rows of the base states (M = 32, 21 nodes) from D 6
    to 11, each with sigdss's rate of the highest k_c at its point (the rows past D 11 are #928's, sigma_chain13)"""
    S = "matter/SIGMA_DSS.md"
    import csv as _csv
    rows = list(_csv.DictReader(open(os.path.join(ROOT, "matter/sigma_ms/data/lam_D.csv"))))
    sup = lambda x: x.replace("-", "−").translate(str.maketrans("0123456789−", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻"))  # noqa: E731
    sci = lambda v: (lambda m, e: f"{'−' if v < 0 else '+'}{abs(float(m)):.1f}×10{sup(str(int(e)))}")(*f"{v:.1e}".split("e"))  # noqa: E731
    best = {}
    for r in rows:
        if r["M"] != "32" or r["nodes"] != "21" or not 6 <= float(r["D"]) <= 11 or not r["lam"]:
            continue
        k = (r["eta"], float(r["D"]))
        if k not in best or "k_c 23" in r["sigdss"]:
            best[k] = r
    out = []
    for (eta, D), r in sorted(best.items(), key=lambda kv: (-float(kv[0][0]), kv[0][1])):
        lg, la, ga = float(r["lam_g"]), float(r["lam"]), float(r["gamma"])
        line = f"| {eta} | {D:g} | {lg:.9f} | {la:.9f} | {ga:.9f} | "
        if r["sigdss"]:
            sl, d = float(r["sigdss_lam"]), float(r["kernel_minus_sigdss"])
            line += f"{sl:.6f} ({r['sigdss'].split(', ')[-1]}) | {sci(d)} |"
        else:
            line += "| |"
        t = [(S, line)]
        lab = f"eta {eta}, D {D:g}"
        out += [(f"lambda_g, {lab}", lg, float(f"{lg:.9f}"), 1e-9, t), (f"lambda, {lab}", la, float(f"{la:.9f}"), 1e-9, t),
                (f"gamma, {lab}", ga, float(f"{ga:.9f}"), 1e-9, t)]
        if r["sigdss"]:
            out += [(f"sigdss lambda, {lab}", sl, float(f"{sl:.6f}"), 1e-6, t),
                    (f"kernel - sigdss, {lab}", d, float(f"{d:.1e}"), 10 ** (math.floor(math.log10(abs(d))) - 1), t)]
    gd = [float(r["gauge_diff"]) for r in rows if 6 <= float(r["D"]) <= 11 and r["gauge_diff"]]
    out += [("largest gauge distance from D 6 to 11", max(gd), 5.0e-14, 0.1e-14,
             [(S, "The gauge root lies within 5.0×10⁻¹⁴ of λ_g, the width of the root search")])]
    return out


@check
def sigma_chain13():
    """matter/SIGMA_DSS.md section 11: the sigma-model kernel's chain and growth rate past D 11 (#928), from
    matter/sigma_ms/data/delta_D_eta0.3.csv, delta_D_eta1.csv (chain_table.py) and lam_D.csv (mode_table.py): the
    table's rows, every 0.25 in D from 11 to 13, with the first difference of lambda over the grid step of 0.0625 that
    ends at D and the second difference of the two steps before"""
    S = "matter/SIGMA_DSS.md"
    d = os.path.join(ROOT, "matter/sigma_ms/data")
    import csv as _csv
    lam, gd = {}, []
    for r in _csv.DictReader(open(os.path.join(d, "lam_D.csv"))):
        if r["M"] == "32" and r["nodes"] == "21" and r["lam"]:
            lam[(r["eta"], float(r["D"]))] = float(r["lam"])
            if float(r["D"]) > 11:
                gd.append(float(r["gauge_diff"]))
    sg = lambda v, p: ("−" if v < 0 else "+") + f"{abs(v):.{p}f}"  # noqa: E731
    out, h = [], 0.0625
    for eta in ("0.3", "1"):
        de = {float(r["D"]): r for r in _csv.DictReader(open(os.path.join(d, f"delta_D_eta{eta}.csv")))}
        for i in range(9):
            D = 11 + 0.25 * i
            l0, De = lam[(eta, D)], float(de[D]["Delta"])
            ga = 1 / l0
            d1 = (l0 - lam[(eta, D - h)]) / h if (eta, D - h) in lam else None
            d2 = ((l0 - lam[(eta, D - h)]) - (lam[(eta, D - h)] - lam[(eta, D - 2 * h)])) / h ** 2 \
                if (eta, D - 2 * h) in lam else None
            m = "quad-double" if de[D]["method"] == "qd" else "double-double"
            line = (f"| {eta} | {D:g} | {De:.12f} | {m} | {l0:.9f} | {ga:.6f} | "
                    f"{'' if d1 is None else sg(d1, 5)} | {'' if d2 is None else sg(d2, 4)} |")
            t, lab = [(S, line)], f"eta {eta}, D {D:g}"
            out += [(f"Delta, {lab}", De, float(f"{De:.12f}"), 1e-12, t), (f"lambda, {lab}", l0, float(f"{l0:.9f}"), 1e-9, t),
                    (f"gamma, {lab}", ga, float(f"{ga:.6f}"), 1e-6, t)]
            if d1 is not None:
                out += [(f"first difference, {lab}", d1, float(f"{d1:.5f}"), 1e-5, t)]
            if d2 is not None:
                out += [(f"second difference, {lab}", d2, float(f"{d2:.4f}"), 1e-4, t)]
    out += [("rates past D 11", len(gd), 70, 1, [(S, "within 10⁻¹² of λ_g at all 70 points past D 11")]),
            ("largest gauge distance past D 11", max(gd), 1e-12, 1e-13, [(S, "within 10⁻¹² of λ_g at all 70 points past D 11")])]
    return out


@check
def figure_front():
    """the captions of the large-D chain's figures name the D they are drawn at, the comparison frontier of
    hp/chain_front.py (its rule FIGURES, "fits": the highest chain_fit row of hp/data/delta_all.csv whose err is the
    spread over the held fit's degree, the last D where the chain agrees with track C's series within its err), to the
    caption's two decimals (#659). That row is the last chain_fit row at or below export_delta_all.py's WP_FROM, past
    which the rows take the weak pivot's err. The captions: hp/echo_harmonics.svg, fit_steps.svg and harmonics_held.svg
    in ALGORITHM.md, hp/wave_family.svg in the README and ALGORITHM.md's sentence on it. hp/big_picture.svg's caption
    names only the grip data's range (79.8 to 232.6, hp/data/held_grip.csv), so it has no item here"""
    import csv
    import sys as _sys
    _sys.path.insert(0, os.path.join(ROOT, "hp"))
    from chain_front import FIGURES, front
    from export_delta_all import WP_FROM
    D = front(FIGURES)[0]
    fit = [float(r["D"]) for r in chain_fit_rows()]       # the table's and the replaced ones: a direct solve (D 245.64) holds the last row's D
    last = max(x for x in fit if x <= WP_FROM + 1e-9)
    A, R = "ALGORITHM.md", "README.md"
    caps = [(A, "One echo period of the centre field p1 at D 245.64, the comparison frontier"),
            (A, "its extension to D 245.64, the comparison frontier, and the chain's Taylor step"),
            (A, "the size of each odd harmonic of p1 at D 245.64, the comparison frontier, with its role"),
            (A, "hardly changes from D 38 to 245.64, the comparison frontier"),
            (R, "p1 over one echo period swept from D 38 to 245.64, the comparison frontier"),
            (R, "**The family to D 245.64**, the comparison frontier")]
    return [(f"the figures' D: {doc}, '{txt[:34]}...'", D, 245.64, 0.01, [(doc, txt)]) for doc, txt in caps] + \
        [("the figures' D is the last chain_fit row at or below WP_FROM (1 = yes)", int(abs(D - last) < 1e-9), 1, 1, [])]


@check
def chain_frontier():
    """the README's reach of the large-D chain is the highest chain_fit D of hp/data/delta_all.csv whose err is not the
    weak pivot's (#653: chain_reach takes the row nearest 245.6, so it would still pass after the chain moved on). Past
    track C's comparison frontier the rows carry an estimate, err_kind "weak pivot" (#806, hp/export_delta_all.py) or
    "fits extrapolated" where that is larger, and the README's reach is moved separately; every chain_fit row past the
    reach must carry one of the two"""
    import csv
    rows = chain_fit_rows()
    measured = lambda r: r["err_kind"] not in ("weak pivot", "fits extrapolated")   # the other two are estimates
    top = max(float(r["D"]) for r in rows if measured(r))
    past = [r for r in rows if float(r["D"]) > top + 1e-9]
    txt = [("README.md", "To D = 245.64 its error column is the spread over the fit's degree")]
    return [("the chain's highest D without the weak pivot's err", top, 245.64, 0.01, txt),
            ("chain_fit rows past it with a measured err", sum(measured(r) for r in past), 0, 1,
             [])]


@check
def proposed_readme():
    """README: the large-D results applied from notes/LARGE_D_WALL.md "Proposed README text" (#800):
    the chain's reach and the fits err's frontier (hp/data/delta_all.csv), the weak pivot's K (hp/export_delta_all.py),
    track C's values and limit (hp/data/delta_series.csv, hp/track_c.py csv) and the fold near D 259.9
    (hp/data/fold_259.csv, hp/fold_table.py)"""
    import csv
    import statistics
    import sys as _sys
    import mpmath as mp
    W = "README.md"
    rows = list(csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_all.csv"))))
    fit = chain_fit_rows()
    reach = max(float(r["D"]) for r in fit)
    fits_top = max(float(r["D"]) for r in fit if r["err_kind"].startswith("fits") and r["err_kind"] != "fits extrapolated")
    _sys.path.insert(0, os.path.join(ROOT, "hp"))
    from export_delta_all import WP_K
    import dd_parts
    ser = {r["D"]: r for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_series.csv")))}
    with mp.workdps(40):
        val = lambda r: float(dd_parts.total(r, dd_parts.DD))  # noqa: E731
    lim = ser["inf"]
    fold = list(csv.DictReader(open(os.path.join(ROOT, "hp/data/fold_259.csv"))))
    kept = [r for r in fold if r["plan"] == "kept"]
    new = {r["D0"]: r for r in fold if r["plan"] == "new"}
    est = sorted(float(r[f"{e}_Dstar"]) for r in kept for e in ("ratio", "dlog"))
    dl = [float(r["dlog_mu"]) for r in kept]
    ra = [float(r["ratio_mu"]) for r in kept]
    off = [float(new[k][f"{e}_Dstar"]) - float(r[f"{e}_Dstar"]) for k in new for r in kept if r["D0"] == k
           for e in ("ratio", "dlog")]
    t_reach = [(W, "an octo-double corrector carries it to 259.899, below the fold of the discrete system at D* = 259.90"),
               (W, "the chain now\nreaches 259.899)."),
               ("notes/LARGE_D_WALL.md", "carries the chain past the wall, to D = 259.89")]
    t_fits = [(W, "comparison ends. To D = 245.64 its error column is the spread over the fit's degree"),
              (W, "Past 245.64 the chain leaves the 1/n series of the next bullet")]
    t_wp = [(W, "column is 4.4×10⁻³⁷/p_min (err_kind \"weak pivot\")")]
    t_ser = [(W, "1.684955205947\n  ± 8.70×10⁻¹¹ at D = 250, 1.678171015413 ± 1.45×10⁻¹⁰ at 300 and 1.669658064102 ± 2.86×10⁻¹⁰ at 400.")]
    t_lim = [(W, "1.6438937452 ± 2.66×10⁻⁹, lies inside the Δ∞ above.")]
    t_fold = [("notes/LARGE_D_WALL.md", "at eight bases from D = 259.26 to 259.67 place a square-root"),
              ("notes/LARGE_D_WALL.md", "D* = 259.903 is the median of the sixteen\n    estimates, from 259.900 to 259.905.")]
    t_mu = [("notes/LARGE_D_WALL.md", "Δ's exponent there is 0.45 to 0.48 by Dlog Padé"), ("notes/LARGE_D_WALL.md", "and 0.52 to 0.72 by a ratio fit.")]
    t_new = [("notes/LARGE_D_WALL.md", "moves D* by +0.010 to +0.011 at the two bases where it")]
    return [("the chain's reach", reach, 259.899, 0.001, t_reach),
            ("the fold's D*, to 0.01", statistics.median(est), 259.90, 0.01, t_reach),
            ("the highest chain_fit row with the fits err", fits_top, 245.64, 0.01, t_fits),
            ("the weak pivot's K", WP_K, 4.4e-37, 0.1e-37, t_wp),
            ("the series at D 250", val(ser["250.0"]), 1.684955205947, 1e-12, t_ser),
            ("its E at D 250", float(ser["250.0"]["E"]), 8.70e-11, 0.01e-11, t_ser),
            ("the series at D 300", val(ser["300.0"]), 1.678171015413, 1e-12, t_ser),
            ("its E at D 300", float(ser["300.0"]["E"]), 1.45e-10, 0.01e-10, t_ser),
            ("the series at D 400", val(ser["400.0"]), 1.669658064102, 1e-12, t_ser),
            ("its E at D 400", float(ser["400.0"]["E"]), 2.86e-10, 0.01e-10, t_ser),
            ("the series' limit", val(lim), 1.6438937452, 1e-10, t_lim),
            ("the limit's E", float(lim["E"]), 2.66e-9, 0.01e-9, t_lim),
            ("the limit inside Delta_inf's bar (1 = yes)", int(abs(val(lim) - DINF) <= BAR), 1, 1, t_lim),
            ("bases on the chain's plan", len(kept), 8, 1, t_fold),
            ("their first D", min(float(r["D0"]) for r in kept), 259.26, 0.01, t_fold),
            ("their last D", max(float(r["D0"]) for r in kept), 259.67, 0.01, t_fold),
            ("estimates of D*", len(est), 16, 1, t_fold),
            ("D*, their median", statistics.median(est), 259.903, 0.001, t_fold),
            ("D*, the smallest", est[0], 259.900, 0.001, t_fold),
            ("D*, the largest", est[-1], 259.905, 0.001, t_fold),
            ("the Dlog exponent, the smallest", min(dl), 0.45, 0.01, t_mu),
            ("the Dlog exponent, the largest", max(dl), 0.48, 0.01, t_mu),
            ("the ratio exponent, the smallest", min(ra), 0.52, 0.01, t_mu),
            ("the ratio exponent, the largest", max(ra), 0.72, 0.01, t_mu),
            ("bases on the new plan", len(new), 2, 1, t_new),
            ("the new plan's shift of D*, the smallest", min(off), 0.010, 0.001, t_new),
            ("the new plan's shift of D*, the largest", max(off), 0.011, 0.001, t_new)]


@check
def series_rows():
    """notes/LARGE_D_WALL.md "Track C": its Delta and E at D 250, 300 and 400 are the series rows of
    hp/data/delta_series.csv (#804, written by hp/track_c.py csv; hp/data/delta_all.csv takes a direct solve over them
    where #1088 has one)"""
    import csv
    import mpmath as mp
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import dd_parts
    rows = {float(r["D"]): dict(r, err=r["E"]) for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_series.csv")))
            if r["use"] == "row"}
    W = "notes/LARGE_D_WALL.md"
    items = []
    for D, v, e, ue in ((250.0, "1.684955205947", "8.70×10⁻¹¹", 1e-12), (300.0, "1.678171015413", "1.45×10⁻¹⁰", 1e-12),
                        (400.0, "1.669658064102", "2.86×10⁻¹⁰", 1e-12)):
        r = rows[D]
        txt = [(W, f"| {D:.0f} | {v} | {e} |")]
        mant, ex = e.split("×10")
        E = float(mant) * 10.0 ** -int(ex.translate(str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻", "0123456789-")).lstrip("-"))
        with mp.workdps(40):
            val = float(dd_parts.total(r, dd_parts.DD))
        items += [(f"the series' Delta at D {D:.0f}", val, float(v), 1e-12, txt),
                  (f"the series' E at D {D:.0f}", float(r["err"]), E, ue, txt)]
    return items


@check
def full_solves():
    """the full solves of D 250-5e4 (#1098): Delta_inf of the ladder fit of record (20 points, D 250-8000,
    hp/data/ladder_fit_real.json) and of all 22 (hp/data/ladder_fit_real22.json), their bars E = F max(h, s), F and the
    far points' leave-one-out scores; the far points' Delta, Delta(1000) and the full solves' count and error sums from
    hp/data/delta_all.csv. A value of 25 digits is compared by its part past a common prefix, computed at 50 digits"""
    import csv
    import mpmath as mp

    def tail(x, base):
        with mp.workdps(50):
            return float(mp.mpf(x) - mp.mpf(base))
    j20 = json.load(open(os.path.join(ROOT, "hp/data/ladder_fit_real.json")))
    j22 = json.load(open(os.path.join(ROOT, "hp/data/ladder_fit_real22.json")))
    rows = {float(r["D"]): r for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_all.csv")))}
    full = [r for r in rows.values() if r["kind"] == "direct" and r["err_kind"].startswith("ladder err_sum")]
    held = [r for r in rows.values() if r["kind"] == "direct" and r["err_kind"].startswith("held bias,")]
    held += [r for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_replaced.csv")))
             if r["kind"] == "direct" and r["err_kind"].startswith("held bias,")]       # the ladder fit's value replaced three of the four
    d20 = sorted(float(d) for d in j20["points"])
    e20 = [float(rows[d]["err"]) for d in d20]
    R = "README.md"
    DI, BASE = "1.643893745125357513722869", "1.6438937451"
    t_dinf = [("notes/DINF_FITS.md", "The\n  value lies inside the bar of the D ≤ 67.77 fits."),
              (R, "Δ∞ = 1.643893745125357513722869 ± 5.9×10⁻²⁴, from 20 full solves, D = 250–8000"),
              (R, "| ∞, full solves | 1.643893745125357513722869 ± 5.9×10⁻²⁴ |"),
              ("notes/DINF_FITS.md", "\\Delta_\\infty = 1.643893745125357513722869 \\pm 5.9\\times10^{-24} \\qquad")]
    t_F = [(R, "times a factor of 2.7 calibrated on planted truths"), ("notes/DINF_FITS.md", "F = 2.7 calibrated on planted truths")]
    t_22 = [("notes/DINF_FITS.md", "give the same 25 digits, with a bar of 1.9×10⁻²⁴ (F = 3.21,")]
    t_loo = [("notes/DINF_FITS.md", "+0.44 at D = 10⁴ and −0.35 at 2×10⁴")]
    t_10k = [("notes/DINF_FITS.md", "Δ = 1.644930989750304408592326 (error sum 4.4×10⁻²⁶)")]
    t_20k = [("notes/DINF_FITS.md", "Δ = 1.644412438391850587614423 (1.8×10⁻²⁵)")]
    t_1k = [(R, "| 1000 | 1.654240854146 | 0.499250 |")]
    t_50k = [("notes/DINF_FITS.md", "Δ = 1.644101239472611795919200 (error sum 2.2×10⁻²⁵)"), (R, "and 2.2×10⁻²⁵ at\n  D = 5×10⁴,")]
    t_32k = [("notes/DINF_FITS.md", "Δ = 1.644217945056575517198659 (error sum 2.5×10⁻²⁵)")]
    t_n = [(R, "195 full solves, D = 74–10⁵")]
    t_err = [(R, "4.7×10⁻²⁶ to 2.1×10⁻²⁵ on the 20 solves")]
    t_held = [(R, "Four held the high harmonics instead")]
    t_low = [(R, "9.9×10⁻²⁵ to 9.9×10⁻²⁰ on the 156 from D = 74 to 215")]
    t_cf = [(R, "replace all of its rows; at D = 166, 167, 170–172 and 176 the full")]
    low = [float(r["err"]) for r in full if float(r["D"]) < 216]
    cf = [float(r["D"]) for r in rows.values() if r["kind"] == "chain_fit"]
    return [("Delta_inf of the 20-point fit, past 1.6438937451", tail(j20["Delta_inf"], BASE), tail(DI, BASE), 1e-24,
             t_dinf),
            ("its bar E", j20["E"], 5.9e-24, 0.1e-24, t_dinf),
            ("its F", j20["F"], 2.7, 0.1, t_F),
            ("its points", len(d20), 20, 1, t_dinf),
            ("its lowest D", d20[0], 250, 1, t_dinf),
            ("its highest D", d20[-1], 8000, 1, t_dinf),
            ("its checks pass (1 = yes)", int(j20["ok"]), 1, 1, t_dinf),
            ("inside the D <= 67.77 bar (1 = yes)", int(abs(float(j20["Delta_inf"]) - DINF) <= BAR), 1, 1, t_dinf),
            ("Delta_inf of the 22-point fit, past 1.6438937451", tail(j22["Delta_inf"], BASE), tail(DI, BASE), 1e-24,
             t_22),
            ("its bar E", j22["E"], 1.9e-24, 0.1e-24, t_22),
            ("its F", j22["F"], 3.21, 0.01, t_22),
            ("its points", len(j22["points"]), 22, 1, t_22),
            ("leave-one-out score at D 1e4", j22["check_loo"]["10000.0"], 0.44, 0.01, t_loo),
            ("leave-one-out score at D 2e4", j22["check_loo"]["20000.0"], -0.35, 0.01, t_loo),
            ("Delta(1e4), past 1.6449309897", tail(rows[10000.0]["Delta"], "1.6449309897"),
             tail("1.644930989750304408592326", "1.6449309897"), 1e-24, t_10k),
            ("its error sum", float(rows[10000.0]["err"]), 4.4e-26, 0.1e-26, t_10k),
            ("Delta(2e4), past 1.6444124383", tail(rows[20000.0]["Delta"], "1.6444124383"),
             tail("1.644412438391850587614423", "1.6444124383"), 1e-24, t_20k),
            ("its error sum", float(rows[20000.0]["err"]), 1.8e-25, 0.1e-25, t_20k),
            ("Delta(1000), a full solve", float(rows[1000.0]["Delta"]), 1.654240854146, 1e-12, t_1k),
            ("Delta(5e4), past 1.6441012394", tail(rows[50000.0]["Delta"], "1.6441012394"),
             tail("1.644101239472611795919200", "1.6441012394"), 1e-24, t_50k),
            ("its error sum", float(rows[50000.0]["err"]), 2.2e-25, 0.1e-25, t_50k),
            ("Delta(3.2e4), past 1.6442179450", tail(rows[32000.0]["Delta"], "1.6442179450"),
             tail("1.644217945056575517198659", "1.6442179450"), 1e-24, t_32k),
            ("its error sum", float(rows[32000.0]["err"]), 2.5e-25, 0.1e-25, t_32k),
            ("full solves with an error sum", len(full), 195, 1, t_n),
            ("their lowest D", min(float(r["D"]) for r in full), 74.0, 0.01, t_n),
            ("their highest D", max(float(r["D"]) for r in full), 100000, 1, t_n),
            ("error sum of the fit's 20, smallest", min(e20), 4.7e-26, 0.1e-26, t_err),
            ("error sum of the fit's 20, largest", max(e20), 2.1e-25, 0.1e-25, t_err),
            ("full solves with held harmonics", len(held), 4, 1, t_held),
            ("full solves below D 216", len(low), 156, 1, t_low),
            ("their smallest error sum", min(low), 9.9e-25, 0.1e-25, t_low),
            ("their largest error sum", max(low), 9.9e-20, 0.1e-20, t_low),
            ("chain_fit rows left", len(cf), 0, 1, t_cf),
            ("full solves at M 64 below D 216", sum(1 for r in full if float(r["D"]) < 216 and r["M"] == "64"), 6, 1, t_cf),
            ("largest Delta_inf shift that a planted c n^(-1/2) term hides from the checks (#1095)",
             max(float(r["shift_max"]) for r in csv.DictReader(open(os.path.join(ROOT, "hp/i1095/probe_sqrt_fine.csv")))
                 if r["shift_max"]), 1.7e-21, 0.1e-21,
             [("notes/DINF_FITS.md", "terms that move Δ∞ by up to 1.7×10⁻²¹ pass them")])]


@check
def pinned_frontier(precut=False):
    """the pinned rows of hp/data/delta_all.csv from D 73.1 to the frontier 73.265722 (#756, notes/CONSISTENCY_AUDIT.md
    P2-2): each has an err; the quad-double Delta_full1 is the row at 73.1 and at the frontier (rule (a) of
    hp/export_delta_all.py), whose pins differ by 5.0e-16 there; the double-double rows between carry the dd-qd gap
    (rule (b)), which notes/QUAD_DOUBLE.md 12.4 quotes at the frontier. precut reads them without the freezing cut in
    their err: --selftest reruns this check with it (MUTATIONS) and demands that it fail"""
    rows = [r for r in delta_all_rows(precut) if r["kind"] == "pinned" and float(r["D"]) >= 73.1 - 1e-9]
    qd = [r for r in rows if r["Delta_q2"]]
    gap = max((float(r["err"]) - cut_in(r) for r in rows if base_kind(r) == "dd-qd gap"), default=0.0)
    front = max(rows, key=lambda r: float(r["D"]))
    return [("pinned rows at D >= 73.1 without an err", sum(not r["err"] for r in rows), 0, 1, []),
            ("pinned rows at D >= 73.1 whose err_kind lacks the freezing cut",
             sum(not r["err_kind"].endswith(" + cut") for r in rows), 0, 1, []),
            ("quad-double pinned rows at D >= 73.1", len(qd), 2, 1, []),
            # the err is the spread plus the cut, stored to two digits (1.4e-15): the spread is left to 1e-16 of rounding
            ("the frontier row's quad-double pins' spread (err less the freezing cut)",
             float(front["err"] or 0) - cut_in(front) if front["Delta_q2"] else 0.0, 5.0e-16, 2e-16, []),
            ("the dd-qd gap of the rows below the frontier", gap, 1.1e-14, 0.1e-14,
             [("notes/QUAD_DOUBLE.md", "1.06e-14 and 1.11e-14 above them")])]


@check
def table_errs():
    """every pinned and chain_fit row of hp/data/delta_all.csv has an err or a reason named in its err_kind (#759).
    The pinned rows that one pin reached take the larger of the dd-qd gap and the neighbouring waypoints' pins spread
    (rules (b) and (c) of hp/export_delta_all.py). Where T75's pin 7 meets T73's pin 5 (70.65 to 70.95), the row is
    pin 7's with the pins' spread. Full solves hold the backbone's half steps 173.5 and 190.5, so no chain_fit row takes
    the comparison fits interpolated there"""
    import csv
    rows = list(csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_all.csv"))))
    bare = lambda kind: sum(r["kind"] == kind and not r["err"] and not r["err_kind"] for r in rows)
    cross = [r for r in rows if r["source"].startswith("T75/pin7.jsonl:") and base_kind(r) == "pins"
             and float(r["D"]) < 71.0]
    half = [r for r in rows if r["kind"] == "chain_fit" and float(r["D"]) in (173.5, 190.5)
            and r["err_kind"].endswith(" interp")]
    return [("pinned rows without an err or a named reason", bare("pinned"), 0, 1, []),
            ("chain_fit rows without an err or a named reason", bare("chain_fit"), 0, 1, []),
            ("pin 7 rows with the pins' spread where T75's pin 7 meets T73's pin 5", len(cross), 5, 1, []),
            ("half-step chain_fit rows with the fits interpolated", len(half), 0, 1, [])]


@check
def lam_gauge_errs():
    """hp/data/lam_gauge.csv: every row whose state hp/data/delta_all.csv names carries that row's err and err_kind
    (#765; hp/lam_gauge.py errs refreshes them, every other column kept)"""
    import csv
    lg = list(csv.DictReader(x for x in open(os.path.join(ROOT, "hp/data/lam_gauge.csv")) if not x.startswith("#")))
    da = {"raw:" + r["state"]: r for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_all.csv")))
          if r["state"].strip()}
    named = [(r, da[r["state"]]) for r in lg if r["state"] in da]
    return [("lam_gauge.csv rows named by delta_all.csv without its err", sum(not r["Delta_err"] and d["err"] != ""
                                                                             for r, d in named), 0, 1, []),
            ("lam_gauge.csv rows whose err pair differs from delta_all.csv's",
             sum((r["Delta_err"], r["Delta_err_kind"]) != (d["err"], d["err_kind"]) for r, d in named), 0, 1, [])] + lam_gauge_counts(lg)


def lam_gauge_counts(lg):
    """notes/MODE_COUNT.md 10.3: the size of hp/data/lam_gauge.csv, its backbone, and the chain states past the top of 10.4's fit
    (lam_gauge_fit.DMAX, read from the source)"""
    N = "notes/MODE_COUNT.md"
    dmax = float(re.search(r'^DMAX = mp\.mpf\("([0-9.]+)"\)', open(os.path.join(ROOT, "hp/lam_gauge_fit.py"), encoding="utf-8").read(), re.M).group(1))
    D = [float(r["D"]) for r in lg]
    t = [(N, "holds 1621 stored states from D = 4 to 259.74, with one backbone state at each of 1371 D")]
    return [("lam_gauge.csv rows", len(lg), 1621, 1, t), ("lam_gauge.csv lowest D", min(D), 4, 1, t),
            ("lam_gauge.csv highest D", max(D), 259.74, 0.01, t),
            ("D of the backbone states", len({float(r["D"]) for r in lg if r["role"] == "backbone"}), 1371, 1, t),
            ("chain states past lam_gauge_fit.DMAX", sum(r["kind"] == "chain" and float(r["D"]) > dmax for r in lg), 97, 1,
             [(N, "so the 97 chain states past it")])]


@check
def lam_fold():
    """notes/MODE_COUNT.md 10.4: lam_g past D 248, the fold's square root against the 1/p_min term (#815), from
    hp/data/lam_fold.json (hp/lam_fold_fit.py real); its plants are lam_fold_planted's"""
    import json
    N = "notes/MODE_COUNT.md"
    js = json.load(open(os.path.join(ROOT, "hp/data/lam_fold.json")))
    n, g = js["N"], js["G"]
    k4, k5 = n["posthoc_K4"], n["posthoc_K5"]
    rC = lambda o: o["C"]["r"]                                                   # noqa: E731
    t_n = [(N, "| N | 2.6×10⁶ | 1.8×10⁶ | 1.2×10³ | 1.5×10⁵ | 259.882 | 1/p_min term, C incomplete |")]
    t_g = [(N, "| G | 1.8×10⁷ | 3.9×10⁶ | 5.4×10⁵ | 3.7×10⁶ | 259.779 | neither, C incomplete |")]
    t_p = [(N, "| N, post hoc, fold part of degree 5 | 3.3×10⁴ | | 46 | 1.7×10⁵ | 259.910 | both, C incomplete |")]
    t_k = [(N, "Then C comes within 86σ and 46σ on N, with D* 259.9071 and 259.9099")]
    gmin = min([rC(g)] + [g["C_K%d" % K]["r"] for K in (1, 2, 4, 5)] + [rC(g["posthoc_K%d" % K]) for K in (4, 5)])
    verdict = lambda o, v, c: float(o["verdict"] == v and o["complete"] == c)  # noqa: E731
    return [("window N states", n["n"], 40, 1, [(N, "N = 258–259.74 (40 states)")]),
            ("window G states", g["n"], 92, 1, [(N, "G = 248–259.74 (92 states)")]),
            ("smallest sigma on G", g["sigma_min"], 6e-13, 1e-13, [(N, "fits, 6×10⁻¹³ to 1.9×10⁻¹²")]),
            ("largest sigma on G", g["sigma_max"], 1.9e-12, 1e-13, [(N, "fits, 6×10⁻¹³ to 1.9×10⁻¹²")]),
            ("N: r(S)", n["S"]["r"], 2.6e6, 1e5, t_n), ("N: r(W)", n["W"]["r"], 1.8e6, 1e5, t_n),
            ("N: r(C)", rC(n), 1.2e3, 100, t_n), ("N: r(C_even)", n["C_even"]["r"], 1.5e5, 1e4, t_n),
            ("N: C's D*", n["C"]["Dstar"], 259.882, 1e-3, t_n),
            ("N: verdict pmin, C incomplete", verdict(n, "pmin", False), 1, 1, t_n),
            ("N: r(C_even)/r(C)", n["C_even"]["r"] / rC(n), 130, 10, [(N, "(130), but C puts D* 0.021 below")]),
            ("N: C's D* below the fold", 259.9033 - n["C"]["Dstar"], 0.021, 1e-3, [(N, "C puts D* 0.021 below")]),
            ("G: r(S)", g["S"]["r"], 1.8e7, 1e6, t_g), ("G: r(W)", g["W"]["r"], 3.9e6, 1e5, t_g),
            ("G: r(C)", rC(g), 5.4e5, 1e4, t_g), ("G: r(C_even)", g["C_even"]["r"], 3.7e6, 1e5, t_g),
            ("G: C's D*", g["C"]["Dstar"], 259.779, 1e-3, t_g),
            ("G: verdict neither, C incomplete", verdict(g, "neither", False), 1, 1, t_g),
            ("N, K 5: r(S)", k5["S"]["r"], 3.3e4, 1e3, t_p), ("N, K 5: r(C)", rC(k5), 46, 1, t_p + t_k),
            ("N, K 5: r(C_even)", k5["C_even"]["r"], 1.7e5, 1e4, t_p),
            ("N, K 5: C's D*", k5["C"]["Dstar"], 259.910, 1e-3, t_p),
            ("N, K 5: verdict both, C incomplete", verdict(k5, "both", False), 1, 1, t_p),
            ("N, K 4: r(C)", rC(k4), 86, 1, t_k), ("N, K 4: C's D*", k4["C"]["Dstar"], 259.9071, 1e-4, t_k),
            ("N, K 5: C's D* (4 places)", k5["C"]["Dstar"], 259.9099, 1e-4, t_k),
            ("N, K 4: verdict both", float(k4["verdict"] == "both"), 1, 1, [(N, "and both terms\nare carried")]),
            ("N, K 4: odd part over max|delta|", k4["C"]["odd_max"] / n["delta_max"], 44, 1,
             [(N, "at 44 and 52 times the largest |δ|")]),
            ("N, K 5: odd part over max|delta|", k5["C"]["odd_max"] / n["delta_max"], 52, 1,
             [(N, "at 44 and 52 times the largest |δ|")]),
            ("N, K 4: C's omega", k4["C"]["omega"], 2.5, 0.1, [(N, "C's W has ω 2.5 and 2.4")]),
            ("N, K 5: C's omega", k5["C"]["omega"], 2.4, 0.1, [(N, "C's W has ω 2.5 and 2.4")]),
            ("G: smallest r(C) over every degree", gmin, 6e4, 1e4, [(N, "On G every form misses by 6×10⁴σ or more")])]


@check
def lam_fold_planted():
    """notes/MODE_COUNT.md 10.4: the plants of lam_fold's fits (#815), from hp/data/lam_fold_planted.json (hp/lam_fold_fit.py
    planted). Apart from lam_fold so that the float64 audit grades each run of the script against the items that read it"""
    import json
    N = "notes/MODE_COUNT.md"
    pl = json.load(open(os.path.join(ROOT, "hp/data/lam_fold_planted.json")))["plants"]
    return [("plants not as expected", sum(v["expected"] is False for v in pl.values()), 0, 1,
             [(N, "The plants give the expected verdict on both windows")]),
            ("G: the chirped plant's r(C)", pl["G:Wchirp"]["C"]["r"], 2.1e4, 1e3,
             [(N, "whose period lengthens with D (2.1×10⁴σ)")])]


@check
def lam_singularity():
    """notes/LARGE_D_WALL.md "The gauge rate's own series fold at the same point" (#818): lam_g's and Delta's series at
    chain_nsr's bases typed by singularity_type.py's estimators, from hp/data/lam_singularity.json (hp/lam_singularity.py
    real), lam_singularity_planted.json (planted) and lam_singularity_posthoc.json (posthoc)"""
    import json
    import numpy as np
    N = "notes/LARGE_D_WALL.md"
    js = json.load(open(os.path.join(ROOT, "hp/data/lam_singularity.json")))
    pl = json.load(open(os.path.join(ROOT, "hp/data/lam_singularity_planted.json")))
    ph = json.load(open(os.path.join(ROOT, "hp/data/lam_singularity_posthoc.json")))
    b, hits = js["bases"], js["hits"]
    H = [(float(k), v) for k, v in b.items() if float(k) in hits]
    ds = lambda ser, e: [D + v[ser][e][0] for D, v in H]                     # noqa: E731
    mu = lambda ser, e: [v[ser][e][1] for D, v in H]                         # noqa: E731
    t_l = [(N, "| λ_g | 259.9028–259.9033 | +0.508 to +0.551 | 259.9035–259.9057 | +0.252 to +0.405 |")]
    t_d = [(N, "| Δ | 259.9029–259.9033 | +0.504 to +0.541 | 259.9033–259.9037 | +0.466 to +0.489 |")]
    mid = [v for k, v in b.items() if 259.36 < float(k) < 259.49]
    low = [(float(k), v) for k, v in b.items() if float(k) < 259.34]
    dm = sorted(float(k) for k, v in b.items() if v["delta"]["meets"] and v["usable"])
    a_l = [v["lam"][0] for v in ph.values()]
    a_d = [v["delta"][0] for v in ph.values()]
    rel = max(max(abs(v["plant_S"][0] / 5e-4 - 1), abs(v["plant_A10"][0] / 5e-5 - 1)) for v in ph.values())
    t_a = [(N, "On λ_g it gives +6.9×10⁻⁴ to +7.2×10⁻⁴ at the 31 bases from 259.367")]
    return [("bases from D 258.78", len(b), 42, 1, [(N, "42 bases from D 258.78")]),
            ("bases that discriminate", len(pl["discriminating"]), 39, 1, [(N, "39 of the 42 bases do")]),
            ("bases that meet the criterion", len(hits), 26, 1, [(N, "26 bases meet the criterion")]),
            ("first meeting base", min(hits), 259.4928, 1e-4, [(N, "every base from 259.4928 to 259.8184")]),
            ("last meeting base", max(hits), 259.8184, 1e-4, [(N, "every base from 259.4928 to 259.8184")]),
            ("verdict, a square root", float(js["verdict"] == "a square root at D 259.903"), 1, 1,
             [(N, "λ_g's series in D has the square-root point of Δ's, at D* = 259.903")]),
            ("lam_g ratio D* low", min(ds("lam", "ratio")), 259.9028, 1e-4, t_l),
            ("lam_g ratio D* high", max(ds("lam", "ratio")), 259.9033, 1e-4, t_l),
            ("lam_g ratio mu low", min(mu("lam", "ratio")), 0.508, 1e-3, t_l),
            ("lam_g ratio mu high", max(mu("lam", "ratio")), 0.551, 1e-3, t_l),
            ("lam_g Dlog D* low", min(ds("lam", "dlog")), 259.9035, 1e-4, t_l),
            ("lam_g Dlog D* high", max(ds("lam", "dlog")), 259.9057, 1e-4, t_l),
            ("lam_g Dlog mu low", min(mu("lam", "dlog")), 0.252, 1e-3, t_l),
            ("lam_g Dlog mu high", max(mu("lam", "dlog")), 0.405, 1e-3, t_l),
            ("Delta ratio D* low", min(ds("delta", "ratio")), 259.9029, 1e-4, t_d),
            ("Delta ratio D* high", max(ds("delta", "ratio")), 259.9033, 1e-4, t_d),
            ("Delta ratio mu low", min(mu("delta", "ratio")), 0.504, 1e-3, t_d),
            ("Delta ratio mu high", max(mu("delta", "ratio")), 0.541, 1e-3, t_d),
            ("Delta Dlog D* low", min(ds("delta", "dlog")), 259.9033, 1e-4, t_d),
            ("Delta Dlog D* high", max(ds("delta", "dlog")), 259.9037, 1e-4, t_d),
            ("Delta Dlog mu low", min(mu("delta", "dlog")), 0.466, 1e-3, t_d),
            ("Delta Dlog mu high", max(mu("delta", "dlog")), 0.489, 1e-3, t_d),
            ("Delta meets at", len(dm), 36, 1, [(N, "Δ meets the criterion at 36 of the 39 bases, from 259.1618")]),
            ("Delta's first", dm[0], 259.1618, 1e-4, [(N, "Δ meets the criterion at 36 of the 39 bases, from 259.1618")]),
            ("bases from 259.367 to 259.472", len(mid), 5, 1, [(N, "At the five bases from 259.367 to 259.472")]),
            ("their Dlog mu low", min(v["lam"]["dlog"][1] for v in mid), 0.196, 1e-3, [(N, "+0.196 to +0.234")]),
            ("their Dlog mu high", max(v["lam"]["dlog"][1] for v in mid), 0.234, 1e-3, [(N, "+0.196 to +0.234")]),
            ("below 259.33: Dlog D* low", min(D + v["lam"]["dlog"][0] for D, v in low), 259.77, 0.01,
             [(N, "put their pole at 259.77–259.82 with exponent +1.3 to +1.8")]),
            ("below 259.33: Dlog D* high", max(D + v["lam"]["dlog"][0] for D, v in low), 259.82, 0.01,
             [(N, "put their pole at 259.77–259.82 with exponent +1.3 to +1.8")]),
            ("below 259.33: Dlog mu low", min(v["lam"]["dlog"][1] for D, v in low), 1.3, 0.1,
             [(N, "with exponent +1.3 to +1.8")]),
            ("below 259.33: Dlog mu high", max(v["lam"]["dlog"][1] for D, v in low), 1.8, 0.1,
             [(N, "with exponent +1.3 to +1.8")]),
            ("the S plants' Dlog mu at the meeting bases", float(np.median([pl["bases"][k]["S"]["dlog"][1]
                                                                            for k in pl["bases"] if float(k) >= 259.49])),
             0.49, 0.01, [(N, "(the plants give +0.49 there)")]),
            ("post hoc: the plants' relative error", rel, 9.4e-5, 1e-6, [(N, "to a relative 9.4×10⁻⁵")]),
            ("post hoc: lam_g's bases", len(ph), 31, 1, t_a),
            ("post hoc: lam_g a1 low", min(a_l), 6.9e-4, 1e-5, t_a),
            ("post hoc: lam_g a1 high", max(a_l), 7.2e-4, 1e-5, t_a),
            ("post hoc: lam_g's spread over k", max(v["lam"][1] for v in ph.values()), 0.023, 1e-3,
             [(N, "with spreads over k of at most 2.3%")]),
            ("post hoc: Delta a1 low", min(a_d), 3.41e-2, 1e-4, [(N, "+3.41×10⁻² to +3.52×10⁻²")]),
            ("post hoc: Delta a1 high", max(a_d), 3.52e-2, 1e-4, [(N, "+3.41×10⁻² to +3.52×10⁻²")]),
            ("post hoc: lam_g over Delta", float(np.median([v["lam"][0] / v["delta"][0] for v in ph.values()])), 0.020,
             1e-3, [(N, "so λ_g's coefficient is 0.020 of Δ's")]),
            ("post hoc: 10.4's pointer, low", min(a_l), 6.9e-4, 1e-5,
             [("notes/MODE_COUNT.md", "with coefficient 6.9×10⁻⁴ to 7.2×10⁻⁴ (post hoc)")])]


@check
def fold_separation():
    """notes/LARGE_D_WALL.md (#820): r's constancy over #818's bases against planted shifts of lam_g's fold, from
    hp/data/fold_cancel_calibrate*.json (hp/fold_cancel.py calibrate, registered and post hoc --cont=0, 0.01, 0.03)"""
    import json
    N = "notes/LARGE_D_WALL.md"
    ld = lambda tag: json.load(open(os.path.join(ROOT, "hp/data/fold_cancel_calibrate%s.json" % tag)))  # noqa: E731
    reg, c0, c1, c3 = ld(""), ld("_cont0"), ld("_cont0.01"), ld("_cont0.03")
    jr = lambda j, d: j["judged"][d]["range"]                                                         # noqa: E731
    rob = min(j["robust"][d] / jr(j, d) for j in (c0, c1) for d in j["judged"] if float(d) >= 1e-6)
    holds = all(j["robust"]["1e-06"] > j["real_range"] for j in (c0, c1))
    t_b = [(N, "There δ = 10⁻⁶ already gives 4.0–4.9×10⁻⁴, and −δ gives 3.3–4.0×10⁻⁴")]
    return [("the real range", reg["real_range"], 1.2e-4, 1e-5, [(N, "23 times the real 1.2×10⁻⁴")]),
            ("the registered floor", jr(reg, "0.0"), 2.7e-3, 1e-4, [(N, "the plant's range\n  is already 2.7×10⁻³")]),
            ("the floor over the real range", jr(reg, "0.0") / reg["real_range"], 23, 1, [(N, "23 times the real")]),
            ("registered: not bounded", float(reg["bound"] is None and reg["monotonic"] and not reg["floor"]), 1, 1,
             [(N, "The calibration does not bound the separation as registered")]),
            ("the slope of the range in delta", jr(c0, "0.0001") / 1e-4, 400, 10, [(N, "by about 400δ")]),
            ("post hoc 0.01: floor", jr(c1, "0.0"), 9.1e-5, 1e-6, [(N, "at most 9.1×10⁻⁵")]),
            ("post hoc 0: delta 1e-6", jr(c0, "1e-06"), 4.0e-4, 1e-5, t_b),
            ("post hoc 0.01: delta 1e-6", jr(c1, "1e-06"), 4.9e-4, 1e-5, t_b),
            ("post hoc 0.01: -delta 1e-6", c1["minus"]["1e-06"], 3.3e-4, 1e-5, t_b),
            ("post hoc 0: -delta 1e-6", c0["minus"]["1e-06"], 4.0e-4, 1e-5, t_b),
            ("post hoc 0.01: the bound", c1["bound"], 1e-6, 1e-7, [(N, "So |D*(λ_g) − D*(Δ)| < 10⁻⁶")]),
            ("post hoc 0: the bound", c0["bound"], 1e-6, 1e-7, [(N, "So |D*(λ_g) − D*(Δ)| < 10⁻⁶")]),
            ("post hoc 0.03: floor", jr(c3, "0.0"), 2.7e-4, 1e-5, [(N, "exceeds the real range (2.7×10⁻⁴)")]),
            ("post hoc 0.03: not bounded", float(c3["bound"] is None), 1, 1, [(N, "From 0.03 on, the floor alone")]),
            ("the common shift's largest effect at delta >= 1e-6", 1 - rob, 0.13, 0.01,
             [(N, "lowers the ranges at δ ≥ 10⁻⁶ by at most 13%")]),
            ("the bound holds over the common shift", float(holds), 1, 1, [(N, "so the bound holds over it")])]


@check
def near_amp():
    """notes/LARGE_D_WALL.md (#821): the near singularities' amplitude in lam_g's and Delta's series, from
    hp/data/near_amp_planted.json, near_amp.json and near_amp_posthoc.json (hp/near_amp.py planted, real, posthoc)"""
    import json
    N = "notes/LARGE_D_WALL.md"
    ld = lambda f: json.load(open(os.path.join(ROOT, "hp/data", f)))                    # noqa: E731
    pl, re_, ph = ld("near_amp_planted.json"), ld("near_amp.json"), ld("near_amp_posthoc.json")
    U = [k for k, v in pl["bases"].items() if v["usable"]]
    amps = ("0.003", "0.01", "0.03", "0.3")
    worst = max(abs(pl["bases"][k]["%s:%s" % (n, a)][x] / float(a) - 1) for k in U for n in ("lam", "delta")
                for a in amps for x in ("a2", "a3"))
    rb = re_["bases"]
    ru = [rb[k] for k in rb if rb[k]["usable"]]
    rng = lambda key: [v[n][key] for v in ru for n in ("lam", "delta")]                  # noqa: E731
    pres = max(pl["bases"][k]["%s:0.01" % n]["res"] for k in U for n in ("lam", "delta"))
    o = ph["offset"]["1e-05"]
    ks = sorted(o, key=float)
    fr = ph["free"]
    Ds = [v[n]["Dstar"] for v in fr.values() for n in ("lam", "delta")]
    sep = max(abs(v["lam"]["Dstar"] - v["delta"]["Dstar"]) for v in fr.values())
    fres = [fr[k][n]["res"] for k in fr if rb[k]["usable"] for n in ("lam", "delta")]
    t_u = [(N, "recovered to 30% at 8 bases, 259.4928 to 259.6462")]
    t_r = [(N, "There the real fit reads a₂ (D 260.17) at 0.020–0.53 and a₃ (the pair) at 0.53–1.0×10³")]
    t_o = [(N, "reads a₂ 0.11 to\n    3.1×10⁴ and a₃ 1.2 to 8.2×10¹⁰ over the 26 bases")]
    return [("usable bases", len(U), 8, 1, t_u), ("first usable", min(float(k) for k in U), 259.4928, 1e-4, t_u),
            ("last usable", max(float(k) for k in U), 259.6462, 1e-4, t_u),
            ("worst recovery at the usable bases", worst, 0.14, 0.01, [(N, "(`near_amp.py planted`, worst 14%)")]),
            ("real a2 low", min(rng("a2")), 0.020, 1e-3, t_r), ("real a2 high", max(rng("a2")), 0.53, 0.01, t_r),
            ("real a3 low", min(rng("a3")), 0.53, 0.01, t_r), ("real a3 high", max(rng("a3")), 1.0e3, 100, t_r),
            ("real residual low", min(rng("res")), 2.6e-7, 1e-8, [(N, "residual is 2.6–6.9×10⁻⁷")]),
            ("real residual high", max(rng("res")), 6.9e-7, 1e-8, [(N, "residual is 2.6–6.9×10⁻⁷")]),
            ("plants' residual", pres, 1.9e-11, 1e-12, [(N, "against the plants' 1.9×10⁻¹¹")]),
            ("registered: does not apply", float(not re_["applies"]), 1, 1, [(N, "#820's bound does not apply")]),
            ("offset 1e-5: a2 first", o[ks[0]]["a2"], 0.11, 0.01, t_o), ("offset 1e-5: a2 last", o[ks[-1]]["a2"], 3.1e4, 1e3, t_o),
            ("offset 1e-5: a3 first", o[ks[0]]["a3"], 1.2, 0.1, t_o), ("offset 1e-5: a3 last", o[ks[-1]]["a3"], 8.2e10, 1e9, t_o),
            ("free D* low", min(Ds), 259.903301, 1e-6, [(N, "259.903301–259.903306")]),
            ("free D* high", max(Ds), 259.903306, 1e-6, [(N, "259.903301–259.903306")]),
            ("free D*: the separation", sep, 8.3e-7, 1e-8, [(N, "|D*(λ_g) − D*(Δ)| ≤ 8.3×10⁻⁷")]),
            ("free D*: residual low", min(fres), 4e-9, 1e-9, [(N, "The residual falls to 4×10⁻⁹–2.1×10⁻⁷")]),
            ("free D*: residual high", max(fres), 2.1e-7, 1e-8, [(N, "The residual falls to 4×10⁻⁹–2.1×10⁻⁷")])]


@check
def fold_separation_free():
    """notes/LARGE_D_WALL.md (#822): the two folds' separation from free-D* fits, planted, from
    hp/data/fold_separation_planted.json and fold_separation.json (hp/fold_separation.py planted and real)"""
    import json
    N = "notes/LARGE_D_WALL.md"
    pl = json.load(open(os.path.join(ROOT, "hp/data/fold_separation_planted.json")))
    re_ = json.load(open(os.path.join(ROOT, "hp/data/fold_separation.json")))
    U, b = [str(u) for u in pl["usable"]], pl["bases"]
    E = ("1e-06", "1e-05")
    sep = lambda d: [b[u][e][d]["sep"] for u in U for e in E]                          # noqa: E731
    mis = max(abs(b[u][e][d]["Dl"] - (259.9033 + float(e) + float(d))) for u in b for e in E
              for d in ("0.0", "1e-07", "1e-06", "1e-05"))
    ru = [v for v in re_["bases"].values() if v["usable"]]
    t_r = [(N, "δ = 10⁻⁶ is recovered as 0.81–1.23×10⁻⁶ and δ = 10⁻⁵ as 0.75–1.22×10⁻⁵")]
    t_s = [(N, "The real largest separation at those bases is 8.3×10⁻⁷, at 259.4928")]
    return [("usable bases", len(U), 23, 1, [(N, "At 23 of the 26 bases")]),
            ("delta 1e-6 low", min(sep("1e-06")), 8.1e-7, 1e-8, t_r), ("delta 1e-6 high", max(sep("1e-06")), 1.23e-6, 1e-8, t_r),
            ("delta 1e-5 low", min(sep("1e-05")), 7.5e-6, 1e-7, t_r), ("delta 1e-5 high", max(sep("1e-05")), 1.22e-5, 1e-7, t_r),
            ("delta 0 largest", max(abs(x) for x in sep("0.0")), 6.9e-8, 1e-9, [(N, "δ = 0 reads at\n    most 6.9×10⁻⁸ there")]),
            ("largest D* misplacement", mis, 3.5e-6, 1e-7, [(N, "misplaces each series' D* by up to 3.5×10⁻⁶")]),
            ("the real S", re_["S"], 8.3e-7, 1e-8, t_s),
            ("the smallest recovered 1e-6", min(sep("1e-06")), 8.1e-7, 1e-8, [(N, "10⁻⁶ separation, 8.1×10⁻⁷")]),
            ("the bound", re_["bound"], 1e-5, 1e-6, [(N, "so the bound is the next planted δ, 10⁻⁵")]),
            ("real bases at the floor", sum(abs(v["sep"]) <= 1.11e-7 for v in ru), 21, 1,
             [(N, "At 21 of the 23 bases the real separation is at most 1.1×10⁻⁷")]),
            ("the largest of them", sorted(abs(v["sep"]) for v in ru)[-3], 1.1e-7, 1e-8,
             [(N, "the real separation is at most 1.1×10⁻⁷")])]


@check
def plan_split():
    """notes/LARGE_D_WALL.md (#736): the plans' coefficient change on the weak singular vectors, from
    hp/data/plan_split_D*.json (hp/plan_split.py RAWDIR D0) and plan_split_posthoc.json (plan_split.py posthoc)"""
    import json
    N = "notes/LARGE_D_WALL.md"
    js = {D: json.load(open(os.path.join(ROOT, "hp/data/plan_split_D%s.json" % D))) for D in ("252.2497", "252.6135")}
    ph = json.load(open(os.path.join(ROOT, "hp/data/plan_split_posthoc.json")))
    sh = [r["share"] for j in js.values() for p in ("kept", "new") for r in j["plans"][p]["rows"] if r["k"] in (7, 13)]
    sig = [x for j in js.values() for x in j["plans"]["kept"]["sigma"]]
    offd = [v["off_dz"][str(k)] for v in ph.values() for k in range(5, 25)]
    offz = [v["off_z"][str(k)] for v in ph.values() for k in range(5, 25)]
    rel = [x for v in ph.values() for r in v["coord_rel"].values() for x in r]
    t_s = [(N, "share of dz_k on their span is 0.9999978 to 0.9999997")]
    t_o = [(N, "The part off the span is 4.6×10⁻⁴ to 1.0×10⁻² of dz_k")]
    t_b = [(N, "the residual is 42–49%, and fitted on orders 5–14 it misses orders 15–24 by 61–72%")]
    return [("smallest sigma", min(sig), 3.9e-32, 1e-33, [(N, "Their σ are 3.9×10⁻³² to 1.5×10⁻³¹")]),
            ("largest sigma", max(sig), 1.5e-31, 1e-32, [(N, "Their σ are 3.9×10⁻³² to 1.5×10⁻³¹")]),
            ("the check's ratio", min(j["plans"]["kept"]["ratio"] for j in js.values()), 1.0, 1e-6,
             [(N, "‖J v₁‖/σ₁ = 1.000000 from the exact Jacobian")]),
            ("share at 7 and 13, low", min(sh), 0.9999978, 1e-7, t_s),
            ("share at 7 and 13, high", max(sh), 0.9999997, 1e-7, t_s),
            ("planted error", max(j["planted"]["err"] for j in js.values()), 1.3e-13, 1e-14,
             [(N, "comes back to 1.3×10⁻¹³")]),
            ("off-span dz, low", min(offd), 4.6e-4, 1e-5, t_o), ("off-span dz, high", max(offd), 1.0e-2, 1e-3, t_o),
            ("off-span z, low", min(offz), 3.8e-4, 1e-5, [(N, "3.8×10⁻⁴ to 6.5×10⁻³")]),
            ("off-span z, high", max(offz), 6.5e-3, 1e-4, [(N, "3.8×10⁻⁴ to 6.5×10⁻³")]),
            ("the spans' agreement", max(1 - v["span_cos_min"] for v in ph.values()), 1e-15, 1e-15,
             [(N, "the same weak span to 10⁻¹⁵")]),
            ("the sigma agreement", max(max(v["sigma_rel"]) for v in ph.values()), 9e-8, 1e-8,
             [(N, "their σ agree to 9×10⁻⁸")]),
            ("coordinates' change, low", min(rel), 7e-4, 1e-4, [(N, "by 0.07–2.6% at orders 7 and 13")]),
            ("coordinates' change, high", max(rel), 2.6e-2, 1e-3, [(N, "by 0.07–2.6% at orders 7 and 13")]),
            ("one B, in sample low", min(v["B_in"] for v in ph.values()), 0.42, 0.01, t_b),
            ("one B, in sample high", max(v["B_in"] for v in ph.values()), 0.49, 0.01, t_b),
            ("one B, out of sample low", min(v["B_out"] for v in ph.values()), 0.61, 0.01, t_b),
            ("one B, out of sample high", max(v["B_out"] for v in ph.values()), 0.72, 0.01, t_b)]


@check
def t4fit():
    """notes/LARGE_D_WALL.md (#825): T4's pairs at the real series' amplitude mix, from hp/data/jet_t4fit.json
    (hp/jet_singularity.py planted --case T4fit --jet I712-dh370/repro/jet_pin3_D255.7661.npz)"""
    import json
    N = "notes/LARGE_D_WALL.md"
    j = json.load(open(os.path.join(ROOT, "hp/data/jet_t4fit.json")))
    run = j["runs"]["T4 background:1e-06"]
    near = lambda a, arg: [p for p in run["poles"] if abs(p["abs"] / a - 1) <= 0.03 and abs(p["arg"] - arg) <= 3][0]  # noqa: E731
    pA, pn = near(5.012, 91.4), near(3.998, 44.7)
    extra = [p for p in run["poles"] if abs(p["abs"] - 3.594) < 0.01][0]
    fifth = [p for p in j["real_poles"] if abs(p["abs"] - 4.235) < 0.01][0]
    t_f = [(N, "The four pairs leave a relative residual of 0.86 rms, at most 1.59")]
    t_r = [(N, "The plant's root test, 3.664, is within 0.5% of the real 3.682")]
    t_p = [(N, "Padé recovers A at |s| 5.012 and 91.4°, and the near\n  track at 3.998 and 44.7°")]
    return [("fit rms", j["fit_rms"], 0.86, 0.01, t_f), ("fit largest", j["fit_max"], 1.59, 0.01, t_f),
            ("the plant's root test", run["rho"], 3.664, 1e-3, t_r), ("the real root test", j["rho_real"], 3.682, 1e-3, t_r),
            ("A's |s|", pA["abs"], 5.012, 1e-3, t_p), ("A's arg", pA["arg"], 91.4, 0.1, t_p),
            ("near's |s|", pn["abs"], 3.998, 1e-3, t_p), ("near's arg", pn["arg"], 44.7, 0.1, t_p),
            ("approximants per track", max(pA["n"], pn["n"]), 3, 1, [(N, "Each needs 3 approximants")]),
            ("the unplanted pole's |s|", extra["abs"], 3.594, 1e-3, [(N, "stable pole at |s| 3.594 and 43.7°")]),
            ("the unplanted pole's arg", extra["arg"], 43.7, 0.1, [(N, "stable pole at |s| 3.594 and 43.7°")]),
            ("the real fifth pole's |s|", fifth["abs"], 4.235, 1e-3, [(N, "at |s| 4.235 and 16°, which the model")]),
            ("the real fifth pole's arg", fifth["arg"], 16, 1, [(N, "at |s| 4.235 and 16°, which the model")]),
            ("the verdict", float(j["ok"]), 1, 1, [(N, "At the real series' own amplitude mix, Padé recovers both tracks")])]


@check
def ks_vs_res():
    """notes/FACTORED_HORIZON.md 4.3 (#734): the ks of the D 40-61 node law's runs against 1.9 Re s, from
    hp/data/ks_vs_res.csv (hp/ks_vs_res.py)"""
    import csv
    N = "notes/FACTORED_HORIZON.md"
    rows = list(csv.DictReader(open(os.path.join(ROOT, "hp/data/ks_vs_res.csv"))))
    node = [r for r in rows if r["run"] == "node"]
    t = [(N, "Its 15 runs used\n  ks = 160 and their scan states ks = 100, at least 3.19 Re s from D 40.02 to 60.00")]
    return [("node runs", len(node), 15, 1, t), ("node runs' ks", max(int(r["ks"]) for r in node), 160, 1, t),
            ("the states' ks", max(int(r["ks"]) for r in rows if r["run"] == "state"), 100, 1, t),
            ("the smallest ks / Re s", min(float(r["ks_over_Re_s"]) for r in rows), 3.19, 0.01, t),
            ("the lowest D", min(float(r["D"]) for r in rows), 40.02, 0.01, t),
            ("the highest D", max(float(r["D"]) for r in rows), 60.00, 0.01, t),
            ("flagged runs", sum(bool(r["flag"]) for r in rows), 0, 1, [(N, "so none lies below 1.9 Re s")])]


@check
def table_errs_all(precut=False, extra_row=False):
    """every row of hp/data/delta_all.csv has an err or a reason named in its err_kind (#764). The full-system
    quad-double rows with one start (71.0, 72.8) take the larger two-start spread of the nearest qd rows below and
    above. The low-D rows solved at one M (3.72-3.8 at M 80) take that M's departure from the best value at the nearest
    D below and above with a larger M (hp/export_lowD.py). From 4.25 to 8.2 the rows are #1231's lifts of #766's and
    #775's M 64 relayouts, with the measured change from the next lower M as err (dM). Delta(7)'s err stays below half
    the last digit the README quotes. table_composition and bias_error_bars add the table of notes/QUAD_DOUBLE.md 13.25 (rows, D range
    and err range of each kind) and the D ranges of notes/BIAS.md's error-bar kinds. precut reads the qd and pinned rows without the freezing cut in their err: --selftest reruns this check with it
    (MUTATIONS) and demands that it fail. extra_row adds one dd row to the table, as a table that grew without its note would
    have: --selftest reruns this check with it and demands that it fail"""
    import csv
    rows = delta_all_rows(precut)
    if extra_row:
        rows = rows + [dict(next(r for r in rows if r["kind"] == "dd"), D="9999")]
    at = {(r["kind"], float(r["D"])): r for r in rows}
    err = lambda kind, D: float(at[(kind, D)]["err"] or "nan")  # noqa: E731
    kinds = lambda ek: [r for r in rows if base_kind(r) == ek]  # noqa: E731
    kgap = {float(r["D"]): float(r["err"]) for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_qd.csv")))}
    txt7 = [("README.md", "| 7 | 2.84275320647 | 0.439991242 |"),
            ("notes/LOW_D.md", "1.8×10⁻¹⁷ at\nD = 7")]
    m64 = [r for r in rows if r["source"] == "data/delta_dd.csv:lowD-M64" and 4.25 <= float(r["D"]) <= 8.2]
    lowd = {(r["D"], r["M"]): r for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_dd_lowD.csv")))}
    out = [("rows of any kind without an err or a named reason", sum(not r["err"] and not r["err_kind"] for r in rows),
             0, 1, []),
            ("qd rows with the neighbouring starts' spread", len(kinds("starts neighbours")), 0, 1, []),
            ("qd rows whose err is the kernel gap plus the freezing cut (#940, #1176)",
             sum(r["err_kind"] == "kernel + cut" for r in rows), 0, 1, []),
            ("qd and pinned rows whose err is the kernel gap, c21 and the route difference (kfreeze 21 values, #1176)",
             sum(r["err_kind"] == "kernel + c21 + route" for r in rows), 25, 1, []),
            ("pinned quad-double rows that are one-step values, err the larger of the kernel gap and the polish's move, plus the cut",
             sum(r["err_kind"] == "one-step + cut" for r in rows), 1, 1, []),
            ("qd rows whose err_kind lacks the freezing cut", sum(r["err_kind"] == "kernel" for r in rows), 0, 1, []),
            ("low-D rows with the neighbouring dM", len(kinds("dM neighbours")), 0, 1, []),
            ("low-D rows with the dM below only", len(kinds("dM neighbours one-sided")), 0, 1, []),
            ("M 64 rows from 4.25 to 8.2", len(m64), 0, 1, [("notes/LOW_D.md", "No row from D 4.25 to 8.2 stays at\nM 64")]),
            ("qd kernel gap at 71.0 (delta_qd.csv)", kgap[71.0], 2.4e-23, 0.1e-23, []),
            ("qd kernel gap at 72.8 (delta_qd.csv)", kgap[72.8], 2.4e-23, 0.1e-23, []),
            ("M 192 err at 3.72 (dM)", err("dd", 3.72), 3.0e-19, 0.1e-19, [("notes/LOW_D.md", "+3.0×10⁻¹⁹ at D 3.72 (M 192)")]),
            ("M 160 err at 4.25 (dM)", err("dd", 4.25), 1.3e-20, 0.1e-20, [("notes/LOW_D.md", "+1.3×10⁻²⁰ at D 4.25 (M 160)")]),
            ("M 128 - M 96 change at 4.25", float(lowd[("4.25", "128")]["change_from_lower_M"]), -2.6e-15, 0.1e-15,
             [("notes/LOW_D.md", "−2.6×10⁻¹⁵ at D 4.25")]),
            ("M 96 - M 64 change at 4.25", float(lowd[("4.25", "96")]["change_from_lower_M"]), -8.2e-11, 0.1e-11,
             [("notes/LOW_D.md", "−8.2×10⁻¹¹ at D 4.25")]),
            ("M 64 - M 48 change at 4.25", float(lowd[("4.25", "64")]["change_from_lower_M"]), -5.2e-9, 0.1e-9,
             [("notes/LOW_D.md", "−5.2×10⁻⁹ at D 4.25")]),
            ("M 96 err at 7 (dM)", err("dd", 7.0), 2.4e-22, 0.1e-22, [("notes/LOW_D.md", "+2.4×10⁻²² at 7")]),
            ("M 64 - M 48 change at 7", float(lowd[("7.0", "64")]["change_from_lower_M"]), 1.8e-17, 0.1e-17, txt7),
            ("M 96 err at 8.2 (dM)", err("dd", 8.2), 1.8e-26, 0.1e-26, [("notes/LOW_D.md", "−1.8×10⁻²⁶ at D 8.2 (M 96)")]),
            ("Delta(7)'s err below half the README's last digit", int(err("dd", 7.0) < 0.5e-11), 1, 1, txt7)]
    return out + table_composition(rows)


def table_composition(rows):
    """notes/QUAD_DOUBLE.md 13.25: the rows of hp/data/delta_all.csv by kind, their D range and the range of their err by err_kind
    (the table of the section). A row's kind and err_kind are those of the file, so a new kind or a rebuilt err shows here first"""
    Q = "notes/QUAD_DOUBLE.md"
    kind = lambda k: [r for r in rows if r["kind"] == k]                                  # noqa: E731
    ek = lambda k, *e: [r for r in kind(k) if r["err_kind"] in e]                          # noqa: E731
    D = lambda rs: [float(r["D"]) for r in rs]                                             # noqa: E731
    E = lambda rs: [float(r["err"]) for r in rs]                                           # noqa: E731
    out = [("delta_all.csv rows", len(rows), 2546, 1, [(Q, "wrote 2295 rows.\nThe table now has 2546:")])]

    def span(name, k, rows_q, d_lo, d_hi, du_lo, du_hi, t):
        rs = kind(k)
        return [(f"{name} rows", len(rs), rows_q, 1, t), (f"{name} lowest D", min(D(rs)), d_lo, du_lo, t),
                (f"{name} highest D", max(D(rs)), d_hi, du_hi, t)]

    def err(name, rs, n, lo, hi, u_lo, u_hi, t):
        o = [(f"{name} rows", len(rs), n, 1, t), (f"{name} smallest err", min(E(rs)), lo, u_lo, t)]
        return o + ([(f"{name} largest err", max(E(rs)), hi, u_hi, t)] if hi is not None else [])
    t = "| 1263 | 3.04315–67.7671 |"
    out += span("dd", "dd", 1263, 3.04315, 67.7671, 1e-5, 1e-4, [(Q, t)])
    out += err("dd dM", ek("dd", "dM"), 64, 1.8e-26, 9.1e-13, 0.1e-26, 0.1e-13, [(Q, "dM 1.8e-26 to 9.1e-13 (64)")])
    out += err("dd check", ek("dd", "check"), 1116, 1.0e-16, 2.0e-15, 0.1e-16, 0.1e-15, [(Q, "check 1.0e-16 to 2.0e-15 (1116)")])
    out += err("dd check envelope or unconverged", ek("dd", "check envelope", "check envelope extrapolated", "unconverged"), 83, 2e-16, 9.2e-15,
               1e-16, 0.1e-15, [(Q, "check envelope or unconverged 2e-16 to 9.2e-15 (83)")])
    out += span("qd", "qd", 56, 67.7422, 73.0, 1e-4, 0.1, [(Q, "| 56 | 67.7422–73.0 |")])
    out += err("qd kernel + c21 + route", ek("qd", "kernel + c21 + route"), 25, 2.8e-23, 2.8e-23, 0.1e-23, 0.1e-23,
               [(Q, "kernel + c21 + route 2.8e-23 (25)")])[:2]
    out += err("qd kf21 vs cut", ek("qd", "kf21 vs cut"), 31, 2.8e-19, 3.1e-19, 0.1e-19, 0.1e-19, [(Q, "kf21 vs cut 2.8e-19 to 3.1e-19 (31)")])
    out += span("pinned", "pinned", 835, 67.7676, 73.2657, 1e-4, 1e-4, [(Q, "| 835 | 67.7676–73.2657 |")])
    out += err("pinned", kind("pinned"), 835, 9.3e-16, 1.2e-14, 0.1e-16, 0.1e-14, [(Q, "plus the freezing cut, 9.3e-16 to 1.2e-14 |")])[1:]
    out += span("direct", "direct", 196, 74.0, 100000.0, 0.1, 0.1, [(Q, "| 196 | 74.0–100000.0 |")])
    tl = [(Q, "ladder err_sum 4.4e-26 to 9.9e-20 (195), held bias 5.3e-10 (1)")]
    out += err("direct ladder err_sum", [r for r in kind("direct") if r["err_kind"].startswith("ladder err_sum")], 195, 4.4e-26, 9.9e-20,
               0.1e-26, 0.1e-20, tl)
    out += err("direct held bias", [r for r in kind("direct") if r["err_kind"].startswith("held bias")], 1, 5.3e-10, None, 0.1e-10, None, tl)
    out += span("ladder_fit", "ladder_fit", 196, 217.13, 5656.85, 0.01, 0.01, [(Q, "| 196 | 217.13–5656.85 |")])
    out += err("ladder_fit", kind("ladder_fit"), 196, 7.0e-26, 3.6e-18, 0.1e-26, 0.1e-18, [(Q, "ladder fit 7.0e-26 to 3.6e-18")])[1:]
    out.append(("chain_fit rows", len(kind("chain_fit")), 0, 1, [(Q, "No chain_fit row is left")]))
    return out + bias_error_bars(rows) + table_counts_in_notes(rows)


def table_counts_in_notes(rows):
    """counts the notes take from hp/data/delta_all.csv and hp/data/delta_published_compare.csv: the rows below D 8 and in each band of
    notes/TAYLOR_DISCS.md 6 (lo <= D < hi), the line of D 50.007491 in the file (notes/RT_FORMULATION.md 15.4), and the EEG rows at D 60-200"""
    import csv
    T, R, E = "notes/TAYLOR_DISCS.md", "notes/RT_FORMULATION.md", "notes/LIT_GAPS_EEG.md"
    low = [float(r["D"]) for r in rows if float(r["D"]) < 8]
    out = [("rows of delta_all.csv below D 8", len(low), 60, 1, [(T, "against the 60 stored rows below D 8")])]
    for lo, hi, n in ((3, 3.1, 14), (3.1, 3.5, 14), (3.5, 4, 13), (4, 6, 8), (6, 8, 11)):
        out.append((f"rows of delta_all.csv with {lo} <= D < {hi}", sum(lo <= d < hi for d in low), n, 1, [(T, f"| {lo} to {hi} | {n} |")]))
    lines = open(os.path.join(ROOT, "hp/data/delta_all.csv"), encoding="utf-8").read().split("\n")
    out.append(("line of D 50.007491 in delta_all.csv", next(i + 1 for i, l in enumerate(lines) if l.startswith("50.007491,")), 520, 1,
                [(R, "hp is line 520 of `hp/data/delta_all.csv`")]))
    pc = [r for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_published_compare.csv")))
          if r["published_ref"] == "EEG2026" and 60 <= float(r["D"]) <= 200]
    return out + [("EEG2026 rows of delta_published_compare.csv at D 60-200", len(pc), 141, 1, [(E, "(`eeg_gap_shape.py`; 141 rows;")])]


def bias_error_bars(rows):
    """notes/BIAS.md "What each error bar is": the D range of each kind where the table determines it. dM is the err_kind of the dd rows
    below D 8.25; starts is the spread of the rows of hp/data/delta_qd.csv; pins is the pinned rows; fits and fits extrapolated are the
    chain_fit rows of both hp/data/delta_all.csv and hp/data/delta_replaced.csv (chain_fit_rows), 18 and 325 of them"""
    import csv
    B = "notes/BIAS.md"
    dm = [float(r["D"]) for r in rows if r["kind"] == "dd" and r["err_kind"] == "dM"]
    qd = [float(r["D"]) for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_qd.csv")))]
    pin = [float(r["D"]) for r in rows if r["kind"] == "pinned"]
    ch = chain_fit_rows()
    fits = [float(r["D"]) for r in ch if r["err_kind"].startswith("fits") and r["err_kind"] != "fits extrapolated"]
    ext = [float(r["D"]) for r in ch if r["err_kind"] == "fits extrapolated"]
    n_all = sum(r["kind"] == "chain_fit" for r in rows)
    tf = [(B, "| chain_fit, 74–245.64 |")]
    te = [(B, "| chain_fit, 258.996–259.715 |")]
    tn = [(B, "0 in\n`hp/data/delta_all.csv` and 343 in `hp/data/delta_replaced.csv`")]
    return [("dM rows' highest D", max(dm), 8.2, 0.1, [(B, "double-double full system, D ≤ 8.2 |")]),
            ("starts: lowest D of delta_qd.csv", min(qd), 67.74, 0.01, [(B, "quad-double full system, 67.74–73 |"), ("README.md", "or quad-double (67.74–73);")]),
            ("starts: highest D of delta_qd.csv", max(qd), 73, 0.01, [(B, "quad-double full system, 67.74–73 |")]),
            ("pins: lowest D of the pinned rows", min(pin), 67.77, 0.01, [(B, "pinned runs, 67.77–73.27 |")]),
            ("pins: highest D of the pinned rows", max(pin), 73.27, 0.01, [(B, "pinned runs, 67.77–73.27 |")]),
            ("fits: lowest D of the chain_fit rows", min(fits), 74, 1, tf), ("fits: highest D of the chain_fit rows", max(fits), 245.64, 0.01, tf),
            ("fits extrapolated: lowest D", min(ext), 258.996, 0.001, te), ("fits extrapolated: highest D", max(ext), 259.715, 0.001, te),
            ("chain_fit rows in delta_all.csv", n_all, 0, 1, tn), ("chain_fit rows in delta_replaced.csv", len(ch) - n_all, 343, 1, tn)]


@check
def kf21_rows(shift=0.0, drop=0, move=0.0):
    """hp/data/delta_kf21.csv (hp/kf21_rows.py, #1176): the rows whose Delta is the kfreeze 21 value are the rows of
    hp/data/delta_all.csv at those D. In D 68.0 to 70.114552 their err is the kernel gap, |c21| of the nearest measured D
    (data/freezing_cut.csv) and the route difference; past it, where the plant is not recovered, their err is the larger of
    3e-4 c13(D) and |dev|, dev the polish less the stored Delta less the cut (kf21 vs cut), and dev is checked against the stored
    Delta of data/delta_qd.csv. The one-step row (T84-mac pinned7_dz) carries the larger of the kernel gap and its polish's
    move, plus the cut. The err is stored to two digits, so it is compared to half a unit of its last one. shift moves the
    expected err of every kfreeze 21 and one-step row, drop leaves the first rows of delta_all.csv out of the lookup and
    move shifts the stored Delta that dev is checked against: --selftest reruns this check with each (MUTATIONS) and demands
    that it fail"""
    import csv
    from fractions import Fraction
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import freezing_cut
    kf = list(csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_kf21.csv"))))
    da = {round(float(r["D"]), 6): r for r in delta_all_rows()}
    for r in kf[:drop]:
        da.pop(round(float(r["D"]), 6), None)
    new = [r for r in kf if r["use"] == "kf21"]
    inr = [r for r in new if r["err_kind"] == "kernel + c21 + route"]
    out = [r for r in new if r["err_kind"] == "kf21 vs cut"]
    one = [r for r in kf if r["use"] == "onestep"]
    qd = {round(float(r["D"]), 6): r for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_qd.csv")))}
    parts = ("Delta_q0", "Delta_q1", "Delta_q2", "Delta_q3")
    row = lambda r: da.get(round(float(r["D"]), 6))  # noqa: E731
    half = lambda x: 0.5 * 10 ** (int(f"{float(x):.1e}".partition("e")[2]) - 1)  # noqa: E731
    off = lambda r, want: row(r) is None or abs(float(row(r)["err"]) - want) > half(row(r)["err"])  # noqa: E731
    delta = lambda r, cols: sum(Fraction(float(r[c])) for c in cols)  # noqa: E731
    stored = lambda r: delta(qd[round(float(r["D"]), 6)], parts) + Fraction(move)  # noqa: E731
    c13 = lambda r: freezing_cut.at(float(r["D"]))  # noqa: E731
    sub = [r for r in out if round(float(r["D"]), 6) in qd]
    return [("rows of delta_kf21.csv with the kfreeze 21 value in D 68.0 to 70.114552", len(inr), 25, 1, []),
            ("rows of delta_kf21.csv with the kfreeze 21 value past D 70.114552 (kf21 vs cut) or below D 68.0", len(out), 31, 1, []),
            ("rows of delta_kf21.csv that are one-step values", len(one), 1, 1, []),
            ("kfreeze 21 rows whose Delta parts in delta_all.csv differ from delta_kf21.csv's",
             sum(row(r) is None or any(row(r)[c] != r[c] for c in parts) for r in new), 0, 1, []),
            ("kfreeze 21 rows whose err_kind in delta_all.csv differs from delta_kf21.csv's",
             sum(row(r) is None or row(r)["err_kind"] != r["err_kind"] for r in new), 0, 1, []),
            ("rows of D 68.0 to 70.114552 whose err is not the kernel gap + |c21| + the route difference",
             sum(off(r, float(r["kgap"]) + abs(freezing_cut.nearest(float(r["D"]), col="c21")[0]) + float(r["route"]) + shift)
                 for r in inr), 0, 1, []),
            ("kf21 vs cut rows whose err is not max(3e-4 c13(D), |dev|)",
             sum(off(r, max(3e-4 * c13(r), abs(float(r["dev"]))) + shift) for r in out), 0, 1, []),
            ("kf21 vs cut rows whose dev is not Delta21 - (the stored Delta - c13(D)), qd rows",
             sum(abs(float(delta(r, parts) - (stored(r) - Fraction(c13(r)))) - float(r["dev"])) > 1e-5 * abs(float(r["dev"])) + 1e-30
                 for r in sub), 0, 1, []),
            ("kf21 vs cut rows whose |dev| is above 3e-4 c13(D)", sum(abs(float(r["dev"])) > 3e-4 * c13(r) for r in out), 0, 1, []),
            ("one-step rows whose err_kind is not one-step + cut",
             sum(row(r) is None or row(r)["err_kind"] != "one-step + cut" for r in one), 0, 1, []),
            ("one-step rows whose err is not max(kernel gap, move) + c13(D)",
             sum(off(r, max(float(r["kgap"] or 2.4e-23), abs(float(r["move"]))) + freezing_cut.at(float(r["D"])) + shift)
                 for r in one), 0, 1, [])]


@check
def pinned_qd_second():
    """notes/QUAD_DOUBLE.md 12.4: each pin's quad-double Delta_full1 against the second full-system solutions at D 71.5
    and 73.0, the column minus_qd2 of hp/data/delta_pinned_qd.csv (hp/export_pinned_qd.py; #762), and against the first
    (minus_qd)"""
    import csv
    N = "notes/QUAD_DOUBLE.md"
    rows = {(round(float(r["D"]), 4), int(r["pin"])): r
            for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_pinned_qd.csv")))}
    v = lambda D, p, c: float(rows[(D, p)][c] or "nan")  # noqa: E731
    t7 = [(N, "pin 7's Δ_full1 lies -5.8e-32 from\nthe second solution at 71.5 and +2.9e-29 at 73.0")]
    t1 = [(N, "against +3.8e-28 and -8.1e-28 from the first")]
    t5 = [(N, "pin 5's lies -5.1e-32\nat 71.5 and +1.9e-26 at 73.0")]
    return [("pin 7 minus the second solution at 71.5", v(71.5, 7, "minus_qd2"), -5.8e-32, 1e-33, t7),
            ("pin 7 minus the second solution at 73.0", v(73.0, 7, "minus_qd2"), 2.9e-29, 1e-30, t7),
            ("pin 7 minus the first solution at 71.5", v(71.5, 7, "minus_qd"), 3.8e-28, 1e-29, t1),
            ("pin 7 minus the first solution at 73.0", v(73.0, 7, "minus_qd"), -8.1e-28, 1e-29, t1),
            ("pin 5 minus the second solution at 71.5", v(71.5, 5, "minus_qd2"), -5.1e-32, 1e-33, t5),
            ("pin 5 minus the second solution at 73.0", v(73.0, 5, "minus_qd2"), 1.9e-26, 1e-27, t5),
            ("rows with a second-solution difference", sum(bool(r["minus_qd2"]) for r in rows.values()), 4, 1, [])]


@check
def pinned_qd_table():
    """notes/QUAD_DOUBLE.md 12.4: the quad-double Delta_full1 of the pinned solutions against
    hp/data/delta_pinned_qd.csv (hp/export_pinned_qd.py, the exact sums of T84-mac's *_fullcorr.jsonl records; #758).
    The section's two tables are read from the note: each Delta_full1 and T75's double-double value to its printed
    digits, each difference, |F|, correction and |dz| to its printed precision. Then the figures of the text"""
    import csv
    import mpmath as mp
    N, A = "notes/QUAD_DOUBLE.md", "notes/CONSISTENCY_AUDIT.md"
    nan = float("nan")
    rows = {(round(float(r["D"]), 4), int(r["pin"])): r
            for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_pinned_qd.csv")))}
    sec = DOCS[N].split("\n### 12.4 ", 1)[1].split("\n### 12.5 ", 1)[0].splitlines()

    def table(head):
        """the cells of each body row of the table whose header starts with head"""
        i = next((k for k, x in enumerate(sec) if x.startswith(head)), len(sec))
        out = []
        for x in sec[i + 2:]:
            if not x.startswith("|"):
                break
            out.append([c.strip() for c in x.strip().strip("|").split("|")])
        return out

    def sci(label, have, cell):
        """a printed number (1.2e-32, -5.3e-29, 2e-10) against the file's, to its last printed digit"""
        m = re.fullmatch(r"[+-]?\d+(?:\.(\d+))?e([+-]?\d+)", cell)
        if not m:
            return (label, float(have or nan), nan, 1.0, [])
        return (label, float(have or nan), float(cell), 10.0 ** (int(m.group(2)) - len(m.group(1) or "")), [])

    def decimal(label, have, cell):
        """a printed decimal of up to 22 digits against the file's, as its offset from its first 12 decimals"""
        if not re.fullmatch(r"\d\.\d{12,}", cell) or not have:
            return (label, nan, nan, 1.0, [])
        with mp.workdps(60):
            base = mp.mpf(cell[:14])
            return (label, float(mp.mpf(have) - base), float(mp.mpf(cell) - base), 10.0 ** (2 - len(cell)), [])
    items, full1, seen = [], 0, set()
    for c in table(r"| D | pin | full-system \|F\|"):
        D, pin = float(c[0]), int(c[1].split()[0])
        r = rows.get((D, pin), {})
        seen.add((D, pin))
        tag = f"D {c[0]} pin {pin}"
        items += [sci(f"{tag}: |F| at the pinned solution", r.get("F_full"), c[2]),
                  sci(f"{tag}: correction", r.get("correction"), c[3]),
                  decimal(f"{tag}: Delta_full1", r.get("Delta"), c[4])]
        full1 += 1
        m = re.fullmatch(r"(\d\.\d+) \(pin 7\)(?:, \.\.\.(\d+) \(pin 5\))?", c[5])
        if c[5] and not m:
            items.append((f"{tag}: T75's double-double Delta_full1", nan, nan, 1.0, []))
        elif m:
            items.append(decimal(f"{tag}: T75's pin 7 Delta_full1", r.get("dd_pin7"), m.group(1)))
            if m.group(2):
                p5 = m.group(1)[:-len(m.group(2))] + m.group(2)
                items.append(decimal(f"{tag}: T75's pin 5 Delta_full1", r.get("dd_pin5"), p5))
    for c in table("| D | Delta_full1 (pin 7 and pin 5)"):
        D = float(c[0])
        r7, r5 = rows.get((D, 7), {}), rows.get((D, 5), {})
        seen |= {(D, 7), (D, 5)}
        items += [decimal(f"D {c[0]} pin 7: Delta_full1", r7.get("Delta"), c[1]),
                  decimal(f"D {c[0]} pin 5: Delta_full1", r5.get("Delta"), c[1]),
                  sci(f"D {c[0]}: pin 7 - pin 5", r7.get("minus_other_pin"), c[2])]
        full1 += 2
        q, dz = [x.strip() for x in c[3].split(",")] if c[3] else ["", ""], [x.strip() for x in c[4].split(",")]
        for pin, r, x, z in ((7, r7, q[0], dz[0]), (5, r5, q[-1], dz[-1])):
            items += [sci(f"D {c[0]} pin {pin}: the full step's |dz|", r.get("dz"), z),
                      sci(f"D {c[0]} pin {pin}: minus the full system's", r.get("minus_qd"), x) if x else
                      (f"D {c[0]} pin {pin}: a full-system value the table leaves out", float(bool(r.get("minus_qd"))),
                       0.0, 1.0, [])]
    items += [("Delta_full1 values in the two tables", full1, 18, 1, []),
              ("records of delta_pinned_qd.csv in the tables", len(seen & set(rows)), 16, 1, [])]
    with mp.workdps(60):
        def at(D, pin, col):
            return mp.mpf(rows[(D, pin)][col])
        F = 73.2657
        leg = [r for (D, p), r in rows.items() if 71.0 <= D <= 73.1]
        qd = [r for r in leg if r["minus_qd"]]
        items += [("the frontier's pinned Delta, pin 3 - pin 1", float(at(F, 3, "Delta_pinned") - at(F, 1, "Delta_pinned")),
                   2.2e-15, 0.1e-15, [(N, "The two converged Delta differ by 2.2e-15")]),
                  ("T75's double-double pins at 73.1, 7 - 5", float(abs(at(73.1, 7, "dd_pin7") - at(73.1, 7, "dd_pin5"))),
                   8.6e-15, 0.1e-15, [(N, "2e-16 typically and 8.6e-15 at 73.1")]),
                  ("the leg's smallest pins' spread", min(abs(float(r["minus_other_pin"])) for r in leg), 7.1e-33, 0.1e-33,
                   [(N, "to between 7.1e-33 (71.5)")]),
                  ("the leg's largest pins' spread", max(abs(float(r["minus_other_pin"])) for r in leg), 9.0e-25, 0.1e-25,
                   [(N, "9.0e-25 (73.1) here"), (N, "spread, 9.0e-25 or better")]),
                  ("both pins against the full system", max(abs(float(r["minus_qd"])) for r in qd), 1.8e-26, 0.1e-26,
                   [(N, "both pins lie within 1.8e-26 of"), (N, "to within 1.8e-26 where the full system converged")]),
                  ("pin 7 against the full system", max(abs(float(r["minus_qd"])) for r in qd if r["pin"] == "7"), 8.1e-28,
                   0.1e-28, [(N, "lies within 8.1e-28 of it")]),
                  ("D with a full-system value where pin 7's full step is the smaller",
                   sum(float(r["dz"]) < float(rows[(round(float(r["D"]), 4), 5)]["dz"]) for r in qd if r["pin"] == "7"), 4,
                   1, [(N, "Pin 7, whose full step is the smaller there")])]
        sp = {round(float(r["D"]), 4): r.get("spread_nov5") or r["spread"]
              for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/delta_qd.csv")))}
        items += [(f"delta_qd.csv's Nov 5 two-start spread at {D}", float(sp[D] or nan), q, 0.1e-28,
                   [(N, "(3.8e-28 at 71.5 and 8.4e-28 at 73.0, a spread between Taylor plans")])
                  for D, q in ((71.5, 3.8e-28), (73.0, 8.4e-28))]
        items += [("71.0: the pins against the full system", max(abs(float(rows[(71.0, p)]["minus_qd"])) for p in (7, 5)),
                   2.0e-28, 0.1e-28, [(N, "lie within 2.0e-28 (71.0) and 3.8e-28 (71.5) of it")]),
                  ("71.5: the pins against the full system", max(abs(float(rows[(71.5, p)]["minus_qd"])) for p in (7, 5)),
                   3.8e-28, 0.1e-28, [(N, "lie within 2.0e-28 (71.0) and 3.8e-28 (71.5) of it")]),
                  ("the frontier's pins' spread", abs(float(rows[(F, 3)]["minus_other_pin"])), 5.0e-16, 0.1e-16,
                   [(N, "5.0e-16 (a spread between two systems, not a bound)")]),
                  ("the frontier's full step |dz|", float(rows[(F, 3)]["dz"]), 7.9e-6, 0.1e-6,
                   [(N, "|dz| is 7.9e-6 against 1.6e-9 at 72.4")]),
                  ("72.4's full step |dz|, pin 7", float(rows[(72.4, 7)]["dz"]), 1.6e-9, 0.1e-9,
                   [(N, "|dz| is 7.9e-6 against 1.6e-9 at 72.4")])]
        t = [(N, "1.06e-14 and 1.11e-14 above them"), (A, "1.06×10⁻¹⁴ and 1.11×10⁻¹⁴ above the two quad-double ones")]
        items += [(f"the frontier's double-double Delta_full1 above pin {p}'s",
                   float(at(F, p, "dd_pin7") - at(F, p, "Delta")), q, 0.01e-14, t) for p, q in ((1, 1.06e-14), (3, 1.11e-14))]
    return items


@check
def profile_table():
    """README "How the solution scales with D": the profile F and the centre
    lapse on the double-double states nearest D = 20, 30, 40, 50, 60 (hp/data/largeD_F_all.csv, hp/largeD_F_all.py)"""
    import csv
    rows = list(csv.DictReader(open(os.path.join(ROOT, "hp/data/largeD_F_all.csv"))))
    out = []
    quoted = {20: ("3.480", "0.130", "0.024", "3.021", "6.162"), 30: ("3.212", "0.105", "0.016", "3.201", "5.218"),
              40: ("3.086", "0.093", "0.012", "3.304", "4.804"), 50: ("3.011", "0.085", "0.0097", "3.372", "4.568"),
              60: ("2.962", "0.080", "0.0085", "3.421", "4.416")}
    cols = ("F1", "F3_over_F1", "F5_over_F1", "n_one_minus_c0", "F2_mean")
    for D, q in quoted.items():
        r = min(rows, key=lambda r: abs(float(r["D"]) - D))
        txt = [("README.md", f"| {D} | " + " | ".join(q) + " |")]
        for c, s in zip(cols, q):
            unit = 10.0 ** -len(s.split(".")[1])
            out.append((f"{c} at D {float(r['D']):.2f}", float(r[c]), float(s), unit, txt))
    return out


@check
def ell_table():
    """README "Scalar multiplet with ℓ = 1": Δ and γ of the ℓ = 1 multiplet at D = 4-9
    (solver/matter/data/l1_kc23r.jsonl for D = 5-9, k_c = 23; l1_D4_kc47.jsonl for D = 4, k_c = 47, converged in k_c
    (#811); matter/ELL.md's table, solver/matter/ell_table.py)"""
    d = os.path.join(ROOT, "solver/matter/data")
    rows = {}
    for line in open(os.path.join(d, "l1_kc23r.jsonl")):
        r = json.loads(line)
        rows[r["D"]] = r
    g4 = d4 = json.loads(open(os.path.join(d, "l1_D4_kc47.jsonl")).readline())
    dq = ("0.4598611", "0.7833439", "0.9115281", "0.9639878", "0.9837905", "0.988205")
    gq = ("0.118904", "0.215509", "0.265565", "0.295733", "0.316203", "0.331286")
    txt = [("README.md", "| Δ | " + " | ".join(dq) + " |"), ("README.md", "| γ | " + " | ".join(gq) + " |")]
    delta = [d4["Delta"]] + [rows[D]["Delta"] for D in (5.0, 6.0, 7.0, 8.0, 9.0)]
    gamma = [g4["gamma"]] + [rows[D]["gamma"] for D in (5.0, 6.0, 7.0, 8.0, 9.0)]
    out = []
    for D, v, s in zip(range(4, 10), delta, dq):
        out.append((f"l = 1 Delta({D})", v, float(s), 10.0 ** -len(s.split(".")[1]), txt))
    for D, v, s in zip(range(4, 10), gamma, gq):
        out.append((f"l = 1 gamma({D})", v, float(s), 10.0 ** -len(s.split(".")[1]), txt))
    return out


@check
def d4_ladder():
    """README "Relation to published work", D = 4: the double-double value at M = 192 to the 22 decimals quoted (exact
    sum of its two parts) and the changes from M = 80 to 96, 128, 160 and 192 (hp/data/delta_dd_lowD.csv, whose
    records are hp/data/lowD_highM/lift_D4_points.jsonl); the Values table's Δ(4) and γ(4) (γ at M = 80, the largest M
    with a growth rate)"""
    import csv
    from decimal import Decimal, getcontext
    from fractions import Fraction
    getcontext().prec = 40
    rows = {int(r["M"]): r for r in csv.DictReader(l for l in open(os.path.join(ROOT, "hp/data/delta_dd_lowD.csv"))
                                                   if not l.startswith("#")) if abs(float(r["D"]) - 4.0) < 1e-9}
    dec = lambda x: Decimal(Fraction(float(x)).numerator) / Decimal(Fraction(float(x)).denominator)  # noqa: E731
    v192 = dec(rows[192]["Delta_hi"]) + dec(rows[192]["Delta_lo"])
    q = "3.4454524022278213499715"
    txt = [("notes/PUBLISHED_WORK.md", f"Δ =\n  {q} at M = 192 τ points"),
           ("notes/PUBLISHED_WORK.md", "are\n  −1.3×10⁻¹¹, −9.0×10⁻¹⁴, −2.8×10⁻¹⁸ and +1.1×10⁻²²")]
    tv = [("README.md", "| 4 | 3.445452402 | 0.37396072 |")]
    ch = {M: float(rows[M]["change_from_lower_M"]) for M in (96, 128, 160, 192)}
    return [("Delta(4) at M 192 minus the quoted 22 decimals", float(v192 - Decimal(q)), 0.0, 1e-22, txt),
            ("change M 80 -> 96", ch[96], -1.3e-11, 0.1e-11, txt),
            ("change M 96 -> 128", ch[128], -9.0e-14, 0.1e-14, txt),
            ("change M 128 -> 160", ch[160], -2.8e-18, 0.1e-18, txt),
            ("change M 160 -> 192", ch[192], 1.1e-22, 0.1e-22, txt),
            ("Values table Delta(4)", float(v192), 3.445452402, 1e-9, tv),
            ("Values table gamma(4), M 80", float(rows[80]["gamma"]), 0.37396072, 1e-8, tv)]


@check
def rt_delta_d4(shift_2K="0"):
    """Reiterer and Trubowitz's rigorous D = 4 enclosure Delta = 2K, radius 2e-80 (arXiv:1203.3766v1, page 2, Eq. (2),
    every printed digit in hp/data/published_delta_enclosures.csv), against our M = 192 value, the exact sum of the
    parts of hp/data/delta_all.csv's D = 4 row: they agree to 1e-22; the RT2012 row compare_published.py writes in
    hp/data/delta_published_compare.csv; the differences notes/RT_FORMULATION.md quotes (#372). shift_2K (a decimal
    string) is added to 2K: --selftest reruns this check with 2K + 1e-20 (MUTATIONS) and demands that it fail."""
    import csv
    from fractions import Fraction
    rd = lambda f: list(csv.DictReader(l for l in open(os.path.join(ROOT, f)) if not l.startswith("#")))  # noqa: E731
    enc = [r for r in rd("hp/data/published_delta_enclosures.csv") if r["ref"] == "RT2012"]
    two_k = Fraction(enc[0]["factor"]) * Fraction(enc[0]["value"]) + Fraction(shift_2K)
    rad = Fraction(enc[0]["factor"]) * Fraction(enc[0]["radius"])
    row = [r for r in rd("hp/data/delta_all.csv") if float(r["D"]) == 4.0]
    ours = sum(Fraction(float(row[0][f"Delta_q{i}"])) for i in range(4) if row[0][f"Delta_q{i}"])
    diff = float(ours - two_k)
    cmp = [r for r in rd("hp/data/delta_published_compare.csv") if r["published_ref"] == "RT2012"]
    mgg = [r for r in rd("hp/data/published_delta.csv") if r["ref"] == "MGG2003"]
    N = "notes/RT_FORMULATION.md"
    return [("our Delta(4) minus RT's 2K, |diff| <= 1e-22", diff, 0.0, 2e-22, []),
            ("RT2012 enclosures read", len(enc), 1, 1, []),
            ("D = 4 rows of delta_all.csv", len(row), 1, 1, []),
            ("our Delta(4) row's M", int(row[0]["M"]), 192, 1, []),
            ("radius of RT's 2K", float(rad), 2e-80, 1e-81, [(N, "RT's enclosure of 2K (radius 2×10⁻⁸⁰)")]),
            ("RT2012 rows of delta_published_compare.csv", len(cmp), 1, 1, []),
            ("their diff, recomputed", diff, float(cmp[0]["diff"]), 1e-28, []),
            ("their published_unc", float(cmp[0]["published_unc"]), 2e-80, 1e-81, []),
            ("their within is yes", int(cmp[0]["within"] == "yes"), 1, 1, []),
            ("|our Delta(4) - 2K| as quoted", abs(diff), 3.1e-26, 1e-27,
             [(N, "our M = 192 point agrees with it to 3.1×10⁻²⁶"), (N, "and Δ is 3.1×10⁻²⁶ from their 2K")]),
            ("our Delta(4) - MGG2003's as quoted", float(ours - Fraction(mgg[0]["Delta"])), 2.3e-10, 1e-11,
             [(N, "against 2.3×10⁻¹⁰ with MGG2003")])]


@check
def rt_low_d(shift="0"):
    """README "Below D = 4 and the limit D -> 3" and notes/LOWD_FIGURES.md, "A formula for 3 < D ≤ 4": the first solution's Delta in Reiterer and Trubowitz's variables
    (solver/rt/data/rt_values.csv, the highest M at each D), its minimum (the cubic through the four lowest points from
    D 3.001 up, exact arithmetic), the lowest D of both solutions, and the polynomial's values beside them. shift is added
    to every Delta: --selftest reruns this check with 1e-6 (MUTATIONS) and demands that it fail"""
    import csv
    from fractions import Fraction as Q
    best = {}
    for r in csv.DictReader(open(os.path.join(ROOT, "solver", "rt", "data", "rt_values.csv"))):
        k = (r["solution"], Q(r["D"]))
        if k not in best or int(r["M"]) > best[k][0]:
            best[k] = (int(r["M"]), Q(r["Delta"]) + Q(shift))
    one = {d: v[1] for (s, d), v in best.items() if s == "1"}
    low, near = min(one), sorted(d for d in one if d >= Q("3.001"))[:4]
    p = lambda x: float(sum(one[a] * math.prod((x - b) / (a - b) for b in near if b != a) for a in near))  # noqa: E731
    grid = [near[0] + (near[-1] - near[0]) * Q(i, 400) for i in range(401)]
    turn = min(grid, key=p)
    text = open(os.path.join(ROOT, "notes/LOWD_FIGURES.md"), encoding="utf-8").read()
    row = lambda d, v, w: [("notes/LOWD_FIGURES.md", f"| {d} | {v} | {w} |")]  # noqa: E731
    a = [float(x) for x in re.findall(r"[-+]? ?[0-9.]+(?=\\,s|\\ ?,s)|(?<=approx )[0-9.]+", text[text.index("\\Delta \\approx 1.752403"):].split("\n")[0].replace("- ", "-").replace("+ ", ""))]
    poly = lambda d: sum(c * (float(d) - 3) ** (i / 2) for i, c in enumerate(a))  # noqa: E731
    out = [("coefficients of the polynomial read", len(a), 9, 1, [])]
    for d, v, w, key in (("3.02", "2.2033045", "2.2021", Q("3.02")), ("3.01", "2.0645944", "2.0584", Q("3.01")),
                         ("3.001", "1.9174244", "1.8384", Q("3.001")), ("3.0000097", "2.1856968", "1.7602", Q("3.000009748481")),
                         ("3.0000056", "2.9658175", "1.7583", low)):
        out += [(f"Delta at D {d}", float(one[key]), float(v), 1e-7, row(d, v, w)),
                (f"the polynomial at D {d}", poly(key), float(w), 1e-4, row(d, v, w))]
    m = [("README.md", "Δ has a minimum, 1.917, near D = 3.0011 and rises below it")]
    return out + [("the lowest D", float(low), 3.00000558527, 1e-11, [("notes/RT_LOW_END.md", "to 2.9658 at D 3.0000055852696")]),
                  ("Delta there", float(one[low]), 2.9658, 1e-4, [("notes/RT_LOW_END.md", "to 2.9658 at D 3.0000055852696")]),
                  ("Delta at the minimum", p(turn), 1.917, 1e-3, m),
                  ("D of the minimum", float(turn), 3.0011, 1e-4, m),
                  ("the second solution's lowest D", float(min(d for s, d in best if s == "2")), 3.00005, 1e-5,
                   [("README.md", "with preliminary points to 3.00005")])]


@check
def all_harmonics_proof(half_width=None):
    """README "What is proved, and how": the enclosure of Delta at D = infinity (the certificate of radius 1.37e-18 in
    solver/inner_conv/data/nk_certificates.csv), the lowest D of the boxes nk_box1.json to nk_box5.json that close, that of the
    second solution's nk_box_solution2.json, and the lowest D of the mode count (the end 13/10000 of the fourth box of proof/A_all_modes_box.md; the tables of the second to
    fourth box must hold their pieces). half_width replaces the certificate's: --selftest reruns this check with ten times it"""
    import csv
    from fractions import Fraction as Q
    data = os.path.join(ROOT, "solver", "inner_conv", "data")
    rows = lambda f: list(csv.DictReader(open(os.path.join(data, f))))  # noqa: E731
    c = next(r for r in rows("nk_certificates.csv") if r["D"] == "inf" and r["r"] == "1.37e-18")
    box = [json.load(open(os.path.join(data, f"nk_box{i}.json"))) for i in (1, 2, 3, 4, 5)]
    two = json.load(open(os.path.join(data, "nk_box_solution2.json")))
    ends = [[Q(v) for v in b["box"]] for b in box]
    joined = ends[0][0] == 0 and all(a[1] == b[0] for a, b in zip(ends, ends[1:])) and all(b["closes"] for b in box)
    pieces = [r for i in (2, 3, 4) for s in ("left", "right") for r in rows(f"mode_box{i}_{s}.csv")]
    q = [("README.md", "Δ∞ = 1.643893745125357514 ± 8.7×10⁻¹⁹")]
    m = [("README.md", "exactly one growing spherical mode for every real D ≥ 772 and at D = ∞"),
         ("proof/A_all_modes_box.md", "| 10018/9 to 2002 (section 6) | 53, 0.9657 | 17, 0.9491 |"),
         ("proof/A_all_modes_box.md", "| 10022/11 to 10018/9 (section 7) | 57, 0.9668 | 18, 0.9680 |"),
         ("proof/A_all_modes_box.md", "| 10026/13 to 10022/11 (section 7) | 61, 0.9657 | 19, 0.9526 |")]
    return [("Delta_inf's digits past 1.643893745125357", float(Q(c["Delta"]) - Q("1.643893745125357")), 5.14e-16, 1e-18, q),
            ("its half width, rounded up", 1e-20 * math.ceil(float(half_width or c["half_width"]) * 1e20), 8.7e-19, 1e-20, q),
            ("the boxes that close join up from D = infinity", int(joined), 1, 1, []),
            ("the lowest D they reach", float(2 + 1 / ends[-1][1]), 175, 1, [("README.md", "for every real D ≥ 175 and at D = ∞")]),
            ("the lowest D of the mode count", float(2 + Q(10000, 13)), 771.2, 0.1, m),
            ("its pieces, both lines, boxes 2 to 4", len(pieces), 225, 1, m),
            ("the largest column norm of its pieces", max(float(r[k]) for r in pieces for k in ("near", "high", "wide")), 0.9680, 1e-4, m),
            ("the lowest D of the second solution's box", float(2 + 1 / Q(two["box"][1])) if two["closes"] and Q(two["box"][0]) == 0 else 0, 10002, 1,
             [("README.md", "for every real D ≥ 10,002 and at D = ∞")])]


@check
def readme_high_D(shift=0):
    """README's two tables of full solves from D = 100 to 100,000: Delta to 18 decimals with its error, and gamma to 18
    decimals, against hp/data/delta_all.csv and gamma_all.csv; its table from D = 4 to 50 against METHODS.md's.
    --selftest reruns it with every Delta moved by 2e-18"""
    import csv
    import re
    from decimal import Decimal as Dc
    text = open(os.path.join(ROOT, "README.md"), encoding="utf-8").read()
    part = lambda head: text.split(head + "\n|---|---|\n")[1].split("\n\n")[0].split("\n")  # noqa: E731
    table, gammas = part("| D | Δ (error) |"), part("| D | γ |")
    rows = lambda f: {float(r["D"]): r for r in csv.DictReader(open(os.path.join(ROOT, "hp", "data", f)))}  # noqa: E731
    delta, gamma, q18, out = rows("delta_all.csv"), rows("gamma_all.csv"), Dc("1e-18"), []
    plain = str.maketrans("⁻⁰¹²³⁴⁵⁶⁷⁸⁹", "-0123456789")
    for line in table:
        D, d, e = re.fullmatch(r"\| (\S+) \| (\S+) \((\S+)\) \|", line).groups()
        r, at, base = delta[float(D.replace(",", ""))], [("README.md", line)], Dc(d[:12])
        out.append((f"Delta({D}) past its tenth decimal", float(Dc(r["Delta"]).quantize(q18) + Dc(shift) * q18 - base),
                    float(Dc(d) - base), 1e-18, at))
        m, x = re.fullmatch(r"([0-9.]+)×10([⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+)", e).groups(); x = int(x.translate(plain))
        out.append((f"its error at D = {D}", float(r["err"]), float(f"{m}e{x}"), 0.1 * 10.0**x, at))
    for line in gammas:
        D, g = (c.strip() for c in line.strip("|").split("|"))
        base = Dc(g[:12])
        out.append((f"gamma({D}) past its tenth decimal", float(Dc(gamma[float(D.replace(",", ""))]["gamma"]).quantize(q18) - base),
                    float(Dc(g) - base), 1e-18, [("README.md", line)]))
    out.append(("rows of the table", len(table), 14, 1, []))
    values = lambda s: {c[0]: c[1:] for c in (re.split(r" *\| *", x.strip("| ")) for x in s.split("| D | Δ | γ |\n|---|---|---|\n")[1].split("\n\n")[0].split("\n"))}  # noqa: E731
    small, full = values(text), values(README_FILES["METHODS.md"])
    out.append(("rows of the D = 4 to 50 table that are METHODS.md's, rounded",
                sum(all(Dc(f).quantize(Dc(s)) == Dc(s) for s, f in zip(small[D], full[D])) for D in small), 5, 1, []))
    return out


@check
def echo_free_formula(swap=False):
    """README "Solutions without an echo": the coefficients of g_1 and g_3 (solver/newmath/no_echo_gamma_poly.csv) and the
    formula's errors with the terms to 1/r^7 (no_echo_formula_D.csv), each to one digit. swap reads the errors with the
    terms to 1/r^5: --selftest reruns this check with it"""
    import csv
    data = os.path.join(ROOT, "solver", "newmath")
    rows = lambda f: list(csv.DictReader(open(os.path.join(data, f))))  # noqa: E731
    c = [float(r["coefficient"]) for r in rows("no_echo_gamma_poly.csv") if r["order"] in ("1", "3")]
    err = {(float(r["D"]), int(r["number"])): r["error_to_g5" if swap else "error_to_g7"] for r in rows("no_echo_formula_D.csv")}
    q = [("README.md", s) for s in ("g_1&=0.9102721693\\,(1+q),", "g_3&=0.2899656701 - 2.1603523025\\,q\\\\\n",
                                     "&\\quad - 0.7949440485\\,q^2 - 0.1651704145\\,q^3 .")]
    out = [(f"coefficient {i} of g_1, g_3", round(v, 10), w, 1e-10, q)
           for i, (v, w) in enumerate(zip(c, (0.9102721693, 0.9102721693, 0.2899656701, -2.1603523025, -0.7949440485, -0.1651704145)))]
    table = {3: ("3×10⁻³", "9×10⁻³", "1×10⁻²"), 4: ("4×10⁻⁴", "1×10⁻³", "2×10⁻³"), 6: ("2×10⁻⁵", "9×10⁻⁵", "2×10⁻⁴"), 8: ("3×10⁻⁶", "1×10⁻⁵", "3×10⁻⁵")}
    plain = str.maketrans("⁻⁰¹²³⁴⁵⁶⁷⁸⁹", "-0123456789")
    for j, cells in table.items():
        for D, w in zip((4.0, 12.0, 102.0), cells):
            x = int(w[4:].translate(plain))
            out.append((f"error at D = {D:g}, solution {j}", float(f"{float(err[(D, j)]):.0e}"), float(f"{w[0]}e{x}"), 10.0**x, [("README.md", f"| {j} | " + " | ".join(cells) + " |")]))
    return out


GROUPS = []     # the groups of CHECKS in this run, for the check that reads them


@scoped
def float64_audit_fresh(rename=None, drop=None, requote=None):
    """the committed float64 audit tables against this tree (#1185), each count an item that must be 0: the rows of
    data/float64_audit.csv less the items of CHECKS, the checks whose rows differ in number from their items, the
    anchors (path:function) of that table, of data/float64_audit_runs.csv and of data/float64_audit_anchors.json that no
    def of the tree answers to, and the audited rows whose margin is not float64_audit.margin(unit, quoted, err) (a quoted
    value edited without its margin: float64_audit_table.py --refresh rewrites both). It is not in CHECKS because the
    table's rows are the items of CHECKS: main() adds it after them. --selftest reruns it with one anchor renamed, with one
    row dropped and with one audited row's quoted value doubled (MUTATIONS) and demands that each fail"""
    import csv
    sys.path.insert(0, os.path.join(ROOT, "solver", "proof"))
    import float64_audit_anchors as anchors
    import float64_audit as fa64

    def table(name):
        with open(os.path.join(ROOT, "data", name), encoding="utf-8", newline="") as f:
            return list(csv.DictReader(f))
    audit, runs = table("float64_audit.csv"), table("float64_audit_runs.csv")
    with open(os.path.join(ROOT, "data", "float64_audit_anchors.json"), encoding="utf-8") as f:
        registry = json.load(f)["anchors"]
    if rename:
        audit = [dict(r, where=rename) if i == 0 else r for i, r in enumerate(audit)]
    if drop:
        audit = audit[drop:]
    if requote:
        i = next(i for i, r in enumerate(audit) if r["status"] == "audited" and float(r["quoted"]) != 0 and math.isfinite(float(r["margin"])))
        audit = [dict(r, quoted=repr(float(r["quoted"]) * requote)) if j == i else r for j, r in enumerate(audit)]
    margins = [(r["check"], r["label"]) for r in audit if r["status"] == "audited"
               and float(r["margin"]) != fa64.margin(float(r["unit"]), float(r["quoted"]), float(r["err"]))]
    seen = [name for name, items in GROUPS for _ in items]
    counts, unresolved, registry_bad = anchors.stale(seen, audit, runs, registry, ROOT)
    for what, bad in (("checks (name, rows, items) whose rows differ in number from their items", counts), ("anchors that resolve to no def", unresolved),
                      ("registry entries that resolve to no def", registry_bad),
                      ("audited rows (check, label) whose margin is not margin(unit, quoted, err)", margins)):
        if bad:
            print(f"   float64_audit_fresh: {len(bad)} {what}: {bad[:10]}")
    return [("rows of data/float64_audit.csv less the items of CHECKS", len(audit) - len(seen), 0, 1, []),
            ("checks whose rows in data/float64_audit.csv differ in number from their items", len(counts), 0, 1, []),
            ("anchors of the audit tables that resolve to no def", len(unresolved), 0, 1, []),
            ("anchors of data/float64_audit_anchors.json that resolve to no def", len(registry_bad), 0, 1, []),
            ("audited rows of data/float64_audit.csv whose margin is not margin(unit, quoted, err)", len(margins), 0, 1, [])]


def papers(mutate=None):
    """each paper's own check script (paper/*/check_paper.py: every number of the text against its file), its exit code,
    which must be 0. With mutate, the math and the physics paper only, and an exit code counts as failing only if both fail. Not in CHECKS, since it recomputes nothing here: main() adds it after them"""
    import glob
    import subprocess
    scripts = sorted(p for p in glob.glob(os.path.join(ROOT, "paper", "*", "check_paper.py")) if not mutate or os.path.basename(os.path.dirname(p)) in ("math", "physics"))
    runs = [subprocess.Popen([sys.executable, p] + ([f"--mutate={mutate}"] if mutate else []), stdout=subprocess.PIPE, text=True) for p in scripts]
    out = [r.communicate()[0] for r in runs]
    if mutate and not all(r.returncode for r in runs):
        return [("every mutated paper fails (0: no)", 0, 0, 1, [])]
    for r, o in zip(runs, out):
        if r.returncode and not mutate:
            print("\n".join(l for l in o.split("\n") if l.startswith("FAIL")))
    return [(f"{os.path.relpath(p, ROOT)}, exit code", r.returncode, 0, 1, []) for p, r in zip(scripts, runs)]


# Input mutations for --selftest: each reruns a check with one input changed and demands that the check then fail.
MUTATIONS_TILTED = [("lowD_tilted", "the stored Delta at D 3.02 moved by 0.01", lambda: lowD_tilted(shift=0.01)),
                    ("lowD_tilted", "the local exponent drawn from the double-double table alone", lambda: lowD_tilted(tilted_L=False))]
MUTATIONS = [("gamma_large_limit", "the reading at the highest D moved by 1e-20", lambda: gamma_large_limit(shift="1e-20")),
             ("gamma_large_limit", "1e-12 log(n)/n^2 added to every reading", lambda: gamma_large_limit(log="1e-12")),
             ("gamma_large_forecasts", "each forecast against the next reading", lambda: gamma_large_forecasts(swap=True)),
             ("table_errs_all", "the qd and pinned rows' err and err_kind as before the freezing cut",
              lambda: table_errs_all(precut=True)),
             ("pinned_frontier", "the pinned rows' err and err_kind as before the freezing cut",
              lambda: pinned_frontier(precut=True)),
             ("kf21_rows", "the err of every kfreeze 21 and one-step row moved by 1e-16", lambda: kf21_rows(shift=1e-16)),
             ("kf21_rows", "the first three rows of delta_kf21.csv missing from delta_all.csv", lambda: kf21_rows(drop=3)),
             ("kf21_rows", "the stored Delta of the dev check moved by 1e-16", lambda: kf21_rows(move=1e-16)),
             ("rt_low_d", "every RT Delta + 1e-6", lambda: rt_low_d(shift="1e-6")),
             ("all_harmonics_proof", "ten times the certificate's half width", lambda: all_harmonics_proof(half_width=8.7e-18)),
             ("readme_high_D", "every Delta moved by 2e-18", lambda: readme_high_D(shift=2)),
             ("echo_free_formula", "the errors with the terms to 1/r^5 only", lambda: echo_free_formula(swap=True)),
             ("rt_delta_d4", "Reiterer-Trubowitz's 2K + 1e-20", lambda: rt_delta_d4(shift_2K="1e-20")),
             ("planted_grid", "one extra row (D = 40.123456) in the table", lambda: planted_grid(extra_row=40.123456)),
             ("m5_plan_schur", "the log's old float64 S line (5.454, 0.248)", lambda: m5_plan_schur(log_edit=("[0.383 0.204]", "[5.454 0.248]"))),
             ("m5_plan_schur", "the old quote 5.45, 0.248 expected in proof/A_M.md", lambda: m5_plan_schur(quote=(5.45, 0.248))),
             ("table_errs_all", "one more dd row in delta_all.csv", lambda: table_errs_all(extra_row=True)),
             ("series_input_kinds", "a row of kind series back in delta_all.csv", lambda: series_input_kinds(series_row=True)),
             ("series_input_kinds", "the qd rows removed from the table", lambda: series_input_kinds(drop="qd")),
             ("series_input_kinds", "the dd rows removed from the table", lambda: series_input_kinds(drop="dd")),
             ("series_input_kinds", "the chain_fit rows removed from the table", lambda: series_input_kinds(drop="chain_fit")),
             ("delta_table_size", "delta_all.csv padded by 100000 bytes", lambda: delta_table_size(pad=100000)),
             ("planted_grid_w67", "one extra row (D = 40.123456) in the table", lambda: planted_grid_w67(extra_row=40.123456)),
             ("ladder_fit_band", "the first check's fit moved by 1e-18", lambda: ladder_fit_band(shift=1)),
             ("formula_refit_dd", "the constant a4 of the refit moved by one part in 10^6", lambda: formula_refit_dd(shift=1e-6)),
             ("quadform_cut_compare", "the err_kind of the 62 continuation rows renamed in a copy of the table, as the loader of 18 November read it",
              lambda: quadform_cut_compare(mutate="renamed")),
             ("quadform_cut_compare", "the err of the dd rows at D <= 6 1000 times larger in a copy of the table, as before the lifts",
              lambda: quadform_cut_compare(mutate="lifts")),
             ("quadform_cut_compare", "one more dd row (D = 40.123456) in a copy of the table", lambda: quadform_cut_compare(mutate="extra_row")),
             ("quadform_cut_compare", "the quadratic's chi2/dof in data/cut_compare.json moved by 1%", lambda: quadform_cut_compare(shift=0.01)),
             ("quadform_cut_compare", "the dated numbers read from the file of the 11 December table", lambda: quadform_cut_compare(dated="cut_compare.json")),
             ("quadform_tables", "the 24-constant refit's chi2/dof in data/formula_q24_refit_1211.json moved by 10%", lambda: quadform_tables(shift=0.1)),
             ("quadform_tables", "the 11 December tables printed from the folder of the 18 November files", lambda: quadform_tables(folder=os.path.join("data", "table_459180e6"))),
             ("papers", "one digit of the text of the math and the physics paper changed", lambda: papers(mutate="digit")),
             ("float64_audit_fresh", "the first row's anchor renamed to a function that is not there", lambda: float64_audit_fresh(rename="check_numbers.py:gone")),
             ("float64_audit_fresh", "the first row of float64_audit.csv dropped", lambda: float64_audit_fresh(drop=1)),
             ("float64_audit_fresh", "the first audited row's quoted value doubled in float64_audit.csv", lambda: float64_audit_fresh(requote=2.0))] + MUTATIONS_TILTED


@check
def gamma_61():
    """GAMMA.md: γ at the highest double-double D of hp/data/gamma_dd.jsonl and
    hp/data/local/gamma_dd.jsonl (61.03)"""
    pts = {}
    for fn in ("hp/data/gamma_dd.jsonl", "hp/data/local/gamma_dd.jsonl"):
        for line in open(os.path.join(ROOT, fn)):
            r = json.loads(line)
            if r.get("gamma"):
                pts[r["D"]] = r["gamma"]
    top = max(pts)
    txt = [("GAMMA.md", "γ(61) = 0.48935 and the points keep rising")]
    return [("gamma at the highest D", pts[top], 0.48935, 1e-5, txt), ("that D", top, 61, 1, txt)]


@check
def saved_states():
    """README "Reproduce": the number of saved solutions in hp/data/states and their D range"""
    names = sorted(glob.glob(os.path.join(ROOT, "hp/data/states", "*.npz")))
    D = [float(re.search(r"_D([0-9.]+)\.npz$", n).group(1)) for n in names]
    txt = [("README.md", "(53 states, about one per unit of D from 8.25 to 60, about 1 MB)")]
    return [("saved states", len(names), 53, 1, txt), ("lowest D", min(D), 8.25, 0.01, txt),
            ("highest D", max(D), 60, 1, txt)]


@check
def held_release():
    """notes/HELD_HARMONICS.md 4.4: the `fits` spread column against the err of hp/data/delta_all.csv at D 74-79, and
    the range quoted for D 80, 100, 150 and 200"""
    import csv
    err = {float(r["D"]): float(r["err"]) for r in chain_fit_rows() if r["err"]}      # the chain's own rows, also where a full solve outranks them (D 150, #1220)
    H = "notes/HELD_HARMONICS.md"
    out = []
    for D, q, s in ((74.0, 1.4e-15, "| 1.4e-15 |"), (75.0, 3.9e-15, "| 3.9e-15 |"), (76.0, 7.6e-15, "| 7.6e-15 |"),
                    (77.0, 1.3e-14, "| 1.3e-14 |")):
        out.append((f"fits spread at D {D:g}", err[D], q, 10.0 ** (math.floor(math.log10(q)) - 1), [(H, s)]))
    t78 = [(H, "| 2.0e-14, 3.0e-14 |")]
    out += [("fits spread at D 78", err[78.0], 2.0e-14, 0.1e-14, t78), ("fits spread at D 79", err[79.0], 3.0e-14, 0.1e-14, t78)]
    t80 = [(H, "| 4.2e-14 to 2.8e-11 |")]
    out += [("fits spread, lowest of D 80-200", min(err[D] for D in (80.0, 100.0, 150.0, 200.0)), 4.2e-14, 0.1e-14, t80),
            ("fits spread, highest of D 80-200", max(err[D] for D in (80.0, 100.0, 150.0, 200.0)), 2.8e-11, 0.1e-11, t80)]
    return out


def _box_lines(path, after=None):
    """The `name in [lo, hi]` lines of a Krawczyk log, as decimal strings, from the first line containing `after` on."""
    lines = open(os.path.join(ROOT, path)).read().splitlines()
    if after is not None:
        lines = lines[next(i for i, l in enumerate(lines) if after in l):]
    out = {}
    for l in lines:
        m = re.match(r"\s+(\S+)\s+in \[([0-9.]+), ([0-9.]+)\]", l)
        if m and m.group(1) not in out:
            out[m.group(1)] = (m.group(2), m.group(3))
    return out


def _outward(lo, hi, places):
    """[lo, hi] rounded outward to `places` decimals, exactly (decimal strings in, floats out)."""
    from decimal import Decimal, ROUND_FLOOR, ROUND_CEILING
    q = Decimal(1).scaleb(-places)
    return (float(Decimal(lo).quantize(q, rounding=ROUND_FLOOR)), float(Decimal(hi).quantize(q, rounding=ROUND_CEILING)))


@check
def m5_structure_harmonic_rows():
    """the harmonic rows of |Y D^2 gt|_(o,oo) at M = 5 in the first- and second-order charts (proof/A_M2.md section 6.4), from
    the two tables of solver/proof/logs/A_M2_structure_M5.log (Y formed in arb, the same on every platform, #1158); numerics"""
    lines = open(os.path.join(ROOT, "solver/proof/logs/A_M2_structure_M5.log"), encoding="utf-8").read().splitlines()
    tab = {}
    for chart in ("first", "second"):
        i = next(k for k, ln in enumerate(lines) if ln.endswith(f"({chart}-order chart)"))
        tab[chart] = {ln.split()[0]: float(ln.split()[1]) for ln in lines[i + 2:i + 5]}
    t1 = [("proof/A_M2.md", "drops from 0.66 (harmonic-3 rows)\nand 0.13 (harmonic-5 rows)")]
    t2 = [("proof/A_M2.md", "to 6.2×10⁻¹⁰ and 4.6×10⁻¹¹ (`logs/A_M2_structure_M5.log`)")]
    return [("first-order chart, harmonic-3 rows", tab["first"]["z3"], 0.66, 0.01, t1),
            ("first-order chart, harmonic-5 rows", tab["first"]["z5"], 0.13, 0.01, t1),
            ("second-order chart, harmonic-3 rows", tab["second"]["z3"], 6.2e-10, 1e-11, t2),
            ("second-order chart, harmonic-5 rows", tab["second"]["z5"], 4.6e-11, 1e-12, t2)]


@check
def m5_plan_schur(log_edit=None, quote=(0.383, 0.204)):
    """the singular values of the outer Schur complement S of Dg at the last refinement point, M = 3 and M = 5 (proof/A_M.md
    section 2 table and the Structure paragraphs of 6.2 and 6.3), from solver/proof/logs/A_M_plan_M3.log and
    A_M_plan_M5_it0.log (S formed in arb through la.py, the same on every platform, #1158); numerics. --selftest reruns this
    check with the log's old float64 S line (log_edit = (old, new) on its text: 5.454, 0.248) and with the old quote (5.45,
    0.248) expected in the note (MUTATIONS), and demands that each fail."""
    def sv(log, edit=None):
        txt = open(os.path.join(ROOT, "solver/proof/logs", log), encoding="utf-8").read()
        if edit:
            assert edit[0] in txt, edit[0]
            txt = txt.replace(*edit)
        return [float(x) for x in re.search(r"Schur complement S singular values \[([0-9. ]+)\]", txt).group(1).split()]
    s3, s5 = sv("A_M_plan_M3.log"), sv("A_M_plan_M5_it0.log", log_edit)
    A = "proof/A_M.md"
    q5 = f"{quote[0]}, {quote[1]}"
    t_tab = [(A, f"| outer Schur complement S, singular values | 0.443, 0.238 | {q5} |")]
    t3 = [(A, "outer Schur complement S with singular values\n0.443 and 0.238; inner block")]
    t5 = [(A, f"outer Schur complement S with singular values {quote[0]} and {quote[1]}; Dg_HH with")]
    return [("M = 3, larger singular value of S", s3[0], 0.443, 1e-3, t_tab + t3),
            ("M = 3, smaller singular value of S", s3[1], 0.238, 1e-3, t_tab + t3),
            ("M = 5, larger singular value of S", s5[0], quote[0], 1e-3, t_tab + t5),
            ("M = 5, smaller singular value of S", s5[1], quote[1], 1e-3, t_tab + t5)]


@check
def m5_enclosure():
    """Theorem A(M = 5)'s zero (#658): the certificate's enclosure, rounded outward, in solver/proof/logs/
    A_M2_krawczyk_M5_1e-10.log (proof/A_M2.md section 6.4), against the shorter outward roundings quoted in the README
    and PROOF.md"""
    b = _box_lines("solver/proof/logs/A_M2_krawczyk_M5_1e-10.log", "the zero (endpoints rounded outward)")
    wl, wh = _outward(*b["w/w_inf"], 14)
    al, ah = _outward(*b["A"], 13)
    tw = [("README.md", "ω/ω∞ ∈ [0.99922840320656, 0.99922840320657]"),
          ("PROOF.md", "ω/ω∞ ∈ [0.99922840320656, 0.99922840320657]")]
    ta = [("PROOF.md", "A ∈ [2.7185791892117, 2.7185791892118]")]
    return [("A(5) omega/omega_inf, lower end", wl, 0.99922840320656, 1e-14, tw),
            ("A(5) omega/omega_inf, upper end", wh, 0.99922840320657, 1e-14, tw),
            ("A(5) amplitude, lower end", al, 2.7185791892117, 1e-13, ta),
            ("A(5) amplitude, upper end", ah, 2.7185791892118, 1e-13, ta)]


@check
def m7_enclosure():
    """The M = 7 point certificate's zero (#360): the enclosure, rounded outward, in solver/proof/logs/
    A_M2_krawczyk_M7_ord28.log (the kit's main box at Taylor orders 28/16), against the README and
    notes/P6_scope.md section 8.7"""
    b = _box_lines("solver/proof/logs/A_M2_krawczyk_M7_ord28.log", "the zero (endpoints rounded outward)")
    wl, wh = _outward(*b["w/w_inf"], 14)
    al, ah = _outward(*b["A"], 14)
    tw = [("README.md", "ω/ω∞ ∈ [1.00002556319903, 1.00002556319904]")]
    ta = [("notes/P6_scope.md", "A ∈ [2.71923774123696, 2.71923774123697]")]
    return [("A(7) point certificate omega/omega_inf, lower end", wl, 1.00002556319903, 1e-14, tw),
            ("A(7) point certificate omega/omega_inf, upper end", wh, 1.00002556319904, 1e-14, tw),
            ("A(7) point certificate amplitude, lower end", al, 2.71923774123696, 1e-14, ta),
            ("A(7) point certificate amplitude, upper end", ah, 2.71923774123697, 1e-14, ta)]


@check
def m9_zero():
    """The nine-harmonic zero (#360) and its shift from M = 7: solver/inner_stokes/data/zeros_by_M.csv against the README, PROOF.md and
    notes/P6_scope.md section 2.7"""
    r = next(r for r in csv.DictReader(open(os.path.join(ROOT, "solver/inner_stokes/data/zeros_by_M.csv"))) if r["M"] == "9")
    n = "notes/P6_scope.md"
    return [("M = 9 omega/omega_inf", float(r["w_over_winf"]), 0.99999944, 1e-8, [("README.md", "ω/ω∞ = 0.99999944"), ("PROOF.md", "0.9999994")]),
            ("M = 9 amplitude", float(r["A"]), 2.719204124, 1e-9, [(n, "| 9 | 2.719204124 | 0.999999444 |")]),
            ("M = 9 kappa in omega", float(r["kappa_w"]), -0.033, 1e-3, [(n, "κ₉ = −0.033")]),
            ("M = 9 kappa in A", float(r["kappa_A"]), -0.051, 1e-3, [(n, "−0.051 in A")]),
            ("M = 9 coupling a pair", float(r["g"]), 0.57, 1e-2, [(n, "g₉ = 0.57")])]


@check
def m3_enclosure():
    """Theorem A(M = 3)'s zero (#658): the point certificate's enclosure in solver/proof/logs/A_M_krawczyk_M3_1e-10.log,
    and the same box from the independent mpmath-interval recheck (A_M_recheck_M3_1e-10.log) rounded outward, against
    the README and proof/A_M.md"""
    k = _box_lines("solver/proof/logs/A_M_krawczyk_M3_1e-10.log")
    r = _box_lines("solver/proof/logs/A_M_recheck_M3_1e-10.log")
    q = {"A": (2.72647588563034, 2.72647588563142), "w/w_inf": (1.01560309485744, 1.01560309485803)}
    t = [("README.md", "A ∈ [2.72647588563034, 2.72647588563142], ω/ω∞ ∈ [1.01560309485744, 1.01560309485803].")]
    out = []
    for nm in ("A", "w/w_inf"):
        rl, rh = _outward(*r[nm], 14)
        out += [(f"A(3) {nm}, lower end (Krawczyk log)", float(k[nm][0]), q[nm][0], 1e-14, t),
                (f"A(3) {nm}, upper end (Krawczyk log)", float(k[nm][1]), q[nm][1], 1e-14, t),
                (f"A(3) {nm}, lower end (recheck, outward)", rl, q[nm][0], 1e-14, t),
                (f"A(3) {nm}, upper end (recheck, outward)", rh, q[nm][1], 1e-14, t)]
    return out


@check
def first_order_lam():
    """notes/FIRST_ORDER.md: the truncated models' own growth rate lambda* near 2 at their zeros (M = 5: the mean of the
    three runs), from solver/inner_pert/data/first_order_hier_M*.json (#658: the one-harmonic model's root, quoted
    elsewhere as 1.765)"""
    d = os.path.join(ROOT, "solver/inner_pert/data")
    lam = lambda n: json.load(open(os.path.join(d, n + ".json")))["lam"]  # noqa: E731
    m5 = [lam(n) for n in ("first_order_hier_M5_xi0.2", "first_order_hier_M5_xi0.19", "first_order_hier_M5_xi0.2_rtol1e-13")]
    F = "notes/FIRST_ORDER.md"
    return [("lambda*, M = 1", lam("first_order_hier_M1_xi0.2"), 1.769122008, 1e-9, [(F, "| 14.9977 | 1.769122008 |")]),
            ("lambda*, M = 3", lam("first_order_hier_M3_xi0.2"), 2.006804459, 1e-9, [(F, "| 9.88625 | 2.006804459 |")]),
            ("lambda*, M = 5", sum(m5) / 3, 1.9996689, 1e-7, [(F, "| 10.4023 | 1.9996689 |")]),
            ("lambda*, M = 1, short", lam("first_order_hier_M1_xi0.2"), 1.76912, 1e-5,
             [(F, "| λ* (n = ∞) | 1.76912 | 2.00680 | 1.99967 | 2 |")])]


@check
def sigma_fold():
    """matter/SIGMA.md section 5: the fold of the sigma model's CSS branch at eta = 0.14, the
    maximum of D along solver/matter/data/sigma_fold_eta0.14.jsonl (a parabola in the path parameter q through the
    point of largest D and its two neighbours), and lambda, gamma at that point"""
    rows = [json.loads(l) for l in open(os.path.join(ROOT, "solver/matter/data/sigma_fold_eta0.14.jsonl"))]
    i = max(range(len(rows)), key=lambda j: rows[j]["D"])
    f = rows[i]
    (q0, d0), (q1, d1), (q2, d2) = ((rows[j]["q"], rows[j]["D"]) for j in (i - 1, i, i + 1))
    a = ((d2 - d1) / (q2 - q1) - (d1 - d0) / (q1 - q0)) / (q2 - q0)
    b = (d1 - d0) / (q1 - q0) - a * (q1 + q0)
    qm = -b / (2 * a)
    dmax = d1 + a * (qm * qm - q1 * q1) + b * (qm - q1)
    t = [("matter/SIGMA.md", "D_f = 8.5444**, where γ = 0.5135")]
    tab = [("matter/SIGMA.md", "| **8.5444 (fold)** | 6.2607 | 1.51227 | **1.94724** | **0.51355** |")]
    return [("fold D", dmax, 8.5444, 1e-4, t), ("gamma at the fold", f["gamma"], 0.5135, 1e-4, t),
            ("fold D, README", dmax, 8.544, 1e-3, [("README.md", "at a fold at D = 8.544,")]),
            ("lambda at the fold (table)", f["lam"], 1.94724, 1e-5, tab),
            ("gamma at the fold (table)", f["gamma"], 0.51355, 1e-5, tab)]


@check
def css_omega():
    """matter/CSS.md section 7 and the README: omega_inf of the axion-dilaton (kappa = 1) and the free
    complex scalar (kappa = 0) from the D = inf inner Stokes zero (solver/matter/data/css_inner_kpath.jsonl) against
    the median of css_fit.py's converged fits (data/css_fit_k*.json), and their relative difference"""
    d = os.path.join(ROOT, "solver/matter/data")
    inner = {r["kappa"]: r["omega"] for r in (json.loads(l) for l in open(os.path.join(d, "css_inner_kpath.jsonl")))}
    C = "matter/CSS.md"
    tag = [("README.md", "(agreement 1.6×10⁻⁴ and 1.3×10⁻⁴, relative)"),
           (C, "agree to 1.6×10⁻⁴ (κ = 1) and 1.3×10⁻⁴ (κ = 0) in ω")]
    out = []
    for k, w_in, w_x, rng, ag in ((1.0, 3.1998939020, 3.1994, (3.1985, 3.1999), 1.6e-4),
                                  (0.0, 3.9789695074, 3.9784, (3.9776, 3.9787), 1.3e-4)):
        med, lo, hi = json.load(open(os.path.join(d, f"css_fit_k{k:g}.json")))["omega"]
        t_in = [(C, f"**{w_in:.10f}**"), ("README.md", f"{w_in:.7f}")]
        t_x = [(C, f"{w_x:.4f} (" + ("fits: " if k else "") + f"{rng[0]:.4f}–{rng[1]:.4f})"), ("README.md", f"{w_x:.4f}")]
        out += [(f"kappa {k:g}: inner omega_inf", inner[k], w_in, 1e-10, t_in),
                (f"kappa {k:g}: extrapolated omega_inf (median)", med, w_x, 1e-4, t_x),
                (f"kappa {k:g}: lowest fit", lo, rng[0], 1e-4, t_x), (f"kappa {k:g}: highest fit", hi, rng[1], 1e-4, t_x),
                (f"kappa {k:g}: relative agreement", (inner[k] - med) / med, ag, 1e-5, tag)]
    return out


@check
def css_lambda_table():
    """matter/CSS.md section 7: lambda_inf - 2 of the free fits of lambda(D) in powers of 1/n, per D_min and number of
    powers K (solver/matter/data/css_fit_k1.json, css_fit.py)"""
    tab = json.load(open(os.path.join(ROOT, "solver/matter/data/css_fit_k1.json")))["lam_minus_2_table"]
    sup = lambda e: str(e).replace("-", "⁻").translate(str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹"))  # noqa: E731
    fmt = lambda v: (lambda m, e: f"{m}×10{sup(int(e))}")(*f"{v:.2e}".split("e"))  # noqa: E731
    out = []
    for dmin, row in tab.items():
        cells = [fmt(v) if (dmin, K) not in (("24", 7), ("30", 7)) else f"({fmt(v)})" for v, K in zip(row, range(3, 8))]
        txt = [("matter/CSS.md", f"| {dmin} | " + " | ".join(cells) + " |")]
        for v, K in zip(row, range(3, 8)):
            out.append((f"lambda_inf - 2, D >= {dmin}, K = {K}", v, float(f"{v:.2e}"),
                        10.0 ** (math.floor(math.log10(abs(v))) - 2), txt))
    return out



@check
def fold_mirror():
    """notes/LARGE_D_WALL.md "The fold's mirror branch" (#829): hp/fold_mirror.py's plant, control, real run, noise and
    post hoc readings, hp/data/fold_mirror_{planted,control,real,noise,posthoc,planted_1pt}.json and fold_mirror.csv"""
    N = "notes/LARGE_D_WALL.md"
    ld = lambda tag: json.load(open(os.path.join(ROOT, "hp/data/fold_mirror_%s.json" % tag)))   # noqa: E731
    pl, ct, re_, nz, ph, p1 = (ld(t) for t in ("planted", "control", "real", "noise", "posthoc", "planted_1pt"))
    tab = {round(r["D"], 2): r for r in re_["table"]}
    with open(os.path.join(ROOT, "hp/data/fold_mirror.csv")) as fh:
        rows = [ln.rstrip("\n").split(",") for ln in fh][1:]
    B = re_["bases"]
    co = lambda m, i: [B[b][m]["coeffs"][i] for b in B]                     # noqa: E731
    med = lambda v: sorted(v)[len(v) // 2]                                  # noqa: E731
    val = lambda i: (med(co("M1", i)) + med(co("M2", i))) / 2               # noqa: E731
    spr = lambda i: max(co("M1", i) + co("M2", i)) - min(co("M1", i) + co("M2", i))   # noqa: E731
    wst = lambda nm: max(ph["worst"][nm].values())                          # noqa: E731
    a818 = json.load(open(os.path.join(ROOT, "hp/data/lam_singularity_posthoc.json")))
    d818 = [v["delta"][0] for v in a818.values()]
    t_tab = lambda nm: [(N, "| %s |" % nm)]                                 # noqa: E731
    R = "README.md"
    out = [("M1 against M2 on the mirror", re_["diff"], 8.0e-9, 1e-10, [(N, "8.0×10⁻⁹ over D 259.64–259.90"),
                                                                        ("notes/LARGE_D_WALL.md", "the mirror, to 8.0×10⁻⁹")]),
           ("M1's largest |mu - 1/2|", max(abs(x - 0.5) for x in co("M1", 6)), 8.9e-15, 1e-16,
            [(N, "1/2 to 8.9×10⁻¹⁵ at every base"), ("notes/LARGE_D_WALL.md", "exponent of 1/2 to 8.9×10⁻¹⁵")]),
           ("the plant's noise", pl["noise"], 1e-30, 1e-31, [(N, "relative 10⁻³⁰, above the jets' own")]),
           ("the jets' noise, low", min(nz["noise"]), 5.7e-35, 1e-36, [(N, "5.7×10⁻³⁵ to 7.2×10⁻³⁴.")]),
           ("the jets' noise, high", max(nz["noise"]), 7.2e-34, 1e-35, [(N, "5.7×10⁻³⁵ to 7.2×10⁻³⁴.")]),
           ("usable bases", len(pl["usable"]), 7, 1, [(N, "7, from 259.8068 to 259.8352")]),
           ("first usable base", min(pl["usable"]), 259.8068, 1e-4, [(N, "7, from 259.8068 to 259.8352")]),
           ("last usable base", max(pl["usable"]), 259.8352, 1e-4, [(N, "7, from 259.8068 to 259.8352")]),
           ("plant M1 over the usable bases", pl["M1"]["err_mirror"], 5.5e-8, 1e-9,
            [(N, "the median is within 5.5×10⁻⁸ (M1) and 8.5×10⁻⁸ (M2)")]),
           ("plant M2 over the usable bases", pl["M2"]["err_mirror"], 8.5e-8, 1e-9,
            [(N, "the median is within 5.5×10⁻⁸ (M1) and 8.5×10⁻⁸ (M2)")]),
           ("plant passes", float(pl["pass"]), 1, 1, []),
           ("control M1 misses by", ct["M1"]["err_mirror"], 2.0e-3, 1e-4, [(N, "both methods miss by 2.0×10⁻³")]),
           ("control M2 misses by", ct["M2"]["err_mirror"], 2.0e-3, 1e-4, [(N, "both methods miss by 2.0×10⁻³")]),
           ("one base: M1's miss", p1["bases"]["259.83524580843965"]["M1"]["err_mirror"], 5.5e-6, 1e-7,
            [(N, "M1 misses the plant's"), (N, "mirror by 5.5×10⁻⁶ and M2 by 7.6×10⁻⁷ (`planted --points=1`)")]),
           ("one base: M2's miss", p1["bases"]["259.83524580843965"]["M2"]["err_mirror"], 7.6e-7, 1e-8,
            [(N, "mirror by 5.5×10⁻⁶ and M2 by 7.6×10⁻⁷ (`planted --points=1`)")]),
           ("+ sheet against the measured Delta", max(B[b][m]["err_plus"] for b in B for m in ("M1", "M2")), 5.4e-29,
            1e-30, [(N, "to 5.4×10⁻²⁹.")]),
           ("mirror at 259.64", float(tab[259.64]["mirror"]), 1.6104224, 1e-7,
            [(N, "from 1.6104224 at 259.64 to 1.6302764 at 259.90")]),
           ("mirror at 259.90", float(tab[259.9]["mirror"]), 1.6302764, 1e-7,
            [(N, "from 1.6104224 at 259.64 to 1.6302764 at 259.90")]),
           ("the csv's mirror at 259.64", float(rows[0][1]), 1.6104224, 1e-7, []),
           ("error at 259.64", tab[259.64]["err"], 1.8e-7, 1e-8, [(N, "It is 1.8×10⁻⁷ at 259.64 and falls below")]),
           ("error past 259.86 below 1e-12", float(max(r["err"] for D, r in tab.items() if D > 259.865) < 1e-12), 1, 1,
            [(N, "10⁻¹² past 259.86")]),
           ("spread over error, M1", ph["spread_over_error"]["M1"], 44, 1, [(N, "the largest spread was 44 (M1) and 116 (M2)")]),
           ("spread over error, M2", ph["spread_over_error"]["M2"], 116, 1, [(N, "the largest spread was 44 (M1) and 116 (M2)")]),
           ("D*", val(0), 259.90330382883, 1e-11, t_tab("D* | 259.90330382883 | below 10⁻¹³ | below 10⁻¹³")
            + [("notes/LARGE_D_WALL.md", "D* = 259.90330382883")]),
           ("D*'s spread below 1e-13", float(spr(0) < 1e-13), 1, 1, t_tab("D* | 259.90330382883 | below 10⁻¹³")),
           ("D*'s plant error below 1e-13", float(wst("Dstar") < 1e-13), 1, 1, t_tab("D* | 259.90330382883 | below 10⁻¹³ | below 10⁻¹³")),
           ("Delta*", val(1), 1.6323214210731, 1e-13, t_tab("Δ* | 1.6323214210731 | below 10⁻¹⁵ | 2.2×10⁻¹⁶")
            + [("notes/LARGE_D_WALL.md", "Δ* = 1.6323214210731")]),
           ("Delta*'s spread below 1e-15", float(spr(1) < 1e-15), 1, 1, t_tab("Δ* | 1.6323214210731 | below 10⁻¹⁵")),
           ("Delta*'s plant error", wst("Delta*"), 2.2e-16, 1e-17, t_tab("Δ* | 1.6323214210731 | below 10⁻¹⁵ | 2.2×10⁻¹⁶"))]
    for i, nm, v, s_, w in ((2, "a₁", 0.035020554885, 2.3e-15, 3.9e-14), (3, "a₂", -0.008654817400, 2.1e-14, 3.4e-13),
                            (4, "a₃", 0.018417121619, 2.4e-13, 4.4e-12), (5, "a₄", 0.004191095534, 2.9e-12, 5.9e-11)):
        sup = lambda e: str(e).replace("-", "⁻").translate(str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹"))   # noqa: E731
        f = lambda x: (lambda m, e: "%s×10%s" % (m, sup(int(e))))(*("%.1e" % x).split("e"))         # noqa: E731
        row = t_tab("%s | %s | %s | %s" % (nm, ("%.12f" % v).replace("-", "−"), f(s_), f(w)))
        k = "a%d" % (i - 1)
        out += [(k, val(i), v, 1e-12, row), (k + "'s spread", spr(i), s_, 10.0 ** (math.floor(math.log10(s_)) - 1), row),
                (k + "'s plant error", wst(k), w, 10.0 ** (math.floor(math.log10(w)) - 1), row)]
    out += [("a1 inside #818's range", float(min(d818) <= val(2) <= max(d818)), 1, 1,
             [(N, "a₁ lies inside #818's 0.0341–0.0352")]),
            ("D* inside #821's range", float(259.903301 <= val(0) <= 259.903306), 1, 1,
             [(N, "D* lies inside #821's free-D* range, 259.903301–259.903306.")]),
            ("#818's bases: usable", len(ph["r818"]["bases"]), 3, 1, [(N, "3 bases are usable, one fewer than the registered 4")]),
            ("#818's bases: against the table", ph["r818"]["vs_table"], 9.4e-10, 1e-11,
             [(N, "Their mirror agrees with the table to 9.4×10⁻¹⁰.")])]
    return out


@check
def fold_plan():
    """notes/LARGE_D_WALL.md "The fold on #795's new plan" (#833): hp/fold_plan.py planted and real,
    hp/data/fold_plan_planted.json and fold_plan_real.json"""
    N = "notes/LARGE_D_WALL.md"
    pl = json.load(open(os.path.join(ROOT, "hp/data/fold_plan_planted.json")))
    re_ = json.load(open(os.path.join(ROOT, "hp/data/fold_plan_real.json")))
    P, Sa, Sb = (re_["configs"][k] for k in ("P", "Sa", "Sb"))
    pP = pl["configs"]["P"]
    st = re_["states"]
    out = [("main configuration P", float(pl["main"] == "P"), 1, 1, [(N, "(#829's, noise 10⁻³⁰) finds D* in the pair to 3.7×10⁻⁷")]),
           ("plant D* error in P", pP["plant_err"], 3.7e-7, 1e-8, [(N, "finds D* in the pair to 3.7×10⁻⁷")]),
           ("move control recovered to 1e-6", float(abs(pP["move"]["shift"] - 0.010) < 1e-6), 1, 1,
            [(N, "a planted move of 0.010 is recovered to 10⁻⁶ and reads \"moves with the plan\"")]),
           ("move control reads moves", float(pP["move"]["verdict"] == "moves with the plan"), 1, 1, []),
           ("no-move control", float(pP["cont2"]["verdict"] == "does not move"), 1, 1,
            [(N, "doubling the near contamination reads \"does not move\"")]),
           ("kept direct sum", st["kept"]["direct"], 1.0e-15, 1e-16, [(N, "meets that state's Δ to 1.0×10⁻¹⁵")]),
           ("new direct sum", st["new"]["direct"], 3.2e-5, 1e-6, [(N, "misses it by 3.2×10⁻⁵, with a last term of 1.3×10⁻¹⁵")]),
           ("new last term", st["new"]["last"], 1.3e-15, 1e-16, [(N, "misses it by 3.2×10⁻⁵, with a last term of 1.3×10⁻¹⁵")]),
           ("kept P M2 D*", P["summary"]["kept"]["M2"]["Dstar"], 259.90330382874, 1e-11,
            [(N, "gives D* 259.90330382874 (M2) and 259.9033038229 (M1)")]),
           ("kept P M1 D*", P["summary"]["kept"]["M1"]["Dstar"], 259.9033038229, 1e-10,
            [(N, "gives D* 259.90330382874 (M2) and 259.9033038229 (M1)")]),
           ("against #829, M2", abs(P["summary"]["kept"]["M2"]["Dstar"] - 259.90330382883), 8.8e-11, 1e-12,
            [(N, "within 8.8×10⁻¹¹ and")]),
           ("against #829, M1", abs(P["summary"]["kept"]["M1"]["Dstar"] - 259.90330382883), 5.9e-9, 1e-10,
            [(N, "5.9×10⁻⁹ of #829's value")]),
           ("new P: M1 - M2", abs(P["summary"]["new"]["M1"]["Dstar"] - P["summary"]["new"]["M2"]["Dstar"]), 9.5e-3, 1e-4,
            [(N, "M1 and M2 differ by 9.5×10⁻³, and M1's exponent is 1.48")]),
           ("new P: M1's exponent", P["summary"]["new"]["M1"]["mu"], 1.48, 0.01, [(N, "M1's exponent is 1.48")]),
           ("P verdict", float(P["verdict"] == "does not move"), 1, 1, [(N, "registered rule then reads \"does not move\"")]),
           ("P difference", P["diff"], 5.4e-3, 1e-4, [(N, "(+5.4×10⁻³ against a combined error of 9.5×10⁻³)")]),
           ("P combined error", P["comb"], 9.5e-3, 1e-4, [(N, "(+5.4×10⁻³ against a combined error of 9.5×10⁻³)")]),
           ("Sa new mu", Sa["summary"]["new"]["M1"]["mu"], 0.50005, 1e-5, [(N, "M1's exponent 0.50005 and 0.504")]),
           ("Sb new mu", Sb["summary"]["new"]["M1"]["mu"], 0.504, 1e-3, [(N, "M1's exponent 0.50005 and 0.504")]),
           ("Sa shift", Sa["diff"], 0.0102, 1e-4, [(N, "+0.0102 (259.4928)")]),
           ("Sb shift", Sb["diff"], 0.0113, 1e-4, [(N, "and +0.0113 (259.2582)")]),
           ("Sa verdict", float(Sa["verdict"] == "moves with the plan"), 1, 1, []),
           ("Sb verdict", float(Sb["verdict"] == "moves with the plan"), 1, 1, []),
           ("Sa against Sb, new", Sb["new"][0] - Sa["new"][0], 1.1e-3, 1e-4, [(N, "1.1×10⁻³.")]),
           ("new + sheet, Sa", max(Sa["plus"]["new"].values()), 1.7e-5, 1e-6, [(N, "misses that state by 1.7×10⁻⁵ and 3.2×10⁻⁵ on the new plan")]),
           ("new + sheet, Sb", max(Sb["plus"]["new"].values()), 3.2e-5, 1e-6, [(N, "misses that state by 1.7×10⁻⁵ and 3.2×10⁻⁵ on the new plan")]),
           ("kept + sheets, largest", max(max(Sa["plus"]["kept"].values()), max(Sb["plus"]["kept"].values())), 1.9e-17, 1e-18,
            [(N, "1.9×10⁻¹⁷ on the kept plan")])]
    return out


@check
def track_c_fold():
    """notes/LARGE_D_WALL.md "The largest fold of the continuum that track C would pass" (#835): hp/track_c_fold.py run,
    hp/data/track_c_fold.json"""
    N = "notes/LARGE_D_WALL.md"
    b = json.load(open(os.path.join(ROOT, "hp/data/track_c_fold.json")))
    rec = [r for v in b["bounds"].values() for r in v.values()]
    am = [r["amax"] for r in rec]
    c = b["bounds"]["259.903"]
    t1 = [(N, "once |a| exceeds 2.2–2.7×10⁻¹⁰.")]
    t2 = [(N, "At the chain's fold, D*_p 259.903, the bound is 2.3×10⁻¹⁰ (a > 0) and 2.2×10⁻¹⁰ (a < 0)")]
    sh = [v for r in rec for v in r["shift_over_E"].values()]
    rs = [r["at09"]["resid_max"] for r in rec]
    fa = [r["first_any"] for r in rec]
    setters = set(tuple(r["setters"]) for r in rec)
    tR = [("notes/LARGE_D_WALL.md", "coefficient above 2.2–2.7×10⁻¹⁰")]
    return [("smallest bound", min(am), 2.2e-10, 1e-11, t1 + tR), ("largest bound", max(am), 2.7e-10, 1e-11, t1 + tR),
            ("bound at 259.903, a > 0", c["+"]["amax"], 2.3e-10, 1e-11, t2),
            ("bound at 259.903, a < 0", c["-"]["amax"], 2.2e-10, 1e-11, t2),
            ("the chain's a over the bound", 0.035 / max(c["+"]["amax"], c["-"]["amax"]), 1.5e8, 1e7,
             [(N, "The chain's own a = 0.035 is"), (N, "1.5×10⁸ times that, and with it none of the 135 fits is accepted")]),
            ("the chain's fold: fits accepted", b["chain_fold"]["naccepted"], 0, 1,
             [(N, "none of the 135 fits is accepted")]),
            ("the chain's fold flagged", float(b["chain_fold"]["flagged"]), 1, 1, []),
            ("all bounds verified", float(all(r["verified"] for r in rec)), 1, 1,
             [(N, "unflagged at 0.9 |a|_max, flagged (D₀ 20) at 1.1 |a|_max")]),
            ("flagged at 1.1x by D0 20", float(all(r["at11"]["D0"] == 20 for r in rec)), 1, 1, []),
            ("the same three setters everywhere", float(setters == {("1/(D-2) K18", "1/(D-1) K18", "1/D K16")}), 1, 1,
             [(N, "the D_min-10 fits 1/(D−2) K18, 1/(D−1) K18 and 1/D K16")]),
            ("a = 0 reproduces, largest difference", max(b["reproduce_diff"].values()), 4e-30, 1e-30,
             [(N, "reproduces the stored Δ(300), Δ(400) and Δ∞ to 4×10⁻³⁰")]),
            ("shift over E, smallest", min(sh), 1.2, 0.1, [(N, "Δ(300), Δ(400) and Δ∞ by 1.2–2.5 E")]),
            ("shift over E, largest", max(sh), 2.5, 0.1, [(N, "Δ(300), Δ(400) and Δ∞ by 1.2–2.5 E")]),
            ("residual at 0.9x, smallest", min(rs), 6.0, 0.1, [(N, "is then 6.0–7.1σ, against the real")]),
            ("residual at 0.9x, largest", max(rs), 7.1, 0.1, [(N, "is then 6.0–7.1σ, against the real")]),
            ("real residual", b["baseline"]["resid_max"], 0.72, 0.01, [(N, "data's 0.72σ")]),
            ("first change of any fit, smallest", min(fa), 0.6e-10, 1e-11, [(N, "0.6–1.8×10⁻¹⁰.")]),
            ("first change of any fit, largest", max(fa), 1.8e-10, 1e-11, [(N, "0.6–1.8×10⁻¹⁰.")])]

@check
def theorem_A5():
    """proof/A_lemmas_M.md 6.1, Theorem A(M = 5) (#40): the zero's enclosure and the whole box's Krawczyk margins from
    solver/proof/logs/A_M2_krawczyk_M5_1e-10.log, lemma S's contraction and the flat estimate over x^ +- 1e-6 from
    lemmas_M_runs/lemma6_sector_M5_rp0.08_1e-6.json, and lemma 6b1(5)'s configuration fixed in code
    (lemma6b1_cover_M.py: CONF[5], START_R0, ORDER, DISC_PREC; g0 against 1 / (R+ sin 0.4) for R+ = rp^2, and A1's
    outer radius max(u_out, g0))"""
    P = os.path.join(ROOT, "solver/proof")
    A = "proof/A_lemmas_M.md"
    log = open(os.path.join(P, "logs/A_M2_krawczyk_M5_1e-10.log"), encoding="utf-8").read()
    pat = r"^   (A|w/w_inf|B3|C3|B5|C5) +in \[([0-9.]+), ([0-9.]+)\]"
    zero = re.findall(pat, log[log.index("the zero (endpoints rounded outward)"):], re.M)[:6]
    name = {"A": "A", "w/w_inf": "ω/ω∞", "B3": "B₃", "C3": "C₃", "B5": "B₅", "C5": "C₅"}
    out = [("zero intervals read from the log (6 expected)", len(zero), 6, 0.5, [])]
    for k, lo, hi in zero:
        unit = 10.0 ** -len(lo.split(".")[1])
        txt = [(A, f"{name[k]} ∈ [{lo}, {hi}]")]
        out += [(f"Theorem A(5) zero: {name[k]}, lower end", float(lo), float(lo), unit, txt),
                (f"Theorem A(5) zero: {name[k]}, upper end", float(hi), float(hi), unit, txt)]
    marg = [float(m) for m in re.match(r"Krawczyk \(C\^2\) M = 5: K\(X\) in int X: True; relative margins ([^\n]+)",
                                       log).group(1).replace("+", "").split(", ")]
    q = [0.996, 0.998, 0.889, 0.889, 0.912, 0.911]
    mt = [(A, "relative margins 0.996, 0.998, 0.889, 0.889, 0.912, 0.911")]
    out += [(f"whole-box Krawczyk margin {i + 1}", m, v, 1e-3, mt) for i, (m, v) in enumerate(zip(marg, q))]
    sec = json.load(open(os.path.join(P, "lemmas_M_runs/lemma6_sector_M5_rp0.08_1e-6.json")))
    mid = lambda t: float(t.strip("[]").split("+/-")[0])  # noqa: E731
    st = [(A, "0.7247, and the flat estimate Λ = 0.4233 at Z = 0.004489")]
    out += [("lemma S(5) contraction, rp = 0.08, k = 20", mid(sec["lip_S"]), 0.7247, 1e-4, st),
            ("flat estimate Lambda (plain), Z = 0.004489", mid(sec["Lambda_plain"]), 0.4233, 1e-4, st)]
    src = open(os.path.join(P, "lemma6b1_cover_M.py"), encoding="utf-8").read()
    conf = re.search(r"^    5: dict\(rho0=([0-9]+), u_in=([0-9]+), u_out=([0-9]+), g0=\"([0-9]+)\"[^)]*\)", src, re.M)
    rho0, g0 = float(conf.group(1)), float(conf.group(4))
    r0 = float(re.search(r'^START_R0 = \{1: "0.1", 3: "0.1", 5: "([0-9.]+)"[^}]*\}', src, re.M).group(1))
    order = float(re.search(r"^ORDER = ([0-9]+)", src, re.M).group(1))
    bits = float(re.search(r"^DISC_PREC = ([0-9]+)", src, re.M).group(1))
    need = 1 / (float(sec["rp"]) ** 2 * math.sin(0.4))
    g = [(A, "with g₀ = 402, which is at least 1/(R₊ sin 0.4) = 401.2 for R₊ = rp² = 0.0064")]
    out += [("lemma 6b1(5): g0 in the code", g0, 402, 0.5, g),
            ("lemma 6b1(5): 1 / (R+ sin 0.4) at R+ = rp^2", need, 401.2, 0.1, g),
            ("lemma 6b1(5): g0 - 1 / (R+ sin 0.4) is positive (1 = yes)", float(g0 > need), 1, 0.5, g),
            ("lemma 6b1(5): first row radius rho0", rho0, 405, 0.5, [(A, "the first row's radius ρ₀ = 405 (above g₀)")]),
            ("lemma 6b1(5): old sector lemma's start radius r0", r0, 0.07, 0.005,
             [(A, "at r₀ = 0.07 on the rays |arg ξ − 3π/8| ≤ 0.2")]),
            ("lemma 6b1: Lohner order ORDER", order, 12, 0.5, [(A, "the Lohner order ORDER = 12 and the disc precision 128 bits")]),
            ("lemma 6b1: disc precision DISC_PREC", bits, 128, 0.5, [(A, "the disc precision 128 bits")])]
    # A1 with g0 (section 5.1): its outer radius u1 = max(u_out, g0), g0 as 1 / (R+ sin 0.4) rounded up, and lemma 6b0(5)
    u1 = max(float(conf.group(3)), g0)
    out += [("lemma 6b1(5): A1's outer radius u1 = max(u_out, g0)", u1, 402, 1,
             [(A, "At M = 5, g₀ = 402 and u₁ = 402"), (A, "the sector covered is 25 ≤ |u| ≤ 402")]),
            ("lemma 6b1(5): 1 / (R+ sin 0.4) to two decimals", need, 401.24, 0.01,
             [(A, "402 at M = 5 (R₊ = 0.0064, bound 401.24)")]),
            ("lemma 6b1(5): g0 is 1 / (R+ sin 0.4) rounded up (1 = yes)", float(g0 == math.ceil(need)), 1, 0.5,
             [(A, "g₀ is the bound 1/(R₊ sin 0.4) rounded up to an integer")]),
            ("lemma 6b1(5): 1 / sqrt(u1)", 1 / math.sqrt(u1), 0.049875, 1e-6, [(A, "where 1/√402 = 0.049875 to six")]),
            ("lemma 6b1(5): u1 reaches lemma 6b0(5)'s 1 / (R+ sin 0.4) (1 = yes)", float(u1 >= need), 1, 0.5,
             [(A, "lemma 6b₀(5)'s region 0 < |ξ| ≤ 0.0499 (|u| ≥ 401.2, §3.3)")])]
    return out


@check
def lemma6a_cert_rho():
    """proof/A_lemmas_M.md, PROOF.md, proof/A_M.md and proof/A_certify.md: lemma 6a's rho_6a on the M = 3 certificate's
    state box and on the M = 5 certificate's sub-box, with G_slow^-1 enclosed by preconditioning (#413), from
    solver/proof/lemmas_M_runs/lemma6a_M3_cert.json and lemma6a_M5_cert.json (step 5's jump_M3 and jump_M5); the M = 3
    run's bounds on |G_slow^-1| and |H| as well"""
    A = "proof/A_lemmas_M.md"
    runs = os.path.join(ROOT, "solver/proof/lemmas_M_runs")
    m3, m5 = (json.load(open(os.path.join(runs, f"lemma6a_M{M}_cert.json"))) for M in (3, 5))
    mid = lambda t: float(t.strip("[]").split("+/-")[0])  # noqa: E731
    t3 = [(A, "at ξ₁ = 0.3: ρ₆ₐ = 0.034 (`lemmas_M_runs/lemma6a_M3_cert.*`)"), (A, "**ρ₆ₐ = 0.034 < 1**"),
          (A, "| **certified**: ρ₆ₐ = 0.034 (below) |"), ("PROOF.md", "state box at ξ₁ = 0.3 (ρ₆ₐ = 0.034)."),
          ("proof/A_M.md", "(ρ₆ₐ = 0.034) and the other lemmas"), ("proof/A_certify.md", "ξ₁ = 0.3 passes (ρ₆ₐ = 0.034)"),
          ("LARGE_D.md", "(6a with ρ₆ₐ = 0.034, 6b₁ by 183 discs)")]
    t5 = [(A, "k = 20: ρ₆ₐ = 0.0790 (`lemmas_M_runs/lemma6a_M5_cert.json`, #413)"), (A, "| ρ₆ₐ < 1 (0.0790 at p̂;")]
    tb = [(A, "gives ρ₆ₐ = 0.03405363788 and `lemma6a_M5_cert.json`"), (A, "gives 0.07900219374, each")]
    tg = [(A, "|G_slow⁻¹| ≤ 1.59, |H| ≤ 11.2) and proves")]
    return [("lemma 6a(3) rho_6a, M = 3 certificate's box", mid(m3["rho6a"]), 0.034, 1e-3, t3),
            ("lemma 6a(3) rho_6a, ten digits", mid(m3["rho6a"]), 0.03405363788, 1e-11, tb),
            ("lemma 6a(3) max |G_slow^-1|", m3["Gslow_inv_max"], 1.59, 1e-2, tg),
            ("lemma 6a(3) max |H|", m3["H_max"], 11.2, 0.1, tg),
            ("lemma 6a(5) rho_6a, M = 5 certificate's sub-box", mid(m5["rho6a"]), 0.0790, 1e-4, t5),
            ("lemma 6a(5) rho_6a, ten digits", mid(m5["rho6a"]), 0.07900219374, 1e-11, tb)]


@check
def eeg2026_delta_inf():
    """notes/LIT_REVIEW.md and DINF_ANALYTIC.md on arXiv:2611.07007's Delta_inf (#346): 4 pi mu_0 for the paper's printed
    mu_0 = 0.130818 (its Eq. (7)), which the paper rounds to 1.6439 (Eq. (8)); the notes quote it as 1.643907"""
    mu0 = 0.130818
    L, D = "notes/LIT_REVIEW.md", "notes/DINF_ANALYTIC.md"
    t = [(L, "and 4πμ₀ = 1.643907. Its values are compared"),
         (D, "$`\\mu_0 \\approx 0.130818`$ is 1.643907. The inner-problem value of")]
    return [("4 pi mu_0 for mu_0 = 0.130818", 4 * math.pi * mu0, 1.643907, 1e-6, t),
            ("4 pi mu_0 at the paper's four decimals", 4 * math.pi * mu0, 1.6439, 1e-4,
             [(L, "Δ∞ ≳ 1.6439 (Eq. (8))")])]


@check
def wavemap_lambda1_table():
    """notes/HARMONY.md, "Wave maps in 3 <= d < 7": every cell of its table of f_1'(0), f_1'(1), f_1(1), lambda_1 and
    lambda_1 - (d-3)/2 against solver/harmony/magnetism/data/wavemap_lambda1.csv (wavemap_scan.py table of the 80-digit
    run), in units of the cell's last printed digit"""
    E = "notes/HARMONY.md"
    rows = list(csv.DictReader(open(os.path.join(ROOT, "solver/harmony/magnetism/data/wavemap_lambda1.csv"), encoding="utf-8")))
    stored = {float(r["d"]): r for r in rows}
    cols = ("f1p0", "f1p1", "f1_1", "lambda1", "lambda1_minus_pole")
    out = []
    head = "**Wave maps in 3 ≤ d < 7: λ₁(d).**"
    after = DOCS[E].split(head, 1)[1].split("\n")
    start = next(i for i, l in enumerate(after) if l.startswith("| d |"))
    block = after[start:next(i for i in range(start, len(after)) if not after[i].startswith("|"))]   # the first table after it
    for line in block:
        m = re.match(r"^\| ([\d.]+) \| ([^|]+) \| ([^|]+) \| ([^|]+) \| ([^|]+) \| ([^|]+) \|$", line)
        if not m or float(m.group(1)) not in stored:
            continue
        d, r = float(m.group(1)), stored[float(m.group(1))]
        for col, cell in zip(cols, m.groups()[1:]):
            q = cell.strip().replace("−", "-")
            frac = q.split(".")[1] if "." in q else ""
            out.append((f"d {m.group(1)}: {col}", float(r[col]), float(q), 10.0 ** -len(frac), [(E, line)]))
    out.append(("table rows found", len(out) // len(cols), 14, 1, [(E, head)]))
    return out


@check
def join_krawczyk():
    """notes/FACTORED_FORM_S.md 13: Delta's interval, the three norms of the test and the number of rows that pass, against
    solver/factored_s/join2_krawczyk.csv (join2_krawczyk.py --certify)"""
    from fractions import Fraction
    E = "notes/FACTORED_FORM_S.md"
    rows = list(csv.DictReader(open(os.path.join(ROOT, "solver/factored_s/join2_krawczyk.csv"), encoding="utf-8")))
    ok = [r for r in rows if r["passed"] == "True"]
    r, sec = ok[0], DOCS[E].split("## 13. ", 1)[1]
    ends = [next(l for l in sec.split("\n") if l.startswith(f"| {w} | 1.777")) for w in ("lower", "upper")]
    lo, hi = (l.split(" | ")[1].rstrip(" |") for l in ends)
    row = next(l for l in sec.split("\n") if l.startswith("| 10⁻²⁰⁰ | 1.13·10⁵"))
    return [("Delta, lower end", Fraction(r["Delta_lo"]), Fraction(lo), Fraction(1, 10**59), [(E, ends[0])]),
            ("Delta, upper end", Fraction(r["Delta_hi"]), Fraction(hi), Fraction(1, 10**59), [(E, ends[1])]),
            ("norm of Y", float(r["norm_Y"]), 1.13e5, 1e3, [(E, row)]),
            ("norm of Y F", float(r["YF"]), 4.28e-204, 1e-206, [(E, "4.28·10⁻²⁰⁴")]),
            ("norm of I - Y J", float(r["norm_I_YJ"]), 1.93e-41, 1e-43, [(E, "1.93·10⁻⁴¹")]),
            ("rows that pass, of four", len(ok) / len(rows), 0.25, 0.01, [(E, row)])]


@check
def eeg_full_ratios():
    """notes/EEG_PROFILE.md 3.4.1: the D = infinity limits of r_1 and the paper's fit from the full solves at D 250-50000, their
    spreads over fit degree, and the two comparisons, from solver/eeg_profile/data/finiteD_ratios_full.txt (the output of
    finiteD_ratios_full.py --crosscheck)"""
    E = "notes/EEG_PROFILE.md"
    txt = open(os.path.join(ROOT, "solver/eeg_profile/data/finiteD_ratios_full.txt"), encoding="utf-8").read()

    def row(name, window="D>=250"):
        """deg 1-4, max|resid| deg 4, spread d1-4, d2-4, d3-4 of one extrapolation row"""
        m = re.search(r"^  " + re.escape(name) + r"\s+" + re.escape(window) + r"\s+((?:\S+\s+){7}\S+)$", txt, re.M)
        return [float(x) for x in m.group(1).split()]

    def diff(prefix, what):
        line = [l for l in txt.splitlines() if l.startswith(prefix)][0]
        return float(re.search(re.escape(what) + r" .*? \(diff ([+-]\S+?)[,)]", line).group(1))

    r1, a1, q, d = row("|r_1|"), row("arg r_1"), row("paper-fit q"), row("paper-fit delta")
    r1h, a1h = row("|r_1|", "D>=250, released_to>=23"), row("arg r_1", "D>=250, released_to>=23")
    head = re.search(r"^table hp/data/harmonics_vs_D\.csv: (\d+) states, D (\S+) to (\S+),", txt, re.M)
    ainf = float(re.search(r"own A = \|F_1\|\(infinity\) = (\S+) ", txt).group(1))
    t = [(E, "reads the 24 states of `hp/data/harmonics_vs_D.csv` (D 250–50000")]
    tab = lambda name, v, s14, s34: [(E, f"| {name} | {v} | {s14} | {s34} |")]
    t1 = tab(r"$`\lvert r_1\rvert`$", "0.0550567", "2.3×10⁻⁶", "4.2×10⁻⁹")
    t2 = tab("arg $`r_1`$", "+0.098804", "2.8×10⁻⁴", "3.6×10⁻⁷")
    t3 = tab("paper's fit, $`q`$", "0.0550695", "1.75×10⁻⁶", "4.2×10⁻⁹")
    t4 = tab(r"paper's fit, $`\delta`$", "+0.098679", "2.9×10⁻⁴", "3.6×10⁻⁷")
    th = [(E, "degree-4 limits of $`|r_1|`$ and arg $`r_1`$ by less than 10⁻⁸.")]
    tp = [(E, "$`|r_1|`$ differs by −4.3×10⁻⁵ and arg $`r_1`$ by +3.0×10⁻⁴")]
    tt = [(E, "The tuned profile at A = 2.72: −2.8×10⁻⁵ and +1.4×10⁻⁵.")]
    ta = [(E, "At the states' own A∞ = 2.7192053 (3.5.1)"), (E, "the differences are −1.5×10⁻⁷ and +4.5×10⁻⁶.")]
    C3, C4, P1 = "check (C3 paper's row)", "check (C4 tuned profile's row)", "  nu 1: "
    return [("states", int(head.group(1)), 24, 1, t), ("lowest D", float(head.group(2)), 250, 1, t),
            ("highest D", float(head.group(3)), 50000, 1, t),
            ("|r_1| at D = inf, degree 4, D >= 250", r1[3], 0.0550567, 1e-7, t1), ("its spread over degrees 1-4", r1[5], 2.3e-6, 1e-7, t1),
            ("over degrees 3-4", r1[7], 4.2e-9, 1e-10, t1),
            ("arg r_1", a1[3], 0.098804, 1e-6, t2), ("its spread over degrees 1-4", a1[5], 2.8e-4, 1e-5, t2),
            ("over degrees 3-4", a1[7], 3.6e-7, 1e-8, t2),
            ("paper's fit q", q[3], 0.0550695, 1e-7, t3), ("its spread over degrees 1-4", q[5], 1.75e-6, 1e-8, t3),
            ("over degrees 3-4", q[7], 4.2e-9, 1e-10, t3),
            ("paper's fit delta", d[3], 0.098679, 1e-6, t4), ("its spread over degrees 1-4", d[5], 2.9e-4, 1e-5, t4),
            ("over degrees 3-4", d[7], 3.6e-7, 1e-8, t4),
            ("held states left out: |r_1| moves by less than 1e-8 (quoted as 0)", abs(r1h[3] - r1[3]), 0, 2e-8, th),
            ("held states left out: arg r_1 moves by less than 1e-8 (quoted as 0)", abs(a1h[3] - a1[3]), 0, 2e-8, th),
            ("|r_1| - EEG's 0.0551", diff(C3, "|r_1|"), -4.3e-5, 1e-6, tp), ("arg r_1 - EEG's 0.0985", diff(C3, "arg r_1"), 3.0e-4, 1e-5, tp),
            ("|r_1| - the tuned profile's at A = 2.72", diff(C4, "|r_1|"), -2.8e-5, 1e-6, tt),
            ("arg r_1 - the tuned profile's", diff(C4, "arg r_1"), 1.4e-5, 1e-6, tt),
            ("the states' A at D = inf", ainf, 2.7192053, 1e-7, ta),
            ("|r_1| - the tuned profile's at that A", diff(P1, "|r|"), -1.5e-7, 1e-8, ta),
            ("arg r_1 - the tuned profile's at that A", diff(P1, "arg"), 4.5e-6, 1e-7, ta)]


@check
def eeg_profile_sec7():
    """notes/EEG_PROFILE.md section 7 (#344), the proposed physics-paper sentence: the first tuned ratio F3/F1 and the
    late-ratio fit on nu = 13..21 from solver/eeg_profile/data/tuned_profile_A2.72.txt, and the model's singularity
    distance (1/2) ln(1/q) at the paper's q = 0.0551"""
    E = "notes/EEG_PROFILE.md"
    txt = open(os.path.join(ROOT, "solver/eeg_profile/data/tuned_profile_A2.72.txt"), encoding="utf-8").read()
    row = re.search(r"^\s*3\s+(\S+)\s+([+-]\S+)\s", txt, re.M)                    # nu = 3: |F3/F1|, arg(F3/F1)
    r19 = [l.split() for l in txt.splitlines() if l.split()[:1] == ["19"]][0]      # nu = 19: |r_nu| is the 7th column
    late = re.search(r"late-ratio fit on nu = 13\.\.21: \|r_inf\| = (\S+) .*?arg r_inf = ([+-]\S+), sigma_inf = .*= (\S+)", txt)
    t1 = [(E, r"$`F_3/F_1 = 0.0551\,e^{0.0988i}`$")]
    t2 = [(E, r"to $`0.0575\,e^{0.073i}`$, which sets the singularities at")]
    t3 = [(E, r"$`|\mathrm{Im}\,\theta| = 1.428`$ rather than the model's")]
    return [("|F3/F1| of the tuned profile at A = 2.72", float(row.group(1)), 0.0551, 1e-4, t1),
            ("arg(F3/F1)", float(row.group(2)), 0.0988, 1e-4, t1),
            ("latest ratio |r_19| (the fit's limit 0.05745 is within 1e-5 of it)", float(r19[6]), 0.0575, 1e-4, t2),
            ("the fit's limit |r_inf| (nu = 13..21), within the printed digits of 0.0575", float(late.group(1)), 0.05745, 1e-5, t2),
            ("late-ratio arg r_inf", float(late.group(2)), 0.073, 1e-3, t2),
            ("late-ratio singularity distance sigma_inf", float(late.group(3)), 1.428, 1e-3, t3),
            ("the model's distance (1/2) ln(1/q) at q = 0.0551", 0.5 * math.log(1 / 0.0551), 1.449, 1e-3,
             [(E, "> 1.449.")])]


@scoped
def full_dinf():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import dd_fits_mp as F
    import dinf_budget as B
    pts, _ = F.load_points()
    rows = B.grid(pts, sorted(pts), verbose=False, dmaxes=B.UPPERS[B.DSNAP])
    lo, hi, n = B.quoted(rows)
    top = max((r for r in rows if r[7] and r[0] > 50), key=lambda r: r[5])
    nxt = [r for r in rows if r[:4] == top[:4] and r[4] == top[4] + 2][0]
    return [("fits in the quoted selection", n, 48, 1, []),
            ("lowest limit", float(lo), RANGE[0], 1e-10, []),
            ("highest limit", float(hi), RANGE[1], 1e-10, []),
            ("the highest fit is 1/(D-2), degree 18, D >= 10, D <= 65.0, uncleaned (1 = yes)",
             int((top[0], top[1], top[2], top[3], top[4]) == (65.0, 10, False, "1/n", 18)), 1, 1,
             [("README.md", "1/(D-2) at degree 18 on D ≥ 10, D ≤ 65.0, uncleaned")]),
            ("the next degree moves the highest fit by", float(top[5] - nxt[5]), 4.6e-9, 0.1e-9, [("README.md", "next degree moves by 4.6×10⁻⁹")])]


def full_cut_compare(shift=None):
    """notes/QUADRATIC_FORMULA.md (#1271): solver/quadform/cut_compare.py run again, the cut series' three refits included, on the table of
    hp/data (data/cut_compare.json) and on the table of 18 November (459180e6, from git, read with --table: data/table_459180e6/cut_compare.json).
    Each file is compared leaf by leaf with the stored one (numbers to a relative 1e-9): the count of leaves that differ is 0. shift
    multiplies the quadratic's chi2/dof in each stored file by 1 + shift: `python3 -c "import check_numbers as c; print(c.evaluate(c.full_cut_compare(shift=1e-6)))"`
    must list both items"""
    import subprocess
    import tempfile
    qf = os.path.join(ROOT, "solver", "quadform")
    out = []
    with tempfile.TemporaryDirectory() as tmp:
        old = os.path.join(tmp, "t459180e6")
        os.mkdir(old)
        with open(os.path.join(old, "delta_all.csv"), "wb") as f:
            f.write(subprocess.run(["git", "show", "459180e6:hp/data/delta_all.csv"], cwd=ROOT, check=True, capture_output=True).stdout)
        for what, args, stored in (("the table of hp/data", [], "cut_compare.json"),
                                   ("the table of 18 November", [f"--table={old}"], os.path.join("table_459180e6", "cut_compare.json"))):
            path = os.path.join(tmp, "out.json")
            subprocess.run([sys.executable, "cut_compare.py", f"--out={path}", *args], cwd=qf, check=True, capture_output=True)
            kept = json.load(open(os.path.join(qf, "data", stored)))
            if shift:
                kept["rows"][-1]["chi2dof"] *= 1 + shift
            out.append((f"leaves of cut_compare.py's file on {what} that differ from {stored}",
                        len(quadform_leaves(kept, json.load(open(path)))), 0, 1, []))
    return out


def evaluate(items, shift=False):
    bad = []
    for label, val, q, unit, txt in items:
        v = val + unit if shift else val
        num_ok = abs(v - q) <= unit / 2 * (1 + 1e-9)
        missing = [f"{doc}: '{t}'" for doc, t in txt if not quoted_in(doc, t)]
        if not num_ok or missing:
            bad.append((label, v, q, unit, missing))
    return bad


def run_items(names=None, dps=None, fprec=None, no_own=()):
    """[(check, label, repr(value))] of the checks of CHECKS (only those in names, if given), each started at dps digits and fprec
    bits instead of BASE_DPS and BASE_FLINT_PREC, those in no_own without their own declaration"""
    global BASE_DPS, BASE_FLINT_PREC
    saved = BASE_DPS, BASE_FLINT_PREC, set(NO_OWN)
    BASE_DPS, BASE_FLINT_PREC = dps or BASE_DPS, fprec or BASE_FLINT_PREC
    NO_OWN.update(no_own)
    try:
        return [(fn.__name__, label, repr(val)) for fn in CHECKS if names is None or fn.__name__ in names for label, val, *_ in fn()]
    finally:
        BASE_DPS, BASE_FLINT_PREC = saved[:2]
        NO_OWN.clear()
        NO_OWN.update(saved[2])


def order_diffs(names=None, dps=(), fprec=(), no_own=(), ref=None):
    """the items whose value (its repr) differs from the natural run's when every check starts at each of dps digits and each
    of fprec bits, the checks in no_own without their own declaration: [(check, label, natural, forced, how)]. The natural run
    comes first in the process: a precision that a module sets when it is first imported is in it and not in the others. ref is
    that run's run_items, when the caller has it"""
    ref = run_items(names) if ref is None else ref
    out = []
    for how, kw in [(f"dps={d}", dict(dps=d)) for d in dps] + [(f"fprec={f}", dict(fprec=f)) for f in fprec]:
        how += f" without own {','.join(sorted(no_own))}" if no_own else ""
        got = run_items(names, no_own=no_own, **kw)
        if [g[:2] for g in got] != [r[:2] for r in ref]:
            out.append(("(the items)", "the labels of the run differ from the natural run's", "", "", how))
            continue
        out += [(r[0], r[1], r[2], g[2], how) for r, g in zip(ref, got) if r != g]
    return out


def main_order():
    """--order[=15,30,60,100] [--fprec=53,128,512] [--only=a,b] [--mutate=no_own:a,b]: every check started at each given
    precision gives the values (repr) of its natural run; exit 1 when an item differs. --mutate=no_own:NAME drops NAME's own
    starting precision, the control: the run must then differ (exit 1), as for loader_exact"""
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    ints = lambda key, default: tuple(int(v) for v in opt.get(key, default).split(",") if v)      # noqa: E731
    names = opt["only"].split(",") if "only" in opt else None
    mutate = opt.get("mutate", "")
    if mutate and not mutate.startswith("no_own:"):
        sys.exit(f"--mutate={mutate}: --order knows no_own:NAME[,NAME] only")
    drop = tuple(mutate.split(":", 1)[1].split(",")) if mutate else ()
    unknown = [n for n in drop + tuple(names or ()) if n not in {fn.__name__ for fn in CHECKS}]
    if unknown:
        sys.exit(f"no such check: {', '.join(unknown)}")
    diffs = order_diffs(names, ints("order", "15,30,60,100"), ints("fprec", ""), drop)
    for c, label, nat, got, how in diffs:
        print(f"   DIFF {c}: {label}: natural {nat}, {how} {got}")
    print(f"order: {len(diffs)} items differ from the natural run" + (f" (control {mutate})" if drop else ""))
    if drop and not diffs:
        print("   the control did not fire")
    sys.exit(1 if diffs else 0)


def main_tilted(selftest):
    """the item lowD_tilted alone, with its --selftest: every value shifted by one unit and the two input mutations must fail"""
    items = lowD_tilted()
    bad = evaluate(items)
    for label, v, q, unit, missing in bad:
        print(f"   FAIL {label}: computed {v!r}, quoted {q!r} (unit {unit:g})" + (f"; text missing: {missing}" if missing else ""))
    print(f"lowD_tilted      {len(items) - len(bad)} of {len(items)} pass")
    n_bad = len(bad)
    if selftest:
        missed = [it[0] for it in items if not evaluate([it], shift=True)]
        for label in missed:
            print(f"   selftest: a one-unit shift is NOT caught for {label}")
        print(f"selftest: {len(items) - len(missed)} of {len(items)} checks reject a value shifted by one unit")
        rej = [what for _, what, run in MUTATIONS_TILTED if not evaluate(run())]
        for what in rej:
            print(f"   selftest: lowD_tilted does NOT fail with {what}")
        print(f"selftest: {len(MUTATIONS_TILTED) - len(rej)} of {len(MUTATIONS_TILTED)} input mutations rejected")
        n_bad += len(missed) + len(rej)
    sys.exit(1 if n_bad else 0)


def main():
    import mpmath
    print(f"mpmath {mpmath.__version__}, backend {mpmath.libmp.BACKEND}")    # gmpy when gmpy2 is importable (SETUP.md)
    selftest, full = "--selftest" in sys.argv, "--full" in sys.argv
    if "--lowD-tilted" in sys.argv:
        main_tilted(selftest)
    if any(a == "--order" or a.startswith("--order=") for a in sys.argv):
        main_order()
    groups = [(fn.__name__, fn()) for fn in CHECKS]
    GROUPS[:] = groups
    groups.append(("float64_audit_fresh", float64_audit_fresh()))
    groups.append(("papers", papers()))
    if full:
        groups.append(("full_dinf", full_dinf()))
        groups.append(("full_cut_compare", full_cut_compare()))
        groups.append(("full_lam_gauge", full_lam_gauge()))
    n_items = sum(len(items) for _, items in groups)
    n_bad = 0
    for name, items in groups:
        bad = evaluate(items)
        n_bad += len(bad)
        print(f"{name:16s} {len(items) - len(bad)} of {len(items)} pass")
        for label, v, q, unit, missing in bad:
            print(f"   FAIL {label}: computed {v!r}, quoted {q!r} (unit {unit:g})" +
                  (f"; text missing: {missing}" if missing else ""))
    print(f"{n_items - n_bad} of {n_items} checks pass")
    if selftest:
        caught = 0
        for name, items in groups:
            for it in items:
                if evaluate([it], shift=True):
                    caught += 1
                else:
                    print(f"   selftest: a one-unit shift is NOT caught for {name}: {it[0]}")
        print(f"selftest: {caught} of {n_items} checks reject a value shifted by one unit")
        n_bad += n_items - caught
        rejected = 0
        for name, what, run in MUTATIONS:
            if evaluate(run()):
                rejected += 1
            else:
                print(f"   selftest: {name} does NOT fail with {what}")
        print(f"selftest: {rejected} of {len(MUTATIONS)} input mutations rejected "
              f"({'; '.join(f'{name}: {what}' for name, what, _ in MUTATIONS)})")
        n_bad += len(MUTATIONS) - rejected
        own = [fn.__name__ for fn in CHECKS if fn.own_precision]
        ref = [(name, it[0], repr(it[1])) for name, items in groups[:len(CHECKS)] for it in items]
        needed = [n for n in own if order_diffs([n], dps=(BASE_DPS,), no_own=[n], ref=[r for r in ref if r[0] == n])]
        for n in own:
            if n not in needed:
                print(f"   selftest: {n} gives the same values at {BASE_DPS} digits without its own starting precision")
        print(f"selftest: {len(needed)} of {len(own)} own starting precisions are needed: the check's values change without it ({', '.join(own)})")
        n_bad += len(own) - len(needed)
        order = order_diffs(dps=(100,), ref=ref)
        for c, label, nat, got, how in order[:10]:
            print(f"   selftest: {c}: {label}: natural {nat}, {how} {got}")
        print(f"selftest: {len(order)} items differ from the natural run when every check starts at 100 digits")
        n_bad += len(order)
    sys.exit(1 if n_bad else 0)


if __name__ == "__main__":
    main()
