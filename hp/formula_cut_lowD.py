#!/usr/bin/env python3
"""Form P's family (a Chebyshev series in zeta on the cut plane, hp/formula_cut_refit.py) refitted with the low-D rows that P
misses (#1206), and its predictions for the walk below D 3.007. Imports formula_cut_refit, formula_cut_fit and formula_cut_score
and changes none of them. Outputs (all in hp/data, named by this script):

    formula_cut_lowD_rows.csv      every row of the fit: D, class, role, sigma and what the sigma is
    formula_cut_lowD_reader.csv    step 2: form P refitted with the D of each row read as its solve read it
    formula_cut_lowD_scan.csv      the scan over the cut's end n_s and K: held-out z, rules, Delta_inf, Delta(3)
    formula_cut_lowD_plants.csv    the planted truths through the same code
    formula_cut_lowD_exponent.csv  the exponent at D = 3 that the low-D rows prefer, free, with its plants
    formula_cut_lowD_predict.csv   predictions at D = 3.0069375 - 0.0000625 k, k = 0..24, with their spreads
    formula_cut_lowD_retro.csv     the m = 10, 20, 30, 40 lowest rows predicted from the rest: miss against the spread over cells
    formula_cut_lowD_curves.csv    the held fits and form P on D 3 to 3.0148, for the plot
    formula_cut_lowD_ns{n}_K{K}.json  the selected fit's coefficients

    cd hp && python3 formula_cut_lowD.py [step0|reader|rows|scan|plants|exponent|final|all] [--raw ROOT]
    ROOT: a clone of the raw-data repository with I1206-dh610/step1/tilted_points_a7.csv (default ../../choptuik-large-d-raw)
    cd hp && python3 formula_cut_lowD.py step0 --mutate=coef --raw ROOT      step 0 must fail (exit 1)
    cd hp && python3 formula_cut_lowD.py scan --mutate=row20 --raw ROOT      rule (a) must fail at (n_s -14, K 64) (exit 1)

THE RULES (written and committed before any fit on the new rows ran; the tables are main 972dbf4b)
================================================================================================
Rows. dd rows, direct rows and the 11 tilted rows at D >= 3.031 are P's inputs read from main's tables (dd and direct as
formula_cut_refit.load_rows reads them, the a7 CSV for the 11 tilted rows), with every direct row in (P's final fit kept the seven
that #1205 flagged). New rows, all D < 3.031, each class with the error it carries:

  class      rows                                             sigma, and what it is
  tilt_dM    best tilted rows with change_from_lower_M        |change|: the measured M 320 -> 384 change, the dd convention;
                                                              the row's own remaining M error is smaller
  floor      delta_mchange_floor_lowD.csv (M 384, 22 nodes)   sqrt(change^2 + interp_err^2): same, and replaces the best row at
                                                              that D
  tilt_law   other best tilted rows                           3 s(D) on M 320, s(D) on M 384, with
                                                              s = 3.447011e-7 2^((3.0155 - D)/0.002): the M-change law of
                                                              formula_cut_score.py, an assumed model; the 3 covers the ratios of
                                                              the stretched M 384 values to the uniform M 320 rows at D 3.008844
                                                              and 3.009156 (2.4 and 3.0 of s), which the script prints
  str_e320   stretched_walk.csv rows with verdict PASS to W126 |e320_estimate|: the modeled change from M' 320 to infinity,
                                                              an estimator of the truncation, not a bound
  str_M384   stretched_*_mconv.csv, M' 384 rows at D 3.008844, 3.009156, 3.007719, 3.006969 (the s4 pair for W102, W126)
                                                              |Delta(384) - Delta(320)|: the dd convention; replaces a walk row
  A tilted row at the D of a stretched row is left out. Every sigma is at least 1e-15 (dd rows' floor; the others are above it).
  Sensitivity, reported at the selected fit: tilt_law sigma x 1/3 and x 3, and the stretched sigmas x 3.
D as each row was solved (AGENTS.md, Stored D): direct rows at the decimal of the string (dd_parts.D_exact); dd rows at round(D,
6) as a double; tilted, floor and stretched rows at the double (pilot.py). P's reader took the dd and tilted rows' D at the decimal
of repr(D).

Held-out rows (fixed by D, before any fit): ho10 = the ten lowest D of all rows; ho4 = of the other rows below D 3.031, in D
order, those with index mod 4 = 3; hod = the nine direct rows of P's H_d (D 263, 300, 432, 747, 1291, 2231, 4000, 6666, 20000).
The held-out fit leaves these out; the final fit has every row. A held-out row's z = (formula - value) / (sigma sqrt(1 + v)), v =
w^T N^-1 w (the held-out fit's own variance).

Scan: K in 40, 48, 56, 64, 72; the cut's end n_s in -14, -16, -18.2, -20, -24 (D = -12, -14, -16.2, -18, -22). Fits at 1024 bits
and at 384 bits. PASS(n_s, K) iff all of
  (a) max |z| over ho10 <= 3.5      (b) max |z| over ho4 <= 3.5      (c) max |z| over hod <= 3.5
  (d) the final fit's |Delta_inf - ladder| <= E (hp/data/ladder_fit_real22.json: Delta_inf and its E; a spread-free bar, as in
      dh170's criteria)
  (e) the final fit holds every row within 3.5 sigma (the question 'does the form hold every row in range')
  (f) precision-valid: the 384-bit fit gives Delta_inf within 1e-3 E and every held-out residual within 1e-3 sigma of the
      1024-bit one (a cell whose 384-bit ball solve does not certify is not valid; its numbers are the 1024-bit ones)
W = max(maxz_ho10, maxz_ho4, maxz_hod, max|r|/sigma, ...)/3.5 and |dDelta_inf|/E; the cell with the smallest K that passes at K and at
the next K is chosen at each n_s, and the n_s whose chosen cell has the smallest W is the cut's end. If no cell passes, the cell
with the smallest W is reported with the rules it misses and by how much. The selected cell's final fit is written. The spread of
Delta(3) and of the predictions is over every cell with (e) and the three z rules passing (a spread over fit choices, not a bound).

Planted truth, through the same rows, sigmas, roles and code, at the plant's own map (n_s -18.2) and every K: Delta_p = 1.64389 +
0.8 z (1 + z/2) + A F(z), z = zeta(D) at n_s -18.2, A = 10, and F = (1 - z) (a square-root end at D = 3: 1 - zeta ~ sqrt(D - 3);
the form holds it by construction), (1 - z)^1.26 (exponent 0.63 in D - 3), (1 - z)^2 ln(1 - z) ((D - 3) ln(D - 3)). Gaussian noise
of each row's sigma, seeds 1 to 5. A plant is held at a K iff in at least 4 of 5 seeds rules (a), (b), (c), (e) hold, Delta_inf
is within E of the plant's, and every coefficient is within 4.5 formal sigma of the noise-free fit's. Mutation: c_j + 10 sigma_j for j
in {1, K/2, K}, one at a time, on seed 1 of each held plant: each must fail the coefficient rule (it does by construction) and the
script prints which of (a) to (e) fire as well. A control that fires on real data stops the work.

Exponent at D = 3: Delta(D) = a_0 + sum_{j=1..J} a_j x^j + x^beta sum_{j=0..J} b_j x^j, x = (D - 3)/0.03, fitted to the rows below D 3.031
at their sigmas, 256 bits, J = 2, 3, 4, beta on a grid of 0.005 from 0.05 to 0.95 (Amendment 5; the registered grid began at 0.30). The profile chi^2(beta) gives beta and its
interval chi^2 - chi^2_min <= 1 (a fit spread under the quoted sigmas, not a bound). The same on the three plants.

Reader step: form P's 1411 rows refitted at K 56, n_s -18.2 twice: D as P's reader took it, and D as the solves read it; P's stored
coefficients are reproduced first (57 of 57 strings).

Amendment 1 (2026-12-22 04:36 UTC): a timing run of three cells (n_s -18.2, K 56 and 72) printed its held-out z before the rules were
committed; nothing was changed after it (raw I1206-sprite/criteria.md).
Amendment 2 (2026-12-22 04:41 UTC, after the first scan on the registered grid): that scan chose n_s -14, the grid's end, so n_s -12, -10
and -8 (D = -10, -8, -6) are scanned too, with the same rules. The registered selection is the one on the registered grid; the extended grid's is
reported beside it, and the spreads are over every cell of both.

Amendment 3 (2026-12-22 04:45 UTC, after the first exponent run): at the registered range (D < 3.031) the J = 2 and 3 models do not hold
the rows (chi2/dof 6.6e4 and 30) and every best beta sits at the grid's edge 0.30; the same profiles are run with the rows below D 3.0145 and
3.0095 as well.

Amendment 4 (2026-12-22 04:50 UTC, after the first plant run): on the plants' Gaussian noise rule (e) at 3.5 fails the exactly representable
square-root plant in 2 of 5 seeds at every K (max |r|/sigma 3.75 and 4.06, the maximum of 1596 normal residuals being about 3.4), so for the
plants rule (e)'s bar is 4.5 (P of exceeding it in 1596 rows is 0.011). The real-data bar stays 3.5.

Amendment 5 (2026-12-22 04:58 UTC, after the first exponent and scan runs): the exponent grid starts at 0.05, not 0.30 (the real rows' best beta sat at the
0.30 edge). A retrodiction is added to calibrate the predictions: the m = 10, 20, 30, 40 lowest rows are left out, every other row fitted, and
every cell that holds the rows predicts them; the selected cell's miss is printed against the spread over cells and its predictive sd.

Controls (--mutate=): coef (c_0 of P moved by 1e-30: step 0 must fail), row20 (one ho10 row moved by 20 sigma: rule (a) must fail
at the selected cell), plantmut (printed in the plants step).
"""
import csv
import json
import math
import os
import subprocess
import sys
from decimal import Decimal
from fractions import Fraction

import numpy as np
from flint import arb, ctx, fmpq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import dd_parts  # noqa: E402
import formula_cut_refit as R  # noqa: E402
import formula_cut_score as SC  # noqa: E402

F = R.F
DATA = os.path.join(HERE, "data")
DATA_COMMIT = "972dbf4b"
P_COMMIT = "ba27c49e1"
P_FILE = os.path.join(DATA, "formula_cut_refit_ns-18.2_K56_allrows.json")
TILTED_A7 = "I1206-dh610/step1/tilted_points_a7.csv"
ROWS_CSV = os.path.join(DATA, "formula_cut_lowD_rows.csv")
BAR = 3.5
HOD = (263.0, 300.0, 432.0, 747.0, 1291.0, 2231.0, 4000.0, 6666.0, 20000.0)
KS = (40, 48, 56, 64, 72)
NSS = (-14.0, -16.0, -18.2, -20.0, -24.0)
NSS_EXT = (-8.0, -10.0, -12.0)               # Amendment 2: added after the first scan chose n_s -14, the grid's end (criteria.md of I1206-sprite)
LOW_END = 3.031                              # P's lowest fitted D
S_FACTOR = 3.0                               # tilt_law: sigma = S_FACTOR s on M 320
LAST_W = 126  # the walk's points below it score the predictions (formula_cut_lowD_score.py)
STRETCHED_M384 = (("stretched_w56_mconv.csv", "W56", "3.00915625"), ("stretched_w66_mconv.csv", "W66", "3.00884375"),
                  ("stretched_w102s4_mconv.csv", "W102", "3.00771875"), ("stretched_w126s4_mconv.csv", "W126", "3.00696875"))
PRED_D0, PRED_STEP, PRED_N = Fraction(30069375, 10 ** 7), Fraction(625, 10 ** 7), 25
PLANT_A, PLANT_SEEDS = 10.0, (1, 2, 3, 4, 5)
PLANT_BAR_E = 4.5                            # Amendment 4: rule (e) on a plant's noise (a Gaussian maximum over 1596 rows is about 3.4)
PLANTS = ("sqrt", "exp063", "xlogx")


def arg(k, d=None):
    for i, a in enumerate(sys.argv[1:], 1):
        if a == k and i + 1 < len(sys.argv):
            return sys.argv[i + 1]
        if a.startswith(k + "="):
            return a.split("=", 1)[1]
    return d


# ----------------------------------------------------------------------------------------------------------------- D readers
def frac_arb(f, bits=1024):
    """a Fraction as an arb: its midpoint at `bits` (a double or a short decimal is exact or 1e-308 away)"""
    p, ctx.prec = ctx.prec, bits
    x = (arb(fmpq(f.numerator, f.denominator))).mid()
    ctx.prec = p
    return x


def dexact(r):
    """the row's D as its solve read it: the decimal (direct), or the double (dd after round(D, 6), tilted, stretched)"""
    return frac_arb(r.Dfrac)


R.dexact = dexact                              # R.zeta (and so R.basis) reads D through this


def mk_row(Dfrac, Ds, y, sigma, group, tag):
    r = R.Row(float(Dfrac) if group != "direct" else float(Ds), Ds, y, sigma, group, tag)
    r.Dfrac = Dfrac
    return r


# ----------------------------------------------------------------------------------------------------------------- the rows
def s_law(D):
    return SC.m_scale(D)


def dd_direct_rows(commit, floor=1e-25):
    """P's dd and direct rows read from the tables at `commit`; each row's D as its solve read it"""
    ctx.prec = 256
    F.DATA = os.path.join(F.tables_at(commit), "data")
    pts, drop = F.points(), set(F.dropped())
    rows = []
    for d in sorted(pts):
        if d in drop:
            continue
        rows.append(mk_row(dd_parts.D_exact({"D": repr(d)}, "dd"), repr(d), arb(pts[d][0]) + arb(pts[d][1]), pts[d][2], "dd", pts[d][3]))
    blob = subprocess.run(["git", "-C", HERE, "show", f"{commit}:hp/data/delta_all.csv"], check=True, capture_output=True, text=True).stdout
    for r in csv.DictReader(blob.splitlines()):
        if r["kind"] == "direct":
            rows.append(mk_row(dd_parts.D_exact(r), r["D"], arb(r["Delta"]), max(float(r["err"]), floor), "direct", r["source"]))
    return rows


def double_row(Ds, y, sigma, group, tag):
    """a tilted, floor or stretched row: solved at the double of its D string"""
    return mk_row(dd_parts.D_exact({"D": Ds}, "qd"), Ds, y, sigma, group, tag)


def new_low_rows(raw):
    """tilted rows of P's a7 set at D >= 3.031 and the new rows below it; prints the calibration of the law"""
    ctx.prec = 256
    out = []
    for r in csv.DictReader(open(os.path.join(raw, TILTED_A7))):
        if float(r["D"]) >= LOW_END:
            out.append(double_row(r["D"], arb(r["Delta"]), float(r["sigma"]), "tilt_a7", r["sigma_kind"]))
    stretched = {}
    for r in csv.DictReader(open(os.path.join(DATA, "stretched_walk.csv"))):
        if r["verdict"] == "PASS" and int(r["W"]) <= LAST_W:
            stretched[r["D"]] = double_row(r["D"], arb(r["Delta"]), abs(float(r["e320_estimate"])), "str_e320", "W" + r["W"] + " " + r["source"])
    m384 = {}
    for name, w, Ds in STRETCHED_M384:
        rows = {r["M"]: r for r in csv.DictReader(open(os.path.join(DATA, name)))}
        a, b = rows["384"], rows["320"]
        sig = abs(float(arb(a["Delta"]) - arb(b["Delta"])))
        m384[Ds] = double_row(Ds, arb(a["Delta"]), sig, "str_M384", f"{w} {a['record']}")
    stretched.update(m384)
    floor = {}
    for r in csv.DictReader(open(os.path.join(DATA, "delta_mchange_floor_lowD.csv"))):
        sig = math.hypot(float(r["change_from_lower_M"]), float(r["interp_err"] or 0))
        floor[r["D"]] = double_row(r["D"], arb(float(r["Delta_hi"])) + arb(float(r["Delta_lo"])), sig, "floor", r["source"])
    calib = []
    for r in csv.DictReader(open(os.path.join(DATA, "delta_tilted_lowD.csv"))):
        if r["best"] != "1" or float(r["D"]) >= LOW_END or r["D"] in stretched or r["D"] in floor:
            if r["best"] == "1" and r["D"] in m384 and r["D"] in stretched:
                y = arb(float(r["Delta_hi"])) + arb(float(r["Delta_lo"]))
                calib.append((r["D"], float(y - stretched[r["D"]].y) / s_law(float(r["D"]))))
            continue
        y = arb(float(r["Delta_hi"])) + arb(float(r["Delta_lo"]))
        if r["change_from_lower_M"]:
            out.append(double_row(r["D"], y, abs(float(r["change_from_lower_M"])), "tilt_dM", r["source"]))
        else:
            fac = S_FACTOR if r["M"] == "320" else 1.0
            out.append(double_row(r["D"], y, fac * s_law(float(r["D"])), "tilt_law", r["source"]))
    out += list(stretched.values()) + list(floor.values())
    return out, calib


def set_roles(rows):
    for r in rows:
        r.role = "fit"
    low = sorted((r for r in rows if r.D < LOW_END), key=lambda r: r.D)
    for r in low[:10]:
        r.role = "ho10"
    for i, r in enumerate(low[10:]):
        if i % 4 == 3:
            r.role = "ho4"
    got = sorted(r.D for r in rows if r.group == "direct" and r.D in HOD)
    assert tuple(got) == HOD, f"H_d {got}"
    for r in rows:
        if r.group == "direct" and r.D in HOD:
            r.role = "hod"


def build_rows(raw):
    ctx.prec = 256
    rows = dd_direct_rows(DATA_COMMIT)
    new, calib = new_low_rows(raw)
    rows += new
    set_roles(rows)
    return rows, calib


def write_rows(rows, cell=None):
    """the rows CSV; with the selected Cell, each row's miss (formula - Delta) of that fit and of form P, at the row's D as it was read"""
    kind = {"dd": "table err (floor 1e-15)", "direct": "ladder err_sum (floor 1e-25)", "tilt_a7": "P's sigma (model3x or pair)",
            "tilt_dM": "|M 320 -> 384 change|", "floor": "|change| with interp_err", "tilt_law": "3 s(D) on M 320, s(D) on M 384 (assumed law)",
            "str_e320": "|e320 estimate| (modeled change to M infinity)", "str_M384": "|M 320 -> 384 change|"}
    Pc = [arb(x) for x in json.load(open(P_FILE))["c"]]
    with open(ROWS_CSV, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["D", "class", "role", "Delta", "sigma", "sigma_is", "source"] + (["miss_selected", "miss_P"] if cell else []))
        order = sorted(range(len(rows)), key=lambda i: (rows[i].D, rows[i].group))
        for i in order:
            r = rows[i]
            extra = []
            if cell:
                ctx.prec = 1024
                extra = [f"{float(cell.sf.value(cell.cf, i) - r.y):.6g}", f"{float(formula_at(Pc, -18.2, 56, dexact(r), 1024) - r.y):.6g}"]
            w.writerow([r.Ds, r.group, r.role, r.y.mid().str(30, radius=False), f"{r.sigma:.6g}", kind[r.group], r.tag] + extra)


# ----------------------------------------------------------------------------------------------------------------- fits
def idx(rows, roles):
    return [i for i, r in enumerate(rows) if r.role in roles]


def ladder():
    J = json.load(open(os.path.join(DATA, "ladder_fit_real22.json")))
    assert J["ok"] is True
    return arb(J["Delta_inf"]), float(J["E"])


class Cell:
    """one (n_s, K) at one precision: the held-out fit (roles fit) and the final fit (every row). like= shares the bases and normal
    matrices of another Cell of the same rows, n_s, K and bits, so that another right-hand side y is a solve"""

    def __init__(self, rows, ns, K, bits, y=None, like=None):
        self.rows, self.ns, self.K, self.bits = rows, ns, K, bits
        ctx.prec = bits
        if like is not None:
            self.T, self.st, self.sf = like.T, like.st, like.sf
        else:
            self.T = R.basis(rows, ns, K, bits)
            self.st = R.System(rows, self.T, idx(rows, ("fit",)), K, bits)
            self.sf = R.System(rows, self.T, range(len(rows)), K, bits)
        self.y = y
        self.ok = True
        try:
            self.ct, self.cf = self.st.solve(y), self.sf.solve(y)
            self.ok = self.st.certified and self.sf.certified
        except ValueError:
            self.ct = self.cf = None
            self.ok = False

    def z(self, role, ct=None):
        ix = idx(self.rows, (role,))
        r = self.st.resid(self.ct if ct is None else ct, ix, self.y)
        return r / np.sqrt(1 + self.st.pred_var(ix)), ix

    def stats(self, dinf_ref, E):
        d = {}
        for role in ("ho10", "ho4", "hod"):
            z, ix = self.z(role)
            d["z_" + role] = float(np.abs(z).max())
            d["D_" + role] = self.rows[ix[int(np.abs(z).argmax())]].D
        ix10 = idx(self.rows, ("ho10",))
        d["abs_miss_ho10"] = float(np.abs(self.st.absres(self.ct, ix10, self.y)).max())
        d["r_ho10"] = float(np.abs(self.st.resid(self.ct, ix10, self.y)).max())
        rf = self.sf.resid(self.cf, range(len(self.rows)), self.y)
        d["by_class"] = {g: float(np.abs(rf[[i for i, r in enumerate(self.rows) if r.group == g]]).max()) for g in sorted({r.group for r in self.rows})}
        d["max_r"] = float(np.abs(rf).max())
        d["D_max_r"] = self.rows[int(np.abs(rf).argmax())].D
        ctx.prec = self.bits
        d["dinf"] = self.sf.delta_inf(self.cf)
        d["ddinf"] = float(abs(d["dinf"] - dinf_ref))
        d["dinf_t"] = self.st.delta_inf(self.ct)
        d["d3"] = sum(self.cf, arb(0))
        d["chi2dof"] = float(np.sum(rf ** 2) / (len(self.rows) - self.K - 1))
        d["formal_dinf"] = self.sf.formal()[1]
        return d


def rules(d, E, valid):
    """the rule flags of a cell's stats and its W"""
    f = dict(a=d["z_ho10"] <= BAR, b=d["z_ho4"] <= BAR, c=d["z_hod"] <= BAR, d=d["ddinf"] <= E, e=d["max_r"] <= BAR, f=valid)
    W = max(d["z_ho10"] / BAR, d["z_ho4"] / BAR, d["z_hod"] / BAR, d["max_r"] / BAR, d["ddinf"] / E)
    f["pass"] = all(f.values())
    return f, W


def valid_precision(c_lo, c_hi, st_lo, st_hi, E):
    """f: the low-precision fit (ball certified) matches the high one: Delta_inf to 1e-3 E, every held-out residual to 1e-3 sigma"""
    if not c_lo.ok or c_lo.cf is None:
        return False
    if abs(float(st_lo["dinf"] - st_hi["dinf"])) > 1e-3 * E or abs(float(st_lo["dinf_t"] - st_hi["dinf_t"])) > 1e-3 * E:
        return False
    for role in ("ho10", "ho4", "hod"):
        ix = idx(c_hi.rows, (role,))
        a = c_hi.st.resid(c_hi.ct, ix, c_hi.y)
        b = c_lo.st.resid(c_lo.ct, ix, c_lo.y)
        if np.abs(a - b).max() > 1e-3:
            return False
    return True


def scan(rows, ns_list=NSS, ks=KS, log=print):
    dref, E = ladder()
    cells = {}
    for ns in ns_list:
        for K in ks:
            hi = Cell(rows, ns, K, 1024)
            lo = Cell(rows, ns, K, 384)
            sh = hi.stats(dref, E)
            ok_lo = lo.ok and lo.ct is not None
            sl = lo.stats(dref, E) if ok_lo else sh
            valid = valid_precision(lo, hi, sl, sh, E) if ok_lo else False
            fl, W = rules(sh, E, valid)
            cells[(ns, K)] = dict(cell=hi, st=sh, flags=fl, W=W, valid=valid, ok_hi=hi.ok)
            log(f"  n_s {ns:g} K {K}: z ho10 {sh['z_ho10']:.3g} ho4 {sh['z_ho4']:.3g} hod {sh['z_hod']:.3g}, max|r| {sh['max_r']:.3g}, "
                f"dDinf/E {sh['ddinf'] / E:.3g}, valid {valid}, PASS {fl['pass']}, W {W:.3g}", )
    return cells, dref, E


def choose(cells, ns_list=NSS, ks=KS):
    """per n_s the smallest K passing at K and at the next K; then the n_s with the smallest W; (ns, K) or the smallest W overall"""
    best = {}
    for ns in ns_list:
        for i, K in enumerate(ks[:-1]):
            if cells[(ns, K)]["flags"]["pass"] and cells[(ns, ks[i + 1])]["flags"]["pass"]:
                best[ns] = K
                break
    if best:
        ns = min(best, key=lambda n: cells[(n, best[n])]["W"])
        return (ns, best[ns]), True
    return min(cells, key=lambda k: cells[k]["W"]), False


def scan_csv(cells, path, E):
    cols = ["n_s", "K", "z_ho10", "D_ho10", "z_ho4", "D_ho4", "z_hod", "D_hod", "max_r_over_sigma", "D_max_r", "chi2_per_dof", "Delta_inf_minus_ladder",
            "Delta_inf_over_E", "formal_sigma_Delta_inf", "Delta_3", "abs_miss_ho10", "r_ho10_over_sigma", "precision_valid", "a", "b", "c", "d", "e", "PASS", "W"]
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(cols)
        for (ns, K), c in cells.items():
            s, fl = c["st"], c["flags"]
            w.writerow([ns, K, f"{s['z_ho10']:.4g}", s["D_ho10"], f"{s['z_ho4']:.4g}", s["D_ho4"], f"{s['z_hod']:.4g}", s["D_hod"], f"{s['max_r']:.4g}",
                        s["D_max_r"], f"{s['chi2dof']:.4g}", f"{s['ddinf']:.4g}", f"{s['ddinf'] / E:.4g}", f"{s['formal_dinf']:.4g}",
                        s["d3"].mid().str(15, radius=False), f"{s['abs_miss_ho10']:.4g}", f"{s['r_ho10']:.4g}", int(c["valid"])] + [int(fl[k]) for k in "abcde"] + [int(fl["pass"]), f"{c['W']:.4g}"])


# ----------------------------------------------------------------------------------------------------------------- value at a D
def cheb_at_double(D, ns, K, bits):
    ctx.prec = bits
    n = D - 2
    u = (2 * n - (1 + arb(ns))) / (1 - arb(ns))
    x = 2 * (u - (u * u - 1).sqrt()) - 1
    T = [arb(1), x]
    for _ in range(K - 1):
        T.append(2 * x * T[-1] - T[-2])
    return T[:K + 1]


def formula_at(c, ns, K, D, bits):
    T = cheb_at_double(D, ns, K, bits)
    ctx.prec = bits
    return sum((ck * t for ck, t in zip(c, T)), arb(0))


def sd_at(cell, D):
    """sqrt(t^T N^-1 t) of the final fit at D (a formal 1 sigma under the rows' sigmas)"""
    T = cheb_at_double(D, cell.ns, cell.K, cell.bits)
    return SC.sd_fit(cell.sf, cell.sf.N.inv(), T)


# ----------------------------------------------------------------------------------------------------------------- plants
def plant_F(kind, z):
    one = 1 - z
    if kind == "sqrt":
        return one
    if kind == "exp063":
        return one ** arb("1.26")
    return one * one * one.log()


def plant_values(rows, kind, bits=1024):
    ctx.prec = bits
    out = []
    for r in rows:
        z = R.zeta(r, -18.2)
        out.append(arb("1.64389") + arb("0.8") * z * (1 + z / 2) + arb(PLANT_A) * plant_F(kind, z))
    return out


def plant_dinf(kind, bits=1024):
    ctx.prec = bits
    return arb("1.64389") + arb(PLANT_A) * plant_F(kind, arb(0))


def noisy(rows, y, seed):
    rng = np.random.default_rng(seed)
    g = rng.standard_normal(len(rows))
    ctx.prec = 1024
    return [y[i] + arb(float(g[i] * rows[i].sigma)) for i in range(len(rows))]


def plant_run(rows, kind, K, log=print, bits=1024):
    """one plant at one K: per seed the rules, and the mutation controls on seed 1; returns the CSV rows"""
    ctx.prec = bits
    _, E = ladder()
    y0 = plant_values(rows, kind, bits)
    base = Cell(rows, -18.2, K, bits, y0)
    sj, _ = base.sf.formal()
    pd = plant_dinf(kind, bits)
    c0 = base.cf
    out, nheld = [], 0
    for seed in PLANT_SEEDS:
        y = noisy(rows, y0, seed)
        c = Cell(rows, -18.2, K, bits, y, like=base)
        st = c.stats(pd, E)
        fl, _ = rules(st, E, True)
        fl["e"] = st["max_r"] <= PLANT_BAR_E
        coef = max(abs(float(c.cf[j] - c0[j])) / sj[j] for j in range(K + 1))
        fl["f"] = coef <= 4.5
        held = fl["a"] and fl["b"] and fl["c"] and fl["d"] and fl["e"] and fl["f"]
        nheld += held
        out.append(dict(plant=kind, K=K, seed=seed, z_ho10=st["z_ho10"], z_ho4=st["z_ho4"], z_hod=st["z_hod"], max_r=st["max_r"], ddinf_over_E=st["ddinf"] / E,
                        coef_max_sigma=coef, held=int(held), mutation="", fired=""))
        if seed == 1:
            for j in sorted({1, K // 2, K}):
                fired = ["coef"]                              # by construction: the move is 10 formal sigma
                ctx.prec = bits
                cm, ctm = list(c.cf), list(c.ct)
                cm[j] = cm[j] + 10 * arb(sj[j])
                ctm[j] = ctm[j] + 10 * arb(sj[j])
                for role, name in (("ho10", "a"), ("ho4", "b"), ("hod", "c")):
                    z, _ = c.z(role, ctm)
                    if np.abs(z).max() > BAR:
                        fired.append(name)
                if abs(float(c.sf.delta_inf(cm) - pd)) > E:
                    fired.append("d")
                if np.abs(c.sf.resid(cm, range(len(rows)), y)).max() > PLANT_BAR_E:
                    fired.append("e")
                out.append(dict(plant=kind, K=K, seed=seed, mutation=f"c_{j} + 10 sigma_j", fired=" ".join(fired), held=0))
    for o in out:
        o["held_in_seeds"] = nheld
    log(f"  plant {kind} K {K}: held in {nheld} of {len(PLANT_SEEDS)} seeds; max z ho10 {max(o['z_ho10'] for o in out if 'z_ho10' in o):.3g}, "
        f"coef {max(o['coef_max_sigma'] for o in out if 'coef_max_sigma' in o):.3g} sigma")
    return out


# ----------------------------------------------------------------------------------------------------------------- exponent
def wls(cols, y, sig, bits=256):
    """weighted least squares by the normal equations in arb; returns (coefficients, chi2)"""
    ctx.prec = bits
    n, m = len(y), len(cols)
    from flint import arb_mat
    W = arb_mat([[cols[j][i] / arb(sig[i]) for i in range(n)] for j in range(m)])
    b = arb_mat([[y[i] / arb(sig[i])] for i in range(n)])
    N = W * W.transpose()
    c = N.solve(W * b)
    res = W.transpose() * c - b
    chi2 = float(sum((res[i, 0] * res[i, 0] for i in range(n)), arb(0)))
    return [c[j, 0] for j in range(m)], chi2


def exponent_profile(rows, y, J, grid, bits=256, dmax=LOW_END):
    sub = [i for i, r in enumerate(rows) if r.D < dmax]
    ctx.prec = bits
    xs = [(arb(rows[i].D) - 3) / arb("0.03") for i in sub]
    ys = [y[i] for i in sub]
    sg = [rows[i].sigma for i in sub]
    prof = []
    for beta in grid:
        b = arb(str(beta))
        cols = [[x ** j for x in xs] for j in range(J + 1)] + [[(x.log() * b).exp() * x ** j for x in xs] for j in range(J + 1)]
        c, chi2 = wls(cols, ys, sg, bits)
        prof.append((beta, chi2, float(c[0])))
    return prof, len(sub), 2 * J + 2


def profile_summary(prof, n, npar):
    b0, chi0 = min(((b, c) for b, c, _ in prof), key=lambda t: t[1])
    inside = [b for b, c, _ in prof if c - chi0 <= 1]
    half = next(c for b, c, _ in prof if abs(b - 0.5) < 1e-9)
    return dict(beta=b0, lo=min(inside), hi=max(inside), chi2=chi0, dof=n - npar, dchi_half=half - chi0, a0=next(a for b, c, a in prof if b == b0))


# ----------------------------------------------------------------------------------------------------------------- steps
def step0(mutate=""):
    """P's stored coefficients from its rows; returns (rows, ok)"""
    ctx.prec = 256
    R.set_roles = lambda rows: None
    old_dex = R.dexact
    R.dexact = lambda r: SC.d_decimal(r.Ds)       # P's reader (the decimal of every string)
    rows = R.load_rows(P_COMMIT, os.path.join(raw_dir(), TILTED_A7))
    for r in rows:
        r.role = "fit"
    T = R.basis(rows, -18.2, 56, 256)
    st = R.System(rows, T, range(len(rows)), 56, 256)
    c = st.solve()
    J = json.load(open(P_FILE))
    cs = [x.mid().str(50, radius=False) for x in c]
    if mutate == "coef":
        cs[0] = (arb(cs[0]) + arb("1e-30")).mid().str(50, radius=False)
    same = sum(a == b for a, b in zip(cs, J["c"]))
    print(f"step 0: P's {len(rows)} rows refitted at K 56: {same} of {len(cs)} coefficient strings equal the stored ones; "
          f"Delta_inf {st.delta_inf(c).mid().str(25, radius=False)} against {J['Delta_inf']}")
    R.dexact = old_dex
    return rows, c, same == len(cs)


def raw_dir():
    return os.path.abspath(arg("--raw", os.path.join(HERE, "..", "..", "choptuik-large-d-raw")))


def step_reader(path):
    """P's rows refitted at K 56 with D read as P's reader took it (the decimal of every string) and as the solves read it"""
    rows, c_p, ok = step0(arg("--mutate", ""))
    if not ok:
        print("step 0 FAILED: nothing else is run")
        sys.exit(1)
    ctx.prec = 256
    readers = {"P": lambda r: SC.d_decimal(r.Ds),
               "solves": lambda r: SC.d_decimal(r.Ds) if r.group == "direct" else arb(r.D)}
    res = {}
    for name, rd in readers.items():
        R.dexact = rd
        st = R.System(rows, R.basis(rows, -18.2, 56, 256), range(len(rows)), 56, 256)
        c = st.solve()
        res[name] = (c, st, st.resid(c, range(len(rows))))
    (c0, s0, r0), (c1, s1, r1) = res["P"], res["solves"]
    ctx.prec = 256
    d3 = lambda c: sum(c, arb(0))  # noqa: E731
    out = dict(rows=len(rows), dinf_P_reader=s0.delta_inf(c0).mid().str(25, radius=False), dinf_solves_reader=s1.delta_inf(c1).mid().str(25, radius=False),
               shift_dinf=float(s1.delta_inf(c1) - s0.delta_inf(c0)), d3_P_reader=d3(c0).mid().str(15, radius=False),
               d3_solves_reader=d3(c1).mid().str(15, radius=False), shift_d3=float(d3(c1) - d3(c0)),
               max_r_P_reader=float(np.abs(r0).max()), max_r_solves_reader=float(np.abs(r1).max()),
               chi2_P_reader=float(np.sum(r0 ** 2) / (len(rows) - 57)), chi2_solves_reader=float(np.sum(r1 ** 2) / (len(rows) - 57)),
               max_dc_over_formal_sigma_j=max(abs(float(c1[j] - c0[j])) / s0.formal()[0][j] for j in range(57)))
    shifts = sorted(((float(abs(s0.value(c0, i) - s1.value(c1, i))) / r.sigma, r.D, r.group) for i, r in enumerate(rows)), reverse=True)
    out.update(max_refit_value_shift_over_sigma=shifts[0][0], at_D=shifts[0][1], at_group=shifts[0][2],
               rows_refit_shifted_over_1_sigma=sum(1 for s in shifts if s[0] > 1), rows_refit_shifted_over_0_1_sigma=sum(1 for s in shifts if s[0] > 0.1))
    Jc = [arb(x) for x in json.load(open(P_FILE))["c"]]
    rn = s1.resid(Jc, range(len(rows)))                       # the stored P, with the solves' reader (s1's basis)
    out.update(stored_P_solves_reader_max_r=float(np.abs(rn).max()), stored_P_solves_reader_rows_over_3_5=int(np.sum(np.abs(rn) > BAR)),
               stored_P_solves_reader_rows_over_1_sigma=int(np.sum(np.abs(rn) > 1)))
    new, _ = new_low_rows(raw_dir())
    low = [r for r in new if r.D < LOW_END]
    diff = [float(abs(formula_at(c1, -18.2, 56, arb(r.D), 256) - formula_at(c0, -18.2, 56, arb(r.D), 256))) for r in low]
    miss = [float(abs(formula_at(c0, -18.2, 56, arb(r.D), 256) - r.y)) for r in low]
    out.update(new_low_rows=len(low), max_change_of_refit_at_new_low_rows=max(diff), min_miss_of_P_refit_at_new_low_rows=min(miss),
               max_change_over_miss=max(d / m for d, m in zip(diff, miss)))
    R.dexact = dexact
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["quantity", "value"])
        for k, v in out.items():
            w.writerow([k, f"{v:.6g}" if isinstance(v, float) else v])
    for k, v in out.items():
        print(f"  {k}: {v}")
    return out


def good_cells(cells):
    """the cells whose final fit holds every row and whose held-out z rules (a), (b), (c) pass, at a valid precision"""
    return [k for k, c in cells.items() if c["flags"]["a"] and c["flags"]["b"] and c["flags"]["c"] and c["flags"]["e"] and c["valid"]]


def with_sigma(rows, scale):
    """copies of the rows with the sigma of each class multiplied by scale[class]"""
    import copy
    out = []
    for r in rows:
        q = copy.copy(r)
        q.sigma = r.sigma * scale.get(r.group, 1.0)
        out.append(q)
    return out


def final_stage(rows, cells, sel, passed, dref, E):
    ns, K = sel
    cell = cells[sel]["cell"]
    st = cells[sel]["st"]
    ctx.prec = 1024
    c = cell.cf
    out = f"formula_cut_lowD_ns{ns:g}_K{K}.json"
    J = dict(form="Delta(D) = sum_k c_k T_k(2 zeta - 1); zeta = u - sqrt(u^2 - 1); u = (2 (D - 2) - (1 + n_s)) / (1 - n_s)", n_s=ns,
             n_s_exact=str(Decimal(ns)), D_cut=[ns + 2, 3.0], K=K, bits=1024, c=[x.mid().str(50, radius=False) for x in c],
             Delta_inf=st["dinf"].mid().str(25, radius=False), Delta_3=st["d3"].mid().str(15, radius=False), formal_sigma_Delta_inf=st["formal_dinf"],
             rows=len(rows), max_abs_residual_over_sigma=st["max_r"], chi2_per_dof=st["chi2dof"], data_commit=DATA_COMMIT, passed_all_rules=passed,
             Delta_inf_minus_ladder=st["ddinf"], ladder_E=E, produced_by="hp/formula_cut_lowD.py (python-flint, 1024 bits)",
             command="cd hp && python3 formula_cut_lowD.py all --raw RAW")
    json.dump(J, open(os.path.join(DATA, out), "w"), indent=1)
    write_rows(rows, cell)
    print(f"final fit n_s {ns:g} K {K}: {len(rows)} rows, max |r|/sigma {st['max_r']:.3g} at D {st['D_max_r']:g}, chi2/dof {st['chi2dof']:.3g}, "
          f"Delta_inf - ladder {st['ddinf']:.3g} ({st['ddinf'] / E:.3g} E), Delta(3) {J['Delta_3']}; written {out}")
    print("  largest |r|/sigma by class: " + ", ".join(f"{g} {v:.3g}" for g, v in st["by_class"].items()) + f"; ho10: |miss| {st['abs_miss_ho10']:.3g}, |r|/sigma {st['r_ho10']:.3g}")
    # sensitivity of the selected cell to the sigmas
    for name, scale in (("tilt_law x 1/3", {"tilt_law": 1 / 3}), ("tilt_law x 3", {"tilt_law": 3.0}), ("stretched x 3", {"str_e320": 3.0, "str_M384": 3.0})):
        q = Cell(with_sigma(rows, scale), ns, K, 1024)
        s2 = q.stats(dref, E)
        print(f"  sigma sensitivity {name}: z ho10 {s2['z_ho10']:.3g}, ho4 {s2['z_ho4']:.3g}, hod {s2['z_hod']:.3g}, max|r| {s2['max_r']:.3g}, "
              f"Delta_inf - ladder {s2['ddinf'] / E:.3g} E, Delta(3) {s2['d3'].mid().str(10, radius=False)}")
    # real-data mutation: c_j + 10 sigma_j in the held-out fit
    sj, _ = cell.st.formal()
    for j in sorted({1, K // 2, K}):
        ctm = list(cell.ct)
        ctx.prec = 1024
        ctm[j] = ctm[j] + 10 * arb(sj[j])
        fired = [n for role, n in (("ho10", "a"), ("ho4", "b"), ("hod", "c")) if np.abs(cell.z(role, ctm)[0]).max() > BAR]
        print(f"  real mutation c_{j} + 10 sigma_j fires rules {' '.join(fired) or 'none'}")
    return J


def spread_report(cells, good, passing):
    d3 = {k: float(cells[k]["st"]["d3"]) for k in cells}
    dinf = {k: float(cells[k]["st"]["dinf"] - cells[k]["cell"].sf.delta_inf(cells[k]["cell"].cf)) for k in cells}
    for name, ks in (("every cell", list(cells)), ("cells holding every row and the held-out z rules", good), ("cells passing every rule", passing)):
        if ks:
            v = [d3[k] for k in ks]
            print(f"  Delta(3) over {name} ({len(ks)}): {min(v):.6g} to {max(v):.6g}")
        else:
            print(f"  Delta(3) over {name}: no cell")


def predict_stage(cells, sel, good, path, passing):
    ns0, K0 = sel
    ks = good if good else [sel]
    Ds = [PRED_D0 - PRED_STEP * k for k in range(PRED_N)]
    P = json.load(open(P_FILE))
    Pc = [arb(x) for x in P["c"]]
    sdc = cells[sel]["cell"]
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["k", "D", "pred_selected", "pred_min_cells", "pred_max_cells", "spread_cells", "spread_K_at_selected_ns", "sd_fit_formal", "pred_P_form",
                    "n_cells", "selected_n_s", "selected_K", "what"])
        for k, Dfr in enumerate(Ds):
            D = frac_arb(Dfr)
            Dd = arb(float(Dfr))                       # the walk solves at the double of D
            v = {key: formula_at(cells[key]["cell"].cf, key[0], key[1], Dd, 1024) for key in set(ks) | {sel}}
            vals = [float(x - v[sel]) for key, x in v.items() if key in ks]
            vk = [float(x - v[sel]) for key, x in v.items() if key[0] == ns0 and key in ks]
            sd = sd_at(sdc, Dd)
            w.writerow([k, f"{Dfr.numerator / Dfr.denominator:.10f}", v[sel].mid().str(15, radius=False), f"{float(v[sel]) + min(vals):.10f}",
                        f"{float(v[sel]) + max(vals):.10f}", f"{max(vals) - min(vals):.4g}", f"{(max(vk) - min(vk)) if vk else 0:.4g}", f"{sd:.4g}",
                        formula_at(Pc, -18.2, 56, Dd, 1024).mid().str(15, radius=False), len(ks), ns0, K0,
                        "Delta at the double of D: the selected fit; cells = every fit holding every row and the held-out z rules (a spread over fit "
                        "choices); sd_fit = the selected fit's formal 1 sigma under the rows' sigmas. Not a bound."])
    print(f"predictions written to {os.path.relpath(path, HERE)} ({PRED_N} rows, {len(ks)} cells in the spread)")
    cpath = os.path.join(DATA, "formula_cut_lowD_curves.csv")
    with open(cpath, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["fit", "D", "Delta"])
        for j in range(0, 60):
            Dd = arb(3) + arb(j) * arb("0.00025")
            for key in [sel] + [k for k in ks if k != sel]:
                w.writerow([f"n_s {key[0]:g} K {key[1]}", f"{3 + j * 0.00025:.5f}", formula_at(cells[key]["cell"].cf, key[0], key[1], Dd, 1024).mid().str(12, radius=False)])
            w.writerow(["P", f"{3 + j * 0.00025:.5f}", formula_at(Pc, -18.2, 56, Dd, 1024).mid().str(12, radius=False)])
    print(f"curves written to {os.path.relpath(cpath, HERE)}")


def retro_stage(rows, cells, good, sel, path, ms=(10, 20, 30, 40)):
    """retrodiction: the m lowest rows left out (every other row fitted), predicted by every good cell; the selected cell's miss against
    the spread over cells and its predictive sd, per row, by distance below the lowest fitted D"""
    import copy
    srt = sorted(range(len(rows)), key=lambda i: rows[i].D)
    out = []
    for m in ms:
        held = set(srt[:m])
        rr = []
        for i, r in enumerate(rows):
            q = copy.copy(r)
            q.role = "ho10" if i in held else "fit"
            rr.append(q)
        Dlow = min(q.D for q in rr if q.role == "fit")
        ix = idx(rr, ("ho10",))
        vals = {}
        for key in good:
            c = Cell(rr, key[0], key[1], 1024)
            if c.ct is None:
                continue
            vals[key] = (c, [c.st.value(c.ct, i) for i in ix])
        if sel not in vals:
            continue
        c0, v0 = vals[sel]
        pv = c0.st.pred_var(ix)
        for j, i in enumerate(ix):
            others = [float(v[1][j] - v0[j]) for v in vals.values()]
            miss = float(v0[j] - rr[i].y)
            sp = max(others) - min(others)
            sd = rr[i].sigma * math.sqrt(1 + pv[j])
            out.append(dict(m=m, D=rr[i].D, distance=Dlow - rr[i].D, miss_selected=miss, spread_cells=sp, n_cells=len(vals),
                            sigma_pred_selected=sd, z=miss / sd, miss_over_spread=abs(miss) / sp if sp else float("nan")))
        sub = [o for o in out if o["m"] == m]
        print(f"  retro m {m}: lowest fitted D {Dlow:g}, held-out D {min(o['D'] for o in sub):g} to {max(o['D'] for o in sub):g}; max |miss| {max(abs(o['miss_selected']) for o in sub):.3g}, "
              f"max spread over {len(vals)} cells {max(o['spread_cells'] for o in sub):.3g}, max |z| {max(abs(o['z']) for o in sub):.3g}, "
              f"max |miss| / spread {max(o['miss_over_spread'] for o in sub if o['spread_cells']):.3g}")
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]), lineterminator="\n")
        w.writeheader()
        for o in out:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in o.items()})
    return out


def plants_stage(rows, path):
    allr = []
    for kind in PLANTS:
        for K in KS:
            allr += plant_run(rows, kind, K)
    cols = ["plant", "K", "seed", "z_ho10", "z_ho4", "z_hod", "max_r", "ddinf_over_E", "coef_max_sigma", "held", "held_in_seeds", "mutation", "fired"]
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        for o in allr:
            w.writerow({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in o.items() if k in cols})
    for kind in PLANTS:
        held = {K: next(o["held_in_seeds"] for o in allr if o["plant"] == kind and o["K"] == K) for K in KS}
        print(f"plant {kind}: seeds held per K: {held}")
        mut = [o for o in allr if o["plant"] == kind and o["mutation"]]
        print(f"  mutations: {len(mut)}, all fire the coefficient rule: {all('coef' in o['fired'] for o in mut)}; also fire a-c: "
              f"{sum(1 for o in mut if set(o['fired']) & set('abc'))}")
    return allr


def exponent_stage(rows, path, final_cell=None, log=print):
    grid = [round(0.05 + 0.005 * i, 3) for i in range(181)]
    out = []
    ctx.prec = 1024
    sets = [("real", [r.y for r in rows])]
    for kind in PLANTS:
        sets.append((f"plant {kind}", noisy(rows, plant_values(rows, kind), 1)))
    for name, y in sets:
        for dmax in (LOW_END, 3.0145, 3.0095):         # the registered range, then two narrower ones (Amendment 3: added after the first run)
            for J in (2, 3, 4):
                prof, n, npar = exponent_profile(rows, y, J, grid, dmax=dmax)
                if n <= npar + 3:
                    continue
                sm = profile_summary(prof, n, npar)
                out.append(dict(data=name, D_below=dmax, J=J, rows=n, params=npar, beta_best=sm["beta"], beta_lo=sm["lo"], beta_hi=sm["hi"], chi2=sm["chi2"],
                                dof=sm["dof"], dchi2_at_half=sm["dchi_half"], Delta3_local=sm["a0"]))
                log(f"  exponent {name} D < {dmax} J {J}: beta {sm['beta']:.3f} [{sm['lo']:.3f}, {sm['hi']:.3f}], chi2 {sm['chi2']:.4g} for {sm['dof']} dof, "
                    f"chi2(1/2) - min {sm['dchi_half']:.4g}, Delta(3) {sm['a0']:.6f}")
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]), lineterminator="\n")
        w.writeheader()
        for o in out:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in o.items()})
    return out


def formula_exponent(cell):
    """the selected formula's own d ln(Delta - Delta(3)) / d ln(D - 3) at D - 3 = 1e-3, 1e-5, 1e-7 (1/2 by its construction)"""
    d3 = sum(cell.cf, arb(0))
    out = []
    for e in (3, 5, 7):
        x = arb(10) ** (-e)
        v1 = formula_at(cell.cf, cell.ns, cell.K, 3 + x, 1024) - d3
        v2 = formula_at(cell.cf, cell.ns, cell.K, 3 + 2 * x, 1024) - d3
        out.append(float((v2 / v1).log() / arb(2).log()))
    return out


def main():
    cmd = next((a for a in sys.argv[1:] if not a.startswith("-") and a != arg("--raw") and a != arg("--mutate")), "all")
    mutate = arg("--mutate", "")
    if cmd == "step0":
        _, _, ok = step0(mutate)
        sys.exit(0 if ok else 1)
    if cmd == "reader":
        step_reader(os.path.join(DATA, "formula_cut_lowD_reader.csv"))
        return
    raw = raw_dir()
    rows, calib = build_rows(raw)
    print(f"rows: {len(rows)}; " + ", ".join(f"{g} {sum(1 for r in rows if r.group == g)}" for g in
                                              ("dd", "direct", "tilt_a7", "tilt_dM", "floor", "tilt_law", "str_e320", "str_M384")))
    print("roles: " + ", ".join(f"{k} {sum(1 for r in rows if r.role == k)}" for k in ("fit", "ho10", "ho4", "hod")))
    print("calibration of the M law against the stretched M 384 rows (tilted M 320 - stretched M 384) / s: " + ", ".join(f"D {d}: {v:.2f}" for d, v in calib))
    if cmd == "rows":
        write_rows(rows)
        return
    if cmd == "plants":
        plants_stage(rows, os.path.join(DATA, "formula_cut_lowD_plants.csv"))
        return
    if cmd == "exponent":
        exponent_stage(rows, os.path.join(DATA, "formula_cut_lowD_exponent.csv"))
        return
    if mutate == "row20":
        ns_c, K_c = (float(x) for x in arg("--cell", "-14,64").split(","))
        r = next(r for r in sorted(rows, key=lambda r: r.D) if r.role == "ho10")
        ctx.prec = 256
        r.y = r.y + 20 * arb(r.sigma)
        dref, E = ladder()
        st = Cell(rows, ns_c, int(K_c), 1024).stats(dref, E)
        print(f"control row20: the lowest held-out row moved by 20 sigma: z ho10 {st['z_ho10']:.3g} at n_s {ns_c:g} K {int(K_c)}; rule (a) {'holds' if st['z_ho10'] <= BAR else 'fails'} "
              "(must fail)")
        sys.exit(1 if st["z_ho10"] > BAR else 0)
    print("scan:")
    cells, dref, E = scan(rows, NSS + NSS_EXT)
    scan_csv(cells, os.path.join(DATA, "formula_cut_lowD_scan.csv"), E)
    reg = {k: c for k, c in cells.items() if k[0] in NSS}
    sel, passed = choose(reg, NSS)
    sel_x, passed_x = choose(cells, NSS + NSS_EXT)
    good = good_cells(cells)
    passing = [k for k, c in cells.items() if c["flags"]["pass"]]
    print(f"selected on the registered grid (n_s, K) = {sel}, passed {passed}, W {cells[sel]['W']:.3g}")
    print(f"selected on the extended grid (n_s, K) = {sel_x}, passed {passed_x}, W {cells[sel_x]['W']:.3g}")
    print(f"passing cells {passing}; cells holding every row and the held-out z rules: {len(good)}")
    if cmd == "scan":
        return
    final_stage(rows, cells, sel, passed, dref, E)
    spread_report(cells, good, passing)
    print("formula's own exponent at D = 3 (d ln(Delta - Delta(3))/d ln(D - 3), at D - 3 = 1e-3, 1e-5, 1e-7):", [f"{x:.6f}" for x in formula_exponent(cells[sel]["cell"])])
    predict_stage(cells, sel, good, os.path.join(DATA, "formula_cut_lowD_predict.csv"), passing)
    retro_stage(rows, cells, good, sel, os.path.join(DATA, "formula_cut_lowD_retro.csv"))
    if cmd == "all":
        plants_stage(rows, os.path.join(DATA, "formula_cut_lowD_plants.csv"))
        exponent_stage(rows, os.path.join(DATA, "formula_cut_lowD_exponent.csv"))


if __name__ == "__main__":
    main()
