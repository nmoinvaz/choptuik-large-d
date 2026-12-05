#!/usr/bin/env python3
"""Refit of the cut formula (hp/formula_cut_fit.py) over D 3.03 to 5e4: the dd and lowD points, the full direct solves and the
tilted-chart points below the sonic closing, as one Chebyshev series in zeta (zeta, u, n_s as there; Delta_inf = sum (-1)^k c_k).

Rows (data pinned by --data-commit): the points of formula_cut_fit.points() and dropped() on the tables at that commit; the kind
`direct` rows of delta_all.csv with sigma = max(err, --floor); the tilted rows of a CSV (D, Delta, sigma) written by the step-1 script of
the task folder. Seven direct rows (EXCLUDED) are in no fit. HELD_T (the four lowest tilted D) and HELD_D_EXPECTED (nine direct rows
from D 263 to 20000) are left out of a held-out fit and in the final one; D 1414 is fitted and in no held-out set; --drop-below D leaves the
direct rows under D out of both fits. Weighted least squares by the normal equations in python-flint at --bits (default 256), solved on
midpoints, as formula_cut_fit.py; hp/data/formula_cut.json is not touched. The fit's n_s is the double nearest --ns, and the JSON's
n_s_exact is its exact value: evaluate the formula with that, not with the decimal (they differ by 7e-16, which moves Delta by 1e-19 at D 2828).
Each row's D is the exact decimal of its table string (D_READER exact, the default), as the solves and the ladder band are made at it; the
float reader of the first run (D_READER=float in the environment) is kept as the mutation that reproduces that run.

    cd hp && python3 formula_cut_refit.py --tilted TILTED_POINTS.csv [--ns -18.2] [--K 32] [--bits 256] [--data-commit fae52d9b]
        [--floor 1e-25] [--drop-below 0] [--out data/formula_cut_refit_ns-18.2.json]
prints the held-out fit's predictive z (r / (sigma sqrt(1 + v)), v = w^T N^-1 w) and the final fit's residuals, and writes the final fit
(all rows but the exclusions) to --out. The scan, the plants and the controls are in the task folder's scripts (raw I1206-dh170).
"""
import csv
import json
import os
import subprocess
import sys
from decimal import Decimal

import numpy as np
from flint import acb, arb, arb_mat, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv, sys.argv = sys.argv, sys.argv[:1]          # formula_cut_fit reads its options from sys.argv at import
import formula_cut_fit as F                       # noqa: E402
sys.argv = _argv

EXCLUDED = (250.0, 253.06821491606533, 255.05502977642467, 256.5686101485725, 258.06797467813294, 259.0, 259.89943950473935)
HELD_D_EXPECTED = (263.0, 300.0, 432.0, 747.0, 1291.0, 2231.0, 4000.0, 6666.0, 20000.0)
VACUOUS_D = 1414.0
MAXS = 3.5
D_READER = os.environ.get("D_READER", "exact")
assert D_READER in ("exact", "float"), f"D_READER is {D_READER!r}: exact or float"


class Row:
    """D is the float used to find roles and to print; Ds the table's decimal string, which the basis and the plants read"""

    def __init__(self, D, Ds, y, sigma, group, tag=""):
        assert isinstance(Ds, str) and float(Ds) == D, f"D string {Ds!r} is not the string of {D!r}"
        self.D, self.Ds, self.y, self.sigma, self.group, self.tag, self.role = D, Ds, y, sigma, group, tag, "fit"

    def __repr__(self):
        return f"Row({self.D}, {self.group}, {self.role}, {self.sigma:.2e})"


def ladder():
    J = json.load(open(os.path.join(HERE, "data", "ladder_fit_real22.json")))
    assert J["ok"] is True
    return J["Delta_inf"], J["E"]


def load_rows(commit, tilted_csv, floor=1e-25):
    """all rows with their roles set (fit, Ht, Hd, excl)"""
    ctx.prec = 256
    F.DATA = os.path.join(F.tables_at(commit), "data")
    pts, drop = F.points(), set(F.dropped())
    rows = [Row(d, repr(d), arb(pts[d][0]) + arb(pts[d][1]), pts[d][2], "dd", pts[d][3]) for d in sorted(pts) if d not in drop]
    blob = subprocess.run(["git", "-C", HERE, "show", f"{commit}:hp/data/delta_all.csv"], check=True, capture_output=True, text=True).stdout
    for r in csv.DictReader(blob.splitlines()):
        if r["kind"] == "direct":
            rows.append(Row(float(r["D"]), r["D"], arb(r["Delta"]), max(float(r["err"]), floor), "direct", r["source"]))
    for r in csv.DictReader(open(tilted_csv)):
        rows.append(Row(float(r["D"]), r["D"], arb(r["Delta"]), float(r["sigma"]), "tilted", r["sigma_kind"]))
    set_roles(rows)
    return rows


def set_roles(rows):
    for r in rows:
        if r.group == "direct" and any(abs(r.D - e) < 1e-9 * e for e in EXCLUDED):
            r.role = "excl"
    tilt = sorted((r for r in rows if r.group == "tilted"), key=lambda r: r.D)
    for r in tilt[:4]:
        r.role = "Ht"
    d = sorted((r for r in rows if r.group == "direct" and r.role != "excl" and r.D != VACUOUS_D), key=lambda r: r.D)
    for i, r in enumerate(d):
        if i % 3 == 2:
            r.role = "Hd"
    got = tuple(r.D for r in d if r.role == "Hd")
    assert got == HELD_D_EXPECTED, f"H_d is {got}, criteria.md says {HELD_D_EXPECTED}"
    assert sum(1 for r in rows if r.role == "excl") == len(EXCLUDED)


def dexact(r):
    """the row's D as an arb: the midpoint at 1024 bits of its decimal string (1e-308 from it, the same number at every working precision),
    or with D_READER=float the double nearest to it"""
    if D_READER == "float":
        return arb(r.D)
    p, ctx.prec = ctx.prec, 1024
    x = arb(r.Ds).mid()
    ctx.prec = p
    return x


def zeta(r, ns):
    n = dexact(r) - 2
    u = (2 * n - (1 + arb(ns))) / (1 - arb(ns))
    return u - (u * u - 1).sqrt()


def basis(rows, ns, K, bits):
    """T_0..T_K at 2 zeta - 1 for each row, at `bits`"""
    ctx.prec = bits
    out = []
    for r in rows:
        x, T = 2 * zeta(r, ns) - 1, None
        T = [arb(1), x]
        for _ in range(K - 1):
            T.append(2 * x * T[-1] - T[-2])
        out.append(T[:K + 1])
    return out


RAD_MAX = 1e-30                                 # largest radius of a coefficient whose midpoint is used (they are written to 50 digits)


class System:
    """the weighted normal equations of the rows `use` on the first K + 1 columns of T (the rows' basis), at `bits`. N is formed once;
    solve(y) takes any right-hand side (the rows' own values by default), so noise-free and noisy plants share the matrix"""

    def __init__(self, rows, T, use, K, bits):
        ctx.prec = bits
        self.rows, self.T, self.use, self.K, self.bits = rows, T, list(use), K, bits
        self.W = arb_mat([[t / arb(rows[i].sigma) for t in T[i][:K + 1]] for i in self.use]).transpose()
        N = self.W * self.W.transpose()
        self.N = arb_mat([[arb(N[i, j].mid()) for j in range(K + 1)] for i in range(K + 1)])

    def solve(self, y=None):
        """the coefficients (a list of arb) for the values y (indexed like rows); self.certified is False when the ball solve raised"""
        ctx.prec = self.bits
        y = y if y is not None else [r.y for r in self.rows]
        b = arb_mat([[y[i] / arb(self.rows[i].sigma)] for i in self.use])
        g = self.W * b
        gm = arb_mat([[arb(g[i, 0].mid())] for i in range(self.K + 1)])
        self.certified = True
        rad = lambda m: max(float(m[i, 0].rad()) for i in range(self.K + 1))  # noqa: E731
        try:
            c = self.N.solve(gm)
            if rad(c) > RAD_MAX:                # flint's default picks lu at some precisions (512 bits), whose ball loses every digit
                c = self.N.solve(gm, algorithm="precond")
        except ZeroDivisionError:               # the ball LU cannot certify at these bits: the midpoints of the plain LU, checked against 1024
            self.certified = False
            c = self.N.solve(gm, algorithm="approx")
        if self.certified and rad(c) > RAD_MAX:
            raise ValueError(f"the ball solve at {self.bits} bits has radius {rad(c):.3g} > {RAD_MAX:g}; its midpoint is no fit")
        return [arb(c[i, 0].mid()) for i in range(self.K + 1)]

    def value(self, c, i):
        ctx.prec = self.bits
        return sum((ck * t for ck, t in zip(c, self.T[i])), arb(0))

    def resid(self, c, idx, y=None):
        """(formula - value) / sigma, as float, for the row indices idx"""
        ctx.prec = self.bits
        y = y if y is not None else [r.y for r in self.rows]
        return np.array([float((self.value(c, i) - y[i]) / arb(self.rows[i].sigma)) for i in idx])

    def absres(self, c, idx, y=None):
        ctx.prec = self.bits
        y = y if y is not None else [r.y for r in self.rows]
        return np.array([float(self.value(c, i) - y[i]) for i in idx])

    def pred_var(self, idx):
        """v_i = w_i^T N^-1 w_i, w_i = T_i / sigma_i: a left-out row's residual has variance sigma_i^2 (1 + v_i)"""
        ctx.prec = self.bits
        Ni = self.N.inv()
        out = []
        for i in idx:
            w = [t / arb(self.rows[i].sigma) for t in self.T[i][:self.K + 1]]
            out.append(float(sum((w[a] * Ni[a, b].mid() * w[b] for a in range(self.K + 1) for b in range(self.K + 1)), arb(0))))
        return np.array(out)

    def delta_inf(self, c):
        ctx.prec = self.bits
        return sum((ck * (1 if k % 2 == 0 else -1) for k, ck in enumerate(c)), arb(0))

    def formal(self):
        """(sigma_j, sigma of Delta_inf): square roots of the diagonal of N^-1 and of a^T N^-1 a, a_k = (-1)^k; a formal 1-sigma under
        the rows' sigmas"""
        ctx.prec = self.bits
        Ni = self.N.inv()
        sj = [float(abs(Ni[j, j].mid()).sqrt()) for j in range(self.K + 1)]
        a = [1 if k % 2 == 0 else -1 for k in range(self.K + 1)]
        q = sum((a[i] * a[j] * Ni[i, j].mid() for i in range(self.K + 1) for j in range(self.K + 1)), arb(0))
        return sj, float(abs(q).sqrt())


def indices(rows, roles):
    return [i for i, r in enumerate(rows) if r.role in roles]


def main():
    arg = lambda k, d: sys.argv[sys.argv.index(k) + 1] if k in sys.argv else d  # noqa: E731
    ns, K, bits = float(arg("--ns", -18.2)), int(arg("--K", 32)), int(arg("--bits", 256))
    commit, tilted = arg("--data-commit", "fae52d9b"), arg("--tilted", None)
    out = arg("--out", os.path.join(HERE, "data", f"formula_cut_refit_ns{ns:g}.json"))
    if tilted is None:
        sys.exit("--tilted FILE (tilted_points.csv of the task folder) is required")
    rows = load_rows(commit, tilted, float(arg("--floor", 1e-25)))
    drop = float(arg("--drop-below", 0))
    for r in rows:
        if r.group == "direct" and r.D < drop:      # left out of the fit and of the held-out sets; the fit predicts it
            r.role = "drop"
    T = basis(rows, ns, K, bits)
    di, E = ladder()
    st = System(rows, T, indices(rows, ("fit",)), K, bits)
    use = indices(rows, ("fit", "Ht", "Hd"))
    sf = System(rows, T, use, K, bits)
    ct, cf = st.solve(), sf.solve()
    if not (st.certified and sf.certified):
        print(f"warning: the ball solve was not certified at {bits} bits for K {K}; compare with --bits 1024")
    ctx.prec = bits
    for name, sy, c in (("held-out fit", st, ct), ("final fit", sf, cf)):
        print(f"{name}: Delta_inf - ladder = {float(sy.delta_inf(c) - arb(di)):.3e} (E {E:.3e})")
    for role in ("Ht", "Hd"):
        idx = indices(rows, (role,))
        r_ho = st.resid(ct, idx)
        z = r_ho / np.sqrt(1 + st.pred_var(idx))
        print(f"{role}: max |z| {np.abs(z).max():.2f} at D {rows[idx[int(np.abs(z).argmax())]].D:g}, max |r|/sigma {np.abs(r_ho).max():.3g} "
              f"over {len(idx)} rows (bar {MAXS} on z)")
    r = sf.resid(cf, use)
    sj, sinf = sf.formal()
    ctx.prec = bits
    dinf, d3 = sf.delta_inf(cf), sum(cf, arb(0))
    res = dict(d_reader=D_READER, form="Delta(D) = sum_k c_k T_k(2 zeta - 1); zeta = u - sqrt(u^2 - 1); u = (2 (D - 2) - (1 + n_s)) / (1 - n_s)",
               n_s=ns, n_s_exact=str(Decimal(ns)), D_cut=[ns + 2, 3.0], K=K, bits=bits, c=[c.mid().str(50, radius=False) for c in cf],
               Delta_inf=dinf.mid().str(25, radius=False), Delta_3=d3.mid().str(15, radius=False),
               formal_sigma_Delta_inf=sinf, rows=len(use),
               rows_by_group={g: sum(1 for i in use if rows[i].group == g) for g in ("dd", "direct", "tilted")},
               excluded_direct_D=list(EXCLUDED), dropped_direct_D=sorted(r_.D for r_ in rows if r_.role == "drop"),
               max_abs_residual_over_sigma=float(np.abs(r).max()),
               chi2_per_dof=float(np.sum(r ** 2) / (len(use) - K - 1)), data_commit=commit,
               produced_by="hp/formula_cut_refit.py (python-flint, %d bits)" % bits,
               command="cd hp && python3 formula_cut_refit.py " + " ".join(sys.argv[1:]))
    json.dump(res, open(out, "w"), indent=1)
    print(f"D reader {D_READER}; K {K}, n_s {ns:g}: {len(use)} rows, max |r|/sigma {res['max_abs_residual_over_sigma']:.2f}, chi2/dof {res['chi2_per_dof']:.3f}; "
          f"Delta_inf {res['Delta_inf']}, Delta(3) {res['Delta_3']}; written {out}")


if __name__ == "__main__":
    main()
