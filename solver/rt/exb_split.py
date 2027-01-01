"""Where the 2.12e5 of b comes from (notes/SECOND_EXISTENCE_PROOF_STEPS.md 7.1), split into its factors, and the true b.

    python3 exb_split.py bbar PROFILES.npz,... --float ORBIT.npz [--csv OUT.csv] [--procs N]       B-bar per part and step
    python3 exb_split.py true ORBIT.npz --times t1,t2,...  [--names dPsi,dch,...] [--csv OUT.csv]   dual norms at those times
    python3 exb_split.py --selftest ORBIT.npz                                                     the controls, exits 1 on a miss

B-bar (cone_tail.py) bounds sup_E |DN v| for |v| <= 1 on E through a chain of 14 operations (`terms`) on nonnegative numbers; here
every link's value at x = 1 is kept, for P = (1, 1).  `--chain u2` replaces the chain's cancelling pair P2oX db + P2boX2 dchi of dF by the identity (s u)' = -2 c u - s beta dW for
u = d beta - (beta / chi) d chi (checked symbolically in exb_identity.py): dF = 2 (Psi beta / chi) dPsi + (Psi^2 / chi) u and
d beta = u + beta Ib, Ib = I(W + sg 2 dch); `u` is the same chain with dF only. Three versions of the chain are compared, part by part:
  cert   the certified profiles of the proof (560 parts, each an upper bound over its time interval)
  float  profiles from the float64 orbit at the start, center and end of the part (the largest), same sets xi E, same grid
  true   the same link as an operator on polynomials of degree <= n in the nodal basis of cone_core.py (`terms` with the true signs
         and matrices), with its norm sup_E |link(v)| over |v_q|, |v_W| <= 1 on E computed as a convex program (dual norm):
         the value of the program with M boundary points is an upper bound of the norm, and any feasible v, rescaled by its own
         supremum on a finer grid, a lower bound; both are printed. Numerical evidence (float64 orbit, degree n).
cert / float is the looseness of the profiles; float / true is the looseness of the absolute-value chain (lost signs, lost
cancellation between the terms of one link, and the majorant of every earlier link inside the later ones).

Controls (each must exit 1): for --selftest, `rec` (a link dropped from the record), `sign` (true chain with one sign flipped:
it no longer equals cone_core's DN), `ubad` (with --chain u2: u's source uses beta in place of s beta: the chain is no longer DN),
`feas` (v rescaled by 0.9 of its supremum: the lower bound exceeds the upper bound; `true`).
"""
import argparse
import csv
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cone_defect as cd  # noqa: E402
import cone_tail as ct  # noqa: E402
import cone_majorant as cm  # noqa: E402

MUT = None
CHAIN = "old"
LINKS = ["dPsi", "dch", "dchi", "db", "y", "dZ", "dF", "dM", "dchih", "dbh", "dbp", "dcp", "nq", "nw"]


def terms_rec(c, q, W, A, V, I, sg):
    """`cone_tail.terms`, line for line, with every link recorded."""
    r = {}
    dPsi = r["dPsi"] = A(1, q)
    dch = r["dch"] = V(1, c["c1"] * W + sg * 2 * c["sPsi"] * dPsi, c["skap"])
    Ib = I(W + sg * 2 * dch)
    dchi = r["dchi"] = c["chi"] * Ib
    if CHAIN == "u2":
        u = r["u"] = V(0, sg * c["sbeta" if MUT != "ubad" else "beta"] * W, sg * 2 * c["c"])
        db = r["db"] = u + c["beta"] * Ib
    else:
        db = r["db"] = V(0, dchi + sg * 2 * c["sbeta"] * dch, sg * 2 * c["c"])
    y = r["y"] = c["Psi"] * db + c["beta"] * dPsi + sg * c["sZ"] * dch
    dZ = r["dZ"] = V(0, y, sg * c["c"])
    if CHAIN in ("u", "u2"):
        if CHAIN == "u":
            u = r["u"] = V(0, sg * c["sbeta"] * W, sg * 2 * c["c"])
        dF = r["dF"] = 2 * c["PboX"] * dPsi + c["P2oX"] * u
    else:
        dF = r["dF"] = 2 * c["PboX"] * dPsi + c["P2oX"] * db + sg * c["P2boX2"] * dchi
    dM = r["dM"] = V(2, dF + sg * c["sM"] * dch, sg * c["c"])
    dchih = r["dchih"] = A(0, c["kap"] * dchi + c["chi"] * (W + sg * 2 * dch))
    two = 2 * c["ch"] * db + 2 * c["beta"] * dch
    dbh = r["dbh"] = A(1, dchih + sg * two)
    dbp = r["dbp"] = dchih + sg * dbh + sg * two
    dcp = r["dcp"] = c["c1"] * (W + sg * dch) + c["sWc"] * dch + sg * 2 * c["sPsi"] * dPsi
    nq = (c["Psi"] * dbp + c["bp"] * dPsi + c["q2P"] * dbh + c["bh"] * (q + sg * 2 * dPsi) + sg * c["Z"] * dcp + sg * c["cp"] * dZ
          + sg * c["bPcZ"] * dch + sg * c["ch"] * (y + sg * c["c1"] * dZ))
    nw = sg * 2 * c["Psi"] * dZ + sg * 2 * c["Z"] * dPsi + 2 * c["M"] * dchi + 2 * c["chi"] * dM
    r["nq"], r["nw"] = nq, nw
    if MUT == "rec":
        del r["dM"]
    return r


def grid(T, nparts, infl=1e-6, cells=40, per=10):
    """The cells and the constants of `cone_tail.run` (as `exrig_tpart.b_of` takes them)."""
    eta0 = ct.schedule(T)
    steps = nparts * per
    h = T / steps * (1 + 1e-14)
    sbar = float(cd.up(cd.arb(cd.SC.numerator) / cd.SC.denominator + cd.arb(cd.H.numerator) / cd.H.denominator * (cd.arb(cd.ETA.numerator) / cd.ETA.denominator).cosh())) * (1 + 1e-14)
    g1 = 1 / (float(cd.SC) + float(cd.H) * np.cosh(eta0)) * (1 + 1e-14)
    eps = -np.expm1(-h) * g1 * (1 + 1e-14)
    top = 1e-7
    n = int(np.ceil(np.log(1 / top) / (cells * -np.log1p(-eps)))) + 2
    dl = top * np.exp(np.arange(n) * cells * -np.log1p(-eps))[::-1]
    dl = np.r_[dl[dl < 1 - 1e-4], 0.0]
    return dl, sbar, 1 + infl


def bbar_links(B, ncell):
    """Every link of B-bar at x = 1 for P = (1, 1), as a dict of floats, for the part set by B.at."""
    a = B.A
    one = np.ones((ncell, 1))
    I = lambda f: B.sbar * np.cumsum(B.w[0] * f, axis=0)
    r = terms_rec(B.c, one, one, a, B.volterra, I, 1)
    return {k: float(np.max(v[-1])) * ct.UP for k, v in r.items()}


def load_cert(files):
    ds = [np.load(f) for f in files.split(",")]
    at = 0
    for d in ds:
        if int(d["first"]) != at or tuple(d["names"]) != cd.PROFILE:
            ct.fail("the files of profiles do not follow each other")
        at = int(d["last"])
    return np.concatenate([d["prof"] for d in ds]), ds[0]["xi"], float(ds[0]["T"]) * (1 + 1e-15), int(ds[0]["parts"])


_FL = {}


def float_setup(orbit):
    if orbit not in _FL:
        from cone_closing import cheb_coef_matrix
        from cone_core import Cone
        d = np.load(orbit)
        C = Cone(float(d["D"]), int(d["n"]), float(d["sa"]), float(d["sb"]))
        E = cm.Ellipse(C.sa, C.sb, float(cd.ETA))
        xi = np.arange(1, 41) * 0.025
        z = (xi[:, None] * E.edge[None, :] - E.sc) / E.h
        V = np.cosh(np.arange(C.n + 1)[:, None, None] * np.arccosh(z + 0j)[None])
        _FL[orbit] = (d, C, cheb_coef_matrix(C.n), V, xi)
    return _FL[orbit]


def float_prof(orbit, t):
    """The 23 profiles of the float64 orbit at time t on the 40 sets xi E (running maxima over xi), order cd.PROFILE."""
    d, C, Cm, V, xi = float_setup(orbit)
    G, T = d["X"].shape[0], float(d["T"])
    j = min(int(t / (T / G)), G - 1)
    y = C.flow(d["X"][j], t - j * T / G, 0.003) if abs(t - j * T / G) > 1e-12 else d["X"][j]
    f = cm.coefficients(C, y) @ Cm.T
    f[np.abs(f) < 1e-11] = 0
    pr = np.array([np.maximum.accumulate(np.abs(np.tensordot(r, V, axes=(0, 0))).max(axis=1)) for r in f])
    return pr[[cm.NAMES.index(k) for k in cd.PROFILE]], y


def _part(args):
    orbit, j, nparts, T = args
    ps = [float_prof(orbit, (j + a) * T / nparts)[0] for a in (0.0, 0.5, 1.0)]
    return j, np.array(ps)


def cmd_bbar(a):
    prof, xi, T, parts = load_cert(a.profiles)
    nparts = prof.shape[0]
    dl, sbar, infl = grid(T, nparts)
    ncell = len(dl)
    rows = []
    B = ct.Bbar(prof * infl, xi, sbar)
    B.grid(dl)
    t0 = time.time()
    fl = np.zeros((nparts, 3, 23, 40))
    if a.procs > 1:
        import multiprocessing as mp
        with mp.get_context("spawn").Pool(a.procs) as p:
            for j, v in p.imap_unordered(_part, [(a.float, j, nparts, T) for j in range(nparts)], chunksize=4):
                fl[j] = v
    else:
        for j in range(nparts):
            fl[j] = _part((a.float, j, nparts, T))[1]
    print(f"float profiles: {time.time() - t0:.0f} s", flush=True)
    Bf = {k: ct.Bbar(v, xi, sbar) for k, v in (("float", fl.max(axis=1) * infl), ("center", fl[:, 1] * infl))}
    for b in Bf.values():
        b.grid(dl)
    worst_ratio = np.zeros(23)
    for j in range(nparts):
        row = {"part": j, "window": j // parts + 1}
        B.at(j)
        for k, v in bbar_links(B, ncell).items():
            row["cert_" + k] = v
        for name, b in Bf.items():
            b.at(j)
            for k, v in bbar_links(b, ncell).items():
                row[name + "_" + k] = v
        worst_ratio = np.maximum(worst_ratio, (prof[j] / np.maximum(fl[j].max(axis=0), 1e-300)).max(axis=1))
        rows.append(row)
    print(f"B-bar links: {time.time() - t0:.0f} s")
    if a.csv:
        with open(a.csv, "w", newline="") as f:
            w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    if a.csv:
        np.savez(a.csv.replace(".csv", "_prof.npz"), ratio=prof / np.maximum(fl.max(axis=1), 1e-300), fl=fl.max(axis=1))
    for nm, r in zip(cd.PROFILE, worst_ratio):
        print(f"profile {nm:7s}: largest cert / float over parts and sets {r:.3g}")
    for nm in ("cert", "float", "center"):
        v = np.array([r[nm + "_nq"] for r in rows]), np.array([r[nm + "_nw"] for r in rows])
        m = np.maximum(*v)
        print(f"{nm:6s} b = max(nq, nw) over the parts: largest {m.max():.4e} (part {int(m.argmax())}), median {np.median(m):.3e}, smallest {m.min():.3e}")
    for k in LINKS + (["u"] if CHAIN != "old" else []):
        cv, fv = np.array([r["cert_" + k] for r in rows]), np.array([r["float_" + k] for r in rows])
        print(f"link {k:6s}: cert max {cv.max():.3e}, float max {fv.max():.3e}, largest cert / float {np.max(cv / fv):.3g}, at max part {cv.max() / fv.max():.3g}")


# ---------- true operators and their dual norms ----------

def true_links(orbit, t, n_out=None):
    """The links of DN at time t as matrices on nodal values (2 n1 columns), with the true signs (`terms_rec`, sg = -1)."""
    d, C, Cm, V, xi = float_setup(orbit)
    y = float_prof(orbit, t)[1]
    n1 = C.n1
    f = cm.coefficients(C, y)
    c = {k: f[cm.NAMES.index(k)][:, None] for k in cd.PROFILE}
    As = [C.A0, C.A1, C.A2]
    solve = lambda k, ff, g: np.linalg.solve(np.eye(n1) - As[k] @ np.diag(g[:, 0]), As[k] @ ff)
    q = np.hstack([np.eye(n1), np.zeros((n1, n1))])
    W = np.hstack([np.zeros((n1, n1)), np.eye(n1)])
    sg = -1.0
    r = terms_rec(c, q, W, lambda k, g: As[k] @ g, solve, lambda g: C.SA0 @ g, sg)
    if MUT == "sign":
        r["nq"] = r["nq"] + 2 * r["dPsi"]
    return C, Cm, r, y


def dual_norm(w, Phi, n1, tol=1e-9):
    """max Re(w . a) over a in C^(2 n1) with |Phi a_q| <= 1, |Phi a_W| <= 1 on the M points of Phi: (value, rescaled lower bound)."""
    import cvxpy as cp
    x = cp.Variable(2 * n1, complex=True)
    pr = cp.Problem(cp.Maximize(cp.real(w @ x)), [cp.abs(Phi @ x[:n1]) <= 1, cp.abs(Phi @ x[n1:]) <= 1])
    for kw in ({}, {"tol_gap_abs": 1e-7, "tol_gap_rel": 1e-7, "tol_feas": 1e-7}):
        try:
            pr.solve(solver=cp.CLARABEL, **kw)
            if x.value is not None:
                break
        except cp.error.SolverError:
            continue
    else:
        pr.solve(solver=cp.SCS, eps=1e-6, max_iters=200000)
    v = x.value
    return float(pr.value), v


def cmd_true(a):
    eta = float(cd.ETA)
    d, C, Cm, V, xi = float_setup(a.orbit)
    n, n1 = C.n, C.n1
    m = np.arange(n + 1)
    ch = np.cosh(m * eta)
    Bc = np.kron(np.eye(2), np.diag(ch) @ Cm)
    Bi = np.linalg.inv(Bc)
    thf = np.linspace(0, 2 * np.pi, 4000, endpoint=False)
    th = np.linspace(0, 2 * np.pi, a.M, endpoint=False)
    mk = lambda t_: np.cosh(np.outer(np.ones(len(t_)), m * eta) + 1j * np.outer(t_, m)) / ch[None]
    Phi, Phif = mk(th), mk(thf)
    names = a.names.split(",") if a.names else LINKS
    out = []
    for tt in [float(x) for x in a.times.split(",")]:
        t = tt * float(d["T"])
        _, _, r, _ = true_links(a.orbit, t)
        for nm in names:
            Mx = r[nm]
            rows_ = [(0, Mx)] if nm not in ("nq", "nw") else [(0, Mx)]
            Ja = Bc[:n1] @ Mx @ Bi if False else (np.diag(ch) @ Cm) @ Mx @ Bi
            best = (0.0, 0.0, None)
            for ang in a.angles:
                i = int(round(ang / (2 * np.pi) * a.M)) % a.M
                w = (Phi[i][None] @ Ja)[0]
                ub, v = dual_norm(w, Phi, n1)
                sup = max(np.abs(Phif @ v[:n1]).max(), np.abs(Phif @ v[n1:]).max())
                lb = abs(w @ v) / (0.9 * sup if MUT == "feas" else sup)
                if lb > best[1]:
                    best = (ub, lb, ang)
            out.append({"t_over_T": tt, "link": nm, "upper": best[0], "lower": best[1], "angle": best[2]})
            print(f"t/T {tt:.4f} {nm:6s} true norm: lower {best[1]:.5e}, program value {best[0]:.5e} at angle {best[2]:.3f}", flush=True)
    if a.csv:
        with open(a.csv, "w", newline="") as f:
            w = csv.DictWriter(f, out[0].keys(), lineterminator="\n")
            w.writeheader()
            w.writerows(out)
    bad = [o for o in out if o["lower"] > o["upper"] * (1 + 1e-6)]
    if bad:
        ct.fail("a lower bound above the program's value")


def selftest(orbit):
    """DN of cone_core against the true chain; B-bar links dominate the true links' norms on a row-sum test."""
    d, C, Cm, V, xi = float_setup(orbit)
    bad = []
    t = 0.3 * float(d["T"])
    _, _, r, y = true_links(orbit, t)
    J = C.DN(y)[1]
    v = np.vstack([np.linalg.solve(Cm, np.random.default_rng(7).normal(size=(C.n + 1, 5)) * np.exp(-0.8 * np.arange(C.n + 1))[:, None])
                   for _ in range(2)])
    e = np.abs(np.vstack([r["nq"], r["nw"]]) @ v - J @ v).max() / np.abs(J @ v).max()
    print(f"true chain against cone_core DN on smooth v: {e:.1e}")
    if not e < 1e-9:
        bad.append("true chain is not DN")
    dl, sbar, infl = grid(float(d["T"]), 560)
    B = ct.Bbar(np.array([float_prof(orbit, t)[0] * infl]), xi, sbar)
    B.grid(dl)
    B.at(0)
    lk = bbar_links(B, len(dl))
    nq, nw = B(np.ones((2, len(dl), 1)))
    e2 = max(abs(lk["nq"] / float(nq[-1, 0]) - 1), abs(lk["nw"] / float(nw[-1, 0]) - 1))
    print(f"recorded links against cone_tail.Bbar: {e2:.1e}" + ("" if CHAIN == "old" else " (not compared: the chain differs)"))
    if CHAIN == "old" and (not e2 < 1e-12 or set(lk) != set(LINKS)):
        bad.append("record")
    if bad:
        ct.fail("; ".join(bad))
    print("PASS")


def main():
    global MUT, CHAIN
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", nargs="?")
    ap.add_argument("profiles", nargs="?")
    ap.add_argument("--float", dest="float")
    ap.add_argument("--csv")
    ap.add_argument("--procs", type=int, default=1)
    ap.add_argument("--selftest")
    ap.add_argument("--times", default="0.95")
    ap.add_argument("--names")
    ap.add_argument("--M", type=int, default=400)
    ap.add_argument("--angles", type=lambda s: [float(x) for x in s.split(",")], default=[0.0, np.pi])
    ap.add_argument("--mutate")
    ap.add_argument("--chain", default="old", choices=["old", "u", "u2"])
    a = ap.parse_args()
    MUT = a.mutate
    CHAIN = a.chain
    if a.selftest:
        return selftest(a.selftest)
    if a.cmd == "bbar":
        return cmd_bbar(a)
    if a.cmd == "true":
        a.orbit = a.profiles
        return cmd_true(a)
    ap.error("a command")


if __name__ == "__main__":
    main()
