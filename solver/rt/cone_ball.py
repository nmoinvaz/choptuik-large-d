"""How large a ball around the stored orbit the comparison flow controls (Hernanz's Lemma 21), for an orbit of cone_orbit.py at
D = 4, in float64 without rounding bounds: numerical evidence, not a proof.

    python3 cone_ball.py ORBIT.npz --groups 35 [--rho 1e-5] [--label 1] [--csv OUT.csv] [--mutate=once]

On each shooting group the comparison flow of cone_tail.py runs from data of size rho (the distance of another trajectory from the
stored one), and the largest profiles of the distance and of the differences of all cone functions are recorded. Then every coefficient
function is raised by what twice those differences allow, and the flow runs again. If all its profiles stay below twice the
recorded ones, the lemma says that every trajectory that starts within rho stays that close, and that the linearized flow along it is
bounded by the second run. --rho 0 (default) looks for the largest rho = 10^(-j/4) that passes on every group. Printed: that
rho, the largest L of the second runs, and K2 = 2 L / rho.

The published case, solution 1 with 35 groups and rho = 1e-5, has to pass. `data/exist2_ball.csv` holds the rows of solutions 1 and 2.
--mutate=once compares with the recorded profiles themselves instead of twice them and must exit 1.
"""
import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cone_defect import ETA, H, PROFILE, SC
from cone_tail import Bbar, fail, float_profiles

ETA_STAR = 0.215


class Cells(Bbar):
    def volterra(self, k, f, g):
        if not (self.w[k] * g / self.pw[k] < 0.5).all():                      # coefficients raised too far for the grid: no ball
            raise OverflowError
        return super().volterra(k, f, g)


def differences(B, c, q, W):
    """Profiles of the differences of the cone functions for data differences (q, W): the intermediate values of B-bar."""
    A, V, sbx = B.A, B.volterra, B.sbar * B.x[:, None]
    dPsi = A(1, q)
    dch = V(1, c["c1"] * W + 2 * c["sPsi"] * dPsi, c["skap"])
    dchi = c["chi"] * B.sbar * np.cumsum(B.w[0] * (W + 2 * dch), axis=0)
    db = V(0, dchi + 2 * c["sbeta"] * dch, 2 * c["c"])
    y = c["Psi"] * db + c["beta"] * dPsi + c["sZ"] * dch
    dZ = V(0, y, c["c"])
    dF = 2 * c["PboX"] * dPsi + c["P2oX"] * db + c["P2boX2"] * dchi
    dM = V(2, dF + c["sM"] * dch, c["c"])
    dchih = A(0, c["kap"] * dchi + c["chi"] * (W + 2 * dch))
    two = 2 * c["ch"] * db + 2 * c["beta"] * dch
    dbh = A(1, dchih + two)
    dc = sbx * dch
    return dict(Psi=dPsi, sPsi=sbx * dPsi, ch=dch, c=dc, c1=dc, kap=W + 2 * dch, skap=sbx * (W + 2 * dch), chi=dchi, beta=db, sbeta=sbx * db, Z=dZ,
                sZ=sbx * dZ, M=dM, sM=sbx * dM, bh=dbh, bp=dchih + dbh + two, cp=c["c1"] * (W + dch) + c["sWc"] * dch + 2 * c["sPsi"] * dPsi,
                q2P=q + 2 * dPsi, sWc=sbx * (W + dch), bPcZ=c["beta"] * dPsi + c["Psi"] * db + c["c1"] * dZ + c["Z"] * dc, PboX=None, P2oX=None,
                P2boX2=None, q=q, W=W)


def raise_by(c, d, f):
    """Coefficient profiles after differences of f times d; 1/chi changes by at most 2 |1/chi|^2 dchi while dchi |1/chi| < 1/2."""
    out = {k: c[k] + f * d[k] for k in PROFILE if d[k] is not None}
    ic = np.where(c["Psi"] * c["beta"] > 0, c["PboX"] / np.maximum(c["Psi"] * c["beta"], 1e-300), 1.0)
    ic = np.maximum(ic, c["P2oX"] / np.maximum(c["Psi"] ** 2, 1e-300))
    di = 2 * ic * ic * f * d["chi"]
    P, b, i = c["Psi"] + f * d["Psi"], c["beta"] + f * d["beta"], ic + di
    out["PboX"] = c["PboX"] + P * b * i - c["Psi"] * c["beta"] * ic
    out["P2oX"] = c["P2oX"] + P * P * i - c["Psi"] ** 2 * ic
    out["P2boX2"] = c["P2boX2"] + P * P * b * i * i - c["Psi"] ** 2 * c["beta"] * ic * ic
    return out


def flow(B, parts, h, per, P, xs, extra, record):
    """RK2 steps of the comparison flow with the transport on a fixed grid (interpolation in ln P); records the largest differences."""
    g1 = 1 / (float(SC) + float(H) * np.cosh(ETA_STAR))
    e = (1 - np.exp(-h)) * g1
    d = xs + (1 - xs) * e
    i = np.clip(np.searchsorted(xs, d, side="right") - 1, 0, len(xs) - 2)
    w = ((d - xs[i]) / (xs[i + 1] - xs[i]))[None, :, None]
    T = lambda f: np.exp((1 - w) * np.log(f[:, i] + 1e-300) + w * np.log(f[:, i + 1] + 1e-300))
    top, rec = P.max(), None
    for p in parts:
        B.at(p)
        base = B.c
        if extra is not None:
            B.c = raise_by(base, extra, 2.0)
        for _ in range(per):
            k1 = B(P)
            k2 = B(P + h * k1)
            P = np.exp(-h) * T(P) + h / 2 * T(k1 + k2)
            top = max(top, P.max())
            if record:
                dd = differences(B, B.c, P[0], P[1])
                rec = dd if rec is None else {k: None if v is None else np.maximum(v, dd[k]) for k, v in rec.items()}
    return P, top, rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("orbit")
    ap.add_argument("--groups", type=int, default=35)
    ap.add_argument("--rho", type=float, default=0.0)
    ap.add_argument("--per", type=int, default=6)
    ap.add_argument("--label", default="")
    ap.add_argument("--csv")
    ap.add_argument("--mutate")
    a = ap.parse_args()
    prof, xi, T = float_profiles(a.orbit)
    n = prof.shape[0]
    if n % a.groups:
        fail("the number of groups must divide 560")
    m, h = n // a.groups, T / n / a.per
    dl = np.r_[1 - np.linspace(0.004, 0.96, 240), 0.04 * np.geomspace(1, 1e-5, 160)[1:], 0.0]
    B = Cells(prof, xi, float(SC) + float(H) * np.cosh(float(ETA)))
    B.grid(dl)
    xs, fac = B.x, 1.0 if a.mutate == "once" else 2.0

    def passes(rho, groups):
        Ls = []
        for g in groups:
            parts = range(g * m, (g + 1) * m)
            P = np.full((2, len(xs), 1), rho)
            try:
                _, _, rec = flow(B, parts, h, a.per, P, xs, None, True)
                _, top, r2 = flow(B, parts, h, a.per, P, xs, rec, True)
            except OverflowError:
                return None
            ok = all((r2[k] < fac * rec[k] * (1 + 1e-12)).all() for k in rec if rec[k] is not None) and (2 * rec["chi"] < 0.5).all()
            if not ok:
                return None
            Ls.append(top / rho)
        return Ls
    todo = [a.rho] if a.rho else [10 ** (-j / 4) for j in range(8, 60)]
    for rho in todo:
        Ls = passes(rho, range(a.groups))
        if Ls:
            break
    else:
        fail(f"no ball closes with {a.groups} groups" + (f" at rho {a.rho:g}" if a.rho else ""))
    L = max(Ls)
    print(f"{a.groups} groups: the ball of radius {rho:.2e} closes on every group; largest L {L:.3e} (group {int(np.argmax(Ls)) + 1}), K2 = 2 L / rho "
          f"{2 * L / rho:.2e}")
    if a.csv:
        new = not os.path.exists(a.csv)
        with open(a.csv, "a", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            if new:
                w.writerow("solution,groups,rho,L,K2".split(","))
            w.writerow([a.label, a.groups, f"{rho:.3e}", f"{L:.4e}", f"{2 * L / rho:.3e}"])
    print("PASS")


if __name__ == "__main__":
    main()
