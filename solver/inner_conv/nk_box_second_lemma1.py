#!/usr/bin/env python3
"""nk_box_second_lemma1.py: Lemma 1's contraction constant on a complex disc, term by term, against the norms of the
operator it bounds (proof/A_all_box_second.md, section 16).

    nk_box_second_lemma1.py node --centre=FILE --e=23/5000 --out=NODE.npz     solve one node at e from a nearby centre
    nk_box_second_lemma1.py table --node=NODE.npz --J=60,72 --mid=163/40000 [--out=data/nk_box_second_lemma1.csv]
        [--mutate=low]

The disc in e has its middle at --mid and reaches e, so its radius is e - mid.  The measured values are norms of the
operator's columns at the real point e of the disc: lower bounds of the sup over the disc.  `table` exits 1 when a
measured value is above the bound that should cover it.  --mutate=low divides every bound by 3 and must exit 1.

    python3 nk_box_second_lemma1.py table --node=NODE.npz --J=60,72 --mid=163/40000 --out=data/nk_box_second_lemma1.csv
"""
import argparse
import csv
import math
from fractions import Fraction

import numpy as np

import nk_box_second as nk

RHO = float(nk.RHO)


def node(cfg):
    cen, _ = nk.load_centre(cfg.centre)
    e = Fraction(cfg.e)
    s0 = 2 * (e - cen["amin"]) / (cen["bmax"] - cen["amin"]) - 1
    at = nk.shift_poly(cen, s0, Fraction(0), 0)
    one = 2.0 ** -nk.S
    Y = (at["Y"][0][0].astype(float) + 1j * at["Y"][1][0].astype(float)) * one
    w = at["w"][0] * one
    L = 151
    sol = nk.solve_node(e, Y, w, cfg.J, 51, None, nk.harm(L + 1), nk.harm(L), L)
    den = 1 << nk.W
    f = lambda rows: np.array([[complex(a / den, b / den) for a, b in zip(*row)] for row in rows])
    np.savez(cfg.out, Y=f(sol["Y"]), c=f(sol["c"]), E=f(sol["E"]), Z=f(sol["Z"]), w=sol["w"] / den, e=str(e))
    nk.say(f"wrote {cfg.out}: omega = {sol['w'] / den:.12f}")
    return 0


def fields(path):
    d = np.load(path)
    e = float(Fraction(str(d["e"])))
    Y, c, E, Z, w = d["Y"], d["c"], d["E"], d["Z"], float(d["w"])
    J, MC = Y.shape[0] - 1, Y.shape[1] - 1
    P = np.zeros((J + 1, 2 * MC + 1), complex)
    for p in range(J + 1):
        for m in range(p + 1): P[p] += np.convolve(Y[m], Y[p - m]) / 2
        for m in range(p): P[p] += e * RHO / 2 * np.convolve(Z[m], Z[p - 1 - m])
    return dict(Y=Y, c=c, E=E, Z=Z, P=P, w=w, e=e, MC=MC)


def columns(f, N, mus, L):
    """the operator dE -> dG of Lemma 1 on the powers <= N, applied to unit columns at powers p0 < N and the even
    harmonics mus: the largest norm of each intermediate and of dG, over the columns"""
    e, w, MC = f["e"], f["w"], f["MC"]
    e1 = e / (1 - e)
    mE, mZ = nk.harm(L + 1), nk.harm(L)
    F = nk.Fields(c=(f["c"], MC + 1), E=(f["E"], MC + 1), Pm=(f["P"] - 2 * nk.pad_h(f["E"], 2 * MC), 2 * MC),
                  Y=(f["Y"], MC), Z=(f["Z"], MC))
    T = dict(c=F.toep("c", mE, mE), E=F.toep("E", mE, mE), Pm=F.toep("Pm", mE, mE), Y=F.toep("Y", mE, mZ),
             Z=F.toep("Z", mZ, mE), E2=F.toep("E", mE, mE))
    cols = [(p0, mu) for p0 in range(N) for mu in mus]
    nc = len(cols)
    dE = np.zeros((N + 1, nc, len(mE)), complex)
    for i, (p0, mu) in enumerate(cols): dE[p0, i, np.where(mE == mu)[0][0]] = 1
    dc = np.zeros_like(dE); dP = np.zeros_like(dE); dZ = np.zeros((N + 1, nc, len(mZ)), complex)
    via_z = np.zeros_like(dE); direct = np.zeros_like(dE)

    def conv(X, Tn, n):                                     # sum over m < n of X[m] * f[n - 1 - m]
        acc = 0
        for m in range(n):
            r = n - 1 - m
            if r < len(Tn) and Tn[r] is not None: acc = acc + X[m] @ Tn[r]
        return acc

    for p in range(N + 1):
        if p:
            dc[p] = (conv(dc, T["E"], p) + conv(dE, T["c"], p)) * RHO / (2 * p)
            z = conv(dc, T["Y"], p + 1)                     # (dc Y)(p)
            dZ[p - 1] = z * (2 * p / (2 * p + 1j * mZ * w) / RHO)[None, :]
            dP[p] = e * RHO * conv(dZ, T["Z"], p)
        D = 1 / (1 + e1 * (2 * p + 2))
        zz = dP[p] + (e1 * RHO * conv(dP, T["E2"], p) if p else 0)
        via_z[p] = D * zz
        if p: direct[p] = D * e1 * RHO * conv(dE, T["Pm"], p)
    norm = lambda x: float(np.abs(x[:N + 1]).sum(axis=(0, 2)).max())
    dG = via_z + direct
    i = int(np.abs(dG).sum(axis=(0, 2)).argmax())
    return dict(dc=norm(dc), dZ=norm(dZ), dP=norm(dP), via_z=norm(via_z), direct=norm(direct), q=norm(dG),
                at=cols[i])


def bounds(f, J, mid, q_omega=None):
    """the factors of Lemma 1 as the program takes them on the disc; the fields' norms are those at the point e"""
    e, w = f["e"], f["w"]
    R = e - float(mid)
    e1 = e / (1 - e)
    nrm = lambda a: float(np.abs(a[:J + 2]).sum())
    y, c, E, Z, P = (nrm(f[k]) for k in ("Y", "c", "E", "Z", "P"))
    beta = 1 / (RHO * (1 - q_omega))
    d = 1 / (1 - e1 * (2 * (J + 1) + 2))
    k = d * (1 + e1 * RHO * E)
    dc = c * RHO / 2; dZ = beta * y * dc; dP = e * RHO * Z * dZ
    via_z = k * dP; direct = d * e1 * RHO * (P + 2 * E)
    # the measured d: the largest multiplier on the circle of the disc, over the powers <= J + 1
    circ = float(mid) + R * np.exp(1j * np.linspace(0, 2 * math.pi, 721))
    D = max(float(np.abs(1 / (1 + circ / (1 - circ) * (2 * p + 2))).max()) for p in range(J + 2))
    return dict(d=d, beta=beta, y=y, c=c, E=E, Z=Z, P=P, dc=dc, dZ=dZ, dP=dP, via_z=via_z, direct=direct,
                q=via_z + direct), D


def table(cfg):
    f = fields(cfg.node)
    mid = Fraction(cfg.mid)
    rows, bad = [], 0
    L = 151
    mus = [0, 2, -2, 4, 6, 8, 12, 20, 32, 50]
    shrink = 1 / 3 if cfg.mutate == "low" else 1.0
    for J in (int(x) for x in cfg.J.split(",")):
        N = J + 1
        # omega moves by q omega on the disc; 23 is the size of d omega / d e near e = 0.004
        q_omega = 23 * 2 * (f["e"] - float(mid)) / f["w"]
        b, D = bounds(f, J, mid, q_omega)
        m = columns(f, N, mus, L)
        e1 = f["e"] / (1 - f["e"])
        beta_m = max(2 * p / math.hypot(2 * p, mu * f["w"]) / RHO for p in range(1, N + 1) for mu in (1, 3))
        meas = dict(d=D, beta=beta_m, dc=m["dc"], dZ=m["dZ"], dP=m["dP"], via_z=m["via_z"], direct=m["direct"], q=m["q"])
        nk.say(f"J = {J}: e = {f['e']:.6g}, disc middle {float(mid):.6g}, radius {f['e'] - float(mid):.6g}, "
               f"largest column at (p, mu) = {m['at']}")
        for key in ("d", "beta", "y", "c", "E", "Z", "P", "dc", "dZ", "dP", "via_z", "direct", "q"):
            bnd = b[key] * shrink
            got = meas.get(key)
            over = got is not None and got > bnd * (1 + 1e-9)
            bad += over
            rows.append(dict(J=J, e=str(Fraction(f["e"]).limit_denominator(10 ** 9)), mid=str(mid), quantity=key,
                             bound="%.6g" % bnd, measured="" if got is None else "%.6g" % got,
                             ratio="" if got is None else "%.4g" % (bnd / got)))
            nk.say("  %-7s bound %-11.5g %s" % (key, bnd, "" if got is None else
                   "measured %-11.5g bound/measured %.4g%s" % (got, bnd / got, "  ABOVE ITS BOUND" if over else "")))
        # the same two terms with d = 1, the constant of section 16
        flat = ((1 + e1 * RHO * b["E"]) * b["dP"] + e1 * RHO * (b["P"] + 2 * b["E"])) * shrink
        over = m["q"] > flat * (1 + 1e-9)
        bad += over
        rows.append(dict(J=J, e=rows[-1]["e"], mid=str(mid), quantity="q_with_d_1", bound="%.6g" % flat,
                         measured="%.6g" % m["q"], ratio="%.4g" % (flat / m["q"])))
        nk.say("  q with d = 1: bound %.5g, measured %.5g, bound/measured %.4g%s"
               % (flat, m["q"], flat / m["q"], "  ABOVE ITS BOUND" if over else ""))
    if cfg.out:
        with open(cfg.out, "w", newline="") as fh:
            wr = csv.DictWriter(fh, list(rows[0]), lineterminator="\n"); wr.writeheader(); wr.writerows(rows)
    nk.say(f"{bad} measured values above their bounds")
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cmd", choices=["node", "table"])
    ap.add_argument("--centre")
    ap.add_argument("--node")
    ap.add_argument("--e")
    ap.add_argument("--mid")
    ap.add_argument("--J", default="60")
    ap.add_argument("--out")
    ap.add_argument("--mutate", choices=["low"])
    cfg = ap.parse_args()
    if cfg.cmd == "node":
        cfg.J = int(cfg.J)
        return node(cfg)
    return table(cfg)


if __name__ == "__main__":
    raise SystemExit(main())
