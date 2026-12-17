#!/usr/bin/env python3
"""Diagnostics for the comparison of notes/P2_remaining.md 10.3, outside the protocol (run after the own numbers were
committed and the certificate's lemma6b1_disc_M.py was read).

    python3 diag_m3.py weights --out=DIR     the ray discs: Lambda in my weights against the certificate's weight rule
                                             (lemma6b1_disc.perron_weights: u = v + 1e-6 max v, om = 1/u) on my L
    python3 diag_m3.py infl --discs=j:k,... --out=DIR
                                             the discs again at INFL = 1 and 0 (box beta + 1e-15, and 1e-15)
    python3 diag_m3.py spread --out=DIR      the spread of y+(c_jk; x) over X, to first order: the parameter
                                             derivatives by finite differences (delta 1e-20) of the reconstruction,
                                             started from the stored derivative columns at s0 (sets['0']['cV']);
                                             per disc and axis sum_i |dy/dx_i| h against the stored box radius
    python3 diag_m3.py shaped --discs=j:k,... --out=DIR
                                             lemma D on m +- (f * spread + 1e-15) per component and axis, f = 2, 1
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import disc_m3 as D  # noqa: E402
from flint import arb  # noqa: E402

PROOF = D.PROOF


def lam_two_ways(c, Y0, wb, n, r):
    """my L at b = 0 on the disc's box; Lambda with my weights and with the certificate's rule"""
    r = arb(r)
    p = D.taylor(c, Y0, wb, n)
    M0 = []
    for i in range(D.ND):
        s = arb(0)
        for k in range(1, n + 1):
            s += abs(p[i][k]).upper() * r ** k
        M0.append(s)
    absc = abs(c).lower()
    zb = D.inflate(1 / c, (r / (absc * (absc - r))).upper())
    B = [D.inflate(Y0[i], M0[i]) for i in range(D.ND)]
    L = D.lipschitz(B, zb, wb)
    v = D.perron(L)
    out = {}
    for name, om in (("mine", [1.0 / x for x in v]), ("cert_rule", [1.0 / (x + 1e-6 * max(v)) for x in v])):
        oma = [arb(x) for x in om]
        lam = max(sum((oma[i] * L[i][j] / oma[j] for j in range(D.ND)), arb(0)) for i in range(D.ND)) * r / (n + 2)
        out[name] = float(lam.upper().mid())
    out["vmin_over_vmax"] = min(v) / max(v)
    return out


def main():
    mode = sys.argv[1]
    out = D.OPTS.get("out", os.getcwd())
    R_ = D.rows()
    ray = D.load("ray.json")
    st = D.starts(ray)
    if mode == "weights":
        print(f"{'disc':>8} {'stored':>10} {'mine':>10} {'cert rule':>10} {'mine/st-1':>10} {'rule/st-1':>10} "
              f"{'vmin/vmax':>9}")
        for j in range(12):
            R = R_[j]
            k, t, box_rad, _ = R["discs"][0]
            with open(os.path.join(D.RUNS, f"row_{j:02d}.json")) as fh:
                lam_st = json.load(fh)["discs"][0]["Lam"]
            res = lam_two_ways(D.centre(R["rho"], t), st[j][:D.ND], st[j][D.ND], R["n"], R["r"])
            print(f"({j:2d}, 0) {lam_st:10.6f} {res['mine']:10.6f} {res['cert_rule']:10.6f} "
                  f"{res['mine'] / lam_st - 1:+10.2e} {res['cert_rule'] / lam_st - 1:+10.2e} "
                  f"{res['vmin_over_vmax']:9.2e}", flush=True)
        return 0
    if mode == "infl":
        want = D.select(D.OPTS["discs"], R_)
        with open(os.path.join(out, "recon_m3.json")) as fh:
            vals = {tuple(int(v) for v in key.split(":")): [D.acb(arb(a), arb(b)) for a, b in v]
                    for key, v in json.load(fh)["values"].items()}
        stored = {}
        for j in sorted({j for j, _ in want}):
            with open(os.path.join(D.RUNS, f"row_{j:02d}.json")) as fh:
                for d in json.load(fh)["discs"]:
                    stored[(j, d["k"])] = d
        print(f"{'disc':>8} {'infl':>4} {'input':>9} {'Lam':>9} {'Lam st':>9} {'rel':>9} {'M':>8} {'M st':>8}")
        for (j, k) in want:
            R = R_[j]
            _, t, box_rad, _ = R["discs"][k]
            c = D.centre(R["rho"], t)
            for infl in (2.0, 1.0, 0.0):
                Y0 = [D.inflate(v, arb(infl * box_rad + D.EPS)) for v in vals[(j, k)]]
                res = D.lemma_d(c, Y0, st[j][D.ND], R["n"], R["r"])
                s = stored[(j, k)]
                print(f"({j:2d},{k:2d}) {infl:4g} {D.maxrad(Y0):9.2e} {res.get('Lam', float('nan')):9.6f} "
                      f"{s['Lam']:9.6f} {res.get('Lam', float('nan')) / s['Lam'] - 1:+9.2e} "
                      f"{res.get('Mmax', float('nan')):8.4g} {s['sup']:8.4g}" + ("" if res["ok"] else " NOT ok"),
                      flush=True)
        return 0
    if mode == "spread":
        return spread(R_, ray, st, out)
    if mode == "shaped":
        return shaped(R_, st, out)
    return 2


def spread(R_, ray, st, out):
    h = 1.1e-9
    with open(os.path.join(out, "recon_m3.json")) as fh:
        base = {tuple(int(v) for v in key.split(":")): [D.acb(arb(a), arb(b)) for a, b in v]
                for key, v in json.load(fh)["values"].items()}
    S0 = ray["sets"]["0"]
    c0 = [D.ball(v) for v in S0["c"]]
    cV = [[D.ball(v) for v in row] for row in S0["cV"]]
    delta = D.acb("1e-20")
    cols = []
    for i in range(4):
        y = [D.acb(c0[q].mid()) + delta * D.acb(cV[q][i].mid()) for q in range(D.ND)]
        w = D.acb(c0[D.ND].mid()) + delta * D.acb(cV[D.ND][i].mid())
        rayv, vals = recon_from(R_, y, w)
        cols.append({key: [(v[q] - base[key][q]) / delta for q in range(D.ND)] for key, v in vals.items()})
        print(f"column {i} done", flush=True)
    rec = {}
    worst = None
    print(f"{'disc':>8} {'spread':>9} {'box_rad':>9} {'ratio':>7} {'comp':>4}")
    for R in R_:
        for k, t, box_rad, _ in R["discs"]:
            key = (R["j"], k)
            sp = []
            for q in range(D.ND):
                re_ = sum(abs(float(cols[i][key][q].real.mid())) for i in range(4)) * h
                im_ = sum(abs(float(cols[i][key][q].imag.mid())) for i in range(4)) * h
                sp.append([re_, im_])
            mx = max(max(a) for a in sp)
            qmax = max(range(D.ND), key=lambda q: max(sp[q]))
            ratio = box_rad / mx
            extra = ""
            if k == 0:
                stq = st[R["j"]][:D.ND]
                rs = min(min(float(stq[q].real.rad()) / sp[q][0], float(stq[q].imag.rad()) / sp[q][1])
                         for q in range(D.ND))
                extra = f"  start box / spread, least over components and axes: {rs:.4f}"
            print(f"({key[0]:2d},{k:2d}) {mx:9.3e} {box_rad:9.3e} {ratio:7.4f} {qmax:4d}{extra}", flush=True)
            rec[f"{key[0]}:{k}"] = dict(spread=sp, box_rad=box_rad, ratio=ratio)
            worst = ratio if worst is None else min(worst, ratio)
    print(f"least stored box radius / first-order spread over all 183 discs: {worst:.4f}")
    with open(os.path.join(out, "spread_m3.json"), "w") as fh:
        json.dump(rec, fh)
    return 0


def recon_from(R_, y, w):
    rayv = {0: y}
    vals = {}
    for j in range(1, 12):
        y = D.walk(D.ray_points(R_[j - 1]["rho"], R_[j]["rho"], 2.0), y, w)
        rayv[j] = y
    for R in R_:
        y = rayv[R["j"]]
        vals[(R["j"], 0)] = y
        for (k0, t0, _, _), (k1, t1, _, _) in zip(R["discs"][:-1], R["discs"][1:]):
            y = D.walk(D.arc_points(R["rho"], t0, t1, D.hmax_arc(R["r"])), y, w)
            vals[(R["j"], k1)] = y
    return rayv, vals


def shaped(R_, st, out):
    want = D.select(D.OPTS["discs"], R_)
    with open(os.path.join(out, "recon_m3.json")) as fh:
        vals = {tuple(int(v) for v in key.split(":")): [D.acb(arb(a), arb(b)) for a, b in v]
                for key, v in json.load(fh)["values"].items()}
    with open(os.path.join(out, "spread_m3.json")) as fh:
        sp = json.load(fh)
    stored = {}
    for j in sorted({j for j, _ in want}):
        with open(os.path.join(D.RUNS, f"row_{j:02d}.json")) as fh:
            for d in json.load(fh)["discs"]:
                stored[(j, d["k"])] = d
    print(f"{'disc':>8} {'f':>3} {'Lam':>9} {'Lam st':>9} {'rel':>9} {'M':>8} {'M st':>8}")
    for (j, k) in want:
        R = R_[j]
        _, t, box_rad, _ = R["discs"][k]
        c = D.centre(R["rho"], t)
        s = stored[(j, k)]
        for f in (2.0, 1.0):
            Y0 = [D.acb(arb(v.real.mid(), D.up_float(arb(f * e[0] + D.EPS))),
                        arb(v.imag.mid(), D.up_float(arb(f * e[1] + D.EPS))))
                  for v, e in zip(vals[(j, k)], sp[f"{j}:{k}"]["spread"])]
            res = D.lemma_d(c, Y0, st[j][D.ND], R["n"], R["r"])
            print(f"({j:2d},{k:2d}) {f:3g} {res.get('Lam', float('nan')):9.6f} {s['Lam']:9.6f} "
                  f"{res.get('Lam', float('nan')) / s['Lam'] - 1:+9.2e} {res.get('Mmax', float('nan')):8.4g} "
                  f"{s['sup']:8.4g}" + ("" if res["ok"] else " NOT ok"), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
