#!/usr/bin/env python3
"""Lemma D, disc by disc, at M = 7, by review_39/check_6b1.py's independent implementation (mpmath intervals; it imports
neither python-flint nor the code under review). #39 wrote it for the M = 5 design; its disc lemma `certify_disc(M, ...)`
is generic in M, and only `cmd_discs` is tied to M = 5 (its design and the stored 'orig' verdicts). This driver replaces
that command: it reads the rows' stored inputs (row_JJ_inputs.json of the covering run: the centre ball, the start box
Y0 and w of every disc, with the row's rho, r, n and t list), recomputes each disc's centre rho e^{-i (3 pi/4)(1 - t)}
itself, requires the stored centre ball to overlap it, and certifies the disc with check_6b1.certify_disc(7, ...).

Shares with the code under review: the stored inputs (Y0 boxes of the arcs come from the covering's Lohner runs, which this
does not repeat) and the claim of the disc lemma. Does not share: the Taylor model, the defect bound, the Lipschitz
bound, the contraction test or any arithmetic library.

    python3 review_360/check_6b1_m7.py --inputs=RUNSDIR --rows=21,20 [--discs=0,7] [--out=DIR] [--mutate=sign]
            [--r_scale=1.3]
Exit 0: every requested disc certifies. Exit 3: one does not. --mutate=sign (the fast term's sign) and --r_scale (the disc
radius times the factor, above the radius the design allows) must give exit 3.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "review_39"))
import civ as C  # noqa: E402
import check_6b1 as K  # noqa: E402
from civ import ri, rmul, ri_dec, cfrom_me  # noqa: E402
from mpmath.libmp import mpf_lt  # noqa: E402

M = 7


def main(argv):
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), "1") for a in argv)
    if "inputs" not in o or "rows" not in o:
        print(__doc__)
        return 2
    C.setprec(int(o.get("prec", "128")))
    mutate, rscale = o.get("mutate"), o.get("r_scale")
    out = o.get("out")
    if out:
        os.makedirs(out, exist_ok=True)
    allok, tot, nok = True, 0, 0
    for j in [int(v) for v in o["rows"].split(",")]:
        with open(os.path.join(o["inputs"], f"row_{j:02d}_inputs.json")) as fh:
            inp = json.load(fh)
        assert inp["M"] == M and inp["j"] == j, f"row {j}: inputs are for M = {inp.get('M')}, row {inp.get('j')}"
        rho, r, n, t = inp["rho"], inp["r"], inp["n"], inp["t"]
        sel = [int(v) for v in o["discs"].split(",")] if "discs" in o else range(len(inp["discs"]))
        rec = []
        for k in sel:
            dk = inp["discs"][k]
            assert dk["k"] == k and int(dk["r"]) == r and int(dk["n"]) == n, f"row {j} disc {k}: r, n differ from the row's"
            c_mine = K.centre(rho, t[k])
            c_orig = cfrom_me(dk["c"])
            ov = all(not (mpf_lt(c_mine[q][1], c_orig[q][0]) or mpf_lt(c_orig[q][1], c_mine[q][0])) for q in (0, 1))
            Y0 = [cfrom_me(y) for y in dk["Y0"]]
            w = cfrom_me(dk["w"])
            rr = ri(r) if rscale is None else rmul(ri(r), ri_dec(rscale))
            t0 = time.time()
            res = K.certify_disc(M, c_mine, Y0, w, rr, n, mutate=mutate)
            ok = bool(res["ok"] and ov)
            allok, tot, nok = allok and ok, tot + 1, nok + ok
            rec.append(dict(k=k, ok=ok, centre_overlap=ov, Lam=res.get("Lam_f"), F0=res.get("F0_f"),
                            low_ok=res.get("low_ok"), wall=time.time() - t0))
            print(f"row {j} disc {k}/{len(inp['discs']) - 1} (|u| {rho}, r {r}, n {n}): ok {ok}, centre ball overlaps "
                  f"the exact centre {ov}, Lam {res.get('Lam_f', float('nan')):.6f}, F0 {res.get('F0_f', float('nan')):.2e}, "
                  f"low coefficients 0: {res.get('low_ok')}, {time.time() - t0:.1f} s"
                  + (f" [{res.get('why')}]" if res.get("why") else ""), flush=True)
        if out:
            with open(os.path.join(out, f"row_{j:02d}{'_' + mutate if mutate else ''}{'_r' + rscale if rscale else ''}.json"), "w") as fh:
                json.dump(dict(j=j, rho=rho, r=r, n=n, mutate=mutate, r_scale=rscale, prec=C.PREC, discs=rec), fh, indent=1)
    print(f"CHECK_6B1_M7: {nok} of {tot} discs certify (mutation {mutate}, r_scale {rscale}): {'PASS' if allok else 'FAIL'}")
    return 0 if allok else 3


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
