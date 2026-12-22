#!/usr/bin/env python3
"""Review check for proof/HJ_review.md (#366): is the closure of b8m_lc.py, run with a record's constants h, monotone in
n_0 at the radius Z_B of the record?

Lemma D' (HJ_scope.md 3.6) says the bounds computed at n_0 hold for every n >= n_0. If so, evaluating the improvement map P
at a larger n_0' (same Z_B, same h) must give P(h)[s][r] <= h[s][r] and kernel constants that are no worse. This runs
b8m_lc.evaluate and kernel_lc at several larger L0' and compares. It shares the bound algebra with the certificate (so
it tests the n-bookkeeping of the algebra and not the algebra), which is why hj_review_check.py exists.

    python3 hj_review_mono.py --rec=LOG --L0=45 [--to=50,60,73.89,100,200] [--mutate=below]
--mutate=below evaluates at ln n_0' below L0 (--to default 40,30): the closure must fail there, exit 1.
Exit 0 if P < h and every kernel constant is no worse at every L0' >= L0, else 1.
"""
import json
import os
import sys

from flint import arb

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
sys.argv = [sys.argv[0]]            # b8m_lc reads its own options from argv at import
import b8m_lc as LC             # noqa: E402
import b8m_atoms as AT          # noqa: E402

WORSE = dict(sstar="lo", HF="hi", NF="lo", KF="hi", gF="hi", gN0="hi", gNa="hi", gNb="hi", etaL="hi", NL="lo")


def main():
    L0 = OPTS.get("L0", "45")
    rec = None
    for line in open(os.path.expanduser(OPTS["rec"])):
        r = json.loads(line)
        if r.get("closes") and abs(r["L0"] - float(L0)) < 1e-9 and not r.get("mutate") and r.get("outer", "full") == "full":
            rec = r
    if rec is None:
        print("no record")
        return 2
    spec = rec.get("kappa1_spec")
    at = AT.atoms(rec["K"], rec["rA"], rec["rW"])
    h = LC.unflat({s: arb(repr(v)) for s, v in rec["hyp"].items()})
    below = OPTS.get("mutate") == "below"
    tos = [float(v) for v in OPTS.get("to", "40,30" if below else "45,50,60,73.89,100,200").split(",")]
    bad = []
    g0 = LC.GeoLC(rec["K"], str(L0), xa=rec["xa"], atoms=at, **({} if spec is None else dict(kappa1=LC.radius_kappa1(spec, str(L0)))))
    base = {a: float(v) for a, v in LC.kernel_lc(g0, LC.known_lc(g0)).items()}
    for L in tos:
        Ls = repr(L)
        g = LC.GeoLC(rec["K"], Ls, xa=rec["xa"], atoms=at, **({} if spec is None else dict(kappa1=LC.radius_kappa1(spec, Ls))))
        k = LC.known_lc(g)
        try:
            kc = LC.kernel_lc(g, k)
            P = LC.evaluate(g, k, kc, h)["P"]
        except ValueError as ex:
            print(f"ln n0' = {L}: the algebra refuses: {ex}")
            bad.append(L)
            continue
        over = {f"{s}.{r}": float(P[s][r] / h[s][r]) for s in LC.COMPS for r in LC.TARGETS if not P[s][r] < h[s][r]}
        if not P["Sp"] < h["Sp"]:
            over["Sp"] = float(P["Sp"] / h["Sp"])
        moved = {}
        for a, side in WORSE.items():
            v = float(kc[a])
            if (side == "hi" and v > base[a] * (1 + 1e-12)) or (side == "lo" and v < base[a] * (1 - 1e-12)):
                moved[a] = v / base[a]
        top = max(float(P[s][r] / h[s][r]) for s in LC.COMPS for r in LC.TARGETS)
        print(f"ln n0' = {L}: max P/h = {top:.4f}; entries with P >= h: {len(over)}"
              + (f" ({', '.join(f'{a} {v:.3g}' for a, v in list(over.items())[:4])}...)" if over else "")
              + f"; kernel constants worse than at {L0}: {moved if moved else 'none'}", flush=True)
        if over or moved:
            bad.append(L)
    print("exit", 1 if bad else 0, "(mutation below)" if below else "")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
