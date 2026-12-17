#!/usr/bin/env python3
"""Lemma 6b1(3)'s discs: this review's records (disc_m3.py) against the stored rows (lemma6b1_runs_M3_cert), disc by
disc (notes/P2_remaining.md 10, step D4). Run only after the review's own numbers were committed.

    python3 compare_m3.py OWN.jsonl [--runs=DIR] [--json=OUT.json]

Prints per disc the verdicts, Lambda (stored, own, relative difference), the bound M (the stored 'sup' against the
own max_j M_j), the stored box radius and the own input radius; then per row the maxima, and every disc whose verdict
differs or whose Lambda differs by more than 1 %. Exit 0 always (a comparison, not a check).
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PROOF = os.path.dirname(os.path.dirname(HERE))
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
RUNS = OPTS.get("runs", os.path.join(PROOF, "lemma6b1_runs_M3_cert"))


def main():
    own = {}
    with open(ARGS[0]) as fh:
        for line in fh:
            x = json.loads(line)
            own[(x["j"], x["k"])] = x
    rows = []
    flagged = []
    out = []
    print(f"{'disc':>8} {'ok s/o':>7} {'Lam stored':>11} {'Lam own':>9} {'rel':>9} {'M stored':>9} {'M own':>9} "
          f"{'M o/s':>7} {'box_rad':>9} {'own in':>9}")
    for j in range(12):
        with open(os.path.join(RUNS, f"row_{j:02d}.json")) as fh:
            R = json.load(fh)
        mx = dict(j=j, n=len(R["discs"]), Ls=0, Lo=0, Ms=0, Mo=0, bs=0, bo=0)
        for d in R["discs"]:
            o = own.get((j, d["k"]))
            if o is None:
                flagged.append(((j, d["k"]), "no own record"))
                continue
            rel = (o["Lam"] / d["Lam"] - 1) if o.get("Lam") is not None and d.get("Lam") else float("nan")
            mo = o.get("Mmax", float("nan"))
            print(f"({j:2d},{d['k']:2d}) {('T' if d['ok'] else 'F') + '/' + ('T' if o['ok'] else 'F'):>7} "
                  f"{d['Lam']:11.6f} {o.get('Lam', float('nan')):9.6f} {rel:+9.2e} {d['sup']:9.4g} {mo:9.4g} "
                  f"{mo / d['sup']:7.4f} {d['box_rad']:9.3e} {o['in_rad']:9.3e}")
            out.append(dict(j=j, k=d["k"], ok_stored=d["ok"], ok_own=o["ok"], Lam_stored=d["Lam"],
                            Lam_own=o.get("Lam"), rel=rel, M_stored=d["sup"], M_own=mo, box_rad=d["box_rad"],
                            in_rad=o["in_rad"], input=o["input"]))
            if d["ok"] != o["ok"]:
                flagged.append(((j, d["k"]), f"verdicts differ: stored {d['ok']}, own {o['ok']} ({o.get('why')})"))
            elif abs(rel) > 0.01:
                flagged.append(((j, d["k"]), f"Lambda differs by {100 * rel:+.2f} %"))
            mx["Ls"], mx["Lo"] = max(mx["Ls"], d["Lam"]), max(mx["Lo"], o.get("Lam", 0))
            mx["Ms"], mx["Mo"] = max(mx["Ms"], d["sup"]), max(mx["Mo"], mo)
            mx["bs"], mx["bo"] = max(mx["bs"], d["box_rad"]), max(mx["bo"], o["in_rad"])
        rows.append(mx)
    print()
    print(f"{'row':>3} {'discs':>5} {'max Lam stored':>14} {'own':>9} {'max M stored':>12} {'own':>9} {'max box':>9} "
          f"{'own input':>9}")
    for m in rows:
        print(f"{m['j']:3d} {m['n']:5d} {m['Ls']:14.4f} {m['Lo']:9.4f} {m['Ms']:12.4g} {m['Mo']:9.4g} {m['bs']:9.2e} "
              f"{m['bo']:9.2e}")
    nos = sum(1 for x in out if x["ok_stored"])
    noo = sum(1 for x in out if x["ok_own"])
    print(f"\ncertified: stored {nos} of {len(out)}, own {noo} of {len(out)}; largest Lambda: stored "
          f"{max(x['Lam_stored'] for x in out):.4f}, own {max(x['Lam_own'] or 0 for x in out):.4f}")
    big = [x for x in out if x["rel"] == x["rel"]]
    print(f"largest |relative Lambda difference|: {max(abs(x['rel']) for x in big):.2e}")
    print(f"flagged ({len(flagged)}): " + ("; ".join(f"{k}: {v}" for k, v in flagged) if flagged else "none"))
    if OPTS.get("json"):
        with open(OPTS["json"], "w") as fh:
            json.dump(dict(discs=out, rows=rows, flagged=[[list(k), v] for k, v in flagged]), fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
