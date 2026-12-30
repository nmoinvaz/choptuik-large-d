#!/usr/bin/env python3
"""size_term_table.py DIR [--check] [--mutate=c]: solver/newmath/size_term_values.csv from the chain_*.json files that
`size_match.py chain` wrote into DIR (a folder of the raw-data repository), and the same table on stdout.

d|eps|/dtau = Re(lam) |eps| + Re(c) |eps|^3 for the amplitude eps of the mode in the solver's units.  A is the size in
the papers' measure (pole minus equator of the field, geometric mean over half a period of its largest value), A = k |eps|
with k = k_gm * to_papers, so c_A = c / k^2.  The size where the growth stops is A = k sqrt(-Re lam / Re c): a threshold
when Re lam < 0 (D above 3.973), an out-of-round solution when Re lam > 0.  The change of the background period is
Delta' = Delta (1 - Re(a) |eps|^2), so DeltaDelta / A^2 = -Delta Re(a) / k^2.  c is c_ell, the limit formula; c_fd is the
pole coefficient at the finite delta = 2 Re lam and differs from it by the finite-delta systematic.

With --check the file on disk is compared with the regenerated one; --mutate=c changes Re c by one per cent first, so the
check must fail."""
import csv
import glob
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "size_term_values.csv")
COLUMNS = ["D", "state", "J", "ku", "re_lam", "im_lam", "delta", "re_c_ell", "im_c_ell", "re_c_fd", "im_c_fd", "k_gm", "k_peak", "re_c_A",
           "kind", "size_A", "size_A_fd", "period", "re_a", "im_a", "shift_dd_over_A2", "shift_dd_over_A2_ell"]


def row(r, mutate):
    lam = complex(*r["lam"])
    c, cf = complex(*r["c_ell"]), complex(*r["c_fd"])
    if mutate == "c":
        c, cf = c * 1.01, cf * 1.01
    a, ae = complex(*r["a_fd"]), complex(*r["a_ell"])
    k = r["k_gm"][1] * r["to_papers"]
    kp = r["k_peak"] * r["to_papers"]

    def size(cc):
        v = -lam.real / cc.real
        return k * math.sqrt(v) if v > 0 else float("nan")

    return dict(D=r["D"], state=os.path.basename(r["state"]), J=r["J"], ku=r["ku"], re_lam=lam.real, im_lam=lam.imag, delta=r["delta"], re_c_ell=c.real,
                im_c_ell=c.imag, re_c_fd=cf.real, im_c_fd=cf.imag, k_gm=k, k_peak=kp, re_c_A=c.real / k ** 2,
                kind="threshold" if lam.real < 0 else "out of round", size_A=size(c), size_A_fd=size(cf), period=r["Delta"],
                re_a=a.real, im_a=a.imag, shift_dd_over_A2=-r["Delta"] * a.real / k ** 2,
                shift_dd_over_A2_ell=-r["Delta"] * ae.real / k ** 2)


def render(rows):
    out = [",".join(COLUMNS)]
    for r in rows:
        out.append(",".join(f"{r[c]:.10g}" if isinstance(r[c], float) else str(r[c]) for c in COLUMNS))
    return "\n".join(out) + "\n"


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    mutate = "c" if "--mutate=c" in sys.argv else None
    files = sorted(glob.glob(os.path.join(args[0], "**", "chain_*.json"), recursive=True))
    rows = sorted((row(json.load(open(f)), mutate) for f in files), key=lambda r: (-r["D"], r["J"]))
    print("| D | J | Re lam | Re c_ell | Re c_fd | Re c_A | size_A | kind | DeltaDelta/A^2 |\n|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['D']:g} | {r['J']} | {r['re_lam']:+.6f} | {r['re_c_ell']:+.4g} | {r['re_c_fd']:+.4g} | {r['re_c_A']:+.4g} "
              f"| {r['size_A']:.4g} | {r['kind']} | {r['shift_dd_over_A2']:+.4g} |")
    text = render(rows)
    if "--check" in sys.argv:
        with open(OUT) as f:
            same = f.read() == text
        print("size_term_values.csv", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(OUT, "w") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
