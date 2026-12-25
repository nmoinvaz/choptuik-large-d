"""Verify a centre of nk_cut_second.py on a finer grid 2^-S, to shrink its radius r_min (#360).

    python3 every_m_fine.py CENTRE.json OUT_CENTRE.json --S 160 --Jw 200 --csv data/nk_cut_second_fine.csv [--mutate wshift]

The centre is moved from its grid to 2^-S exactly, polished 3 steps (nk_cut_second.polish) and verified by
nk_cut_second.verify with the probe. The program's own S is a module constant; this file sets it and nothing else, so
the program's text and sha256 are unchanged. It writes the program's CSV row plus S. Exit 1 if the centre does not
close or the probe fails, and with --mutate (wshift, ainv, drop, early, late: the program's own).
r_min of the S = 128 table is set by the grid (the weighted block residual, about 1e-38 times weights up to 3e6), not by
the block.
"""
import argparse, json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nk_cut_second as N


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("src"); ap.add_argument("dst"); ap.add_argument("--S", type=int, default=160); ap.add_argument("--Jw", type=int, default=200)
    ap.add_argument("--csv", required=True); ap.add_argument("--mutate", default=None, choices=["wshift", "ainv", "drop", "early", "late"])
    a = ap.parse_args()
    d = json.load(open(a.src)); assert a.S >= d["S"]; sh = 1 << (a.S - d["S"])
    g = lambda k: np.array([[int(x) * sh for x in row] for row in d[k]], dtype=object)
    N.S = a.S
    cen = N.Centre(d["M"], (g("Yre"), g("Yim")), (g("cre"), g("cim")), int(d["w"]) * sh)
    cen = N.polish(cen, 4.0, 3, True)
    N.save(cen, a.dst)
    r = N.verify(cen, 4.0, 16.0, a.Jw, mutate=a.mutate, probe=3, out=a.dst.replace(".json", "_verify.json"))
    if not r["ok_all"]: print("FAIL: does not close, or the probe fails"); return 1
    up, down = N.ROUND_CEILING, N.ROUND_FLOOR
    head = ("M,Delta,Delta_radius,omega_over_omega_inf,omega_radius,A_center,radius_zero,radius_unique,radius_unique_without_c,Z,Y0,"
            "block_size,block_powers,window_powers,S,program_sha256")
    row = ",".join(map(str, [d["M"], *r["Delta_csv"], *r["ratio_csv"], f"{r['A']:.15f}", N.sig(r["rmin"], up), N.sig(r["rmax"], down),
                             N.sig(r["r_original"], down), N.sig(r["Z"]["Z"], up), N.sig(r["Y0"], up), r["n"], r["JB"], r["Jw"], a.S, N.sha256()]))
    lines = [l for l in open(a.csv).read().splitlines()[1:] if not l.startswith(f"{d['M']},")] if os.path.exists(a.csv) else []
    rows = sorted(lines + [row], key=lambda l: int(l.split(",")[0]))
    with open(a.csv, "w") as h: h.write(head + "\n" + "\n".join(rows) + "\n")
    print(f"M {d['M']}: r_min {r['rmin']:.3e}, Z {r['Z']['Z']:.4f}; row written to {a.csv}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
