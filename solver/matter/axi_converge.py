"""Grid convergence of one strongly distorted run below D = 4 (#1335).

    python3 axi_converge.py BIN solver/matter/data/axi_converge.csv [--check] [--mutate=coarse|cut]

One run of the pulse with eps = 0.75 at D = 3.8 and p = 0.2894, close above the threshold, repeated with the nodes per
e-folding, the outer radius and the number of angular degrees changed one at a time from the base (60 nodes, radius 32,
degrees to 8, compactness 0.99 taken as a black hole).  Then three runs at radius 64 on the compactness that means
collapse: just above the amplitude where the largest compactness crosses 0.99, with the bound at 0.99 and at 0.999,
and 2e-5 further up with the bound at 0.99999.  The table gets the verdict, u, the mass at which the black hole is found
and the largest compactness.  It exits 1 with a FAIL line unless 80 nodes agree with the base to 0.01 in u and 3 % in
the mass, radius 48 and degrees to 10 and 12 agree with it to 0.001 in u and 2 % in the mass, the run under the 0.999
bound disperses after a compactness above 0.99 and the run further up collapses past 0.99999.  --mutate=coarse takes the
40-node run in place of the 80-node one and --mutate=cut the 0.99 run in place of the 0.999 one; both must fail.
--check compares with the stored table and does not write.
"""
import csv
import sys

from axi_bisect import run

P = 0.2894
NEAR = 0.28913807923
BASE = {"per": 60, "rmax": 32, "nl": 9, "p": P, "bh": 0.99}
CASES = [("base", {}), ("per40", {"per": 40}), ("per80", {"per": 80}), ("rmax16", {"rmax": 16}),
         ("rmax48", {"rmax": 48}), ("nl11", {"nl": 11}), ("nl13", {"nl": 13}),
         ("near_99", {"p": NEAR, "rmax": 64}), ("near_999", {"p": NEAR, "rmax": 64, "bh": 0.999}),
         ("further", {"p": NEAR + 2e-5, "rmax": 64, "bh": 0.99999})]
HEAD = ["case", "per", "rmax", "nl", "p", "bh", "verdict", "u", "mass", "comp"]


def main():
    mutate = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
    assert mutate in ("", "coarse", "cut"), mutate
    argv = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(argv) != 2:
        sys.exit(__doc__)
    binary, path = argv
    rows = {}
    for name, change in CASES:
        o = {**BASE, **change}
        opts = ["--n", "1.8", "--eps", "0.75", "--bh", str(o["bh"]), "--cfl", "0.4", "--local", "1", "--per",
                str(o["per"]), "--rmax", str(o["rmax"]), "--nl", str(o["nl"]), "--m", str(o["nl"] + o["nl"] // 2 + 1)]
        r = run(binary, o["p"], opts)
        rows[name] = [name, o["per"], o["rmax"], o["nl"], repr(o["p"]), o["bh"], r["verdict"], f"{float(r['u']):.6f}",
                      f"{float(r['mass']):.5e}", f"{float(r['comp']):.6f}"]
        print(*rows[name], flush=True)

    failed = []
    base = rows["base"]
    for name, du, dm in (("per80", 0.01, 0.03), ("rmax48", 0.001, 0.02), ("nl11", 0.001, 0.02),
                         ("nl13", 0.001, 0.02)):
        other = rows["per40" if mutate == "coarse" and name == "per80" else name]
        gap_u = abs(float(other[7]) - float(base[7]))
        gap_m = abs(float(other[8]) / float(base[8]) - 1)
        ok = gap_u < du and gap_m < dm and other[6] == base[6]
        failed += [] if ok else [name]
        print(f"{'ok  ' if ok else 'FAIL'} {other[0]} against the base: u by {gap_u:.1e}, mass by {100 * gap_m:.1f} %")
    near = rows["near_99" if mutate == "cut" else "near_999"]
    ok = near[6] == "dispersed" and float(near[9]) > 0.99
    failed += [] if ok else ["near miss"]
    print(f"{'ok  ' if ok else 'FAIL'} at p = {near[4]} the run is {near[6]} with compactness up to {near[9]}")
    far = rows["further"]
    ok = far[6] == "black_hole" and float(far[9]) > 0.99999
    failed += [] if ok else ["collapse"]
    print(f"{'ok  ' if ok else 'FAIL'} at p = {far[4]} the run is {far[6]} with compactness up to {far[9]}")
    if "--check" in sys.argv:
        with open(path, encoding="utf-8", newline="") as fh:
            stored = list(csv.reader(fh))[1:]
        same = len(stored) == len(rows) and all(
            s[:7] == [str(v) for v in r[:7]] and abs(float(s[7]) - float(r[7])) < 1e-4
            for s, r in zip(stored, rows.values()))
        failed += [] if same else ["stored table"]
        print(f"{'ok  ' if same else 'FAIL'} stored table")
    elif not mutate and not failed:
        with open(path, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(HEAD)
            w.writerows(rows.values())
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
