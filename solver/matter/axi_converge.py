"""Grid convergence of one strongly distorted run below D = 4 (#1335).

    python3 axi_converge.py BIN solver/matter/data/axi_converge.csv [--check] [--mutate=coarse]

One run of the pulse with eps = 0.75 at D = 3.8 and p = 0.2894, close above the threshold, repeated with the nodes per
e-folding, the outer radius and the number of angular degrees changed one at a time from the base (60 nodes, radius 32,
degrees to 8).  The table gets u and the mass at which the black hole is found.  It exits 1 with a FAIL line unless 80
nodes agree with the base to 0.01 in u and 3 % in the mass, and radius 48 and degrees to 10 and 12 agree with it to
0.001 in u and 2 % in the mass.  --mutate=coarse takes the 40-node run in place of the 80-node one and must fail.
--check compares with the stored table and does not write.
"""
import csv
import sys

from axi_bisect import run

P = 0.2894
BASE = {"per": 60, "rmax": 32, "nl": 9}
CASES = [("base", {}), ("per40", {"per": 40}), ("per80", {"per": 80}), ("rmax16", {"rmax": 16}),
         ("rmax48", {"rmax": 48}), ("nl11", {"nl": 11}), ("nl13", {"nl": 13})]
HEAD = ["case", "per", "rmax", "nl", "p", "verdict", "u", "mass"]


def main():
    mutate = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
    assert mutate in ("", "coarse"), mutate
    argv = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(argv) != 2:
        sys.exit(__doc__)
    binary, path = argv
    rows = {}
    for name, change in CASES:
        o = {**BASE, **change}
        opts = ["--n", "1.8", "--eps", "0.75", "--bh", "0.99", "--cfl", "0.4", "--local", "1", "--per", str(o["per"]),
                "--rmax", str(o["rmax"]), "--nl", str(o["nl"]), "--m", str(o["nl"] + o["nl"] // 2 + 1)]
        r = run(binary, P, opts)
        rows[name] = [name, o["per"], o["rmax"], o["nl"], P, r["verdict"], f"{float(r['u']):.6f}",
                      f"{float(r['mass']):.5e}"]
        print(*rows[name], flush=True)

    failed = []
    base = rows["base"]
    for name, du, dm in (("per80", 0.01, 0.03), ("rmax48", 0.001, 0.02), ("nl11", 0.001, 0.02),
                         ("nl13", 0.001, 0.02)):
        other = rows["per40" if mutate == "coarse" and name == "per80" else name]
        gap_u = abs(float(other[6]) - float(base[6]))
        gap_m = abs(float(other[7]) / float(base[7]) - 1)
        ok = gap_u < du and gap_m < dm and other[5] == base[5]
        failed += [] if ok else [name]
        print(f"{'ok  ' if ok else 'FAIL'} {other[0]} against the base: u by {gap_u:.1e}, mass by {100 * gap_m:.1f} %")
    if "--check" in sys.argv:
        with open(path, encoding="utf-8", newline="") as fh:
            stored = list(csv.reader(fh))[1:]
        same = len(stored) == len(rows) and all(
            s[:6] == [str(v) for v in r[:6]] and abs(float(s[6]) - float(r[6])) < 1e-4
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
