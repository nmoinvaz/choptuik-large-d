"""Tables for notes/FACTORED_FORM_S.md section 11 from the JSON files of `join2_mp.py --solve --out=PREFIX` (#1128).

    python3 join2_table.py DIR [--prefix=M] [--mutate=rank]

Per file: M, D, the horizon element's form (ks, a), Newton steps and residual, Delta_M - Delta of the ladder, the scaled singular
values' count below 1e-30 of the largest (the null space), the weakest value above that gap, the smallest value (kappa from it),
Delta's share of the null space, and the two perturbed starts. --mutate=rank counts the null space at a cut of 1e+0 instead of
1e-30: the table's rank column must then disagree with the run's own (the check exits 1).

Exit status 1 when a file's own null count differs from the count from its singular values at the cut.
"""
import glob
import json
import os
import sys


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    cut = 1.0 if opt.get("mutate") == "rank" else 1e-30
    d = args[0]
    bad = 0
    hdr = ("file", "M", "D", "ks", "bits", "steps", "max F", "Delta_M - Delta", "null", "2M+1", "weakest above gap",
           "sigma_min", "Delta share of null", "pert 1e-3 LU dist", "pert 1e-6 LU dist", "scan 1e-1 F")
    print(" | ".join(hdr))
    for f in sorted(glob.glob(os.path.join(d, opt.get("prefix", "") + "*.json"))):
        r = json.load(open(f))
        if "sigma_scaled" not in r:
            continue
        s = [float(x) for x in r["sigma_scaled"]]
        nn = sum(1 for x in s if x < cut * s[0])
        ok = nn == r.get("nnull", nn)
        bad += not ok
        L = len(s)
        above = s[L - nn - 1] if nn < L else float("nan")
        pr = r.get("perturbed", {})
        sc = r.get("delta_scan", {})
        print(" | ".join([os.path.basename(f)[:-5], str(r["M"]), "%g" % r["D"], str(r["ks"]), str(r["bits"]), str(r["steps"]),
                          "%.1e" % r["F"], "%.3e" % r["dDelta"], "%d%s" % (nn, "" if ok else " (run: %d)" % r.get("nnull", -1)),
                          str(2 * r["M"] + 1), "%.3e" % above, "%.2e" % s[-1],
                          "%.4f of %d" % (r["weak"].get("delta_null", float("nan")), nn) if nn else "-",
                          "%.2e (start %.1e)" % (pr["1e-3"]["lu"]["dist"], pr["1e-3"]["start_dist"]) if "1e-3" in pr else "-",
                          "%.2e (start %.1e)" % (pr["1e-6"]["lu"]["dist"], pr["1e-6"]["start_dist"]) if "1e-6" in pr else "-",
                          "%.1e" % sc["1e-1"]["F"] if "1e-1" in sc else "-"]))
    print("null counts agree with the runs' own: %s" % ("yes" if not bad else "NO (%d files)" % bad))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
