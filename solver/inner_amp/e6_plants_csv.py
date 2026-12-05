#!/usr/bin/env python3
"""#668 stage 1: the frozen E6 estimator's 35-plant run (I668-rpi5/plants.json) as two CSVs.

    python3 e6_plants_csv.py PLANTS.json OUTDIR [--mutate=c1bar]

Writes OUTDIR/e6_plants.csv (one row per plant: kind, node, far end, estimate, error, spread, noise on the two draw sets,
members counted, and the C1, C3 and C3' verdicts recomputed with the frozen bounds 0.02, 0.01, 0.01) and
OUTDIR/e6_members.csv (one row per plant and member: degrees, lp, equations in surplus nu, chi2, chi2/nu, whether the
gate counted it, its zero and that zero's distance from the plant's far end). The recomputed C1 and C3 failure lists must equal
the lists stored in the JSON's verdict (exit 1 otherwise); --mutate=c1bar moves the C1 bar to 0.03 and must therefore exit 1.
Reads numbers only; nothing is estimated here.
"""
import csv
import json
import math
import os
import sys

C1, C3 = 0.02, 0.01
KEYS = ("C1", "C3")


def main(argv):
    pos = [a for a in argv if not a.startswith("--")]
    mut = next((a.split("=", 1)[1] for a in argv if a.startswith("--mutate=")), None)
    c1 = 0.03 if mut == "c1bar" else C1
    src, out = pos[0], pos[1]
    d = json.load(open(src))
    plants, ver = d["plants"], d["verdict"]
    rows, mem, fails = [], [], {"C1": [], "C3": [], "C3p": []}
    for name, p in plants.items():
        ms = p["members"]
        counted = [m for m in ms if m["counted"]]
        err, nz, nzf = float(p["error"]), float(p["noise"]), float(p["noise_fresh"])   # "inf" is stored as a string
        ok1, ok3, ok3p = err <= c1, nz <= C3, nzf <= C3
        for key, ok in (("C1", ok1), ("C3", ok3), ("C3p", ok3p)):
            if not ok:
                fails[key].append(name)
        rows.append(dict(plant=name, set=p["set"], kind=p["kind"], wf=p["wf"], R=p["R"], dex=p["dex"], stretch=p["stretch"],
                         P1_re=p["P1"][0], P1_im=p["P1"][1],
                         est_re=p["estimate"][0] if p["estimate"] else "", est_im=p["estimate"][1] if p["estimate"] else "",
                         error=err, spread=p["spread"], noise=nz, noise_fresh=nzf,
                         members=len(ms), counted=len(counted), C1="pass" if ok1 else "FAIL", C3="pass" if ok3 else "FAIL",
                         C3p="pass" if ok3p else "FAIL", seconds=p.get("seconds", "")))
        for m in ms:
            nu = m["nu"]
            dist = math.hypot(m["t"][0] - p["P1"][0], m["t"][1] - p["P1"][1]) if m["t"] else ""
            mem.append(dict(plant=name, kind=p["kind"], degs="/".join(str(x) for x in m["degs"]), lp=m["lp"], nu=nu,
                            chi2=m["chi2"], chi2_over_nu=(m["chi2"] / nu if nu else ""), counted=int(m["counted"]),
                            t_re=m["t"][0] if m["t"] else "", t_im=m["t"][1] if m["t"] else "", dist_from_P1=dist))
    os.makedirs(out, exist_ok=True)
    for name, rr in (("e6_plants.csv", rows), ("e6_members.csv", mem)):
        with open(os.path.join(out, name), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rr[0]))
            w.writeheader()
            w.writerows(rr)
        print(f"{name}: {len(rr)} rows")
    stored1, stored3, stored3f = sorted(ver["C1_fail"]), sorted(ver["C3_fail"]), sorted(ver["C3f_fail"])
    ok = sorted(fails["C1"]) == stored1 and sorted(fails["C3"]) == stored3 and sorted(fails["C3p"]) == stored3f
    print(f"C1 fails {len(fails['C1'])} (stored {len(stored1)}), C3 fails {len(fails['C3'])} (stored {len(stored3)}), "
          f"C3' fails {len(fails['C3p'])} (stored {len(stored3f)}); recomputed lists {'equal' if ok else 'DIFFER from'} the stored verdict "
          f"(mutate {mut})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
