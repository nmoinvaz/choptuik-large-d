"""mu and Delta of solved states of the RT shooting solver against known values, and the constraint against M.

    python3 solver/rt/rt_shoot_table.py STATE.rts ... [--check=delta|constraint] [--bar=X] [--csv=OUT.csv]

Two checks, both by default; exit 1 when one fails.

delta: Delta = 4 pi mu + 2 pi <omega_3^+ - omega_3^->(xi = 0), formed from the state's parts in mpmath, and at D = 4 mu too,
differ from the reference by no more than the bar of the state's M (BARS, or --bar for every M) or the reference's own
error, whichever is larger. The references: at D = 4 Reiterer and Trubowitz's enclosures of mu and of K = Delta / 2
(arXiv:1203.3766, radius 1e-80, as solver/rt/mu_check.py has them); elsewhere the row of hp/data/delta_all.csv at the state's
D, and none for mu. BARS come from the constraint on M points at D = 4 (1e-8 at 32, 1e-12 at 48), whose square the error of
Delta follows, times about 100; a lower D or a state with slower harmonics needs --bar.

constraint: Omega_1^+ - Omega_1^-, which the solver does not impose, at the nodes, in f64 from rt_shoot_check.py's equations.
States whose names differ only in _M<number> form a ladder. From each M to the next it must fall at least tenfold or be
below FLOOR; a ladder of one state fails.
"""
import csv
import os
import re
import struct
import sys
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
BARS = {16: "1e-5", 24: "1e-9", 32: "1e-14", 40: "1e-17", 48: "1e-20", 64: "1e-22"}
FLOOR = 1e-12


def state(path):
    head = {}
    with open(path) as f:
        assert f.readline().strip() == "rtshoot 1", path
        for line in f:
            w = line.split()
            head[w[0]] = w[1:]
            if w[0] == "n":
                break
        z = [mp.fsum(mp.mpf(struct.unpack(">d", bytes.fromhex(v))[0]) for v in line.split()) for line in f]
    M = int(head["M"][0])
    D = mp.mpf(float(head["D"][0])) + mp.mpf(float(head["D"][1]))
    return D, M, [float(v) for v in head["nodes"]], int(head["parts"][0]), z


def reference(D):
    from mu_check import MU_RT, K_RT
    if D == 4:
        return MU_RT, 2 * K_RT, mp.mpf("1e-80"), "RT 2012"
    with open(os.path.join(HERE, "..", "..", "hp", "data", "delta_all.csv")) as f:
        for r in csv.DictReader(f):
            if float(r["D"]) == float(D):
                return None, mp.mpf(r["Delta"]), mp.mpf(r["err"]), "delta_all.csv " + r["kind"]
    return None, None, None, "none"


def constraint(path):
    from rt_shoot_check import Eqs, unpack
    D, mu, M, nodes, _, st, _ = unpack(path)
    return max(Eqs(D, mu, M).others(x, y)[0] for x, y in zip(nodes, st))


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    if not pos or set(kw) - {"csv", "bar", "check"} or kw.get("check", "delta") not in ("delta", "constraint"):
        sys.exit(__doc__)
    rows, bad, ladders = [], [], {}
    with mp.workdps(70):
        for p in pos:
            D, M, nodes, parts, z = state(p)
            mu, delta = z[-1], 4 * mp.pi * z[-1] + 2 * mp.pi * mp.fsum(z[M:2 * M]) / M
            m0, d0, err, src = reference(D)
            dig = 36 if parts <= 2 else 60
            em = None if m0 is None else mu - m0
            ed = None if d0 is None else delta - d0
            bar = mp.mpf(kw["bar"] if "bar" in kw else BARS[max(m for m in BARS if m <= M)])
            miss = [n for n, e in (("mu", em), ("Delta", ed)) if e is not None and abs(e) > max(bar, err)]
            if kw.get("check") != "constraint":
                bad += [f"{os.path.basename(p)}: {n} is off by more than {mp.nstr(max(bar, err), 2)}" for n in miss]
                bad += [f"{os.path.basename(p)}: no reference"] if d0 is None else []
            c = constraint(p)
            ladders.setdefault(re.sub(r"_M\d+", "", os.path.basename(p)), []).append((M, c))
            rows.append(dict(file=os.path.basename(p), D=mp.nstr(D, 12), M=M, nodes=len(nodes), parts=parts,
                             mu=mp.nstr(mu, dig), Delta=mp.nstr(delta, dig), mu_minus_ref="" if em is None else mp.nstr(em, 3),
                             Delta_minus_ref="" if ed is None else mp.nstr(ed, 3),
                             ref_err="" if err is None else mp.nstr(err, 2), ref=src, bar=mp.nstr(bar, 2), constraint=f"{c:.1e}"))
            r = rows[-1]
            print(f"{r['file']:32s} D {r['D']:8s} M {M:3d} nodes {len(nodes):2d} parts {parts} Delta {r['Delta']} "
                  f"dDelta {r['Delta_minus_ref'] or '-':>10s} (bar {r['bar']}, ref +- {r['ref_err'] or '-'} {src}) "
                  f"dmu {r['mu_minus_ref'] or '-'} constraint {c:.1e}{' OFF' if miss else ''}")
    if kw.get("check") != "delta":
        for name, v in ladders.items():
            v.sort()
            stuck = [f"M {a[0]} to {b[0]}" for a, b in zip(v, v[1:]) if b[1] > max(FLOOR, a[1] / 10)]
            if len(v) < 2 or stuck:
                bad.append(f"{name}: the constraint does not fall ({', '.join(stuck) or 'one M only'}): "
                           + " ".join(f"{m}:{c:.1e}" for m, c in v))
    if "csv" in kw:
        with open(kw["csv"], "w", newline="") as f:
            w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    print("\n".join(["FAIL"] + bad) if bad else "ok")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
