#!/usr/bin/env python3
"""low_pair.py: the slowest growing pair of the test field on echoing solutions at D = infinity (#1326).

The pair is written lam +- i w: lam is the test field's rate (a spherical mode has L = lam + 2) and w its frequency.  The stored values are those of
solver/inner_conv/data/mode_field.csv (solutions 2 to 11) and solver/newmath/chain_high.csv (12 and 15).

    low_pair.py forecast [--check] [--mutate=data]    five fits through the stored values of solutions 6 to 15, evaluated at 16 to 30, to
                                                      solver/newmath/low_pair_forecast.csv; --check recomputes and compares, and must fail with --mutate=data
    low_pair.py solve STATE --solution=K --J= --M= --start=LAM,FREQ --out=DIR [--cache=DIR] [--tj=0.7] [--tj_check=0.85] [--pair2=LAM,FREQ] [--tag=] [--mutate=term]
                                                      one root of solver/inner_conv/mode_field_dd.py's pencil by Newton in double-double, at two radial
                                                      scalings, to a JSON record in DIR; --mutate=term leaves a term out of the pencil

STATE is a state of the ladder; the block keeps the powers 0..J and the odd harmonics up to M of the field.  The spread of the five fits is a spread over fit
choices, not an error bar.  Numerical evidence, not a certificate.
"""
import csv
import json
import math
import os
import resource
import sys
import time
from decimal import Decimal, localcontext

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path[:0] = [os.path.join(ROOT, "solver", "proof"), os.path.join(ROOT, "solver", "inner_conv")]
OPT = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPT.get("mutate", "")
FORECAST = os.path.join(HERE, "low_pair_forecast.csv")
TARGETS = (16, 18, 20, 22, 25, 30)
FORMS = dict(
    lnk=lambda k, w: [1.0, math.log(k), 1.0 / k],
    invk=lambda k, w: [1.0, 1.0 / k, 1.0 / k ** 2],
    invw=lambda k, w: [1.0, 1.0 / w, 1.0 / w ** 2],
    lnw=lambda k, w: [1.0, math.log(w), 1.0 / w],
    sqrtk=lambda k, w: [1.0, k ** -0.5, 1.0 / k],
)


def say(*a):
    print(*a, flush=True)


def table(*path):
    with open(os.path.join(ROOT, *path), newline="") as f:
        return list(csv.DictReader(f))


def omegas():
    return {int(r["solution"]): float(r["omega"]) for r in table("solver", "inner_conv", "data", "ladder_law_states.csv")}


def stored():
    """{solution: (lam, w)} of the slowest growing pair"""
    out = {}
    for r in table("solver", "inner_conv", "data", "mode_field.csv"):
        k, lam, w = int(r["solution"]), float(r["rate_re"]) - 2, float(r["rate_im"])
        if r["role"] == "spherical" and lam > 1e-3 and w > 1e-3 and (k not in out or lam < out[k][0]):
            out[k] = (lam, w)
    for r in table("solver", "newmath", "chain_high.csv"):
        if r["pair"] == "1":
            out[int(r["solution"])] = (float(r["rate"]) - 2, float(r["swing"]))
    return out


def forecast_rows():
    import la
    known, om = stored(), omegas()
    if MUT == "data":
        known[10] = (known[10][0] + 1e-3, known[10][1])
    use = sorted(k for k in known if k >= 6)
    rows = []
    for name, form in FORMS.items():
        design = [form(k, om[k]) for k in use]
        fits = [la.lstsq(design, [known[k][i] for k in use], cov=False).x for i in (0, 1)]
        miss = max(abs(sum(c * b for c, b in zip(fits[0], form(k, om[k]))) - known[k][0]) for k in use)
        for k in TARGETS:
            lam, w = (float(sum(c * b for c, b in zip(x, form(k, om[k])))) for x in fits)
            rows.append([name, str(k), f"{lam:.5f}", f"{w:.5f}", f"{miss:.1e}"])
        zero = next((k for k in range(16, 51) if sum(c * b for c, b in zip(fits[0], form(k, om[k]))) < 0), None)
        rows.append([name, "first_negative", "" if zero is None else str(zero), "", ""])
    return rows


def write(path, head, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)


def forecast():
    rows = forecast_rows()
    head = ["form", "solution", "lam", "freq", "largest_miss_on_6_to_15"]
    if "check" in OPT:
        with open(FORECAST, newline="") as f:
            old = list(csv.reader(f))
        ok = old == [head] + rows
        say("PASS" if ok else "FAIL", "forecast against", os.path.relpath(FORECAST, ROOT))
        return 0 if ok else 1
    write(FORECAST, head, rows)
    for r in rows:
        say(*r)
    return 0


def decimals(z4):
    """a double-double complex [re_hi, re_lo, im_hi, im_lo] as two strings of 20 places"""
    with localcontext() as c:
        c.prec = 50
        return [f"{Decimal(z4[i]) + Decimal(z4[i + 1]):.20f}" for i in (0, 2)]


def solve(path):
    import mode_field_dd as mfd
    t0 = time.time()
    k, J, M = int(OPT["solution"]), int(OPT["J"]), int(OPT["M"])
    scales = [float(OPT.get("tj", 0.7)), float(OPT.get("tj_check", 0.85))]
    S = mfd.FieldDD(path, J, M, cache=OPT.get("cache"), factor_kind="dd")
    say(f"block ({J}, {M}), order {S.N}, omega {S.omega!r}, arrays in {time.time() - t0:.0f} s")
    pair = lambda text: complex(*(float(v) for v in text.split(",")))
    wanted = [("pair1", pair(OPT["start"]), scales), ("zero", 0.002 + 0.001j, scales[:1])]      # lam = 0 is exact: how far off it comes out is the block's own error
    if "pair2" in OPT:
        wanted.append(("pair2", pair(OPT["pair2"]), scales[:1]))
    runs = []
    for name, z, tjs in wanted:
        for tj in [s for s in tjs if s]:
            t = time.time()
            z, step = S.newton(z, tj, MUT)
            lam, freq = decimals(S.root)
            runs.append(dict(root=name, tj=tj, lam=lam, freq=freq, last_step=step, residual=S.stats["residual"],
                             factorizations=S.stats["factorizations"], seconds=time.time() - t))
            say(f"{name} tj {tj}: lam {lam} freq {freq}, step {step:.1e}, {S.stats['factorizations']} factorizations, {time.time() - t:.0f} s")
            z = complex(float(lam), float(freq))
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)
    ok = all(r["last_step"] < 1e-12 for r in runs)
    res = dict(solution=k, state=os.path.basename(path), state_sha256=S.sha, J=J, M=M, omega=S.omega, a=S.a, bits=S.S.prec, radius=S.S.radius,
               start=OPT["start"], start_pair2=OPT.get("pair2"), mutate=MUT, runs=runs, seconds=time.time() - t0, peak_gb=rss, ok=ok)
    stem = f"n{k}_{os.path.splitext(res['state'])[0]}_J{J}_M{M}" + "".join("_" + v for v in (OPT.get("tag", ""), MUT) if v)
    os.makedirs(OPT["out"], exist_ok=True)
    with open(os.path.join(OPT["out"], stem + ".json"), "w") as f:
        json.dump(res, f, indent=1)
    say(("PASS " if ok else "FAIL ") + stem + f", {res['seconds']:.0f} s, {rss:.2f} GB")
    return 0 if ok else 1


def main():
    if ARGS[:1] == ["forecast"]:
        return forecast()
    if ARGS[:1] == ["solve"]:
        return solve(ARGS[1])
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
