#!/usr/bin/env python3
"""The held-bias rows of #1088 against the full system at the same D, through the ladder band (F452's D 2828 clause).

F452 says the held row at D 2828 lies 4.6e-8 above its full row, unexplained. The held-bias row there (delta_replaced.csv,
kind direct, M 32, I1088-dh370/L2828) is at D 2828.4271247461903 (2000 sqrt 2), and the full row (delta_all.csv, kind direct,
M 48, I1098-mac-a/ladder_records/D2828) at D 2828.0. For each held-bias row of the tables this script takes the full system's
value at the same D, which is the ladder fit's (predict.py on the ladder records): the ladder_fit row of delta_all.csv at that D,
or the row of ladder_fit_band.csv where the table has none (its use "open" rows). It prints held - full.

    cd hp && python3 i1087/held_offset.py [RECORDS] [--fine=JSONL] [--mutate=D|band|plant]

D is read as AGENTS.md "Stored D" says: the direct and ladder_fit rows at the exact decimal of their D string
(Fraction(Decimal(s))), and a held row is paired only with a value at the same D. A table's parts are read with dd_parts.total,
the band file's Delta (an mp.nstr decimal) as a decimal, at 60 digits.

RECORDS (RAW/I1098-mac-a/ladder_records) re-evaluates the ladder fit at each held row's D as band_check.py does.
--fine=JSONL reads the fine-mesh record at D 2828.0 (raw I1088-mac-a/form_s/fine2828/direct_s.jsonl, a held solve marked
invalid on 2026-11-25) against the full row at its own D. Information only: it is not a check.

Checks: H1 (planted) a held row made of the exact parts of the full value at its D minus 4.5e-10 reads -4.5e-10 to 1e-30;
H2 every held-bias row is paired with a full value at its own D, and the pairing is exact: the strings 2828.4271247461903 and
2828.42712474619030 are one D, 2828.4271247461903 and 2828.4271247461904 are two; H3 where both exist, the table's ladder_fit
row equals ladder_fit_band.csv's value to 1e-30, and with RECORDS the re-evaluated fit equals it to 1e-30 too.
Controls, each must exit 1: --mutate=D pairs the D 2828.43 held row with the full row of D 2828.0 (H2 fails, and the offset it
prints is that of the two D); --mutate=band moves the table's ladder_fit value at D 2828.43 by 1e-25 (H3 fails); --mutate=plant
reads H1's planted parts as their decimal text (dd_parts.text_total), which misses the doubles (H1 fails).
Exit 0 when every check passes, 1 otherwise.
"""
import csv
import json
import os
import sys
from decimal import Decimal
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
DATA = os.path.join(HP, "data")
TOL = 1e-30                                          # band_check.py's
PLANT = Decimal("4.5e-10")
D_FAR = "2828.4271247461903"                         # the held row of F452's clause, and its full row's D
D_NEAR = "2828.0"
sys.path[:0] = [HP, HERE]
import mpmath as mp  # noqa: E402
import dd_parts  # noqa: E402


def dexact(s):
    """a direct or ladder_fit row's D: the exact decimal of its string (AGENTS.md, "Stored D")"""
    return Fraction(Decimal(s))


def table(name):
    return list(csv.DictReader(open(os.path.join(DATA, name))))


def split4(v):
    """four doubles whose exact sum is the Fraction v to about 2^-212 of it, as the repr texts a table stores"""
    out = []
    for _ in range(4):
        q = float(v)
        out.append(repr(q))
        v -= Fraction(q)
    return dict(zip(dd_parts.QD, out))


def main(argv):
    opt = dict((a[2:] + "=").split("=")[:2] for a in argv if a.startswith("--"))
    args = [a for a in argv if not a.startswith("--")]
    mutate = opt.get("mutate", "")
    if len(args) > 1 or mutate not in ("", "D", "band", "plant"):
        raise SystemExit(__doc__)
    mp.mp.dps = 60
    every = table("delta_all.csv")
    held = [r for f in ("delta_all.csv", "delta_replaced.csv") for r in table(f)
            if r["kind"] == "direct" and r["err_kind"].startswith("held bias")]
    fits = {dexact(r["D"]): r for r in every if r["kind"] == "ladder_fit"}
    band = {dexact(r["D"]): r for r in table("ladder_fit_band.csv")}
    full_direct = {dexact(r["D"]): r for r in every if r["kind"] == "direct" and not r["err_kind"].startswith("held bias")}
    checks = {}

    def full_at(D):
        """(value, E, source) of the full system at the exact D, or None"""
        if D in fits:
            v = dd_parts.total(fits[D])
            if mutate == "band" and fits[D]["D"] == D_FAR:
                v += mp.mpf("1e-25")
            return v, float(band[D]["E"]) if D in band else None, "delta_all.csv ladder_fit"
        if D in band:
            return mp.mpf(band[D]["Delta"]), float(band[D]["E"]), f"ladder_fit_band.csv (use {band[D]['use']})"
        return None

    # H3: the table's ladder_fit rows against the band file, and with RECORDS against the fit re-evaluated
    h3 = []
    for r in held:
        D = dexact(r["D"])
        if D in fits and D in band:
            h3.append((r["D"], "table - band file", float(full_at(D)[0] - mp.mpf(band[D]["Delta"]))))
    if args:
        sys.argv = [sys.argv[0]]                     # predict.py and ladder_fit.py read argv when imported
        import predict as P                          # sets ladder_fit's precision, so before it
        import ladder_fit as LF
        from flint import arb
        targets = [r for r in held if full_at(dexact(r["D"])) is not None]
        P.TARGETS[:] = [mp.mpf(r["D"]) for r in targets]
        pts = LF.full_points([args[0]])
        L = sorted(pts)
        O, OT = P.ops_all(L, [arb(1) / arb(pts[d][1]) for d in L])
        real = P.predict_real(L, [LF.a(pts[d][0]) for d in L], [pts[d][1] for d in L], O, OT)
        if real is None:
            raise SystemExit("the rule quotes nothing")
        mp.mp.dps = 60
        for r, t in zip(targets, P.TARGETS):
            fit = real["at"][mp.nstr(t, 10)]["value"].mid()
            h3.append((r["D"], "fit re-evaluated - used", float(fit - arb(mp.nstr(full_at(dexact(r["D"]))[0], 60)))))
    checks["H3"] = bool(h3) and all(abs(d) <= TOL for _, _, d in h3)

    print("held-bias row - full system at the same D (the ladder fit)")
    print(f"  {'D':20s} {'held source':36s} {'full value from':38s} {'held - full':>12s} {'of held err':>11s} {'E of fit':>9s}")
    pairs = []
    for r in held:
        D = dexact(r["D"])
        if mutate == "D" and r["D"] == D_FAR:
            f = full_direct[dexact(D_NEAR)]
            got = (dd_parts.total(f), None, f"delta_all.csv direct at D {f['D']}")
            pairs.append((D, dexact(f["D"])))
        else:
            got = full_at(D)
            if got is None:
                pairs.append((D, None))
                print(f"  {r['D']:20s} {r['source']:36s} no full value at this D")
                continue
            pairs.append((D, D))
        off = dd_parts.total(r) - got[0]
        E = f"{got[1]:.1e}" if got[1] is not None else "-"
        print(f"  {r['D']:20s} {r['source']:36s} {got[2]:38s} {float(off):+.3e} {float(off) / float(r['err']):+11.2f} {E:>9s}")
    for d, label, diff in h3:
        print(f"  H3 at D {d}: {label} {diff:+.1e}")

    # H2: each pairing at one D, and the exact-decimal rule on planted strings
    rule = dexact("2828.4271247461903") == dexact("2828.42712474619030") and dexact("2828.4271247461903") != dexact("2828.4271247461904")
    checks["H2"] = rule and all(b is not None and a == b for a, b in pairs)
    bad = [(a, b) for a, b in pairs if b is None or a != b]
    for a, b in bad:
        print(f"  H2: a held row at D {float(a)} is paired with " + ("nothing" if b is None else f"a value at D {float(b)}, {float(a - b):+.4f} away"))

    # H1 (planted): the full value at D_FAR as exact parts, minus PLANT, read back through the same subtraction
    src = fits[dexact(D_FAR)]
    v = sum((Fraction(float(src[k])) for k in dd_parts.QD if src[k] != ""), Fraction(0)) - Fraction(PLANT)
    plant = split4(v)
    read = dd_parts.text_total if mutate == "plant" else dd_parts.total
    got = read(plant) - dd_parts.total(src)
    checks["H1"] = abs(got + mp.mpf(str(PLANT))) <= TOL
    print(f"H1 planted held row {PLANT} below the fit at D {D_FAR}: reads {float(got):+.6e}, miss {float(got + mp.mpf(str(PLANT))):.1e}"
          f"{' (mutated: decimal text)' if mutate == 'plant' else ''}: {'PASS' if checks['H1'] else 'FAIL'}")
    print(f"H2 every held row paired at its own D, exact decimals: {'PASS' if checks['H2'] else 'FAIL'}")
    print(f"H3 {len(h3)} comparisons of the full value within {TOL:g}: {'PASS' if checks['H3'] else 'FAIL'}")

    if "fine" in opt:
        rec = json.loads(open(opt["fine"]).readline())
        D = dexact(rec["D_str"])
        f = full_direct.get(D)
        val = mp.fsum(mp.mpf(x) for x in rec["Delta_parts"])      # JSON numbers are doubles
        print(f"fine-mesh record ({opt['fine']}): D {rec['D_str']}, system {rec['system']}, M {rec['M']}, valid {rec['valid']}; "
              + (f"minus the full row at the same D ({f['source']}): {float(val - dd_parts.total(f)):+.3e}" if f else "no full row at its D"))
    return 0 if all(checks.values()) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
