#!/usr/bin/env python3
"""large_d_period.py: the echo period of a solution at any D from the coefficients w_j of large_d_series.py, and its test against every solved point.

w(e) = 2 pi / Delta = sum_j w_j e^j, e = 1/(D - 2), has its nearest singular point at e = -A (a square root, large_d_series.csv's column `sing` gives n = -1/A).  The e-plane cut
along e <= -A and e >= 1 (D <= 3) goes to the unit disc by z = (t - 1)/(t + 1), t = sqrt((e + A)/((1 - e) A)).  The series in z of N coefficients is replaced by five fractions of polynomials
[N/2, N/2 - 1 - m], m = 0..4 (Pade).  The period is 2 pi over their median.  `spread` is the relative range of ten fractions, these five and the five of the second truncation's
coefficients (column w2): a range over ten choices, not a bound.  The five alone miss the errors of the last coefficients, which the sum magnifies at low D.

    large_d_period.py table SOL:SING:TERMS:A.json:B.json ...     write data/large_d_series.csv: the coefficients of run A, those of run B, another truncation, and their relative difference
    large_d_period.py value SOL D ...                               the period at any D > 3 with its spread
    large_d_period.py point SOL [TOP]                               the nearest singular point n = 1/e and its exponent, from the ratios of the last orders up to TOP
    large_d_period.py test [--write] [--mutate=drop|swap|sing]      the derived period against every solved row of hp/data/solutions_all_D.csv; exit 1 on a row outside its bar
                                                                    --write stores data/large_d_period_test.csv
The bar of a row: the spread, plus 3 times the stored error (a distance between two solves, not a bound; 2e-10 where none is stored), plus half a unit of the last digit of the stored
Delta, plus the change of Delta over one unit of D's last digit where D is a rounded number (6 decimals or more; delta_all.csv's rows with 5 have a dropped zero).  Rows with D < 74 of delta_all.csv
were solved at D as a double (AGENTS.md, "Stored D"), so the nearer of both readings counts there.  OPEN lists the rows that disagree and stay unexplained; any other row outside its bar is a FAIL."""
import csv, json, os, sys
from decimal import Decimal
from mpmath import mp, mpf, matrix, lu_solve, pi, sqrt, nstr

HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, "data"); ROOT = os.path.dirname(os.path.dirname(HERE)); DPS = 60
KW = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--") and "=" in v); FLAG = {v[2:] for v in sys.argv[1:] if v.startswith("--") and "=" not in v}; ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
OPEN = {(3, "46"), (3, "47"), (4, "20")}
HEAD = ["solution", "order", "w", "agree", "sing", "terms", "M", "J", "a", "M2", "J2", "a2", "w2"]


def recast(w, A):
    """the coefficients in z of sum_j w_j e(z)^j"""
    n = len(w); num, den = [mpf(0)] * n, [mpf(0)] * n
    for k, (p, m) in enumerate(zip((1, 2, 1), (1, -2, 1))): num[k], den[k] = A * p - A * m, m + A * p
    e = [mpf(0)] * n
    for k in range(n): e[k] = (num[k] - sum(den[i] * e[k - i] for i in range(1, min(k, 2) + 1))) / den[0]
    out, pw = [mpf(0)] * n, [mpf(1)] + [mpf(0)] * (n - 1)
    for j in range(n):
        for k in range(j, n): out[k] += w[j] * pw[k]
        pw = [sum((e[i] * pw[k - i] for i in range(1, k + 1)), mpf(0)) for k in range(n)]
    return out


def fraction(c, L, M):
    G, b = matrix(M, M), matrix(M, 1)
    for i in range(M):
        b[i] = -c[L + 1 + i]
        for j in range(M): G[i, j] = c[L + i - j] if L + i - j >= 0 else 0
    q = [mpf(1)] + list(lu_solve(G, b)); return [sum(q[j] * c[i - j] for j in range(min(i, M) + 1)) for i in range(L + 1)], q


class Period:
    def __init__(s, k, rows=None, mutate=None):
        mp.dps = DPS; rows = [r for r in (rows or csv.DictReader(open(os.path.join(DATA, "large_d_series.csv")))) if int(r["solution"]) == k]
        N = int(rows[0]["terms"]); s.A = -1 / mpf(rows[0]["sing"]); s.P = []
        if mutate == "sing": s.A *= -mpf("0.2")
        for col in ("w", "w2"):
            w = [mpf(r[col]) for r in rows[:N]]
            if mutate == "drop": w[2] = mpf(0)
            if mutate == "swap": w[4], w[5] = w[5], w[4]
            c = recast(w, s.A); s.P += [fraction(c, N // 2, N - 1 - N // 2 - m) for m in range(5)]

    def __call__(s, D):
        e = 1 / (mpf(D) - 2); t = sqrt((e + s.A) / ((1 - e) * s.A)); z = (t - 1) / (t + 1); at = lambda a: sum(x * z ** i for i, x in enumerate(a))
        r = [2 * pi * at(q) / at(p) for p, q in s.P]; mid = sorted(r[:5], key=lambda x: x.real)[2]; r.sort(key=lambda x: x.real); return mid, abs(r[-1] - r[0]) / abs(mid)


def table():
    mp.dps = DPS; out = []
    for v in ARGS[1:]:
        k, sing, terms, *files = v.split(":"); a = json.load(open(files[0])); b = json.load(open(files[1])) if len(files) > 1 else None
        for j, w in enumerate(a["w"]):
            agree = f"{float(abs(mpf(w) / mpf(b['w'][j]) - 1)):.1e}" if b and j < len(b["w"]) else ""
            out.append([k, j, w, agree, sing, terms, a["M"], a["J"], f"{float(mpf(a['a'])):.6g}"] + ([b["M"], b["J"], f"{float(mpf(b['a'])):.6g}", b["w"][j] if j < len(b["w"]) else ""] if b else ["", "", "", ""]))
    with open(os.path.join(DATA, "large_d_series.csv"), "w", newline="") as h: csv.writer(h, lineterminator="\n").writerows([HEAD] + out)
    print(len(out), "coefficients of solutions", " ".join(sorted({r[0] for r in out})))


def point(k, top):
    """w ~ (1 - e/e_s)^g near e_s = 1/n_s, so w_j / w_(j-1) = n_s (1 - (1 + g)/j + ...): p unknowns through the last p ratios, p = 3..7"""
    mp.dps = DPS; w = [mpf(r["w"]) for r in csv.DictReader(open(os.path.join(DATA, "large_d_series.csv"))) if int(r["solution"]) == k][: top + 1]; got = []
    for last in (len(w) - 5, len(w) - 3, len(w) - 1):
        for p in range(3, 8):
            G, b = matrix(p, p), matrix(p, 1)
            for i in range(p):
                j = last - i; b[i] = w[j] / w[j - 1]
                for q in range(p): G[i, q] = mpf(1) / mpf(j) ** q
            x = lu_solve(G, b); got.append((float(x[0]), float(-x[1] / x[0] - 1)))
    got.sort(); n = [g[0] for g in got]; g = sorted(g[1] for g in got); print(f"solution {k}, orders to {len(w) - 1}: n = {n[7]:.4f} ({n[0]:.4f} to {n[-1]:.4f}), D = {n[7] + 2:.4f}, exponent {g[7]:.4f} ({g[0]:.4f} to {g[-1]:.4f})")


def number(t):
    try: return abs(float(t))
    except ValueError: return 0.0


def test():
    mut = KW.get("mutate"); series = list(csv.DictReader(open(os.path.join(DATA, "large_d_series.csv")))); out, bad = [], 0
    for k in sorted({int(r["solution"]) for r in series}):
        P = Period(k, series, mut); n = worst = 0; missed = []
        for r in csv.DictReader(open(os.path.join(ROOT, "hp", "data", "solutions_all_D.csv"))):
            if r["solution"] != str(k) or r["best"] != "1" or r["grade"] != "solved" or r["D"] == "inf" or float(r["D"]) < 3.04: continue
            v, sp = P(r["D"])
            if sp > 0.01: continue
            d = Decimal(r["D"]); places = -d.as_tuple().exponent; places += r["source"] == "delta_all.csv" and places == 5; ulp = 10.0 ** -places if places >= 6 else 0.0
            slope = float(abs(P(mpf(r["D"]) * mpf("1.0001"))[0] - v)) / (float(d) * 1e-4); S = mpf(r["Delta"]); err = number(r["error"])
            if r["source"] == "delta_all.csv" and d < 74: v = min(v, P(mpf(float(r["D"])))[0], key=lambda x: abs(x - S))
            off = float(abs(v / S - 1)); bar = float(sp) + (3 * err or 2e-10) / float(S) + (ulp * slope + 0.5 * 10.0 ** Decimal(r["Delta"]).as_tuple().exponent) / float(S); ok = off <= bar; n += 1
            out.append([k, r["D"], nstr(S, 25), r["error"], nstr(v, 25), f"{float(sp):.1e}", f"{off:.1e}", f"{bar:.1e}", "yes" if ok else "no"])
            if not ok: missed.append(f"{r['D']} ({off:.0e}, bar {bar:.0e}, {r['source']})")
        bad += sum((k, m.split()[0]) not in OPEN for m in missed); print(f"solution {k}: {n} solved points from D {min((float(r[1]) for r in out if r[0] == k), default=0):g} up, {n - len(missed)} within their bars" + ("" if not missed else "; outside: " + "; ".join(missed[:12])))
    if "write" in FLAG and not mut:
        with open(os.path.join(DATA, "large_d_period_test.csv"), "w", newline="") as h: csv.writer(h, lineterminator="\n").writerows([["solution", "D", "solved", "stored_error", "derived", "spread", "off", "bar", "within"]] + out)
    print(f"PASS: outside their bars only the {len(OPEN)} open rows" if not bad else f"FAIL: {bad} points outside their bars"); return int(bad > 0)


if __name__ == "__main__":
    cmd = ARGS[0] if ARGS else ""
    if cmd == "table": table()
    elif cmd == "value":
        P = Period(int(ARGS[1]))
        for D in ARGS[2:]: v, sp = P(D); print(f"solution {ARGS[1]} D {D}: {nstr(v, 24)}, spread {float(sp):.1e}")
    elif cmd == "point": point(int(ARGS[1]), int(ARGS[2]) if len(ARGS) > 2 else 999)
    elif cmd == "test": sys.exit(test())
    else: sys.exit(__doc__)
