#!/usr/bin/env python3
"""Where the last pair of light rings of solution 4 ends, and the ring above it, with ring_map.py's code.

    ring_map_fourth.py known --rt=DIR --out=DIR [--mutate=window]    solution 3's last pair again: its D of merger, from the stored
                                                                    states, as ring_map.py above finds it; the table goes to
                                                                    OUT/known_s3.csv.  The mutation cuts the window (x from 0.25) into
                                                                    the rays and must exit 1
    ring_map_fourth.py follow --rt=DIR --out=DIR --csv=FILE [--through=N] [--drop=D1,D2,...]   solution 4's last real pair from D 3.8 and 3.9 up to
                                                                    its merger, and the complex ring above it to D 4.1, as ring_map.py above does;
                                                                    the rows go to FILE (new).  --add=D1,D2 takes the states s4_D1.rts, ... of --rt in as well, --through is the number of nearest states of the
                                                                    quadratic in D (3), --drop leaves states out

    ring_map_fourth.py table NAME=FILE ... --out=FILE                the tables of `follow` into one, with the name of each run in a column `set`
    ring_map_fourth.py ends FILE [--out=FILE]                        the D of merger of each set of rows, three ways (below); with --out, a row for each set
    The files of this folder: `ring_map_fourth.csv` is `table stored=A.csv new=B.csv --out=ring_map_fourth.csv`, A the output of `follow` on the
    stored states and B that of `follow --add=3.92,3.94` (the states solved at D 3.92 and 3.94 by solver/rt/shoot as well); `ring_map_fourth_ends.csv`
    is `ends ring_map_fourth.csv --out=ring_map_fourth_ends.csv`; `ring_map_ends_plot.py` draws `ring_map_ends.svg` from the second.
    `ring_map_fourth_rules.csv` and `ring_map_fourth_rules_quantities.csv` are `rules ring_map_fourth_ends.csv --out=ring_map_fourth_rules.csv`.

    ring_map_fourth.py selftest [--mutate=truth]                     the fits of `ends` on rows of a planted pair with a known D of merger; --mutate=truth compares with a D 2e-3 off and must exit 1

`ends` takes the real pair at the D below the merger and the complex ring above it:  `real2`: ((x2 - x1)/2)^2 linear in D through the last two real D (the fit of
ring_map.py above); `real3`: quadratic through the last three; `complex`: (Im x)^2 linear in D over the complex rows within 0.012 above `real2`.

    ring_map_fourth.py rules ENDS4.csv [--out=FILE]                  rules for the D of the last pair's end of solutions 1 to 4 (k = 1..4), each tried on solution 3 from 1 and 2 and on solution 4
                                                                    from 1 to 3 before it is fitted to all four; ENDS4.csv is the `ends` table of the stored states
    ring_map_fourth.py rules --selftest [--mutate=power]             the same rules on a planted sequence D_inf - c / k with a known D_inf; --mutate=power plants c / k^2 and must exit 1

DIR holds the stored .rts states under the names ring_map.py asks for: s3_3.75.rts ... for solution 3 (the states of the folder
`I1335-hidring-macm3/states/rt` of choptuik-large-d-raw2), s4_D3.9.rts ... for solution 4.  The code that finds a pair and its
merger is ring_map.py's, called here without a change.  Needs only numpy and scipy; no 80-bit longdouble."""
import csv, os, sys
import numpy as np
_keep, sys.argv = sys.argv, sys.argv[:1]          # ring_map.py reads sys.argv when imported
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ring_map as rm
sys.argv = _keep
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))


CUT = 0.25          # the last pair of solution 3 runs over x = 0.195 .. 0.33
STORED = 3.87042          # D_meet of solution 3, last pair, in ring_map_merger.csv
BAR = 1e-4


def real_pairs(path, cuts="45"):
    """D -> its two real rays [(x, turns, trace)] by x, from a table of cmd_above, at the radial cut `cuts`"""
    by = {}
    with open(path) as h:
        for r in csv.DictReader(h):
            if float(r["x_im"]) == 0 and r["radial_terms"] == cuts:
                by.setdefault(float(r["D"]), []).append((float(r["x_re"]), float(r["turns_re"]), float(r["trace_re"])))
    return {D: sorted(v) for D, v in sorted(by.items()) if len(v) == 2}


def meet(S, Da, Db):
    """D where the two real rays meet, from the states Da, Db: ((x2 - x1)/2)^2 linear in D"""
    q = lambda v: ((v[1][0] - v[0][0]) / 2) ** 2
    return Db + q(S[Db]) * (Db - Da) / (q(S[Da]) - q(S[Db]))


# the two real rays [x, y] at D 3.8 and 3.9 are those of `ring_map.py pairs` (r2/pairs/pairs_s4.csv, the net search of the states at D 3.7 to 4.1)
FOURTH = dict(states={3.7: "s4_3.7", 3.8: "s4_3.8", 3.9: "s4_3.9", 4.0: "s4_4.0", 4.1: "s4_4.1"},
              real={3.8: ([0.138879551, 0.198784265], [0.197755027, -0.710209872]), 3.9: ([0.154656161, -0.0572566411], [0.184158278, -0.451022524])},
              D=(3.91, 3.92, 3.925, 3.93, 3.932, 3.934, 3.936, 3.94, 3.945, 3.95, 3.96, 3.97, 3.98, 4.0, 4.02, 4.05, 4.075, 4.1))


def cmd_follow():
    """the last pair of solution 4 and the ring above its merger, by ring_map.py above; the rows go to --csv"""
    rm.KW.update(out=KW["out"], rt=KW["rt"])
    H = dict(FOURTH, through=int(KW.get("through", 3)))
    for d in KW.get("add", "").split(","):
        if d:
            H["states"] = {**H["states"], float(d): f"s4_{d}"}
    for d in KW.get("drop", "").split(","):
        if d:
            H["states"] = {k: v for k, v in H["states"].items() if abs(k - float(d)) > 1e-9}
    rm.cmd_above({(4, "last"): H}, os.path.abspath(KW["csv"]))


SET_BAR = 1e-3          # the three fits of `ends` agree within this


def pair_rows(path, name=None):
    """(real, cplx): [(D, x1, x2)] of the D with two real rays and [(D, Im x)] of the complex ring, radial terms 45, of the rows of set `name`"""
    real, cplx = {}, {}
    with open(path) as h:
        for r in csv.DictReader(h):
            if r["radial_terms"] != "45" or (name and r.get("set") != name):
                continue
            D, xi = float(r["D"]), float(r["x_im"])
            if xi == 0:
                real.setdefault(D, []).append(float(r["x_re"]))
            else:
                cplx[D] = abs(xi)
    return [(D, *sorted(v)) for D, v in sorted(real.items()) if len(v) == 2], sorted(cplx.items())


def fits(real, cplx):
    """the D of merger three ways, from rows [(D, x1, x2)] and [(D, |Im x|)]"""
    D = np.array([r[0] for r in real]); q = ((np.array([r[2] for r in real]) - np.array([r[1] for r in real])) / 2) ** 2
    a = np.polyfit(D[-2:], q[-2:], 1); r2 = -a[1] / a[0]
    b = np.roots(np.polyfit(D[-3:], q[-3:], 2)); r3 = min((v.real for v in b if abs(v.imag) < 1e-9), key=lambda v: abs(v - r2))
    c = [(d, v * v) for d, v in cplx if d <= r2 + 0.012]; k = np.polyfit([d for d, _ in c], [v for _, v in c], 1)
    return dict(real2=r2, real3=r3, complex=-k[1] / k[0], n_complex=len(c))


def cmd_ends():
    path = ARGS[1]; names = []
    with open(path) as h:
        for r in csv.DictReader(h):
            if r.get("set") not in names:
                names.append(r.get("set"))
    out = []
    for n in names:
        f = fits(*pair_rows(path, n)); out.append(dict(set=n, **{k: f"{v:.5f}" for k, v in f.items() if k != "n_complex"}, n_complex=f["n_complex"]))
        spread = max(f[k] for k in ("real2", "real3", "complex")) - min(f[k] for k in ("real2", "real3", "complex"))
        print(f"set {n}: merger at D real2 {f['real2']:.5f} real3 {f['real3']:.5f} complex {f['complex']:.5f} ({f['n_complex']} rows); spread {spread:.1e}, bar {SET_BAR:g}: {'ok' if spread < SET_BAR else 'FAIL'}")
    if KW.get("out"):
        with open(KW["out"], "w", newline="") as h:
            w = csv.DictWriter(h, list(out[0]), lineterminator="\n"); w.writeheader(); w.writerows(out)


def cmd_table():
    rows = []
    for a in ARGS[1:]:
        name, f = a.split("=", 1)
        with open(f) as h:
            rows += [dict(set=name, **r) for r in csv.DictReader(h)]
    with open(KW["out"], "w", newline="") as h:
        w = csv.DictWriter(h, list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)


def cmd_selftest():
    """rows of a pair with q = 0.7 (Dm - D) - 5 (Dm - D)^2 below Dm = 3.9272 and (Im x)^2 = 0.7 (D - Dm) + 5 (D - Dm)^2 above: the fits must give Dm"""
    mut = KW.get("mutate"); assert mut in (None, "truth"), mut
    Dm = 3.9272; sq = lambda D: 0.7 * (Dm - D) - 5 * (Dm - D) ** 2
    real = [(D, 0.17 - np.sqrt(sq(D)), 0.17 + np.sqrt(sq(D))) for D in (3.91, 3.92, 3.925)]
    cplx = [(D, np.sqrt(0.7 * (D - Dm) + 5 * (D - Dm) ** 2)) for D in (3.93, 3.932, 3.934, 3.936, 3.94)]
    f = fits(real, cplx); truth = Dm + (2e-3 if mut else 0); ok = True
    for k in ("real2", "real3", "complex"):
        miss = f[k] - truth; ok &= abs(miss) < (1e-6 if k == "real3" else 3e-4)          # the linear fits leave the curvature
        print(f"planted D of merger {truth:.5f}: {k} {f[k]:.5f}, miss {miss:+.1e}")
    print("ok" if ok else "FAIL"); sys.exit(0 if ok else 1)


ENDS_123 = os.path.join(HERE, "ring_map_merger.csv")          # solutions 1 to 3, the `last` rows
DEFAULT_BAR = 0.01          # a rule that misses a solution it was not fitted to by more than this is not used


def three_ends():
    with open(ENDS_123) as h:
        v = {int(r["solution"]): float(r["D_meet"]) for r in csv.DictReader(h) if r["pair"] == "last"}
    return [v[1], v[2], v[3]]


def rule_forms():
    """name -> (number of constants, fit(k, E) -> predictor E(k) or None, limit of the fit).  k/n is k / (D - 2) = a + b k; D_inf - c / k^p; the step from k to k + 1 is s / k^p"""
    def lin(k, E):
        g = np.polyfit(k, k / (np.array(E) - 2), 1); return (lambda kk: 2 + kk / np.polyval(g, kk)), (2 + 1 / g[0] if g[0] > 0 else np.inf)
    def inv(p):
        def f(k, E):
            A = np.stack([np.ones(len(k)), -np.array(k, float) ** -p], 1); a, c = np.linalg.lstsq(A, np.array(E), rcond=None)[0]; return (lambda kk: a - c * np.array(kk, float) ** -p), a
        return f
    def steps(p):
        def f(k, E):
            j = np.arange(1, len(E)); w = j ** -float(p); sc = (w @ np.diff(E)) / (w @ w)
            return (lambda kk: E[0] + sc * sum(i ** -float(p) for i in range(1, int(kk)))), (E[0] + sc * sum(i ** -float(p) for i in range(1, 200000)) if p > 1 else np.inf)
        return f
    return {"k/n linear in k": (2, lin), "D_inf - c/k": (2, inv(1)), "D_inf - c/sqrt(k)": (2, inv(0.5)), "D_inf - c/k^2": (2, inv(2)), "steps s/k": (1, steps(1)), "steps s/k^2": (1, steps(2))}


def score(E, forms, bar=DEFAULT_BAR):
    """each form fitted to E[:2] (predicting E[2]) and to E[:3] (predicting E[3] when there is a fourth); rows (name, miss on E3, miss on E4 from three, fit to all)"""
    rows = []
    for name, (_, f) in forms.items():
        k = np.arange(1, len(E) + 1)
        m3 = f(k[:2], E[:2])[0](3) - E[2]
        m4 = f(k[:3], E[:3])[0](4) - E[3] if len(E) > 3 else np.nan
        rows.append((name, m3, m4, f(k, E)[1] if len(E) > 3 else f(k[:3], E[:3])[1]))
    return rows


SOLUTIONS = os.path.join(HERE, "..", "..", "hp", "data", "solutions_all_D.csv")


def delta_at(k, E, skip=0):
    """Delta of solution k at D = E: the quadratic through the three nearest stored D (at least 0.02 apart), after leaving out the `skip` nearest"""
    pts = {}
    with open(SOLUTIONS) as h:
        for r in csv.DictReader(h):
            try:
                if int(r["solution"]) == k:
                    pts[float(r["D"])] = float(r["Delta"])
            except ValueError:
                pass
    sel = []
    for D in sorted(pts, key=lambda D: abs(D - E)):
        if all(abs(D - x) > 0.02 for x in sel):
            sel.append(D)
    sel = sel[skip:skip + 3]
    return float(np.polyval(np.polyfit(sel, [pts[D] for D in sel], 2), E)), sel


def quantities(E):
    """rows k, E, k/n, Delta, Delta sqrt(n) (the F of EVEN_SPACING.md section 7 at nu = omega^2 / n), and the spread of Delta between two choices of three stored D"""
    rows = []
    for k, e in enumerate(E, 1):
        d, sel = delta_at(k, e); d2, _ = delta_at(k, e, 1); n = e - 2
        rows.append(dict(k=k, D_end=f"{e:.5f}", k_over_n=f"{k / n:.5f}", Delta=f"{d:.4f}", Delta_spread=f"{abs(d - d2):.1e}", F_Delta_sqrt_n=f"{d * n ** 0.5:.3f}", stored_D=" ".join(f"{x:g}" for x in sel)))
    return rows


def cmd_rules():
    if KW.get("selftest"):
        mut = KW.get("mutate"); assert mut in (None, "power"), mut
        Dinf, c = 4.1, 0.6; p = 2 if mut else 1
        E = [Dinf - c / j ** p for j in (1, 2, 3, 4)]; forms = rule_forms(); name = "D_inf - c/k"
        row = next(r for r in score(E, forms) if r[0] == name)
        ok = abs(row[1]) < 1e-9 and abs(row[2]) < 1e-9 and abs(row[3] - Dinf) < 1e-9
        print(f"planted {Dinf} - {c}/k^{p}: rule {name}: miss on k=3 {row[1]:+.1e}, on k=4 {row[2]:+.1e}, limit {row[3]:.6f}: {'ok' if ok else 'FAIL'}"); sys.exit(0 if ok else 1)
    E3 = three_ends(); E4 = None
    with open(ARGS[1]) as h:
        for r in csv.DictReader(h):
            if r["set"] == "stored":
                E4 = float(r["real3"])
    E = E3 + [E4]; forms = rule_forms(); out = []
    print("ends", " ".join(f"{e:.5f}" for e in E), " steps", " ".join(f"{d:.5f}" for d in np.diff(E)), " step ratios", " ".join(f"{b / a:.3f}" for a, b in zip(np.diff(E), np.diff(E)[1:])))
    for name, m3, m4, lim in score(E, forms):
        out.append(dict(rule=name, constants=forms[name][0], miss_E3_from_1_2=f"{m3:+.5f}", miss_E4_from_1_3=f"{m4:+.5f}", limit_all_four=f"{lim:.4f}", kept="yes" if max(abs(m3), abs(m4)) < DEFAULT_BAR else "no"))
        print(f"{name:22s} constants {forms[name][0]}  miss on E3 from 1,2 {m3:+.5f}  on E4 from 1-3 {m4:+.5f}  limit of the fit to all four {lim:.4f}  {out[-1]['kept']}")
    q = quantities(E)
    print("k  D_end     k/n       Delta     (spread)  Delta sqrt(n)   steps of k/n and of Delta sqrt(n):", " ".join(f"{float(b['k_over_n']) - float(a['k_over_n']):.4f}" for a, b in zip(q, q[1:])), "|", " ".join(f"{float(b['F_Delta_sqrt_n']) - float(a['F_Delta_sqrt_n']):.3f}" for a, b in zip(q, q[1:])))
    for r in q:
        print(f"{r['k']}  {r['D_end']}  {r['k_over_n']}  {r['Delta']:>8}  {r['Delta_spread']}  {r['F_Delta_sqrt_n']}   stored D {r['stored_D']}")
    if KW.get("out"):
        with open(KW["out"], "w", newline="") as h:
            w = csv.DictWriter(h, list(out[0]), lineterminator="\n"); w.writeheader(); w.writerows(out)
        with open(KW["out"].replace(".csv", "_quantities.csv"), "w", newline="") as h:
            w = csv.DictWriter(h, list(q[0]), lineterminator="\n"); w.writeheader(); w.writerows(q)


def cmd_known():
    """the last pair of solution 3, by the code and the start values of ring_map.py above, into OUT/known_s3.csv; D_meet must be 3.87042 within 1e-4"""
    mut = KW.get("mutate"); assert mut in (None, "window"), mut
    rm.KW.update(out=KW["out"], rt=KW["rt"])
    os.makedirs(KW["out"], exist_ok=True); path = os.path.abspath(os.path.join(KW["out"], "known_s3.csv"))
    H = dict(rm.HIGHER[3], window=(CUT, 0.6)) if mut else rm.HIGHER[3]          # ring_map.py's own cut (0.15) stays below these rays
    try:
        rm.cmd_above({(3, "last"): H}, path)
    except TypeError:
        sys.exit(f"FAIL: no ring is found inside the window x >= {H['window'][0]}")
    S = real_pairs(path); D = sorted(S); Dm = meet(S, D[-2], D[-1]); Dp = meet(S, D[-3], D[-2])
    ok = abs(Dm - STORED) < BAR
    print(f"solution 3 last pair: meets at D {Dm:.5f} (from the states below {Dp:.5f}), stored {STORED}, difference {Dm - STORED:+.1e}, bar {BAR:g}: {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    {"known": cmd_known, "follow": cmd_follow, "table": cmd_table, "ends": cmd_ends, "selftest": cmd_selftest, "rules": cmd_rules}[ARGS[0]]()
