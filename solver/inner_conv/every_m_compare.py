"""Compare the zeros of the series programs with Theorem A(M) and with the selection rule (#360).

    python3 every_m_compare.py old --centres <dir of centre_M*.json> --csv data/every_m_compare.csv
    python3 every_m_compare.py box --centres <dir of centre_M*.json> --csv data/every_m_compare_box.csv
    python3 every_m_compare.py m9 --centre <dir>/centre_M9.json --selection <I360-macm3/m9/newton_p3_320.json> --csv data/every_m_compare_m9.csv
    python3 every_m_compare.py programs --csv data/every_m_compare_programs.csv
    python3 every_m_compare.py programs --first_log <nk_point.log of M = 9> --second_json <verify json of the 2^-160 centre> --csv data/every_m_compare_programs_m9.csv

old: the centre of nk_cut_second.py (program 2) at M = 1, 3, 5, 7 with its radius r_min (data/nk_cut_second.csv),
as a ball in every datum (A, omega/omega_inf, B_nu, C_nu), inside the enclosure printed in Theorem A(M); the endpoints
are typed from the notes and checked against the note's text. Program 1's omega/omega_inf (data/trunc_cut.csv) is checked
against the same enclosures.
box: the centre's ball against the set on which Theorem A(M) says the zero of S is unique: the box of A(1) and
A(3), X_c = p(X) of A(5) and A(7) (charts of solver/proof/data), in the chart's coordinates, outer and inner apart.
m9: the ten data of the centre against the selection rule's zero (hier.py's M = 9 zero, 60 digits) and the doubles of
inner_stokes/data/zeros_by_M.csv. The selection value is a Newton iterate, not an enclosure.
programs: Delta of program 1 and of program 2 at every M both ran; with --first_log and --second_json, one run of each at M = 9.

Radii: r_min bounds |Y - Y_c| + |omega - omega_c|, so each datum is within r_min (omega/omega_inf within r_min / W_INF).
Needs python-flint; no 80-bit np.longdouble. --mutate=NAME plants a fault and the script must exit 1.
"""
import argparse, csv, json, os, sys
from flint import arb, ctx

ctx.prec = 400
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
W_INF = 2 * arb.pi() / arb("1.64389375")
S_GRID = 128

# (name, lo, hi) of the point x* of Theorem A(M); the note and the text of its statement
OLD = {
    1: ("proof/A_certify.md", [("A", "2.54214804761338", "2.54214804761975"),
                                ("w", "0.776994013607438", "0.776994013612010")]),
    3: ("proof/A_M.md", [("A", "2.72647588563034", "2.72647588563142"), ("w", "1.01560309485744", "1.01560309485803"),
                          ("B3", "0.144419478469929", "0.144419478470225"), ("C3", "0.0110874258881082", "0.0110874258881252")]),
    5: ("proof/A_lemmas_M.md", [("A", "2.71857918921174", "2.71857918921175"), ("w", "0.999228403206567", "0.999228403206568"),
                                 ("B3", "0.149203574911447", "0.149203574911448"), ("C3", "0.0147190524902513", "0.0147190524902514"),
                                 ("B5", "0.00840534690576166", "0.00840534690576167"),
                                 ("C5", "0.00147034518159157", "0.00147034518159158")]),
    7: ("proof/A_lemmas_M.md", [("A", "2.71923774123696", "2.71923774123697"), ("w", "1.00002556319903", "1.00002556319904"),
                                 ("B3", "0.148980081765815", "0.148980081765816"), ("C3", "0.0147709109019161", "0.0147709109019162"),
                                 ("B5", "0.00842441670924801", "0.00842441670924802"),
                                 ("C5", "0.00151122567855477", "0.00151122567855478"),
                                 ("B7", "0.000474221876922253", "0.000474221876922254"),
                                 ("C7", "0.000121684325435763", "0.000121684325435764")]),
}


def names(M): return ["A", "w"] + [f"{c}{n}" for n in range(3, M + 1, 2) for c in "BC"]


def read_csv(path):
    with open(path) as h: return list(csv.DictReader(h))


def centre_data(path):
    d = json.load(open(path)); M = d["M"]; sc = arb(2) ** (-d["S"]); v = {}
    re = lambda nu: arb(int(d["Yre"][0][M + nu])) * sc
    im = lambda nu: arb(int(d["Yim"][0][M + nu])) * sc
    assert d["S"] >= S_GRID and tuple(d["rho"]) == (5, 128)
    for nu in range(1, M + 1):
        assert re(-nu) == re(nu) and im(-nu) == -im(nu), f"Y_(0,-{nu}) is not the conjugate of Y_(0,{nu})"
    assert re(1) == 0 and re(-1) == 0 and im(1) == -im(-1)
    v["A"] = im(-1); v["w"] = arb(int(d["w"])) * sc / W_INF
    for nu in range(3, M + 1, 2): v[f"B{nu}"] = -im(nu); v[f"C{nu}"] = re(nu)
    return M, v


def mutate_data(v, mutate):
    v = dict(v)
    if mutate == "shift": v["w"] = v["w"] + arb("1e-9")
    elif mutate == "sign":
        for k in v:
            if k[0] == "B": v[k] = -v[k]
    elif mutate == "swap":
        for k in list(v):
            if k[0] == "B": v[k], v["C" + k[1:]] = v["C" + k[1:]], v[k]
    return v


def inside(x, lo, hi):
    """certain containment of the ball x in [lo, hi], and the margin in units of the box width"""
    ok = bool(x > lo) and bool(x < hi)
    w = hi - lo
    m = min(float(((x - lo) / w).mid()), float(((hi - x) / w).mid()))
    return ok, m


def write_csv(path, header, rows):
    if path:
        with open(path, "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); w.writerow(header); w.writerows(rows)


def run_old(a):
    radii = {int(r["M"]): r for r in read_csv(a.csv_in)}
    rows = []; bad = 0
    for M in (1, 3, 5, 7):
        src, boxes = OLD[M]
        text = open(os.path.join(ROOT, src), encoding="utf-8").read()
        for name, lo, hi in boxes:
            if a.mutate == "transcribe" and M == 5 and name == "A": hi = "2.71857918921173"
            for e in (lo, hi):
                if e not in text: print(f"M {M} {name}: endpoint {e} is not in {src}: FAIL"); bad += 1
        M_, v = centre_data(os.path.join(a.centres, f"centre_M{M}.json")); assert M_ == M
        rmin = arb(radii[M]["radius_zero"]); v = mutate_data(v, a.mutate)
        for name, lo, hi in boxes:
            r = rmin / W_INF if name == "w" else rmin
            x = v[name] + arb(0, r.upper())
            ok, m = inside(x, arb(lo), arb(hi)); bad += not ok
            rows.append(["program2", M, name, lo, hi, v[name].str(25, radius=False), f"{float(r.upper()):.3e}", ok, f"{m:.3f}"])
            print(f"M {M} {name:>2}: {'inside' if ok else 'OUTSIDE':7} margin {m:.3f} of the width  centre {v[name].str(20, radius=False)}")
        assert set(names(M)) == {n for n, _, _ in boxes}, "the typed box misses a datum"
    p1 = {int(r["M"]): r for r in read_csv(a.csv_trunc)}
    for M in (1, 3, 5, 7):
        D = arb(p1[M]["Delta"]) + arb(0, arb(p1[M]["Delta_err"]).upper())
        if a.mutate == "shift": D = D + arb("1e-9")
        x = arb("1.64389375") / D
        _, lo, hi = [b for b in OLD[M][1] if b[0] == "w"][0]
        ok, m = inside(x, arb(lo), arb(hi)); bad += not ok
        rows.append(["program1", M, "w", lo, hi, x.str(25, radius=False), f"{float(x.rad()):.3e}", ok, f"{m:.3f}"])
        print(f"M {M} program 1 omega/omega_inf: {'inside' if ok else 'OUTSIDE'} margin {m:.3f}")
    write_csv(a.csv, ["program", "M", "datum", "box_lo", "box_hi", "centre", "radius", "inside", "margin_of_width"], rows)
    print("ALL INSIDE" if not bad else f"{bad} FAILED")
    return 1 if bad else 0


CHART = os.path.join(ROOT, "solver/proof/data")
# M: (chart file or None, outer half-width, inner half-widths per (B, C) pair, source of the set)
UNIQUE = {
    1: (None, "1e-9", [], "A_certify.md 12.6: (2.5421480475, 0.7769940136) +- 1e-9"),
    3: ("A_M_box_M3_1e-10.json", "1e-10", ["4e-16"], "A_M.md 6.2: p + T x, h 1e-10, 4e-16 (first-order chart)"),
    5: ("A_M2_chart_M5.json", "9e-19", ["1e-26", "1e-27"], "A_lemmas_M.md Theorem A(5): X_c = p(X)"),
    7: ("A_M2_chart_M7_r0.15_x0.15.json", "1e-15", ["1e-30", "1e-32", "1e-33"], "A_lemmas_M.md 6.2: X_c = p(X)"),
}
P1 = {1: ("2.5421480475", "0.7769940136")}


def chart_coordinates(M, v, r):
    """the data ball (centre value plus radius r in every datum) in the chart's coordinates, as balls: (outer, inner)"""
    f, h, ws, _ = UNIQUE[M]
    ball = lambda n: v[n] + arb(0, (r / W_INF if n == "w" else r).upper())
    if f is None:
        return [ball("A") - arb(P1[1][0]), ball("w") - arb(P1[1][1])], []
    ch = json.load(open(os.path.join(CHART, f)))
    ph = [arb(x) for x in ch["p"]]; C = [[arb(x) for x in row] for row in ch["C"]]
    G = [[arb(x) for x in row] for row in ch["Gamma"]] if "Gamma" in ch else None
    xo = [ball("A") - ph[0], ball("w") - ph[1]]
    inner = [n for k in range(3, M + 1, 2) for n in (f"B{k}", f"C{k}")]
    out = []
    for i, n in enumerate(inner):
        x = ball(n) - ph[2 + i] - C[i][0] * xo[0] - C[i][1] * xo[1]
        if G is not None: x = x - (G[i][0] * xo[0] * xo[0] + 2 * G[i][1] * xo[0] * xo[1] + G[i][2] * xo[1] * xo[1]) / 2
        out.append(x)
    return xo, out


def run_box(a):
    if a.mutate == "transcribe": raise SystemExit("transcribe is a fault of the printed enclosures, which only `old` reads")
    radii = {int(r["M"]): r for r in read_csv(a.csv_in)}; rows = []; bad = 0
    for M in (1, 3, 5, 7):
        _, v = centre_data(os.path.join(a.centres, f"centre_M{M}.json")); v = mutate_data(v, a.mutate)
        rmin = arb(radii[M]["radius_zero"]); f, h, ws, src = UNIQUE[M]
        xo, xi = chart_coordinates(M, v, rmin)
        ok_o = all(bool(abs(x) < arb(h)) for x in xo)
        wid = [arb(ws[k // 2]) for k in range(len(xi))]
        ok_i = all(bool(abs(x) < w) for x, w in zip(xi, wid))
        ratio = max([float(abs(x).upper() / w) for x, w in zip(xi, wid)] or [0.0])
        ro = max(float(abs(x).upper() / arb(h)) for x in xo)
        _, xc = chart_coordinates(M, v, arb(0))
        rc = max([float(abs(x).upper() / w) for x, w in zip(xc, wid)] or [0.0])
        bad += (not ok_o) + (not (rc < 1)) + ((a.require_inner or M <= 3) and not ok_i)
        rows.append([M, f"{float(rmin.upper()):.3e}", h, f"{ro:.3g}", ok_o, ";".join(ws), f"{ratio:.3g}", ok_i, f"{rc:.3g}", src])
        print(f"M {M}: outer |x| / half-width {ro:.3g} {'inside' if ok_o else 'OUTSIDE'};  inner |x| / half-width {ratio:.3g} "
              f"{'inside' if ok_i else 'NOT inside'}; the centre point alone: {rc:.3g}  ({src})")
    write_csv(a.csv, ["M", "r_min", "outer_half_width", "outer_ratio", "outer_inside", "inner_half_widths", "inner_ratio", "inner_inside", "centre_inner_ratio", "set"], rows)
    print("outer: all inside" if not bad else f"{bad} FAILED")
    return 1 if bad else 0


def run_m9(a):
    M, v = centre_data(a.centre); assert M == 9
    rows = []; bad = 0
    row = {int(r["M"]): r for r in read_csv(a.csv_in)}[9]
    rmin = arb(row["radius_zero"]); rmax = arb(row["radius_unique"])
    h = json.load(open(a.selection))["history"][0]["p_out"]
    ns = names(9); assert len(h) == len(ns)
    sel = {n: arb(s) for n, s in zip(ns, h)}
    if a.mutate == "plant": sel["A"] = arb("3.668607059"); sel["w"] = arb("1.098976811")
    elif a.mutate == "m7": sel["A"] = arb("2.719237741236963"); sel["w"] = arb("1.0000255631990334"); sel["B9"] = arb(0); sel["C9"] = arb(0)
    elif a.mutate == "shift": sel["w"] = sel["w"] + arb("1e-9")
    elif a.mutate == "sign": sel["B3"] = -sel["B3"]
    for n in ns:
        r = rmin / W_INF if n == "w" else rmin
        d = abs(v[n] - sel[n]).mid()
        ok = bool(d <= r.upper()); bad += not ok
        rows.append(["selection", n, sel[n].str(30, radius=False), v[n].str(30, radius=False), f"{float(d):.3e}", f"{float(r.upper()):.3e}", ok])
        print(f"{n:>3}: |centre - selection| {float(d):.2e}  r_min {float(r.upper()):.2e}  {'ok' if ok else 'FAIL'}")
    zr = {int(r["M"]): r for r in read_csv(a.zeros)}[9]
    for n, key in (("A", "A"), ("w", "w_over_winf")):
        x = arb(zr[key]); d = abs(v[n] - x).mid(); tol = rmax.upper() if n == "A" else (rmax / W_INF).upper()
        if a.mutate == "plant": x = arb(3.668607059 if n == "A" else 1.098976811); d = abs(v[n] - x).mid()
        ok = bool(d <= tol) and float(d) < 1e-15 * 3; bad += not ok
        rows.append(["zeros_by_M.csv", n, zr[key], v[n].str(20, radius=False), f"{float(d):.3e}", "3e-15", ok])
        print(f"{n:>3}: |centre - zeros_by_M.csv| {float(d):.2e}  (a double: 3e-15)  {'ok' if ok else 'FAIL'}")
    write_csv(a.csv, ["against", "datum", "other", "centre", "difference", "bar", "agree"], rows)
    print("SAME ZERO" if not bad else f"{bad} FAILED")
    return 1 if bad else 0


def run_programs(a):
    p1 = {int(r["M"]): r for r in read_csv(a.csv_trunc)}; p2 = {int(r["M"]): r for r in read_csv(a.csv_in)}
    rows = []; bad = 0
    for M in sorted(set(p1) & set(p2)):
        D1 = arb(p1[M]["Delta"]) + arb(0, arb(p1[M]["Delta_err"]).upper())
        D2 = arb(p2[M]["Delta"]) + arb(0, arb(p2[M]["Delta_radius"]).upper())
        if a.mutate == "shift": D1 = D1 + arb("1e-9")
        d = abs(D1.mid() - D2.mid()); r = (D1.rad() + D2.rad())
        ok = bool(d <= r); bad += not ok
        rows.append([M, D1.mid().str(22, radius=False), D2.mid().str(22, radius=False), f"{float(d):.3e}", f"{float(r):.3e}", ok])
        print(f"M {M:>2}: |Delta_1 - Delta_2| {float(d):.2e}  radii {float(r):.2e}  {'ok' if ok else 'FAIL'}")
    if a.first_log:
        import re
        t = open(a.first_log).read()
        m = re.search(r"^CLOSES: .*cut at (\d+).*Delta = \[([\d.]+) \+/- ([\d.e+-]+)\]", t, re.M)
        v = json.load(open(a.second_json))
        D1 = arb(m[2]) + arb(0, arb(m[3]).upper()); D2 = arb(v["Delta"])
        if a.mutate == "shift": D1 = D1 + arb("1e-9")
        ok = bool(abs(D1.mid() - D2.mid()) <= D1.rad() + D2.rad()); bad += not ok
        print(f"M {m[1]}: first program (its log, radius {float(D1.rad()):.2e}) against the second's finer run: "
              f"|difference| {float(abs(D1.mid() - D2.mid())):.2e}, radii {float(D1.rad() + D2.rad()):.2e}  {'ok' if ok else 'FAIL'}")
        rows.append([int(m[1]), D1.mid().str(22, radius=False), D2.mid().str(30, radius=False), f"{float(abs(D1.mid() - D2.mid())):.3e}",
                     f"{float(D1.rad() + D2.rad()):.3e}", ok])
    write_csv(a.csv, ["M", "Delta_program1", "Delta_program2", "difference", "radii_sum", "agree"], rows)
    print("PROGRAMS AGREE" if not bad else f"{bad} FAILED")
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("what", choices=["old", "box", "m9", "programs"])
    ap.add_argument("--centres"); ap.add_argument("--centre"); ap.add_argument("--selection")
    ap.add_argument("--csv", default=None); ap.add_argument("--require_inner", action="store_true")
    ap.add_argument("--csv_in", default=os.path.join(ROOT, "solver/inner_conv/data/nk_cut_second.csv"))
    ap.add_argument("--csv_trunc", default=os.path.join(ROOT, "solver/inner_conv/data/trunc_cut.csv"))
    ap.add_argument("--first_log"); ap.add_argument("--second_json")
    ap.add_argument("--zeros", default=os.path.join(ROOT, "solver/inner_stokes/data/zeros_by_M.csv"))
    ap.add_argument("--mutate", default=None, choices=["shift", "sign", "swap", "transcribe", "plant", "m7"])
    a = ap.parse_args()
    return {"old": run_old, "box": run_box, "m9": run_m9, "programs": run_programs}[a.what](a)


if __name__ == "__main__":
    sys.exit(main())
