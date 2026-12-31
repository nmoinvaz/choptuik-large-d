#!/usr/bin/env python3
"""plot_at_ring_end.py [--check]: at_ring_end_collapse.svg, at_ring_end_onsets.svg, at_ring_end_wave.svg, the waves of angular number l where the light rings of
solution 1 end (at_ring_end_collapse.csv, at_ring_end_curve.csv, at_ring_end_onsets.csv, at_ring_end_wave.csv; notes/RINGS_MERGE_WAVES.md).  Prints the plotted
numbers.  --check compares each file with the one this would write; --check --mutate=stale must fail."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
LS = (4, 8, 16, 32, 64, 128, 256)
COLOR = dict(zip(LS, G.SERIES))
PHASES = ("0", "0.25", "0.5", "0.75")


def read(name):
    with open(os.path.join(HERE, name)) as h:
        return list(csv.DictReader(h))


def polyline(svg, pts, color, dash=None, width=2):
    if len(pts) > 1:
        svg.add(f'<polyline fill="none" stroke="{color}" stroke-width="{width}"' + (f' stroke-dasharray="{dash}"' if dash else "")
                + ' points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts) + '"/>')


def collapse():
    pts = read("at_ring_end_collapse.csv")
    cur = read("at_ring_end_curve.csv")
    svg = G.Svg(1000)
    y = G.caption(svg, 16, 26, "Do waves of every angular number fall on one curve at the end of the light rings?",
                  "Loss of growth per half echo, (D − 2)/2 − Re λ, with L = l + (D − 3)/2 and ε = D − D_end. Lines: the cubic-oscillator forecast, at l = 16, 64, 256 where it depends on l.")
    top, height, w = y + 20, 360, 380
    out = []
    forms = (("A", "task: L^(1/6) × loss", "s = L^(2/3) ε", 1 / 6, 2 / 3, (-0.25, 1.0)),
             ("C", "oscillator: L^(1/5) × loss", "s = L^(4/5) ε", 1 / 5, 4 / 5, (-0.4, 2.0)))
    for k, (form, ylabel, xlabel, pe, pl, xr) in enumerate(forms):
        sv = lambda r: float(r["L"]) ** pl * float(r["eps"])
        val = lambda r: float(r["L"]) ** pe * float(r["loss"])
        cval = lambda r: float(r["L"]) ** pe * float(r["loss_uniform"])
        shown = [r for r in pts if xr[0] <= sv(r) <= xr[1]]
        cs = [r for r in cur if xr[0] <= sv(r) <= xr[1]]
        ys = [val(r) for r in shown] + [cval(r) for r in cs]
        lo, hi = min(ys), max(ys)
        pad = 0.06 * (hi - lo)
        lo, hi = max(0.0, lo - pad), hi + pad
        px = 90 + k * (w + 110)
        X, Y = G.axes(svg, px, top, w, height, xr, (lo, hi), xlabel + "  (ε = D − D_end)", ylabel)
        for l in ((16, 64, 256) if form == "A" else (64,)):
            polyline(svg, [(X(sv(r)), Y(cval(r))) for r in cs if int(r["l"]) == l], COLOR[l], width=1.5)
        for r in shown:
            l = int(r["l"])
            G.marker(svg, "circle" if l >= 16 else "square", X(sv(r)), Y(val(r)), COLOR[l], f"l {l}, D {r['D']}, s {sv(r):.4f}: {val(r):.4f}")
        svg.line(X(0.0), top, X(0.0), top + height, G.INK_SOFT, 1)
        svg.text(px + 8, top + 16, f"form {form}", size=12, fill=G.INK, weight="bold")
        for r in pts:
            out.append((form, r["l"], r["D"], sv(r), val(r)))
    G.legend(svg, 1000 - 16, top + height + 54, [(f"l {l}", COLOR[l]) for l in LS])
    svg.text(16, top + height + 54, "circles: l ≥ 16, tested. squares: l = 4, 8, not tested. Vertical line: D = D_end.", size=11, fill=G.INK)
    print("form, l, D, s, value")
    for form, l, D, s, v in out:
        print(f"{form} {l} {D} {s:.4f} {v:.4f}")
    h = G.footnote(svg, ["solver/newmath/at_ring_end_collapse.csv", "solver/newmath/at_ring_end_curve.csv", "solver/newmath/at_ring_end.py collapse"], None,
                   ["numerical evidence", "rates on two resolutions that agree to 5e-3"], top + height + 70, REPO)
    return svg.finish(h)


def onsets():
    rows = read("at_ring_end_onsets.csv")
    svg = G.Svg(1000)
    y = G.caption(svg, 16, 26, "How many angular numbers grow just above the end of the light rings?",
                  "The largest l with Re λ > 0 against ε = D − D_end. Dots: the stored end of growth of each l. Squares: where the measured Re λ falls through 0 between two l (linear in ln l). The orange line lies under the blue one.")
    top, height, w = y + 20, 380, 840
    ons = [r for r in rows if r["kind"] == "onset"]
    cro = [r for r in rows if r["kind"] == "crossing"]
    cur = [r for r in rows if r["kind"] == "curve" and r["forecast_l_star"] != "nan"]
    X, Y = G.axes(svg, 90, top, w, height, (0.002, 0.07, "log"), (5, 3000, "log"), "ε = D − D_end (log scale)", "largest growing l (log scale)",
                  xfmt=lambda v: f"{v:g}" if v in (0.002, 0.005, 0.01, 0.02, 0.05) else "", yfmt=lambda v: f"{v:g}" if v in (10, 100, 1000) else "")
    lead = 0.3558
    polyline(svg, [(X(e), Y(lead * e ** -1.5)) for e in (0.002, 0.07)], G.SERIES[9], dash="5 3")
    polyline(svg, [(X(float(r["eps"])), Y(float(r["classical_l_star"]))) for r in cur if r["classical_l_star"] != "nan"], G.SERIES[1])
    polyline(svg, [(X(float(r["eps"])), Y(float(r["forecast_l_star"]))) for r in cur], G.SERIES[0])
    for r in ons:
        G.marker(svg, "circle", X(float(r["eps"])), Y(float(r["l_star"])), G.SERIES[2], f"l {r['l']}: ends at D {r['D']}, ε {float(r['eps']):.5f}, L ε^(3/2) {r['L_eps_p']}")
    for r in cro:
        G.marker(svg, "square", X(float(r["eps"])), Y(float(r["l_star"])), G.SERIES[3], f"D {r['D']}, between l {r['l']}: {float(r['l_star']):.1f}, forecast {r['forecast_l_star']}")
    G.legend(svg, 1000 - 16, top + height + 54, [("0.356 ε^(−3/2), dashed", G.SERIES[9]), ("cubic-oscillator forecast", G.SERIES[0]), ("classical term alone", G.SERIES[1])])
    print("kind, l, D, eps, l_star, L eps^1.5, forecast l*, classical l*")
    for r in ons + cro:
        print(r["kind"], r["l"], r["D"], r["eps"], r["l_star"], r["L_eps_p"], r["forecast_l_star"], r["classical_l_star"])
    h = G.footnote(svg, ["solver/newmath/at_ring_end_onsets.csv", "solver/newmath/wave_lobes_zeros.csv", "solver/newmath/at_ring_end.py onsets"], None, ["numerical evidence"], top + height + 56, REPO)
    return svg.finish(h)


def wave():
    rows = sorted(read("at_ring_end_wave.csv"), key=lambda r: (int(r["l"]), float(r["D"])))
    svg = G.Svg(1000)
    y = G.caption(svg, 16, 26, "Where the growing wave sits against the light rings",
                  "x of the density peak of the leading wave over the first half echo (dots), and its extent at the start (bar, 10 % of the peak). Lines: closed rays, stable and unstable.")
    ls = sorted({int(r["l"]) for r in rows})
    Ds = sorted({float(r["D"]) for r in rows})
    pw, ph = 250, 200
    top = y + 10
    out = []
    for i, l in enumerate(ls):
        for j, D in enumerate(Ds):
            r = next((q for q in rows if int(q["l"]) == l and float(q["D"]) == D), None)
            if r is None:
                continue
            px, py = 80 + j * (pw + 55), top + i * (ph + 90)
            X, Y = G.axes(svg, px, py, pw, ph, (-0.03, 0.78), (0.02, 0.3, "log"), "phase of the half echo", "x (log scale)",
                          yfmt=lambda v: f"{v:g}" if v in (0.02, 0.05, 0.1, 0.2) else "")
            svg.text(px + 6, py + 16, f"l {l}, D {D:g}", size=12, fill=G.INK, weight="bold")
            for kind, col, dash in (("stable", G.SERIES[0], None), ("unstable", G.SERIES[1], "5 3")):
                if r[kind + "_0"]:
                    polyline(svg, [(X(float(p)), Y(float(r[f"{kind}_{p}"]))) for p in PHASES], col, dash=dash, width=1.5)
            svg.add(f'<line x1="{X(0):.1f}" y1="{Y(float(r["x_lo"])):.1f}" x2="{X(0):.1f}" y2="{Y(float(r["x_hi"])):.1f}" stroke="{G.SERIES[2]}" stroke-width="5"/>')
            for p in PHASES:
                G.marker(svg, "circle", X(float(p)), Y(float(r[f"wave_{p}"])), G.SERIES[2], f"l {l}, D {D:g}, phase {p}: wave at x {float(r['wave_' + p]):.4f}")
            svg.text(px + pw - 6, py + ph - 8, "rings of " + r["ring_sample"].replace("_nq320", ""), size=10, anchor="end")
            out.append((l, D, r))
    bottom = top + len(ls) * (ph + 90)
    G.legend(svg, 1000 - 16, bottom - 20, [("growing wave", G.SERIES[2]), ("stable ring", G.SERIES[0]), ("unstable ring (dashed)", G.SERIES[1])])
    print("l, D, wave x at phases 0 0.25 0.5 0.75, stable x, unstable x, width in ln x")
    for l, D, r in out:
        print(l, D, [r[f"wave_{p}"] for p in PHASES], [r[f"stable_{p}"] for p in PHASES], [r[f"unstable_{p}"] for p in PHASES], r["sigma_lnx"])
    h = G.footnote(svg, ["solver/newmath/at_ring_end_wave.csv", "solver/newmath/at_ring_end.py wave"], None, ["numerical evidence", "rings at D 3.46268 and 3.475 are those of D 3.4575, where closed rays exist"], bottom, REPO)
    return svg.finish(h)


def main():
    status = 0
    for name, fn in (("at_ring_end_collapse.svg", collapse), ("at_ring_end_onsets.svg", onsets), ("at_ring_end_wave.svg", wave)):
        text, out = fn(), os.path.join(HERE, name)
        if "--mutate=stale" in sys.argv:
            text += " "
        if "--check" in sys.argv:
            try:
                with open(out) as f:
                    same = f.read() == text
            except FileNotFoundError:
                same = False
            print(name, "is current" if same else "DIFFERS")
            status |= 0 if same else 1
        else:
            with open(out, "w") as f:
                f.write(text)
    return status


if __name__ == "__main__":
    sys.exit(main())
