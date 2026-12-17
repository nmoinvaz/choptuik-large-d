#!/usr/bin/env python3
"""The graph of m_wall.py (#1153): the measured M changes of Delta against D with forms F1 and F2 fitted on the nine
changes, each form's forecast at W56, and from F2 the M the walk needs and the hours per walk point below D 3.009.

    cd hp && python3 i1153/m_wall.py plot [--svg data/m_wall_lowD.svg]
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, callout, caption, footnote, marker  # noqa: E402
import m_wall as W  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
C_F2, C_F1, C_MEAS, C_F3, C_GRAY = SERIES[0], SERIES[1], SERIES[2], SERIES[6], SERIES[9]


def poly(svg, pts, color, width=2, dash=None):
    d = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
    da = f' stroke-dasharray="{dash}"' if dash else ""
    svg.add(f'<polyline points="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')


def band(svg, upper, lower, color):
    d = " ".join(f"{x:.1f},{y:.1f}" for x, y in upper + lower[::-1])
    svg.add(f'<polygon points="{d}" fill="{color}" fill-opacity="0.15" stroke="none"/>')


def vbar(svg, x, y0, y1, color, title):
    svg.add(f'<g><line x1="{x:.1f}" y1="{y0:.1f}" x2="{x:.1f}" y2="{y1:.1f}" stroke="{color}" stroke-width="3" '
            f'stroke-linecap="round"/><title>{title}</title></g>')


def decade(v):
    e = math.log10(v)
    return f"1e{round(e)}" if abs(e - round(e)) < 1e-9 else ""


def main(out):
    ch = W.changes()
    S = W.sets(ch)
    f1, f2 = W.f1_fit(S["nine"]), W.f2_fit(S["nine"])
    fc = W.forecast()
    svg = Svg(1000)

    # ---- panel 1: the measured changes and the forms ----
    X, PW, PH = 96, 860, 300
    y0 = caption(svg, 16, 22, "Δ's M error grows like exp(−κβM) as D falls toward 3, faster than a doubling per fixed step",
                 "|Δ(384) − Δ(320)| measured (marks), forms F1 and F2 fitted on the nine changes at D 3.0145–3.028 "
                 "(lines), each form's forecast at W56 (bars, range of fit choices)")
    xr = (3.004, 3.05)
    xm, ym = axes(svg, X, y0 + 10, PW, PH, xr, (1e-11, 3e-5, "log"), "dimension D", "|Δ(384) − Δ(320)|",
                  xfmt=lambda v: f"{v:.3f}", yfmt=decade)
    Ds = [W56 + i * (xr[1] - W56) / 200 for i in range(201)]
    clip = lambda v: min(max(v, 1e-11), 3e-5)  # noqa: E731
    p2 = [(xm(d), ym(clip(abs(W.f2_at(f2, d))))) for d in Ds]
    p1 = [(xm(d), ym(clip(abs(W.f1_at(f1, d))))) for d in Ds if abs(W.f1_at(f1, d)) >= 1e-11]
    poly(svg, p2, C_F2)
    poly(svg, p1, C_F1, dash="6 4")
    svg.text(xm(3.0335), ym(abs(W.f2_at(f2, 3.0335))) - 12, f"F2: e = A exp(−κβM), κ {f2['kappa']:.3f}", size=11,
             fill=C_F2, anchor="start")
    dl = 3.0335
    svg.text(xm(dl) - 8, ym(abs(W.f1_at(f1, dl))) + 20, f"F1: doubling per {f1['h']:.4f} in D", size=11, fill=C_F1,
             anchor="end")
    shapes = {"tilted": "circle", "floor": "square"}
    for p in S["nine"] + [q for q in S["nine_pilot"] if q not in S["nine"]]:
        lab = "22-node floor solve" if p["src"] == "floor" else f"tilted, {p['chart']}"
        marker(svg, "diamond" if p["chart"] == "pilot" else shapes[p["src"]], xm(p["D"]), ym(abs(p["c"])), C_MEAS,
               f"D {p['D']} {lab}: {p['c']:.4e}")
    for p in S["nine_pilot_dd384"]:
        if p["src"] == "dd" and p["D"] <= xr[1]:
            marker(svg, "triangle", xm(p["D"]), ym(abs(p["c"])), C_GRAY, f"D {p['D']} dd (untilted): {p['c']:.4e}")
    svg.text(xm(3.0215), ym(1.2e-7) - 10, "measured on the tilted charts", size=11, fill=C_MEAS, anchor="start")
    svg.text(xm(3.046), ym(1.4e-10), "dd, untilted", size=11, fill=C_GRAY, anchor="middle")
    # forecasts at W56: F1 and F2 at its D (their lines end there), the kit's left of it and F3 right of it
    fx = xm(W56)
    F = fc["forms"]
    for name, col, d, x in (("F1", C_F1, F["F1"], fx), ("F2", C_F2, F["F2"], fx), ("F3", C_F3, F["F3"], fx + 14)):
        vbar(svg, x, ym(abs(d["lo"])), ym(abs(d["hi"])), col, f"{name} at W56: {d['lo']:.3e} to {d['hi']:.3e}")
        marker(svg, "circle", x, ym(abs(d["central"])), col, f"{name} at W56: {d['central']:.3e}")
    kx = fx - 14
    vbar(svg, kx, ym(1.9e-6), ym(2.3e-6), C_GRAY, "the M 384 kit's forecast at W56: -1.9e-6 to -2.3e-6")
    svg.text(fx - 22, ym(abs(F["F1"]["central"])) + 4, "F1", size=11, fill=C_F1, anchor="end")
    svg.text(fx - 22, ym(abs(F["F2"]["central"])) + 4, "F2", size=11, fill=C_F2, anchor="end")
    svg.text(fx + 22, ym(abs(F["F3"]["lo"])) + 2, "F3", size=11, fill=C_F3, anchor="start")
    svg.text(kx - 8, ym(1.9e-6) + 10, "M 384 kit", size=11, fill=C_GRAY, anchor="end")
    # B384's measured change at W56 (m_wall.py score), when it has been scored
    sp = os.path.join(W.DATA, "m_wall_score.csv")
    if os.path.exists(sp):
        b = next(r for r in W.rows("m_wall_score.csv") if r["record"].startswith("kit"))
        bx, by = fx + 28, ym(abs(float(b["c_obs"])))
        marker(svg, "square", bx, by, C_MEAS, f"B384, M 320 -> 384 at W56: {float(b['c_obs']):.4e} ({b['status']})")
        callout(svg, bx, by, f"B384 measured {float(b['c_obs']):.2e}", dx=34, dy=-20)
    svg.text(fx, y0 + 10 + PH - 18, "W56", size=11, fill=INK_SOFT, anchor="middle")
    svg.line(fx, y0 + 10 + PH - 12, fx, y0 + 10 + PH, INK_SOFT)

    # ---- panels 2 and 3: the M needed and the hours per walk point ----
    y1 = y0 + 10 + PH + 60
    y1 = caption(svg, 16, y1, "From F2: the M that holds Δ's M error at a bar, and what a walk point then costs",
                 "lines: F2 fitted on the nine, β/√(D − 3) held at W56's; bands: the other F2 fit choices, both β "
                 "extrapolations and the call exponent q 2.68–3.16")
    PW2, PH2, X2 = 360, 240, 96
    X3 = X2 + PW2 + 140
    dr = (3.0, 3.0095)
    xm2, ym2 = axes(svg, X2, y1 + 10, PW2, PH2, dr, (0, 2400), "dimension D", "harmonics M",
                    xfmt=lambda v: f"{v:.3f}", yfmt=lambda v: f"{v:.0f}")
    xm3, ym3 = axes(svg, X3, y1 + 10, PW2, PH2, dr, (1, 1000, "log"), "dimension D", "hours per walk point",
                    xfmt=lambda v: f"{v:.3f}", yfmt=lambda v: f"{v:g}")
    fits = {k: W.f2_fit(S[k]) for k in ("nine", "nine_pilot", "nine_pilot_dd384", "all256")}
    q, ql, qh = W.cost_exponent()
    qlo, qhi = min(ql, qh), max(ql, qh)
    call320, calls, *_ = W.walk_calls()
    grid = [3.001 + i * (W56 - 3.001) / 80 for i in range(81)]
    svg.line(X2, ym2(320), X2 + PW2, ym2(320), INK_SOFT)
    svg.text(X2 + PW2 - 4, ym2(320) + 14, "the walk's M 320", size=11, fill=INK_SOFT, anchor="end")
    for tol, col, lab in ((1e-9, C_F2, "1e-9"), (5e-11, SERIES[1], "5e-11, the walk check's bar")):
        Mc = [W.m_needed(fits["nine"], d, tol, "flat") for d in grid]
        Ms = [[W.m_needed(f, d, tol, m) for f in fits.values() for m in ("flat", "trend")] for d in grid]
        band(svg, [(xm2(d), ym2(max(v))) for d, v in zip(grid, Ms)], [(xm2(d), ym2(min(v))) for d, v in zip(grid, Ms)],
             col)
        poly(svg, [(xm2(d), ym2(m)) for d, m in zip(grid, Mc)], col)
        hc = [calls * call320 * (m / 320) ** q / 3600 for m in Mc]
        hl = [calls * call320 * (min(v) / 320) ** qlo / 3600 for v in Ms]
        hh = [calls * call320 * (max(v) / 320) ** qhi / 3600 for v in Ms]
        band(svg, [(xm3(d), ym3(min(h, 1000))) for d, h in zip(grid, hh)], [(xm3(d), ym3(h)) for d, h in zip(grid, hl)],
             col)
        poly(svg, [(xm3(d), ym3(h)) for d, h in zip(grid, hc)], col)
        for d in W.WALL_D:
            m = W.m_needed(fits["nine"], d, tol, "flat")
            h = calls * call320 * (m / 320) ** q / 3600
            marker(svg, "circle", xm2(d), ym2(m), col, f"D {d}, bar {tol:g}: M {m:.0f}")
            marker(svg, "circle", xm3(d), ym3(h), col, f"D {d}, bar {tol:g}: M {m:.0f}, {h:.0f} h per point")
        dlab = 3.0045
        mlab = W.m_needed(fits["nine"], dlab, tol, "flat")
        off = -26 if tol < 1e-10 else 30
        svg.text(xm2(dlab) + 6, ym2(mlab) + off, f"bar {lab}", size=11, fill=col, anchor="start")
        hlab = calls * call320 * (mlab / 320) ** q / 3600
        svg.text(xm3(dlab) + 6, ym3(hlab) + off, f"bar {lab}", size=11, fill=col, anchor="start")

    srcs = ["hp/data/delta_tilted_lowD.csv, delta_mchange_floor_lowD.csv, delta_dd_lowD.csv, f1_beta_lowD.csv, "
            "walk_cost.csv; raw I1033-win2/cost2.jsonl (q); fits by solver/proof/la.py"]
    machine = (f"cost: W56's M 320 call {call320:.0f} s on mm5 (M5 Pro, 10 threads) × (M/320)^{q:.2f}, "
               f"{calls:g} calls per point; graph by hp/i1153/m_wall_plot.py")
    height = footnote(svg, srcs, machine, [], y1 + 10 + PH2 + 50, REPO)
    open(out, "w").write(svg.finish(height))
    print("wrote", out)


W56 = W.W56

if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(HERE), "data", "m_wall_lowD.svg"))
