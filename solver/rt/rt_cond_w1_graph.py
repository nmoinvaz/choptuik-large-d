#!/usr/bin/env python3
"""kappa_w.svg and kappa_w.csv: the RT Jacobian's condition number in RT's weighted l1 norm at D 4, 10 and 20.

Reads the records of rt_cond_w1.py (f64.jsonl, sens.jsonl, mapped.jsonl, ensemble.jsonl, arb.jsonl) and rt_map_dump.py
(dumps.jsonl) from a task folder of the raw-data repository, prints the numbers as tables, and writes kappa_w.csv,
kappa_w_ensemble.csv and kappa_w.svg there. A mapped profile's state depends on the BLAS build (rt_map_dump.py), so
the ensemble records, one per BLAS setting, give each mapped case a range, drawn as a bar through the marker.
Series: kappa_w (weighted l1, RT's norm), kappa_1 (the same norm with all weights 1) and kappa_2 (the spectral value
of #91), all of the same collocation Jacobian at the same state and grid; the marker shape is the grid. The three norms
of a case come from one inverse, so they share its rounding: a case whose perturbation test moved kappa_w by 1% or more
is not resolved.
Standard library; the primitives are hp/data_graphs.py.

    git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw   (beside the repository, once)
    python3 solver/rt/rt_cond_w1_graph.py ../choptuik-large-d-raw/I373-dh170
"""
import csv
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
from data_graphs import INK, INK_SOFT, SERIES, SHAPES, Svg, axes, better_hint, callout, caption, footnote, host_specs, legend, marker  # noqa: E402
from data_stamp import data_stamp  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
WIDTH, X, W, H = 1080, 90, 900, 420
FILES = ("f64.jsonl", "sens.jsonl", "mapped.jsonl")
SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
SERIES_OF = (("kappa_w", "κ_w, RT's weighted ℓ¹ norm", SERIES[0]),
             ("kappa_1", "κ₁, unweighted ℓ¹", SERIES[1]),
             ("kappa_2", "κ₂, spectral (#91's norm)", SERIES[-1]))
COLS = ("D", "grid", "L", "state", "origin", "F_rt", "norm_J_w", "norm_inv_w", "kappa_w", "kappa_1", "kappa_2", "kappa_2_91",
        "kappa_w_perturb_change", "resolved", "sens_min_ratio", "sens_max_ratio", "mu_x0.1", "mu_x10", "phase_x0.1",
        "phase_x10", "n_realizations", "kappa_w_min", "kappa_w_max", "kappa_2_min", "kappa_2_max")
ENS_COLS = ("case", "D", "grid", "setting", "F_rt", "kappa_w", "kappa_1", "kappa_2", "kappa_w_perturb_change", "resolved")


def pow10(v):
    return "10" + str(int(round(v))).translate(SUP)


def load(folder, name):
    p = os.path.join(folder, name)
    if not os.path.exists(p):
        return []
    with open(p) as fh:
        return [json.loads(line) for line in fh if line.strip()]


def ref91(folder):
    """#91's kappa_2 per (state file, grid): rt_kappa.jsonl (f64 on RT states) and kappa_mp.jsonl (arb on mapped profiles)."""
    out = {}
    for name, key in (("rt_kappa.jsonl", "state"), ("kappa_mp.jsonl", "src")):
        p = os.path.join(folder, "..", "I91-mac", name)
        if os.path.exists(p):
            with open(p) as fh:
                for line in fh:
                    r = json.loads(line)
                    out[(os.path.basename(r[key]), tuple(r["grid"]))] = r["kappa"]
    return out


def ensemble(folder):
    """{(D, grid): [record with its BLAS setting]} from ensemble.jsonl; the state file name is D20_24x21_v1.npz."""
    dumps = {r["out"]: r["blas"] for r in load(folder, "dumps.jsonl")}
    out = {}
    for r in load(folder, "ensemble.jsonl"):
        if r.get("mutate") or r.get("kind") != "f64":
            continue
        b = dumps.get(r["state"], {})
        r = dict(r, setting=f"{b.get('OPENBLAS_NUM_THREADS', '?')} threads, {b.get('OPENBLAS_CORETYPE', '?')} kernels")
        out.setdefault((r["D"], tuple(r["grid"])), []).append(r)
    return out


def cases(folder):
    """One row per (state, grid): the record with the perturbation test if any, the sensitivity from any."""
    byk = {}
    old = ref91(folder)
    for name in FILES:
        for r in load(folder, name):
            if r.get("mutate") or r.get("kind") != "f64":
                continue
            k = (r["state"], tuple(r["grid"]))
            row = byk.setdefault(k, {})
            for key in ("kappa_w_change", "kappa_w_sens"):
                if key in r:
                    row[key] = r[key]
            row.setdefault("rec", r)
    out = []
    ens = ensemble(folder)
    for (state, grid), row in byk.items():
        r = row["rec"]
        e = ens.get((r["D"], grid), []) if r.get("mapped") else []
        rng = {f"{k}_{m}": (min if m == "min" else max)(x[k] for x in e) if e else None for k in ("kappa_w", "kappa_2")
               for m in ("min", "max")}
        s = row.get("kappa_w_sens")
        ratios = {n: v / s["base"] for n, v in s.items() if n != "base"} if s else {}
        ch = row.get("kappa_w_change")
        out.append(dict(
            D=r["D"], grid=f"{grid[0]}x{grid[1]}", L=r["L"], state=state,
            origin="mapped hp profile" if r.get("mapped") else "resampled RT solution" if r.get("resampled") else "RT solution",
            F_rt=r.get("F"), norm_J_w=r["norm_J"], norm_inv_w=r["norm_inv"], kappa_w=r["kappa_w"],
            kappa_1=r["kappa_1"], kappa_2=r["kappa_2"], kappa_2_91=old.get((state, grid)), kappa_w_perturb_change=ch,
            resolved=None if ch is None else abs(ch) < 1e-2,
            sens_min_ratio=min(ratios.values()) if ratios else None,
            sens_max_ratio=max(ratios.values()) if ratios else None, n_realizations=len(e) or None, **rng,
            **{n.replace(" ", "_"): ratios.get(n) for n in ("mu x0.1", "mu x10", "phase x0.1", "phase x10")}))
    return sorted(out, key=lambda c: (c["D"], c["L"], c["state"]))


def arb_rows(folder):
    """One row per arb run, with the f64 kappa_w of the same stored state (ensemble.jsonl) and their relative difference."""
    out = []
    f64 = {r["state"]: r["kappa_w"] for r in load(folder, "ensemble.jsonl") if not r.get("mutate")}
    for r in load(folder, "arb.jsonl"):
        if r.get("mutate"):
            continue
        at2 = r.get("at_prec2")
        f = f64.get(r["state"])
        out.append(dict(D=r["D"], grid=f"{r['grid'][0]}x{r['grid'][1]}", L=r["L"], state=r["state"], prec="/".join(map(str, r["prec"])),
                        kappa_w=r["kappa_w"], residual_w=r.get("residual_w"), err_bound=r.get("kappa_w_err_bound"),
                        kappa_w_prec2=at2["kappa_w"] if at2 else None, agreement=r.get("precision_agreement"),
                        resolved=r.get("resolved"), kappa_w_f64=f, arb_over_f64=r["kappa_w"] / f - 1 if f else None))
    return sorted(out, key=lambda c: (c["D"], c["L"], c["prec"]))


def g(v, fmt="%.4g"):
    return "" if v is None else fmt % v if not isinstance(v, (bool, str)) else str(v)


def ens_table(folder):
    ens = ensemble(folder)
    if not ens:
        return []
    print()
    print("| D | grid | settings | F range | kappa_w min | kappa_w max | max/min | kappa_2 min | kappa_2 max | max/min |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for (D, grid), e in sorted(ens.items()):
        kw, k2, F = [x["kappa_w"] for x in e], [x["kappa_2"] for x in e], [x["F"] for x in e]
        print(f"| {D:.4f} | {grid[0]}x{grid[1]} | {len(e)} | {min(F):.2g} .. {max(F):.2g} | {min(kw):.4g} | {max(kw):.4g} | "
              f"{max(kw) / min(kw):.3g} | {min(k2):.4g} | {max(k2):.4g} | {max(k2) / min(k2):.3g} |")
    return [dict(case=x["state"], D=D, grid=f"{grid[0]}x{grid[1]}", setting=x["setting"], F_rt=x["F"], kappa_w=x["kappa_w"],
                 kappa_1=x["kappa_1"], kappa_2=x["kappa_2"], kappa_w_perturb_change=x.get("kappa_w_change"),
                 resolved=x.get("resolved")) for (D, grid), e in sorted(ens.items()) for x in e]


def tables(rows, arb, folder):
    print("| D | grid | state | RT residual | norm J_w | norm J^-1_w | kappa_w | kappa_1 | kappa_2 | #91 kappa_2 | perturb change | sens ratios |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for c in rows:
        sens = "" if c["sens_min_ratio"] is None else f"{c['sens_min_ratio']:.3g} .. {c['sens_max_ratio']:.3g}"
        print(f"| {c['D']:.4f} | {c['grid']} | {c['origin']} | {g(c['F_rt'], '%.1e')} | {c['norm_J_w']:.4g} | {c['norm_inv_w']:.4g} | "
              f"{c['kappa_w']:.4g} | {c['kappa_1']:.4g} | {c['kappa_2']:.4g} | {g(c['kappa_2_91'])} | {g(c['kappa_w_perturb_change'], '%.1e')} | {sens} |")
    if arb:
        print()
        print("| D | state | bits | kappa_w (arb) | kappa_w (f64) | arb / f64 - 1 | residual | error bound | at second precision | agreement | resolved |")
        print("|---|---|---|---|---|---|---|---|---|---|---|")
        for a in arb:
            print(f"| {a['D']:.4f} | {a['state']} | {a['prec']} | {a['kappa_w']:.6g} | {g(a['kappa_w_f64'], '%.6g')} | {g(a['arb_over_f64'], '%.2e')} | "
                  f"{g(a['residual_w'], '%.1e')} | {g(a['err_bound'], '%.1e')} | {g(a['kappa_w_prec2'], '%.6g')} | "
                  f"{g(a['agreement'], '%.1e')} | {g(a['resolved'])} |")
        # control: the comparison must fail between realizations of different maps
        base = next((a for a in arb if a["state"] == "D20_24x21_v1.npz"), None)
        other = {r["state"]: r["kappa_w"] for r in load(folder, "ensemble.jsonl")}.get("D20_24x21_v4.npz")
        if base and other:
            print(f"control: D20_24x21_v1 arb against D20_24x21_v4 f64: {base['kappa_w'] / other - 1:.3f} (must exceed 1e-3 in size)")


def data_commit(folder):
    """the last commit of the raw-data repository that changed the records the graph draws"""
    records = [os.path.join(folder, n) for n in FILES + ("ensemble.jsonl",)]
    records += [os.path.join(folder, "..", "I91-mac", n) for n in ("rt_kappa.jsonl", "kappa_mp.jsonl")]
    return data_stamp(*(os.path.abspath(p) for p in records if os.path.exists(p)), repo=folder, abbrev=7)


def sci(v):
    m, e = f"{v:.1e}".split("e")
    return f"{m}e{int(e)}"


def draw(rows, folder):
    grids = sorted({c["grid"] for c in rows}, key=lambda s: (int(s.split("x")[0]) * int(s.split("x")[1]), s))
    shape = {gr: SHAPES[i % len(SHAPES)] for i, gr in enumerate(grids)}
    ds = sorted({c["D"] for c in rows})
    vals = [math.log10(c[k]) for c in rows for k, _, _ in SERIES_OF]
    elo, ehi = math.floor(min(vals)), math.ceil(max(vals)) + 1
    svg = Svg(WIDTH)
    svg.text(16, 28, "The RT Jacobian's condition number in RT's weighted ℓ¹ norm, D 4 to 20", size=15, fill=INK, weight="bold")
    y0 = caption(svg, X, 58, "κ of the collocation Jacobian J at each state and grid, three norms of the same inverse",
                 "Marker shape is the grid. D 4 and 10 are RT solutions of #91; D 20 is an hp profile mapped onto the grid, not an RT solution.")
    xm, ym = axes(svg, X, y0, W, H, (ds[0] - 3, ds[-1] + 3), (elo, ehi), "dimension D", "condition number κ (log scale)",
                  xfmt=lambda v: f"{v:g}", yfmt=pow10)
    pos = {}
    for c in rows:
        for si, (key, lab, col) in enumerate(SERIES_OF):
            dx = (si - 1) * 1.5 + (grids.index(c["grid"]) - (len(grids) - 1) / 2) * 0.3
            px, py = xm(c["D"] + dx), ym(math.log10(c[key]))
            if c["kappa_w_min"] is not None and key in ("kappa_w", "kappa_2"):
                svg.line(px, ym(math.log10(c[key + "_min"])), px, ym(math.log10(c[key + "_max"])), col, 2)
            pos[(c["D"], c["grid"], key)] = (px, py)
            res = {True: "resolved", False: "NOT resolved", None: "no perturbation test"}[c["resolved"]]
            marker(svg, shape[c["grid"]], px, py, col, f"D {c['D']:.4f}, {c['grid']}, {c['origin']}: {lab} {c[key]:.4g} (kappa_w {res} in f64)")
    legend(svg, X + W - 8, y0 + 20, [(lab, col) for _, lab, col in SERIES_OF])
    lx = X + 8
    for gr in grids:
        marker(svg, shape[gr], lx + 6, y0 + 16, INK_SOFT, f"grid {gr}")
        svg.text(lx + 16, y0 + 20, gr, size=11, fill=INK)
        lx += 16 + 8 * len(gr) + 14
    last = [c for c in rows if c["D"] == ds[-1]]
    top = max(last, key=lambda c: c["kappa_w_max"] or c["kappa_w"])
    big = max((c for c in rows if c["D"] == 10.0), key=lambda c: c["L"], default=None)
    if big:
        px, py = pos[(big["D"], big["grid"], "kappa_w")]
        callout(svg, px, py, f"D 10 {big['grid']}: κ_w {sci(big['kappa_w'])} against κ₂ {sci(big['kappa_2'])}", dx=40, dy=55)
        px, py = pos[(big["D"], big["grid"], "kappa_2")]
        old = f"; #91 recorded {sci(big['kappa_2_91'])}" if big["kappa_2_91"] else ""
        callout(svg, px, py, f"f64 rounding of an unresolved inverse{old}", dx=-50, dy=40)
    if top is not big:
        px, py = pos[(top["D"], top["grid"], "kappa_w")]
        lab = f"D {top['D']:.2f} {top['grid']}: κ_w {sci(top['kappa_w'])}"
        if top["n_realizations"]:
            py = ym(math.log10(top["kappa_w_max"]))
            lab = (f"D {top['D']:.2f}: κ_w {sci(min(c['kappa_w_min'] or c['kappa_w'] for c in last))} to "
                   f"{sci(top['kappa_w_max'])}, {sum(c['n_realizations'] or 0 for c in last)} maps")
        callout(svg, px, py, lab, dx=-40, dy=-40)
    better_hint(svg, X, y0, W, H, where="right", label="better conditioned", reverse=True)
    warn = ["D 10 κ₁, κ₂: unresolved f64 inverse", "μ and phase weights are conventions"]
    if any(c["n_realizations"] for c in rows):
        warn.append("bars: range over 5 BLAS settings, not a bound")
    height = footnote(svg, [f"solver/rt/rt_cond_w1.py records at raw {data_commit(folder)}, f64 full inverse",
                            "states: raw I91-mac, hp profiles; I373-dh170"],
                      "dh170-fedora, " + host_specs(), warn, y0 + H + 56, REPO)
    with open(os.path.join(folder, "kappa_w.svg"), "w") as fh:
        fh.write(svg.finish(height))


def main():
    folder = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "..", "..", "choptuik-large-d-raw", "I373-dh170")
    rows, arb = cases(folder), arb_rows(folder)
    if not rows:
        sys.exit(f"no f64 records in {folder}")
    tables(rows, arb, folder)
    ens = ens_table(folder)
    with open(os.path.join(folder, "kappa_w.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(COLS)
        for c in rows:
            w.writerow([c[k] for k in COLS])
    if ens:
        with open(os.path.join(folder, "kappa_w_ensemble.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=ENS_COLS)
            w.writeheader()
            w.writerows(ens)
    if arb:
        with open(os.path.join(folder, "kappa_w_arb.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(arb[0]))
            w.writeheader()
            w.writerows(arb)
    draw(rows, folder)
    print(f"wrote kappa_w.csv, kappa_w.svg{', kappa_w_ensemble.csv' if ens else ''}{' and kappa_w_arb.csv' if arb else ''} in {folder}")


if __name__ == "__main__":
    main()
