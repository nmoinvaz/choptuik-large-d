#!/usr/bin/env python3
"""ring_waves_pulse.py: when in the half echo does a wave on solution 1 gain and when does it lose (notes/RING_WAVES_CAUSE.md section 10)?

Input is the series of `ring_waves_cause.py energy --ps=0,2,one,xn --S=96 --series=...`: for the leading wave of (D, l) and each of 96 moments tau of a half echo T, the terms of the energy identity
over the energy, for the energies int x^p c x^n G dx (p = 0, 2: `0`, `2`), int x^n G dx (`one`) and int G dx (`xn`).  The feed is vol + dc + da + dw_t, the work is flux + transport + inner (the edge at x_min, weights 1 and x^-n), the gain is the
feed, the loss is -work, and the rate d ln E / d tau is feed + work.  A gain or a loss at a moment is real where the three energies `0`, `one` and `xn` agree in the sign of the rate.
  spells   the moments where the frozen V = a^2 (c^2 / x^2 - 1) has a local minimum in 0.01 < x < 1 (a well, a stable light ring) and its complement (no well)
  travel   the time of the outgoing ray dx/dtau = x + c(x, tau) from x = 0.1 to x = 1, by launch moment
  delay    the lag of the peak of the cyclic cross correlation of a spell's 0/1 indicator with the loss, parabolic at the peak, in fractions of T
  share    the part of the loss in the spell extended by the travel time r (mean over the launches in the spell) [a, b + r] and in the spell shifted by it [a + r, b + r], against the part of the time;
           the measured delay is reported beside, not used for the windows
Commands:
    ring_waves_pulse.py merge OUT.csv SERIES.csv ...                    concatenate the series of the runs into ring_waves_pulse_series.csv
    ring_waves_pulse.py run SERIES.csv ENERGY.csv BGDIR [--csv=ring_waves_pulse.csv] [--spells=ring_waves_pulse_spells.csv]
    ring_waves_pulse.py planted                                         spell finder, ray time and delay on closed forms
    ring_waves_pulse.py tables ring_waves_pulse.csv                     the markdown tables of the note
Checks of `run` (each row, exit 1 if one fails): the means of the terms over the half echo add up to 2 Re lambda within 1e-3; the means over the even moments equal the rows of ENERGY.csv (ring_waves_cause_energy.csv)
within 1e-3 where it has the row; the terms equal d ln E / d tau, taken by FFT from the series of E, within 0.01 of the largest rate.
Controls (each must exit 1): --mutate=signflux and --mutate=notrans on `run`; --mutate=wrongdv, --mutate=wrongray, --mutate=lag, --mutate=nofft on `planted`.  Float64 only."""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OPTS = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
mutate = OPTS.get("mutate")
assert mutate in (None, "signflux", "notrans", "wrongdv", "wrongray", "lag", "nofft"), mutate
_argv = sys.argv
sys.argv = [sys.argv[0]]
sys.path.insert(0, HERE)
import ring_waves_cause as rc  # noqa: E402
import ring_waves as rw  # noqa: E402
sys.argv = _argv

WEIGHTS = ("0", "2", "one", "xn")
REAL = ("0", "one", "xn")
TERMS = ("vol", "dc_t", "dc_x", "da_t", "da_x", "transport", "dw_t")
STATES = {"3.4": "lift1231_D3.4000_M192_nq400", "3.45": "lowDmac15_D3.4500_M160_nq400", "3.5": "lift1231_D3.5000_M192_nq240", "3.55": "lowDhm_D3.5500_M96_nq240", "3.6": "lowDhm_D3.6000_M96_nq240",
          "3.8": "lift1231_D3.8000_M160_nq240"}
BAR_SUM, BAR_TABLE, BAR_POINT = 1e-3, 1e-3, 1e-2
SPELLS_HEAD = ["D", "T", "kind", "start", "end", "fraction", "ray_mean", "ray_min", "ray_max", "ray_from_start", "x_well_min", "x_well_max", "mutate"]
PULSE_HEAD = ["D", "l", "T", "re", "weight", "spell", "delay", "corr", "travel", "share_ext", "time_ext", "share_shift", "time_shift", "frac_gain", "frac_loss", "frac_disputed",
              "mean_rate", "sum_gap", "table_gap", "point_miss", "mutate"]


def load_series(path):
    """{(D, l): {weight: dict of arrays over j = 0..S}} with T, 2 Re lambda"""
    out = {}
    with open(path) as h:
        for r in csv.DictReader(h):
            if r["mutate"] and mutate is None: continue
            o = out.setdefault((r["D"], int(r["l"])), dict(T=float(r["T"]), re=float(r["re"]), w={}))
            w = o["w"].setdefault(r["weight"], {k: [] for k in ("j", "tau", "E", "flux", "inner") + TERMS})
            for k in w: w[k].append(float(r[k]))
    for o in out.values():
        for w in o["w"].values():
            for k in w: w[k] = np.array(w[k])
    return out


def rate_terms(w, flip=False):
    """feed, work and rate over j = 0..S-1 for one weight"""
    s = slice(0, -1); fl = -w["flux"][s] if flip else w["flux"][s]; inn = w["inner"][s]; tr = 0 * w["transport"][s] if mutate == "notrans" else w["transport"][s]
    feed = sum(w[k][s] for k in ("vol", "dc_t", "dc_x", "da_t", "da_x", "dw_t")); work = fl + tr + inn
    return feed, work, feed + work


def pointwise(w, T):
    """d ln E / d tau at the moments j = 0..S-1 from the series of E: ln E minus its mean growth is periodic, fitted by the trigonometric polynomial of S terms through the S moments (they are not
    evenly spaced: the marks are whole time steps) and differentiated.  Returns the rate and the mean growth"""
    S = len(w["E"]) - 1; lnE = np.log(w["E"]); g = (lnE[S] - lnE[0]) / T; tau = w["tau"][:S]; f = lnE[:S] - g * tau; u = 2 * np.pi * tau / T; K = np.arange(1, S // 2)
    A = np.hstack([np.ones((S, 1)), np.cos(np.outer(u, K)), np.sin(np.outer(u, K)), np.cos(u * (S // 2))[:, None]]); coef = np.linalg.solve(A, f)
    dA = np.hstack([np.zeros((S, 1)), -np.sin(np.outer(u, K)) * K, np.cos(np.outer(u, K)) * K, -np.sin(u * (S // 2))[:, None] * (S // 2)]); d = dA @ coef * (2 * np.pi / T) * (0.0 if mutate == "nofft" else 1.0)
    return g + d, g


def parab(c, i):
    """peak position near index i of the cyclic array c by a parabola through three points"""
    n = len(c); a, b, d = c[(i - 1) % n], c[i], c[(i + 1) % n]; den = a - 2 * b + d
    return i + (0.5 * (a - d) / den if den != 0 else 0.0)


def delay(ind, loss):
    """lag (in steps, 0 <= lag < n) at which the cyclic cross correlation of the 0/1 indicator ind with loss peaks, and the correlation coefficient there"""
    n = len(ind); a = ind - ind.mean(); b = loss - loss.mean(); den = np.sqrt((a * a).sum() * (b * b).sum())
    c = np.array([(a * np.roll(b, -s)).sum() for s in range(n)]) / den; i = int(np.argmax(c))
    if mutate == "lag": i = (i + 5) % n
    return parab(c, i) % n, float(c[i])


def window_mean(f, a, b):
    """integral of the trigonometric interpolant of the periodic f (n points j / n over the period 1, n even) over [a, b], exact, divided by its integral over the period"""
    n = len(f); F = np.fft.rfft(f) / n; k = np.arange(len(F)); tot = F[0].real * (b - a)
    for kk in range(1, len(F)):
        if 2 * kk == n: tot += F[kk].real * (np.sin(np.pi * n * b) - np.sin(np.pi * n * a)) / (np.pi * n)
        else: tot += 2 * (F[kk] * (np.exp(2j * np.pi * kk * b) - np.exp(2j * np.pi * kk * a)) / (2j * np.pi * kk)).real
    return float(tot / F[0].real)


def xvdv(c, xcx, a2, xa2x, x):
    """x dV/dx of V = a^2 (c^2 / x^2 - 1)"""
    k = 1.0 if mutate != "wrongdv" else 0.0
    return xa2x * (c ** 2 / x ** 2 - 1) + a2 * (2 * c * xcx - 2 * c ** 2) / x ** 2 * k


def wells(c, xcx, a2, xa2x, x):
    """per moment (rows): does V have a local minimum in the grid x (x dV/dx goes from - to +), and the x range of the minima.  Arrays are (moments, x)"""
    d = xvdv(c, xcx, a2, xa2x, x); m = (d[:, :-1] < 0) & (d[:, 1:] >= 0); has = m.any(1)
    lo = np.array([x[:-1][r].min() if r.any() else np.nan for r in m]); hi = np.array([x[:-1][r].max() if r.any() else np.nan for r in m]); return has, lo, hi


def runs(flag):
    """cyclic runs of True in flag (fractions of the period): list of (start, end) with end > start, end < start + 1"""
    n = len(flag)
    if flag.all(): return [(0.0, 1.0)]
    if not flag.any(): return []
    s = int(np.argmin(flag)); f = np.roll(flag, -s); out = []; i = 0
    while i < n:
        if f[i]:
            j = i
            while j < n and f[j]: j += 1
            out.append((((i + s) % n) / n, ((i + s) % n + (j - i)) / n)); i = j
        else: i += 1
    return out


def edge(has_fn, tau0, T, n=96, m=8):
    """the moments (fractions of T) of the changes of has_fn(tau) over a period, found on n points and bisected"""
    t = np.arange(n) / n; h = np.array([has_fn(tau0 + u * T) for u in t]); e = []
    for i in range(n):
        j = (i + 1) % n
        if h[i] != h[j]:
            lo, hi = t[i], t[i] + 1.0 / n
            for _ in range(m):
                mid = 0.5 * (lo + hi)
                if has_fn(tau0 + mid * T) == h[i]: lo = mid
                else: hi = mid
            e.append((0.5 * (lo + hi) % 1.0, bool(h[j])))
    return h, e


def ray_times(ctab, xg, tg, T, x0=0.1, n=96, steps_per=480):
    """times for the outgoing ray dx/dtau = x + c(x, tau) from x0 to 1, launched at the n moments j T / n; ctab (len(tg), len(xg)) is c on the periodic tau grid tg (one period, uniform)"""
    from scipy.interpolate import RegularGridInterpolator
    tt = np.concatenate([tg, [tg[0] + T]]); ct = np.vstack([ctab, ctab[:1]]); f = RegularGridInterpolator((tt, xg), ct, bounds_error=False, fill_value=None)
    sgn = -1.0 if mutate == "wrongray" else 1.0

    def rhs(t, x): return x + sgn * f(np.stack([t % T, np.clip(x, xg[0], xg[-1])], 1))
    h = T / steps_per; t0 = np.arange(n) * T / n; t = t0.copy(); x = np.full(n, x0); out = np.full(n, np.nan)
    for _ in range(4 * steps_per):
        k1 = rhs(t, x); k2 = rhs(t + h / 2, x + h / 2 * k1); k3 = rhs(t + h / 2, x + h / 2 * k2); k4 = rhs(t + h, x + h * k3); xn = x + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        hit = (xn >= 1.0) & np.isnan(out); out[hit] = (t[hit] - t0[hit]) + h * (1.0 - x[hit]) / (xn[hit] - x[hit]); x, t = xn, t + h
        if not np.isnan(out).any(): break
    return out


def background_tables(bg, T, n=96):
    """the frozen-V fields on a log x grid at n moments, and c on the (tau, x) grid of the rays"""
    x = np.geomspace(0.01, 1.0, 600); Hs = rc.hs_of(bg, x); tau = np.arange(n) * T / n; F = [bg.fields(Hs, t) for t in tau]
    return x, tau, F


def spell_rows(bg, T, n=96):
    """the flags of a well at n moments, its edges, the ray times by launch moment, and the x range of the minima at each moment"""
    x = np.geomspace(0.01, 1.0, 600); Hs = rc.hs_of(bg, x)

    def has_at(t):
        c, _, xcx, a2, _, xa2x = bg.fields(Hs, t); return bool(wells(c[None], xcx[None], a2[None], xa2x[None], x)[0][0])
    h, e = edge(has_at, 0.0, T, n)
    xr = np.geomspace(0.05, 1.0, 300); Hr = rc.hs_of(bg, xr); tg = np.arange(240) * T / 240; ctab = np.array([bg.fields(Hr, t)[0] for t in tg]); ray = ray_times(ctab, xr, tg, T, 0.1, n)
    lo = [wells(*(f[k][None] for k in (0, 2, 3, 5)), x) for f in (bg.fields(Hs, t) for t in np.arange(n) * T / n)]
    return h, e, ray, np.array([v[1][0] for v in lo]), np.array([v[2][0] for v in lo])


def spell_windows(e):
    """(start, end) of the well spell and of the no-well spell from the bisected edges (position, becomes a well); None for both if there are not exactly two edges"""
    if len(e) != 2 or e[0][1] == e[1][1]: return dict(well=None, nowell=None)
    up = [p for p, w in e if w][0]; dn = [p for p, w in e if not w][0]; return dict(well=(up, dn if dn > up else dn + 1.0), nowell=(dn, up if up > dn else up + 1.0))


def indicator(win, n):
    a, b = win; return np.array([1.0 if (j / n - a) % 1.0 < (b - a) else 0.0 for j in range(n)])


def analyse(key, ser, spell, ray, enrows):
    """pulse rows for one (D, l), and the checks' worst values"""
    T, re = ser["T"], ser["re"]; D, l = key; chk = dict(sum=0.0, table=0.0, point=0.0); rates, losses = {}, {}
    for wname in WEIGHTS:
        w = ser["w"][wname]; feed, work, rate = rate_terms(w, mutate == "signflux"); S = len(feed)
        chk["sum"] = max(chk["sum"], abs(rate.mean() - 2 * re)); pw, _ = pointwise(w, T); chk["point"] = max(chk["point"], float(np.abs(pw - rate).max() / np.abs(rate).max()))
        p = int(wname) if wname.isdigit() else None
        if p is not None and (D, l, p) in enrows:
            ref = enrows[(D, l, p)]
            for k in ("vol", "dc_t", "dc_x", "da_t", "da_x", "transport", "flux"):
                mine = float(w[k][0:S:2].mean()); mine = -mine if (mutate == "signflux" and k == "flux") else (0.0 if (mutate == "notrans" and k == "transport") else mine)
                chk["table"] = max(chk["table"], abs(mine - ref[k]))
        rates[wname], losses[wname] = rate, -work
    sg = np.sign(np.stack([rates[w] for w in REAL])); n = sg.shape[1]; fg, fl = float((sg > 0).all(0).mean()), float((sg < 0).all(0).mean()); out = []
    for kind in ("nowell", "well"):
        win = spell[kind]
        if win is None: continue
        a, b = win; width = b - a; ind = indicator(win, n); sel = ind > 0; tm = float(np.nanmean(ray[sel]) / T)
        for wname in WEIGHTS:
            lag, cc = delay(ind, losses[wname]); d = lag / n
            out.append([D, l, f"{T:.6f}", f"{re:.6f}", wname, kind, f"{d:.4f}", f"{cc:.3f}", f"{tm:.4f}", f"{window_mean(losses[wname], a, b + tm):.4f}", f"{width + tm:.4f}", f"{window_mean(losses[wname], a + tm, b + tm):.4f}", f"{width:.4f}",
                        f"{fg:.3f}", f"{fl:.3f}", f"{1 - fg - fl:.3f}", f"{rates[wname].mean():.5f}", f"{chk['sum']:.1e}", f"{chk['table']:.1e}", f"{chk['point']:.1e}", mutate or ""])
    return out, chk


def run():
    series = load_series(ARGS[1]); en = {}
    with open(ARGS[2]) as h:
        for r in csv.DictReader(h):
            if not r["mutate"]: en[(f"{float(r['D']):g}", int(r["l"]), int(r["p"]))] = {k: float(r[k]) for k in ("vol", "dc_t", "dc_x", "da_t", "da_x", "transport", "flux")}
    rows, srows, bad, done = [], [], 0, {}
    for key in sorted(series, key=lambda k: (float(k[0]), k[1])):
        D, l = key; ser = series[key]; T = ser["T"]
        if D not in done:
            path = os.path.join(ARGS[3], STATES[D] + ".npz"); bg = rc.VBg(path); assert abs(T - np.pi / bg.om) < 1e-3, (T, np.pi / bg.om)
            h, e, ray, xl, xh = spell_rows(bg, T); sp = spell_windows(e); done[D] = (sp, ray)
            for kind in ("well", "nowell"):
                win = sp[kind]
                if win is None: rw.say(f"  FAIL D {D}: {len(e)} spell edges"); bad += 1; continue
                a, b = win; ind = indicator(win, len(ray)); sel = ind > 0; r0 = float(np.interp(a % 1.0, np.arange(len(ray) + 1) / len(ray), np.append(ray, ray[0])) / T)
                srows.append([D, f"{T:.6f}", kind, f"{a % 1.0:.4f}", f"{b % 1.0:.4f}", f"{b - a:.4f}", f"{np.nanmean(ray[sel]) / T:.4f}", f"{np.nanmin(ray[sel]) / T:.4f}", f"{np.nanmax(ray[sel]) / T:.4f}", f"{r0:.4f}",
                              f"{np.nanmin(xl[h]) if kind == 'well' and h.any() else float('nan'):.4f}", f"{np.nanmax(xh[h]) if kind == 'well' and h.any() else float('nan'):.4f}", mutate or ""])
        sp, ray = done[D]
        if sp["well"] is None: continue
        r, chk = analyse(key, ser, sp, ray, en); rows += r
        okk = chk["sum"] <= BAR_SUM and chk["table"] <= BAR_TABLE and chk["point"] <= BAR_POINT; bad += not okk
        rw.say(f"  [{'ok' if okk else 'FAIL'}] D {D} l {l}: sum gap {chk['sum']:.1e} (bar {BAR_SUM:g}), table gap {chk['table']:.1e} (bar {BAR_TABLE:g}), pointwise miss {chk['point']:.1e} (bar {BAR_POINT:g})")
    if "csv" in OPTS: rw.write_rows(rows, OPTS["csv"], PULSE_HEAD)
    if "spells" in OPTS: rw.write_rows(srows, OPTS["spells"], SPELLS_HEAD)
    rw.say("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


def merge():
    head = None; rows = []
    for f in ARGS[2:]:
        with open(f) as h:
            r = list(csv.reader(h)); assert head in (None, r[0]); head = r[0]; rows += r[1:]
    rows.sort(key=lambda r: (float(r[0]), int(r[1]), WEIGHTS.index(r[5]), int(r[6])))
    with open(ARGS[1], "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n"); w.writerow(head); w.writerows(rows)
    return 0


def planted():
    """closed forms: the spell finder against a brute-force V on c = 1.3, a^2 = (1 + b(t) x^2)^2; the ray time against ln((1 + c0) / (x0 + c0)); the delay of a smoothed, shifted box; the integral of a cosine over a window; the FFT rate"""
    bad = 0; x = np.geomspace(0.01, 1.0, 600); n = 200; b = 3 * (1 + np.cos(2 * np.pi * np.arange(n) / n)); s2 = x[None] ** 2
    c = np.full((n, len(x)), 1.3); a2 = (1 + b[:, None] * s2) ** 2; V = a2 * (c ** 2 / s2 - 1); xa2x = 2 * (1 + b[:, None] * s2) * (2 * b[:, None] * s2)
    got = wells(c, 0 * c, a2, xa2x, x)[0]; truth = ((V[:, 1:-1] < V[:, :-2]) & (V[:, 1:-1] <= V[:, 2:])).any(1)
    ok = bool((got == truth).all()) and 0 < truth.sum() < n; bad += not ok; rw.say(f"  [{'ok' if ok else 'FAIL'}] spell finder: {int((got != truth).sum())} of {n} moments differ from the brute-force minimum of V, {int(truth.sum())} have a well")
    T = 1.7; xg = np.geomspace(0.05, 1.0, 300); tg = np.arange(240) * T / 240; c0 = 0.8; ray = ray_times(np.full((240, 300), c0), xg, tg, T, 0.1, 96)
    exact = np.log((1 + c0) / (0.1 + c0)); err = float(np.nanmax(np.abs(ray - exact)) / exact) if not np.isnan(ray).any() else float("inf"); ok = err < 1e-4; bad += not ok; rw.say(f"  [{'ok' if ok else 'FAIL'}] ray time: relative error {err:.1e} against ln((1 + c0) / (x0 + c0)) = {exact:.6f} (bar 1e-4)")
    m = 96; t = np.arange(m) / m; box = ((t - 0.2) % 1.0 < 0.3).astype(float); sm = np.real(np.fft.ifft(np.fft.fft(box) * np.exp(-0.5 * (2 * np.pi * np.fft.fftfreq(m, 1 / m) * 0.02) ** 2))); loss = 2 + np.fft.irfft(np.fft.rfft(sm) * np.exp(-2j * np.pi * np.arange(m // 2 + 1) * 16.4 / m), n=m)
    lag, cc = delay(box, loss); err = abs(lag - 16.4); ok = err < 0.2 and cc > 0.9; bad += not ok; rw.say(f"  [{'ok' if ok else 'FAIL'}] delay: found {lag:.3f} steps for 16.4, correlation {cc:.3f} (bars 0.2 step, 0.9)")
    f = 1 + np.cos(2 * np.pi * (t - 0.3)); ex = (0.3 + (np.sin(2 * np.pi * 0.2) - np.sin(-2 * np.pi * 0.1)) / (2 * np.pi)); got = window_mean(f, 0.2, 0.5); ok = abs(got - ex) < 1e-4; bad += not ok; rw.say(f"  [{'ok' if ok else 'FAIL'}] window share: {got:.6f} for {ex:.6f} (bar 1e-4)")
    T = 1.7; S = 96; tau = (np.arange(S + 1) + 0.3 * np.sin(7.0 * np.arange(S + 1))) * T / S; tau[0], tau[S] = 0.0, T; g = 0.4; E = np.exp(g * tau + 0.3 * np.sin(2 * np.pi * tau / T)); w = dict(E=E, tau=tau); pw, gg = pointwise(w, T); ex = g + 0.3 * 2 * np.pi / T * np.cos(2 * np.pi * tau[:S] / T)
    err = float(np.abs(pw - ex).max() / np.abs(ex).max()); ok = err < 1e-9 and abs(gg - g) < 1e-12; bad += not ok; rw.say(f"  [{'ok' if ok else 'FAIL'}] FFT rate: relative error {err:.1e} (bar 1e-9)")
    rw.say("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


def tables():
    """markdown tables of the note from ring_waves_pulse.csv (nowell spell, the closed spell of the note)"""
    with open(ARGS[1]) as h: rows = [r for r in csv.DictReader(h) if not r["mutate"] and r["spell"] == "nowell"]
    f = float; by = {(r["D"], r["l"], r["weight"]): r for r in rows}; keys = sorted({(r["D"], r["l"]) for r in rows}, key=lambda k: (f(k[0]), int(k[1])))
    print("| D | l | light travel x 0.1 to 1 | delay p = 0 | delay weight 1 | delay weight x^-n |\n|---|---|---|---|---|---|")
    for d, l in keys:
        print(f"| {d} | {l} | {f(by[d, l, '0']['travel']):.3f} | " + " | ".join(f"{f(by[d, l, w]['delay']):.3f}" for w in ("0", "one", "xn")) + " |")
    print("\n| D | l | closed spell, share of time | loss in the shifted spell, p = 0 / 1 / x^-n | extended spell, share of time | loss in the extended spell, p = 0 / 1 / x^-n |\n|---|---|---|---|---|---|")
    for d, l in keys:
        r = by[d, l, "0"]
        print(f"| {d} | {l} | {f(r['time_shift']):.3f} | " + " / ".join(f"{f(by[d, l, w]['share_shift']):.2f}" for w in ("0", "one", "xn")) + f" | {min(f(r['time_ext']), 1):.3f} | " + " / ".join(f"{f(by[d, l, w]['share_ext']):.2f}" for w in ("0", "one", "xn")) + " |")
    print("\n| D | l | 2 Re lambda | mean rate p = 0 / 1 / x^-n | real gain | real loss | disputed |\n|---|---|---|---|---|---|---|")
    for d, l in keys:
        r = by[d, l, "0"]
        print(f"| {d} | {l} | {2 * f(r['re']):+.4f} | " + " / ".join(f"{f(by[d, l, w]['mean_rate']):+.4f}" for w in ("0", "one", "xn")) + f" | {f(r['frac_gain']):.3f} | {f(r['frac_loss']):.3f} | {f(r['frac_disputed']):.3f} |")
    return 0


def main():
    cmd = ARGS[0] if ARGS else ""
    if cmd == "run": sys.exit(run())
    if cmd == "merge": sys.exit(merge())
    if cmd == "planted": sys.exit(planted())
    if cmd == "tables": sys.exit(tables())
    sys.exit(__doc__)


if __name__ == "__main__":
    main()
