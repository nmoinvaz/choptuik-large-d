#!/usr/bin/env python3
"""mode_tones.py: the growth dots of an echoing solution at D = infinity as tones of its echo-averaged background (#1326).

    mode_tones.py averaged STATE [--J=100 --prec=240 --tol=3e-3 --mutate=c1|half]      the tones lam' of the averaged equation, as L = 2 + lam' - i omega
    mode_tones.py corrected STATE --dots=GROWTH:IM[,...] [--J= --prec= --d=3 --mutate=sign]
                                                                the same tones with the echoing part of c added by second-order perturbation
    mode_tones.py table STATEDIR --out=FILE [--solutions=2,3,...] [--J=...] [--mutate=...]
                                                                every solved dot against its averaged and corrected tone (solutions 2 to 11 from
                                                                solver/inner_conv/data/mode_field.csv, 12 and 15 from chain_high.csv; solution 20 is in `score`)
    mode_tones.py check [--states=DIR --J=50 --mutate=c1|half|fold|recur|sign]      planted and mutation checks; exit 1 when one fails
    mode_tones.py forecast --avg=AVERAGED.csv --cor=CORRECTED.csv --out=FILE [--M=81]
                                                                mode_tones_forecast_15.csv and mode_tones_forecast_20.csv: `averaged STATE --J=J --out=avg.csv` and `corrected STATE --from=avg.csv --out=cor.csv`
                                                                (solution 15 J 145, solution 20 J 260), then `forecast --avg=avg.csv --cor=cor.csv --out=mode_tones_forecast_K.csv`
                                                                every tone of one state, front tone first: L, Im L unfolded and folded, averaged and corrected
    mode_tones.py score --forecast=FILE --solved=FILE --out=FILE
                                                                the forecast of one state against solved tones (mode_tones_solved_20.csv: float64 solves of
                                                                solution 20, tones 10, 11, 13 to 19, block J 210 M 79, refined to 1e-4) and the steps between them
    mode_tones.py leading --solution=K [--J= --tol= --frac=0.65 --law=ladder_law_states.csv]
                                                                the averaged tones with c0 taken from the exact curve alone, no stored state:
                                                                c0^2 = G(theta0 + beta u)/G(theta0), theta0 = atanh(shape number), beta = omega^2 G(theta0)/2,
                                                                G(theta) = (4/pi^2)(1 - e^(-2 theta)) K(e^(-2 theta))^2 (the inputs are the row's omega and shape number)
                                                                mode_tones_lead_6.csv, _10.csv, _20.csv and mode_tones_lead_50.csv: `leading --solution=K --J=J --out=mode_tones_lead_K.csv` with J = 110, 130, 260, 480
    mode_tones.py leadscore LEAD.csv,... --table=mode_tones_table.csv --solved20=mode_tones_solved_20.csv --out=mode_tones_lead_score.csv
                                                                the steps of the `leading --out=` tones (files named ..._K.csv, K the solution) against the solved ones; dot j is the
                                                                j-th tone with growth >= --above=1.9, which leaves out the front tone's analog and the slower tones
    mode_tones.py ends mode_tones_table.csv --solved20=mode_tones_solved_20.csv --lead=mode_tones_lead_50.csv --out=mode_tones_ends.csv
                                                                the highest solved tone of each solution (20: tone 19) and |lam'| u_s, u_s = theta0/beta of `leading`
    mode_tones.py turning mode_tones_lead_6.csv,mode_tones_lead_10.csv,mode_tones_lead_20.csv --out=mode_tones_turning.csv
                                                                the root u_t of c0^2 = 4 lam' u of the leading curve for each tone and three rungs above the top
    mode_tones.py front STATE --from=AVERAGED.csv [--J= --d=3]
                                                                the front tone (the one with Im lam' nearest omega) of the averaged equation, with second-order
                                                                perturbation and with its conjugate twin treated as a 2 x 2 block; L = 2 exactly is the target
    mode_tones.py steps TABLE,TABLE,... --merged=FILE --out=FILE
                                                                the tables of `table` joined into one, and the step from each dot to the next (growth and
                                                                frequency; solved, corrected, averaged) and how the step changes from rung to rung
    mode_tones.py graph mode_tones_steps.csv --score20=mode_tones_score_20.csv --out=mode_tones_steps.svg

Numerical evidence, not a proof.  Rates L are defined modulo 2 i omega.  The solved lists of mode_field.csv give Im L in (0, omega]: a dot whose true Im L
lies above omega is stored as 2 omega - Im L.  `unfold` restores it: the dots go by growth, the first has Im L < omega, and each later one takes the value
im + 2 m omega or -im + 2 m omega nearest to the straight line through the two before it.
The averaged equation keeps the harmonic 0 of c (its echo mean c0) and one harmonic of the tone, so that with v = u/(u + a), theta = u d/du = v (1 - v) d/dv,
    (lam' + 2 theta) chi = c0 Q,   (lam' + 1 + 2 theta) Q = 2 c0 chi_u,        L = 2 + lam' - i omega            (proof/A_all_modes_shift.md: shift by 2).
The background c comes from the state's digits as text, at --prec bits, in balls: E = (Y Y)/2 and (1 - v)^2 c_v = a c E / 2 on the harmonics |mu| <= M + 1,
as solver/inner_conv/mode_finite.py builds it in float64.  Needs python-flint; the eigenvalues are approximate (no enclosure)."""
import cmath
import csv
import hashlib
import math
import os
import sys
import time

import numpy as np

try:
    import flint
    from flint import acb, acb_mat, acb_poly, arb
except ImportError:
    sys.exit("mode_tones.py needs python-flint (requirements.txt)")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MODE_FIELD = os.path.join(ROOT, "solver", "inner_conv", "data", "mode_field.csv")
CHAIN_HIGH = os.path.join(HERE, "chain_high.csv")
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUT = KW.get("mutate", "")
PREC = int(KW.get("prec", 240))
flint.ctx.prec = PREC


def say(t):
    print(t, flush=True)


def cx(z):
    return complex(float(z.real.mid()), float(z.imag.mid()))


class State:
    """a stored state: M J a omega, then [j][Y, Z][harmonic][re, im] as text; D = infinity"""

    def __init__(s, path):
        data = open(path, "rb").read()
        s.sha = hashlib.sha256(data).hexdigest()[:16]
        t = data.split()
        s.M, s.J = int(t[0]), int(t[1])
        s.a, s.w = arb(t[2].decode()), arb(t[3].decode())
        s.af, s.wf = float(s.a), float(s.w)
        s.K = (s.M + 1) // 2
        s.L = s.M + 1
        s.tok = t[4:]
        assert len(s.tok) == (s.J + 1) * 2 * s.K * 2, "state length"

    def Y_polys(s, J):
        """Y_k as acb_poly in x = harmonic index mu + L, k = 0..J + 1 (zero beyond the state's powers)"""
        L, K, n = s.L, s.K, 2 * s.K * 2
        out = []
        for k in range(J + 2):
            co = [acb(0)] * (2 * L + 1)
            if k <= s.J:
                for i in range(K):
                    re = arb(s.tok[k * n + (0 * K + i) * 2].decode())
                    im = arb(s.tok[k * n + (0 * K + i) * 2 + 1].decode())
                    m = 2 * i + 1
                    co[L + m] = acb(re, im)
                    co[L - m] = acb(re, -im)
            out.append(acb_poly(co))
        return out


def mul_slice(p, L):
    """the harmonics -L..L of a product of two harmonic polynomials stored from index 0 = mu -L"""
    co = p.coeffs()
    co = co + [acb(0)] * (4 * L + 1 - len(co))
    return acb_poly(co[L:3 * L + 1])


def background(st, J, D=3):
    """c0 (real arb list, powers 0..J) and c_{2d} (acb lists) for d = +-1..+-D"""
    L, a = st.L, st.a
    Y = st.Y_polys(J)
    half = arb(1) / 2
    E = []
    for k in range(J + 1):
        acc = acb_poly([0])
        for i in range(k // 2 + (1 if k % 2 else 0)):
            if i < k - i:
                acc += 2 * (Y[i] * Y[k - i])
        if k % 2 == 0:
            acc += Y[k // 2] * Y[k // 2]
        E.append(mul_slice(acc * half, L))
    c = [acb_poly([0])] * (J + 2)
    one = [acb(0)] * (2 * L + 1)
    one[L] = acb(1)
    c[0] = acb_poly(one)
    for k in range(J + 1):
        g = acb_poly([0])
        for i in range(k + 1):
            g += c[i] * E[k - i]
        g = mul_slice(g, L) * (a / 2) + c[k] * (2 * k)
        if k > 1 and MUT != "recur":
            g = g - c[k - 1] * (k - 1)
        c[k + 1] = g * (arb(1) / (k + 1))
    cl = [p.coeffs() + [acb(0)] * (2 * L + 1 - len(p.coeffs())) for p in c[:J + 1]]
    c0 = [cl[k][L].real for k in range(J + 1)]
    cd = {d: [cl[k][L + 2 * d] for k in range(J + 1)] for d in range(-D, D + 1) if d and L + 2 * abs(d) <= 2 * L}
    return c0, cd


def blocks(c0, a, J, diag=True):
    """H = [[-2 DL, C0], [2 C0 DV, -2 DL - 1]] on the powers v^0..v^J of chi and Q; C0 the lower triangular Toeplitz matrix of c0.
    With diag=False only the coupling [[0, C0], [2 C0 DV, 0]] is built, which is V for a harmonic of c"""
    n = J + 1
    m = acb_mat(2 * n, 2 * n)
    for i in range(n):
        if diag:
            m[i, i] = -2 * i
            m[n + i, n + i] = -2 * i - 1
            if i:
                m[i, i - 1] = 2 * (i - 1)
                m[n + i, n + i - 1] = 2 * (i - 1)
        for j in range(i + 1):
            m[i, n + j] = c0[i - j]
        for j in range(n):
            s = acb(0)
            if j <= i:
                s += c0[i - j] * (-2 * j)
            if j and j - 1 <= i:
                s += c0[i - j + 1] * j
            if j and j + 1 <= i:
                s += c0[i - j - 1] * j
            m[n + i, j] = 2 * s / a
    return m


def eigs(c0, a, J):
    return [cx(z) for z in blocks(c0, a, J).eig(algorithm="approx")]


def tones(c0, a, J, tol, step=8):
    """eigenvalues lam' that agree between the truncations J and J - step to tol, with Im >= 0 and Re > -1.5"""
    e1, e2 = eigs(c0, a, J), eigs(c0, a, J - step)
    good = [z for z in e1 if min(abs(z - y) for y in e2) < tol and z.imag >= -1e-12 and z.real > -1.5]
    return sorted(good, key=lambda z: z.imag)


def unfold(pairs, w):
    """true Im L of dots (growth, listed Im in (0, w]) sorted by growth: the nearest of the folds to the line through the two before"""
    out, margin = [], []
    for n, (g, im) in enumerate(pairs):
        if n == 0:
            out.append(im)
            margin.append(float("inf"))
            continue
        prev = out[-1]
        step = out[-1] - (out[-2] if n > 1 else 0.0)
        pred = prev if MUT == "fold" else prev + step
        cand = sorted({s * im + 2 * m * w for s in (1, -1) for m in range(0, 8)}, key=lambda x: abs(x - pred))
        cand = [x for x in cand if x > 0]
        out.append(cand[0])
        margin.append(abs(cand[1] - pred) - abs(cand[0] - pred))
    return out, margin


def solved_dots(k):
    """(growth, Im L, margin) of the solved dots of solution k, unfolded, the front dot first"""
    if k <= 11:
        rows = [r for r in csv.DictReader(open(MODE_FIELD)) if r["solution"] == str(k) and r["role"] == "spherical"]
        d = sorted({(round(float(r["rate_re"]), 9), round(float(r["rate_im"]), 9)) for r in rows if float(r["rate_re"]) > 1.5 and float(r["rate_im"]) >= -1e-9})
        front = [x for x in d if abs(x[0] - 2) < 1e-6 and abs(x[1]) < 1e-6]
        dots = [x for x in d if x not in front and x[1] > 1e-6]
        return d, front, dots
    rows = [r for r in csv.DictReader(open(CHAIN_HIGH)) if r["solution"] == str(k)]
    dots = sorted({(float(r["rate"]), float(r["swing"])) for r in rows})
    return dots, [(2.0, 0.0)], dots


def table_row_dots(k, w):
    _, front, dots = solved_dots(k)
    dots = sorted(dots)
    if k <= 11:
        im, mg = unfold(dots, w)
    else:
        im, mg = [d[1] for d in dots], [float("inf")] * len(dots)
    return [(g, i, m) for (g, _), i, m in zip(dots, im, mg)]


def averaged(path, J, tol, show=True):
    st = State(path)
    t0 = time.time()
    c0, cd = background(st, J)
    if MUT == "c1":
        c0 = [arb(1)] + [arb(0)] * J
    elif MUT == "half":
        c0 = [x / 2 for x in c0]
    z = tones(c0, st.a, J, tol)
    if show and KW.get("out"):
        with open(KW["out"], "w") as f:
            f.write("lam_re,lam_im,growth,im_L,omega,sha,J\n")
            for x in z:
                f.write(f"{x.real:.9f},{x.imag:.9f},{2 + x.real:.9f},{x.imag - st.wf:.9f},{st.wf:.12f},{st.sha},{J}\n")
    if show:
        say(f"{path} sha {st.sha} M {st.M} J {st.J} a {st.af:.10g} w {st.wf:.10g}  J_used {J}  {time.time() - t0:.0f} s")
        for x in z:
            say(f"  lam' {x.real:10.5f} {x.imag:10.5f}   L growth {2 + x.real:9.5f}  Im L {x.imag - st.wf:9.5f}")
    return st, c0, cd, z


def corrected_tone(H, V, w, z0, n2):
    """lam' of the tone near z0 and its second-order shift from the harmonics +-2d of c (bilinear transposes, no conjugates)"""
    eye = acb_mat(n2, n2)
    for i in range(n2):
        eye[i, i] = 1
    Hs = H - eye * acb(z0.real + 1e-6, z0.imag)
    Ht = Hs.transpose()
    x = acb_mat(n2, 1, [acb(math.sin(1 + 7 * i), math.cos(2 + 3 * i)) for i in range(n2)])
    y = acb_mat(n2, 1, [acb(math.cos(5 + 11 * i), math.sin(3 + 5 * i)) for i in range(n2)])
    for _ in range(3):
        x = Hs.solve(x, algorithm="approx")
        y = Ht.solve(y, algorithm="approx")
        nx = sum((abs(x[i, 0]) ** 2 for i in range(n2)), arb(0)).sqrt()
        ny = sum((abs(y[i, 0]) ** 2 for i in range(n2)), arb(0)).sqrt()
        x, y = x * (1 / nx), y * (1 / ny)
    yx = (y.transpose() * x)[0, 0]
    z = (y.transpose() * (H * x))[0, 0] / yx
    dl = acb(0)
    sg = -1 if MUT == "sign" else 1
    for d in V:
        A = eye * (z + acb(0, 2 * d) * w) - H
        t = A.solve(V[d] * x, algorithm="approx")
        dl += sg * (y.transpose() * (V[-d] * t))[0, 0] / yx
    return z, dl


def corrected(path, J, tol, D, pre=None):
    """--from=CSV takes the averaged tones from the file `averaged --out` wrote instead of solving them again; --tones=I:K corrects only those of them"""
    own = pre is None
    if own and KW.get("from"):
        st = State(path)
        c0, cd = background(st, J)
        z = [complex(float(r["lam_re"]), float(r["lam_im"])) for r in csv.DictReader(open(KW["from"]))]
        lo, hi = (int(x) for x in KW.get("tones", f"0:{len(z)}").split(":"))
        z = [x for x in z if x.imag > 1e-6 and x.real > -0.5][lo:hi]
        pre = (st, c0, cd, z)
    st, c0, cd, z = pre or averaged(path, J, tol, show=False)
    n2 = 2 * (J + 1)
    H = blocks(c0, st.a, J)
    V = {d: blocks(cd[d], st.a, J, diag=False) for d in cd if 1 <= abs(d) <= D}
    rows = []
    for z0 in z:
        if z0.imag < 1e-6 or z0.real < -0.5:
            continue
        zz, dl = corrected_tone(H, V, st.w, acb(z0.real, z0.imag), n2)
        rows.append((z0, cx(zz), cx(zz + dl)))
        say(f"  averaged {z0.real:9.5f} {z0.imag:9.5f}   again {cx(zz).real:9.5f} {cx(zz).imag:9.5f}   corrected {cx(zz + dl).real:9.5f} {cx(zz + dl).imag:9.5f}")
    if KW.get("out") and own:
        with open(KW["out"], "w") as f:
            f.write("avg_re,avg_im,cor_re,cor_im,omega,sha,J,D\n")
            for z0, zz, zc in rows:
                f.write(f"{z0.real:.9f},{z0.imag:.9f},{zc.real:.9f},{zc.imag:.9f},{st.wf:.12f},{st.sha},{J},{D}\n")
    return rows


def table_rows(k, path, J, tol, D):
    """one row per solved dot of solution k: solved, averaged and corrected lam' = (growth - 2) + i (Im L + omega), and the misses |lam' - solved|.
    Solutions above 11 have no corrected-by-hand rows, the dots come from chain_high.csv (already unfolded)"""
    pre = averaged(path, J, tol, show=False)
    st = pre[0]
    cor = corrected(path, J, tol, D, pre=pre)
    if k <= 11:
        dots = [(g, i) for g, i, _ in table_row_dots(k, st.wf)]
    else:
        dots = [(g, sw) for g, sw, _ in chain_dots(k)]
    cors = [(a, c) for a, _, c in cor]
    front = [a for a, _ in cors if a.real < 0 and a.imag > 1]
    rows = []
    for n, (g, im) in enumerate(dots, 1):
        t = complex(g - 2, im + st.wf)
        a, c = min(cors, key=lambda ac: abs(ac[0] - t))
        rows.append(dict(solution=k, dot=n, growth_solved=g, freq_solved=im + st.wf, growth_averaged=2 + a.real, freq_averaged=a.imag,
                         miss_averaged=abs(a - t), growth_corrected=2 + c.real, freq_corrected=c.imag, miss_corrected=abs(c - t)))
    above = [a for a, _ in cors if a.real > 0 and a.imag > 1]
    return rows, len(above), st, cors


def fold(x, w):
    x = x % (2 * w)
    return 2 * w - x if x > w else x


def forecast(avg, cor, M, out):
    """one row per tone of the list the corrected run used (Im lam' > 0 and Re lam' > -0.5), front tone first"""
    A = [r for r in csv.DictReader(open(avg)) if float(r["lam_im"]) > 1e-6 and float(r["lam_re"]) > -0.5]
    C = list(csv.DictReader(open(cor)))
    assert len(A) == len(C), f"{len(A)} averaged tones, {len(C)} corrected"
    cols = ["tone", "L_re_averaged", "ImL_averaged", "ImL_averaged_folded", "L_re_corrected", "ImL_corrected", "ImL_corrected_folded",
            "omega", "M", "J", "bits", "state_sha", "written_utc"]
    now = time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())
    with open(out, "w") as f:
        f.write(",".join(cols) + "\n")
        for i, (a, c) in enumerate(zip(A, C)):
            w = float(a["omega"])
            assert abs(float(a["lam_re"]) - float(c["avg_re"])) < 2e-5 and abs(float(a["lam_im"]) - float(c["avg_im"])) < 2e-5, f"tone {i}: the two files disagree"
            ia, ic = float(a["lam_im"]) - w, float(c["cor_im"]) - w
            v = [i, 2 + float(a["lam_re"]), ia, fold(ia, w), 2 + float(c["cor_re"]), ic, fold(ic, w), a["omega"], M, a["J"], PREC, a["sha"], now]
            f.write(",".join(f"{x:.9f}" if isinstance(x, float) else str(x) for x in v) + "\n")


def score(fc, solved, out):
    F = {int(r["tone"]): r for r in csv.DictReader(open(fc))}
    S = {int(r["tone"]): (float(r["growth"]), float(r["ImL_unfolded"])) for r in csv.DictReader(open(solved))}
    rows = []
    for t in sorted(S):
        g, im = S[t]
        r = F[t]
        ga, ia = float(r["L_re_averaged"]), float(r["ImL_averaged"])
        gc, ic = float(r["L_re_corrected"]), float(r["ImL_corrected"])
        v = dict(tone=t, growth_solved=g, ImL_solved=im, growth_averaged=ga, ImL_averaged=ia, miss_averaged=abs(complex(ga - g, ia - im)),
                 growth_corrected=gc, ImL_corrected=ic, miss_corrected=abs(complex(gc - g, ic - im)))
        v["step_growth_solved"] = v["step_ImL_solved"] = v["step_growth_corrected"] = v["step_ImL_corrected"] = ""
        if t - 1 in S:
            pc = F[t - 1]
            v.update(step_growth_solved=g - S[t - 1][0], step_ImL_solved=im - S[t - 1][1],
                     step_growth_corrected=gc - float(pc["L_re_corrected"]), step_ImL_corrected=ic - float(pc["ImL_corrected"]))
        rows.append(v)
    with open(out, "w") as f:
        keys = list(rows[0])
        f.write(",".join(keys) + "\n")
        for v in rows:
            f.write(",".join(f"{x:.6f}" if isinstance(x, float) else str(x) for x in v.values()) + "\n")
    for v in rows:
        say(f"tone {v['tone']:2d}: corrected miss {v['miss_corrected']:.4f}, averaged miss {v['miss_averaged']:.4f}")


def leading(k, J, tol, frac):
    row = next(r for r in csv.DictReader(open(KW.get("law", os.path.join(ROOT, "solver", "inner_conv", "data", "ladder_law_states.csv"))))
               if int(r["solution"]) == k)
    w, kap = arb(row["omega"]), arb(row["k"])
    th0 = kap.atanh()
    pi = arb.pi()

    def G(t):
        m = acb(-2 * t).exp()
        kk = m.elliptic_k()
        return 4 / (pi * pi) * (1 - m) * kk * kk

    g0 = G(th0).real
    beta = w * w * g0 / 2
    a = arb(KW["a"]) if KW.get("a") else frac * 2 * th0 / beta
    N, r = 512, arb("0.9")
    f = []
    for mm in range(N):
        v = r * acb(0, 2 * pi * mm / N).exp()
        f.append((G(th0 + beta * a * v / (1 - v)) / g0).sqrt())
    c0 = []
    for j in range(J + 1):
        tot = acb(0)
        for mm in range(N):
            tot += f[mm] * acb(0, -2 * pi * ((j * mm) % N) / N).exp()
        c0.append((tot / (N * r ** j)).real)
    if MUT == "c1":
        c0 = [arb(1)] + [arb(0)] * J
    t0 = time.time()
    z = tones(c0, a, J, tol)
    say(f"solution {k}: omega {float(w):.9f} theta0 {float(th0):.9f} beta {float(beta):.6f} a {float(a):.8f} J {J}  c0 powers 1..4: "
        + " ".join(f"{float(x):.6f}" for x in c0[1:5]) + f"  {time.time() - t0:.0f} s")
    if KW.get("out"):
        with open(KW["out"], "w") as fo:
            fo.write("lam_re,lam_im,growth,im_L,omega,J\n")
            for x in z:
                fo.write(f"{x.real:.9f},{x.imag:.9f},{2 + x.real:.9f},{x.imag - float(w):.9f},{float(w):.12f},{J}\n")
    for x in z:
        say(f"  lam' {x.real:10.5f} {x.imag:10.5f}   L growth {2 + x.real:9.5f}  Im L {x.imag - float(w):9.5f}")
    if not any(x.imag > 1e-6 and 2 + x.real >= 1.9 for x in z):
        sys.exit("no tone with growth >= 1.9 and Im lam' > 0 (c0 = 1 has none)")
    return z


def leadscore(leads, solved_tab, solved20, out):
    rows = []
    sol = list(csv.DictReader(open(solved_tab)))
    for lf in leads:
        k = int(os.path.splitext(os.path.basename(lf))[0].rsplit("_", 1)[1])
        z = sorted((float(r["growth"]), float(r["lam_im"])) for r in csv.DictReader(open(lf))
                   if float(r["lam_im"]) > 1e-6 and float(r["growth"]) >= float(KW.get("above", 1.9)))
        if k == 20:
            ref = {int(r["tone"]): (float(r["growth"]), float(r["ImL_unfolded"])) for r in csv.DictReader(open(solved20))}
        else:
            ref = {int(r["dot"]): (float(r["growth_solved"]), float(r["freq_solved"])) for r in sol if int(r["solution"]) == k}
        for j in range(1, len(z)):
            row = dict(solution=k, rung=f"{j}-{j + 1}", dg_lead=z[j][0] - z[j - 1][0], df_lead=z[j][1] - z[j - 1][1])
            if j in ref and j + 1 in ref:
                row["dg_solved"] = ref[j + 1][0] - ref[j][0]
                row["df_solved"] = ref[j + 1][1] - ref[j][1]
            rows.append(row)
        for j in range(len(z)):
            if j + 1 in ref:
                say(f"solution {k} dot {j + 1}: lead growth {z[j][0]:.4f}  solved {ref[j + 1][0]:.4f}  miss {z[j][0] - ref[j + 1][0]:+.4f}")
    keys = ["solution", "rung", "dg_lead", "dg_solved", "df_lead", "df_solved"]
    with open(out, "w") as f:
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(f"{r[x]:.5f}" if isinstance(r.get(x), float) else str(r.get(x, "")) for x in keys) + "\n")


def ends(table, solved20, out):
    """the top solved tone of each solution against u_s = theta0/beta, the distance from u = 0 to the singularity of the leading curve"""
    law = {int(r["solution"]): r for r in csv.DictReader(open(KW.get("law", os.path.join(ROOT, "solver", "inner_conv", "data", "ladder_law_states.csv"))))}
    rows = list(csv.DictReader(open(table)))
    top = {k: max((r for r in rows if int(r["solution"]) == k), key=lambda r: float(r["growth_solved"])) for k in {int(r["solution"]) for r in rows}}
    res = []
    lead = [os.path.splitext(os.path.basename(f))[0].rsplit("_", 1)[1] for f in KW["lead"].split(",")] if KW.get("lead") else []
    for k in sorted(top) + [20] + [int(x) for x in lead]:
        w = arb(law[k]["omega"])
        th0 = arb(law[k]["k"]).atanh()
        m = acb(-2 * th0).exp()
        g0 = (4 / (arb.pi() ** 2) * (1 - m) * m.elliptic_k() * m.elliptic_k()).real
        us = float(th0 / (w * w * g0 / 2))
        if k in map(int, lead):
            f = [f for f in KW["lead"].split(",") if f.endswith(f"_{k}.csv")][0]
            t = max((r for r in csv.DictReader(open(f)) if float(r["lam_im"]) > 1e-6 and float(r["growth"]) >= 1.9), key=lambda r: float(r["growth"]))
            g, q = float(t["growth"]), float(t["lam_im"])
        elif k == 20:
            t = list(csv.DictReader(open(solved20)))[-1]
            g, q = float(t["growth"]), float(t["ImL_unfolded"]) + float(w)
        else:
            g, q = float(top[k]["growth_solved"]), float(top[k]["freq_solved"])
        res.append([k, float(w), us, g - 2, q, abs(complex(g - 2, q))])
    for i, r in enumerate(res):
        r[5] *= res[min(i + 1, len(res) - 1)][2] if MUT == "shift" else r[2]
    with open(out, "w") as f:
        f.write("solution,omega,u_s,top_p,top_q,abs_lam_times_u_s\n")
        for r in res:
            f.write(",".join(f"{x:.6f}" if isinstance(x, float) else str(x) for x in r) + "\n")
            say("  ".join(f"{x:.5f}" if isinstance(x, float) else str(x) for x in r))
    prod = [r[5] for r in res if 3 <= r[0] <= 20]
    say(f"|lam'| u_s of the top tone, solutions 3 to 20: largest/smallest {max(prod) / min(prod):.4f}")
    if max(prod) / min(prod) > 1.12:
        sys.exit("the top tone's |lam'| u_s is not constant to 12%")


def turning(leads, out):
    """root u_t of c0(u)^2 = 4 lam' u on the leading curve for each tone of a `leading` list and three more rungs above its top,
    started from the root for constant c0 (c_inf^2/(4 lam')); mpmath for the root (acb has none for a function)"""
    import mpmath as mp
    mp.mp.dps = 25
    law = {int(r["solution"]): r for r in csv.DictReader(open(KW.get("law", os.path.join(ROOT, "solver", "inner_conv", "data", "ladder_law_states.csv"))))}
    res, ok = [], True
    for lf in leads:
        k = int(os.path.splitext(os.path.basename(lf))[0].rsplit("_", 1)[1])

        def G(t):
            m = mp.e ** (-2 * t)
            return 4 / mp.pi ** 2 * (1 - m) * mp.ellipk(m) ** 2

        w, th = mp.mpf(law[k]["omega"]), mp.atanh(mp.mpf(law[k]["k"]))
        g0 = G(th)
        b = w * w * g0 / 2
        us = th / b
        z = sorted((float(r["growth"]) - 2, float(r["lam_im"])) for r in csv.DictReader(open(lf))
                   if float(r["lam_im"]) > 1e-6 and float(r["growth"]) >= float(KW.get("above", 1.9)))
        n = len(z)
        z += [(z[-1][0] + i * (z[-1][0] - z[-2][0]), z[-1][1] + i * (z[-1][1] - z[-2][1])) for i in (1, 2, 3)]
        arg = []
        for i, (p, q) in enumerate(z):
            lam = mp.mpc(p, q)
            c2 = (lambda u: mp.mpf(1)) if MUT == "c1" else (lambda u: G(th + b * u) / g0)
            ut = mp.findroot(lambda u: c2(u) - 4 * lam * u, (1 / g0 if MUT != "c1" else 1) / (4 * lam))
            arg.append(float(mp.arg(ut)) * 180 / math.pi)
            res.append((k, i + 1, "tone" if i < n else "above the top", 2 + p, q, float(abs(ut) / us), arg[-1]))
        low = arg.index(min(arg)) + 1
        say(f"solution {k}: {n} tones; arg u_t smallest at tone {low} ({min(arg):.1f} deg), top tone's arg {arg[n - 1]:.1f}, next {arg[n]:.1f}")
        ok &= low == n
    with open(out, "w") as f:
        f.write("solution,tone,kind,growth,lam_im,abs_u_t_over_u_s,arg_u_t_deg\n")
        for r in res:
            f.write(",".join(f"{x:.5f}" if isinstance(x, float) else str(x) for x in r) + "\n")
    if not ok:
        sys.exit("the argument of u_t does not turn at the top tone")


def front(path, J, tol, D):
    """the front tone (the averaged tone nearest Im lam' = omega) with its conjugate twin treated as a 2 x 2 block: the twin on harmonic -1 of
    the echo has the rate lam_t + 2 i omega, a few hundredths from the front tone's, and the harmonic +-2 of c couples them"""
    if KW.get("from"):
        st = State(path)
        c0, cd = background(st, J)
        z = [complex(float(r["lam_re"]), float(r["lam_im"])) for r in csv.DictReader(open(KW["from"]))]
    else:
        st, c0, cd, z = averaged(path, J, tol, show=False)
    n2 = 2 * (J + 1)
    H = blocks(c0, st.a, J)
    V = {d: blocks(cd[d], st.a, J, diag=False) for d in cd if 1 <= abs(d) <= D}
    zf = min((x for x in z if x.real > -0.5 and x.imag > 1e-6), key=lambda x: abs(x.imag - st.wf))
    eye = acb_mat(n2, n2)
    for i in range(n2):
        eye[i, i] = 1

    def pair(z0):
        Hs = H - eye * acb(z0.real + 1e-6, z0.imag)
        Ht = Hs.transpose()
        x = acb_mat(n2, 1, [acb(math.sin(1 + 7 * i), math.cos(2 + 3 * i)) for i in range(n2)])
        y = acb_mat(n2, 1, [acb(math.cos(5 + 11 * i), math.sin(3 + 5 * i)) for i in range(n2)])
        for _ in range(3):
            x = Hs.solve(x, algorithm="approx")
            y = Ht.solve(y, algorithm="approx")
            x, y = x * (1 / sum((abs(x[i, 0]) ** 2 for i in range(n2)), arb(0)).sqrt()), y * (1 / sum((abs(y[i, 0]) ** 2 for i in range(n2)), arb(0)).sqrt())
        yx = (y.transpose() * x)[0, 0]
        return x, y, (y.transpose() * (H * x))[0, 0] / yx, yx

    xf, yf, lf, ynf = pair(zf)
    xt, yt, lt, ynt = pair(zf.conjugate())
    w = st.w
    dl = acb(0)
    for d in V:
        A = eye * (lf + acb(0, 2 * d) * w) - H
        dl += (yf.transpose() * (V[-d] * A.solve(V[d] * xf, algorithm="approx")))[0, 0] / ynf
    tw = acb(0, 2) * w
    P = (yf.transpose() * (V[1] * xt))[0, 0] * (yt.transpose() * (V[-1] * xf))[0, 0] / (ynf * ynt)
    a, b = cx(lf), cx(lt + tw)
    P = -P if MUT == "sign" else P
    r = cmath.sqrt(((a - b) / 2) ** 2 + cx(P))
    two = min(((a + b) / 2 + r, (a + b) / 2 - r), key=lambda x: abs(x - a))
    rest = cx(dl) - cx(P) / (a - b)
    return st, zf, a, b, cx(P), cx(dl), two, rest


def graph(steps_csv, score20, out):
    """the step from each dot to the next, solved (circles) and corrected (diamonds), one color per solution; the averaged step is the thin line"""
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, os.path.join(here, "..", "..", "hp"))
    sys.path.insert(0, here)
    import data_graphs as G
    import plot_period_all as PP

    S = {}
    for r in csv.DictReader(open(steps_csv)):
        S.setdefault(int(r["solution"]), []).append((int(r["rung"].split("-")[0]), {k: float(r[k]) if r[k] else None for k in r if k not in ("solution", "rung")}))
    r20 = [r for r in csv.DictReader(open(score20)) if r["step_growth_solved"]]
    S[20] = [(int(r["tone"]) - 1, dict(dg_solved=float(r["step_growth_solved"]), dg_corrected=float(r["step_growth_corrected"]), dg_averaged=None,
                                       df_solved=float(r["step_ImL_solved"]), df_corrected=float(r["step_ImL_corrected"]), df_averaged=None)) for r in r20]
    if MUT == "swap":
        for k in S:
            S[k] = [(j, dict(v, dg_solved=v["dg_corrected"], dg_corrected=v["dg_solved"])) for j, v in S[k]]
    ks = sorted(S)
    color = PP.ramp(ks)
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "The step of the ladder of growth dots", "Step from one dot to the next, at D = infinity. Circles: solved. Diamonds: second-order correction of the averaged tone. Thin line: averaged only.")
    rows = []
    h = 0
    for n, (what, lo, hi, lab) in enumerate((("g", 0.45, 0.62, "growth step, solved against corrected"), ("f", 0.98, 1.14, "step in Im L, solved against corrected"))):
        X, Y = G.axes(svg, 70, y + 20, 860, 250, (0, 20), (lo, hi), "rung j (step from dot j to dot j + 1)", lab)
        for k in ks:
            pts = [(j, v) for j, v in S[k] if v[f"d{what}_averaged"] is not None]
            if pts:
                svg.add(f'<polyline fill="none" stroke="{color[k]}" stroke-width="1" stroke-opacity="0.5" points="' + " ".join(f"{X(j + 0.5):.1f},{Y(v[f'd{what}_averaged']):.1f}" for j, v in pts) + '"/>')
            for j, v in S[k]:
                a, b = v[f"d{what}_solved"], v[f"d{what}_corrected"]
                PP.diamond(svg, X(j + 0.5), Y(b), 5.6, color[k], f"solution {k}, rung {j}: corrected {b:.4f}")
                svg.add(f'<circle cx="{X(j + 0.5):.1f}" cy="{Y(a):.1f}" r="3.6" fill="{color[k]}" stroke="{G.SURFACE}" stroke-width="1"><title>solution {k}, rung {j}: solved {a:.4f}</title></circle>')
                rows.append((what, k, j, a, b))
        y += 310
    lx, y = 70, y + 14
    for k in ks:
        svg.add(f'<circle cx="{lx}" cy="{y - 4}" r="4.5" fill="{color[k]}"/>')
        svg.text(lx + 9, y, f"solution {k}", size=11, fill=G.INK)
        lx += 74
    bot = G.footnote(svg, ["mode_tones.py graph; mode_tones_steps.csv, mode_tones_score_20.csv"], None, [], y + 10, "https://github.com/nmoinvaz/choptuik-large-d")
    ref = {(int(r["solution"]), r["rung"]): float(r["dg_solved"]) for r in csv.DictReader(open(steps_csv))}
    drawn = {(k, f"{j}-{j + 1}"): a for what, k, j, a, b in rows if what == "g"}
    bad = [key for key, v in ref.items() if abs(drawn[key] - v) > 1e-9]
    if bad:
        sys.exit(f"the picture's solved growth steps differ from {steps_csv} at {bad[:3]}")
    open(out, "w").write(svg.finish(bot))
    for what, k, j, a, b in rows:
        if j in (1, 5, 10):
            say(f"{what} solution {k:2d} rung {j:2d}: solved {a:.4f} corrected {b:.4f}")
    say(f"wrote {out}")


def steps(tables, merged, out):
    rows = []
    for t in tables:
        rows += list(csv.DictReader(open(t)))
    with open(merged, "w") as f:
        f.write(",".join(rows[0]) + "\n")
        for r in rows:
            f.write(",".join(r.values()) + "\n")
    keys = ["solution", "rung", "dg_solved", "dg_corrected", "dg_averaged", "df_solved", "df_corrected", "df_averaged",
            "bend_g_solved", "bend_g_corrected", "bend_g_averaged", "bend_f_solved", "bend_f_corrected", "bend_f_averaged"]
    res = []
    for k in sorted({int(r["solution"]) for r in rows}):
        R = [r for r in rows if int(r["solution"]) == k]
        prev = None
        for j in range(len(R) - 1):
            v = {}
            for q, (x, y) in {"g": ("growth", "growth"), "f": ("freq", "freq")}.items():
                for kind in ("solved", "corrected", "averaged"):
                    v[f"d{q}_{kind}"] = float(R[j + 1][f"{x}_{kind}"]) - float(R[j][f"{y}_{kind}"])
            row = dict(solution=k, rung=f"{j + 1}-{j + 2}", **v)
            for name in ("dg", "df"):
                for kind in ("solved", "corrected", "averaged"):
                    row[f"bend_{name[1]}_{kind}"] = v[f"{name}_{kind}"] - prev[f"{name}_{kind}"] if prev else ""
            prev = v
            res.append(row)
    with open(out, "w") as f:
        f.write(",".join(keys) + "\n")
        for r in res:
            f.write(",".join(f"{r[x]:.5f}" if isinstance(r[x], float) else str(r[x]) for x in keys) + "\n")


def chain_dots(k):
    """(growth, swing, omega) of the solved dots of chain_high.csv for solution k, one per pair"""
    rows = [r for r in csv.DictReader(open(CHAIN_HIGH)) if r["solution"] == str(k)]
    seen, out = set(), []
    for r in sorted(rows, key=lambda r: float(r["rate"])):
        if r["pair"] not in seen:
            seen.add(r["pair"])
            out.append((float(r["rate"]), float(r["swing"]), float(r["omega"])))
    return out


def check_unfold():
    """the unfolding rule gives back the swings of chain_high.csv folded into (0, omega] (solutions 12, 15) and the hand-unfolded solution 10"""
    res = []
    for k in (12, 15):
        d = chain_dots(k)
        w = d[0][2]
        back, mg = unfold([(g, fold(sw, w)) for g, sw, _ in d], w)
        bad = [i + 1 for i, ((_, sw, _), b) in enumerate(zip(d, back)) if abs(sw - b) > 1e-6]
        res.append((f"unfold of the folded swings, solution {k}, {len(d)} dots", not bad, f"wrong pairs {bad}, least margin {min(mg[1:]):.3f}"))
    w10 = 6.2621559
    dots = table_row_dots(10, w10)
    hand = [1.071, 2.114, 3.150, 4.190, 5.233, 6.2828, 7.340, 8.406, 9.481]
    bad = [i + 1 for i, (d, h) in enumerate(zip(dots, hand)) if abs(d[1] - h) > 2e-3]
    res.append(("unfold of mode_field.csv, solution 10 against the hand-unfolded Im L", len(dots) == 9 and not bad, f"wrong dots {bad}"))
    return res


def check_state(path, k, J):
    """solution k from its state: the float64 series of mode_finite.py agrees with c0 here; averaged tones above the front one number k - 1;
    with c0 = 1 there are none; the corrected tones lie within 0.02 of the solved dots"""
    res = []
    st, c0, cd, z = averaged(path, J, 3e-3, show=False)
    sys.path.insert(0, os.path.join(ROOT, "solver", "inner_conv"))
    try:
        import mode_finite as F
        ref = F.State(path, D="inf").series(12)["c"][:, st.L].real
        err = max(abs(float(c0[i]) - ref[i]) for i in range(13))
        res.append((f"solution {k}: c0 powers 0..12 of the flint recursion against mode_finite.py's float64", err < 1e-9, f"largest difference {err:.2e}"))
    except ImportError:
        res.append((f"solution {k}: mode_finite.py not importable", False, ""))
    above = [x for x in z if x.real > 0 and x.imag > 1]
    res.append((f"solution {k}: averaged tones above the front one number {k - 1}", len(above) == k - 1, f"{len(above)} found at J {J}"))
    ones = tones([arb(1)] + [arb(0)] * J, st.a, J, 3e-3)
    res.append((f"solution {k}: c0 = 1 gives no tone with growth above 2", not [x for x in ones if x.real > -0.5 and x.imag > 1], f"{len(ones)} tones, largest growth {max([2 + x.real for x in ones] + [0]):.3f}"))
    pre = (st, c0, cd, z)
    cor = corrected(path, J, 3e-3, 3, pre=pre)
    dots = table_row_dots(k, st.wf)
    miss = []
    for g, im, _ in dots:
        t = complex(g - 2, im + st.wf)
        miss.append(min([abs(c - t) for _, _, c in cor] + [9.0]))
    res.append((f"solution {k}: corrected tones within 0.02 of the {len(dots)} solved dots", max(miss) < 0.02, f"largest miss {max(miss):.4f}"))
    return res


def main():
    cmd = ARGS[0] if ARGS else ""
    J, tol = int(KW.get("J", 100)), float(KW.get("tol", 3e-3))
    if cmd == "averaged":
        averaged(ARGS[1], J, tol)
    elif cmd == "corrected":
        corrected(ARGS[1], J, tol, int(KW.get("d", 3)))
    elif cmd == "table":
        sols = [int(x) for x in KW.get("solutions", "2,3,4,5,6").split(",")]
        out = []
        for k in sols:
            rows, n_above, st, _ = table_rows(k, os.path.join(ARGS[1], f"n{k}.txt"), J, tol, int(KW.get("d", 3)))
            say(f"solution {k}: {len(rows)} solved dots, {n_above} averaged tones above the front one, state sha {st.sha}")
            out += rows
        with open(KW["out"], "w") as f:
            keys = list(out[0])
            f.write(",".join(keys) + "\n")
            for r in out:
                f.write(",".join(f"{r[x]:.6f}" if isinstance(r[x], float) else str(r[x]) for x in keys) + "\n")
    elif cmd == "leading":
        leading(int(KW["solution"]), J, tol, float(KW.get("frac", 0.65)))
    elif cmd == "leadscore":
        leadscore(ARGS[1].split(","), KW["table"], KW["solved20"], KW["out"])
    elif cmd == "ends":
        ends(ARGS[1], KW["solved20"], KW["out"])
    elif cmd == "turning":
        turning(ARGS[1].split(","), KW["out"])
    elif cmd == "front":
        st, zf, a, b, P, dl, two, rest = front(ARGS[1], J, tol, int(KW.get("d", 3)))
        w = st.wf
        for name, v in (("averaged", a), ("second order (sum)", a + dl), ("2 x 2 block with the twin", two + rest)):
            say(f"{name}: lam' {v.real:.5f} {v.imag:.5f}   L growth {2 + v.real:.5f}  Im L {v.imag - w:.5f}   miss against L = 2: {abs(v - complex(0, w)):.5f}")
        say(f"twin rate {b.real:.5f} {b.imag:.5f}, gap {abs(a - b):.5f}, coupling product {abs(P):.5f}, second-order term {abs(dl):.5f}")
        if abs(two + rest - complex(0, w)) >= abs(a - complex(0, w)):
            sys.exit("the 2 x 2 block does not bring the front tone nearer L = 2")
    elif cmd == "graph":
        graph(ARGS[1], KW["score20"], KW["out"])
    elif cmd == "steps":
        steps(ARGS[1].split(","), KW["merged"], KW["out"])
    elif cmd == "score":
        score(KW["forecast"], KW["solved"], KW["out"])
    elif cmd == "forecast":
        forecast(KW["avg"], KW["cor"], int(KW.get("M", 81)), KW["out"])
    elif cmd == "check":
        res = check_unfold()
        if KW.get("states"):
            res += check_state(os.path.join(KW["states"], "n3.txt"), 3, int(KW.get("J", 50)))
        for name, ok, detail in res:
            say(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}")
        sys.exit(0 if all(ok for _, ok, _ in res) else 1)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
