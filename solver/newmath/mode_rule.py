#!/usr/bin/env python3
"""mode_rule.py: why solution k has k - 1 pairs of growing modes at D = infinity (#1326); notes/MODE_COUNT_RULE.md.

The averaged equation (mode_tones.py) with the closed-form c0 has the tones lam' (growth L = 2 + lam' - i omega):
(lam' + 2 u d/du) chi = c0 Q, (lam' + 1 + 2 u d/du) Q = 2 c0 dchi/du, c0(u)^2 = G(theta0 + beta u)/G(theta0), G(theta) = s^2/agm(1, s)^2,
s^2 = 1 - e^(-2 theta), theta0 = atanh(shape number), beta = omega^2 G(theta0)/2.  The only inputs are omega and the shape number of
solver/inner_conv/data/ladder_law_states.csv.  The formal rule: the turning points of c0^2 = 4 lam' u, the far one t1 and the one next to the
branch point u = -u_s, u_s = theta0/beta, t2, give nu(lam') = 1/(2 pi i) int_t2^t1 c0 sqrt(c0^2 - 4 lam' u)/(2 u^2) du, and the tones are
nu(lam') = -(m + 1/2), m = 0, 1, 2, ..., m = 0 the top one.

    mode_rule.py family STATE --solution=K [--J=80 --M=19 --s=0,0.1,...,1 --floor=-0.5 --tol=5e-3 --out=CSV --mutate=const]
                                                every rate L with growth above --floor of the test field on the state with c_s = c0 + s (c - c0),
                                                c0 the echo mean of c (solver/inner_conv/mode_field.py, dense eigenvalues)
    mode_rule.py modes CSV ... --out=CSV [--mutate=drop]
                                                join the family files, follow each rate from s = 0 to 1 and count those with growth above 0;
                                                exit 1 when a rate with growth above 0 starts or ends between s = 0 and s = 1, or when the complex
                                                rates above growth 2.05 are not k - 1 pairs
    mode_rule.py predict --solutions=6,10,20,50 --out=CSV [--mutate=branch|sheet]
                                                nu(lam') = -(m + 1/2) for m = 0 .. K - 1
    mode_rule.py exact --pred=CSV --out=CSV [--solutions=6,10,20 --mutate=const]
                                                the zeros of S(lam') (below) next to each predicted tone
    mode_rule.py count --solutions=2,...,20 --out=CSV [--mutate=branch|sheet]
                                                nu(i omega), the count #{m : m + 1/2 < -Re nu(i omega)} and the exact zeros of S at m = K - 2 and K - 1
    mode_rule.py two --solutions=3,10,20 --out=CSV [--mutate=sheet]
                                                S over the first contribution against the uniform two-turning-point factor, along the chain
    mode_rule.py top --solutions=2,...,50 --out=CSV
                                                the double turning point c0^2 = 4 lam' u, (c0^2)' = 4 lam', and |lam'| u_s there
    mode_rule.py score --pred=CSV --out=CSV [--mutate=...]
                                                the predictions against the tones of mode_tones.py's lists and the solved tones; exit 1 when the
                                                bar (positions 5 %, spacing 3 % at solution 20) is missed
    mode_rule.py check [--mutate=const|branch|sheet]
                                                planted checks; exit 1 when one fails

S(lam') is the Stokes multiplier of the formal series of the mode at u = 0: a mode is a zero of S (formal).  Numerical evidence.  One BLAS thread per
process.  Needs python-flint, numpy, mpmath.

The tables of this folder and the commands that write them, from the repository root:
    mode_rule_predict.csv  predict --solutions=6,10,20,50 --out=solver/newmath/mode_rule_predict.csv
    mode_rule_score.csv    score --pred=solver/newmath/mode_rule_predict.csv --out=solver/newmath/mode_rule_score.csv
    mode_rule_exact.csv    exact --pred=solver/newmath/mode_rule_predict.csv --solutions=6,10,20 --out=solver/newmath/mode_rule_exact.csv
    mode_rule_count.csv    count --solutions=2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20 --wind=10 --out=solver/newmath/mode_rule_count.csv
    mode_rule_two.csv      two --solutions=3,10,20 --out=solver/newmath/mode_rule_two.csv
    mode_rule_top.csv      top --solutions=2,3,4,6,8,10,15,20,30,50,100 --out=solver/newmath/mode_rule_top.csv
    mode_rule_family.csv   modes FAMILY_2.csv ... FAMILY_6.csv --out=solver/newmath/mode_rule_family.csv, the files of the command family on the states of
                           I1326-tones-dh170 (raw data), in I1326-moderule-win2 of the second raw-data repository
"""
import csv
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "inner_conv"))

KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUT = KW.get("mutate", "")
LAW = os.path.join(HERE, "..", "inner_conv", "data", "ladder_law_states.csv")


def say(t):
    print(t, flush=True)


def write_csv(path, rows):
    with open(path, "w", newline="\n") as f:
        keys = list(rows[0])
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(f"{r[x]:.9g}" if isinstance(r[x], (float, np.floating)) else str(r[x]) for x in keys) + "\n")


# ---------------------------------------------------------------- the oscillation put back slowly (step 2)

def family_class():
    import mode_field as MF

    class Family(MF.State):
        """mode_field.State with c replaced by c0 + s (c - c0); c0 is the part of c with harmonic 0 (the diagonal of each product matrix)"""

        def __init__(f, path, J, M, s, const=False):
            super().__init__(path, J, M)
            c = f.c[:J + 1]
            diag = np.eye(f.n) * np.einsum("kii->k", c)[:, None, None] / f.n
            if const:
                diag = np.zeros_like(c)
                diag[0] = np.eye(f.n)
            f.c[:J + 1] = diag + (0 if const else s) * (c - diag)
            f.d = np.zeros_like(f.c)
            f.d[0] = np.eye(f.n)
            for k in range(1, J + 1):
                f.d[k] = -np.sum(f.c[1:k + 1] @ f.d[k - 1::-1], axis=0)

    return Family


def reduce_mod(z, w):
    """lam with Im in (-w, w]; lam within 1e-4 of Im = -w goes to Im = +w"""
    im = (z.imag + w) % (2 * w) - w
    if im < -w + 1e-4:
        im += 2 * w
    return complex(z.real, im)


def block_rates(path, J, M, s, line, const):
    S = family_class()(path, J, M, s, const)
    ev = np.linalg.eigvals(S.dense(float(KW.get("tj", 0.7))))
    w = S.omega
    return [z for z in ev if z.real > line - 0.05 and abs(z.imag) <= w + 1e-3], w, S.sha


def converged(path, J, M, s, line, const, tol):
    """rates of the block (J, M) that the block (J - 10, M - 4) has too, mod 2 i omega, one of each"""
    big, w, sha = block_rates(path, J, M, s, line, const)
    small, _, _ = block_rates(path, J - 10, M - 4, s, line - 0.1, const)
    small = [reduce_mod(z, w) for z in small]
    out = []
    for z in sorted(big, key=lambda z: (-z.real, abs(z.imag))):
        if z.real <= line:
            continue
        r = reduce_mod(z, w)
        move = min((abs(r - v) for v in small), default=np.inf)
        if move < tol and not any(abs(r - v) < 1e-5 for v, _ in out):
            out.append((r, move))
    return out, w, sha


def family(path):
    k = int(KW["solution"])
    J, M = int(KW.get("J", 80)), int(KW.get("M", 19))
    svals = [float(x) for x in KW.get("s", ",".join(f"{i / 10:g}" for i in range(11))).split(",")]
    floor, tol = float(KW.get("floor", -0.5)), float(KW.get("tol", 5e-3))
    rows = []
    for s in svals:
        t = time.time()
        out, w, sha = converged(path, J, M, s, floor - 2, MUT == "const", tol)
        for z, move in out:
            rows.append(dict(solution=k, s=s, growth=z.real + 2, im=z.imag, change=move, omega=w, J=J, M=M, sha=sha[:16]))
        up = [z for z, _ in out if z.real > -2 + 1e-3]
        say(f"solution {k} s {s:g}: {len(out)} rates above growth {floor:g}, {len(up)} with growth above 0; {time.time() - t:.0f} s")
        if KW.get("out"):
            write_csv(KW["out"], rows)
    return 0


def distance(a, b, w):
    """|a - b| of two rates L, their frequencies taken mod 2 omega"""
    d = a - b
    return abs(complex(d.real, (d.imag + w) % (2 * w) - w))


def track_rates(levels, w, reach=0.7):
    """levels: the rates at each s.  Branches as lists of (index of s, rate); nearest pairs first, no step longer than `reach`"""
    branches = [[(0, z)] for z in levels[0]]
    open_ = list(range(len(branches)))
    for i in range(1, len(levels)):
        guess = []
        for b in open_:
            z = branches[b][-1][1]
            if len(branches[b]) > 1:
                step = z - branches[b][-2][1]
                if abs(step) < reach:
                    z = z + step
            guess.append(z)
        taken, used = {}, set()
        for d, a, j in sorted((distance(g, v, w), a, j) for a, g in enumerate(guess) for j, v in enumerate(levels[i])):
            if a not in taken and j not in used and distance(branches[open_[a]][-1][1], levels[i][j], w) < reach:
                taken[a] = j
                used.add(j)
        for a, j in taken.items():
            branches[open_[a]].append((i, levels[i][j]))
        open_ = [open_[a] for a in sorted(taken)]
        for j, v in enumerate(levels[i]):
            if j not in used:
                open_.append(len(branches))
                branches.append([(i, v)])
    return branches


def one_of_each(level, w):
    """a rate at Im L = omega is found twice, as its copies at +omega and -omega, which differ by the truncation error (up to 4e-4): keep one"""
    out = []
    for z in level:
        edge = abs(abs(z.imag) - w) < 2e-3
        if not (edge and any(abs(abs(v.imag) - w) < 2e-3 and abs(z.real - v.real) < 2e-3 for v in out)):
            out.append(z)
    return out


def modes():
    rows = [r for path in ARGS[1:] for r in csv.DictReader(open(path))]
    out = []
    ok = True
    for k in sorted({int(r["solution"]) for r in rows}):
        mine = [r for r in rows if int(r["solution"]) == k]
        w = float(mine[0]["omega"])
        svals = sorted({float(r["s"]) for r in mine})
        levels = [one_of_each([complex(float(r["growth"]), float(r["im"])) for r in mine if float(r["s"]) == s], w) for s in svals]
        if MUT == "drop":
            i = svals.index(0.5)
            pairs = [j for j, z in enumerate(levels[i]) if z.real > 0 and abs(z.imag) > 1e-3]
            del levels[i][pairs[len(pairs) // 2]]
        branches = track_rates(levels, w)
        counts = [sum(z.real > 1e-3 for z in level) for level in levels]
        broken = []
        crossing = []
        for n, b in enumerate(branches):
            first, last = b[0][0], b[-1][0]
            if first > 0 and b[0][1].real > 0.1:
                broken.append(f"branch {n} starts at s = {svals[first]:g} with growth {b[0][1].real:.3f}{b[0][1].imag:+.3f}i")
            if last < len(svals) - 1 and b[-1][1].real > 0.1:
                broken.append(f"branch {n} ends at s = {svals[last]:g} with growth {b[-1][1].real:.3f}{b[-1][1].imag:+.3f}i")
            signs = [z.real > 1e-3 for _, z in b]
            if len(set(signs)) > 1:
                i = next(i for i in range(1, len(signs)) if signs[i] != signs[i - 1])
                crossing.append((n, svals[b[i][0]], b[0][1], b[-1][1]))
            for i, z in b:
                out.append(dict(solution=k, branch=n, s=svals[i], growth=z.real, im=z.imag, omega=w))
        tones = [b for b in branches if b[0][0] == 0 and b[-1][0] == len(svals) - 1 and b[0][1].real > 2.05 and abs(b[0][1].imag) > 1e-3]
        low = min((z.real for b in tones for _, z in b), default=np.nan)
        moved = max((abs(b[-1][1] - b[0][1]) for b in tones), default=np.nan)
        say(f"solution {k}: {len(svals)} values of s from {svals[0]:g} to {svals[-1]:g}; growth above 0: {counts[0]} rates at s = 0, {counts[-1]} at s = 1, "
            f"{min(counts)} to {max(counts)} between; {len(tones)} complex rates start above growth 2.05, their lowest growth on the way {low:.3f}, "
            f"largest move {moved:.3f}")
        for n, s0, a, z in crossing:
            say(f"  branch {n} crosses growth 0 near s = {s0:g}: from {a.real:.3f}{a.imag:+.3f}i to {z.real:.3f}{z.imag:+.3f}i")
        say("  rates at s = 1 with growth above 0: " + " ".join(f"{z.real:.4f}{z.imag:+.4f}i" for z in sorted(levels[-1], key=lambda z: -z.real) if z.real > 1e-3))
        say("  rates at s = 0 with growth above 0: " + " ".join(f"{z.real:.4f}{z.imag:+.4f}i" for z in sorted(levels[0], key=lambda z: -z.real) if z.real > 1e-3))
        if len(tones) != 2 * (k - 1):
            broken.append(f"{len(tones)} complex rates above growth 2.05 are followed from s = 0 to 1, not 2 (k - 1) = {2 * (k - 1)}")
        if counts[0] != counts[-1]:
            say(f"  the number of rates with growth above 0 changes with s: {counts[0]} at s = 0, {counts[-1]} at s = 1")
        for t in broken:
            say("  FAIL " + t)
        ok &= not broken
    write_csv(KW["out"], out)
    say(("PASS" if ok else "FAIL") + " modes" + (f" (mutation {MUT})" if MUT else ""))
    return 0 if ok else 1


# ---------------------------------------------------------------- the closed form

def law_row(k):
    return next(r for r in csv.DictReader(open(LAW)) if int(r["solution"]) == k)


def solutions_known():
    return [int(r["solution"]) for r in csv.DictReader(open(LAW))]


def agm(a, b):
    """the arithmetic-geometric mean of complex arrays with the "right choice" of the root"""
    for _ in range(12):
        a1 = (a + b) / 2
        b1 = np.sqrt(a * b)
        b1 = np.where(np.abs(a1 - b1) > np.abs(a1 + b1), -b1, b1)
        a, b = a1, b1
    return a


class Closed:
    """c0(u) of the closed form in float64.  shift moves the branch point to u = -(1 + shift) u_s (a control); sheet uses the function continued
    once around the branch point, K(m) -> K(m) - 2i K(1 - m) (a control)"""

    def __init__(s, k, shift=0.0, sheet=False):
        r = law_row(k)
        s.k, s.w = k, float(r["omega"])
        s.th0 = float(np.arctanh(float(r["k"])))
        g0 = s.G(s.th0).real
        s.beta = s.w ** 2 * g0 / 2
        s.us = s.th0 / s.beta
        s.cinf = 1 / np.sqrt(g0)
        s.shift, s.sheet = shift, False
        s.th1 = s.th0 * (1 + shift)
        s.norm = 1.0
        s.norm = s.c(np.array(0j))          # the normalization is that of the principal sheet
        s.sheet = sheet

    @staticmethod
    def G(th):
        """G(theta) = s^2/agm(1, s)^2"""
        q = np.sqrt(1 - np.exp(-2 * np.asarray(th, complex)))
        return complex((q / agm(np.ones_like(q), q)) ** 2)

    def c(s, u):
        th = s.th1 + s.beta * np.asarray(u, complex)
        q = np.sqrt(1 - np.exp(-2 * th))
        a = 1 / agm(np.ones_like(q), q)
        if s.sheet:
            a = a - 2j / agm(np.ones_like(q), np.sqrt(np.exp(-2 * th)))
        return q * a / s.norm

    def C(s, u):
        return s.c(u) ** 2

    def dC(s, u):
        h = 1e-6 * s.us
        return (s.C(u + h) - s.C(u - h)) / (2 * h)

    def newton(s, lam, u, other=None):
        """a root of c0^2 = 4 lam' u near u; with `other` the known root is divided out"""
        for _ in range(100):
            f = s.C(u) - 4 * lam * u
            d = s.dC(u) - 4 * lam
            if other is not None:
                d = d - f / (u - other)
            du = -f / d
            if abs(du) > 0.25 * s.us:
                du *= 0.25 * s.us / abs(du)
            u = u + du
            if abs(du) < 1e-12 * s.us:
                return complex(u)
        raise RuntimeError("no turning point")


X, WT = np.polynomial.legendre.leggauss(240)


def track(vals, first):
    out = np.empty_like(vals)
    prev = first
    for i, v in enumerate(vals):
        if abs(v - prev) > abs(v + prev):
            v = -v
        out[i] = prev = v
    return out


def action(C, lam, t_far, t_near):
    """(1/2 pi i) int_{t_near}^{t_far} c0 sqrt(c0^2 - 4 lam' u)/(2 u^2) du on the straight segment, the root continued from 1 at u = 0; minus this is nu"""
    mid, half = (t_far + t_near) / 2, (t_far - t_near) / 2
    phi = (X + 1) * np.pi / 2
    u = mid - half * np.cos(phi)
    du = half * np.sin(phi) * WT * np.pi / 2
    ray = np.linspace(0, 1, 300) * mid
    rm = track(np.sqrt(C.C(ray) - 4 * lam * ray), 1.0)[-1]
    cc = C.c(u)
    w = np.sqrt(cc ** 2 - 4 * lam * u)
    i = int(np.argmin(np.abs(u - mid)))
    r = np.empty_like(w)
    r[i:] = track(w[i:], rm)
    r[i::-1] = track(w[i::-1], rm)
    return complex(np.sum(cc * r / (2 * u * u) * du) / (2j * np.pi))


def action_sheet(C, Cw, lam, t_far, t_near):
    """the same integral with the near turning point on the wrong sheet: from t_near to the branch point u = -(1 + shift) u_s on the continued function,
    on to t_far on the principal one (both vanish at the branch point, so the integrand is continuous)"""
    ub = -(1 + C.shift) * C.us
    total = 0j
    for F, a, b in ((Cw, t_near, ub), (C, ub, t_far)):
        mid, half = (b + a) / 2, (b - a) / 2
        phi = (X + 1) * np.pi / 2
        u = mid - half * np.cos(phi)
        du = half * np.sin(phi) * WT * np.pi / 2
        cc = F.c(u)
        w = np.sqrt(cc ** 2 - 4 * lam * u)
        i = int(np.argmin(np.abs(u - ub)))
        r = np.empty_like(w)
        rb = np.sqrt(-4 * lam * ub)
        ray = track(np.sqrt(C.C(np.linspace(0, 1, 300) * ub * 0.999) - 4 * lam * np.linspace(0, 1, 300) * ub * 0.999), 1.0)[-1]
        if abs(ray - rb) > abs(ray + rb):
            rb = -rb
        r[i:] = track(w[i:], rb)
        r[i::-1] = track(w[i::-1], rb)
        total += np.sum(cc * r / (2 * u * u) * du)
    return complex(total / (2j * np.pi))


class Chain:
    """the turning points and nu(lam') followed continuously in lam' from a start where the two turning points are far apart"""

    def __init__(s, C, lam, other_sheet=False):
        s.C, s.lam = C, lam
        s.t1 = C.newton(lam, C.cinf ** 2 / (4 * lam))
        s.t2 = C.newton(lam, -C.us * (1 + lam * C.us), other=s.t1)
        s.Cw = Closed(C.k, shift=C.shift, sheet=True) if other_sheet else None

    def to(s, lam, step=0.25):
        n = max(1, int(np.ceil(abs(lam - s.lam) / step)))
        a = s.lam
        for i in range(1, n + 1):
            z = a + (lam - a) * i / n
            t1 = s.C.newton(z, s.t1, other=s.t2)
            s.t2 = s.C.newton(z, s.t2, other=t1)
            s.t1 = t1
        s.lam = lam

    def nu(s, lam):
        s.to(lam)
        if s.Cw is None:
            return -action(s.C, lam, s.t1, s.t2)
        tw = s.Cw.newton(lam, s.t2)
        return -action_sheet(s.C, s.Cw, lam, s.t1, tw)

    def solve(s, m, guess):
        """lam' with nu(lam') = -(m + 1/2), Newton with a difference quotient"""
        lam = guess
        for _ in range(40):
            f = s.nu(lam) + m + 0.5
            d = (s.nu(lam + 1e-4) + m + 0.5 - f) / 1e-4
            step = -f / d
            if abs(step) > 0.8:
                step *= 0.8 / abs(step)
            lam += step
            if abs(step) < 1e-8:
                s.to(lam)
                return lam
        raise RuntimeError(f"no tone at m = {m}")


def controls():
    return dict(shift=0.1 if MUT == "branch" else 0.0, other_sheet=MUT == "sheet")


def predict_solution(k, shift=0.0, other_sheet=False):
    """the tones m = K - 1 (next to lam' = i omega) down to 0 (the top), found one after the other from below"""
    C = Closed(k, shift=shift)
    ch = Chain(C, 1j * C.w, other_sheet)
    nu0 = ch.nu(1j * C.w)
    out = {}
    lam = 1j * C.w
    step = 0.55 + 1.05j
    for m in range(k - 1, -1, -1):
        guess = lam + step * (1 if out else (-nu0.real - m - 0.5))
        lam_new = ch.solve(m, guess)
        if out:
            step = lam_new - lam
        lam = lam_new
        out[m] = (lam, ch.t1, ch.t2)
    return C, nu0, out


def say_sheet_miss(k):
    """nu on the wrong sheet at the tones of the principal sheet, next to the value -(m + 1/2) it should have there"""
    C, _, out = predict_solution(k)
    ch = Chain(C, 1j * C.w, other_sheet=True)
    for m in (k - 1, k // 2, 0):
        try:
            say(f"  solution {k}, tone m = {m}: nu on the wrong sheet {ch.nu(out[m][0]):.4f}, should be {-(m + 0.5):.1f}")
        except RuntimeError as e:
            say(f"  solution {k}, tone m = {m}: {e}")


def predict():
    rows = []
    for k in [int(x) for x in KW.get("solutions", "6,10,20,50").split(",")]:
        t = time.time()
        try:
            C, nu0, out = predict_solution(k, **controls())
        except RuntimeError as e:
            if MUT == "sheet":
                say_sheet_miss(k)
            say(f"FAIL predict (mutation {MUT or 'none'}): solution {k}: {e}")
            return 1
        for m in sorted(out):
            lam, t1, t2 = out[m]
            rows.append(dict(solution=k, m=m, role="above" if lam.imag > C.w else "front", lam_re=lam.real, lam_im=lam.imag, growth=2 + lam.real,
                             im_L=lam.imag - C.w, abs_lam_us=abs(lam) * C.us, omega=C.w, u_s=C.us, t_far_re=(t1 / C.us).real,
                             t_far_im=(t1 / C.us).imag, t_near_re=(t2 / C.us).real, t_near_im=(t2 / C.us).imag))
        say(f"solution {k}: nu(i omega) = {nu0.real:.4f}{nu0.imag:+.4f}i, {sum(1 for r in rows if r['solution'] == k and r['role'] == 'above')} tones above "
            f"Im lam' = omega, {time.time() - t:.0f} s")
    write_csv(KW["out"], rows)
    return 0


# ---------------------------------------------------------------- the exact condition: the Stokes multiplier (step 3)

def lead_params(k):
    """omega, theta0, beta, u_s of the closed form in arb"""
    from flint import acb, arb
    row = law_row(k)
    w, th0 = arb(row["omega"]), arb(row["k"]).atanh()
    m = acb(-2 * th0).exp()
    g0 = (4 / (arb.pi() ** 2) * (1 - m) * m.elliptic_k() * m.elliptic_k()).real
    beta = w * w * g0 / 2
    return w, th0, beta, th0 / beta


def c_series(k, N, shift=0.0, const=False):
    """Taylor coefficients c_0..c_N of c0(u); const: c0 = 1"""
    from flint import arb, arb_series, ctx
    if const:
        return [arb(1)] + [arb(0)] * N
    w, th0, beta, us = lead_params(k)
    ctx.cap = N + 1
    th1 = th0 * (1 + arb(str(shift)))
    u = arb_series([0, 1])
    s = (1 - (-2 * (th1 + beta * u)).exp()).sqrt()
    a, b = arb_series([1]), s
    for _ in range(int(np.log2(ctx.prec)) + 6):
        a, b = (a + b) / 2, (a * b).sqrt()
    c = (s / a).coeffs()
    return [x / c[0] for x in c] + [arb(0)] * (N + 1 - len(c))


def stokes(lam, c, N, M=None):
    """S(lam') = lim a_n / (2^n Gamma(n + lam' - 1/2 - c_1)) for the formal series chi = sum a_n u^n at u = 0.  The late a_n are matched to the series d_m
    of the other solution e^(-1/(2u)) u^(1/2 + c_1 - lam') sum d_m u^m: a_n = S 2^n sum_m d_m 2^-m Gamma(n + lam' - 1/2 - c_1 - m), cut at the smallest
    term.  Returns S and the relative size of the first term left out"""
    from flint import acb
    x = [acb(1)]
    q = []
    for n in range(N):
        qn = (lam + 2 * n) * x[n]
        for j in range(1, n + 1):
            qn -= c[j] * q[n - j]
        q.append(qn)
        t = (lam + 1 + 2 * n) * qn / 2
        for j in range(1, n + 1):
            t -= c[j] * (n - j + 1) * x[n - j + 1]
        x.append(t / (n + 1))
    c1 = c[1]
    g = lam - acb(1) / 2 - c1
    M = M or min(N // 3, 80)
    d, y = [acb(1)], [acb(1)]
    two_rho = 1 + 2 * c1 - 2 * lam
    for n in range(1, M + 1):
        R = (lam + two_rho + 2 * n - 2) * d[n - 1]
        for j in range(1, n + 1):
            R -= c[j] * y[n - j]
        rhs = -c1 * (two_rho + 2 * n - 2) * d[n - 1]
        for j in range(2, n + 2):
            rhs -= c[j] * y[n + 1 - j]
            rhs -= c[j] * d[n + 1 - j]
            if n - j >= 0:
                rhs -= c[j] * (two_rho + 2 * n - 2 * j) * d[n - j]
        dn = -(rhs - (lam - c1 - 2 * n) * R) / (2 * n)
        d.append(dn)
        y.append(dn + R)
    terms = [d[m] / acb(2) ** m * (N + g - m).gamma() for m in range(M + 1)]
    size = [float(abs(t / terms[0]).mid()) for t in terms]
    best = min(range(min(4, M), M + 1), key=lambda m: size[m])
    total = sum(terms[:best], acb(0))
    return x[N] / (acb(2) ** N * total), size[best]


def to_acb(z):
    from flint import acb
    return acb(repr(float(z.real)), repr(float(z.imag)))


def mid_c(z):
    return complex(float(z.real.mid()), float(z.imag.mid()))


class Exact:
    """S(lam') of the closed form of solution k"""

    def __init__(s, k, N=None, prec=None, **kw):
        from flint import ctx
        us = Closed(k).us
        s.N = N or int(max(300, 3.0 / us))
        ctx.prec = prec or int(max(700, 6.0 / us))
        s.c = c_series(k, s.N, **kw)

    def S(s, lam):
        v, err = stokes(to_acb(lam), s.c, s.N)
        if not (err < 1e-9 and v.is_finite()):
            raise RuntimeError(f"S is not resolved at {lam}: left-out term {err:.1e}")
        return v

    def zero(s, lam, tol=1e-9, steps=30):
        """the zero of S next to lam', secant iteration"""
        from flint import acb
        z0, z1 = to_acb(lam), to_acb(lam + 0.01 + 0.01j)
        f0 = stokes(z0, s.c, s.N)[0]
        f1, err = stokes(z1, s.c, s.N)
        for _ in range(steps):
            z2 = z1 - f1 * (z1 - z0) / (f1 - f0)
            z2 = acb(z2.real.mid(), z2.imag.mid())
            d = float(abs(z2 - z1).mid())
            z0, f0, z1 = z1, f1, z2
            f1, err = stokes(z1, s.c, s.N)
            if d < tol and err < 1e-9:
                return mid_c(z1)
        raise RuntimeError(f"secant did not settle from {lam}")


def exact():
    rows = []
    preds = list(csv.DictReader(open(KW["pred"])))
    wanted = [int(x) for x in KW["solutions"].split(",")] if KW.get("solutions") else None
    for k in sorted({int(r["solution"]) for r in preds if wanted is None or int(r["solution"]) in wanted}):
        t = time.time()
        E = Exact(k, const=MUT == "const")
        for r in (r for r in preds if int(r["solution"]) == k):
            p = complex(float(r["lam_re"]), float(r["lam_im"]))
            z = E.zero(p)
            rows.append(dict(solution=k, m=int(r["m"]), pred_re=p.real, pred_im=p.imag, exact_re=z.real, exact_im=z.imag, miss=abs(z - p), N=E.N))
            say(f"solution {k} m {r['m']}: predicted {p:.5f} zero of S {z:.5f} miss {abs(z - p):.5f}")
        say(f"solution {k}: N {E.N}, {time.time() - t:.0f} s")
    write_csv(KW["out"], rows)
    return 0


# ---------------------------------------------------------------- the count (step 6)

def count():
    rows = []
    ok = True
    for k in [int(x) for x in KW["solutions"].split(",")]:
        C = Closed(k, shift=controls()["shift"])
        try:
            ch = Chain(C, 1j * C.w, controls()["other_sheet"])
            nu0 = ch.nu(1j * C.w)
            n = int(np.floor(-nu0.real + 0.5))
            _, _, out = predict_solution(k, **controls())
            lo, hi = out[k - 1][0], out[k - 2][0]
            E = Exact(k, shift=0.1 if MUT == "branch" else 0.0)
            zlo, zhi = E.zero(lo), E.zero(hi)
        except RuntimeError as e:
            say(f"solution {k}: {e}")
            ok = False
            continue
        good = n == k - 1 and zlo.imag < C.w < zhi.imag
        found = ""
        if k <= int(KW.get("wind", 8)):
            z0 = out[0][0]
            found = winding(E, (-2.0, z0.real + 6, C.w, z0.imag + 6))
            good &= found == k - 1
        ok &= good
        rows.append(dict(solution=k, omega=C.w, nu_re=nu0.real, nu_im=nu0.imag, minus_nu_minus_k=-nu0.real - k, count_rule=n, k_minus_1=k - 1,
                         exact_below_re=zlo.real, exact_below_im=zlo.imag, exact_above_re=zhi.real, exact_above_im=zhi.imag, zeros_of_S_above=found,
                         ok=int(good)))
        say(f"solution {k}: nu(i omega) {nu0.real:.4f}{nu0.imag:+.4f}i, rule counts {n} (k - 1 = {k - 1}); zeros of S at m = K - 2: Im {zhi.imag:.4f}, "
            f"m = K - 1: Im {zlo.imag:.4f}, omega {C.w:.4f}, zeros of S above omega by winding: {found if found != '' else 'not counted'}: "
            f"{'PASS' if good else 'FAIL'}")
    if rows:
        write_csv(KW["out"], rows)
    say(("PASS" if ok else "FAIL") + " count" + (f" (mutation {MUT})" if MUT else ""))
    return 0 if ok else 1


# ---------------------------------------------------------------- the two contributions (step 4)

def ln_s1(C, lam, t1, c1):
    """the first contribution: exp(int_0^t1 (F + 1/(2u^2) + rho/u) du + 1/(2 t1) - rho ln t1) 2^g / (2 pi), F = -D + N/D the difference of the two WKB
    logarithmic derivatives to first order, D = c sqrt(c^2 - 4 lam' u)/(2 u^2), rho = 1/2 + c_1 - lam', g = lam' - 1/2 - c_1"""
    tau = (X + 1) / 2
    u = t1 * (1 - tau ** 2)
    du = 2 * tau * t1 * WT / 2
    order = np.argsort(np.abs(u))
    u, du = u[order], du[order]
    cc = C.c(u)
    Cu = cc ** 2
    r = track(np.sqrt(Cu - 4 * lam * u), 1.0)
    C1 = C.dC(u)
    D = cc * r / (2 * u * u)
    sig = Cu / (2 * u * u) - lam / u
    sigp = C1 / (2 * u * u) - Cu / u ** 3 + lam / u ** 2
    N = sigp + (3 / (2 * u) - C1 / (2 * Cu)) * sig + lam * (1 - u * C1 / Cu) / (2 * u * u)
    rho = 0.5 + c1 - lam
    I = np.sum((-D + N / D + 1 / (2 * u * u) + rho / u) * du)
    return complex(I + 1 / (2 * t1) - rho * np.log(t1) + (lam - 0.5 - c1) * np.log(2) - np.log(2 * np.pi))


def uniform(nu):
    """sqrt(2 pi) exp(nu (ln(-nu) - i pi - 1))/Gamma(1/2 + nu): 1 + e^(-2 pi i nu) far from nu = 0, zero at nu = -(m + 1/2)"""
    import mpmath as mp
    n = mp.mpc(nu.real, nu.imag)
    return complex(mp.sqrt(2 * mp.pi) * mp.exp(n * (mp.log(-n) - 1j * mp.pi) - n) * mp.rgamma(0.5 + n))


def two():
    from flint import ctx
    rows = []
    for k in [int(x) for x in KW.get("solutions", "3,10,20").split(",")]:
        _, _, out = predict_solution(k)
        E = Exact(k)
        c1 = float(E.c[1].mid())
        top = sorted({0, 1, k // 2, k - 2} & set(range(k - 1)))
        C = Closed(k)
        ch = Chain(C, 1j * C.w, MUT == "sheet")
        for m in sorted(top, reverse=True):
            a, b = out[m + 1][0], out[m][0]
            for off in (0.0, 0.4, -0.4):
                lam = (a + b) / 2 + off
                try:
                    nu = ch.nu(lam)
                except RuntimeError as e:
                    say(f"FAIL two (mutation {MUT or 'none'}): solution {k}: {e}")
                    return 1
                ratio = E.S(lam) / to_acb_exp(ln_s1(C, lam, ch.t1, c1))
                ratio = mid_c(ratio)
                pred = uniform(nu)
                miss = abs(ratio - pred) / (1 + abs(pred))
                nu_exact = nu_of(ratio, nu)
                rows.append(dict(solution=k, between=f"{m + 1}-{m}", offset=off, lam_re=lam.real, lam_im=lam.imag, nu_re=nu.real, nu_im=nu.imag,
                                 ratio_re=ratio.real, ratio_im=ratio.imag, uniform_re=pred.real, uniform_im=pred.imag, miss=miss,
                                 nu_error=abs(nu_exact - nu)))
                say(f"solution {k} between m {m + 1} and {m}, offset {off:+.1f}: nu {nu:.3f}  S/S1 {ratio:.4f}  uniform {pred:.4f}  miss {miss:.4f}  nu error {abs(nu_exact - nu):.4f}")
    write_csv(KW["out"], rows)
    for col, text in (("miss", "|S/S1 - uniform|/(1 + |uniform|)"), ("nu_error", "error of nu")):
        worst = {k: max(r[col] for r in rows if r["solution"] == k) for k in {r["solution"] for r in rows}}
        say(f"largest {text} by solution: " + ", ".join(f"{k}: {v:.4f}" for k, v in sorted(worst.items())))
    ok = max(worst.values()) < 0.2          # the count has a margin of 0.24 in nu
    say(("PASS" if ok else "FAIL") + " two" + (f" (mutation {MUT})" if MUT else ""))
    return 0 if ok else 1


def nu_of(ratio, start):
    """the nu next to `start` whose uniform factor is `ratio`"""
    nu = start
    for _ in range(40):
        f = uniform(nu) - ratio
        step = -f / ((uniform(nu + 1e-6) - uniform(nu)) / 1e-6)
        if abs(step) > 0.2:
            step *= 0.2 / abs(step)
        nu += step
        if abs(step) < 1e-10:
            return nu
    return complex(np.inf)


def to_acb_exp(z):
    """exp(z) as an acb, z a float complex"""
    return to_acb(z).exp()


# ---------------------------------------------------------------- the end of the chain (step 6)

def merge_point(C):
    """u* and lam* with c0^2 = 4 lam u and (c0^2)' = 4 lam: the root of u (c0^2)' = c0^2"""
    L = np.log(8 / C.th0)
    y = -L / 2 + 0.5j * np.pi
    u = y * C.us
    for _ in range(100):
        h = 1e-5 * C.us
        g = lambda v: v * C.dC(v) - C.C(v)
        f = g(u)
        d = (g(u + h) - g(u - h)) / (2 * h)
        du = -f / d
        if abs(du) > 0.25 * C.us:
            du *= 0.25 * C.us / abs(du)
        u += du
        if abs(du) < 1e-9 * C.us:
            lam = C.dC(u) / 4
            return complex(u), complex(lam if lam.imag > 0 else np.conj(lam))
    raise RuntimeError("no double turning point")


def top():
    rows = []
    for k in [int(x) for x in KW["solutions"].split(",")]:
        C = Closed(k)
        u, lam = merge_point(C)
        _, _, out = predict_solution(k)
        z = out[0][0]
        rows.append(dict(solution=k, u_s=C.us, u_star_re=(u / C.us).real, u_star_im=abs((u / C.us).imag), lam_star_re=lam.real, lam_star_im=lam.imag,
                         abs_Lam_star=abs(lam) * C.us, arg_Lam_star_deg=float(np.degrees(np.angle(lam))), top_re=z.real, top_im=z.imag,
                         top_abs_Lam=abs(z) * C.us, top_from_star=abs(z - lam)))
        say(f"solution {k}: double turning point |lam'| u_s = {abs(lam) * C.us:.4f} at {np.degrees(np.angle(lam)):.1f} deg; top tone (m = 0) {abs(z) * C.us:.4f}, "
            f"{abs(z - lam):.3f} from lam*")
    write_csv(KW["out"], rows)
    return 0


# ---------------------------------------------------------------- score (step 5)

def lists(k):
    """(name, tones) to compare with.  The closed-form list of mode_tones.py (lam' with Im above 0) is matched to the nearest prediction.  The solved
    dots are matched by their order, a dict m -> lam': mode_tones_table.csv's dot j (j = 1 the lowest above the front) and mode_tones_solved_20.csv's
    tone t (19 the top) are m = K - 1 - j and m = 19 - t"""
    out = []
    lead = os.path.join(HERE, f"mode_tones_lead_{k}.csv")
    if os.path.exists(lead):
        out.append(("closed-form list", [complex(float(r["lam_re"]), float(r["lam_im"])) for r in csv.DictReader(open(lead)) if float(r["lam_im"]) > 1e-6]))
    table = os.path.join(HERE, "mode_tones_table.csv")
    solved = {k - 1 - int(r["dot"]): complex(float(r["growth_solved"]) - 2, float(r["freq_solved"]))
              for r in csv.DictReader(open(table)) if int(r["solution"]) == k}
    if k == 20:
        w = float(law_row(20)["omega"])
        solved = {19 - int(r["tone"]): complex(float(r["growth"]) - 2, float(r["ImL_unfolded"]) + w)
                  for r in csv.DictReader(open(os.path.join(HERE, "mode_tones_solved_20.csv")))}
    if solved:
        out.append(("solved", solved))
    return out


def score():
    preds = list(csv.DictReader(open(KW["pred"])))
    rows = []
    ok = True
    for k in sorted({int(r["solution"]) for r in preds}):
        P = {int(r["m"]): complex(float(r["lam_re"]), float(r["lam_im"])) for r in preds if int(r["solution"]) == k}
        for name, Z in lists(k):
            if isinstance(Z, dict):
                match = {m: z for m, z in Z.items() if m in P}
            else:
                match = {}
                used = set()
                for d, m, i in sorted((abs(v - p), m, i) for m, p in P.items() for i, v in enumerate(Z)):
                    if d < 0.9 and m not in match and i not in used:
                        match[m] = Z[i]
                        used.add(i)
            for m in sorted(match):
                p, z = P[m], match[m]
                row = dict(solution=k, against=name, m=m, pred_re=p.real, pred_im=p.imag, list_re=z.real, list_im=z.imag, miss=abs(p - z),
                           miss_rel=abs(p - z) / abs(z), step_miss_rel="")
                if m + 1 in match:
                    dz, dp = z - match[m + 1], p - P[m + 1]
                    row["step_miss_rel"] = abs(dp - dz) / abs(dz)
                rows.append(row)
            have = [r for r in rows if r["solution"] == k and r["against"] == name]
            if not have:
                ok &= k != 20 or name != "closed-form list"
                say(f"solution {k} against the {name}: nothing matched")
                continue
            worst = max(r["miss_rel"] for r in have)
            steps = [r["step_miss_rel"] for r in have if r["step_miss_rel"] != ""]
            listed = len(Z)
            say(f"solution {k} against the {name}: {len(have)} of {len(P)} predicted tones matched ({listed} in the list); "
                f"largest position miss {100 * worst:.3f} %, largest step miss {100 * max(steps, default=0):.3f} %")
            if k == 20 and name == "closed-form list":
                good = worst < 0.05 and max(steps, default=1) < 0.03 and len(have) >= 15
                ok &= good
                say(f"  bar at solution 20 (positions 5 %, spacing 3 %): {'PASS' if good else 'FAIL'}")
    write_csv(KW["out"], rows)
    say(("PASS" if ok else "FAIL") + " score" + (f" (mutation {MUT})" if MUT else ""))
    return 0 if ok else 1


# ---------------------------------------------------------------- planted checks

def check():
    from flint import acb, arb, ctx
    res = []
    ctx.prec = 600
    c = c_series(3, 300, const=True)
    worst = 0.0
    for lam in (acb("0.7", "3.1"), acb("-2.3", "0.4")):
        S, _ = stokes(lam, c, 300)
        worst = max(worst, float(abs(S / (acb(2) ** (lam - 1) * lam.rgamma() / arb.pi().sqrt()) - 1).mid()))
    res.append(("c0 = 1: S = 2^(lam - 1)/(sqrt(pi) Gamma(lam)), zeros at 0, -1, -2, ... only", worst < 1e-30, f"largest relative difference {worst:.1e}"))
    const = MUT == "const"
    E = Exact(3, shift=0.1 if MUT == "branch" else 0.0, const=const)
    C = Closed(3, shift=controls()["shift"])
    pairs = []
    try:
        ch = Chain(C, 1j * C.w, controls()["other_sheet"])
        lam = 1j * C.w
        for m in (2, 1, 0):
            lam = ch.solve(m, lam + (0.55 + 1.05j) * (0.5 if m == 2 else 1))
            pairs.append((m, lam, E.zero(lam)))
    except (RuntimeError, ZeroDivisionError) as e:
        res.append(("solution 3: the tones of the rule and zeros of S next to them", False, str(e)))
    if pairs:
        miss = max(abs(a - b) for _, a, b in pairs)
        res.append(("solution 3: a zero of S within 0.1 of each of the three tones of the rule", miss < 0.1 and len(pairs) == 3, f"largest miss {miss:.4f}"))
    box = winding(E, (-2.5, 10.0, Closed(3).w, 12.0))
    res.append(("solution 3: S has 2 zeros with Re lam' in [-2.5, 10] and Im lam' in [omega, 12] (k - 1 = 2)", box == 2, f"winding {box}"))
    for name, ok, detail in res:
        say(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}")
    good = all(ok for _, ok, _ in res)
    say(("PASS" if good else "FAIL") + " check" + (f" (mutation {MUT})" if MUT else ""))
    return 0 if good else 1


def winding(E, box):
    """the zeros of S inside the rectangle (x0, x1, y0, y1), by the turns of its argument with adaptive steps"""
    x0, x1, y0, y1 = box
    corners = [complex(x0, y0), complex(x1, y0), complex(x1, y1), complex(x0, y1), complex(x0, y0)]
    total = 0.0

    def arg(z):
        return float(E.S(z).arg().mid())

    for a, b in zip(corners, corners[1:]):
        stack = [(a, arg(a), b, arg(b))]
        while stack:
            p, fp, q, fq = stack.pop()
            mid = (p + q) / 2
            fm = arg(mid)
            d1 = float(np.angle(np.exp(1j * (fm - fp))))
            d2 = float(np.angle(np.exp(1j * (fq - fm))))
            if abs(d1) < 0.6 and abs(d2) < 0.6 and abs(p - q) < 1.0:
                total += d1 + d2
            else:
                stack.append((mid, fm, q, fq))
                stack.append((p, fp, mid, fm))
    return int(round(total / (2 * np.pi)))


def main():
    cmd = ARGS[0] if ARGS else ""
    run = dict(modes=modes, predict=predict, exact=exact, count=count, two=two, top=top, score=score, check=check)
    if cmd == "family":
        sys.exit(family(ARGS[1]))
    if cmd in run:
        sys.exit(run[cmd]())
    sys.exit(__doc__)


if __name__ == "__main__":
    main()
