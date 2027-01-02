#!/usr/bin/env python3
"""s12_walk.py: a solution of D = infinity followed to low D with the center series, on the ladder/ crate (#1326).

    s12_walk.py known WALKDIR [--mutate=D]      solution 11 at D 30, its start predicted from the stored states at D 31 to 34 of WALKDIR (walk11 of
                                                raw2 folder I1326-s1011low-mm5), solved at the stored M and J: the stored period within 1e-8.
                                                D: solved at D 30.01, which must fail
    s12_walk.py walk OUT D,D,... --inf=STATE.txt [--sol=12] [--J=160] [--M=57] [--dJ=40] [--Jmax=2600] [--a-scale=0.93] [--seed=STATE:D,...] [--tol=1e-7] [--no-a]
    s12_walk.py pred OUT D                      the period that the accepted points of OUT predict at D
    s12_walk.py start OUT D --inf=STATE.txt [--sol=12] [--M=97] [--J=1420] [--seed=STATE:D,...] [--cut=N] [--guess]
                                                one solve at D from the same predictor, with no check of M, J or a: a start for log_chain.py, not a
                                                point (nothing goes into OUT/walk.jsonl).  --guess writes the predictor's own state and solves nothing.  --cut=N sets the predicted powers
                                                above N to zero: where the states stop at fewer powers, the extrapolation there is noise
    s12_walk.py grid STATE D SPEC OUT.npz [--cone=N]
                                                a series state on log_chain.py's grid SPEC = M:pieces:uend:u0:bend:cut, not solved: a start or a point
                                                for its predictor.  A series gives the light cone to about 1e-5; --cone takes N steps on the cone
                                                alone, the fields held (cone_it.py of raw2 folder I1326-highlow-mm5), and prints its residual
    s12_walk.py again OUT STATE D [--M=N] [--J=N] [--a=A] [--off=1e-5] [--mutate=stay]
                                                STATE solved again at D with another M, J or map parameter a, each kept where not given, or from a
                                                start moved by off (fields and omega times 1 + off).  With off the solve must come back to STATE's period
                                                within 1e-9, else Delta may move by 1e-6.  stay compares the start itself and must fail.  The record goes
                                                to OUT/checks.jsonl, states and solver log to OUT/checks/
    s12_walk.py low DIR [--write | --mutate=shift]
                                                data/s12_low.csv, one row per solve at D 25 and below: period from each state under DIR/walk12/states,
                                                predictor miss and seconds from DIR/walk12.log, and each check of DIR/walk12/checks.jsonl.  change is
                                                the period less that of the solve it started from.
                                                Without --write the stored table is compared, and exit 1 means a difference; shift moves one period by
                                                1e-6 and must give it.  The committed table, run from the root:
                                                python3 solver/inner_conv/s12_walk.py low ../choptuik-large-d-raw2/I1326-s12-win2 --write
    The chain's two converged solves, at D 30 and 25, neither with a step in M or in points (log_colloc.py's own table, from the root, with
    RAW = ../choptuik-large-d-raw2/I1326-s12-win2):
        python3 solver/inner_conv/log_colloc.py steps points.jsonl RAW/chain/c12b.jsonl RAW/chain/conv.jsonl
        python3 solver/inner_conv/log_colloc.py rows hp/data/points_log_s12.csv 12:win2:points.jsonl
    s12_walk.py refused OUT WALKDIR [--mutate=D]
                                                the roots that the walk refused at D <= 50 are solution 11: each within 1e-6 of the polynomial through
                                                its five nearest points of WALKDIR.  D: read 0.01 higher, which must fail
    s12_walk.py revar [--mutate=sign]           the exact re-expansion against conv_v.revar, and a round trip; sign flips a term and must fail

Each D takes three solves, (M, J), (M + 8, J) and (M + 8, J + dJ), and one at (M + 8, J + dJ) with a smaller map parameter a.  The point counts
when the M step, the J step and the a step are each below 1e-6; otherwise it is redone with more harmonics or powers.  The start is the polynomial
in x = 1/(D - 2) through the four nearest accepted states, each re-expanded to the new a in exact integers (float64 loses the high powers).  A solve far from the period that those states predict is another solution: the step
in x is then halved.  a is --a-scale times the a of solution 11's walk (0.93 is the ratio of the two at D = infinity), linear in x.

--tol is the solver's: Newton ends with a whole step below it (1e-6 is enough for 1e-12).  --no-a leaves out the solve at the smaller a, and the point
records no a step.  --f64=0, for start and again, leaves out the solver's float64 first steps: from a start that is already close they can
walk away along the weak directions, and the first double-double step then leaps to another root.

OUT/walk.jsonl has the columns that series_low.py table reads.  The committed table, from a clone of choptuik-large-d-raw2 beside this
repository, run from the root:
    python3 solver/inner_conv/series_low.py table ../choptuik-large-d-raw2/I1326-s12-win2/walk12 --write=hp/data/points_series_s12.csv
Its controls --mutate=jump, --mutate=step and --mutate=state must each exit 1.

LADDER in the environment names the solver binary (ladder_n.py says how to build it).  The solves are in double-double with the float64 first pass,
unless LADDER_NUM names another arithmetic, on THREADS (environment, 6) threads at below-normal priority; the last two of a point share them."""
import ctypes
import ctypes.wintypes as wt
import glob
import gzip
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from fractions import Fraction

import numpy as np

import ladder_n as L
from conv_v import revar

EXE = os.environ.get("LADDER", L.EXE)
TOL = "1e-7"
NUM = os.environ.get("LADDER_NUM", "dd")
F64 = True
THREADS = int(os.environ.get("THREADS", 6))
# (D, a) of solution 11's walk: data/nodes_eleven.csv
A11 = [(math.inf, .0158017), (314.917, .0158017), (186.746, .0159557), (127.92, .0201112), (96.5449, .0246155), (78.3027, .0279418), (67.2623, .03),
       (56, .03), (53, .0306), (50, .0312), (47, .0318), (44, .0324), (41, .0348), (38, .036), (36.4348, .0366), (35, .0372), (34, .0374),
       (33, .0376), (32, .0378), (31, .038), (30, .0382), (29, .0384), (28, .0386), (27, .0388), (26, .039), (25, .0392), (24, .0394)]


def x_of(D):
    return 0.0 if D == "inf" else 1 / (float(D) - 2)


def a_of(D, scale):
    xs = [x_of("inf" if d == math.inf else d) for d, _ in A11]
    return round(scale * float(np.interp(x_of(D), xs, [a for _, a in A11])), 6)


def lagrange(xs, x):
    return [np.prod([(x - b) / (u - b) for b in xs if b != u]) for u in xs]


def state_a(path):
    with open(path) as f: return float(f.readline().split()[2])


BITS = 400


def fix(text):
    """a decimal as an integer in units of 2^-BITS"""
    num, den = Decimal(text).as_integer_ratio()
    return (num << BITS) // den


def read_fix(path):
    """M, J, a, omega, and Y and Z as object arrays (J + 1, 2, K, 2) of fixed point"""
    with open(path) as f: t = f.read().split()
    M, J, K = int(t[0]), int(t[1]), (int(t[0]) + 1) // 2
    x = np.array([fix(v) for v in t[4:]], dtype=object).reshape(J + 1, 2, K, 2)
    return M, J, float(t[2]), float(t[3]), x


def expansion(a0, a, J, mutate=""):
    """T[n, j], the coefficient of t^n in v0^j, where v0 = u/(u + a0), t = u/(u + a) and r = a/a0: r^j (1 - r)^(n - j) C(n - 1, n - j)"""
    r = Fraction(a) / Fraction(a0)
    p, q = r.numerator, r.denominator
    minus = q - p if mutate != "sign" else p - q
    T = np.zeros((J + 1, J + 1), dtype=object)
    T[0, 0] = 1 << BITS
    lead = 1 << BITS
    for j in range(1, J + 1):
        lead = lead * p // q
        v = T[j, j] = lead
        for n in range(j + 1, J + 1):
            v = v * minus * (n - 1) // (q * (n - j))
            T[n, j] = v
    return T


def revar_fix(x, a0, a, J, mutate=""):
    """the state's series in t up to power J, as floats (J + 1, 2, K, 2); a = a0 only cuts or pads"""
    have = min(len(x), J + 1)
    flat = x[:have].reshape(have, -1)
    out = np.zeros((J + 1, flat.shape[1]), dtype=object)
    if a == a0:
        out[:have] = flat * (1 << BITS)
    else:
        T = expansion(a0, a, J, mutate)
        for j in range(have):
            out[j:] += np.multiply.outer(T[j:, j], flat[j])
    return (out / (1 << 2 * BITS)).astype(float).reshape((J + 1,) + x.shape[1:])


def state_a(path):
    with open(path) as f: return float(f.readline().split()[2])


def load(path, M, J, a, keep=1 << 30):
    """a state as (w, Y, Z) at this M, J and a, with no power from keep on"""
    M0, J0, a0, w, x = read_fix(path)
    v = revar_fix(x, a0, a, J)
    Y, Z = (L.fit(v[:, i, :, 0] + 1j * v[:, i, :, 1], M, J) for i in (0, 1))
    Y[keep:], Z[keep:] = 0, 0
    return w, Y, Z


def lost(a0, a, J):
    """the decimals that a re-expansion from a0 to a can take from the digits of a state"""
    return J * math.log10(max(1.0, 2 * a / a0 - 1))


def predict(known, x, M, J, a):
    """the polynomial in x through up to four states of known {x: path}: the nearest ones that lose at most 15 digits, else the nearest one, cut"""
    order = sorted(known, key=lambda u: abs(u - x))
    good = [u for u in order if lost(state_a(known[u]), a, J) <= 15]
    near = good[:4] or order[:1]
    keep = 1 << 30 if good else int(15 / math.log10(2 * a / state_a(known[order[0]]) - 1))
    states = [load(known[u], M, J, a, keep) for u in near]
    return tuple(sum(c * s[n] for c, s in zip(lagrange(near, x), states)) for n in range(3))


def refused(out, walkdir, mutate):
    with open(f"{walkdir}/walk.jsonl", encoding="utf-8") as f: old = {x_of(r["D"]): float(r["Delta"]) for r in map(json.loads, f)}
    worst, n = 0.0, 0
    for p in sorted(glob.glob(f"{out}/states/*.rejected")):
        D = re.search(r"_D([0-9.]+)_M", p)[1]
        if float(D) > 50: continue
        with open(p) as f: d = 2 * math.pi / float(f.read().split()[3])
        x = x_of(float(D) + (0.01 if mutate == "D" else 0))
        near = sorted(old, key=lambda u: abs(u - x))[:5]
        want = float(sum(c * old[u] for c, u in zip(lagrange(near, x), near)))
        print(f"D {D}: refused root {d:.9f}, solution 11 {want:.9f}, difference {d - want:+.1e}")
        worst, n = max(worst, abs(d - want)), n + 1
    ok = n > 0 and worst < 1e-6
    print(("PASS" if ok else "FAIL") + f": {n} refused roots, largest difference from solution 11 {worst:.1e} (bar 1e-6)")
    return 0 if ok else 1


def cone_steps(C, s, x, state, count):
    """count steps on the light cone's own equations with the series' fields held: each is one residual and one small solve"""
    lc, DD = C.lc, C.DD
    a, w, Y, Z = lc.series(state); k = min(2 * s.K, Y.shape[1]); B = s.B[:, :k]

    def make(l):
        h = lc.exp(s.C @ l); h0 = lc.exp(l[:1, 0]); u = (h0 * s.a0 + h * s.a1) * s.u; v = u / (u + s.num([lc.mp.mpf(a)])); out = []
        for F in (Y, Z):
            q = s.arr(np.zeros(v.shape)); Cf = F[:, :k] @ B.T
            for j in range(F.shape[0] - 1, -1, -1): q = q * v + Cf[j][:, None]
            out.append(s.P @ q)
        return out

    l = x[s.nf:s.size].reshape(-1, 1)
    for it in range(count):
        y, z = make(l); X = s.pack(y, z, l[:, 0], w); s.join(X); f = s.res(X); r = f.h[s.nf:s.size]
        if it % 5 == 0 or it == count - 1: print(f"cone step {it}: residual of the cone {np.abs(r).max():.1e}, of the fields {np.abs(f.h[:s.nf]).max():.1e}", flush=True)
        yy, zz, ll, ww = s.unpack(X); g = s.fields(yy, zz, ll)[10]; c1 = lc.exp(g @ s.at1.T); xh = lc.exp((s.C @ l + lc.ln(s.nd)) * 0.5); q = (c1 / xh).h
        A = s.PC.h @ (-0.5 * q * s.C.h + 0.5 * X.h[-1] * s.Ct.h)
        l = l - DD(np.linalg.solve(A, r)[:, None])
    y, z = make(l)
    return s.pack(y, z, l[:, 0], w)


def grid(state, D, spec, out, cone):
    import log_chain as C
    M, pieces, ue, u0, bend, cut = spec.split(":")
    if u0 == "auto": u0 = f"{C.lc.CENTER / C.lc.near_scale(D, M, ue, state):.3g}"
    g = C.Pieces(D, int(M), pieces, ue, u0, bend, cut=cut)
    x = C.lc.start(g, state)
    if cone: x = cone_steps(C, g, x, state, cone)
    g.save(out, x)
    print(f"D {D} M {M} {pieces} uend {ue} u0 {u0}: period {g.period(x):.13f} from {os.path.basename(state)}")
    return 0


def revar_check(mutate):
    rng = np.random.default_rng(1)
    J, a0, a = 24, 0.015, 0.018
    x = (rng.standard_normal((J + 1, 2, 3, 2)) * 0.5 ** np.arange(J + 1)[:, None, None, None])
    xf = np.vectorize(lambda v: fix(repr(float(v))), otypes=[object])(x)
    got = revar_fix(xf, a0, a, J, mutate)
    want = revar(x[:, 0, :, 0] + 0j, a0, a, J).real
    d1 = float(np.abs(got[:, 0, :, 0] - want).max())
    back = revar_fix(np.vectorize(lambda v: fix(repr(float(v))), otypes=[object])(got), a, a0, J)
    d2 = float(np.abs(back - x).max())
    ok = d1 < 1e-12 and d2 < 1e-12
    print(("PASS" if ok else "FAIL") + f": exact against float64 re-expansion {d1:.1e}, round trip {d2:.1e} (bars 1e-12)")
    return 0 if ok else 1


def pred_delta(points, x, k=4):
    near = sorted(points, key=lambda p: abs(p[0] - x))[:k]
    return float(sum(c * p[1] for c, p in zip(lagrange([p[0] for p in near], x), near)))


def peak_gb(p):
    """the peak working set of a finished child in GB (Windows), else None"""
    if os.name != "nt": return None

    class PMC(ctypes.Structure):
        _fields_ = [("cb", wt.DWORD), ("faults", wt.DWORD)] + [(n, ctypes.c_size_t) for n in ("peak", "ws", "qpp", "qp", "qpnp", "qnp", "pf", "peakpf")]
    f = ctypes.windll.psapi.GetProcessMemoryInfo; f.argtypes = [wt.HANDLE, ctypes.c_void_p, wt.DWORD]
    m = PMC(); m.cb = ctypes.sizeof(m); f(int(p._handle), ctypes.byref(m), m.cb)
    return round(m.peak / 1e9, 2)


def run_solver(src, dst, D, threads):
    n = "0" if D == "inf" else str(Decimal(D) - 2)
    with tempfile.TemporaryFile("w+") as so:
        p = subprocess.Popen([EXE, src, dst, n, "0", str(threads), "20", TOL, "1" if NUM == "dd" and F64 else "0"], stdout=so, stderr=subprocess.STDOUT, env=dict(os.environ, LADDER_NUM=NUM),
                             creationflags=getattr(subprocess, "BELOW_NORMAL_PRIORITY_CLASS", 0))
        p.wait(); so.seek(0)
        return p.returncode, so.read(), peak_gb(p)


def solve(out, sol, D, M, J, a, guess, threads=THREADS):
    """(state path or None, record); a state already there with this key is reused"""
    dst = f"{out}/states/s{sol}_D{D}_M{M}_J{J}_a{a:g}.txt"
    if os.path.exists(dst):
        _, _, _, w, Y, _ = L.read(dst)
        return dst, dict(M=M, J=J, a=a, seconds=0.0, steps=0, exit=0, Delta=2 * math.pi / w, A=abs(complex(Y[0, 0])))
    L.write(dst + ".in", M, J, a, *guess)
    t = time.time()
    rc, text, gb = run_solver(dst + ".in", dst + ".part", D, threads)
    sec = time.time() - t
    os.remove(dst + ".in")
    with open(f"{out}/solver.log", "a", encoding="utf-8", newline="\n") as f:
        f.write(f"== solution {sol} D {D} M {M} J {J} a {a:g}: exit {rc}, {sec:.0f} s  {time.strftime('%H:%M', time.gmtime())} UTC\n{text}")
    rec = dict(M=M, J=J, a=a, num=NUM, threads=threads, seconds=round(sec, 1), steps=len(re.findall(r"^it ", text, re.M)), exit=rc, GB=gb)
    if rc:
        return None, rec
    os.replace(dst + ".part", dst)
    _, _, _, w, Y, _ = L.read(dst)
    rec.update(Delta=2 * math.pi / w, A=abs(complex(Y[0, 0])))
    return dst, rec


def read_points(out, sol):
    """accepted points of OUT/walk.jsonl as {x: (state path, Delta, record)}"""
    got = {}
    p = f"{out}/walk.jsonl"
    if os.path.exists(p):
        with open(p, encoding="utf-8") as f:
            for r in map(json.loads, f):
                if r["solution"] == sol: got[x_of(r["D"])] = (f"{out}/states/{r['states'][2]}", float(r["Delta"]), r)
    return got


def walk(out, sol, Ds, inf, M, J, dJ, Jmax, scale, seeds, law, step_a=True):
    os.makedirs(f"{out}/states", exist_ok=True)
    done = read_points(out, sol)
    known = {0.0: inf}
    points = [(0.0, 2 * math.pi / L.read(inf)[3])]
    for item in seeds:
        path, D = item.rsplit(":", 1)
        known[x_of(D)] = path; points.append((x_of(D), 2 * math.pi / L.read(path)[3]))
    for x, (path, d, r) in done.items():
        known[x] = path; points.append((x, d))
        M, J = r["M"] - 8, r["J_next"]
    todo = [D for D in Ds if x_of(D) not in done]
    while todo:
        D = todo[0]
        x = x_of(D)
        a = a_of(D, scale)
        a2 = round(a - 0.002, 6)
        below = max(points, key=lambda p: p[0] if p[0] < x else -1)
        pred = pred_delta(points, x) if len(points) > 2 else law.get(D, pred_delta(points, x, len(points)))
        guess = (2 * math.pi / pred,) + predict(known, x, M, J, a)[1:]
        t0 = time.time()
        dJn = max(dJ, 20 * math.ceil(0.12 * J / 20))
        pathA, A = solve(out, sol, D, M, J, a, guess)
        why = None
        if pathA is None: why = f"no solve at M {M} J {J}, exit {A['exit']}"
        else:
            tol = 0.03 if len(points) < 2 else 0.02 if len(points) < 3 else 0.006 if len(points) < 5 else 0.002    # 1 point: only D = infinity
            if abs(A["Delta"] / pred - 1) > tol: why = f"Delta {A['Delta']:.6f} against {pred:.6f} predicted"
        if why is None:
            pathB, B = solve(out, sol, D, M + 8, J, a, load(pathA, M + 8, J, a))
            if pathB is None: why = f"no solve at M {M + 8} J {J}, exit {B['exit']}"
        if why is None:
            guessC = load(pathB, M + 8, J + dJn, a)
            if step_a:
                with ThreadPoolExecutor(2) as pool:
                    jc = pool.submit(solve, out, sol, D, M + 8, J + dJn, a, guessC, max(1, THREADS // 2))
                    ja = pool.submit(solve, out, sol, D, M + 8, J + dJn, a2, load(pathB, M + 8, J + dJn, a2), max(1, THREADS // 2))
                    (pathC, C), (pathE, E) = jc.result(), ja.result()
            else:
                (pathC, C), pathE, E = solve(out, sol, D, M + 8, J + dJn, a, guessC), "", None
            if pathC is None: why = f"no solve at M {M + 8} J {J + dJn}, exit {C['exit']}"
            elif pathE is None: why = f"no solve at a {a2:g}, exit {E['exit']}"
        if why is not None:
            mid = f"{2 + 2 / (x + below[0]):.6g}" if below[0] > 0 else f"{2 + 2 / x:.6g}"
            print(f"solution {sol} D {D}: not taken, {why}", flush=True)
            with open(f"{out}/rejected.jsonl", "a", encoding="utf-8", newline="\n") as f: f.write(json.dumps(dict(solution=sol, D=D, a=a, M=M, J=J, why=why)) + "\n")
            for p in glob.glob(f"{out}/states/s{sol}_D{D}_M*"): os.replace(p, p + ".rejected")
            if abs(x_of(mid) - below[0]) < 2e-4: print(f"solution {sol}: stopped before D {D}", flush=True); return 2
            todo = [mid] + todo
            continue
        Ms, Js, As = B["Delta"] - A["Delta"], C["Delta"] - B["Delta"], E["Delta"] - C["Delta"] if step_a else None
        atext = "not taken" if As is None else f"{As:+.1e}"
        if (abs(Js) >= 1e-6 or abs(As or 0) >= 1e-6) and J + dJn + dJ <= Jmax:
            print(f"solution {sol} D {D}: J step {Js:+.1e}, a step {atext} at J {J + dJn}, again with more powers", flush=True)
            J += dJn
            continue
        if abs(Ms) >= 1e-6 and M + 16 <= 137:
            print(f"solution {sol} D {D}: M step {Ms:+.1e} at M {M + 8}, again with more harmonics", flush=True)
            M += 8
            continue
        counts = max(abs(Ms), abs(Js), abs(As or 0)) < 1e-6
        J_next = J + (dJ if abs(Js) > 1e-8 else 0)
        rec = dict(solution=sol, D=D, Delta=f"{C['Delta']:.12f}", M_step=Ms, J_step=Js, a_step=As, M=M + 8, J=J + dJn, a=a, J_next=J_next, counts=counts,
                   pred=pred, states=[os.path.basename(p) for p in (pathA, pathB, pathC)], solves=[A, B, C], a_solve=E,
                   point_seconds=round(time.time() - t0, 1), utc=time.strftime("%Y-%m-%d %H:%M", time.gmtime()))
        with open(f"{out}/walk.jsonl", "a", encoding="utf-8", newline="\n") as f: f.write(json.dumps(rec) + "\n")
        print(f"solution {sol} D {D}: Delta {C['Delta']:.12f}  M {M + 8} step {Ms:+.1e}  J {J + dJn} step {Js:+.1e}  a {a:g} step {atext}  off prediction {C['Delta'] - pred:+.1e}  "
              f"{rec['point_seconds']:.0f} s{'' if counts else '  does NOT count'}", flush=True)
        known[x] = pathC; points.append((x, C["Delta"]))
        J = J_next
        todo.pop(0)
        if not counts: print(f"solution {sol}: stopped after D {D}", flush=True); return 2
    return 0


def start_state(out, sol, D, inf, M, J, scale, seeds, only_guess, cut):
    known = {0.0: inf}
    points = [(0.0, 2 * math.pi / L.read(inf)[3])]
    for x, (path, d, _) in read_points(out, sol).items():
        known[x] = path; points.append((x, d))
    for item in seeds:
        path, Ds = item.rsplit(":", 1)
        known[x_of(Ds)] = path; points.append((x_of(Ds), 2 * math.pi / L.read(path)[3]))
    x, a = x_of(D), a_of(D, scale)
    pred = pred_delta(points, x)
    guess = (2 * math.pi / pred,) + predict(known, x, M, J, a)[1:]
    if cut: guess[1][cut + 1:], guess[2][cut + 1:] = 0, 0
    if only_guess:
        path = f"{out}/states/guess{sol}_D{D}_M{M}_J{J}_a{a:g}.txt"
        L.write(path, M, J, a, *guess)
        print(f"solution {sol} D {D}: predicted state {os.path.basename(path)}, not solved, Delta {pred:.9f}")
        return 0
    path, rec = solve(out, sol, D, M, J, a, guess)
    if path is None:
        print(f"solution {sol} D {D}: no solve at M {M} J {J}, exit {rec['exit']}")
        return 1
    print(f"solution {sol} D {D}: start {os.path.basename(path)}  Delta {rec['Delta']:.12f}  off prediction {rec['Delta'] - pred:+.1e}  {rec['seconds']:.0f} s")
    return 0


def again(out, state, D, sol, M, J, a, off, mutate):
    M0, J0, a0, w0, _, _ = L.read(state)
    M, J, a = M or M0, J or J0, a or a0
    w, Y, Z = load(state, M, J, a)
    guess = (w * (1 + off), Y * (1 + off), Z * (1 + off))
    was, bar = 2 * math.pi / w0, 1e-9 if off and (M, J, a) == (M0, J0, a0) else 1e-6
    if mutate == "stay":
        got, sec = 2 * math.pi / guess[0], 0.0
    else:
        tag = f"{out}/checks/D{D}_M{M}_J{J}_a{a:g}_off{off:g}"
        os.makedirs(f"{tag}/states", exist_ok=True)
        path, rec = solve(tag, sol, D, M, J, a, guess)
        if path is None:
            print(f"FAIL: solution {sol} D {D}: no solve at M {M} J {J} a {a:g} off {off:g}, exit {rec['exit']}")
            return 1
        got, sec = rec["Delta"], rec["seconds"]
    ok = abs(got - was) < bar
    if not mutate:
        with open(f"{out}/checks.jsonl", "a", encoding="utf-8", newline="\n") as f:
            f.write(json.dumps(dict(solution=sol, D=D, M=M, J=J, a=a, off=off, Delta=f"{got:.12f}", from_M=M0, from_J=J0, from_a=a0, from_Delta=f"{was:.12f}",
                                    difference=got - was, bar=bar, ok=ok, seconds=sec, state=os.path.basename(state), utc=time.strftime("%Y-%m-%d %H:%M", time.gmtime()))) + "\n")
    print(("PASS" if ok else "FAIL") + f": solution {sol} D {D} M {M} J {J} a {a:g} off {off:g}: Delta {got:.12f}, from M {M0} J {J0} a {a0:g} {was:.12f}, "
          f"difference {got - was:+.1e} (bar {bar:g}), {sec:.0f} s")
    return 0 if ok else 1


LOW = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "s12_low.csv")
LOW_HEAD = "solution,D,Delta,M,J,a,start_moved_by,from_M,from_J,change,off_prediction,seconds"


def header(path):
    """M, J, a and the period from a state's head, plain or gzipped"""
    with (gzip.open(path + ".gz", "rt") if not os.path.exists(path) else open(path)) as f:
        M, J, a = f.readline().split(); w = f.readline().split()[0]
    return int(M), int(J), float(a), 2 * math.pi / float(w)


def low_rows(d):
    """one row per solve at D 25 and below: the walk's three at D 25, each single start of the log, and each check"""
    rows = []
    def add(D, delta, M, J, a, moved="", fm="", fj="", change="", off="", sec=""):
        rows.append((float(D), f"12,{D},{delta:.12f},{M},{J},{a:g},{moved},{fm},{fj},{change},{off},{sec}"))
    before = None
    for M, J in ((89, 1420), (97, 1420), (97, 1600)):
        _, _, a, delta = header(f"{d}/walk12/states/s12_D25_M{M}_J{J}_a0.036456.txt")
        add("25", delta, M, J, a, "", *((before[0], before[1], f"{delta - before[2]:+.1e}") if before else ("", "", "")))
        before = (M, J, delta)
    starts = {}
    with open(f"{d}/walk12.log", encoding="utf-8") as f:
        for line in f:
            m = re.match(r"solution 12 D (\S+): start (\S+)  Delta \S+  off prediction (\S+)  (\d+) s", line)
            if m and abs(float(m[3])) < 1e-3: starts[m[1]] = (m[2], m[3], m[4])
    for D, (name, off, sec) in starts.items():
        M, J, a, delta = header(f"{d}/walk12/states/{name}")
        add(D, delta, M, J, a, off=off, sec=sec)
    if os.path.exists(f"{d}/walk12/checks.jsonl"):
        with open(f"{d}/walk12/checks.jsonl", encoding="utf-8") as f:
            last = {(c["D"], c["M"], c["J"], c["a"], c["off"], c["from_M"], c["from_J"]): c for c in map(json.loads, f)}          # a rerun repeats a record
            for c in last.values():
                add(c["D"], float(c["Delta"]), c["M"], c["J"], c["a"], f"{c['off']:g}" if c["off"] else "", c["from_M"], c["from_J"],
                    f"{c['difference']:+.1e}", sec=f"{c['seconds']:.0f}")
    return [r for _, r in sorted(rows, key=lambda v: -v[0])]


def low(d, write, mutate):
    rows = [LOW_HEAD] + low_rows(d)
    if mutate == "shift":
        v = rows[1].split(","); v[2] = f"{float(v[2]) + 1e-6:.12f}"; rows[1] = ",".join(v)
    if write and not mutate:
        with open(LOW, "w", encoding="utf-8", newline="\n") as f: f.write("\n".join(rows) + "\n")
        print(f"{len(rows) - 1} rows in data/s12_low.csv")
        return 0
    with open(LOW, encoding="utf-8") as f: stored = f.read().split()
    bad = [(a, b) for a, b in zip(rows, stored) if a != b]
    ok = not bad and len(rows) == len(stored)
    print(("PASS" if ok else "FAIL") + f": {len(rows) - 1} rows made, {len(stored) - 1} stored, {len(bad)} differ")
    for a, b in bad[:3]: print(f"  made   {a}\n  stored {b}")
    return 0 if ok else 1


def known_case(walkdir, mutate):
    """solution 11 at D 30 from the stored states at D 31 to 34"""
    recs = {}
    with open(f"{walkdir}/walk.jsonl", encoding="utf-8") as f:
        for r in map(json.loads, f): recs[r["D"]] = r
    ref = recs["30"]
    near = {x_of(D): f"{walkdir}/states/{recs[D]['state']}" for D in ("31", "32", "33", "34")}
    D = "30.01" if mutate == "D" else "30"
    M, J, a = ref["M"], ref["J"], ref["a"]
    with tempfile.TemporaryDirectory() as t:
        os.makedirs(f"{t}/states")
        path, rec = solve(t, 11, D, M, J, a, predict(near, x_of(D), M, J, a))
        with open(f"{t}/solver.log", encoding="utf-8") as f: print(f.read())
    want = float(ref["Delta"])
    got = rec.get("Delta", float("nan"))
    ok = abs(got - want) < 1e-8
    print(("PASS" if ok else "FAIL") + f": solution 11 D {D} M {M} J {J} a {a:g}: Delta {got:.12f}, stored at D 30 {want:.12f}, difference {got - want:+.1e} (bar 1e-8), {NUM} on {THREADS} threads, {rec['seconds']:.0f} s")
    return 0 if ok else 1


if __name__ == "__main__":
    if os.name == "nt": ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x4000)        # below normal
    args = [v for v in sys.argv[1:] if not v.startswith("--")]
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if args[0] == "known":
        sys.exit(known_case(args[1], kw.get("mutate", "")))
    if args[0] == "pred":
        pts = [(x, d) for x, (_, d, _) in read_points(os.path.abspath(args[1]), int(kw.get("sol", 12))).items()]
        print(pred_delta(pts, x_of(args[2])))
        sys.exit(0)
    F64 = kw.get("f64", "1") != "0"
    if args[0] == "low":
        sys.exit(low(args[1], "write" in kw, kw.get("mutate", "")))
    if args[0] == "again":
        sys.exit(again(os.path.abspath(args[1]), os.path.abspath(args[2]), args[3], int(kw.get("sol", 12)), int(kw.get("M", 0)), int(kw.get("J", 0)),
                       float(kw.get("a", 0)), float(kw.get("off", 0)), kw.get("mutate", "")))
    if args[0] == "start":
        sys.exit(start_state(os.path.abspath(args[1]), int(kw.get("sol", 12)), args[2], os.path.abspath(kw["inf"]), int(kw.get("M", 97)), int(kw.get("J", 1420)),
                             float(kw.get("a-scale", 0.93)), [v for v in kw.get("seed", "").split(",") if v], "guess" in kw, int(kw.get("cut", 0))))
    if args[0] == "grid":
        sys.exit(grid(os.path.abspath(args[1]), args[2], args[3], args[4], int(kw.get("cone", 0))))
    if args[0] == "refused":
        sys.exit(refused(args[1], args[2], kw.get("mutate", "")))
    if args[0] == "revar":
        sys.exit(revar_check(kw.get("mutate", "")))
    if args[0] == "walk":
        TOL = kw.get("tol", TOL)
        here = os.path.dirname(os.path.abspath(__file__))
        with open(f"{here}/data/s12_forecast.csv", encoding="utf-8") as f: law = {r.split(",")[0]: float(r.split(",")[1]) for r in f.read().split()[1:]}
        seeds = [s for s in kw.get("seed", "").split(",") if s]
        sys.exit(walk(os.path.abspath(args[1]), int(kw.get("sol", 12)), args[2].split(","), os.path.abspath(kw["inf"]), int(kw.get("M", 57)),
                      int(kw.get("J", 160)), int(kw.get("dJ", 40)), int(kw.get("Jmax", 2600)), float(kw.get("a-scale", 0.93)), seeds, law, "no-a" not in kw))
    sys.exit(__doc__)
