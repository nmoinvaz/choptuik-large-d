#!/usr/bin/env python3
"""A second choice of the higher harmonics behind the misfit map (miss_map.py), D = infinity.  notes/MISS_BRANCH.md.

EXE is the solver of ladder/ (cargo build --release --locked).  STATES holds n1.txt .. n9.txt (second raw-data repository,
I1326-dseries-dh610/states).  At a fixed frequency and strength A of the center's first harmonic, the unknowns are the
center's harmonics 3..M and the conditions are harmonics 3..M of Y_(J+1); the first harmonic of Y_(J+1) is the misfit g.

  miss_branch.py repro STATES EXE [--mutate=conj]           three columns of data/miss_map.csv again
  miss_branch.py acheck STATES EXE OUT.csv [--mutate=dead]  A moves the field; a second code gives the same g
  miss_branch.py line STATES EXE OUT.csv [--size=1.8] [--x=2:5.5:0.05] [--J=44] [--M=13] [--top=5] [--procs=4]
  miss_branch.py fit LINE.csv [...] [--mutate=oneway]       turning and backward-turning parts of g along a line
  miss_branch.py compare BASE.csv LINE.csv [...]            g of one line over g of another
  miss_branch.py build WORK                                 the solver with a planted second root, in WORK

The data:

  miss_branch.py acheck STATES EXE data/miss_branch_a.csv
  miss_branch.py line STATES EXE data/miss_line_J30.csv --J=30
  miss_branch.py line STATES EXE data/miss_line_J44.csv
  miss_branch.py line STATES EXE data/miss_line_J60.csv --J=60
  miss_branch.py line STATES EXE data/miss_line_M17.csv --M=17
  miss_branch.py line STATES EXE data/miss_line_high.csv --x=8:12:0.05 --top=9          (J 44: truncated above 8)
  miss_branch.py line STATES EXE data/miss_line_high_J60.csv --x=8:12:0.05 --top=9 --J=60
  miss_branch.py line STATES EXE data/miss_line_high_J76.csv --x=8:12:0.05 --top=9 --J=76
  miss_branch.py line STATES EXE data/miss_line_high_J90.csv --x=8:12:0.05 --top=9 --J=90
"""

import csv
import multiprocessing
import os
import subprocess
import sys
import tempfile

import gmpy2
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "proof"))
import miss_map as m  # noqa: E402  (reads the options and empties sys.argv)

OPT, ARGS = m.OPT, m.ARGS
c, tail, fsolve = m.c, m.tail, m.fsolve
MUTATE = OPT.get("mutate")


def solve(exe, M, J, a, w, Y, Z, num=("dd", "fixed"), wait=120, plant=None):
    """the held solve from the start Y, Z: (Y, Z, g) or None"""
    with tempfile.TemporaryDirectory() as d:
        c.write(f"{d}/p.in", M, J, a, w, Y, Z)
        for n in num:
            args = [exe, f"{d}/p.in", f"{d}/p.out", "0", "1", "1", "30", "1e-10"]
            env = dict(os.environ, LADDER_NUM=n, **({"LADDER_PLANT": plant} if plant else {}))
            try:
                t = subprocess.run(args, capture_output=True, text=True, env=env, timeout=wait)
            except subprocess.TimeoutExpired:
                continue
            if not t.returncode:
                out = c.read(f"{d}/p.out")
                g = [line.split()[1:] for line in t.stdout.splitlines() if line.startswith("g ")][-1]
                return out[4], out[5], complex(float(g[0]), float(g[1]))
    return None


def walk(q, exe, x, rs):
    """the root that miss_map.column holds, at the ln sizes rs, walked outward from 0"""
    P = [q[n][2][0] for n in q]
    turn = np.interp(x, list(q), P) + 2 * (min(x - 1, 0) + max(x - m.TOP, 0))
    size, ratio = (np.interp(x, list(q), v) for v in ([q[n][2][1] for n in q], [q[n][3] for n in q]))
    near = min(q, key=lambda n: abs(n - x))
    _, _, a, _, Y, Z = q[near][4]
    z = np.array(q[near][:2])
    b = m.scale(z[1])
    Y, Z = (c.fit(c.revar(c.extend(F, m.J), a, b, m.J), m.M, m.J) for F in (Y, Z))
    for r in rs:
        z = fsolve(lambda z: tail.conditions(*z) - [turn, size + r], z)
        k, w = map(float, z)
        A = np.sqrt(ratio * c.law.power(k)) * w
        Y, Z = (c.fit(c.revar(F, b, m.scale(w), m.J), m.M, m.J) for F in (Y, Z))
        b = m.scale(w)
        out = solve(exe, m.M, m.J, b, w, Y * (A / abs(Y[0, 0])), Z)
        if out is None:
            return
        Y, Z, g = out
        yield r, w, A, b, Y, Z, g


def ladder_to(r):
    """0 to r in steps of 0.1, the map's own"""
    return [float(np.sign(r)) * 0.1 * i for i in range(int(round(abs(r) / 0.1)) + 1)]


def row(x, r, w, A, g):
    return [f"{x:.6f}", f"{r:.6f}", f"{w:.8f}", f"{A:.8f}", f"{g.real:.6e}", f"{g.imag:.6e}"]


def write(path, head, rows):
    with open(path, "w", newline="") as f:
        o = csv.writer(f, lineterminator="\n")
        o.writerow(head)
        o.writerows(rows)


def recur(y0, a, w, M, J, bits=212):
    """Y_(J+1), harmonics 1, 3, .. M, of the center series that starts from Y_0 = y0.  Its own code, sharing none of ladder/."""
    with gmpy2.context(gmpy2.get_context(), precision=bits):
        a, w = gmpy2.mpfr(a), gmpy2.mpfr(w)
        odd = [s * n for n in range(1, M + 1, 2) for s in (1, -1)]
        even = range(-(M + 1), M + 2, 2)

        def times(p, q, out):
            for i, x in p.items():
                for j, y in q.items():
                    if i + j in out:
                        out[i + j] += x * y

        def empty(keys):
            return {n: gmpy2.mpc(0) for n in keys}

        first = {n: gmpy2.mpc(v) for n, v in zip(range(1, M + 1, 2), y0)}
        first.update({-n: v.conjugate() for n, v in list(first.items())})
        Y, Z, B, E = [first], [], [], []
        C = [{n: gmpy2.mpc(1 if n == 0 else 0) for n in even}]
        for k in range(J + 1):
            cz = empty(odd)
            for i in range(1, k + 1):
                times(C[i], Z[k - i], cz)
            Z.append({n: gmpy2.mpc(1 + 2 * k, n * w) * Y[k][n] - (2 * (k - 1) * Y[k - 1][n] if k else 0) - cz[n] for n in odd})
            e = empty(even)
            for i in range(k + 1):
                times(Y[i], Y[k - i], e)
            E.append({n: v / 2 for n, v in e.items()})
            ce = empty(even)
            for i in range(k + 1):
                times(C[i], E[k - i], ce)
            C.append({n: (a / 2 * ce[n] + 2 * k * C[k][n] - ((k - 1) * C[k - 1][n] if k > 1 else 0)) / (k + 1) for n in even})
            cb = empty(odd)
            for i in range(1, k + 1):
                times(C[i], B[k - i], cb)
            B.append({n: gmpy2.mpc(2 + 2 * k, n * w) * Z[k][n] - (2 * (k - 1) * Z[k - 1][n] if k else 0) - cb[n] for n in odd})
            ey = empty(odd)
            for i in range(k + 1):
                times(E[i], Y[k - i], ey)
            Y.append({n: (a * (B[k][n] - ey[n]) / 2 + 2 * k * Y[k][n] - ((k - 1) * Y[k - 1][n] if k > 1 else 0)) / (k + 1) for n in odd})
        return [Y[J + 1][n] for n in range(1, M + 1, 2)]


def conditions(y0, a, w, M, J, bits):
    """the real conditions at the center's harmonics y0, and the misfit"""
    out = recur(y0, a, w, M, J, bits)
    return [p for v in out[1:] for p in (v.real, v.imag)], out[0]


def moved(y0, j, d):
    """y0 with its real unknown j (re, im of harmonics 3, 5, ..) moved by d"""
    y = list(y0)
    y[1 + j // 2] = y[1 + j // 2] + (gmpy2.mpc(0, d) if j % 2 else gmpy2.mpc(d, 0))
    return y


def jacobian(y0, a, w, M, J, bits, f):
    """d conditions / d unknowns by differences, as an mpmath matrix"""
    import mpmath

    mpmath.mp.prec = bits
    d = gmpy2.mpfr(2) ** (-bits * 3 // 4)
    cols = [[(x - y) / d for x, y in zip(conditions(moved(y0, j, d), a, w, M, J, bits)[0], f)] for j in range(M - 1)]
    return mpmath.matrix([[mpmath.mpf(str(cols[j][i])) for j in range(M - 1)] for i in range(M - 1)])


def polish(y0, a, w, M, J, bits=212, steps=8):
    """Newton in the 12 center unknowns with recur(): (y0, g, largest last step)"""
    import mpmath

    with gmpy2.context(gmpy2.get_context(), precision=bits):
        y = [gmpy2.mpc(v) for v in y0]
        for _ in range(steps):
            f, g = conditions(y, a, w, M, J, bits)
            d = mpmath.lu_solve(jacobian(y, a, w, M, J, bits, f), mpmath.matrix([mpmath.mpf(str(x)) for x in f]))
            for j in range(M - 1):
                y = moved(y, j, -gmpy2.mpfr(mpmath.nstr(d[j], 60)))
            size = max(abs(float(x)) for x in d)
            if size < 1e-25 or size > 1e3:
                break
        g = conditions(y, a, w, M, J, bits)[1]
        return [complex(v) for v in y], complex(g), size


def repro(states, exe):
    """columns 0.5, 3.0, 5.5 of the map.  3.0 and 5.5 must come out in every digit.  In 0.5 fsolve leaves the axis root 4e-8
    off the stored omega, so g is also solved at the stored omega and A, whose 8 decimals move its 7th digit."""
    q = m.known(states)
    old = {(r["number"], r["ln_size"]): list(r.values()) for r in csv.DictReader(open(f"{HERE}/data/miss_map.csv"))}
    wrong = 0
    for x in (0.5, 3.0, 5.5):
        equal, worst, seen = 0, 0.0, set()
        for way in (1, -1):
            for r, w, A, b, Y, Z, g in walk(q, exe, x, ladder_to(way * m.WIDE)):
                o = old[(f"{x:.6f}", f"{r + 0.0:.6f}")]
                if o[1] in seen:
                    continue
                seen.add(o[1])
                g = g.conjugate() if MUTATE == "conj" else g
                if row(x, r, w, A, g) == o:
                    equal += 1
                    continue
                w0, A0, g0 = float(o[2]), float(o[3]), complex(float(o[4]), float(o[5]))
                b0 = m.scale(w0)
                Y0, Z0 = (c.fit(c.revar(F, b, b0, m.J), m.M, m.J) for F in (Y, Z))
                out = solve(exe, m.M, m.J, b0, w0, Y0 * (A0 / abs(Y0[0, 0])), Z0)
                h = complex("nan") if out is None else out[2].conjugate() if MUTATE == "conj" else out[2]
                worst = max(worst, abs(h - g0) / abs(g0))
        print(f"column {x}: {len(seen)} rows, {equal} equal in every digit, the rest within {worst:.1e} in g at the stored omega, A")
        wrong += len(seen) != 49 or not worst < 1e-6 or (x != 0.5 and equal != 49)
    print("ok" if not wrong else f"FAIL: {wrong} columns")
    return int(bool(wrong))


def acheck(states, exe, path):
    """in the column at number 3, and at its middle with A moved by 1 percent at fixed omega"""
    q = m.known(states)
    rows, kept = [], {}
    for way in (1, -1):
        for r, w, A, b, Y, Z, g in walk(q, exe, 3.0, ladder_to(way * 2.4)):
            kept[round(r, 1)] = (w, A, b, Y, Z, g)
    for r, (w, A, b, Y, Z, g) in sorted(kept.items()):
        if round(r, 1) not in (-2.4, -1.2, 0.0, 1.2, 2.4):
            continue
        for f in (0.99, 1.0, 1.01):
            start = Y.copy()
            start[:, 0] *= 1.0 if MUTATE == "dead" else f
            out = solve(exe, m.M, m.J, b, w, start, Z)
            if out is None:
                rows.append([3.0, r, f, w, A * f, "", "", "", "", ""])
                continue
            Y1, _, g1 = out
            rows.append([3.0, r, f, w, A * f, f"{Y1[0, 0].real:.12f}", f"{abs(Y1[0, 1]):.10e}", f"{abs(Y1[0, 2]):.10e}", f"{g1.real:.10e}", f"{g1.imag:.10e}"])
    write(path, ["number", "ln_size", "A_factor", "omega", "A_asked", "Y0_1", "abs_Y0_3", "abs_Y0_5", "g_re", "g_im"], rows)
    bad = 0
    for i in range(0, len(rows), 3):
        three = rows[i : i + 3]
        held = all(abs(float(v[5]) - v[4]) < 1e-7 * v[4] for v in three if v[5])
        h3 = [float(v[6]) for v in three]
        change = abs(h3[2] - h3[0]) / h3[1]
        bad += not (held and change > 1e-3)
        print(f"ln size {three[0][1]:+.1f}: A held {held}, harmonic 3 moves {change:.2e} of itself over A -1% to +1%")
    w, A, b, Y, _, g = kept[0.0]
    y, g2, last = polish(Y[0], b, w, m.M, m.J)
    off = abs(g2 - g) / abs(g)
    print(f"second code at ln size 0: g = {g2:.12f}, solver {g:.12f}, relative difference {off:.1e}, last step {last:.1e}")
    bad += not off < 1e-8
    print("ok" if not bad else "FAIL")
    return int(bool(bad))


# the planted second root: R' = R - s R(U2), s = <h - h1, h2 - h1> / |h2 - h1|^2 in the center's harmonics 3 .. M
PATCH = {
    "ladder.rs": [
        ("pub struct Tables<N: Num> {\n", "pub struct Plant<T> {\n    pub q1: Vec<Vec<T>>,\n    pub q2: Vec<Vec<T>>,\n    pub grad: Vec<T>,\n    pub h1: Vec<T>,\n}\n\npub struct Tables<N: Num> {\n    pub plant: Option<Plant<N::T>>,\n"),
        ("        let mut t = Tables {\n", "        let mut t = Tables {\n            plant: None,\n"),
        ("    dw: N::T,\n    dr: N::T,\n}", "    dw: N::T,\n    dr: N::T,\n    ds: N::T,\n}"),
        ("            dr: N::T::ZERO,\n        }", "            dr: N::T::ZERO,\n            ds: N::T::ZERO,\n        }"),
        ("        q[j] = q[j] + r.dr * r1[k][j];\n", "        q[j] = q[j] + r.dr * r1[k][j];\n        if let Some(p) = &t.plant {\n            q[j] = q[j] + r.ds * p.q1[k][j];\n        }\n"),
        ("        q[j] = q[j] + r.dr * r2[k][j];\n", "        q[j] = q[j] + r.dr * r2[k][j];\n        if let Some(p) = &t.plant {\n            q[j] = q[j] + r.ds * p.q2[k][j];\n        }\n"),
        ("        r.dr = N::T::ZERO;\n", "        r.dr = N::T::ZERO;\n        r.ds = N::T::ZERO;\n        if p < m {\n            if let Some(plant) = &t.plant {\n                r.ds = N::T::ZERO - plant.grad[p + o];\n            }\n        }\n"),
        ("        mix!(dw);\n    }\n", "        mix!(dw);\n    }\n    mix!(ds);\n"),
    ],
    "main.rs": [
        ("use ladder::ladder::{newton_step, top_of, values, Fault, Problem, Run, Step, Tables};", "use ladder::ladder::{newton_step, top_of, values, Fault, Plant, Problem, Run, Step, Tables};"),
        ("""    let Some(tables) = Tables::<N>::new(&problem, fault) else {
        println!("bad n");
        return Some(2);
    };""", """    let Some(mut tables) = Tables::<N>::new(&problem, fault) else {
        println!("bad n");
        return Some(2);
    };
    if let Ok(path) = std::env::var("LADDER_PLANT") {
        tables.plant = Some(planted::<N>(&tables, &path, n));
    }"""),
        ("        let (mut r1, mut r2) = values(&tables, &mut v, w);\n", "        let (mut r1, mut r2) = values(&tables, &mut v, w);\n        force(&tables, &y[0], &mut r1, &mut r2);\n"),
        ("        let (r1, r2) = values(&tables, &mut v, w);\n        let res = residual::<N>", "        let (mut r1, mut r2) = values(&tables, &mut v, w);\n        force(&tables, &y[0], &mut r1, &mut r2);\n        let res = residual::<N>"),
        ("/// the exit code, or None when a number passed the largest size of the type\n", """fn planted<N: Num>(t: &Tables<N>, path: &str, n: usize) -> Plant<N::T> {
    let input = std::fs::read_to_string(path).expect("no plant file");
    let mut words = input.split_ascii_whitespace().skip(3);
    let mut read = || N::narrow(N::parse(words.next().expect("short plant file")).expect("number"));
    let w = read();
    let mut y = vec![vec![N::T::ZERO; n]; t.j + 3];
    let mut z = y.clone();
    for k in 0..=t.j {
        for x in y[k].iter_mut().chain(z[k].iter_mut()) {
            *x = read();
        }
    }
    let h1: Vec<N::T> = (2..n).map(|_| read()).collect();
    let d: Vec<N::T> = (2..n).map(|i| y[0][i] - h1[i - 2]).collect();
    let mut size = N::widen(N::T::ZERO);
    for &x in &d {
        size = size + N::widen(x) * N::widen(x);
    }
    let mut grad = vec![N::T::ZERO; 2];
    grad.extend(d.iter().map(|&x| N::narrow(N::widen(x) / size)));
    let mut v = Run::of(t, &y, &z);
    let (q1, q2) = values(t, &mut v, w);
    Plant { q1, q2, grad, h1 }
}

fn force<N: Num>(t: &Tables<N>, h: &[N::T], r1: &mut [Vec<N::T>], r2: &mut [Vec<N::T>]) {
    let Some(p) = &t.plant else { return };
    let mut s = N::T::ZERO;
    for i in 2..h.len() {
        s = s + p.grad[i] * (h[i] - p.h1[i - 2]);
    }
    for (r, q) in r1.iter_mut().zip(&p.q1).chain(r2.iter_mut().zip(&p.q2)) {
        for (r, &q) in r.iter_mut().zip(q) {
            *r = *r - s * q;
        }
    }
}

/// the exit code, or None when a number passed the largest size of the type
"""),
    ],
}


def build(work):
    """a copy of ladder/ with the planted term, built in WORK: WORK/target/release/ladder"""
    copy = os.path.join(work, "ladder_planted")
    os.makedirs(os.path.join(copy, "src"), exist_ok=True)
    source = os.path.join(HERE, "ladder")
    for name in ["Cargo.toml", "Cargo.lock"] + [f"src/{f}" for f in os.listdir(f"{source}/src") if f.endswith(".rs")]:
        text = open(f"{source}/{name}").read()
        for old, new in PATCH.get(os.path.basename(name), []):
            assert text.count(old) == 1, f"{name}: {old!r} occurs {text.count(old)} times"
            text = text.replace(old, new)
        open(f"{copy}/{name}", "w").write(text)
    env = dict(os.environ, RUSTFLAGS="-C target-cpu=native", CARGO_TARGET_DIR=os.path.join(work, "target"))
    return subprocess.run(["cargo", "build", "--release", "--locked", "-j", "4"], cwd=copy, env=env).returncode


def column(job):
    states, exe, x, size = job
    got = list(walk(m.known(states), exe, x, ladder_to(size)))
    if len(got) < len(ladder_to(size)):
        return [x, size, "", "", "nan", "nan"]
    r, w, A, _, _, _, g = got[-1]
    return row(x, r, w, A, g)


def line(states, exe, path):
    lo, hi, step = map(float, OPT.get("x", "2:5.5:0.05").split(":"))
    size = float(OPT.get("size", 1.8))
    jobs = [(states, exe, round(lo + step * i, 6), size) for i in range(int(round((hi - lo) / step)) + 1)]
    with multiprocessing.get_context("fork").Pool(int(OPT.get("procs", 4))) as pool:
        rows = pool.map(column, jobs)
    write(path, ["number", "ln_size", "omega", "A", "g_re", "g_im"], rows)
    failed = [float(r[0]) for r in rows if r[4] == "nan"]
    print(f"{path}: {len(rows)} points, {len(failed)} not reached {failed[:10]}")
    return 0


def three_parts(n, g, degree=2):
    """g / E(n) = sum over h = -1, 0, 1 of (c0 + c1 n + c2 n^2) exp(2 pi i h n), with E = exp(polynomial of that degree
    fitted to ln |g|), which takes out the fall of g over four powers of ten.  The coefficients, and the rms left over.
    h = +1 is the turning part: arg g rises with the number."""
    import la

    mid = n - n.mean()
    flat = g / np.exp(np.polyval(la.polyfit(mid, np.log(abs(g)), degree), mid))
    turns = (1, 0) if MUTATE == "oneway" else (1, 0, -1)
    X = np.array([mid**p * np.exp(2j * np.pi * h * n) for h in turns for p in range(3)]).T
    design = np.block([[X.real, -X.imag], [X.imag, X.real]])
    s = la.lstsq(design, np.concatenate([flat.real, flat.imag]), cov=False).x
    coef = (s[: X.shape[1]] + 1j * s[X.shape[1] :]).reshape(len(turns), 3)
    left = np.sqrt(np.mean(abs(X @ coef.ravel() - flat) ** 2) / np.mean(abs(flat) ** 2))
    return {h: coef[i] for i, h in enumerate(turns)}, float(left)


def back_over_turn(coef, n, mid):
    size = [abs(sum(coef[h][p] * (n - mid) ** p for p in range(3))) if h in coef else 0.0 for h in (1, -1)]
    return size[1] / size[0]


def planted_fit():
    n = np.linspace(2, 5.5, 71)
    size = 3 - 0.2 * n + 0.05 * n * n
    made = (size * np.exp(2j * np.pi * n) + 0.4j * size * np.exp(-2j * np.pi * n) + (1 - 0.5j)) * np.exp(16 - 2.7 * n)
    parts, left = three_parts(n, made)
    got = back_over_turn(parts, 3.0, n.mean())
    print(f"planted backward/turning 0.4 under a falling envelope: fitted {got:.4f}, left over {left:.1e}")
    return abs(got - 0.4) < 0.01


def fit(*paths):
    if not planted_fit():
        print("FAIL: the fit does not recover its planted ratio")
        return 1
    for path in paths:
        rows = [r for r in csv.DictReader(open(path)) if r["g_re"] != "nan"]
        n = np.array([float(r["number"]) for r in rows])
        g = np.array([complex(float(r["g_re"]), float(r["g_im"])) for r in rows])
        fits = [three_parts(n, g, d) for d in (1, 2, 3)]
        marks = [v for v in (2, 3, 4, 5, 5.5, 8, 9, 10, 11, 12) if n[0] <= v <= n[-1]]
        print(f"{os.path.basename(path)}: left over {100 * fits[1][1]:.1f}% (envelope degree 1, 3: {100 * fits[0][1]:.1f}%, {100 * fits[2][1]:.1f}%)")
        for v in marks:
            r = [back_over_turn(f[0], v, n.mean()) for f in fits]
            print(f"  number {v:>4}: backward/turning {r[1]:.4f}, over envelope degrees 1 to 3: {min(r):.4f} to {max(r):.4f}")
    return 0


def compare(base, *paths):
    """g of each line against the first, point by point: how far the ratio g / g_base is from a constant, and from a smooth one"""

    def load(path):
        return {r["number"]: complex(float(r["g_re"]), float(r["g_im"])) for r in csv.DictReader(open(path)) if r["g_re"] != "nan"}

    b = load(base)
    for path in paths:
        o = load(path)
        q = np.array([o[k] / b[k] for k in b if k in o])
        print(f"{os.path.basename(path)} / {os.path.basename(base)}: |ratio - 1| at most {max(abs(q - 1)):.2e}, |ratio| {min(abs(q)):.3e} to {max(abs(q)):.3e}, phase {min(np.angle(q)):.3f} to {max(np.angle(q)):.3f}")
    return 0


if __name__ == "__main__":
    sys.exit(dict(repro=repro, acheck=acheck, line=line, fit=fit, compare=compare, build=build)[ARGS[0]](*ARGS[1:]))
