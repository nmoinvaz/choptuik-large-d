#!/usr/bin/env python3
"""A second choice of the higher harmonics behind the misfit map (miss_map.py), D = infinity.  notes/MISS_BRANCH.md.

EXE is the solver of ladder/ (cargo build --release --locked).  STATES holds n1.txt .. n9.txt (second raw-data repository,
I1326-dseries-dh610/states).  At a fixed frequency and strength A of the center's first harmonic, the unknowns are the
center's harmonics 3..M and the conditions are harmonics 3..M of Y_(J+1); the first harmonic of Y_(J+1) is the misfit g.

  miss_branch.py repro STATES EXE [--mutate=conj]           three columns of data/miss_map.csv again
  miss_branch.py acheck STATES EXE OUT.csv [--mutate=dead]  A moves the field; a second code gives the same g
  miss_branch.py pick OUT DIR [DIR]                          states n1 .. n22 for the higher lines
  miss_branch.py scan STATES EXE OUT.csv ROOTS.csv [--mutate=shift]    many starts at 30 points of the map
  miss_branch.py bound STATES EXE OUT.csv [--points=x:r,..] [--bits=212] [--mutate=far]    how far a contraction reaches
  miss_branch.py zeros STATES EXE OUT.csv [--mutate=short]   zeros of g near solutions 8, 9, 10, and its winding round them
  miss_branch.py line STATES EXE OUT.csv [--size=1.8,..] [--x=2:5.5:0.05] [--J=44] [--M=13] [--top=5] [--procs=4]
  miss_branch.py fit LINE.csv [...] [--mutate=oneway]       turning and backward-turning parts of g along a line
  miss_branch.py compare BASE.csv LINE.csv [...]            g of one line over g of another
  miss_branch.py build WORK                                 the solver with a planted second root, in WORK
  miss_branch.py plant STATES EXE PLANTED OUT.csv [--mutate=noplant]   is the planted second root found

The data:

  miss_branch.py acheck STATES EXE data/miss_branch_a.csv
  miss_branch.py plant STATES EXE WORK/target/release/ladder data/miss_branch_planted.csv
  miss_branch.py scan STATES EXE data/miss_branch.csv data/miss_branch_roots.csv
  miss_branch.py bound STATES EXE data/miss_branch_bound.csv --points=3.5:1.2,0.5:-2.4,5.5:2.4,0.5:2.4,5.5:-2.4,3.5:0
  miss_branch.py bound STATES EXE data/miss_branch_bound_bits.csv --points=5.5:-2.4,5.5:2.4 --bits=320
  miss_branch.py line STATES EXE data/miss_line_J30.csv --J=30
  miss_branch.py line STATES EXE data/miss_line_J44.csv
  miss_branch.py line STATES EXE data/miss_line_J60.csv --J=60
  miss_branch.py line STATES EXE data/miss_line_M17.csv --M=17
  miss_branch.py line STATES EXE data/miss_line_high.csv --x=8:12:0.05 --top=9          (J 44: truncated above 8)
  miss_branch.py line STATES EXE data/miss_line_high_J60.csv --x=8:12:0.05 --top=9 --J=60
  miss_branch.py line STATES EXE data/miss_line_high_J76.csv --x=8:12:0.05 --top=9 --J=76
  miss_branch.py line STATES EXE data/miss_line_high_J90.csv --x=8:12:0.05 --top=9 --J=90

The higher lines start from states up to 22: LAW holds the unpacked law_states.tar.xz (I1326-law-mm5) and states/n18_24.tar.xz
(I1326-law2-mm5) of the first raw-data repository.

  miss_branch.py pick PICKED LAW
  miss_branch.py line PICKED EXE data/miss_line_paper_J100.csv --x=7.5:10.5:0.05 --size=0,-0.3,0.3 --J=100 --top=22
  miss_branch.py line PICKED EXE data/miss_line_paper_J140.csv --x=7.5:10.5:0.05 --size=0,-0.3,0.3 --J=140 --top=22
  miss_branch.py line PICKED EXE data/miss_line_paper_M17.csv --x=7.5:10.5:0.05 --size=0,-0.3,0.3 --J=100 --M=17 --top=22
  miss_branch.py zeros PICKED EXE data/miss_zeros_J100_M13.csv --J=100 --top=22
  miss_branch.py zeros PICKED EXE data/miss_zeros_J140_M13.csv --J=140 --top=22
  miss_branch.py zeros PICKED EXE data/miss_zeros_J100_M17.csv --J=100 --M=17 --top=22
  miss_branch.py zeros PICKED EXE data/miss_zeros_J100_M21.csv --J=100 --M=21 --top=22
  miss_branch.py line PICKED EXE data/miss_line_late_J120.csv --x=8:11.5:0.05 --size=1.8 --J=120 --top=22
  miss_branch.py line PICKED EXE data/miss_line_late_J150.csv --x=8:11.5:0.05 --size=1.8 --J=150 --top=22
  miss_branch.py line PICKED EXE data/miss_line_late_J120_M21.csv --x=8:11.5:0.05 --size=1.8 --J=120 --M=21 --top=22
  miss_branch.py center PICKED EXE data/miss_line_center.csv --J=120 --top=22
  miss_branch.py line PICKED EXE data/miss_line_n13_J100.csv --x=13:15.5:0.05 --J=100 --top=22
  miss_branch.py line PICKED EXE data/miss_line_n13_J130.csv --x=13:15.5:0.05 --J=130 --top=22
  miss_branch.py line PICKED EXE data/miss_line_n13_J170.csv --x=13:15.5:0.05 --J=170 --top=22
  miss_branch.py line PICKED EXE data/miss_line_n13_J220.csv --x=13:15.5:0.05 --J=220 --top=22
  miss_branch.py line PICKED EXE data/miss_line_n18_J100.csv --x=18:20.5:0.05 --J=100 --top=22
  miss_branch.py line PICKED EXE data/miss_line_n18_J130.csv --x=18:20.5:0.05 --J=130 --top=22
  miss_branch.py line PICKED EXE data/miss_line_n18_J170.csv --x=18:20.5:0.05 --J=170 --top=22
  miss_branch.py line PICKED EXE data/miss_line_n18_J220.csv --x=18:20.5:0.05 --J=220 --top=22
"""

import csv
import multiprocessing
import os
import re
import shutil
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


def pick(out, *roots):
    """states n1 .. n22 for the higher lines, from the unpacked archives of I1326-law-mm5 (law_states.tar.xz) and
    I1326-law2-mm5 (states/n18_24.tar.xz): for each number the file closest to the stored omega, the most harmonics among
    equals.  Numbers 12 to 17 are within 1e-4 of it, the others within 1e-7: starts and interpolation knots."""
    omega = {int(r["solution"]): float(r["omega"]) for r in csv.DictReader(open(f"{HERE}/data/ladder_law_states.csv"))}
    found = {}
    for root in roots:
        for folder, _, names in os.walk(root):
            for name in names:
                mark = re.fullmatch(r"n(\d+)(_M\d+|_Jup)?\.txt", name)
                if not mark or int(mark[1]) > 22:
                    continue
                n, path = int(mark[1]), os.path.join(folder, name)
                with open(path) as f:
                    M, J = f.readline().split()[:2]
                    w = float(f.readline())
                off = max(abs(w - omega[n]), 1e-9)
                if off < 1e-4:
                    found.setdefault(n, []).append((-off, int(M), int(J), path))
    os.makedirs(out, exist_ok=True)
    for n in sorted(found):
        off, M, J, path = max(found[n])
        shutil.copyfile(path, f"{out}/n{n}.txt")
        print(f"n{n}: M {M} J {J}, omega off {-off:.0e}, {os.path.relpath(path, os.path.dirname(roots[0]))}")
    missing = sorted(set(range(1, 23)) - set(found))
    print("missing", missing)
    return int(bool(missing))


def column(job):
    states, exe, x, size = job
    got = list(walk(m.known(states), exe, x, ladder_to(size)))
    if len(got) < len(ladder_to(size)):
        return [x, size, "", "", "nan", "nan"]
    r, w, A, _, _, _, g = got[-1]
    return row(x, r, w, A, g)


def line(states, exe, path):
    lo, hi, step = map(float, OPT.get("x", "2:5.5:0.05").split(":"))
    sizes = [float(v) for v in OPT.get("size", "1.8").split(",")]
    jobs = [(states, exe, round(lo + step * i, 6), size) for size in sizes for i in range(int(round((hi - lo) / step)) + 1)]
    with multiprocessing.get_context("fork").Pool(int(OPT.get("procs", 4))) as pool:
        rows = pool.map(column, jobs)
    write(path, ["number", "ln_size", "omega", "A", "g_re", "g_im"], rows)
    failed = [float(r[0]) for r in rows if r[4] == "nan"]
    print(f"{path}: {len(rows)} points, {len(failed)} not reached {failed[:10]}")
    return 0


# the zeros of the misfit in a strip of the map
def misfit(job):
    states, exe, x, r = job
    return held_point(m.known(states), exe, x, r)[-1]


def zeros(states, exe, out):
    """the zeros of g near solutions 8, 9, 10, and the winding of g round 7.5 <= number <= 10.5, |ln size| <= 0.3"""
    lo, hi, wide, h = 7.5, 10.5, 0.3, 1e-4
    end = 9.5 if MUTATE == "short" else hi
    ns = np.linspace(lo, end, int(round((end - lo) / 0.025)) + 1)
    ls = np.linspace(-wide, wide, 25)
    loop = [(x, -wide) for x in ns] + [(ns[-1], r) for r in ls[1:]] + [(x, wide) for x in ns[::-1][1:]] + [(lo, r) for r in ls[::-1][1:]]
    with multiprocessing.get_context("fork").Pool(int(OPT.get("procs", 4))) as pool:
        on_loop = lambda pts: pool.map(misfit, [(states, exe, round(float(x), 6), round(float(r), 6)) for x, r in pts])
        edge = on_loop(loop)
        coarse = len(loop)
        for _ in range(6):  # a phase step that is only coarse shrinks when halved, a jump does not
            step = np.angle(np.array(edge[1:]) / np.array(edge[:-1]))
            bad = np.flatnonzero(abs(step) >= 2)
            if not len(bad):
                break
            mids = [tuple((np.array(loop[i], float) + np.array(loop[i + 1], float)) / 2) for i in bad]
            for i, x, g in list(zip(bad, mids, on_loop(mids)))[::-1]:
                loop.insert(i + 1, x)
                edge.insert(i + 1, g)
    edge = np.array(edge)
    step = np.angle(edge[1:] / edge[:-1])
    print(f"J {m.J} M {m.M}: {len(loop) - coarse} points added to the loop's {coarse - 1} steps", flush=True)
    winding = step.sum() / (2 * np.pi)
    found, rows = [], []
    for k in (8, 9, 10):
        z = np.array([k, 0.0])
        for it in range(12):
            g0, gn, gl = (misfit((states, exe, z[0] + dn, z[1] + dl)) for dn, dl in ((0, 0), (h, 0), (0, h)))
            D = np.array([[(gn - g0).real, (gl - g0).real], [(gn - g0).imag, (gl - g0).imag]]) / h
            move = np.linalg.solve(D, [g0.real, g0.imag])
            z = z - np.clip(move, -0.2, 0.2)
            if max(abs(move)) < 1e-8:
                break
        found.append(max(abs(move)) < 1e-8 and abs(z[0] - k) < 0.3 and abs(z[1]) < wide)
        rows.append([m.J, m.M, k, f"{z[0]:.6f}", f"{z[1]:.6f}", f"{max(abs(move)):.1e}", int(np.sign(np.linalg.det(D))), f"{winding:.4f}", f"{abs(step).max():.3f}"])
        print(f"J {m.J} M {m.M}: zero from {k}: number {z[0]:.6f} ln size {z[1]:.6f}, last move {max(abs(move)):.1e}, sense {int(np.sign(np.linalg.det(D)))}", flush=True)
    write(out, ["J", "M", "start", "number", "ln_size", "last_move", "sense", "winding", "largest_phase_step"], rows)
    ok = all(found) and abs(winding - sum(r[6] for r in rows)) < 0.01 and abs(step).max() < 2 and len({r[6] for r in rows}) == 1
    print(f"winding {winding:.4f} over {len(loop) - 1} steps, largest phase step {abs(step).max():.3f}; {sum(found)} zeros found: {'ok' if ok else 'FAIL'}")
    return int(not ok)


# many starts at one held point
SIZES = (0.1, 0.3, 1.0, 3.0, 10.0, 30.0)
STATES_USED = range(1, 10)


def held_point(q, exe, x, r):
    """the map's root at number x and ln size r: (r, w, A, a, Y, Z, g)"""
    rs = ladder_to(r)
    if abs(rs[-1] - r) > 1e-12:
        rs.append(float(r))
    got = list(walk(q, exe, x, rs))
    assert len(got) == len(rs), f"the walk to ({x}, {r}) stops after {len(got)} steps"
    return got[-1]


def center_job(job):
    states, exe, x, r = job
    _, w, A, _, Y, _, _ = held_point(m.known(states), exe, x, r)
    theta = 2 * np.pi * np.arange(4096) / 4096
    E0 = np.fft.fft((2 * (np.exp(1j * np.outer(theta, 2 * np.arange(Y.shape[1]) + 1)) @ Y[0]).real) ** 2 / 2)
    h = np.fft.fftfreq(4096, 1 / 4096)
    F = np.fft.ifft(np.where(h != 0, E0 / (1j * np.where(h != 0, h, 1)), 0)).real
    lost = np.fft.fft(np.exp(-(0.5 if MUTATE == "half" else 1) * F / (2 * w)))
    return x, r, w, A, float(abs(lost[2]) / abs(lost[0]))


def center(states, exe, out):
    """c = second harmonic of 1/K over its mean at the map's own root, K = exp[(1/(2 w)) int (E0 - mean) dtheta],
    on the solutions' size (ln_size 0) and on the late line's (1.8)"""
    import miss_share

    jobs = [(states, exe, float(x), r) for r in (0.0, 1.8) for x in (5, 8, 9, 10, 11)]
    with multiprocessing.get_context("fork").Pool(min(int(OPT.get("procs", 3)), 4)) as pool:
        got = pool.map(center_job, jobs, chunksize=1)
    ok = True
    with open(out, "w") as f:
        f.write("J,M,number,ln_size,omega,A,c\n")
        for x, r, w, A, c in got:
            f.write(f"{m.J},{m.M},{x:g},{r:g},{w:.6f},{A:.6f},{c:.4f}\n")
            if r == 0.0:
                off = abs(c - miss_share.formula(f"{states}/n{x:.0f}.txt"))
                ok &= off < 1e-3
                print(f"number {x:g}: c {c:.4f} at the map's root, off the solution's own state by {off:.1e}")
            else:
                print(f"number {x:g}: c {c:.4f} at ln_size {r:g}")
    print("ok" if ok else "FAIL")
    return 0 if ok else 1


def starts(point, states, seed, trials):
    """(family, size, Y, Z) at the point's omega and a, all with the point's first harmonic at the center"""
    _, _, A, b, Y, Z, _ = point
    K = Y.shape[1]
    rng = np.random.default_rng(seed)

    def noise(shape):
        return (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)) / np.sqrt(2)

    def higher(f, Y2=Y, Z2=Z):
        Y2, Z2 = Y2.copy(), Z2.copy()
        Y2[:, 1:] *= f
        Z2[:, 1:] *= f
        Y2[0, 0] = Y[0, 0]
        return Y2, Z2

    for R in SIZES:
        for _ in range(trials):
            yield ("random by harmonic", R, *higher(1 + R * noise(K - 1)))
            yield ("random by entry", R, *higher(1 + R * noise((len(Y), K - 1))))
    i = np.arange(1, K)
    for name, f in (("sign -1", -1.0 + 0 * i), ("sign (-1)^i", (-1.0) ** i), ("phase i^i", 1j**i), ("phase -i^i", (-1j) ** i)):
        yield (name, 0.0, *higher(f))
    yield ("conjugate", 0.0, *higher(1.0, np.concatenate([Y[:, :1], Y[:, 1:].conj()], 1), np.concatenate([Z[:, :1], Z[:, 1:].conj()], 1)))
    if states is None:
        return
    for n in STATES_USED:
        s = c.read(f"{states}/n{n}.txt")
        Yn, Zn = (c.fit(c.revar(c.extend(F, m.J), s[2], b, m.J), m.M, m.J) for F in s[4:6])
        turn = np.exp(-1j * np.angle(Yn[0, 0]) * np.arange(1, 2 * K, 2))  # a time shift: the first harmonic real
        Yn, Zn = Yn * turn, Zn * turn
        f = A / abs(Yn[0, 0])
        power = f ** np.arange(1, 2 * K, 2)
        for name, Y2, Z2 in (
            (f"solution {n} whole", Yn * f, Zn * f),
            (f"solution {n} by power", Yn * power, Zn * power),
            (f"solution {n} higher", np.concatenate([Y[:, :1], (Yn * power)[:, 1:]], 1), np.concatenate([Z[:, :1], (Zn * power)[:, 1:]], 1)),
        ):
            Y2[0, 0] = Y[0, 0]
            yield (name, 0.0, Y2, Z2)


def one_start(job):
    exe, plant, w, b, Y, Z = job
    out = solve(exe, m.M, m.J, b, w, Y, Z, num=("dd",), wait=60, plant=plant)
    return None if out is None else (out[0], out[1], out[2])


def same(h, k, tol=1e-6):
    """center harmonics 3 .. M equal"""
    return np.linalg.norm(h - k) <= tol * np.linalg.norm(k)


def search(exe, point, tried, plant=None):
    w, b = point[1], point[3]
    jobs = [(exe, plant, w, b, Y, Z) for _, _, Y, Z in tried]
    with multiprocessing.get_context("fork").Pool(int(OPT.get("procs", 3))) as pool:
        return pool.map(one_start, jobs, chunksize=1)


# the planted test
PLANT_AT = ((3.0, 0.0), (1.5, 1.2), (4.5, -1.2))


def plants(K):
    """the factors on the stored harmonics 3 .. M that make the second root"""
    rng = np.random.default_rng(7)
    for f in (1.1, 1.3, 2.0, 4.0, -1.0):
        yield f"times {f:g}", f * np.ones(K - 1)
    yield "each turned", 1 + (rng.standard_normal(K - 1) + 1j * rng.standard_normal(K - 1)) / np.sqrt(2)


def plant(states, exe, planted_exe, out):
    """a second root built into the equations, and the same starts as scan's, without the other solutions' fields"""
    q = m.known(states)
    trials = int(OPT.get("trials", 12))
    rows, bad = [], 0
    for x, r in PLANT_AT:
        point = held_point(q, exe, x, r)
        _, w, A, b, Y, Z, g = point
        h1 = Y[0, 1:]
        plain = [solve(e, m.M, m.J, b, w, Y * 1.001, Z) for e in (exe, planted_exe)]
        equal = all(np.array_equal(u, v) for u, v in zip(plain[0][:2], plain[1][:2]))
        print(f"({x}, {r}): the planted program without a plant file gives the same digits: {equal}")
        bad += not equal
        tried = list(starts(point, None, int(1000 * x + 10 * r + 100), trials))
        found_some = 0
        for name, f in plants(Y.shape[1]):
            Y2, Z2 = Y.copy(), Z.copy()
            Y2[:, 1:] *= f
            Z2[:, 1:] *= f
            h2 = Y2[0, 1:]
            delta = float(np.linalg.norm(h2 - h1) / np.linalg.norm(h1))
            with tempfile.TemporaryDirectory() as d:
                c.write(f"{d}/plant.txt", m.M, m.J, b, w, Y2, Z2)
                with open(f"{d}/plant.txt", "a") as file:
                    file.write("\n".join(map(repr, np.stack([h1.real, h1.imag], -1).ravel().tolist())) + "\n")
                path = None if MUTATE == "noplant" else f"{d}/plant.txt"
                exact = solve(planted_exe, m.M, m.J, b, w, Y2, Z2, num=("dd",), plant=path)
                holds = exact is not None and same(exact[0][0, 1:], h2)
                results = search(planted_exe, point, tried, path)
            tally = {}
            for (family, size, _, _), res in zip(tried, results):
                key = (family if not size else family, size)
                t = tally.setdefault(key, [0, 0, 0, 0, 0])
                t[0] += 1
                which = 4 if res is None else 1 if same(res[0][0, 1:], h1) else 2 if same(res[0][0, 1:], h2) else 3
                t[which] += 1
            total = np.sum(list(tally.values()), 0)
            found_some += total[2] > 0
            bad += not holds
            print(
                f"  {name:12s} distance {delta:.3g}: starts {total[0]}, stored {total[1]}, planted {total[2]}, other {total[3]},"
                f" failed {total[4]}; from the planted root itself it stays: {holds}"
            )
            rows += [[x, r, name, f"{delta:.4g}", int(holds), family, size, *t] for (family, size), t in tally.items()]
        bad += not found_some
    write(out, ["number", "ln_size", "plant", "distance", "root_holds", "start", "start_size", "starts", "stored", "planted", "other", "failed"], rows)
    print("ok" if not bad else f"FAIL: {bad}")
    return int(bool(bad))


# the search over the map
NUMBERS = (0.5, 1.5, 2.5, 3.5, 4.5, 5.5)
SIZES_LN = (-2.4, -1.2, 0.0, 1.2, 2.4)


def resolve(exe, w, b, Y, Z, M, J):
    """the root (Y, Z, a = b) solved again with J powers and M harmonics: (Y, Z, b) or None"""
    old = m.J
    m.J = J
    b2 = m.scale(w)
    m.J = old
    Y2, Z2 = (c.fit(c.revar(c.extend(F, J), b, b2, J), M, J) for F in (Y, Z))
    out = solve(exe, M, J, b2, w, Y2, Z2, num=("dd", "fixed"), wait=120)
    return None if out is None else (out[0], out[1], b2)


def again(job):
    """how far the center's harmonics 3 .. 13 of a root move: J 44 to 52, 52 to 60, and M 13 to 17"""
    exe, w, b, Y, Z = job
    h = Y[0, 1:7]
    moves, at_ = [], (Y, Z, b)
    for J in (52, 60):
        at_ = None if at_ is None else resolve(exe, w, at_[2], at_[0], at_[1], 13, J)
        if at_ is None:
            moves.append(float("inf"))
            continue
        moves.append(float(np.linalg.norm(at_[0][0, 1:7] - h) / np.linalg.norm(h)))
    more = resolve(exe, w, b, Y, Z, 17, 44)
    moves.append(float("inf") if more is None else float(np.linalg.norm(more[0][0, 1:7] - h) / np.linalg.norm(h)))
    return moves


def survives(moves):
    """the same root with more terms and more harmonics"""
    return all(v < 1e-2 for v in moves) and abs(moves[1] - moves[0]) < 1e-3


def scan(states, exe, out, out_roots):
    q = m.known(states)
    trials = int(OPT.get("trials", 20))
    rows, roots, bad = [], [], 0
    for x in NUMBERS:
        for r in SIZES_LN:
            point = held_point(q, exe, x, r)
            _, w, A, b, Y, Z, g = point
            h1 = Y[0, 1:] * (1.01 if MUTATE == "shift" else 1.0)
            tried = list(starts(point, states, int(1000 * x + 10 * r + 100), trials))
            results = search(exe, point, tried)
            back = {R: [0, 0] for R in SIZES}
            kinds = {"solution": [0, 0], "sign": [0, 0]}
            others, stored, failed = [], 0, 0
            for (family, size, _, _), res in zip(tried, results):
                home = res is not None and same(res[0][0, 1:], h1)
                t = back[size] if size else kinds["solution" if family.startswith("solution") else "sign"]
                t[0] += home
                t[1] += 1
                stored += home
                failed += res is None
                if res is None or home:
                    continue
                for o in others:
                    if same(res[0][0, 1:], o["Y"][0, 1:]):
                        o["count"] += 1
                        break
                else:
                    others.append({"Y": res[0], "Z": res[1], "g": res[2], "count": 1, "family": family, "size": size})
            with multiprocessing.get_context("fork").Pool(int(OPT.get("procs", 3))) as pool:
                moved_by = pool.map(again, [(exe, w, b, o["Y"], o["Z"]) for o in others], chunksize=1)
            base = again((exe, w, b, Y, Z))
            kept = [o for o, v in zip(others, moved_by) if survives(v)]
            bad += not survives(base) or back[SIZES[0]][0] == 0
            for i, (o, v) in enumerate(zip(others, moved_by)):
                roots.append(
                    [x, r, i, o["count"], o["family"], o["size"], f"{abs(o['Y'][0, 1]):.6e}", f"{abs(o['Y'][0, 2]):.6e}", f"{o['g'].real:.6e}", f"{o['g'].imag:.6e}"]
                    + [f"{u:.2e}" for u in v]
                    + [int(survives(v))]
                )
            rows.append(
                [x, r, f"{w:.8f}", f"{A:.8f}", len(tried), stored, len(tried) - stored - failed, failed, len(others), len(kept), 1 + len(kept)]
                + [f"{back[R][0]}/{back[R][1]}" for R in SIZES]
                + [f"{t[0]}/{t[1]}" for t in kinds.values()]
                + [f"{v:.2e}" for v in base]
            )
            print(
                f"({x}, {r}): starts {len(tried)}, stored {stored}, failed {failed}; other roots {len(others)}, that stay {len(kept)}; "
                f"random starts back by size {' '.join(f'{back[R][0]}/{back[R][1]}' for R in SIZES)}",
                flush=True,
            )
            write(
                out,
                ["number", "ln_size", "omega", "A", "starts", "stored", "to_other", "failed", "other_roots", "other_roots_that_stay", "distinct_solutions"]
                + [f"back_size_{R:g}" for R in SIZES]
                + ["back_solution_starts", "back_sign_starts", "stored_move_J52", "stored_move_J60", "stored_move_M17"],
                rows,
            )
            write(
                out_roots,
                ["number", "ln_size", "root", "starts_reaching", "first_start", "first_size", "abs_h3", "abs_h5", "g_re", "g_im", "move_J52", "move_J60", "move_M17", "stays"],
                roots,
            )
    print(f"{len(rows)} points, {len(roots)} other roots of the system at J 44, M 13, {sum(r[-1] for r in roots)} that stay")
    print("ok" if not bad else f"FAIL: at {bad} points the stored root does not come back or does not stay")
    return int(bool(bad))


# how far a contraction reaches
def bound_at(job):
    """single shooting in the center's harmonics 3 .. M, in units of the stored harmonic's size: 1 / L, with L from the second
    derivative at the root, and the norm of I - J^-1 DF at half of that distance"""
    import mpmath

    x, r, w, b, y0 = job
    M, J, bits = m.M, m.J, int(OPT.get("bits", 212))
    mpmath.mp.prec = bits
    y, _, last = polish(y0, b, w, M, J, bits)
    with gmpy2.context(gmpy2.get_context(), precision=bits):
        y = [gmpy2.mpc(v) for v in y]
        for _ in range(3):
            f = conditions(y, b, w, M, J, bits)[0]
            step = mpmath.lu_solve(jacobian(y, b, w, M, J, bits, f), mpmath.matrix([mpmath.mpf(str(v)) for v in f]))
            for j in range(M - 1):
                y = moved(y, j, -gmpy2.mpfr(mpmath.nstr(step[j], 60)))
        unit = [abs(complex(y[1 + j // 2])) for j in range(M - 1)]

        def slopes(at_):
            f = conditions(at_, b, w, M, J, bits)[0]
            j_ = jacobian(at_, b, w, M, J, bits, f)
            return mpmath.matrix([[j_[i, k] * unit[k] for k in range(M - 1)] for i in range(M - 1)])

        def away(v):
            at_ = y
            for j in range(M - 1):
                at_ = moved(at_, j, gmpy2.mpfr(float(v[j] * unit[j])))
            return at_

        def norm(a):
            return float(np.linalg.norm(np.array([[float(a[i, k]) for k in range(M - 1)] for i in range(M - 1)]), 2))

        D = slopes(y)
        inverse = D**-1
        eps = 1e-10
        second = [norm(inverse * (slopes(away(eps * e)) - D)) / eps for e in np.eye(M - 1)]
        L = float(np.sqrt(np.sum(np.square(second))))
        rho = 1.0 / L
        rng = np.random.default_rng(int(1000 * x + 10 * r + 100))
        directions = [np.eye(M - 1)[int(np.argmax(second))]]
        directions += [v / np.linalg.norm(v) for v in rng.standard_normal((3, M - 1))]
        reach = (30.0 if MUTATE == "far" else 0.5) * rho
        there = max(norm(inverse * slopes(away(s * reach * v)) - mpmath.eye(M - 1)) for v in directions for s in (1, -1))
    return [x, r, f"{w:.8f}", f"{L:.4e}", f"{rho:.4e}", f"{there:.4f}", f"{last:.1e}"]


def bound(states, exe, out):
    q = m.known(states)
    jobs, rows = [], []
    points = [tuple(float(v) for v in p.split(":")) for p in OPT["points"].split(",")] if "points" in OPT else [(x, r) for x in NUMBERS for r in SIZES_LN]
    for x, r in points:
        _, w, _, b, Y, _, _ = held_point(q, exe, x, r)
        jobs.append((x, r, w, b, list(Y[0])))
    with multiprocessing.get_context("fork").Pool(int(OPT.get("procs", 3))) as pool:
        for row in pool.imap(bound_at, jobs):
            rows.append(row)
            write(out, ["number", "ln_size", "omega", "L", "radius_1_over_L", "norm_at_half_radius", "polish_last_step"], rows)
            print(f"({row[0]}, {row[1]}): radius {row[4]}, norm at half of it {row[5]}", flush=True)
    bad = [(r[0], r[1]) for r in rows if not float(r[5]) < 1]
    print(f"radius 1/L in units of each harmonic: {min(float(r[4]) for r in rows):.2e} to {max(float(r[4]) for r in rows):.2e}")
    print(f"norm of I - J^-1 DF at half of it: at most {max(float(r[5]) for r in rows):.3f}")
    print("ok" if not bad else f"FAIL: not below 1 at {len(bad)} points {bad[:5]}")
    return int(bool(bad))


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
    """each ln_size of each file by itself"""
    if not planted_fit():
        print("FAIL: the fit does not recover its planted ratio")
        return 1
    for path in paths:
        rows = [r for r in csv.DictReader(open(path)) if r["g_re"] != "nan"]
        for size in sorted({float(r.get("ln_size", 0)) for r in rows}):
            part = [r for r in rows if float(r.get("ln_size", 0)) == size]
            n = np.array([float(r["number"]) for r in part])
            g = np.array([complex(float(r["g_re"]), float(r["g_im"])) for r in part])
            fits = [three_parts(n, g, d) for d in (1, 2, 3)]
            marks = [v for v in (2, 3, 4, 5, 5.5, 8, 9, 10, 11, 12, 13, 14, 15, 15.5, 18, 19, 20, 20.5) if n[0] <= v <= n[-1]]
            print(f"{os.path.basename(path)} ln_size {size:g}: left over {100 * fits[1][1]:.1f}% (envelope degree 1, 3: {100 * fits[0][1]:.1f}%, {100 * fits[2][1]:.1f}%)")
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
    sys.exit(dict(repro=repro, acheck=acheck, pick=pick, line=line, zeros=zeros, center=center, fit=fit, compare=compare, build=build, plant=plant, scan=scan, bound=bound)[ARGS[0]](*ARGS[1:]))
