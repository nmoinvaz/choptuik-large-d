#!/usr/bin/env python3
"""mode_walk_dd.py: the winding of det(z - L) along a rectangle with the determinant in complex double-double (#361), for blocks where float64's determinant is
rounding.

L is mode_dd.py's double-double block, factored by mode_hlu.py's StructuredDD.  The rectangle is line <= Re <= right, |Im| <= top omega; the block is real, so
the upper half is walked and doubled, in three segments (right side, top, left side).  Each point is computed at two radial scalings.  A step is taken when the
argument turns by less than 0.7 along it and along both its halves, and the halves add up to it.  A run is a count only if every step is taken, the two scalings
agree within 0.01 at every point, and the winding is within 0.01 of an integer.  The step test cannot see a turn of a whole circle between samples, so
a start too coarse can give a wrong integer with every step taken: repeat a count with --pieces=96.  Each segment has its own file of points, read again on a rerun.
--reuse reads the points of other files of the same block too (a side two rectangles share).

    mode_walk_dd.py CENTER --J= --M= --out=DIR [--line=-0.1] [--right=norm] [--top=1] [--tj=0.7] [--tj_check=0.85] [--procs=4] [--claim=N] [--pieces=48] [--reuse=F,G] [--mutate=...]

--right=norm: the largest row sum of moduli plus 1, which holds every eigenvalue of the block.  --mutate=scale gives the second scaling a wrong diagonal (the
two scalings must then differ), coarse starts with 4 pieces a segment, fill and pivot are the kernel's."""
import json
import multiprocessing as mp
import os
import sys
import time
from multiprocessing import shared_memory

import numpy as np

import mode_dd as D
import mode_hlu as hlu

W = {}


def attach(meta):
    """a worker: the block's arrays from shared memory, and the two structured forms"""
    keep, arrays = [], []
    for name, shape in meta["arrays"]:
        m = shared_memory.SharedMemory(name=name); keep.append(m); arrays.append(np.ndarray(shape, float, buffer=m.buf))
    At, Ct, Qt, d2, d1 = arrays[:4], arrays[4:8], arrays[8:12], arrays[12:16], arrays[16:20]
    n, mutate = meta["n"], meta["mutate"]
    kmut = mutate if mutate in ("fill", "pivot") else ""
    d2b = [a * (1 + 1e-3) for a in d2] if mutate == "scale" else d2
    W.update(shm=keep, S=[hlu.StructuredDD(At, Ct, Qt, d2, n, mutate=kmut), hlu.StructuredDD(At, Ct, Qt, d2b, n, ratio=meta["ratio"], mutate=kmut)],
             d1=d1[0] + 1j * d1[2], d2=d2[0] + 1j * d2[2])


def point(z):
    """log det(z - L)/det((z + D1)(z + D2)) at the two scalings"""
    t = time.time(); norm = np.sum(np.log(z + W["d1"])) + np.sum(np.log(z + W["d2"]))
    v = [S.factor(z, keep=False).logdet() - norm for S in W["S"]]
    return z, v[0], v[1], time.time() - t


def turn(a, b):
    return float(np.angle(np.exp(1j * (b.imag - a.imag))))


def main():
    arg = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict((a[2:].split("=", 1) + [""])[:2] for a in sys.argv[1:] if a.startswith("--"))
    if len(arg) != 1 or "out" not in kw:
        print(__doc__)
        return 2
    t0 = time.time()
    J, M = int(kw.get("J", 60)), int(kw.get("M", 31)); tj, tc = float(kw.get("tj", 0.7)), float(kw.get("tj_check", 0.85))
    line, top = float(kw.get("line", -0.1)), float(kw.get("top", 1)); procs = int(kw.get("procs", 4)); mutate = kw.get("mutate", "")
    os.makedirs(kw["out"], exist_ok=True)
    C = D.Center(arg[0], ""); om = float(C.om)
    B = D.Block(C, J, M, tj, "", say_=D.say)
    if not all(D.hessenberg(m, B.n) for m in (B.A, B.C, B.Q)): raise SystemExit("the block has entries above the first block superdiagonal")
    right = B.norm_inf() + 1 if kw.get("right", "norm") == "norm" else float(kw["right"])
    arrays, held = [], []
    for blk, transpose in ((B.A, True), (B.C, True), (B.Q, True), (B.d2, False), (B.d1, False)):
        for i in range(4):
            a = blk[i].T if transpose else blk[i]
            m = shared_memory.SharedMemory(create=True, size=a.nbytes); v = np.ndarray(a.shape, float, buffer=m.buf); v[...] = a; del v
            arrays.append((m.name, a.shape)); held.append(m)
            blk[i] = None
    meta = dict(arrays=arrays, n=B.n, ratio=tc / tj, mutate=mutate)
    pieces = 4 if mutate == "coarse" else int(kw.get("pieces", 48))
    ytop = top * om * (1 + 1e-9)
    big = right - line > 10
    xs = [float(v) for v in line + np.geomspace(right - line, 0.5, pieces)] if big else [float(v) for v in np.linspace(right, line, pieces + 1)]
    xs[0] = right
    if big: xs.append(line)
    segments = dict(right=[complex(right, ytop * i / (4 if big else pieces // 2)) for i in range((4 if big else pieces // 2) + 1)],
                    top=[complex(x, ytop) for x in xs],
                    left=[complex(line, ytop * i / pieces) for i in range(pieces, -1, -1)])
    head = dict(center_sha256=C.sha, J=J, M=M, tj=tj, tj_check=tc, line=line, right=right, top=top, mutate=mutate)
    stem = f"{kw['out']}/walk_J{J}_M{M}_re{line:g}to{kw.get('right', 'norm')}{('_' + mutate) if mutate else ''}{f'_p{pieces}' if pieces not in (4, 48) else ''}"
    cache, files = {}, {}
    for name in segments:
        path = f"{stem}_{name}.jsonl"
        if os.path.exists(path):
            with open(path) as f:
                lines = [json.loads(l) for l in f if l.endswith("\n")]
            if lines and lines[0] != head: raise SystemExit(f"{path} is of another run; move it away")
            for r in lines[1:]: cache[complex(r["re"], r["im"])] = (complex(r["a"], r["b"]), complex(r["a2"], r["b2"]))
        new = not os.path.exists(path) or os.path.getsize(path) == 0
        files[name] = open(path, "a")
        if new: files[name].write(json.dumps(head) + "\n"); files[name].flush()
    for path in [p for p in kw.get("reuse", "").split(",") if p]:            # points of another rectangle of the same block: the sides it shares
        with open(path) as f:
            lines = [json.loads(l) for l in f if l.endswith("\n")]
        same = ("center_sha256", "J", "M", "tj", "tj_check", "mutate")
        if [lines[0][k] for k in same] != [head[k] for k in same]: raise SystemExit(f"--reuse: {path} is of another center, block or scaling")
        for r in lines[1:]: cache.setdefault(complex(r["re"], r["im"]), (complex(r["a"], r["b"]), complex(r["a2"], r["b2"])))
    if cache: D.say(f"{len(cache)} points read from files")
    D.say(f"winding count along Re {line} and {right:.6g}, |Im| <= {ytop:.6f}, complex double-double, scalings {tj} and {tc}, {procs} processes")
    todo = {name: list(zip(p, p[1:])) for name, p in segments.items()}
    total = {name: 0.0 for name in segments}; steps = {name: 0 for name in segments}; widest = {name: 0.0 for name in segments}
    seen = {name: set() for name in segments}; unsettled = {}
    done_now, spent = 0, 0.0
    with mp.get_context("spawn").Pool(procs, initializer=attach, initargs=(meta,)) as pool:
        while any(todo.values()):
            need = {}
            for name, ivs in todo.items():
                for a, b in ivs:
                    for z in (a, b, (a + b) / 2):
                        seen[name].add(z)
                        if z not in cache: need.setdefault(z, name)
            for z, v, v2, sec in pool.imap_unordered(point, list(need), chunksize=1):
                cache[z] = (v, v2); f = files[need[z]]
                f.write(json.dumps(dict(re=z.real, im=z.imag, a=v.real, b=v.imag, a2=v2.real, b2=v2.imag)) + "\n"); f.flush()
                done_now += 1; spent += sec
                if done_now % 40 == 1: D.say(f"    point {done_now}: z = {z.real:.6g}{z.imag:+.6g}i, {sec:.1f} s a point, {time.time() - t0:.0f} s in all")
            for name, ivs in todo.items():
                nxt = []
                for a, b in ivs:
                    m = (a + b) / 2; fa, fm, fb = cache[a][0], cache[m][0], cache[b][0]
                    d, d1, d2 = turn(fa, fb), turn(fa, fm), turn(fm, fb)
                    if abs(d) < 0.7 and abs(d1) < 0.7 and abs(d2) < 0.7 and abs(d1 + d2 - d) < 1e-6 and abs((fb - fa).real) < 1.5:
                        total[name] += d; steps[name] += 1; widest[name] = max(widest[name], abs(d1), abs(d2), abs(d))
                    elif abs(b - a) < 1e-4:
                        unsettled[name] = repr(a)
                    else:
                        nxt += [(a, m), (m, b)]
                todo[name] = nxt
    for f in files.values(): f.close()
    for m in held: m.close(); m.unlink()
    out = dict(head, pieces=pieces, segments={}, omega=om, n=2 * B.N)
    noise_all = 0.0
    for name in segments:
        noise = max(abs((cache[z][1] - cache[z][0]).real) + abs(turn(cache[z][0], cache[z][1])) for z in seen[name])
        noise_all = max(noise_all, noise)
        out["segments"][name] = dict(turn=total[name], steps=steps[name], points=len(seen[name]), largest_step=widest[name], scalings_differ=noise,
                                     unsettled=unsettled.get(name))
        D.say(f"segment {name:5s}: {steps[name]} steps, argument {total[name]:+.6f}, largest step {widest[name]:.3f}, scalings differ by at most {noise:.1e}"
              + (f", UNSETTLED near {unsettled[name]}" if name in unsettled else ""))
    w = sum(total.values()) / np.pi
    out.update(winding=float(w), count=int(round(w)), scalings_differ=noise_all, seconds=time.time() - t0, seconds_a_point=spent / max(done_now, 1))
    counts = not unsettled and noise_all < 0.01 and abs(w - round(w)) < 0.01
    ok = counts and ("claim" not in kw or round(w) == int(kw["claim"]))
    out["is_count"] = bool(counts)
    json.dump(out, open(f"{stem}_summary.json", "w"), indent=1)
    D.say(f"winding {w:.6f}: {round(w)} eigenvalues of the block with {line} <= Re <= {right:.6g}" if counts else f"winding {w:.6f}: not a count")
    D.say(f"total {time.time() - t0:.0f} s")
    D.say(("PASS " if ok else "FAIL ") + os.path.basename(stem) + (f" (mutation {mutate})" if mutate else ""))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
