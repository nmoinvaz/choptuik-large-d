"""The winding of F_3/A and F_-3/A around the circle |x| = R, from the sectors' records (#363, proof/P5_scope.md 7.13).

Numerical evidence, not a certificate: the winding is the sum of the phase steps between neighbouring recorded points, so it counts only
what the sampling resolves (every step under 0.5 rad is required; a larger one or a gap in the angle fails the run).

    python3 complex_amp_winding.py DIR [--sectors=8,..,15] [--R=12 --K=16] [--plant=N] [--csv=data/complex_amp_winding.csv] [--tag=T]
        DIR holds sector_R{R}_K{K}_{j}.jsonl for the lower half's sectors (angle pi to 2 pi). The upper half comes from the mirror
        u_3(conj x) = conj u_-3(x), u_-3(conj x) = conj u_3(x) (u_+-3 = F_+-3/A), so the whole circle is the lower half twice and
        both windings are equal: (the change of arg u_3 + the change of arg u_-3 along the lower half) / 2 pi. Each is also
        computed from the full circle, to check the closure at x = -R and x = R (the values of the two halves must meet).
        --plant=N multiplies u_3 by e^{i N phi} (phi the angle round the circle, 0 to 2 pi) and expects the winding of u_3 to rise by N and that of
        u_-3 not to change (exit 1 if not): the planted control, N = 1.
        Exit 0 when the sampling is whole (no gap, no step over 0.5 rad, both closures under 1e-6) and, with --plant, the planted result is found;
        the windings are printed and appended to the CSV. Mutations (exit 1): --mutate=gap (the points between phi 4.7 and 5.1 left out),
        --mutate=noswap (the mirror without the swap of u_3 and u_-3)
    python3 complex_amp_winding.py path FILE[:rev][:off][:sort] ... [--plant=N] [--csv=..] [--tag=T]
        the lower half as a path through the records of the files in the order given (each in file order, reversed with :rev, or by the angle with :sort;
        :off keeps the points off the circle, for a detour): for a sector walked backwards, or a detour. The same checks and counts. A point is a record of a walk, so two
        records at one x (two walks that met) are both in the path
    python3 complex_amp_winding.py selftest [--mutate=gap|noswap]
        the same code on made-up sectors of known winding (u_3 = e^{2 i phi} (1 + 0.3 e^{i (phi + 0.7)}), u_-3 by the mirror: windings 2
        and 2), then with the planted e^{i phi} (3 and 2); exit 0 when both are found, 1 with either mutation
"""
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import complex_amp_sector as S      # noqa: E402

MAXSTEP = 0.5                       # radians: the largest phase step between neighbours for the count to be read
BAR_CLOSE = 1e-6


def lower_half(Rr, K, d, js):
    """the circle's points of the sectors js sorted by angle: phi, u_3, u_-3 (duplicates of one angle dropped)"""
    pts = []
    for j in js:
        fn = os.path.join(d, f"sector_R{Rr:g}_K{K}_{j}.jsonl")
        if not os.path.exists(fn):
            raise SystemExit(f"sector {j} has no file {fn}: not run")
        pts += S.sector_points(Rr, K, j, fn)
    pts.sort(key=lambda p: p["phi"])
    out = []
    for p in pts:
        if out and abs(p["phi"] - out[-1]["phi"]) < 1e-12:
            continue
        out.append(p)
    return out


def winding(w):
    """the number of turns of the closed polygon of w (last to first closes it), the largest step and the closing step"""
    w = np.asarray(w, complex)
    steps = np.angle(np.roll(w, -1) / w)
    return float(np.sum(steps) / (2 * np.pi)), float(np.max(np.abs(steps[:-1]))), float(abs(steps[-1]))


def path_points(Rr, specs):
    """the lower half as a path: the records of each spec FILE[:rev][:off][:sort] in file order (reversed with :rev), without the copied seeds, the failed steps and
    the stops, on the circle |x| = R (every radius with :off, for a detour off the circle). phi is the unwrapped angle of x from phi = pi at the first point"""
    pts = []
    for sp in specs:
        fn, *flags = sp.split(":")
        recs = [q for q in S.R.read_records(fn) if q["stage"] != "fail" and not q["stage"].startswith("stop") and not q.get("seed")]
        recs = recs[::-1] if "rev" in flags else recs
        if "sort" in flags:                     # on the circle: by the angle round it, from pi to 2 pi
            recs = sorted(recs, key=lambda q: float(np.angle(complex(*q["x"]))) % (2 * np.pi))
        for q in recs:
            x = complex(*q["x"])
            if "off" not in flags and abs(abs(x) - Rr) > 1e-9 * Rr:
                continue
            pts.append(dict(x=x, u=np.array([complex(*q["u"][0]), complex(*q["u"][1])]), file=os.path.basename(fn), stage=q["stage"]))
    ang = np.unwrap(np.angle([p["x"] for p in pts]))
    for p, a in zip(pts, ang - ang[0] + np.pi):
        p["phi"] = float(a)
    return pts


def run(Rr, K, d, js, plant=0, csv=None, tag="", mut=(), specs=None):
    L = path_points(Rr, specs) if specs else lower_half(Rr, K, d, js)
    if "gap" in mut:
        L = [p for p in L if not 4.7 < p["phi"] < 5.1]
    phi = np.array([p["phi"] for p in L])
    u3 = np.array([p["u"][0] for p in L])
    um3 = np.array([p["u"][1] for p in L])
    ok = True
    dphi = np.diff(phi)
    print(f"{len(L)} points, angle {phi[0]:.6f} to {phi[-1]:.6f}, largest gap in angle {dphi.max():.2e} at {phi[np.argmax(dphi)]:.4f}")
    if abs(phi[0] - np.pi) > 1e-9 or abs(phi[-1] - 2 * np.pi) > 1e-9:
        print("the lower half is not whole: it does not run from pi to 2 pi")
        ok = False
    # the mirror: u_3(conj x) = conj u_-3(x), at the angle 2 pi - phi; the upper half runs from phi' = 0 to pi
    sw = "noswap" in mut
    up3 = np.conj(u3 if sw else um3)[::-1]
    upm3 = np.conj(um3 if sw else u3)[::-1]
    pu = (2 * np.pi - phi)[::-1]
    full_phi = np.concatenate([pu[:-1], phi])             # the point at phi = pi appears in both halves: the lower half's
    close_pi = float(abs(up3[-1] - u3[0]) / abs(u3[0]))   # the mirror of the first lower point against the lower half's: x = -R
    close_0 = float(abs(u3[-1] - up3[0]) / abs(u3[-1]))   # at x = R: the lower half's last point against the mirror's first
    close_pi_m = float(abs(upm3[-1] - um3[0]) / abs(um3[0]))
    close_0_m = float(abs(um3[-1] - upm3[0]) / abs(um3[-1]))
    f3 = np.concatenate([up3[:-1], u3])
    fm3 = np.concatenate([upm3[:-1], um3])
    if plant:
        f3 = f3 * np.exp(1j * plant * full_phi)
    # the points at phi = 0 and 2 pi are the same point: drop the last
    f3, fm3 = f3[:-1], fm3[:-1]
    w3, s3, c3 = winding(f3)
    wm3, sm3, cm3 = winding(fm3)
    steps = max(s3, sm3, c3, cm3)
    print(f"winding of F_3/A {w3:+.6f}, of F_-3/A {wm3:+.6f}; largest phase step {steps:.3f} rad (bar {MAXSTEP}); closure of the mirror at x=-R "
          f"{close_pi:.1e} {close_pi_m:.1e}, at x=R {close_0:.1e} {close_0_m:.1e} (bar {BAR_CLOSE:.0e})")
    if dphi.max() > 0.05 or steps > MAXSTEP:
        print("the sampling is too coarse to count: a gap over 0.05 rad or a phase step over 0.5 rad")
        ok = False
    if max(close_pi, close_pi_m, close_0, close_0_m) > BAR_CLOSE:
        print("the mirror does not meet the lower half at x = -R or x = R")
        ok = False
    for v, name in ((w3, "F_3/A"), (wm3, "F_-3/A")):
        if abs(v - round(v)) > 1e-6:
            print(f"the winding of {name} is not an integer")
            ok = False
    if plant:
        w0, wm0 = winding(np.concatenate([up3[:-1], u3])[:-1])[0], winding(np.concatenate([upm3[:-1], um3])[:-1])[0]
        good = abs(w3 - (w0 + plant)) < 1e-6 and abs(wm3 - wm0) < 1e-6
        print(f"planted e^({plant}i phi) on F_3/A: the winding is {w3:+.6f} against {w0 + plant:+.6f} expected, F_-3/A {wm3:+.6f} against {wm0:+.6f}: {'found' if good else 'NOT found'}")
        ok &= good
    if csv:
        new = not os.path.exists(csv)
        with open(csv, "a") as fo:
            if new:
                fo.write("tag,sectors,points,plant,winding_F3,winding_Fm3,max_phase_step,max_angle_gap,closure_pi_F3,closure_pi_Fm3,closure_0_F3,closure_0_Fm3,ok\n")
            fo.write(f"{tag},{';'.join(map(str, js))},{len(L)},{plant},{w3},{wm3},{steps},{dphi.max()},{close_pi},{close_pi_m},{close_0},{close_0_m},{int(ok)}\n")
    return ok


def selftest(mut=()):
    import json
    import tempfile
    m = 2
    u3f = lambda phi: np.exp(1j * m * phi) * (1 + 0.3 * np.exp(1j * (phi + 0.7)))
    um3f = lambda phi: np.conj(u3f(2 * np.pi - phi))
    ok = True
    with tempfile.TemporaryDirectory() as td:
        for j in range(8, 16):
            with open(os.path.join(td, f"sector_R12_K16_{j}.jsonl"), "w") as f:
                for i in range(61):
                    phi = 2 * np.pi * j / 16 + (2 * np.pi / 16) * i / 60
                    x, a, b = 12 * np.exp(1j * phi), u3f(phi), um3f(phi)
                    f.write(json.dumps(dict(stage="ray" if i == 0 else "arc c", t=1.0, x=[x.real, x.imag], u=[[a.real, a.imag], [b.real, b.imag]], S=[1.0, 0.0],
                                            spread=0.1, rho=1e-13, contour=[1, 0, 1, 0])) + "\n")
        for plant in (0, 1):
            ok &= run(12.0, 16, td, list(range(8, 16)), plant=plant, mut=mut)
            if not plant:
                w = lambda v: winding(v)[0]
                ph = np.linspace(0, 2 * np.pi, 721)[:-1]
                print(f"the made-up function's own winding {w(u3f(ph)):+.6f} (expected {m})")
                ok &= abs(w(u3f(ph)) - m) < 1e-9
    return ok


if __name__ == "__main__":
    argv = sys.argv[1:]
    pos = [a for a in argv if not a.startswith("--")]
    opt = {k: v for k, _, v in (a[2:].partition("=") for a in argv if a.startswith("--"))}
    mut = {a.split("=")[1] for a in argv if a.startswith("--mutate=")}
    if pos and pos[0] == "selftest":
        sys.exit(0 if selftest(mut) else 1)
    if pos and pos[0] == "path":
        sys.exit(0 if run(float(opt.get("R", 12)), 16, None, [], plant=int(opt.get("plant", 0)), csv=opt.get("csv"), tag=opt.get("tag", ""), mut=mut, specs=pos[1:]) else 1)
    js = [int(v) for v in opt["sectors"].split(",")] if "sectors" in opt else list(range(8, 16))
    sys.exit(0 if run(float(opt.get("R", 12)), int(opt.get("K", 16)), pos[0], js, plant=int(opt.get("plant", 0)), csv=opt.get("csv"), tag=opt.get("tag", ""), mut=mut) else 1)
