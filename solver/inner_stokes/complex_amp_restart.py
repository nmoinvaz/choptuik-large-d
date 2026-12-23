"""Probe the first Newton step from saved circle records (#363).

From solver/inner_stokes, pass a sector file and arc lengths, for example
    python3 complex_amp_restart.py FILE 0.02 0.005 0.001
Each prediction starts at the same last accepted point. --before=ANGLE uses the last
accepted point below ANGLE on a forward arc. --failed=N instead replays failure
index N (zero-based, negative indexes from the end) with its saved radius and contour.
--mutate=tangent drops the earlier derivative. Exit 1 if either predicted band
is not clear or the first correction exceeds the sector's jump limit.
"""
import argparse

import numpy as np

import complex_amp_sector as sector


def probe(records, steps, before=None, failed=None, tangent=False):
    trial = None
    if failed is not None:
        i = [i for i, q in enumerate(records) if q["stage"] == "fail"][failed]
        trial = records[i]
        steps = [trial["dx"]]
        records = records[:i]
    good = [q for q in records if q["stage"] != "fail" and not q["stage"].startswith("stop")
            and (before is None or np.angle(complex(*q["x"])) < before)]
    hist = [(complex(*q["x"]), np.array([complex(*v) for v in q["u"]]), sector.du_of(q)) for q in good[-2:]]
    if len(hist) != 2 or any(h[2] is None for h in hist):
        raise ValueError("two records with derivatives required")
    if tangent:
        hist = hist[-1:]
    cn = sector.Contours((trial or good[-1])["contour"])
    sector.SG.ProbC.JE = sector.SG.make_jac_eval()
    x0 = hist[-1][0]
    print(f"start {np.angle(x0):.12f} contour {cn.params} tangent {tangent}", flush=True)
    ok = True
    for h in steps:
        x = complex(*trial["x"]) if trial else x0 * np.exp(1j * h / abs(x0))
        r1 = trial["r1"] if trial else sector.R1S(x)
        u = sector.J.predictor(hist, x)
        band, info = sector.check_bands(x, u, r1, cn)
        print(f"h {h:.12g} arg {np.angle(x):.12f} r1 {r1} bands {info}", flush=True)
        pr = sector.SG.ProbC(x, r1)
        p = pr.to_p(u)
        F, J = pr.fj(p)
        relative = J * np.abs(p)[None, :]
        sv = np.linalg.svd(relative, compute_uv=False)
        dz = np.max(np.abs(np.linalg.solve(relative, F)))
        passed = band == "clear" and dz <= 3e-3
        print(f"{'PASS' if passed else 'FAIL'} correction {dz:.9g} sv {sv} cond {sv[0] / sv[1]:.6g}", flush=True)
        ok = ok and passed
    return ok


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file")
    parser.add_argument("steps", type=float, nargs="*")
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--before", type=float)
    source.add_argument("--failed", type=int)
    parser.add_argument("--mutate", choices=["tangent"])
    args = parser.parse_args()
    if bool(args.steps) == (args.failed is not None):
        parser.error("supply either arc lengths or --failed")
    raise SystemExit(0 if probe(list(sector.R.read_records(args.file)), args.steps,
                                args.before, args.failed, args.mutate == "tangent") else 1)
