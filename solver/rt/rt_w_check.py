"""The RT shooting solver in W = eps w and eps against its states in w and D (issue #1195).

    python3 solver/rt/rt_w_check.py RTSHOOT STATE.rts [STATE.rts ...] --tmp=DIR [--mutate=wsrc|eps|coef]

Each state (in w and D, solved) is converted to W and eps with `rtshoot convert` (double-double). The check needs:
the residual of the converted state at the floor (max|F| below 1e-27, the old one's 2e-28), Delta equal to that of the original in all
printed digits (26 after the point), and the same digits after a conversion back and for the mirror state (-eps, -W), which is the same solution (with --root=sgn: the light cone's root takes the sign of eps;
without it the mirror is the other root's state and its residual is 1, which is what the symmetry does not give). --mutate runs the residual of the W state with a
deliberate error (W^2's source dropped, eps with the wrong sign in T_2, or T_3's coefficient scaled by 1 + 1e-3);
the check then fails, exit 1.
"""
import os
import re
import subprocess
import sys


def run(*a):
    r = subprocess.run(a, capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def resid(binary, path, extra=()):
    code, out = run(binary, "resid", path, *extra)
    f = re.search(r"max\|F\| ([0-9.e+-]+); Delta ([0-9.]+)", out)
    return code, float(f.group(1)), f.group(2)


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    binary, states, tmp = pos[0], pos[1:], kw["tmp"]
    extra = [f"--mutate={kw['mutate']}"] if "mutate" in kw else []
    os.makedirs(tmp, exist_ok=True)
    bad = 0
    for s in states:
        name = os.path.basename(s)
        w, back = os.path.join(tmp, "W_" + name), os.path.join(tmp, "back_" + name)
        c1, _ = run(binary, "convert", s, w, "--vars=W")
        c2, _ = run(binary, "convert", w, back, "--vars=w")
        mir = os.path.join(tmp, "mirror_" + name)
        c3, _ = run(binary, "mirror", w, mir)
        _, fo, do = resid(binary, s)
        _, fw, dw = resid(binary, w, extra)
        _, fb, db = resid(binary, back)
        _, fm, dm = resid(binary, mir, extra + ["--root=sgn"])
        ok = c1 == c2 == c3 == 0 and fw < 1e-27 and dw == do and db == do and fm < 1e-27 and dm == do
        bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {name}: w and D max|F| {fo:.1e}, W and eps {fw:.1e}, back {fb:.1e}, mirrored (-eps, -W) {fm:.1e}; Delta {do} / {dw} / {db} / {dm}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
