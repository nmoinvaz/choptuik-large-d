#!/usr/bin/env python3
"""Low-D echoing solutions (#1326): the form-A re-solve at kf, and whether the series cuts are long enough.

    python3 hp/low_series_check.py OUT.json STATE_A.npz [...] [--kf=11,13] [--kc=600] [--ks=400] [--tol=1e-20]
        [--fmax=1e-20] [--mutate=short] [--allow_unraw]

For each state and each cut kf: the state is re-solved in its own layout (modecount_common.setup: Newton, then
Levenberg-Marquardt), then |F| is evaluated again at the same z with the centre series cut at --kc terms and the horizon
series at --ks (a layout with longer series). The record has Delta before and after the re-solve, |F| in both layouts
and the verdict (|F| in the longer layout at most --tol). Exit 1 when a verdict fails.
--mutate=short evaluates the second layout at kc 20 and ks 20: the verdict must fail and the exit status is 1.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import modecount_common as mc  # noqa: E402
from hpkernel.driver import load  # noqa: E402
from raw_out import pop_allow, require_raw  # noqa: E402


def main():
    argv = sys.argv[1:]
    allow = pop_allow(argv)
    args = [a for a in argv if not a.startswith("--")]
    o = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in argv if a.startswith("--"))
    out, states = args[0], args[1:]
    if not allow:
        require_raw(out)
    kfs = [int(k) for k in o.get("kf", "11,13").split(",")]
    kc, ks = (20, 20) if o.get("mutate") == "short" else (int(o.get("kc", 600)), int(o.get("ks", 400)))
    tol, fmax = float(o.get("tol", 1e-20)), float(o.get("fmax", 1e-20))
    rows, bad = [], False
    for path in states:
        zh0, zl0, meta0 = load(path)
        Delta0 = float(zh0[-1]) + float(zl0[-1])
        for kf in kfs:
            st = mc.setup(path, kf=kf, fmax=fmax, log=lambda m: None)
            meta2 = dict(st.meta, kc=kc, ks=ks)
            s2 = mc.build_solver(meta2, st.zh, st.zl, st.M, kf, 1)
            F2 = mc.resid(s2, st.zh, st.zl)
            ok = bool(F2 <= tol)
            bad |= not ok
            rec = dict(state=os.path.basename(path), D=st.D, kf=kf, kc=st.meta.get("kc"), ks=st.meta.get("ks"),
                       kc_long=kc, ks_long=ks, Delta_converted=Delta0, Delta=st.Delta, dDelta=st.Delta - Delta0,
                       F=st.F, F_long=F2, ok=ok)
            rows.append(rec)
            print(f"{rec['state']} kf {kf}: Delta {Delta0:.15f} -> {st.Delta:.15f} ({rec['dDelta']:+.2e}); |F| {st.F:.1e}; "
                  f"|F| at kc {kc} ks {ks}: {F2:.1e}  {'ok' if ok else 'FAIL'}", flush=True)
    with open(out, "w") as f:
        json.dump(rows, f, indent=1)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
