"""pade_case_compare.py FILE FILE [FILE ...]: compare the lines that `pade_twin_peak.py case` printed on several machines (#1167).

The criterion, written before the CI runs of this version: every field of every case is equal as a string: the data fingerprints (rel,
plant, target, Ab, reduced: md5 of the error model, the plant, its targets, the weighted system and the float64 arrays of the
interior-point method), P_lo, P_hi and tau at 17 digits, thr, snap_t, stages and newton. Everything the case computes is in exact
integer, mpmath or double-double arithmetic (la's fits, multidouble's routines and eigensystem) or in IEEE elementwise float64
operations, so the same bits are required, not a tolerance. Exit 1 if any case differs, 2 if the files do not hold the same cases.

    --expect-different   the control: exit 0 only if the files DIFFER (a clean run against `--mutate=floatdata` of the same machine, whose
                         data pass through numpy's float64 fits); exit 1 if they agree, which means that the comparison cannot fail.
No imports beyond the standard library, so that the CI job that compares needs no packages."""
import re
import sys

FIELDS = re.compile(r"^case wf (\S+) n (\d+) (\S+): (.*?)(?: \| (.*))?$")


def parse(path):
    out = {}
    for line in open(path, encoding="utf-8"):
        m = FIELDS.match(line.strip())
        if not m:
            continue
        wf, n, kind, fps, rest = m.groups()
        fp = dict(zip(fps.split()[0::2], fps.split()[1::2]))
        vals = dict(zip(rest.split()[0::2], rest.split()[1::2])) if rest else {}
        out[(wf, n, kind)] = (fp, vals)
    return out


def differences(a, b):
    """what differs between two parsed files, as a list of strings"""
    bad = []
    for key in sorted(set(a) | set(b)):
        if key not in a or key not in b:
            bad.append(f"{key}: only in one file")
            continue
        (fa, va), (fb, vb) = a[key], b[key]
        for k in sorted(set(fa) | set(fb)):
            if fa.get(k) != fb.get(k):
                bad.append(f"{key}: data stage {k} differs ({fa.get(k)} vs {fb.get(k)})")
        for k in sorted(set(va) | set(vb)):
            x, y = va.get(k), vb.get(k)
            if x != y:
                rel = f" (relative {abs(float(x) - float(y)) / max(abs(float(x)), abs(float(y))):.1e})" if k in ("P_lo", "P_hi", "tau") and x and y else ""
                bad.append(f"{key}: {k} {x} vs {y}{rel}")
    return bad


def main(argv):
    control = "--expect-different" in argv
    files = [a for a in argv if not a.startswith("--")]
    if len(files) < 2:
        raise SystemExit(__doc__)
    parsed = [parse(f) for f in files]
    if not all(parsed) or any(set(p) != set(parsed[0]) for p in parsed):
        print("the files do not hold the same cases:", [len(p) for p in parsed])
        return 2
    n_bad = 0
    for f, p in zip(files[1:], parsed[1:]):
        bad = differences(parsed[0], p)
        n_bad += len(bad)
        print(f"{files[0]} against {f}: {len(parsed[0])} cases, " + ("equal to the criterion" if not bad else f"{len(bad)} differences"))
        for b in bad[:12]:
            print("   ", b)
    if control:
        print("control:", "the comparison fires, as it must" if n_bad else "the files AGREE: the comparison cannot fail")
        return 0 if n_bad else 1
    return 1 if n_bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
