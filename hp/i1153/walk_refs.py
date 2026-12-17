#!/usr/bin/env python3
"""Which records a walk point's check read, and whether its check line and its chart agree with them (#1153).

The check of the h22 walk's point K (raw I1153-mm5/frontier/h22/chk_rp_b.py, the lanes' walk check) reads the points
K-1 .. K-6 through lane_tools.py jpath and writes one line to W<K-1>/check.txt: |Delta - Delta0| in full (d), Delta - Delta0,
prev = Delta(K-2) - Delta0(K-2), diff, and d6, the sixth difference of Delta over K .. K-6, where
Delta0(n) = 6 P(n-2) - 8 P(n-3) + 3 P(n-4). Points are numbered as lane_tools.py does: 0 R1fin, 1 F, 2 W, K >= 3 W<K-1>.
A chart renewal (raw I1153-mac/renew_h22/renew.sh) re-solves the anchors N-6 .. N-1 on a new chart and installs
chart_map.txt in the walk's folder; from then on jpath gives the renewed record of a point the map lists. The points before
N were checked before the install. So the references of point K are:
  K < N, or no map: every k from its own folder W<k-1>
  K >= N:           the map's record for a k it lists, its own folder for the rest
check() recomputes d (all digits), Delta - Delta0, prev, diff and d6 from those references in Decimal at 60 digits, in
chk_rp_b.py's order of operations, and compares each with the printed field. A check that read one old-chart anchor in place
of a renewed one moves d6 by about the chart offset (4.5e-9) times that anchor's weight, so its line does not match. It also
requires the point's state and its six references' states to be on one chart (export_tilted_lowD.chart_id, chart_same.py
--no_segs's fingerprint), and for the first point of each lane after a renewal (N and N + 1), check_controls.txt with the
lanes' two walk-check controls (a planted 6e-11 and point N-6 read from the old chart) each saying no.

    cd hp && python3 i1153/walk_refs.py H22 W59 [W60 ...] [--map PATH] [--mutate=nomap|nochart]
    cd hp && python3 i1153/walk_refs.py --selftest_own [--mutate=copies]

H22 is the walk's folder (<raw>/I1153-mm5/frontier/h22). --map defaults to H22/chart_map.txt when it exists; when
H22/chart2/chart_map.txt exists too, the two must list the same records. Prints "refs yes ..." or "refs no ..." per point
and exits 1 when any point is refused. The planted cases of this check are in i1153/chart2_take_test.py. --mutate breaks
it for that test's controls: nomap reads every reference from its own folder, nochart skips the one-chart test.
"""
import glob
import json
import os
import re
import sys
from decimal import Decimal, getcontext
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from export_tilted_lowD import chart_id  # noqa: E402

getcontext().prec = 60
FIXED = {0: "R1fin", 1: "F", 2: "W"}   # lane_tools.py's points 0-2; K >= 3 is W<K-1>
TOL_F = 1e-26                          # the walk's tol, as chk_rp_b.py's |F| bar
MUTATE = ""


def folder(k):
    return FIXED.get(k, f"W{k - 1}")


def point_of(name):
    """lane_tools.py's point number of a walk folder name"""
    inv = {v: k for k, v in FIXED.items()}
    if name in inv:
        return inv[name]
    m = re.fullmatch(r"W(\d+)", name)
    if not m or int(m.group(1)) < 2:
        raise SystemExit(f"walk_refs: {name} is not a walk point (R1fin, F, W, W2, W3, ...)")
    return int(m.group(1)) + 1


def own_record(h22, k):
    """the json of point k in its own folder: one *_M320.json, or several that are byte-identical copies (a point re-run
    from its last state keeps the rerun's tagged record beside its copy under the lane's name; the first of them sorted)"""
    js = sorted(glob.glob(os.path.join(h22, folder(k), "*_M320.json")))
    if not js:
        raise LookupError(f"{folder(k)} holds 0 *_M320.json records, not 1")
    if len(js) > 1:
        texts = {open(j, "rb").read() for j in js}
        if len(texts) != 1 and MUTATE != "copies":
            raise LookupError(f"{folder(k)} holds {len(js)} *_M320.json records that differ, not one record or copies")
    return js[0]


def selftest_own():
    """own_record on planted folders: one record and two identical copies are taken, two that differ are refused
    (--mutate=copies takes them, so the selftest fails); exit 0 when every case is judged as planted"""
    import tempfile
    cases = [("one", [b"{}"], True), ("copies", [b'{"a": 1}', b'{"a": 1}'], True),
             ("differ", [b'{"a": 1}', b'{"a": 2}'], False), ("none", [], False)]
    bad = 0
    with tempfile.TemporaryDirectory() as h22:
        for i, (name, texts, want) in enumerate(cases):
            k = 3 + i
            os.makedirs(os.path.join(h22, folder(k)))
            for j, t in enumerate(texts):
                with open(os.path.join(h22, folder(k), f"nh{j}{'c' * j}_D3_M320.json"), "wb") as f:
                    f.write(t)
            try:
                own_record(h22, k)
                got = True
            except LookupError:
                got = False
            print(f"selftest_own {name}: {'ok' if got == want else 'WRONG'} (taken {got}, planted {want})")
            bad += got != want
    sys.exit(1 if bad else 0)


def read_map(path, h22):
    """point -> json of a chart map ("K PATH" lines, PATH relative to the walk's folder or absolute, # starts a comment)"""
    out = {}
    for ln in open(path):
        ln = ln.split("#")[0].split()
        if ln:
            k = int(ln[0])
            if k in out:
                raise SystemExit(f"walk_refs: {path}: point {k} listed twice")
            out[k] = ln[1] if os.path.isabs(ln[1]) else os.path.join(h22, ln[1])
    return out


def load_map(h22, path=None):
    """the installed chart map (or PATH) as {point: json}, {} when there is none; it must agree with chart2's own"""
    inst = path or os.path.join(h22, "chart_map.txt")
    if not os.path.exists(inst):
        if path:
            raise SystemExit(f"walk_refs: {path} is missing")
        return {}
    m = read_map(inst, h22)
    own = os.path.join(h22, "chart2", "chart_map.txt")
    if path is None and os.path.exists(own) and read_map(own, h22) != m:
        raise SystemExit(f"walk_refs: {inst} and {own} list different records")
    return m


def refs(h22, K, cmap):
    """{k: json} of the six points K-6 .. K-1 that point K's walk check read"""
    first = max(cmap) + 1 if cmap else None
    use = bool(cmap) and K >= first and MUTATE != "nomap"
    return {k: (cmap[k] if use and k in cmap else own_record(h22, k)) for k in range(K - 6, K)}


def delta(p):
    return Decimal(json.load(open(p))["Delta_str"])


def fields(line):
    """the named fields of a check line: d, Delta-Delta0, prev, diff, d6, bar"""
    t = line.split()
    out = {"verdict": t[0]}
    for name in ("d", "Delta-Delta0", "prev", "diff", "d6", "bar"):
        if name in t[1:]:
            out[name] = t[t.index(name, 1) + 1]
    return out


def recompute(dn, P):
    """the check line's fields from point K's Delta dn and P = {k: Delta(k)} for k = K-1 .. K-6 (and K-2's references)"""
    K = max(P) + 1
    d0 = lambda n: 6 * P[n - 2] - 8 * P[n - 3] + 3 * P[n - 4]  # noqa: E731
    x = dn - d0(K)
    xp = P[K - 2] - d0(K - 2)
    d6 = dn + sum((-1) ** k * comb(6, k) * P[K - k] for k in range(1, 7))
    return {"d": str(abs(x)), "Delta-Delta0": format(x, ".6e"), "prev": format(xp, ".6e"), "diff": format(x - xp, ".3e"),
            "d6": format(d6, ".3e")}, d6


def check(h22, name, cmap):
    """(ok, message) for walk point NAME"""
    K = point_of(name)
    try:
        own = own_record(h22, K)
        rr = refs(h22, K, cmap)   # prev's Delta0(K - 2) reads K-4 .. K-6, within these six
    except LookupError as e:
        return False, f"{name}: {e}"
    for p in [own] + list(rr.values()):
        if not os.path.exists(p):
            return False, f"{name}: {p} is missing"
    j = json.load(open(own))
    ck = os.path.join(h22, folder(K), "check.txt")
    if not os.path.exists(ck):
        return False, f"{name}: no check.txt"
    lines = [ln for ln in open(ck).read().splitlines() if ln.strip()]
    if not lines:
        return False, f"{name}: check.txt is empty"
    f = fields(lines[-1])
    if f["verdict"] != "yes" or not lines[-1].startswith("yes True"):
        return False, f"{name}: its walk check did not pass: {lines[-1][:100]}"
    if "d6" not in f:
        return False, f"{name}: its check line has no d6 (a check made before chk_rp_b.py formed the sixth difference)"
    if not (j.get("converged") is True and j.get("reason") in ("tol", "floor") and j["F"] < TOL_F):
        return False, f"{name}: record not converged to the walk's tol: converged {j.get('converged')} reason {j.get('reason')} F {j.get('F')}"
    want, d6 = recompute(delta(own), {k: delta(p) for k, p in rr.items()})
    bad = [k for k in want if f.get(k) != want[k]]
    first = max(cmap) + 1 if cmap else None
    renewed = sum(1 for k, p in rr.items() if cmap.get(k) == p)
    if bad:
        # the other reference set (with the map's records where the point should have had none, or without them), for
        # the message only
        alt = {}
        if cmap:
            other = (refs(h22, K, {}) if K >= first else
                     {k: cmap[k] if k in cmap else own_record(h22, k) for k in range(K - 6, K)})
            alt, _ = recompute(delta(own), {k: delta(p) for k, p in other.items()})
        hint = (" (they match the other chart's records)" if alt and all(f.get(k) == alt[k] for k in alt) else "")
        return False, (f"{name}: its check line does not match the records it should have read ({renewed} of 6 renewed): "
                       + "; ".join(f"{k} {f.get(k)} printed, {want[k]} from the records" for k in bad) + hint)
    if abs(d6) > Decimal(f.get("bar", "5e-11")):
        return False, f"{name}: d6 {d6:.3e} above the bar {f.get('bar')}"
    charts = {p: chart_id(p[:-len(".json")] + ".npz") for p in [own] + list(rr.values())}
    if len(set(charts.values())) != 1 and MUTATE != "nochart":
        return False, (f"{name}: the point and its six references are not on one chart: "
                       + ", ".join(f"{os.path.relpath(p, h22)} {c}" for p, c in charts.items()))
    if cmap and K in (first, first + 1):
        cc = os.path.join(h22, folder(K), "check_controls.txt")
        cl = [ln for ln in open(cc).read().splitlines() if ln.strip()] if os.path.exists(cc) else []
        if len(cl) != 2 or not all(ln.split(": ", 1)[-1].startswith("no") for ln in cl):
            return False, f"{name}: the first point of its lane after the renewal needs both walk-check controls to say no: {cl}"
    return True, (f"{name}: point {K}, chart {charts[own]}, references {K - 6}..{K - 1} ({renewed} of them renewed), "
                  f"check line matches (d6 {want['d6']}, Delta-Delta0 {want['Delta-Delta0']})")


def main():
    global MUTATE
    args = sys.argv[1:]
    MUTATE = next((a.split("=", 1)[1] for a in args if a.startswith("--mutate=")), "")
    args = [a for a in args if not a.startswith("--mutate=")]
    if args == ["--selftest_own"]:
        selftest_own()
    mp = None
    if "--map" in args:
        i = args.index("--map")
        mp = args[i + 1]
        del args[i:i + 2]
    if len(args) < 2:
        raise SystemExit(__doc__)
    h22 = os.path.abspath(args[0])
    cmap = load_map(h22, mp)
    bad = 0
    for name in args[1:]:
        ok, msg = check(h22, name, cmap)
        print("refs", "yes" if ok else "no", msg)
        bad += not ok
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
