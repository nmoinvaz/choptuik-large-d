#!/usr/bin/env python3
"""The planted test of i1153/walk_refs.py and i1153/chart2_offsets.py: a chart renewal of the h22 walk built from real records.

    cd hp && python3 i1153/chart2_take_test.py --raw ROOT --work DIR [--keep] [--mutate=nomap|nochart]

ROOT is a clone of the raw-data repository holding I1153-mm5/frontier/h22 (W50-W56 with their states, check.txt and plan
checks; chk_rp_b.py, h22_tools.py) and I1153-mac/renew_h22 (the renewal's lane_tools.py, which reads chart_map.txt). DIR
must not exist; the planted walk is built under it, from symbolic links to the real W50-W56 and these planted files:
  W57, W58   the walk's points 58 and 59 on its own chart (they were in flight when this was written): W56's record with D(K)
             and Delta the degree-5 extrapolation through points K-6 .. K-1 plus d6 = +2.0e-12 and -1.5e-12; their states
             are W56's (chart 1); planchk own-plan |F| 3e-27
  chart2     the renewal of anchors 54-59 (W53-W58): each old record with Delta + offset(K), offset(K) = 4.5e-9 + 1e-12 (K - 54),
             |F| 2e-27, its state's h scaled by 1 + 1e-3 (chart 2); chart_map.txt, renew.log ending in RENEW yes, planchk
             own-plan |F| 2e-27; then chart_map.txt and the renewal's lane_tools.py installed in the walk's folder
  W59, W60   points 60 and 61 on chart 2: Delta the degree-5 extrapolation through the references the lanes read (the map's
             records for 54-59) plus d6 = +1.0e-12 and -1.3e-12, states on chart 2
Every check.txt and check_controls.txt is written by the walk's own chk_rp_b.py and lane_tools.py (run as the lanes run them,
W57 and W58 before the map is installed), never by the code under test.

The cases and their expected verdicts, fixed before the first run:
  walk_refs.py
    P1   W57 W58 (chart 1, checked before the install)                            refs yes, exit 0
    P2   W59 W60 (chart 2, checks read the renewed anchors)                        refs yes, exit 0
    C1   W59's check read point 54's old record (LANE_MAP without 54, bar 1)       refs no: the line does not match, exit 1
    C2   W59's check read no map (every anchor's old record, bar 1)                refs no: matches the other chart, exit 1
    C3   W59's state on chart 1 (its check as P2's)                                refs no: not on one chart, exit 1
    C4   W59's check said no (bar 1e-13)                                           refs no: did not pass, exit 1
    C5   W59 without check_controls.txt                                            refs no: controls, exit 1
    C6   the installed chart_map.txt lists another record than chart2's            exit 1 (the maps differ)
  chart2_offsets.py (--renewal I1153-mm5/frontier/h22/chart2 --out <DIR>/offsets.csv)
    P3   the planted renewal: exit 0, six rows, each offset the planted 4.5e-9 + 1e-12 (K - 54) to the double, chart_old
         the walk's chart (7a3607414d9826c6), chart_new another; --verify of its own output exit 0
    C7   --verify --mutate=old                                                     exit 1 (one offset 0)
    C8   a renewed record missing                                                  exit 1
    C9   a renewed record not converged (converged false)                          exit 1
    C10  the walk's W58 record missing                                             exit 1
    C11  a renewal own-plan log missing; a renewal own-plan |F| 1e-19              exit 1 each
    C12  renew_stop.txt present; renew.log ending in RENEW no                      exit 1 each
    C13  one renewed record's state on chart 1                                     exit 1
Exit 0 when every case gives its expected verdict, 1 otherwise. The controls of the test itself: --mutate=nomap and
--mutate=nochart run walk_refs.py broken (references without the map; no one-chart test), and the test must then exit 1
(P2 and C2, or C3, give the other verdict).
"""
import json
import os
import shutil
import subprocess
import sys
import zipfile
from decimal import Decimal, getcontext
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
getcontext().prec = 60
PY = sys.executable
STEP, D_TOP = Decimal("0.00003125"), Decimal("3.0109375")
CHART1 = "7a3607414d9826c6"


def dval(k):
    return D_TOP - k * STEP


def tag(k):
    s = format(dval(k).normalize(), "f")
    return "nh3" + s[3:] + "h22w"


def q(x):
    return str(x.quantize(Decimal(1).scaleb(-49)))


def write_npz(src, dst, scale=None):
    """a copy of a state npz, its meta's h scaled by `scale` (a new chart) when given"""
    with zipfile.ZipFile(src) as z:
        names = z.namelist()
        blobs = {n: z.read(n) for n in names}
    if scale is not None:
        b = blobs["meta.npy"]
        n = 10 if b[6] == 1 else 12
        end = n + int.from_bytes(b[8:n], "little")
        meta = json.loads(b[end:].decode("utf-32-le").rstrip("\x00"))
        meta["h"] = [x * scale for x in meta["h"]]
        meta["hp"] = [x * scale for x in meta["hp"]]
        s = json.dumps(meta)
        head = "{'descr': '<U%d', 'fortran_order': False, 'shape': (), }" % len(s)
        head += " " * ((64 - (10 + len(head) + 1) % 64) % 64) + "\n"
        blobs["meta.npy"] = b"\x93NUMPY\x01\x00" + len(head).to_bytes(2, "little") + head.encode("latin1") + s.encode("utf-32-le")
    with zipfile.ZipFile(dst, "w", zipfile.ZIP_STORED) as z:
        for n in names:
            z.writestr(n, blobs[n])


def record(src_json, dst_json, D, delta, F=None, **extra):
    j = json.load(open(src_json))
    j.update(D=float(D), Delta_str=delta, Delta=float(Decimal(delta)), **extra)
    if F is not None:
        j["F"] = F
    json.dump(j, open(dst_json, "w"), indent=1)


def extrap(P, K, J):
    """Delta(K) with sixth difference J over K .. K-6, from P = {k: Delta(k)}"""
    return -sum((-1) ** k * comb(6, k) * P[K - k] for k in range(1, 7)) + Decimal(J)


def run(cmd, cwd, env=None):
    r = subprocess.run(cmd, cwd=cwd, text=True, capture_output=True, env=env)
    return r.returncode, (r.stdout + r.stderr).strip()


def lane_check(H, K, js, bar=None, lane_map=None, extra=()):
    """the lanes' walk check of point K (chk_rp_b.py with lane_tools.py d0), as lane_b6.sh runs it"""
    env = dict(os.environ)
    env.pop("LANE_MAP", None)
    if lane_map:
        env["LANE_MAP"] = lane_map
    rc, d0 = run([PY, "-I", os.path.join(H, "lane_tools.py"), "d0", str(K)], H, env)
    if rc:
        sys.exit(f"chart2_take_test: lane_tools.py d0 {K}: {d0}")
    cmd = [PY, "-I", os.path.join(H, "chk_rp_b.py"), js, d0, js[:-5] + ".npz", str(K)] + ([bar] if bar else [])
    rc, out = run(cmd + ["--wait_cap", "2"] + list(extra), H, env)
    if rc:
        sys.exit(f"chart2_take_test: chk_rp_b.py {K}: {out}")
    return out


def delta_of(p):
    return Decimal(json.load(open(p))["Delta_str"])


def build(raw, work):
    """the planted walk under work/I1153-mm5/frontier/h22; returns its path"""
    real = os.path.join(raw, "I1153-mm5", "frontier", "h22")
    H = os.path.join(work, "I1153-mm5", "frontier", "h22")
    os.makedirs(os.path.join(H, "planchk"))
    for f in ("chk_rp_b.py", "h22_tools.py"):
        shutil.copy(os.path.join(real, f), H)
    shutil.copy(os.path.join(raw, "I1153-mac", "renew_h22", "lane_tools.py"), H)   # no map: the walk's lane_tools.py
    for m in range(50, 57):
        os.symlink(os.path.join(real, f"W{m}"), os.path.join(H, f"W{m}"))
    for m in range(53, 57):
        os.symlink(os.path.join(real, "planchk", f"W{m}_pt_own.log"), os.path.join(H, "planchk", f"W{m}_pt_own.log"))
    rec = lambda k: next(os.path.join(H, f"W{k - 1}", n) for n in sorted(os.listdir(os.path.join(H, f"W{k - 1}")))  # noqa: E731
                         if n.endswith("_M320.json"))
    src = rec(57)
    P = {k: delta_of(rec(k)) for k in range(51, 58)}
    for K, J in ((58, "2.0e-12"), (59, "-1.5e-12")):           # W57, W58 on the walk's chart
        P[K] = Decimal(q(extrap(P, K, J)))
        d = os.path.join(H, f"W{K - 1}")
        os.makedirs(d)
        js = os.path.join(d, f"{tag(K)}_D{float(dval(K)):.6f}_M320.json")
        record(src, js, dval(K), q(P[K]), F=4e-27)
        os.symlink(src[:-5] + ".npz", js[:-5] + ".npz")
        open(os.path.join(H, "planchk", f"W{K - 1}_pt_own.log"), "w").write(
            f"[ 70 s] {os.path.basename(js)[:-5]}.npz: D {dval(K)} M 320 tilt True chart designed plan own; |F| 3.000e-27\n")
        open(os.path.join(d, "check.txt"), "w").write(lane_check(H, K, js) + "\n")
    # the renewal of anchors 54..59 on chart 2
    R = os.path.join(H, "chart2")
    os.makedirs(os.path.join(R, "planchk"))
    lines = ["# chart 2 of the planted h22 walk: point K, the state re-solved on it (relative to h22)"]
    new = {}
    for K in range(54, 60):
        d = os.path.join(R, f"W{K - 1}")
        os.makedirs(d)
        js = os.path.join(d, f"{tag(K)}c2_D{float(dval(K)):.6f}_M320.json")
        off = Decimal("4.5e-9") + Decimal("1e-12") * (K - 54)
        new[K] = Decimal(q(P[K] + off))
        record(rec(K), js, dval(K), q(new[K]), F=2e-27)
        write_npz(rec(K)[:-5] + ".npz", js[:-5] + ".npz", scale=1 + 1e-3)
        open(os.path.join(R, "planchk", f"W{K - 1}_pt_own.log"), "w").write(
            f"[ 70 s] {os.path.basename(js)[:-5]}.npz: D {dval(K)} M 320 tilt True chart designed plan own; |F| 2.000e-27\n")
        lines.append(f"{K} {os.path.relpath(js, H)}")
    open(os.path.join(R, "chart_map.txt"), "w").write("\n".join(lines) + "\n")
    open(os.path.join(R, "renew.log"), "w").write("2026-12-17 00:00:00 renew.sh N 60 (planted)\nRENEW yes chart planted\n")
    shutil.copy(os.path.join(R, "chart_map.txt"), os.path.join(H, "chart_map.txt"))   # the install
    # W59 and W60 on chart 2, checked by the lanes against the map
    c2npz = os.path.join(R, "W58", os.listdir(os.path.join(R, "W58"))[0].split("_M320")[0] + "_M320.npz")
    Q = {k: new.get(k, P.get(k)) for k in range(54, 60)}
    for K, J in ((60, "1.0e-12"), (61, "-1.3e-12")):
        Q[K] = Decimal(q(extrap(Q, K, J)))
        d = os.path.join(H, f"W{K - 1}")
        os.makedirs(d)
        js = os.path.join(d, f"{tag(K)}_D{float(dval(K)):.6f}_M320.json")
        record(src, js, dval(K), q(Q[K]), F=3e-27)
        shutil.copy(c2npz, js[:-5] + ".npz")
        ok = lane_check(H, K, js)
        open(os.path.join(d, "check.txt"), "w").write(ok + "\n")
        mapx = os.path.join(d, f"map_without_{K - 6}.txt")
        open(mapx, "w").write("".join(ln for ln in open(os.path.join(H, "chart_map.txt")) if not ln.startswith(f"{K - 6} ")))
        d6 = ok.split(" d6 ")[1].split()[0]
        J6 = "-6e-11" if d6.startswith("-") else "6e-11"
        c1 = lane_check(H, K, js, extra=("--plant", J6))
        c2 = lane_check(H, K, js, lane_map=mapx)
        open(os.path.join(d, "check_controls.txt"), "w").write(f"plant {J6}: {c1}\npoint {K - 6} from the old chart: {c2}\n")
    return H


def main():
    a = sys.argv[1:]
    raw = os.path.abspath(a[a.index("--raw") + 1])
    work = os.path.abspath(a[a.index("--work") + 1])
    if os.path.exists(work):
        sys.exit(f"chart2_take_test: {work} exists; give a fresh --work")
    base = os.path.join(work, "base")
    H0 = build(raw, base)
    print(f"planted walk: {H0}")
    for k in (58, 59, 60, 61):
        print(f"  W{k - 1} check.txt: {open(os.path.join(H0, f'W{k - 1}', 'check.txt')).read().strip()}")
    for k in (60, 61):
        print(f"  W{k - 1} check_controls.txt: " + " | ".join(open(os.path.join(H0, f'W{k - 1}', 'check_controls.txt')).read().splitlines()))
    n = [0]

    def case(name):
        """a fresh copy of the planted tree for one case: (raw root, h22)"""
        n[0] += 1
        root = os.path.join(work, f"case{n[0]:02d}_{name}")
        shutil.copytree(base, root, symlinks=True)
        return root, os.path.join(root, "I1153-mm5", "frontier", "h22")

    mut = [x for x in a if x.startswith("--mutate=")]
    refs = lambda H, *pts: run([PY, "-I", os.path.join(HERE, "walk_refs.py"), H, *pts, *mut], HP)  # noqa: E731
    offs = lambda root, *x: run([PY, "-I", os.path.join(HERE, "chart2_offsets.py"), "--raw", root, "--renewal",  # noqa: E731
                                 "I1153-mm5/frontier/h22/chart2", "--out", os.path.join(root, "offsets.csv"), *x], HP)
    results = []

    def judge(name, rc, out, want_rc, must=""):
        ok = rc == want_rc and must in out
        results.append(ok)
        print(f"{'ok ' if ok else 'BAD'} {name}: rc {rc} (want {want_rc}){' needs ' + repr(must) if must else ''}")
        for ln in out.splitlines()[-4:]:
            print(f"      {ln[:260]}")

    root, H = case("P1")
    judge("P1 W57 W58 on chart 1", *refs(H, "W57", "W58"), 0, "refs yes W58")
    root, H = case("P2")
    judge("P2 W59 W60 on chart 2", *refs(H, "W59", "W60"), 0, "refs yes W60")

    def recheck(H, K, **kw):
        js = os.path.join(H, f"W{K - 1}", next(f for f in os.listdir(os.path.join(H, f"W{K - 1}")) if f.endswith("_M320.json")))
        out = lane_check(H, K, js, **kw)
        open(os.path.join(H, f"W{K - 1}", "check.txt"), "w").write(out + "\n")
        return out

    root, H = case("C1")
    mapx = os.path.join(H, "W59", "map_without_54.txt")
    print("      C1 planted check: " + recheck(H, 60, bar="1", lane_map=mapx)[:200])
    judge("C1 W59's check read point 54's old record", *refs(H, "W59"), 1, "does not match")
    root, H = case("C2")
    print("      C2 planted check: " + recheck(H, 60, bar="1", lane_map=os.path.join(H, "no_map.txt"))[:200])
    judge("C2 W59's check read no map", *refs(H, "W59"), 1, "match the other chart")
    root, H = case("C3")
    w59 = os.path.join(H, "W59")
    npz = next(os.path.join(w59, f) for f in os.listdir(w59) if f.endswith("_M320.npz"))
    os.remove(npz)
    os.symlink(os.path.realpath(os.path.join(H, "W56", next(f for f in os.listdir(os.path.join(H, "W56")) if f.endswith("_M320.npz")))), npz)
    judge("C3 W59's state on chart 1", *refs(H, "W59"), 1, "not on one chart")
    root, H = case("C4")
    print("      C4 planted check: " + recheck(H, 60, bar="1e-13")[:200])
    judge("C4 W59's check said no", *refs(H, "W59"), 1, "did not pass")
    root, H = case("C5")
    os.remove(os.path.join(H, "W59", "check_controls.txt"))
    judge("C5 W59 without check_controls.txt", *refs(H, "W59"), 1, "controls")
    root, H = case("C6")
    m = open(os.path.join(H, "chart_map.txt")).read().replace("chart2/W53/", "W53/")
    os.remove(os.path.join(H, "chart_map.txt"))
    open(os.path.join(H, "chart_map.txt"), "w").write(m)
    judge("C6 the installed map differs from chart2's", *refs(H, "W59"), 1, "list different records")

    root, H = case("P3")
    rc, out = offs(root)
    rows = []
    if rc == 0:
        import csv
        rows = list(csv.DictReader(open(os.path.join(root, "offsets.csv"))))
    want = {f"W{K - 1}": repr(float(Decimal("4.5e-9") + Decimal("1e-12") * (K - 54))) for K in range(54, 60)}
    got = {r["point"]: r["offset"] for r in rows}
    c1 = {r["chart_old"] for r in rows}
    c2 = {r["chart_new"] for r in rows}
    planted = got == want and c1 == {CHART1} and len(c2) == 1 and c2 != c1
    print(f"      P3 offsets {got}; charts old {c1} new {c2}")
    judge("P3 the planted renewal (offsets equal the planted ones, two charts)", 0 if planted else 1, out, 0)
    judge("P3 --verify of its own table", *offs(root, "--verify"), 0, "verify: 90 of 90 cells")
    judge("C7 --verify --mutate=old", *offs(root, "--verify", "--mutate=old"), 1, "DIFFERS")
    root, H = case("C8")
    js = next(os.path.join(H, "chart2", "W55", f) for f in os.listdir(os.path.join(H, "chart2", "W55")) if f.endswith(".json"))
    os.remove(js)
    judge("C8 a renewed record missing", *offs(root), 1, "is missing")
    root, H = case("C9")
    js = next(os.path.join(H, "chart2", "W56", f) for f in os.listdir(os.path.join(H, "chart2", "W56")) if f.endswith(".json"))
    j = json.load(open(js))
    j["converged"] = False
    json.dump(j, open(js, "w"))
    judge("C9 a renewed record not converged", *offs(root), 1, "not converged")
    root, H = case("C10")
    shutil.rmtree(os.path.join(H, "W58"))
    os.makedirs(os.path.join(H, "W58"))
    judge("C10 the walk's W58 record missing", *offs(root), 1, "0 *_M320.json")
    root, H = case("C11a")
    os.remove(os.path.join(H, "chart2", "planchk", "W54_pt_own.log"))
    judge("C11a a renewal own-plan log missing", *offs(root), 1, "no own-plan")
    root, H = case("C11b")
    p = os.path.join(H, "chart2", "planchk", "W57_pt_own.log")
    t = open(p).read().replace("2.000e-27", "1.000e-19")
    open(p, "w").write(t)
    judge("C11b a renewal own-plan |F| 1e-19", *offs(root), 1, "above 1e-20")
    root, H = case("C12a")
    open(os.path.join(H, "chart2", "renew_stop.txt"), "w").write("planted stop\n")
    judge("C12a renew_stop.txt present", *offs(root), 1, "renew_stop.txt")
    root, H = case("C12b")
    open(os.path.join(H, "chart2", "renew.log"), "a").write("RENEW no planted\n")
    judge("C12b renew.log ending in RENEW no", *offs(root), 1, "RENEW yes")
    root, H = case("C13")
    js = next(os.path.join(H, "chart2", "W57", f) for f in os.listdir(os.path.join(H, "chart2", "W57")) if f.endswith(".npz"))
    os.remove(js)
    os.symlink(os.path.realpath(os.path.join(H, "W56", next(f for f in os.listdir(os.path.join(H, "W56")) if f.endswith("_M320.npz")))), js)
    judge("C13 one renewed state on chart 1", *offs(root), 1, "charts, not one")

    print(f"chart2_take_test: {sum(results)} of {len(results)} cases as expected")
    if "--keep" not in a:
        shutil.rmtree(work)
    sys.exit(0 if all(results) else 1)


if __name__ == "__main__":
    main()
