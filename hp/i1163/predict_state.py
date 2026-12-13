#!/usr/bin/env python3
"""#1163: a predicted form-S state at D 20000 or D 50000 from released states at smaller D, as an eight-part state file.

    python3 -I predict_state.py build --raw=DIR --target=20000|50000 --out=P.npz [--blocks=P_blocks.csv] [--mutate=deg1]
    python3 -I predict_state.py selftest --raw=DIR --state=R.npz [--mutate=entry]            (A2)
    python3 -I predict_state.py compare --raw=DIR --target=20000|50000 --pred=P.npz --ref=heldout.csv [--refp1=...]
        [--hindcast=hindcast.csv] [--control=deg1.npz] [--out=compare]                       (A1)
    python3 -I predict_state.py perturb --raw=DIR --state=P.npz --block=n0p --rel=1e-6 --out=Pd.npz

DIR holds the input states in common.py's layout (I1098-mac-a/ladder_records/D*/..., I1162-mac/states/D*_tail/...).

The state is built the way #1162's heldout.py and hindcast.py predict blocks (fit.py, copied from hp/i1162/fit.py):
each block's scaled values as a polynomial in u = 1/n through the inputs' blocks, at 160 digits, degree 2 where three
inputs reach (fit.fit). Inputs: D 50000 from D 10000, 20000, 32000 (#1162's issue set); D 20000 from D 6666, 8000,
10000 (the three nearest ladder records below it). p1's harmonics 15-23 exist only in the h23 records, so D 50000's come
from D 10000 and 20000 at degree 1. D 20000's node 4 (blocks n4p, n4m, n4c and x4) has one input at D >= 10000, too
few for a fit: they are the released state's own values (an oracle, marked in the blocks csv). The state's meta is the
target D's released state's, with node 4's position and its segment's Taylor points (segs[3], an affine map) moved to the
predicted x4 where x4 is predicted. p1 is the nearest input's samples plus the change of harmonics 1-23 (its higher
harmonics are 1e-60 noise), so a state built from itself is itself bit for bit. Unscaling is form_s.scale_s's inverse:
odd fields v = y / sqrt(n), even ones v = 1 + y / n, Delta as is.
"""
import csv
import json
import os
import sys

import mpmath as mp
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as cm  # noqa: E402
import fit  # noqa: E402

KMAX = 23
NIN = 3
TARGETS = {
    "20000": dict(D="20000.0", inputs=["6666.0", "8000.0", "10000.0"], variant="ladder", oracle_n4=True),
    "50000": dict(D="50000.0", inputs=["10000.0", "20000.0", "32000.0"], variant="issue", oracle_n4=False),
}
META_KEEP = ("D", "D_str", "M", "nodes", "kt", "kc", "ks", "hmob", "form", "parts", "segs", "plan_tol", "xl")


def opt(name, default=None):
    for a in sys.argv[1:]:
        if a.startswith(f"--{name}="):
            return a.split("=", 1)[1]
    return default


def maxabs(v):
    return max(abs(x) for x in v)


def expand8(v):
    """eight float64 parts of each mp number: part q is the float of what the earlier parts leave"""
    parts = [np.zeros(len(v)) for _ in range(8)]
    for i, x in enumerate(v):
        r = mp.mpf(x)
        for q in range(8):
            f = float(r)
            parts[q][i] = f
            r -= mp.mpf(f)
    return parts


def write_state(path, z, meta):
    """octo_corrector.save_o's file: zh, zl, z2..z7 and meta"""
    p = expand8(z)
    np.savez(path, zh=p[0], zl=p[1], z2=p[2], z3=p[3], z4=p[4], z5=p[5], z6=p[6], z7=p[7], meta=json.dumps(meta))


def load_state(path):
    """(z as mp numbers, meta, parts) of a state file"""
    parts, meta = cm.hv.load(path)
    z = [mp.fsum([mp.mpf(float(p[i])) for p in parts]) for i in range(len(parts[0]))]
    return z, meta, parts


def read_states(raw):
    S = [s for s in cm.read_all(raw) if s["M"] == 48]
    fit.add_harmonics(S, KMAX)
    return S


def released(S, D_str):
    """the target D's released state: the highest h at that D"""
    return max((s for s in S if s["D_str"] == D_str), key=lambda s: s["h"])


def build(S, tg, deg=2, force=None):
    """(z, meta, rows): z the predicted vector (mp numbers), meta its file's, rows one dict per block.
    force: a state to build from alone, at degree 0 (A2's rebuild of a state from itself)"""
    R = force if force is not None else tg["R"]
    M, K = R["M"], R["K"]
    n_t = R["n"]
    ut = 1 / n_t
    g = fit.block_slices(M, K)
    names = fit.block_names(M, K, KMAX, with_x=True)
    if force is not None:
        names = [m for m in names if not (m.startswith("p1_k") and int(m[4:]) not in force["ck"])]
    tgt = dict(D_str=tg["D"], n=n_t)
    y, rows = {}, []
    for name in names:
        if force is not None:
            ins, how = [force], "self"
        elif tg["oracle_n4"] and (name.startswith("n4") or name == "x4"):
            ins, how = [], "oracle"
        else:
            ins = fit.inputs_for(S, name, tgt, tg["variant"])
            if tg["variant"] == "ladder":
                ins = ins[-NIN:]
            how = "fit"
        if how == "oracle":
            y[name], spr, d = fit.values(R, name, g), None, None
        else:
            d = 0 if force is not None else min(deg, len(ins) - 1)
            y[name], spr = fit.fit([s["n"] for s in ins], [fit.values(s, name, g) for s in ins], ut, d)
        rows.append(dict(block=name, how=how, deg=d, inputs=" ".join(s["D_str"][:-2] for s in ins),
                         spread=None if spr is None else maxabs(spr)))
    sq, sq_in = mp.sqrt(n_t), None
    z = list(R["z"])
    for name in names:
        if name.startswith("p1_k") or name == "x4":
            continue
        if name == "Delta":
            z[-1] = y[name][0]
            continue
        a, b = g[name]
        for i in range(a, b):
            z[i] = y[name][i - a] / sq if cm.is_odd(name) else 1 + y[name][i - a] / n_t
    # p1: the nearest input's samples plus the change of harmonics 1..KMAX
    pool = [force] if force is not None else fit.inputs_for(S, f"p1_k{KMAX}", tgt, tg["variant"])
    base = pool[-1]
    N = 2 * M
    dz = [mp.mpf(0)] * M
    for k in range(1, KMAX + 1, 2):
        if f"p1_k{k}" not in y:
            continue
        ap, bp = y[f"p1_k{k}"]
        ab, bb = base["ck"][k]
        sq_in = mp.sqrt(base["n"])
        da, db = ap / sq - ab / sq_in, bp / sq - bb / sq_in
        for j in range(M):
            th = 2 * mp.pi * j / N
            dz[j] += da * mp.cos(k * th) + db * mp.sin(k * th)
    for j in range(M):
        z[j] = base["z"][j] + dz[j]
    meta = {k: R["meta"][k] for k in META_KEEP if k in R["meta"]}
    meta = json.loads(json.dumps(meta))
    if not (tg["oracle_n4"] and force is None):
        x4 = float(y["x4"][0])
        old, x3 = float(meta["nodes"][4]), float(meta["nodes"][3])
        if x4 != old:
            seg = meta["segs"][3]
            if seg[0] != x3 or abs(seg[-1] - old) > 1e-12:
                raise SystemExit(f"segs[3] runs {seg[0]} to {seg[-1]}, not node 3 {x3} to node 4 {old}")
            f = (x4 - x3) / (old - x3)
            meta["segs"][3] = [x3 + (p - x3) * f for p in seg[:-1]] + [x4]
            meta["nodes"][4] = x4
            meta["xl"] = x4
    meta.update(kfreeze=13, held="p1 harmonics 13-23 as predicted", source="hp/i1163/predict_state.py",
                predicted_for=tg["D"], inputs=tg["inputs"], degree=deg if force is None else 0,
                oracle_node4=bool(tg["oracle_n4"] and force is None), template=os.path.basename(R["path"]))
    return z, meta, rows


def blocks_vs_R(z, meta, parts, R, names):
    """block -> (err_abs, err_rel, |R| max) of the state against R, in scaled units; p1 per harmonic as p1_k<k>"""
    M, K, n = R["M"], R["K"], R["n"]
    g = fit.block_slices(M, K)
    y = cm.scale(z, n, M, K)
    sq = mp.sqrt(n)
    ck = {k: (a * sq, b * sq) for k, (a, b) in cm.hv.coeffs(parts, M, list(range(1, KMAX + 1, 2))).items()}
    out = {}
    for name in names:
        if name.startswith("p1_k") and int(name[4:]) not in R["ck"]:
            continue
        if name.startswith("p1_k"):
            k = int(name[4:])
            P, T = list(ck[k]), list(R["ck"][k])
        elif name == "x4":
            P, T = [mp.mpf(meta["nodes"][4])], [mp.mpf(R["meta"]["nodes"][4])]
        else:
            a, b = g[name]
            P, T = y[a:b], R["y"][a:b]
        e = maxabs([p - t for p, t in zip(P, T)])
        out[name] = (e, e / maxabs(T), maxabs(T))
    return out


def cmd_build(S):
    tg = dict(TARGETS[opt("target")])
    tg["R"] = released(S, tg["D"])
    deg = 1 if opt("mutate") == "deg1" else 2
    z, meta, rows = build(S, tg, deg)
    write_state(opt("out"), z, meta)
    z2, meta2, parts = load_state(opt("out"))
    names = fit.block_names(tg["R"]["M"], tg["R"]["K"], KMAX, with_x=True)
    err = blocks_vs_R(z2, meta2, parts, tg["R"], names)
    path = opt("blocks")
    if path:
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["block", "how", "deg", "inputs", "stated_spread", "err_abs_vs_R", "err_rel_vs_R"])
            for r in rows:
                e = err.get(r["block"])
                w.writerow([r["block"], r["how"], r["deg"], r["inputs"],
                            mp.nstr(r["spread"], 6) if r["spread"] is not None else "",
                            mp.nstr(e[0], 6) if e else "", mp.nstr(e[1], 6) if e else ""])
    print(f"built {opt('out')}: D {tg['D']}, template {os.path.basename(tg['R']['path'])}, degree {deg}")
    for r in rows:
        if r["how"] == "oracle" or r["deg"] != deg:
            print(f"    {r['block']}: {r['how']}, degree {r['deg']}, inputs {r['inputs'] or '-'}")
    worst = max(err.items(), key=lambda kv: kv[1][1])
    print(f"    worst block against the released state: {worst[0]} {mp.nstr(worst[1][1], 4)} relative")


def cmd_selftest(S):
    """A2: the state rebuilt from itself differs from it in no entry by more than 1e-100"""
    path = opt("state")
    z0, meta0, _ = load_state(path)
    R = next(s for s in S if os.path.abspath(s["path"]) == os.path.abspath(path))
    tg = dict(D=R["D_str"], inputs=[R["D_str"]], variant="ladder", oracle_n4=False, R=R)
    z, meta, _ = build(S, tg, 0, force=R)
    if opt("mutate") == "entry":
        z[100] += mp.mpf("1e-6")
    out = os.path.join(os.environ.get("TMPDIR", "/tmp"), "selftest_i1163.npz")
    write_state(out, z, meta)
    z1, meta1, _ = load_state(out)
    os.remove(out)
    worst = max(abs(a - b) for a, b in zip(z0, z1))
    rel = max(abs(a - b) / abs(a) for a, b in zip(z0, z1) if a != 0)
    same_meta = all(meta0[k] == meta1[k] for k in META_KEEP if k in meta0)
    ok = worst <= mp.mpf("1e-100") and same_meta
    print(f"A2 {os.path.basename(path)}: max |entry difference| {mp.nstr(worst, 4)}, relative {mp.nstr(rel, 4)} "
          f"(bar 1e-100), layout meta equal: {same_meta}: {'pass' if ok else 'FAIL'}"
          f"{' (mutation: entry 100 + 1e-6)' if opt('mutate') == 'entry' else ''}")
    sys.exit(0 if ok else 1)


def digits_ok(mine, ref_str):
    """mine agrees with the csv's six printed digits: within half a unit of the last one (a tolerance of 1e-3 of it)"""
    ref = mp.mpf(ref_str)
    if ref == 0:
        return abs(mine) < mp.mpf("1e-30")
    unit = mp.mpf(10) ** (int(mp.floor(mp.log10(abs(ref)))) - 5)
    return abs(mine - ref) <= unit * mp.mpf("0.5005")


def cmd_compare(S):
    """A1: the blocks' errors of the built state against the released one, to the six digits of #1162's csv rows"""
    tg = dict(TARGETS[opt("target")])
    R = released(S, tg["D"])
    z, meta, parts = load_state(opt("pred"))
    names = fit.block_names(R["M"], R["K"], KMAX, with_x=True)
    err = blocks_vs_R(z, meta, parts, R, names)
    ref = {}
    if tg["D"] == "50000.0":
        for r in csv.DictReader(open(opt("ref"))):
            if r["target"] == "50000.0" and r["set"] == "issue" and r["deg"] == "2" and r["err_abs"]:
                ref[r["block"]] = (r["err_abs"], r["err_rel"])
        # p1 over the harmonics #1162 predicted: 1..13 (15 and 17 had two inputs, too few for degree 2)
        ks13 = [f"p1_k{k}" for k in range(1, 14, 2)]
        e = max(err[n][0] for n in ks13)
        mine = {"p1": (e, e / max(err[n][2] for n in ks13))}
        for b in ref:
            if b != "p1":
                mine[b] = err[b][:2]
    else:
        for r in csv.DictReader(open(opt("hindcast"))):
            if r["target"] == "20000" and r["deg"] == "2":
                ref[r["block"]] = (r["err_abs"], r["err_rel"])
        mine = {b: err[b][:2] for b in ref if b in err}
    rows, bad = [], []
    for b, (ea, er) in ref.items():
        if b not in mine:
            bad.append(b)
            continue
        ok = digits_ok(mine[b][0], ea) and digits_ok(mine[b][1], er)
        rows.append([b, ea, mp.nstr(mine[b][0], 6), er, mp.nstr(mine[b][1], 6), int(ok)])
        if not ok:
            bad.append(b)
    ctrl = None
    if opt("control"):
        zc, mc, pc_ = load_state(opt("control"))
        ec = blocks_vs_R(zc, mc, pc_, R, names)
        if tg["D"] == "50000.0":
            e = max(ec[n][0] for n in ks13)
            minec = {"p1": (e, e / max(ec[n][2] for n in ks13))}
            for b in ref:
                if b != "p1":
                    minec[b] = ec[b][:2]
        else:
            minec = {b: ec[b][:2] for b in ref if b in ec}
        ctrl = {b: minec[b][0] / mp.mpf(ref[b][0]) for b in ref if b in minec}
    out = opt("out", "compare")
    with open(out + ".csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["block", "ref_err_abs", "err_abs", "ref_err_rel", "err_rel", "agree_6_digits"])
        w.writerows(rows)
    print(f"A1 target D {tg['D'][:-2]}: {len(rows) - len(bad)} of {len(ref)} blocks agree with the csv's six digits"
          f"{'' if not bad else '; differ: ' + ' '.join(bad)}")
    if ctrl is not None:
        fired = sorted(b for b, r in ctrl.items() if r >= 10)
        print(f"control (degree 1): error at least 10x the reference in {len(fired)} of {len(ctrl)} blocks"
              f"{'' if len(fired) == len(ctrl) else '; not: ' + ' '.join(sorted(set(ctrl) - set(fired)))}; "
              f"smallest ratio {mp.nstr(min(ctrl.values()), 4)}")
        ok = not bad and len(fired) >= min(20, len(ctrl))
    else:
        ok = not bad
    print("A1:", "pass" if ok else "FAIL")
    sys.exit(0 if ok else 1)


def cmd_perturb(S):
    """B3's control state: one entry of a block moved by rel times the block's largest scaled value"""
    z, meta, parts = load_state(opt("state"))
    M, K = 48, 5
    name, rel = opt("block"), mp.mpf(opt("rel"))
    n = mp.mpf(meta["D_str"]) - 2
    a, b = fit.block_slices(M, K)[name]
    y = cm.scale(z, n, M, K)
    i = max(range(a, b), key=lambda j: abs(y[j]))
    dy = rel * abs(y[i])
    z[i] += dy / mp.sqrt(n) if cm.is_odd(name) else dy / n
    meta = dict(meta, perturbed=dict(block=name, entry=i - a, rel=opt("rel"), scaled_delta=mp.nstr(dy, 8)))
    write_state(opt("out"), z, meta)
    print(f"{opt('out')}: {name}[{i - a}] moved by {mp.nstr(dy, 6)} (scaled units, {opt('rel')} of the block's largest)")


def main():
    mp.mp.dps = cm.DPS
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd not in ("build", "selftest", "compare", "perturb") or opt("raw") is None:
        raise SystemExit(__doc__)
    S = read_states(opt("raw"))
    {"build": cmd_build, "selftest": cmd_selftest, "compare": cmd_compare, "perturb": cmd_perturb}[cmd](S)


if __name__ == "__main__":
    main()
