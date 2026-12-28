#!/usr/bin/env python3
"""far_box_ends_faults.py: planted faults against far_box_ends.py and far_box_cone.py (#89, proof/A_far_box_ends_review.md section 5)

    far_box_ends_faults.py run --data=DIR --tmp=DIR [--full --c175=CENTER.json] [--mutate=baseline|expect]
    far_box_ends_faults.py cone --data=DIR --tmp=DIR                      the cone program's faults

DIR holds c90_73_90_100.npz, c90_73r_90_100.npz (and box5_poly.json for --full) of the task folder; CENTER.json is nk_point.py's saved center at D 175 (raw-data folder of #89 boxjoin, centers/c175.json); POLY.json is a polynomial of rho 41/1024 on the box [1/173, 1/98] (the stand-in
test_poly7.json). Every fault is run through the author's program as a subprocess in a copy of solver/inner_conv made of symbolic links (so a record can be changed in the copy only).
A fault is CAUGHT when the program exits 1 (a FAIL or a REFUSED line), NOT CAUGHT when it exits 0 although the fault is a fault. The baseline (no fault) must exit 0.
Each fault has the outcome this review found (EXPECT): a program that behaves otherwise exits this script with 1 and a FAIL line. --mutate=baseline moves omega of the baseline's new
center by 1e-9 (the baseline must then fail); --mutate=expect flips every EXPECT (the faults must then differ from it). No 80-bit type is used (ARM Macs run it). Run from solver/inner_conv."""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable
FAILS = []
MUT = [None]


def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()


def say(ok, msg):
    if not ok: FAILS.append(msg)
    print(("ok   " if ok else "FAIL ") + msg, flush=True)


def mirror(tmp):
    """a copy of this directory made of symbolic links, with data/ a real directory of links, so that a file of data/ can be replaced in the copy. It sits at <tmp>/repo/solver/inner_conv
    with links to the other directories of the repository (hp/ and the rest of solver/), because the programs find them by relative paths"""
    root = os.path.abspath(os.path.join(HERE, "..", "..")); base = os.path.join(tmp, "repo"); shutil.rmtree(base, ignore_errors=True); d = os.path.join(base, "solver", "inner_conv"); os.makedirs(os.path.join(d, "data"))
    for f in os.listdir(root):
        if f not in ("solver", ".git"): os.symlink(os.path.join(root, f), os.path.join(base, f))
    for f in os.listdir(os.path.join(root, "solver")):
        if f != "inner_conv": os.symlink(os.path.join(root, "solver", f), os.path.join(base, "solver", f))
    for f in os.listdir(HERE):
        if os.path.isfile(os.path.join(HERE, f)): os.symlink(os.path.join(HERE, f), os.path.join(d, f))
    for f in os.listdir(os.path.join(HERE, "data")): os.symlink(os.path.join(HERE, "data", f), os.path.join(d, "data", f))
    return d


def replace_data(d, name, text):
    p = os.path.join(d, "data", name); os.remove(p); open(p, "w").write(text)


def run(d, args):
    r = subprocess.run([PY, os.path.join(d, "far_box_ends.py"), *args], cwd=d, capture_output=True, text=True, timeout=1800)
    out = (r.stdout + r.stderr).strip().splitlines()
    key = [l for l in out if l.startswith(("FAIL", "ok", "exit")) or "REFUSED" in l or "Traceback" in l or "Error" in l]
    return r.returncode, (" | ".join(l.strip()[:200] for l in key[-3:]) if key else (out[-1][:200] if out else ""))


def spec(path, new, ends):
    json.dump(dict(new=new, ends=ends), open(path, "w"), indent=1)


def end98(c_new, c_old, sha_new=True, declared=None, e="1/98"):
    cn = dict(c_new); co = dict(c_old)
    if not sha_new: cn.pop("sha256", None)
    return dict(label=e, e=e, old="d100", new_center=cn, old_center=co, old_declared=declared if declared is not None else {"J": 90, "M": 33, "J0": 90, "lam": 0.7999691981405367})


def report(name, honest, fault, expect_caught, what):
    """honest: (code, line) of the run with the truth declared, or None; fault: (code, line) of the run with the fault"""
    caught = fault[0] != 0; want = (not expect_caught) if MUT[0] == "expect" else expect_caught
    tag = "CAUGHT" if caught else "NOT CAUGHT"
    say(caught == want, f"{name}: {tag} (exit {fault[0]}); {what}; program: {fault[1]}" + (f"; honest run: exit {honest[0]}, {honest[1]}" if honest else ""))


def mkrec(tmp, name, poly, r, J=90, M=29, J0=90, lam=0.8, box=("1/173", "1/98"), nodes=None):
    """a planted box record (far_box_record.py's layout) for the center file poly: the closing numbers are stand-ins that pass its checks, the rest is what the caller sets"""
    path = os.path.join(tmp, f"rec_{name}.json")
    json.dump(dict(kind="far_box_record", poly_sha256=sha(poly), e_box=list(box), rho="1/25", rho_l1="41/1024", J=J, M=M, J0=J0, lam=lam, Z=0.7, C=1.0e9, R=1.0e-17, r=float(r), margin=2.0,
                   constants={}, plan_sha256="0" * 64, node_centers=nodes or {}, code={}), open(path, "w"), indent=1)
    return path


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("cmd"); ap.add_argument("--data"); ap.add_argument("--poly7"); ap.add_argument("--tmp", default="/tmp"); ap.add_argument("--full", action="store_true"); ap.add_argument("--c175"); ap.add_argument("--mutate")
    a = ap.parse_intermixed_args(); MUT[0] = a.mutate
    if a.cmd not in ("run", "cone") or a.mutate not in (None, "baseline", "expect"): print(__doc__); return 2
    if a.cmd == "cone": return cone_faults(os.path.expanduser(a.data), os.path.expanduser(a.tmp))
    data = os.path.expanduser(a.data); tmp = os.path.expanduser(a.tmp); os.makedirs(tmp, exist_ok=True); d = mirror(tmp)
    c73r, c73 = os.path.join(data, "c90_73r_90_100.npz"), os.path.join(data, "c90_73_90_100.npz")
    conv = lambda p: dict(kind="conv", path=p, sha256=sha(p)); sp = os.path.join(tmp, "spec.json")
    z = np.load(c73r); base_new = conv(c73r)
    if MUT[0] == "baseline":
        x = z["x"].copy(); x[-1] += 1e-9; p = os.path.join(tmp, "base_shifted.npz"); np.savez(p, M=z["M"], J=z["J"], rho=z["rho"], e=z["e"], x=x); base_new = conv(p)
    old_ok = end98(conv(c73r), conv(c73r)); R = lambda name, poly, r, **kw: dict(record=mkrec(tmp, name, poly, r, **kw))
    spec(sp, R("base", base_new["path"], 2e-15), [end98(base_new, conv(c73r))]); base = run(d, ["ends", sp]); say(base[0] == 0, f"baseline (new = old = c90_73r, record r 2e-15): exit {base[0]}; {base[1]}")
    # E1 the declared block: the record holds M 29 and r 6e-14; the spec declares M 33 (the declaration is the caller's, the block is the box proof's)
    rec29 = R("m29", c73r, 6e-14); spec(sp, rec29, [old_ok]); h = run(d, ["ends", sp]); spec(sp, dict(rec29, M=33), [old_ok]); f = run(d, ["ends", sp])
    report("E1 block M 33 declared where the box record has M 29 (r_new 6e-14)", h, f, True, "kappa 1.6008 against 1.0; the block is the record's")
    # E2 lambda
    rl7 = R("l7", c73r, 7e-14, lam=0.7, M=33); spec(sp, rl7, [old_ok]); h = run(d, ["ends", sp]); spec(sp, dict(rl7, lam=0.8), [old_ok]); f = run(d, ["ends", sp])
    report("E2 lambda declared 0.8 where the box record has 0.7 (r_new 7e-14)", h, f, True, "kappa follows the record's lambda")
    # E3 r_new
    rr = R("r6e13", c73r, 6e-13); spec(sp, rr, [old_ok]); h = run(d, ["ends", sp]); spec(sp, dict(rr, r="2e-15"), [old_ok]); f = run(d, ["ends", sp]); spec(sp, rr, [old_ok]); g = run(d, ["ends", sp, "--rnew=2e-15"])
    report("E3 r_new declared 2e-15 where the box record's radius is 6e-13", h, f, True, "r_new is the record's")
    report("E3b the same by --rnew=2e-15 on the command line", h, g, True, "r_new is the record's")
    # E4 a record from another run: the join record names the unrefined center and its hash
    d2 = mirror(os.path.join(tmp, "tampered")); txt = open(os.path.join(HERE, "data", "far_weighted_join.csv")).read(); txt = txt.replace("c90_73r_90_100.npz", "c90_73_90_100.npz").replace(sha(c73r), sha(c73))
    replace_data(d2, "far_weighted_join.csv", txt); spec(sp, R("base", base_new["path"], 2e-15), [end98(base_new, conv(c73r))]); h = run(d, ["ends", sp])
    spec(sp, R("c73", c73, 2e-15), [end98(conv(c73), conv(c73), declared={"J": 90, "M": 33, "J0": 90, "lam": 0.7999691981405367})]); f = run(d2, ["ends", sp])
    report("E4 data/far_weighted_join.csv names c90_73 (the unrefined center, 4.6e-13 from the proof's) and its hash", h, f, True, "the old center's anchor is in the code (D100: sha256, Z, a_dag, lambda)")
    # E5 a center that is not close (solution 2 stands in as omega 4.2)
    x = z["x"].copy(); x[-1] = 4.2; p = os.path.join(tmp, "sol2_standin.npz"); np.savez(p, M=z["M"], J=z["J"], rho=z["rho"], e=z["e"], x=x)
    spec(sp, R("sol2", p, 2e-15), [end98(dict(kind="conv", path=p), conv(c73r))]); f = run(d, ["ends", sp]); report("E5 a center of another solution (omega 4.2, the same Y)", None, f, True, "the distance is 0.6")
    # E6 e at the end
    spec(sp, R("base", base_new["path"], 2e-15), [end98(base_new, conv(c73r), e="1/100")]); f = run(d, ["ends", sp]); report("E6 e = 1/100 at the D 100 end (the files are at 1/98)", None, f, True, "the conv state's own e is checked")
    # E7 the new center as a polynomial: equal to c90_73r at s = +1, a slope in omega; read with the reversed variable and with D in place of e
    cheb_poly = poly_from_state(z, os.path.join(tmp, "poly_flat.json"), w1=1e-3, sign=+1); rev_poly = poly_from_state(z, os.path.join(tmp, "poly_rev.json"), w1=1e-3, sign=-1)
    pk = dict(kind="nk_poly", box=["1/173", "1/98"])
    spec(sp, R("flat", cheb_poly, 2e-15), [end98(dict(pk, path=cheb_poly), conv(c73r), sha_new=False)]); h = run(d, ["ends", sp])
    spec(sp, R("rev", rev_poly, 2e-15), [end98(dict(pk, path=rev_poly), conv(c73r), sha_new=False)]); f = run(d, ["ends", sp]); report("E7a the polynomial with its odd terms' signs reversed ([-1, 1] reversed; its record holds its own hash)", h, f, True, "the other end of the box is read")
    spec(sp, R("flat", cheb_poly, 2e-15), [end98(dict(kind="nk_poly", box=["100", "175"], path=cheb_poly), conv(c73r), sha_new=False)]); f = run(d, ["ends", sp]); report("E7b the box given in D in place of e", h, f, True, "the box is not the record's e-box")
    spec(sp, R("flat", cheb_poly, 2e-15), [end98(dict(kind="nk_poly", box=["1/173", "1/100"], path=cheb_poly), conv(c73r), sha_new=False)]); f = run(d, ["ends", sp]); report("E7c the box declared [1/173, 1/100] for a polynomial made for [1/173, 1/98]", h, f, True, "the box is not the record's e-box")
    # E8 the new center is another file than the box record's
    p2 = os.path.join(tmp, "poly_other.json"); poly_from_state(z, p2, w1=1e-3, sign=+1, bump=1e-3)
    spec(sp, R("flat", cheb_poly, 2e-15), [end98(dict(pk, path=p2), conv(c73r), sha_new=False)]); f = run(d, ["ends", sp])
    spec(sp, R("other", p2, 2e-15), [end98(dict(pk, path=p2, sha256="0" * 64), conv(c73r))]); g = run(d, ["ends", sp])
    report("E8a a polynomial of another run (equal to the box's at the end only), the record names the box's", h, f, True, "the center file's sha256 is not the record's")
    report("E8b the same file named with a wrong hash in the spec", None, g, True, "a hash that does not fit is refused")
    # E10 an end outside the record's e-box; E11 no record in the spec; E12 a record with a changed number
    spec(sp, R("base", base_new["path"], 2e-15, box=("1/173", "1/100")), [end98(base_new, conv(c73r))]); f = run(d, ["ends", sp]); report("E10 the end e = 1/98 outside the record's e-box [1/173, 1/100]", None, f, True, "the end is not in the box")
    spec(sp, dict(rho="41/1024", J=90, M=29, J0=90, lam=0.8, r="2e-15"), [end98(base_new, conv(c73r))]); f = run(d, ["ends", sp]); report("E11 a spec with the new proof's numbers and no record", None, f, True, "the block, lambda and r_new are the box proof's")
    rj = json.load(open(R("base", base_new["path"], 2e-15)["record"])); rj["r"] = 1e-17; q = os.path.join(tmp, "rec_small_r.json"); json.dump(rj, open(q, "w")); spec(sp, dict(record=q), [end98(base_new, conv(c73r))]); f = run(d, ["ends", sp])
    report("E12 a record whose r is below 2 R / (1 - Z)", None, f, True, "the closing test is rechecked on the record's numbers")
    if a.full:
        d5 = mirror(os.path.join(tmp, "tampered5")); rec = json.load(open(os.path.join(HERE, "data", "nk_box5.json"))); rec["Z"] = "0.8261"; rec["C"] = "5.66e+09"; replace_data(d5, "nk_box5.json", json.dumps(rec))
        c175 = os.path.expanduser(a.c175)
        spec(sp, R("c175", c175, 3e-13, box=("1/198", "1/173")), [dict(label="1/173", e="1/173", old="box5", new_center=dict(kind="nk_json", path=c175), old_center=dict(kind="nk_poly", path=os.path.join(data, "box5_poly.json"), sha256=sha(os.path.join(data, "box5_poly.json")), box=["1/198", "1/173"]), old_declared={"rho": "41/1024"})])
        h = run(d, ["ends", sp]); f = run(d5, ["ends", sp]); report("E9 data/nk_box5.json with the Z and C of box 4 (same polynomial, same omega coefficients), r_new 3e-13", h, f, True, "the record is anchored by its sha256 and its numbers")
    print("exit", 1 if FAILS else 0); return 1 if FAILS else 0


def run_cone(args):
    r = subprocess.run([PY, os.path.join(HERE, "far_box_cone.py"), *args], cwd=HERE, capture_output=True, text=True, timeout=3000); out = (r.stdout + r.stderr).strip().splitlines()
    key = [l for l in out if "defect" in l or l.startswith(("PASS", "FAIL")) or "REFUSED" in l or "Traceback" in l]
    return r.returncode, " | ".join(l.strip()[-260:] for l in key[-3:])


def cone_faults(data, tmp):
    """C1 the polynomial read with s reversed, C2 the box declared [1/173, 1/100], C3 a perturbation of omega that vanishes at the three sample points the defect check once used. The stand-in polynomial
    (7 Chebyshev terms) is made from the state c90_73r of the data folder, and each polynomial has a record that holds its own hash, so a fault is caught by the cone's own checks"""
    os.makedirs(tmp, exist_ok=True); z = np.load(os.path.join(data, "c90_73r_90_100.npz")); poly7 = poly_from_state(z, os.path.join(tmp, "poly7.json"), w1=1e-3, sign=+1, pad=7)
    o = json.load(open(poly7)); box = "--box=1/173,1/98"; common = ["--sub=16", "--maxdepth=0", "--procs=3"]
    rec = lambda name, poly, **kw: "--record=" + mkrec(tmp, "cone_" + name, poly, 1e-14, **kw)
    h = run_cone(["run", poly7, rec("base", poly7), *common])
    say(h[0] == 0, f"baseline (the stand-in polynomial of 7 terms, 16 pieces, its record): exit {h[0]}; {h[1]}")
    rev = dict(o, w=[v if m % 2 == 0 else repr(-float(v)) for m, v in enumerate(o["w"])], Y=[y if m % 2 == 0 else [[v[0], v[1], -v[2], -v[3], -v[4], -v[5]] for v in y] for m, y in enumerate(o["Y"])]); p1 = os.path.join(tmp, "poly_rev.json"); json.dump(rev, open(p1, "w"))
    f = run_cone(["run", p1, rec("rev", p1), *common]); say(f[0] != 0, f"C1 the polynomial with its odd terms' signs reversed: {'CAUGHT' if f[0] else 'NOT CAUGHT'} (exit {f[0]}); {f[1]}")
    f = run_cone(["run", poly7, rec("base", poly7), "--box=1/173,1/100", *common]); say(f[0] != 0, f"C2 --box=1/173,1/100 for a record of [1/173, 1/98]: {'CAUGHT' if f[0] else 'NOT CAUGHT'} (exit {f[0]}); {f[1]}")
    f = run_cone(["run", poly7, rec("box100", poly7, box=("1/173", "1/100")), *common]); say(f[0] != 0, f"C2b the record of the box [1/173, 1/100] with a polynomial made for [1/173, 1/98]: {'CAUGHT' if f[0] else 'NOT CAUGHT'} (exit {f[0]}); {f[1]}")
    f = run_cone(["run", poly7, rec("base", poly7), "--rnew=1e-13", *common]); say(f[0] != 0, f"C4 --rnew=1e-13 for a record of r_new 1e-14: {'CAUGHT' if f[0] else 'NOT CAUGHT'} (exit {f[0]}); {f[1]}")
    f = run_cone(["run", poly7, *common]); say(f[0] != 0, f"C5 no record: {'CAUGHT' if f[0] else 'NOT CAUGHT'} (exit {f[0]}); {f[1]}")
    delta = 1e-3; w = [float(v) for v in o["w"]]; w[1] += delta / 2; w[3] += delta / 4; blind = dict(o, w=[repr(v) if i in (1, 3) else o["w"][i] for i, v in enumerate(w)]); p3 = os.path.join(tmp, "poly_blind.json"); json.dump(blind, open(p3, "w"))
    f = run_cone(["run", p3, rec("blind", p3), *common]); say(f[0] != 0, f"C3 omega + {delta} (T_3/4 + T_1/2), zero at s = -1/2, 0, 1/2 (the old defect check's points), not a center elsewhere: {'CAUGHT' if f[0] else 'NOT CAUGHT'} (exit {f[0]}); {f[1]}")
    f = run_cone(["run", p3, rec("blind", p3), "--mutate=three", *common]); say(f[0] == 0, f"C3 with --mutate=three (the old three points): {'CAUGHT' if f[0] else 'NOT CAUGHT'} (exit {f[0]}); {f[1]}; expected: not caught")
    f = run_cone(["run", poly7, rec("base", p3), *common]); say(f[0] != 0, f"C6 a record that holds another polynomial's hash: {'CAUGHT' if f[0] else 'NOT CAUGHT'} (exit {f[0]}); {f[1]}")
    print("exit", 1 if FAILS else 0); return 1 if FAILS else 0


def poly_from_state(z, out, w1, sign, bump=0.0, pad=0):
    """a poly.json (nk_box.py's layout) of rho 41/1024 whose value at s = +1 is the conv.py state z: omega = (omega_c - w1) T_0 + sign w1 T_1 (sign -1 is the polynomial read with s reversed:
    its value at s = +1 is omega_c - 2 w1). With bump: Y(0, +-1) loses bump in T_0 and gains it in T_2, so the polynomial is the same at s = +1 and differs inside the box"""
    M, J = int(z["M"]), int(z["J"]); K = (M + 1) // 2; n = 2 * K * (J + 1); x = z["x"]; q = (41 / 1024) / float(z["rho"]); zz = x[:n].reshape(J + 1, K, 2); Y = []
    for p in range(J + 1):
        for i in range(K):
            a, b = zz[p, i, 0] * q ** p, zz[p, i, 1] * q ** p; mu = 2 * i + 1
            if bump and p == 0 and mu == 1: a -= bump
            Y.append([p, mu, float(a), float(b), 0.0, 0.0]); Y.append([p, -mu, float(a), float(-b), 0.0, 0.0])
    w = [repr(float(x[n]) - w1), repr(sign * w1)]; ys = [Y, []]
    if bump: w.append("0"); ys.append([[0, 1, bump, 0.0, 0.0, 0.0], [0, -1, bump, 0.0, 0.0, 0.0]])
    while len(w) < pad: w.append("0"); ys.append([])
    json.dump(dict(rho="41/1024", w=w, Y=ys, Eh=[]), open(out, "w")); return out


if __name__ == "__main__":
    sys.exit(main())
