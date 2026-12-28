#!/usr/bin/env python3
"""far_box_ends_faults.py: planted faults against far_box_ends.py and far_box_cone.py (#89, proof/A_far_box_ends_review.md section 5)

    far_box_ends_faults.py run --data=DIR --poly7=POLY.json --tmp=DIR [--full --c175=CENTER.json] [--mutate=baseline|expect]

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


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("cmd"); ap.add_argument("--data"); ap.add_argument("--poly7"); ap.add_argument("--tmp", default="/tmp"); ap.add_argument("--full", action="store_true"); ap.add_argument("--c175"); ap.add_argument("--mutate")
    a = ap.parse_intermixed_args(); MUT[0] = a.mutate
    if a.cmd not in ("run", "cone") or a.mutate not in (None, "baseline", "expect"): print(__doc__); return 2
    if a.cmd == "cone": return cone_faults(os.path.expanduser(a.poly7), os.path.expanduser(a.tmp))
    data = os.path.expanduser(a.data); tmp = os.path.expanduser(a.tmp); os.makedirs(tmp, exist_ok=True); d = mirror(tmp)
    c73r, c73 = os.path.join(data, "c90_73r_90_100.npz"), os.path.join(data, "c90_73_90_100.npz")
    new = dict(rho="41/1024", J=90, M=29, J0=90, lam=0.8, r="2e-15"); conv = lambda p: dict(kind="conv", path=p, sha256=sha(p)); sp = os.path.join(tmp, "spec.json")
    z = np.load(c73r); base_new = conv(c73r)
    if MUT[0] == "baseline":
        x = z["x"].copy(); x[-1] += 1e-9; p = os.path.join(tmp, "base_shifted.npz"); np.savez(p, M=z["M"], J=z["J"], rho=z["rho"], e=z["e"], x=x); base_new = conv(p)
    spec(sp, new, [end98(base_new, conv(c73r))]); base = run(d, ["ends", sp]); say(base[0] == 0, f"baseline (new = old = c90_73r, r_new 2e-15): exit {base[0]}; {base[1]}")
    # E1 the declared block: the same files and the same r_new 6e-14, declared M 29 (the truth in this scenario) and M 33
    n29 = dict(new, r="6e-14"); n33 = dict(n29, M=33); spec(sp, n29, [end98(conv(c73r), conv(c73r))]); h = run(d, ["ends", sp]); spec(sp, n33, [end98(conv(c73r), conv(c73r))]); f = run(d, ["ends", sp])
    report("E1 block M 33 declared where the box proof used M 29 (r_new 6e-14)", h, f, False, "the verdict follows the declaration: kappa 1.6008 against 1.0")
    # E2 lambda
    l7 = dict(new, r="7e-14", lam=0.7, M=33); l8 = dict(l7, lam=0.8); spec(sp, l7, [end98(conv(c73r), conv(c73r))]); h = run(d, ["ends", sp]); spec(sp, l8, [end98(conv(c73r), conv(c73r))]); f = run(d, ["ends", sp])
    report("E2 lambda declared 0.8 where the box proof used 0.7 (r_new 7e-14)", h, f, False, "kappa follows the declared lambda")
    # E3 r_new
    spec(sp, dict(new, r="6e-13"), [end98(conv(c73r), conv(c73r))]); h = run(d, ["ends", sp]); spec(sp, dict(new, r="2e-15"), [end98(conv(c73r), conv(c73r))]); f = run(d, ["ends", sp])
    report("E3 r_new declared 2e-15 where the box proof's radius is 6e-13", h, f, False, "no record of the box proof is read, r_new is the caller's number")
    # E4 a record from another run: the join record names the unrefined center and its hash
    d2 = mirror(os.path.join(tmp, "tampered")); txt = open(os.path.join(HERE, "data", "far_weighted_join.csv")).read(); txt = txt.replace("c90_73r_90_100.npz", "c90_73_90_100.npz").replace(sha(c73r), sha(c73))
    replace_data(d2, "far_weighted_join.csv", txt); spec(sp, new, [end98(conv(c73), conv(c73), declared={"J": 90, "M": 33, "J0": 90, "lam": 0.7999691981405367})]); h = run(d, ["ends", sp]); f = run(d2, ["ends", sp])
    report("E4 data/far_weighted_join.csv names c90_73 (the unrefined center, 4.6e-13 from the proof's) and its hash", h, f, False, "the old center's anchor is the CSV itself, the K Z2 rows are read by a fixed name")
    # E5 a center that is not close (solution 2 stands in as omega 4.2)
    x = z["x"].copy(); x[-1] = 4.2; p = os.path.join(tmp, "sol2_standin.npz"); np.savez(p, M=z["M"], J=z["J"], rho=z["rho"], e=z["e"], x=x)
    spec(sp, new, [end98(dict(kind="conv", path=p), conv(c73r))]); f = run(d, ["ends", sp]); report("E5 a center of another solution (omega 4.2, the same Y)", None, f, True, "the distance is 0.6")
    # E6 e at the end
    spec(sp, new, [end98(base_new, conv(c73r), e="1/100")]); f = run(d, ["ends", sp]); report("E6 e = 1/100 at the D 100 end (the files are at 1/98)", None, f, True, "the conv state's own e is checked")
    # E7 the new center as a polynomial: equal to c90_73r at s = +1, a slope in omega; read with the reversed variable and with D in place of e
    cheb_poly = poly_from_state(z, os.path.join(tmp, "poly_flat.json"), w1=1e-3, sign=+1); rev_poly = poly_from_state(z, os.path.join(tmp, "poly_rev.json"), w1=1e-3, sign=-1)
    pk = dict(kind="nk_poly", box=["1/173", "1/98"])
    spec(sp, new, [end98(dict(pk, path=cheb_poly), conv(c73r), sha_new=False)]); h = run(d, ["ends", sp])
    spec(sp, new, [end98(dict(pk, path=rev_poly), conv(c73r), sha_new=False)]); f = run(d, ["ends", sp]); report("E7a the polynomial with its odd terms' signs reversed ([-1, 1] reversed)", h, f, True, "the other end of the box is read")
    spec(sp, new, [end98(dict(kind="nk_poly", box=["100", "175"], path=cheb_poly), conv(c73r), sha_new=False)]); f = run(d, ["ends", sp]); report("E7b the box given in D in place of e", h, f, True, "e = 1/98 is outside [100, 175]")
    spec(sp, new, [end98(dict(kind="nk_poly", box=["1/173", "1/100"], path=cheb_poly), conv(c73r), sha_new=False)]); f = run(d, ["ends", sp]); report("E7c the box declared [1/173, 1/100] for a polynomial made for [1/173, 1/98]", h, f, True, "e = 1/98 is outside the declared box")
    spec(sp, new, [end98(dict(kind="nk_poly", box=["1/173", "1/98"], path=os.path.join(tmp, "poly_flat.json")), conv(c73r), sha_new=False)])
    # E8 the new center without a hash: any file the caller names is the box's center
    p2 = os.path.join(tmp, "poly_other.json"); poly_from_state(z, p2, w1=1e-3, sign=+1, bump=1e-3); spec(sp, new, [end98(dict(pk, path=p2), conv(c73r), sha_new=False)]); f = run(d, ["ends", sp])
    spec(sp, new, [end98(dict(pk, path=p2, sha256="0" * 64), conv(c73r))]); g = run(d, ["ends", sp])
    report("E8a a polynomial of another run (equal to the box's at the end only), named without a hash", h, f, False, "the join looks only at the end; the box's own center is not named")
    report("E8b the same with a wrong hash in the spec", None, g, True, "a hash that does not fit is refused")
    if a.full:
        d5 = mirror(os.path.join(tmp, "tampered5")); rec = json.load(open(os.path.join(HERE, "data", "nk_box5.json"))); rec["Z"] = "0.8261"; rec["C"] = "5.66e+09"; replace_data(d5, "nk_box5.json", json.dumps(rec))
        spec(sp, dict(new, r="3e-13"), [dict(label="1/173", e="1/173", old="box5", new_center=dict(kind="nk_json", path=os.path.expanduser(a.c175)), old_center=dict(kind="nk_poly", path=os.path.join(data, "box5_poly.json"), sha256=sha(os.path.join(data, "box5_poly.json")), box=["1/198", "1/173"]), old_declared={"rho": "41/1024"})])
        h = run(d, ["ends", sp]); f = run(d5, ["ends", sp]); report("E9 data/nk_box5.json with the Z and C of box 4 (same polynomial, same omega coefficients), r_new 3e-13", h, f, False, "only the omega coefficients of the record are compared")
    print("exit", 1 if FAILS else 0); return 1 if FAILS else 0


def run_cone(args):
    r = subprocess.run([PY, os.path.join(HERE, "far_box_cone.py"), *args], cwd=HERE, capture_output=True, text=True, timeout=3000); out = (r.stdout + r.stderr).strip().splitlines()
    key = [l for l in out if "defect" in l or l.startswith(("PASS", "FAIL")) or "REFUSED" in l or "Traceback" in l]
    return r.returncode, " | ".join(l.strip()[-260:] for l in key[-3:])


def cone_faults(poly7, tmp):
    """C1 the polynomial read with s reversed, C2 the box declared [1/173, 1/100], C3 a perturbation of omega that vanishes at the three sample points of the defect check"""
    os.makedirs(tmp, exist_ok=True); o = json.load(open(poly7)); K = len(o["w"]); box = "--box=1/173,1/98"; common = ["--rnew=1e-14", "--sub=16", "--maxdepth=0", "--procs=3"]
    h = run_cone(["run", poly7, box, *common])
    say(h[0] == 0, f"baseline (the stand-in polynomial, 16 pieces): exit {h[0]}; {h[1]}")
    rev = dict(o, w=[v if m % 2 == 0 else repr(-float(v)) for m, v in enumerate(o["w"])], Y=[y if m % 2 == 0 else [[v[0], v[1], -v[2], -v[3], -v[4], -v[5]] for v in y] for m, y in enumerate(o["Y"])]); p1 = os.path.join(tmp, "poly_rev.json"); json.dump(rev, open(p1, "w"))
    f = run_cone(["run", p1, box, *common]); say(f[0] != 0, f"C1 the polynomial with its odd terms' signs reversed: {'CAUGHT' if f[0] else 'NOT CAUGHT'} (exit {f[0]}); {f[1]}")
    f = run_cone(["run", poly7, "--box=1/173,1/100", *common]); say(f[0] != 0, f"C2 the box declared [1/173, 1/100] for a polynomial of [1/173, 1/98]: {'CAUGHT' if f[0] else 'NOT CAUGHT'} (exit {f[0]}); {f[1]}")
    delta = 1e-3; w = [float(v) for v in o["w"]]; w[1] += delta / 2; w[3] += delta / 4; blind = dict(o, w=[repr(v) if i in (1, 3) else o["w"][i] for i, v in enumerate(w)]); p3 = os.path.join(tmp, "poly_blind.json"); json.dump(blind, open(p3, "w"))
    f = run_cone(["run", p3, box, *common]); say(f[0] == 0, f"C3 omega + {delta} (T_3/4 + T_1/2), zero at s = -1/2, 0, 1/2 (the defect check's points), not a center elsewhere: {'CAUGHT' if f[0] else 'NOT CAUGHT'} (exit {f[0]}); {f[1]}; expected: not caught")
    print("exit", 1 if FAILS else 0); return 1 if FAILS else 0


def poly_from_state(z, out, w1, sign, bump=0.0):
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
    json.dump(dict(rho="41/1024", w=w, Y=ys, Eh=[]), open(out, "w")); return out


if __name__ == "__main__":
    sys.exit(main())
