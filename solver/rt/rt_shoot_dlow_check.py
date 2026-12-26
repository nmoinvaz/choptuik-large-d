"""A D whose second part is not 0: rt_shoot.py's reader and writer, `rtshoot resid` and rt_shoot_check_hp.py all take D as hi + lo.

    python3 solver/rt/rt_shoot_dlow_check.py [--exe=PATH] [--state=PATH] [--D=3.2] [--lo=1e-10] [--tmp=DIR] [--hp=1]
                  [--mutate=reader|lo|hp]      (exit 1 when a check fails, 2 when a program does not run)

1. rt_shoot.py: write(..., lo=) and read() keep D's second part, `regrid` carries it, and `regrid --D=3.2` writes the decimal
   as the double nearest it and the double nearest the rest (the sum is the decimal to 1e-31).
2. `rtshoot resid` reads the second part: the state with D = 4 + 1e-10 as the pair (4, 1e-10) has the residual of the sum, 1e-10
   times dF/dD, not the 1e-32 of D = 4, and that of the double nearest the sum within a factor 2. The state is tests/d4_M32.rts.
3. rt_shoot_check_hp.py (--hp=1, 80 s a segment) reads the pair as the exact sum: its mismatch of the first segment, in 45 digits,
   is `rtshoot resid`'s block 1 to the 2 digits that prints, for the pair (4, 1e-10) and for D = 3.2 as a decimal.
--mutate=reader reads D without its second part, lo makes the pair's state with lo = 0, hp compares the hp check of the pair
with `resid` of the state with lo = 0. Each must exit 1.
"""
import json
import os
import re
import subprocess
import sys
import tempfile
from decimal import Decimal, localcontext

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rt_shoot as rs

kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
exe = kw.get("exe", os.path.join(HERE, "shoot", "target", "release", "rtshoot"))
state = kw.get("state", os.path.join(HERE, "shoot", "tests", "d4_M32.rts"))
Ds = kw.get("D", "3.2")
lo = float(kw.get("lo", 1e-10))
mut = kw.get("mutate")
tmp = kw.get("tmp") or tempfile.mkdtemp(prefix="dlow_")
os.makedirs(tmp, exist_ok=True)
bad = []


def check(ok, what):
    print(f"{'ok  ' if ok else 'FAIL'} {what}", flush=True)
    if not ok:
        bad.append(what)


def put(name, D, lo_, drop=False):
    """the state file with its D line replaced, through rt_shoot.py"""
    h, z = rs.read(state)
    path = os.path.join(tmp, name)
    rs.write(path, D, h["M"], h["nodes"], list(z), False, 0.0 if drop else lo_)
    return path


def resid(path):
    r = subprocess.run([exe, "resid", path], capture_output=True, text=True)
    if "max|F| " not in r.stdout:
        print(f"rtshoot resid exited {r.returncode}: {r.stderr[-300:]}", file=sys.stderr)
        sys.exit(2)
    blocks = [[float(v) for v in m.split()] for m in re.findall(r"block \d+: (.*)", r.stdout)]
    return float(re.search(r"max\|F\| ([0-9.e+-]+)", r.stdout).group(1)), blocks


def hp(path):
    out = os.path.join(tmp, os.path.basename(path) + ".json")
    r = subprocess.run([sys.executable, os.path.join(HERE, "rt_shoot_check_hp.py"), path, "--only=seg0", "--bar=1", "--cbar=1e9",
                        "--procs=1", f"--json={out}"], capture_output=True, text=True)
    if r.returncode:
        print(f"hp check exited {r.returncode}: {r.stderr[-300:]}", file=sys.stderr)
        sys.exit(2)
    return json.load(open(out))


# 1. the Python reader and writer
a = put("pair.rts", 4.0, lo)
h, _ = rs.read(a)
if mut == "reader":
    h["D_lo"] = 0.0
check(h["D"] == 4.0 and h["D_lo"] == lo, f"rt_shoot.py reads D = ({h['D']}, {h['D_lo']}) back from ({4.0}, {lo})")
b = os.path.join(tmp, "pair_regrid.rts")
subprocess.run([sys.executable, os.path.join(HERE, "rt_shoot.py"), "regrid", a, b], check=True, capture_output=True)
h, _ = rs.read(b)
if mut == "reader":
    h["D_lo"] = 0.0
check(h["D_lo"] == lo, f"regrid keeps D's second part ({h['D_lo']})")
c = os.path.join(tmp, "dec.rts")
subprocess.run([sys.executable, os.path.join(HERE, "rt_shoot.py"), "regrid", state, c, f"--D={Ds}"], check=True, capture_output=True)
h, _ = rs.read(c)
with localcontext() as ctx:
    ctx.prec = 60
    rest = abs(Decimal(h["D"]) + Decimal(h["D_lo"]) - Decimal(Ds))
check(h["D"] == float(Ds) and (h["D_lo"] != 0 or Decimal(float(Ds)) == Decimal(Ds)) and rest < Decimal("1e-31"),
      f"regrid --D={Ds} writes ({h['D']!r}, {h['D_lo']!r}), off the decimal by {float(rest):.1e}")

# 2. rtshoot resid
F0, _ = resid(put("zero.rts", 4.0, 0.0))
Fp, _ = resid(put("pair_resid.rts", 4.0, lo, drop=mut == "lo"))
_, bp = resid(a)
Fs, _ = resid(put("sum.rts", 4.0 + lo, 0.0))
check(Fp > 1e3 * F0 and 0.5 < Fp / Fs < 2, f"rtshoot resid max|F|: D = 4: {F0:.1e}; the pair (4, {lo:g}): {Fp:.1e}; the double 4 + {lo:g}: {Fs:.1e}")

# 3. the independent residual
if kw.get("hp", "1") == "1":
    ref = bp[1] if mut != "hp" else resid(put("zero.rts", 4.0, 0.0))[1][1]
    r = hp(a)
    mm = r["blocks"][0]["mismatch"]
    check(r["D"] == [4.0, lo] and all(abs(x - y) <= 0.06 * y for x, y in zip(mm, ref)),
          f"hp mismatch of segment 0 at the pair {['%.1e' % v for v in mm]} against resid's block 1 {ref}")
    _, bd = resid(c)
    r = hp(c)
    mm = r["blocks"][0]["mismatch"]
    check(r["D"] == [h["D"], h["D_lo"]] and all(abs(x - y) <= 0.06 * y for x, y in zip(mm, bd[1])),
          f"hp mismatch of segment 0 at D = {Ds} {['%.1e' % v for v in mm]} against resid's block 1 {bd[1]}")
sys.exit(1 if bad else 0)
