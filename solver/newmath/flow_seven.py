#!/usr/bin/env python3
"""Solution 7 of the flow of one function, built from solutions 5 and 6 (notes/FLOW_SEVEN.md, #1326).

The program is solver/newmath/flow_period with solver/newmath/flow_seven.patch on a copy of it. The patch adds cone=WIDTH to its
predict command. Run from the repository's root as `python3 solver/newmath/flow_seven.py CMD`.

  build DIR                                  copies the program to DIR, applies the patch and builds it; prints the program's path
  start OUT HIGH LOW PERIOD --bin=PROGRAM    a start at the period PERIOD from two solutions at one D, HIGH the one with the longer
       [--cone=0.7]                          period; --cone=0 leaves the cone correction out
"""
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]


def build(out):
    out = os.path.abspath(out)
    crate = os.path.join(HERE, "flow_period")
    os.makedirs(out, exist_ok=True)
    for name in ("Cargo.toml", "Cargo.lock"):
        shutil.copy(os.path.join(crate, name), out)
    for name in ("src", ".cargo"):
        shutil.copytree(os.path.join(crate, name), os.path.join(out, name), dirs_exist_ok=True)
    subprocess.run(["patch", "-p1", "-d", out, "-i", os.path.join(HERE, "flow_seven.patch")], check=True)
    subprocess.run(["cargo", "build", "--release", "--manifest-path", os.path.join(out, "Cargo.toml")], check=True)
    print(os.path.join(out, "target", "release", "flow_period"))


def start(out, high, low, period):
    cone = float(KW.get("cone", "0.7"))
    extra = [f"cone={cone}"] if cone else []
    subprocess.run([os.path.expanduser(KW["bin"]), "predict", out, high, low, f"p={period}", "cmin=-2", *extra], check=True)


if __name__ == "__main__":
    {"build": lambda: build(ARGS[1]), "start": lambda: start(*ARGS[1:5])}[ARGS[0]]()
