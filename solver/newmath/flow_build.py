#!/usr/bin/env python3
"""A copy of flow_period with starts built from other solutions and a pushed solve (#1326).

The patch adds the commands build, look and resid and these options of solve: push=P[,P] (xP is the shape X^P) amp=
drop= full=.

Run from the repository's root as
  python3 solver/newmath/flow_build.py build DIR      copies the program to DIR, applies flow_build.patch and builds it; prints its path
"""
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def build(out):
    out = os.path.abspath(out)
    crate = os.path.join(HERE, "flow_period")
    os.makedirs(out, exist_ok=True)
    for name in ("Cargo.toml", "Cargo.lock"):
        shutil.copy(os.path.join(crate, name), out)
    for name in ("src", ".cargo"):
        shutil.copytree(os.path.join(crate, name), os.path.join(out, name), dirs_exist_ok=True)
    subprocess.run(["patch", "-p1", "-d", out, "-i", os.path.join(HERE, "flow_build.patch")], check=True)
    subprocess.run(["cargo", "build", "--release", "--manifest-path", os.path.join(out, "Cargo.toml"),
                    "--target-dir", os.path.join(out, "target")], check=True)
    print(os.path.join(out, "target", "release", "flow_period"))


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] != "build":
        sys.exit(__doc__)
    build(sys.argv[2])
