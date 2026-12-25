#!/usr/bin/env python3
"""nk_box_49_repeat.py: two records of one interval made on two machines, key by key (review of #361).

    nk_box_49_repeat.py FIRST.json SECOND.json [--mutate=shift]

Both records are of the same interval with the same centre and settings but different arithmetic libraries (Accelerate
on arm64 macOS, OpenBLAS on x86-64 Linux).  Every key that is not a float must be equal (the code hash, the times and
the package versions are left out).  Every float is compared by its relative difference.  The approximate inverse A
comes from numpy's inverse of a 3485 x 3485 block, so its rounding is the one thing that differs: every number that
is a multiple of the norm adag of A must move with it.  The check: each float's relative difference is at most 1.5 times
that of adag (and the radii r_min, r_max, which are made from Z, Y0, Z2, at most 2 times), the numbers that do not
contain A (the tail of Z, the far powers) are equal, and Z moves by less than 1e-12.  Exit 0 if so, else 1.
--mutate=shift moves one float of the second record by 1e-6 and must exit 1.  Standard library only."""
import json
import sys

SKIP = {"seconds", "code_sha256", "python_flint", "FLINT", "numpy", "probe", "probe_ok", "probe_mutate"}


def walk(a, b, path, out):
    if isinstance(a, dict):
        assert set(a) == set(b), (path, set(a) ^ set(b))
        for k in a:
            if k not in SKIP: walk(a[k], b[k], path + "/" + k, out)
    elif isinstance(a, list):
        assert len(a) == len(b), path
        for i, (x, y) in enumerate(zip(a, b)): walk(x, y, f"{path}[{i}]", out)
    elif isinstance(a, float) and isinstance(b, float):
        out.append((path, a, b, abs(a - b) / max(abs(a), abs(b), 1e-300)))
    elif a != b:
        out.append((path, a, b, None))


def main():
    a, b = json.load(open(sys.argv[1])), json.load(open(sys.argv[2]))
    if "--mutate=shift" in sys.argv: b["Z2"] *= 1 + 1e-6
    rows = []
    walk(a, b, "", rows)
    ok = True
    drift = abs(a["adag"] - b["adag"]) / a["adag"]
    print(f"relative difference of adag (the norm of the approximate inverse): {drift:.3e}")
    for p, x, y, r in rows:
        if r is None:
            print(f"FAIL: {p}: {x} != {y}"); ok = False
    fl = [(p, x, y, r) for p, x, y, r in rows if r is not None]
    same = [p for p, x, y, r in fl if r == 0.0]
    moved = sorted((r, p) for p, x, y, r in fl if r > 0.0)
    print(f"{len(fl)} floats: {len(same)} equal, {len(moved)} differ; the largest relative difference {moved[-1][0]:.3e} at {moved[-1][1]}")
    ratio = max(r for r, p in moved if not p.startswith(("/rmin", "/rmax"))) / drift
    rr = max(r for r, p in moved if p.startswith(("/rmin", "/rmax"))) / drift
    print(f"the others move by at most {ratio:.2f} times adag's drift, r_min and r_max by {rr:.2f} times")
    zr = abs(a["Z"] - b["Z"]) / a["Z"]
    print(f"Z: {a['Z']!r} against {b['Z']!r}, relative difference {zr:.2e}")
    if ratio > 1.5 or rr > 2.0: print("FAIL: a number moves by more than adag does"); ok = False
    if zr > 1e-12: print("FAIL: Z moves by 1e-12 or more"); ok = False
    for p in ("/near_parts/tail", "/Z_far_j", "/Y0_parts/tail"):
        if p not in same: print(f"FAIL: {p} differs"); ok = False
    print("OK" if ok else "FAILS")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
