#!/usr/bin/env python3
"""compare_records_89.py MINE_DIR THEIRS_DIR [--mutate=z]

Review of #89.  Compares the box records (box/D/interval_0_of_1.json) of two runs for D 1000 and 300, number by number:
a table of the relative difference of every float field, and the fields that differ among the strings.  Exit 0 when Z,
omega_a/b, Delta_a/b and closes agree exactly and every other float agrees to 1e-6 relative.  --mutate=z moves Z of the
first run by 1e-13 (the exit must be 1)."""
import json
import sys

args = [a for a in sys.argv[1:] if not a.startswith("--")]
mut = any(a == "--mutate=z" for a in sys.argv[1:])
EXACT = ("Z", "Z_near", "omega_a", "omega_b", "Delta_a", "Delta_b", "closes", "Delta_a_mid", "Delta_a_rad")
ok = True
for D in (1000, 300):
    a = json.load(open(f"{args[0]}/box/{D}/interval_0_of_1.json"))
    b = json.load(open(f"{args[1]}/box/{D}/interval_0_of_1.json"))
    if mut:
        a["Z"] += 1e-13
    print(f"\nD {D}\n| field | theirs | mine | relative difference |\n|---|---|---|---|")
    for k in ("Z", "Z_far_mu", "Z_far_j", "Y0", "Z2", "adag", "rmin", "rmax", "Delta_a_rad", "Delta_a_mid"):
        rel = abs(a[k] - b[k]) / abs(b[k])
        print(f"| {k} | {b[k]!r} | {a[k]!r} | {rel:.2e} |")
        ok &= (rel == 0) if k in EXACT else rel < 1e-6
    for k in ("omega_a", "Delta_a", "closes"):
        same = a[k] == b[k]
        print(f"| {k} | {b[k]} | {a[k]} | {'equal' if same else 'DIFFERENT'} |")
        ok &= same
    print(f"centre_sha256 {'equal' if a['centre_sha256'] == b['centre_sha256'] else 'differs'}")
print("\nAGREE" if ok else "\nDISAGREE")
sys.exit(0 if ok else 1)
