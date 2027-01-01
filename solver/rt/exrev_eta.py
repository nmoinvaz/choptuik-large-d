"""Necessary condition for the ellipse schedule of cone_tail.py: the contraction s -> 1 - exp(-T) (1 - s) of the flow's transport
maps the ellipse E (foci -1/4 and 21/20, eta 0.22) into the ellipse of eta_0 = 0.091165 (data/exist2_tail.csv). Prints the
smallest ellipse that contains the image, and the same for a contraction by exp(-T * FACTOR). Independent of cone_*.py.

    python3 exrev_eta.py [--mutate=NAME]        exits 1 if the image is not inside eta_0. Mutation: T (T / 2)
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SA, SB = -0.25, 1.05
SC, H = (SA + SB) / 2, (SB - SA) / 2
mut = [a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")]


def eta_of(s):
    t = (s - SC) / H
    return np.arccosh(((np.abs(t - 1) + np.abs(t + 1)) / 2).max())


rows = [r for r in csv.DictReader(open(os.path.join(HERE, "data", "exist2_tail.csv"))) if r["solution"] == "2" and r["kind"] == "certified"]
T, eta0 = float(rows[0]["T"]), float(rows[0]["eta_0"])
if mut and mut[0] == "T":
    T /= 2
th = np.linspace(0, np.pi, 200001)
s = SC + H * np.cosh(0.22 + 1j * th)
for lam_T in (T, T / 2):
    print(f"contraction exp(-{lam_T:.4f}): image of E(0.22) lies in E({eta_of(1 - np.exp(-lam_T) * (1 - s)):.6f})")
e = eta_of(1 - np.exp(-T) * (1 - s))
print(f"note's eta_0 {eta0}; margin {eta0 - e:+.6f}")
sys.exit(0 if e < eta0 else 1)
