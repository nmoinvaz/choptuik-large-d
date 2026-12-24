#!/usr/bin/env python3
"""check_C_361.py LOG: recompute the second-derivative constant of a nk_point.py closing run from the norms the run printed.

C_note is the note's formula (proof/A_all.md section 3): |X'A|/rho times the largest of g'' h, g' h', g h'' at the point (0, 0) of the
majorant g(t) = |c|^2 exp(rho(|Y| t + t^2/2)) (|Y| + t), h(s) = (1 - s/w)^-2 (D = infinity, e = 0), taken at (r, r) here.  The
run's own C comes from Cauchy's estimate on fields (`Point.curvature`), a different method.  Checks (exit 1 when one fails):
  1. the run's C is at least C_note;
  2. Z + C r < 1 and R + (Z - 1) r + C r^2 / 2 < 0 with the printed R, Z, C, r (Lemma 2);
  3. the printed Z + C r and the printed left side of 2 are reproduced from the other printed numbers to 1%.
--mutate=C divides the run's C by 100 (1 must fail); --mutate=Z sets Z = 0.99995 (2 must fail); --mutate=N multiplies the
recomputed C_note by 100 (1 must fail)."""
import re, sys, math

log = open([a for a in sys.argv[1:] if not a.startswith("--")][0]).read(); mut = ([a.split("=")[1] for a in sys.argv[1:] if a.startswith("--mutate=")] + [None])[0]
num = r"([0-9.]+(?:e[+-]?[0-9]+)?)"; f = lambda p: float(re.search(p, log).group(1))
rho = 1 / float(re.search(r"rho 1/(\d+)", log).group(1)) if re.search(r"rho 1/(\d+)", log) else f(r"rho " + num)
Y, c, XA = f(r"\|Y\| " + num), f(r"\|c\| " + num), f(r"\|X'A\| " + num)
R, Z = f(r"; R " + num), f(r"Z = " + num)
C, r = f(r"\|X' F''\| <= " + num), f(r"; r " + num); w = 4.1999262223447985
printed_lhs, printed_ZC = -f(r"= -" + num + ", Z"), f(r"Z \+ C r = " + num)

if mut == "C": C /= 100
if mut == "Z": Z = 0.99995
cc = c * c
g = lambda t: cc * math.exp(rho * (Y * t + t * t / 2)) * (Y + t)
g1 = lambda t: cc * math.exp(rho * (Y * t + t * t / 2)) * (rho * (Y + t) ** 2 + 1)
g2 = lambda t: cc * math.exp(rho * (Y * t + t * t / 2)) * (rho * (Y + t) * (rho * (Y + t) ** 2 + 1) + 2 * rho * (Y + t))
h = lambda s: (1 - s / w) ** -2; h1 = lambda s: 2 / w * (1 - s / w) ** -3; h2 = lambda s: 6 / w ** 2 * (1 - s / w) ** -4
Cn = XA / rho * max(g2(r) * h(r), g1(r) * h1(r), g(r) * h2(r))
if mut == "N": Cn *= 100
lhs = R + (Z - 1) * r + C * r * r / 2; zc = Z + C * r
print(f"|Y| {Y} |c| {c} |X'A| {XA:.3e} rho {rho:.6f} w {w:.6f}; R {R:.3e} Z {Z} r {r:.3e}")
print(f"C of the run {C:.3e}, C of the note's formula {Cn:.3e}: the run's is {C / Cn:.1f} times the note's")
print(f"R + (Z - 1) r + C r^2/2 = {lhs:.3e} (printed {printed_lhs:.3e}), Z + C r = {zc:.5f} (printed {printed_ZC})")
ok = [C >= Cn, zc < 1 and lhs < 0, abs(zc - printed_ZC) < 0.01 * printed_ZC and abs(lhs - printed_lhs) < 0.01 * abs(printed_lhs)]
print("checks (run's C >= note's; Lemma 2 inequalities; printed numbers reproduced):", ok)
sys.exit(0 if all(ok) else 1)
