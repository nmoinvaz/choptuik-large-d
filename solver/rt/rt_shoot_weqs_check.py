"""The RT shooting equations in W = eps w and eps (solver/rt/shoot/src/eqs.rs with `wvar`), checked symbolically against the
ones in w and D that rt_shoot_eqs_check.py derives from Omega_i.

    python3 solver/rt/rt_shoot_weqs_check.py [--mutate=src|sign|pole|coef|cone|sym] [--old]     (exit 1 when a check fails)

Here n3 = D - 3 = eps^2, n2 = D - 2 = 1 + eps^2 and w = W / eps. The checks:
  1. every row of the new system (xi s_i', d_i', xi W', the constraint) equals the old one with w = W / eps, times eps
     for the two rows of w (xi W' = eps xi w', eps C);
  2. no denominator of a new expression holds eps (the rows are polynomials in eps, W and the other fields);
  3. the light cone's quadratic: eps^2 ((w + h)^2 - h^2 + c / n3) = W^2 + 2 eps h W + c;
  4. at eps = 0: the row of W is linear in W with no other term (so W = 0 at every order of the centre's series and
     everywhere, W's ODE being first order), W^2 enters R_2 and R_3 and T_3 has no W, and the order-0 source of W
     at the centre vanishes;
  5. the symmetry (eps, W) -> (-eps, -W): R_2, R_3, R_4, T_2, T_3, T_4 are even; R_1 (= eps R_1), xi W' and the constraint are odd.
--old also runs rt_shoot_eqs_check.py, which checks the old rows against Omega_i (exit 0 needed).
--mutate: src drops the W^2 term of R_2; sign flips the sign of 2 eps W in T_2; pole puts R_1 (with a pole) in the row of W;
coef scales n2 eps W of T_3 by 1 + 1e-3; cone drops the 2 eps h W term of the quadratic; sym puts eps^2 W into R_2 (odd).
Each makes the script exit 1.
"""
import os
import subprocess
import sys

import sympy as sp

mut = next((a.split("=")[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
X, mu, eps, W = sp.symbols("xi mu eps W")
names = ("s2", "d2", "s3", "d3", "s4", "d4")
s2, d2, s3, d3, s4, d4 = sp.symbols(" ".join(names))
w = sp.Symbol("w")
n3, n2 = eps**2, 1 + eps**2
bad = 0


def report(name, ok, extra=""):
    global bad
    bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} {name}{'' if ok else ' ' + extra}", flush=True)


def zero(e):
    return sp.simplify(sp.together(sp.expand(e))) == 0


# the old rows, as in rt_shoot_eqs_check.py (D = 3 + eps^2, w the field)
R1o = 2 * n3 * (w**2 + d2**2) - 4 * n2 * w * s2 + 4 * (s3 * w + d3 * d2) - 2 * (s4**2 + d4**2)
R2o = n3 * (w**2 - 2 * w * s2) - s2**2 + n2 * d2**2
R3o = n3 * (s2 * w - w**2 / 2 - d2**2 / 2) - (s4**2 - d4**2) / 2
R4o = s4 * s2 - d4 * d2
To = {2: 2 * n3 * w + 2 * s2 + X * R2o / (2 * mu), 3: -n3 * n2 * w + n2 * X * R3o / (2 * mu),
      4: n2 * s4 - n2 * X * R4o / (2 * mu)}
Co = lambda wt: wt + (w - n2 * w) * mu - X * R1o / 8 + (d3 * w + s3 * d2 - w * d2 - s4 * d4) / 2

# the new rows, in W and eps, the formulas of eqs.rs
k = sp.Rational(1001, 1000)
R1t = 2 * eps * W**2 + 2 * eps**3 * d2**2 - 4 * n2 * W * s2 + 4 * s3 * W + 4 * eps * d3 * d2 - 2 * eps * (s4**2 + d4**2)
R2 = (W**2 if mut != "src" else 0) - 2 * eps * W * s2 - s2**2 + n2 * d2**2 + (eps**2 * W if mut == "sym" else 0)
R3 = eps * W * s2 - W**2 / 2 - eps**2 * d2**2 / 2 - (s4**2 - d4**2) / 2
R4 = R4o
T = {2: 2 * eps * W * (-1 if mut == "sign" else 1) + 2 * s2 + X * R2 / (2 * mu),
     3: -eps * n2 * W * (k if mut == "coef" else 1) + n2 * X * R3 / (2 * mu), 4: n2 * s4 - n2 * X * R4 / (2 * mu)}
# xi W' = -n2 W - xi R1t / (8 mu)   (mutation pole: eps's division by R_1 left in)
Wrow = -n2 * W - X * (R1o.subs(w, W / eps) if mut == "pole" else R1t) / (8 * mu)
Ct = lambda Wt: Wt + (W - n2 * W) * mu - X * R1t / 8 + (d3 * W - W * d2 + eps * (s3 * d2 - s4 * d4)) / 2

sub = {w: W / eps}
print("1. the new rows are the old ones with w = W / eps")
for nm, new, old in (("R2", R2, R2o), ("R3", R3, R3o), ("R4", R4, R4o)):
    report(nm, zero(new - old.subs(sub)))
for i in (2, 3, 4):
    report(f"T{i}", zero(T[i] - To[i].subs(sub)))
# the six rows ds_i/dxi, dd_i/dxi follow from T_i and the same terms: compare through T_i
report("xi W' = eps xi w'", zero(Wrow - eps * (-n2 * w - X * R1o / (8 * mu)).subs(sub)))
wt = sp.Symbol("wt")
report("constraint: eps C(w) = C(W)", zero(eps * Co(wt).subs(sub).subs(wt, sp.Symbol("Wt") / eps) - Ct(sp.Symbol("Wt"))))

print("2. no pole at eps = 0")
for nm, e in (("R1t", R1t), ("R2", R2), ("R3", R3), ("T2", T[2]), ("T3", T[3]), ("T4", T[4]), ("W row", Wrow), ("constraint", Ct(sp.Symbol("Wt")))):
    den = sp.denom(sp.together(e))
    report(nm, not den.has(eps), f"denominator {den}")

print("3. the light cone's quadratic")
h, c, wq = sp.symbols("h c wq")
lhs = eps**2 * ((wq + h) ** 2 - h**2 + c / n3)
rhs = W**2 + (0 if mut == "cone" else 2 * eps * h * W) + c
report("eps^2 ((w+h)^2 - h^2 + c/n3) = W^2 + 2 eps h W + c", zero(lhs - rhs.subs(W, eps * wq)))

print("4. what the rows become at eps = 0")
R1z = R1t.subs(eps, 0)
report("R1t(eps = 0) = 4 W (s3 - s2)", zero(R1z - 4 * W * (s3 - s2)))
report("the W row at eps = 0 is homogeneous of degree 1 in W", zero(sp.diff(Wrow.subs(eps, 0), W, 2)) and zero(Wrow.subs({eps: 0, W: 0})))
report("R1t at the centre's order 0 (W = s = 0) vanishes at eps = 0", zero(R1t.subs({W: 0, s2: 0, s3: 0, s4: 0}).subs(eps, 0)))
report("R2(eps = 0) = W^2 - s2^2 + d2^2", zero(R2.subs(eps, 0) - (W**2 - s2**2 + d2**2)))
report("R3(eps = 0) = -W^2 / 2 - (s4^2 - d4^2) / 2", zero(R3.subs(eps, 0) - (-W**2 / 2 - (s4**2 - d4**2) / 2)))
report("T3(eps = 0) has W only through R3", zero(T[3].subs(eps, 0) - X * R3.subs(eps, 0) / (2 * mu)))
report("T2(eps = 0) has W only through R2", zero(T[2].subs(eps, 0) - (2 * s2 + X * R2.subs(eps, 0) / (2 * mu))))

print("5. the symmetry (eps, W) -> (-eps, -W)")
flip = {eps: -eps, W: -W}
for nm, e in (("R2", R2), ("R3", R3), ("R4", R4), ("T2", T[2]), ("T3", T[3]), ("T4", T[4])):
    report(f"{nm} even", zero(e.subs(flip, simultaneous=True) - e))
for nm, e in (("R1t", R1t), ("xi W' row", Wrow)):
    report(f"{nm} odd", zero(e.subs(flip, simultaneous=True) + e))
Wt = sp.Symbol("Wt")
report("constraint odd", zero(Ct(-Wt).subs(flip, simultaneous=True) + Ct(Wt)))

if "--old" in sys.argv[1:]:
    here = os.path.dirname(os.path.abspath(__file__))
    r = subprocess.run([sys.executable, os.path.join(here, "rt_shoot_eqs_check.py")], capture_output=True, text=True)
    print(r.stdout[-400:])
    report("rt_shoot_eqs_check.py (the old rows against Omega_i)", r.returncode == 0)
sys.exit(1 if bad else 0)
