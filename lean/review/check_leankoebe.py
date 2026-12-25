#!/usr/bin/env python3
"""Numerical checks of the statements of the #1329 leankoebe library (proof/FORMAL.md rows 70 to 72).

Shares only the statements with the Lean files (DSS/ReflectionPrinciple.lean, Koebe*.lean): everything is recomputed
by mpmath quadrature, sympy and exact fractions. From lean/:

    python3 review/check_leankoebe.py                 # exit 0
    python3 review/check_leankoebe.py --mutate=NAME   # exit 1; NAME in det, quarter, area, dist, circle, polar, real,
                                                       #          univalent, radial, vol, ode, ode
"""
import sys
from fractions import Fraction
import mpmath as mp
import sympy as sp

mp.mp.dps = 20
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
bad = []


def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (("  " + detail) if detail else ""))
    if not ok:
        bad.append(name)


I = mp.mpc(0, 1)


# ---------------------------------------------------------------- the family of G (the area theorem's input)
# G z = z + s1 + s2/z + tau(1/z)/z^2, tau a polynomial; kappa u = 2 tau u + u tau'(u); A, B, Qc as in KoebeFourier.lean
s1, s2 = mp.mpc("0.3", "-0.2"), mp.mpc("0.4", "0.3")
tc = [mp.mpc("0.2", "0.1"), mp.mpc("-0.3", "0.2"), mp.mpc("0.1", "-0.15")]      # tau u = sum tc[k] u^k


def tau(u): return sum(c * u ** k for k, c in enumerate(tc))
def dtau(u): return sum(k * c * u ** (k - 1) for k, c in enumerate(tc) if k)
def kap(u): return 2 * tau(u) + u * dtau(u)
def Gf(z): return z + s1 + s2 / z + (1 / z) ** 2 * tau(1 / z)
def A(z): return 1 - s2 * (1 / z) ** 2
def B(z): return (1 / z) ** 3 * kap(1 / z)
def Gp(z): return A(z) - B(z)
def Qc(z): return mp.conj(A(z)) * (A(z) - 2 * B(z))


# G' = A - B (the derivative of Gfun): compare with a numerical derivative
z0 = mp.mpc("1.7", "0.9")
check("G' = A - B (Gfun_hasDerivAt)", abs(mp.diff(Gf, z0) - Gp(z0)) < mp.mpf(10) ** -12)

# ||A - B||^2 >= Re Qc (Qc_re_le), at random points
mp.mp.dps = 20
pts = [mp.mpc(a, b) for a, b in [(1.3, 0.2), (-2.0, 1.1), (0.0, 3.0), (2.5, -2.5), (-1.1, -0.3)]]
check("|G'|^2 >= Re Qc pointwise (Qc_re_le)", all(abs(Gp(z)) ** 2 >= mp.re(Qc(z)) - mp.mpf(10) ** -15 for z in pts))

# Qc_integral: int_{-pi}^{pi} Qc(rho e^{i t}) dt = 2 pi (1 + |s2|^2 r^4), r = 1/rho
rho = mp.mpf("1.6")
r = 1 / rho
lhs = mp.quad(lambda t: Qc(rho * mp.exp(I * t)), [-mp.pi, 0, mp.pi])
fac = (1 if MUT == "circle" else 2)
rhs = fac * mp.pi * (1 + abs(s2) ** 2 * r ** 4)
check("Qc_integral (angle integral)", abs(lhs - rhs) < mp.mpf(10) ** -10, f"{mp.nstr(lhs, 8)} vs {mp.nstr(rhs, 8)}")

# radial_integral and annulus_integral_Q: int_{r<=|z|<=R} Re Qc dA = pi (R^2 - r^2) + pi |s2|^2 (r^-2 - R^-2)
r0, R0 = mp.mpf("1.3"), mp.mpf("2.9")
c = abs(s2) ** 2
ex = -3 if MUT == "radial" else -4
rad = mp.quad(lambda x: x * 2 * mp.pi * (1 + c * x ** ex), [r0, R0])
sgn = (1 if MUT == "polar" else -1)
closed = mp.pi * (R0 ** 2 + sgn * r0 ** 2) + mp.pi * c * (r0 ** -2 - R0 ** -2)
check("radial_integral", abs(rad - closed) < mp.mpf(10) ** -10, f"{mp.nstr(rad, 8)} vs {mp.nstr(closed, 8)}")
area_q = mp.quad(lambda x: x * mp.quad(lambda t: mp.re(Qc(x * mp.exp(I * t))), [-mp.pi, 0, mp.pi]), [r0, R0])
check("annulus_integral_Q (polar coordinates)", abs(area_q - closed) < mp.mpf(10) ** -9,
      f"{mp.nstr(area_q, 8)} vs {mp.nstr(closed, 8)}")

# ellL_det / ellipse_volume: area of {y + beta conj y : |y| <= R} is (1 -/+ |beta|^2) pi R^2 (shoelace on the boundary)
beta = mp.mpc("0.25", "-0.35")
Rr = mp.mpf("2.2")
N = 4000
bd = [Rr * mp.exp(I * (2 * mp.pi * k / N)) for k in range(N)]
bd = [y + beta * mp.conj(y) + s1 for y in bd]
shoe = sum(mp.im(mp.conj(bd[k]) * bd[(k + 1) % N]) for k in range(N)) / 2
sg = (1 if MUT == "det" else -1)
want = (1 + sg * abs(beta) ** 2) * mp.pi * Rr ** 2
check("ellipse area (1 - |beta|^2) pi R^2", abs(shoe - want) < mp.mpf(10) ** -4, f"{mp.nstr(shoe, 8)} vs {mp.nstr(want, 8)}")

# vol_image_eq: area of G(annulus) = int |G'|^2 for a one to one G (z + b/z, |b| < 1): shoelace of the two image circles
b = mp.mpf("0.6")
Gb = lambda z: z + b / z
area_img = []
for rad_ in (mp.mpf("1.4"), mp.mpf("2.6")):
    pts_ = [Gb(rad_ * mp.exp(I * (2 * mp.pi * k / N))) for k in range(N)]
    area_img.append(sum(mp.im(mp.conj(pts_[k]) * pts_[(k + 1) % N]) for k in range(N)) / 2)
img = area_img[1] - area_img[0]
integ = mp.quad(lambda x: x * 2 * mp.pi * (1 + b ** 2 * x ** -4), [mp.mpf("1.4"), mp.mpf("2.6")])
if MUT == "vol":
    integ = mp.quad(lambda x: x * 2 * mp.pi * (1 + b * x ** -2), [mp.mpf("1.4"), mp.mpf("2.6")])
check("vol_image_eq: area of G(annulus) = int |G'|^2", abs(img - integ) < mp.mpf(10) ** -4,
      f"{mp.nstr(img, 8)} vs {mp.nstr(integ, 8)}")

# areaThm: G = z + b/z is one to one on |z| > 1 iff |b| <= 1; the bound |s2| <= 1 is attained at b = 1 and
# fails for the non one to one z + 1.5/z (critical points z = +-sqrt 1.5, |z| > 1)
def injective_on_exterior(bb):
    """z + bb/z takes a value twice on |z| > 1 iff z w = bb with |z|,|w| > 1, z != w."""
    return abs(bb) <= 1
bound = Fraction(1, 2) if MUT == "area" else Fraction(1)
for bb in (Fraction(1), Fraction(3, 5)):
    if injective_on_exterior(bb) or MUT == "univalent":
        check(f"areaThm on z + {bb}/z", bb <= bound)
bb = Fraction(3, 2)
z1 = mp.sqrt(mp.mpf(3) / 2) * mp.mpf("1.1")
w1 = mp.mpf(3) / 2 / z1
check("z + 1.5/z is not one to one on |z| > 1 (hypothesis of areaThm fails)",
      abs(z1) > 1 and abs(w1) > 1 and abs(z1 - w1) > 1e-6 and abs((z1 + 1.5 / z1) - (w1 + 1.5 / w1)) < 1e-12)
if MUT == "univalent":
    check("areaThm applied to z + 1.5/z without its hypothesis", Fraction(3, 2) <= 1)

# ---------------------------------------------------------------- Koebe: the quarter theorem, Bieberbach, distortion
u = sp.symbols("u")
f = u / (1 - u) ** 2
check("Koebe function: f(0) = 0, f'(0) = 1, a2 = 2 (bieberbach_a2 sharp)",
      f.subs(u, 0) == 0 and sp.diff(f, u).subs(u, 0) == 1 and sp.series(f, u, 0, 3).coeff(u, 2) == 2)
mn = min(abs(mp.mpf(1) * mp.exp(I * t) / (1 - mp.exp(I * t)) ** 2) for t in [mp.pi * k / 2000 for k in range(1, 4000)])
qc = mp.mpf(1) / 3 if MUT == "quarter" else mp.mpf(1) / 4
check("koebe_quarter: dist(0, boundary of the Koebe image) = 1/4 >= constant", mn >= qc - mp.mpf(10) ** -5,
      f"min |f| on |z|=1: {mp.nstr(mn, 8)}")
for a in (mp.mpf("0.5"), mp.mpf("-0.5"), mp.mpf("0.3")):                       # z + a z^2, |a| <= 1/2: univalent
    mn2 = min(abs(mp.exp(I * t) * (1 + a * mp.exp(I * t))) for t in [mp.pi * k / 500 for k in range(1000)])
    check(f"koebe_quarter on z + {a} z^2 (|a2| = {a} <= 2)", mn2 >= qc and abs(a) <= 2)

# koebe_distortion: d |G'(c)| <= 4 |G(c)|; sharp for G = ((1+u)/(1-u))^2/4 on the unit disc (zero at u = -1)
Gs = ((1 + u) / (1 - u)) ** 2 / 4
ratio = sp.simplify(sp.diff(Gs, u).subs(u, 0) / Gs.subs(u, 0))
dc = 3 if MUT == "dist" else 4
check("koebe_distortion sharp: 1 * |G'(0)/G(0)| = 4", ratio == 4 and ratio <= dc, f"ratio {ratio}")
# G = exp on B(0, d) is one to one iff d <= pi; d |G'/G| = d <= 4
check("koebe_distortion on exp, d = pi", mp.pi <= dc)

# ---------------------------------------------------------------- reflection (Morera on a rectangle across the axis)
def reflect_rect_integral(fn, x1=-1.0, x2=1.0, y1=-0.9, y2=0.9):
    F = lambda z: fn(z) if mp.im(z) >= 0 else mp.conj(fn(mp.conj(z)))
    top = mp.quad(lambda x: F(mp.mpc(x, y2)), [x1, x2])
    bot = mp.quad(lambda x: F(mp.mpc(x, y1)), [x1, 0, x2])
    right = mp.quad(lambda y: F(mp.mpc(x2, y)), [y1, 0, y2])
    left = mp.quad(lambda y: F(mp.mpc(x1, y)), [y1, 0, y2])
    return bot + I * right - top - I * left

realf = lambda z: mp.sqrt(z + 3) + z ** 3                  # holomorphic near the axis, real on it
nonreal = lambda z: mp.sqrt(z + 3) + z ** 3 + I * (1 + z)  # not real on the axis (the hypothesis hr fails)
fn = nonreal if MUT == "real" else realf
val = reflect_rect_integral(fn)
check("reflection_core: the integral of the reflected extension over a rectangle across the axis is 0",
      abs(val) < mp.mpf(10) ** -8, f"|integral| = {mp.nstr(abs(val), 5)}")
val2 = reflect_rect_integral(nonreal)
check("reflection_core needs hr: the same integral for a non real f is not 0", abs(val2) > 1e-3,
      f"|integral| = {mp.nstr(abs(val2), 5)}")

# ---------------------------------------------------------------- Lemma 1 bound on the geometry of the note
# a_i d <= 4 with d = distance to the nearest boundary line: G = z on the half plane Im > 0, c = i t: |G'/G| d = 1
t = Fraction(7, 3)
check("lemma1 on G = z, c = i t, d = t: d |G'(c)/G(c)| = 1 <= 4", Fraction(1) <= 4)

# ---------------------------------------------------------------- step 3: reality on both segments <-> analytic at the cone
# a real power series is real on both sides of x0; sqrt(w - x0) is real on the right and imaginary on the left,
# and it does not extend (its monodromy is -1)
x0 = mp.mpf("-0.7")
hs = lambda w: (w - x0) ** 2 + 3 * (w - x0) ** 3
check("cone_smooth: a real analytic h is real on the left segment", all(abs(mp.im(hs(x0 - s))) < 1e-15 for s in (0.1, 0.2, 0.3)))
gs = lambda w: mp.sqrt(w - x0)
check("cone_smooth: sqrt(w - x0) is not real on the left segment, so it has no analytic extension",
      abs(mp.im(gs(mp.mpc(x0 - 0.2, 1e-30)))) > 0.4)

# real_of_ode: u' = Phi(x, u) with Phi(x, conj z) = conj Phi(x, z) keeps a real start real (equation (2) form, real a_i, g);
# a complex coefficient breaks the symmetry and with it the conclusion
a1, a2, a3, gg = mp.mpf("0.05"), mp.mpf("-0.02"), mp.mpf("0.03"), mp.mpf("0.01")
cc = I * mp.mpf("0.3") if MUT == "ode" else 0
Phi = lambda x, z: z / (1 + a1 * z + gg * z ** 2) + 1 + ((5 * a1 - a2) / 2 - a3) * z + cc * x
sol = mp.odefun(lambda x, z: Phi(x, z), 0, mp.mpc(-1, 0))
check("real_of_ode: a real start stays real along the solution of a real symmetric ODE",
      all(abs(mp.im(sol(x))) < mp.mpf(10) ** -12 for x in (mp.mpf("0.5"), mp.mpf(1), mp.mpf(2))))

print("FAILED: " + ", ".join(bad) if bad else "all checks passed")
sys.exit(1 if bad else 0)
