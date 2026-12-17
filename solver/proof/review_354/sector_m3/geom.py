"""(P4) the geometry of lemma 6b0 (#354): D in polar form, the radii, g0, in mpmath intervals.

D = {z : 1/z in U0 + K}, U0 = sqrt2 / R+, K = {w : -3pi/4 <= arg w <= 0} = {w : Im w <= 0, Im w <= Re w}.
For z = r e^{i theta}, u = 1/z = e^{-i theta} / r, and u - U0 in K reads
    Im u = -sin(theta) / r <= 0                          (theta in [0, pi]),
    Im u <= Re u - U0  <=>  U0 <= (cos theta + sin theta) / r = sqrt2 sin(theta + pi/4) / r,
so D = {r e^{i theta} : 0 <= theta < 3pi/4, 0 < r <= R+ sin(theta + pi/4)}, a disc through 0 of diameter R+ cut by
Im z >= 0. Its radius in the direction theta is R+ sin(theta + pi/4); on 0 <= theta <= 3pi/4 - 2d that is at least
R+ sin(2d) (sin is concave on [0, pi], so its minimum over an interval is at an end, and sin(pi/4) > sin(2d) for
2d < pi/4), and on the real axis R+ / sqrt2. The old sector lemma covers 3pi/4 - 2d <= arg z <= 3pi/4 + 2d up to
|z| = r0^2. So Omega_0 = {0 < |xi| <= (R+ sin 2d)^{1/2}, 0 <= arg xi <= 3pi/8} lies in D union the sector when
R+ sin 2d <= r0^2, and D and the sector overlap in the connected set {3pi/4 - 2d <= arg z < 3pi/4, r <= R+ sin(theta +
pi/4)}.
"""

import numpy as np
from mpmath import iv

import common as cm


def check(R, d, r0, quoted, nsub=2000, seed=354):
    """R, d, r0 as decimal strings; quoted = dict of the quoted numbers. Returns (results, failures, reports)"""
    Ri, di, r0i = iv.mpf(R), iv.mpf(d), iv.mpf(r0)
    rz = Ri * iv.sin(2 * di)
    res = {
        "radius_xi": iv.sqrt(rz),
        "real_xi": iv.sqrt(Ri / iv.sqrt(2)),
        "g0": 1 / rz,
        "sector_reach_z": r0i ** 2,
    }
    # the minimum of R sin(theta + pi/4) over theta in [0, 3pi/4 - 2d], by subdivision (a check of the hand argument)
    top = 3 * iv.pi / 4 - 2 * di
    mn = None
    for i in range(nsub):
        th = iv.mpf([cm.lo(top * i / nsub), cm.hi(top * (i + 1) / nsub)])
        v = Ri * iv.sin(th + iv.pi / 4)
        mn = v if mn is None or cm.lo(v) < cm.lo(mn) else mn
    res["min_radius_z_subdiv"] = mn
    fails, reports = [], []
    if not cm.hi(rz) <= cm.lo(r0i ** 2):
        fails.append("R+ sin 2d > r0^2: the sector lemma does not reach D's radius at the angle 3pi/4 - 2d")
    if not cm.lo(mn) >= cm.lo(rz) * (1 - 2 * np.pi / nsub):
        fails.append("subdivision: the radius of D falls below R+ sin 2d")
    if not quoted["radius_xi"] <= cm.lo(res["radius_xi"]):
        fails.append(f"quoted radius {quoted['radius_xi']} > certified {res['radius_xi']}")
    if not quoted["g0"] >= cm.hi(res["g0"]):
        fails.append(f"g0 = {quoted['g0']} < 1/(R+ sin 2d) = {res['g0']}")
    for key in ("real_xi_doc", "real_xi_log"):
        if quoted[key] > cm.lo(res["real_xi"]):
            reports.append(f"quoted real reach {quoted[key]} ({key}) lies above (R+/sqrt2)^(1/2) = "
                           f"{float(cm.lo(res['real_xi'])):.10f} by {float(quoted[key] - cm.lo(res['real_xi'])):.2e}")
    for key in ("radius_xi_log",):
        if quoted[key] > cm.lo(res["radius_xi"]):
            reports.append(f"quoted radius {quoted[key]} ({key}) lies above {float(cm.lo(res['radius_xi'])):.10f}")
    # the polar form against the definition, at random points (double precision)
    rng = np.random.default_rng(seed)
    Rf, U0 = float(R), np.sqrt(2) / float(R)
    bad = 0
    for _ in range(20000):
        th = rng.uniform(-0.2, np.pi)
        r = rng.uniform(0, 1.2) * Rf
        z = r * np.exp(1j * th)
        w = 1 / z - U0
        in_def = (w.imag <= 0) and (w.imag <= w.real)
        in_polar = (0 <= th < 3 * np.pi / 4) and (r <= Rf * np.sin(th + np.pi / 4))
        margin = abs(r - Rf * np.sin(th + np.pi / 4)) > 1e-12 * Rf and abs(th) > 1e-12
        if margin and in_def != in_polar:
            bad += 1
    if bad:
        fails.append(f"polar form disagrees with the definition at {bad} random points")
    res["polar_mismatches"] = bad
    return res, fails, reports
