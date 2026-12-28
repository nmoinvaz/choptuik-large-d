#!/usr/bin/env python3
"""drift_core.py: the plateau of an echoing solution at one D, solution against solution, and against a drifting self-similar core (#1326, notes/STEP_FIXED_D.md)

    python3 solver/cauchy/drift_core.py orbit STATE_DIR [--out=FILE]    step 2: the solutions of one D on a common clock (the zero of m on the
                                    cone, forward for the start of the plateau, backward for its end): the largest difference of m(t) and of Y(0, t)
                                    between solution k and k + 1 on each side, per pair, and whether it falls with k (data/drift_core_orbit.csv)
    python3 solver/cauchy/drift_core.py selftest [--mutate=clock|side]   planted families of curves with a known limit and a known difference through the same code
STATE_DIR holds the states of ~/inslowstep (read only): s<k>_D<D>_..., t<k>..., y<k>..., x<k>..., c<k>..., k<k>... as text series (.txt.gz) or npz.
Exit 1 when a check fails.  Needs numpy, scipy; the states are read through ball_slice.py."""
import csv
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE); sys.path.insert(0, f"{ROOT}/solver/inner_conv")
mutate = next((a[9:] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
LEVEL = 0.1


class Orbit:
    """m(t) on the cone and Y(0, t) at the center of one state over a half echo on the clock of the up-zero of m (t = 0)"""

    def __init__(self, G, w, m_lines, y_lines):
        self.w, self.Delta, self.G = w, 2 * math.pi / w, len(m_lines)
        self.cm, self.cy = self._coef(m_lines), self._coef(y_lines)
        t = np.linspace(0, math.pi, 40 * self.G, endpoint=False)
        v = self._eval(self.cm, t); i = np.nonzero((v[:-1] < 0) & (v[1:] >= 0))[0]
        a, b = t[i[0]], t[i[0] + 1]
        for _ in range(60):
            c = (a + b) / 2
            a, b = (c, b) if self._eval(self.cm, np.array([c]))[0] < 0 else (a, c)
        self.th0 = (a + b) / 2

    def _coef(self, f):
        G = len(f); ext = np.concatenate([f, -f]); c = np.fft.fft(ext) / (2 * G); j = np.fft.fftfreq(2 * G, 1 / (2 * G))
        return c, j

    def _eval(self, cj, th):
        c, j = cj; return (np.exp(1j * np.outer(th, j)) @ c).real

    def m(self, t): return self._eval(self.cm, self.th0 + self.w * np.asarray(t, float))
    def y0(self, t): return self._eval(self.cy, self.th0 + self.w * np.asarray(t, float))

    def arrival_leave(self):
        """times from the zero at which d = 1 - 2 m^2 first falls to LEVEL and last rises through it, on the half echo"""
        t = np.linspace(0, self.Delta / 2, 4000); d = 1 - 2 * self.m(t) ** 2; i = np.nonzero(d < LEVEL)[0]
        return (t[i[0]], t[i[-1]], float(d.min())) if len(i) else (float("nan"), float("nan"), float(d.min()))


def local(u, f, x, deg=12):
    """f at x by the Lagrange polynomial through the deg + 1 nodes nearest to x (u increasing)"""
    i = int(np.searchsorted(u, x)); lo = min(max(i - deg // 2 - 1, 0), len(u) - deg - 1); xs, fs = u[lo:lo + deg + 1], f[lo:lo + deg + 1]
    w = np.ones(deg + 1)
    for a in range(deg + 1):
        for b in range(deg + 1):
            if a != b: w[a] *= (x - xs[b]) / (xs[a] - xs[b])
    return float(w @ fs)


class State:
    """the lines of a stored state, node values only: u[g], Y, Z, E, c on the radial nodes of line g = 0..G-1 over a half echo, the cone's x_h[g], Y(0)[g]; at(g, u, name)
    by local interpolation (works for the pieces of log_chain.py, where the nodes are not one Chebyshev set)"""

    def __init__(self, path, D):
        import log_colloc as LC
        import ball_slice as BS
        orig = LC.load

        def load(p, make=None):
            q = np.load(p)
            if "degrees" in q and "+" in str(q["degrees"]):
                import log_chain as CH
                return orig(p, make=CH.Pieces)
            return orig(p, make=make) if make else orig(p)
        LC.load = load
        try:
            L = BS.open_state(path, D)
        finally:
            LC.load = orig
        if not path.endswith(".npz"): L.cone(); L.derived()
        self.L, self.D, self.n, self.G, self.w, self.Delta = L, float(D), float(D) - 2, L.G, L.w, L.Delta
        uu = np.asarray(L.u, float); uu = np.broadcast_to(uu, (L.G, uu.shape[-1])); order = np.argsort(uu, axis=1)
        self.u, self.Y, self.Z, self.E, self.c = (np.take_along_axis(np.asarray(uu if k == "u" else getattr(L, k), float), order, 1) for k in ("u", "Y", "Z", "E", "c"))
        self.xh, self.Y0 = np.asarray(L.xh, float), np.asarray(L.Y0, float)
        self.name = os.path.basename(path)

    def at(self, g, u, name):
        return local(self.u[g], getattr(self, name)[g], u)

    def cone_values(self, g):
        """m, Y(x_h), Z(x_h), E, c at the cone of line g; m = (sigma/sqrt n - y)/2 with sigma = u Z, y = sqrt(u) Y"""
        u = self.xh[g] ** 2 / self.n; Y, Z, E, c = (self.at(g, u, k) for k in ("Y", "Z", "E", "c"))
        return dict(u=u, Y=Y, Z=Z, E=E, c=c, m=(u * Z / math.sqrt(self.n) - math.sqrt(u) * Y) / 2)


def from_state(path, D):
    S = State(path, D); m = np.array([S.cone_values(g)["m"] for g in range(S.G)])
    return Orbit(S.G, S.w, m, S.Y0), S


def css_rhs(s, v, n):
    """d/d ln u of (Y, Z, E, c) for the self-similar solution (no theta dependence) of the equations of conv_v.py, u = x^2/n, e = 1/n, e1 = 1/(n - 1)"""
    Y, Z, E, c = v; u = math.exp(s); e, e1 = 1 / n, 1 / (n - 1); Q = Y * Y + e * u * Z * Z
    b1 = c * Z * (1 + e + e * u * E) - Y; b2 = c * E * Y - 2 * Z
    if mutate == "ode": b1 = c * Z * (1 + e) - Y
    P, R = np.linalg.solve(np.array([[2.0, -2 * c * e], [-2 * c / u, 2.0]]), [b1, b2])
    dE = (Q / 2 + e1 * u * E * (Q / 2 - E) - E * (1 + 2 * e1)) / (2 * e1)
    return [P, R, dE, u * c * E / 2]


def css_solve(n, kappa, u0=1e-9, stop=1e-5, rtol=1e-12, uend=None):
    """integrate from the regular center (Y0 = 2 sqrt(n) kappa) outward in ln u until the cone u = c^2/n is closer than `stop` in det.  Returns the dense solution
    and the cone defect R = b1 + c e b2 at the stopping point (zero for a solution smooth at the cone) and the stopping u"""
    from scipy.integrate import solve_ivp
    e, e1 = 1 / n, 1 / (n - 1); Y0 = 2 * math.sqrt(n) * kappa; Z0 = Y0 / (1 + e); E0 = Y0 ** 2 / (2 * (1 + 2 * e1)); v0 = [Y0, Z0, E0, 1.0]
    cone = lambda s, v, n: (math.exp(s) - e * v[3] ** 2) / math.exp(s) + stop; cone.terminal = True; cone.direction = 1
    ev = [cone] if uend is None else []
    sol = solve_ivp(css_rhs, (math.log(u0), math.log(uend if uend else 50.0)), v0, args=(n,), method="DOP853", rtol=rtol, atol=1e-14, events=ev, dense_output=True)
    Y, Z, E, c = sol.y[:, -1]; u = math.exp(sol.t[-1])
    b1 = c * Z * (1 + e + e * u * E) - Y; b2 = c * E * Y - 2 * Z
    return sol, (b1 + c * e * b2), u


def kappa_x(n, Y, Z, c, u):
    """phi_tau at fixed x: (c Y - u Z)/(2 sqrt n)"""
    return (c * Y - u * Z) / (2 * math.sqrt(n))


def pair_difference(a, b, npts=400):
    """largest |m_a - m_b| and |Y_a - Y_b| (and as a part of the larger peak) on the forward side [0, T_f] and the backward side, T_f the
    shorter arrival time of the two; the backward side is the time before the end of the half echo, up to the shorter leaving time"""
    ta, la, _ = a.arrival_leave(); tb, lb, _ = b.arrival_leave()
    Tf = min(ta, tb); Tb = min(a.Delta / 2 - la, b.Delta / 2 - lb)
    out = {}
    for side, T in (("fwd", Tf), ("bwd", Tb)):
        s = np.linspace(0, T, npts)
        ta_ = s if side == "fwd" else a.Delta / 2 - s; tb_ = s if side == "fwd" else b.Delta / 2 - s
        out[side] = dict(T=T, m=float(np.abs(a.m(ta_) - b.m(tb_)).max()), y=float(np.abs(a.y0(ta_) - b.y0(tb_)).max()),
                         ypeak=float(max(np.abs(a.y0(ta_)).max(), np.abs(b.y0(tb_)).max())))
    return out


def planted(ks, kind):
    """a family of known orbits: m = q tanh(W_k sin(pi t / H)) with the plateau half widths growing by 0.4 per solution; 'fixed': both sides identical for all k (zero
    difference), 'drift': the forward curve changes by A e^-k"""
    q = 1 / math.sqrt(2); G = 96; H = 1.0; out = []
    for k in ks:
        Hk = H + 0.4 * k; th = np.linspace(0, Hk, G, endpoint=False); x = np.pi * th / Hk
        s = 1.0 if kind == "fixed" else 1.0 + 0.3 * math.exp(-0.5 * k) * (1 if mutate != "side" else 0)
        m = q * np.tanh(6 * s * np.sin(x) ** 1.0 * np.where(th < Hk / 2, 1, 1)) * np.sign(np.sin(x) + 1e-300)
        yy = 5.0 * np.cos(x)
        out.append(Orbit(G, math.pi / Hk, m, yy))
    return out


def selftest():
    bad = 0
    for kind, want_zero in (("fixed", False), ("drift", True)):
        os_ = planted(range(3, 8), kind)
        diffs = [pair_difference(os_[i], os_[i + 1])["fwd"]["m"] for i in range(4)]
        falls = all(diffs[i + 1] < diffs[i] for i in range(3))
        ok = (falls if kind == "drift" else max(diffs) < 0.02)
        print("ok  " if ok else "FAIL", f"planted {kind}: forward differences {[round(x, 4) for x in diffs]}")
        bad += not ok
    return bad


def orbit(folder, out):
    states = {}
    for name in sorted(os.listdir(folder)):
        mt = re.match(r"([a-z])(\d+)[_m]*_?D([\d.]+)", name)
        if not mt or not (name.endswith(".npz") or name.endswith(".txt.gz")): continue
        letter, k, D = mt.group(1), int(mt.group(2)), mt.group(3).rstrip("_")
        if name.startswith("s5_D10_n112") or name.startswith("s5_D9.5m65"): pass
        states.setdefault(float(D), {})[k if letter != "c" and letter != "k" else k] = name
    rows = []
    for D in sorted(states):
        ks = sorted(states[D])
        if len(ks) < 2: continue
        orb = {}
        for k in ks:
            orb[k], L = from_state(os.path.join(folder, states[D][k]), D)
            ta, la, dmin = orb[k].arrival_leave()
            print(f"D {D} solution {k} Delta {orb[k].Delta:.6f} arrival {ta:.3f} leave {la:.3f} (half echo {orb[k].Delta / 2:.3f}) least d {dmin:.4f}", flush=True)
        for k, k2 in zip(ks, ks[1:]):
            if k2 != k + 1: continue
            r = pair_difference(orb[k], orb[k2])
            for side in ("fwd", "bwd"):
                rows.append(dict(D=D, k=k, side=side, T=f"{r[side]['T']:.4f}", dm=f"{r[side]['m']:.5f}", dy=f"{r[side]['y']:.5f}", ypeak=f"{r[side]['ypeak']:.4f}"))
                print(f"  D {D} {k}->{k2} {side}: window {r[side]['T']:.3f}  max|dm| {r[side]['m']:.5f}  max|dY0| {r[side]['y']:.5f} (peak {r[side]['ypeak']:.3f})", flush=True)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, ["D", "k", "side", "T", "dm", "dy", "ypeak"]); w.writeheader(); w.writerows(rows)
    print("wrote", out)


if __name__ == "__main__":
    o = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    if "selftest" in sys.argv: sys.exit(1 if selftest() else 0)
    if "orbit" in sys.argv:
        orbit([a for a in sys.argv[2:] if not a.startswith("--")][0], o.get("out", f"{HERE}/data/drift_core_orbit.csv")); sys.exit(0)
    print(__doc__); sys.exit(2)
