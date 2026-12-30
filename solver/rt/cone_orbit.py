"""The half-period orbit x(sigma + T) = J x(sigma), J (q, W) = (-q, W), of the cone evolution (cone_core.py) by multiple
shooting: G windows of length T / G, unknowns X_0..X_{G-1} (nodal values on the interval [s_a, s_b]) and T, the
residuals Phi_{T/G}(X_j) - X_{j+1}, Phi_{T/G}(X_{G-1}) - J X_0 and a phase row <psi, X_0 - X_0^guess> = 0. Newton steps by a
dense solve of the bordered block matrix (float64).

    python3 cone_orbit.py PROFILE.npz --n 40 --G 35 --out OUT.npz       (start from a stored hp solution)
    python3 cone_orbit.py --start OUT.npz --D 3.9 --n 60 --out ...     (continue: re-solve a saved orbit at another D or n)

Exits 1 when the last Newton step leaves max|R| above 1e-9. --mutate=nojump closes the orbit with the identity in place of
J = diag(-1, 1) (a periodic orbit of period T instead of the half-period one) and must exit 1 from a stored orbit.
"""
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cone_core import Cone, bary_rows


def jmat(n1):
    return np.diag(np.r_[-np.ones(n1), np.ones(n1)])


def resample(C_from, C_to, x):
    """Values of the polynomial x (nodal on C_from.s) at the nodes of C_to (exact when C_to's interval is C_from's)."""
    R = bary_rows(C_from.s, C_to.s)
    n = C_from.n1
    return np.r_[R @ x[:n], R @ x[n:]]


def shoot(C, X, T, G, h):
    """Window ends Phi(X_j), monodromies U_j, f at the ends."""
    n1 = C.n1
    m = 2 * n1
    ends = np.zeros_like(X)
    Us = np.zeros((G, m, m))
    fs = np.zeros_like(X)
    for j in range(G):
        e, U = C.flow_tan(X[j], T / G, h)
        ends[j], Us[j] = e, U
        fs[j] = C.rhs(e)
    return ends, Us, fs


def newton(C, X, T, G, h, psi, x0g, it_max=12, tol=1e-12, log=print, chord=False, jump=True):
    n1 = C.n1
    m = 2 * n1
    J = jmat(n1) if jump else np.eye(m)
    for it in range(it_max):
        t0 = time.time()
        ends, Us, fs = shoot(C, X, T, G, h)
        R = np.zeros((G, m))
        R[:-1] = ends[:-1] - X[1:]
        R[-1] = ends[-1] - J @ X[0]
        ph = psi @ (X[0] - x0g)
        res = np.abs(R).max()
        N = G * m + 1
        A = np.zeros((N, N))
        for j in range(G):
            A[j * m:(j + 1) * m, j * m:(j + 1) * m] = Us[j]
            if j < G - 1:
                A[j * m:(j + 1) * m, (j + 1) * m:(j + 2) * m] = -np.eye(m)
            A[j * m:(j + 1) * m, -1] = fs[j] / G
        A[(G - 1) * m:G * m, 0:m] = -J
        A[-1, 0:m] = psi
        rhs = -np.r_[R.ravel(), ph]
        d = np.linalg.solve(A, rhs)
        dX = d[:-1].reshape(G, m)
        dT = d[-1]
        log(f"  newton {it}: max|R| {res:.3e}  |phase| {abs(ph):.1e}  max|dX| {np.abs(dX).max():.3e}  dT {dT:.3e}  "
            f"T {T:.15f}  {time.time() - t0:.1f}s")
        X = X + dX
        T = T + dT
        if np.abs(dX).max() < tol and res < 1e-9:
            break
    return X, T, res


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("prof", nargs="?")
    ap.add_argument("--n", type=int, default=40)
    ap.add_argument("--fit", type=int, default=26)
    ap.add_argument("--G", type=int, default=35)
    ap.add_argument("--h", type=float, default=0.006)
    ap.add_argument("--sa", type=float, default=-0.25)
    ap.add_argument("--sb", type=float, default=1.0)
    ap.add_argument("--out", required=True)
    ap.add_argument("--start")
    ap.add_argument("--D", type=float)
    ap.add_argument("--mutate")
    a = ap.parse_args()
    if a.start:
        d = np.load(a.start)
        D = a.D if a.D else float(d["D"])
        Cs = Cone(float(d["D"]), int(d["n"]), float(d["sa"]), float(d["sb"]))
        C = Cone(D, a.n, a.sa, a.sb)
        X = np.array([resample(Cs, C, x) for x in d["X"]])
        T = float(d["T"])
        G = X.shape[0]
        psi = np.r_[0 * C.s, 0 * C.s]
        x0g = X[0].copy()
        psi = C.rhs(x0g)
        psi = psi / np.linalg.norm(psi)
    else:
        from cone_guess import Guess
        g = Guess(a.prof)
        D, T, G = g.D, g.T, a.G
        C = Cone(D, a.n, a.sa, a.sb)
        n1 = C.n1
        X = np.zeros((G, 2 * n1))
        # least-squares Chebyshev fit of the mapped data away from the centre and the anchor
        xs = np.linspace(-1, 1, 400)
        sg_pts = (a.sa + a.sb) / 2 + (a.sb - a.sa) / 2 * xs
        keep = (np.abs(sg_pts) > 0.03) & (sg_pts < 0.985)
        sp = sg_pts[keep]
        V = np.polynomial.chebyshev.chebvander(((2 * sp - (a.sa + a.sb)) / (a.sb - a.sa)), a.fit)
        Vn = np.polynomial.chebyshev.chebvander(((2 * C.s - (a.sa + a.sb)) / (a.sb - a.sa)), a.fit)
        for j in range(G):
            sg = j * T / G
            Psi, W, _ = g.fields(sg, sp)
            Psic = np.linalg.lstsq(V, Psi, rcond=None)[0]
            Wc = np.linalg.lstsq(V, W, rcond=None)[0]
            Psin, Wn = Vn @ Psic, Vn @ Wc
            X[j] = np.r_[C.s * (C.Dm @ Psin) + 2 * Psin, Wn]
        x0g = X[0].copy()
        psi = C.rhs(x0g)
        psi = psi / np.linalg.norm(psi)
    print(f"D {D}  n {C.n}  G {G}  T0 {T:.15f}")
    try:
        X, T, res = newton(C, X, T, G, a.h, psi, x0g, jump=a.mutate != "nojump")
    except (ValueError, np.linalg.LinAlgError) as e:
        print(f"FAIL: Newton stopped: {e}")
        sys.exit(1)
    np.savez(a.out, D=D, n=C.n, sa=C.sa, sb=C.sb, X=X, T=T, res=res)
    print(f"saved {a.out}  T {T:.15f}  res {res:.3e}")
    if res > 1e-9:
        print(f"FAIL: max|R| = {res:.3e} above 1e-9")
        sys.exit(1)


if __name__ == "__main__":
    main()
