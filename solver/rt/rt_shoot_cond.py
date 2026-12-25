"""The condition of rtshoot's system against D, and the gain of each stretch of xi, from its Jacobian at solved or mapped states.

    python3 solver/rt/rt_shoot_cond.py RTSHOOT STATE.rts ...

RTSHOOT is a build with the command `jac STATE OUT`. A row per state: the largest and smallest singular values and their
ratio; the 2-norm of the centre series' block, of the largest interior step and of the light-cone series' block, that is, how much
each stretch amplifies an error of the values it starts from; the same light-cone norm for the harmonics 0 to 4 of t alone;
and xi^-(D - 2) at the last node, the growth of omega_1' = -(D - 2) omega_1 / xi from the light cone inward.
"""
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rt_shoot import read
from rt_shoot_svd import jac


def low(M, n, fields):
    """An orthonormal basis of the harmonics 0..4 for each of n fields of M points."""
    t = 2 * np.pi * np.arange(M) / M
    B = np.array([np.ones(M)] + [f(k * t) for k in range(1, 5) for f in (np.cos, np.sin)])
    B /= np.linalg.norm(B, axis=1)[:, None]
    return np.kron(np.eye(n)[:, fields], B.T)


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    print("state                    D        M  last   sigma_max sigma_min condition  centre   interior  cone     cone 0..4  xi^-(D-2)")
    for p in sys.argv[2:]:
        h, z = read(p)
        M, K, x = h["M"], len(h["nodes"]), h["nodes"][-1]
        zz = np.zeros((2, z.shape[1]))
        zz[:min(2, len(z))] = z[:2]
        J = jac(sys.argv[1], h, zz, [])
        s = np.linalg.svd(J, compute_uv=False)
        n2 = lambda A: np.linalg.norm(A, 2)
        r = 7 * M
        cen = n2(J[:r, :3 * M])
        mid = max(n2(J[r * (i + 1):r * (i + 2), 3 * M + r * i:3 * M + r * (i + 1)]) for i in range(K - 1))
        C = J[r * K:r * (K + 1), 3 * M + r * K:3 * M + r * K + 4 * M]
        print(f"{os.path.basename(p):22s} {h['D']:8.4f} {M:3d} {x:5.3f}   {s[0]:.1e}   {s[-1]:.1e}   {s[0] / s[-1]:.1e}   {cen:.1e}  {mid:.1e}  "
              f"{n2(C):.1e}  {n2(C @ low(M, 4, [0, 1, 2])):.1e}    {x ** (2 - h['D']):.1e}", flush=True)


if __name__ == "__main__":
    main()
