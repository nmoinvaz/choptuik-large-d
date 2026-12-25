"""The poles of rtshoot's mode matrix, which the winding of det M counts with the sign -1.

    python3 solver/rt/rt_shoot_poles.py STATE ... [--box=re0,re1,im0,im1] [--least=0]
    python3 solver/rt/rt_shoot_poles.py STATE --log=LOG [--mutate=k|mean|omega_2]

At the light cone (xi = 1) the order-k coefficient of omega_i^+ solves (d/dt + rate + kappa_i(t) + k mu) p = r, which is
singular at rate = -<kappa_i> - k mu + i m, with m whole for omega_2 (k >= 1) and omega_3 (k >= 0) and half-odd for omega_4
(k >= 0), since omega_4 changes sign with half a period. Those of omega_2 are double poles of det M, so its sign on the real
axis does not change there: measured (the winding number about one is -2), not derived. kappa_i as in
solver/rt/shoot/src/eqs.rs (cone_kappas). The number of zeros in a box is the winding number of det M around it plus the
number of these poles inside, omega_2's counted twice. Prints those with a real part above --least.

--log checks them against the small boxes of a log of `rtshoot modes STATE --box=...`, each about one pole and free of
zeros: the winding number must be minus the number of poles inside, exit 1 when it is not or the log has no box with a pole.
--mutate=k counts the orders from one too many, mean halves the mean of kappa, omega_2 counts its poles once: each must fail
on the log of a box it changes.
"""
import math
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rt_shoot_check import read, unpack_z  # noqa: E402

BOX = re.compile(r"box (\S+?)\.\.(\S+) \+ \((\S+?)\.\.(\S+?)\)i: (-?\d+) zeros(?: less poles)? \(\S+ turns, (\w+)"
                 r"(?:, their sum|\), their sum) (\S+) (\S+?)i; (\d+) values, (\d+) s")


def poles(path, mutate=None):
    """[(name, k, real part, imaginary part modulo 1)] of a state, and D, mu"""
    h, z = read(path)
    _, _, (p, m, _, _), mu = unpack_z(h, z)
    D, M = h["D"], h["M"]
    n1, n2, n3 = D - 1, D - 2, D - 3
    k = np.fft.fftfreq(M, 1 / M)
    k[M // 2] = 0
    dp = np.real(np.fft.ifft(1j * k * np.fft.fft(p)))
    s, d = p + m, p - m
    a = 2 * mu - s
    w = np.sqrt(a * a - (4 * (mu * m - dp) + n2 * d * d - s * s) / n3) - a
    kap = [np.mean(n1 * m - n3 * (p - w)) / 2, mu, mu - np.mean(mu - m) * n2 / 2]
    if mutate == "mean":
        kap = [v / 2 for v in kap]
    out = []
    for i, (kk, first, im) in enumerate(zip(kap, (1, 0, 0), (0.0, 0.0, 0.5))):
        first += mutate == "k"
        out += [(f"omega_{i + 2}", j, -kk - j * mu, im) for j in range(first, 60)]
    return out, D, mu


def inside(ps, b, mutate=None):
    """The poles inside the box b, each as often as its order, as complex numbers"""
    return [complex(x, im + j) for name, _, x, im in ps if b[0] < x < b[1]
            for j in range(math.ceil(b[2] - im), math.floor(b[3] - im) + 1)
            for _ in range(2 if name == "omega_2" and mutate != "omega_2" else 1)]


def check(state, log, mutate):
    ps, _, _ = poles(state, mutate)
    bad = seen = 0
    for m in BOX.finditer(open(log).read()):
        b, n = [float(v) for v in m.groups()[:4]], int(m[5])
        k = len(inside(ps, b, mutate))
        ok = m[6] == "resolved" and k == -n
        bad += not ok
        seen += n < 0
        print(f"box {b}: winding number {n} ({m[6]}), poles inside {k}{'' if ok else ' FAIL'}")
    print("FAIL" if bad or not seen else "ok")
    sys.exit(1 if bad or not seen else 0)


def main():
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    least = float(kw.get("least", 0))
    box = [float(v) for v in kw["box"].split(",")] if "box" in kw else None
    files = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not files:
        sys.exit(__doc__)
    if "log" in kw:
        check(files[0], kw["log"], kw.get("mutate"))
    for f in files:
        ps, D, mu = poles(f)
        print(f"{os.path.basename(f)}: D {D:.6g} mu {mu:.10f}")
        for name, k, x, im in ps:
            if x > least:
                print(f"  {name} order {k}: rate {x:.6f}{' + i/2' if im else ''}")
        if box:
            print(f"  poles in the box {kw['box']}: {len(inside(ps, box))}")


if __name__ == "__main__":
    main()
