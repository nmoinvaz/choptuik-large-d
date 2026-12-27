#!/usr/bin/env python3
"""nk_box_tau.py: a stored sample of nk_box.py with H frozen above a higher power N0 (#361, proof/A_all_second_box.md).

    python3 nk_box_tau.py LO HI K DIR J M N I OUT [the options the samples were made with] --freeze=N0 [--mutate=XA|power|freeze]

nk_box.py carries values from the nodes to the box with H frozen above a power N0, so that it has no pole near the box, and takes N0 = Jc + dN, the last power of its
window. Any N0 at or above the window will do: H and the frozen H then agree on every power of the window, the remainder's bound |H| <= 1 holds for both, and the ball E
was enclosed in holds the frozen fixed point too, so every stored norm bounds the frozen fields. Below the window nothing bounds them. A sample's own bounds hold for the true H at its node, and the frozen H enters in two places only: tau, the change of a column and of X'F
at real e, which falls like q^-(N0 + 1) for every weight q at which E's equation contracts, and the bound B on the ellipses (middle sample), where |H| is at most
(1 + |e|)/(1 - (2 N0 + 1) max(0, -Re e)) and the pole at e = -1/(2 N0 + 1) must stay outside. On every power above the window the frozen H at e' differs from
H at the center by at most 1 + that bound; times the remainder of what H acts on, this is a term of nk_box.py's `change` already.
This script forms the fields of the sample again and takes everything else from the stored file. With N0 = Jc + dN it must give the stored tV and tF, and B, to 1e-9, or
it exits 1 and writes nothing. Then it writes OUT/s<N>_<I>.npz, the stored sample with tV, tF and B at N0 = --freeze and the number `freeze`. nk_box.py and nk_point.py are
imported as they are on disk: they must be the samples' files, whose hash the samples' tag holds. poly.json must be in OUT too for the join.
--mutate=XA (|X'A| 0.1% larger), --mutate=power (one power less) and --mutate=freeze (B's bound of |H| at one power more) must exit 1. --freeze and --mutate are taken off
the command line before nk_box.py reads it."""
import os
import sys
import time
from types import SimpleNamespace

import numpy as np

own = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith(("--freeze=", "--mutate=")))
sys.argv = [sys.argv[0]] + [v for v in sys.argv[1:] if not v.startswith(("--freeze=", "--mutate="))]

from fractions import Fraction  # noqa: E402

from flint import arb  # noqa: E402

import nk_box  # noqa: E402  reads its options at import
import nk_point  # noqa: E402
from nk_box import ELL, Norms, Xround, ball, cheb, node  # noqa: E402
from nk_fixed import Fld, Z0, top, up  # noqa: E402

mutate = own.get("mutate")
assert mutate in (None, "XA", "power", "freeze") and "freeze" in own, __doc__
KEYS = ("c", "W", "G", "Y1", "Z1", "R1", "Z", "Y", "E", "P")


class Frozen:
    """an Exact whose N, which ellipse reads for the bound of |H| and its pole, is the frozen power"""
    def __init__(s, exact, N): s.exact, s.N = exact, N
    def __call__(s, sigma, x): return s.exact(sigma, x)


def tau(s, p, mt, far, k, de, XA, norms, N):
    """nk_box.py's tV and tF with H frozen above the power N; norms: (weight, Norms) with the norms raised for the neighborhood"""
    f = far.n; b, rf = mt.e0 + de, p.rf; t = b / (1 - b); TE = Td = Tw = np.inf; N -= mutate == "power"
    for q, v in norms:
        if not v.q < 1: continue
        u, rx = v.n, rf * q; TE = min(TE, q ** -float(N + 1) * (u["P"] + t * rx * u["E"] * (u["P"] + u["E"]))); arg = lambda src, d: u["Z1"] * (u["W"] * d / 2 + src) + u["R1"] * d
        Td = min(Td, q ** -float(N - p.J) * (u["Y1"] + arg(u["c"] / rx, v.d0))); zs = u["Z"] * k / mt.w0; Tw = min(Tw, q ** -float(N + 1) * arg(zs, u["Z1"] * zs / (1 - v.q)))
    if TE == np.inf: return np.inf, np.inf
    q, d0 = far.q, top(far.d0, f["Z1"] * f["Z"] * k / mt.w0 / (1 - far.q)); src = top(f["c"] / rf, f["Z"] * k / mt.w0); tE = 1.01 * TE / (1 - q)
    if not (q < 0.9 and tE < 1e-6): return np.inf, np.inf
    dc = 1.01 * f["c"] * rf * tE / 2; dW = dc * f["Y"]; dZ = 1.01 * k * dW / rf; ds = top(dc / rf, dZ * k / mt.w0); dG = 1.01 * (dc * f["Z"] + f["c"] * dZ); dP = 1.01 * b * rf * f["Z"] * dZ
    dd = (top(Td, Tw) + t * rf * tE * f["Y"] + 1.01 * b * rf * ((1 + t * rf * f["E"]) * dZ + t * rf * tE * f["Z"]) * (f["W"] * d0 / 2 + src) + f["Z1"] * (dW * d0 / 2 + ds) + t * rf * (dP + 2 * tE) * d0) / (1 - q) * 1.01
    tV = 1.01 * XA * (rf * f["G"] * dd / 2 + dG * rf * d0 / 2 + dc * (f["W"] * d0 / 2 + src) + f["c"] * (dW * d0 / 2 + f["W"] * dd / 2 + ds) + dG * k / mt.w0) + Xround(s.nX) * (2 + far.op)
    return tV, 1.01 * XA * dG + Xround(s.nX) * up(sum((abs(z) for z in p.inblock()), arb(0)))


def main():
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; t0 = time.time()
    s = nk_box.Box(Fraction(a[0]), Fraction(a[1]), int(a[2]), a[3], int(a[4]), int(a[5])); N, i, out = int(a[6]), int(a[7]), a[8]; name = f"s{N}_{i}.npz"
    with np.load(os.path.join(s.dir, name)) as v: v = {k: v[k] for k in v.files}
    assert int(v["N"]) == N and int(v["i"]) == i and v["box"].tolist() == s.tag(), "the sample was made with other files or options"
    assert not os.path.exists(os.path.join(out, name)), f"{out}/{name} is there"
    # as sample does, without X'
    x = node(i, N); p = s.point(x); s.read(p); t = cheb(ball(x), s.K); add = lambda C: [[sum((v * c for v, c in zip(q, t)), Z0) for q in zip(*r)] for r in zip(*C)]
    p.defect(add(s.Y), sum((v * c for v, c in zip(s.w, t)), arb(0)), Fld.of([[v.mid() for v in r] for r in add(s.Eh)], p.L), True, 5)
    xs = sorted([float(node(k, N)) for k in range(N)]); g = [-1.0] + [(u + v) / 2 for u, v in zip(xs, xs[1:])] + [1.0]; r = xs.index(float(x)); gap = max(g[r + 1] - xs[r], xs[r] - g[r]) * (1 + 1e-9)
    k2 = np.minimum(2.0, np.arange(s.K) ** 2 * gap); de = float(s.h) * gap; low = max(float(s.a), float(p.e) - de); w1 = float(s.aw @ k2); k = 1 / (1 - w1 / float(p.w)) * (1 + 1e-12)
    st = p.st; st.derivative_fields(); p.exact = nk_point.Exact(st); fl = {q: getattr(st, q).floats() for q in KEYS}
    mt = SimpleNamespace(st=st, f={q: y[0] for q, y in fl.items()}, err={q: y[1] for q, y in fl.items()}, w0=float(st.w), e0=float(st.e), rf=float(st.rho))
    near = lambda n, mt, sigma, q: s.change(p.exact, mt, de, float(s.normY(sigma, q) @ k2), w1, sigma, q, low)
    far = Norms(mt, extra=True, near=near); XA = float(v["XA"]) * (1.001 if mutate == "XA" else 1)
    norms = [(q, Norms(mt, x=q, extra=True, near=near)) for q in [q for q in np.arange(1.1, 1.75, 0.05) if Norms(mt, x=q).q < 0.5][-1:-6:-2]]
    bound = lambda n: (*tau(s, p, mt, far, k, de, XA, norms, n), *(np.array([s.ellipse(Frozen(p.exact, n + (mutate == "freeze")), mt, v) for v in ELL]).ravel() if "B" in v else ()))
    old, had = bound(p.N), (float(v["tV"]), float(v["tF"]), *(v["B"].ravel() if "B" in v else ())); same = all(y == z or abs(y / z - 1) < 1e-9 for y, z in zip(old, had))
    print(f"node {i}/{N}: {len(xs)} nodes, {time.time() - t0:.0f} s; weights that contract {', '.join(f'{q:.2f}' for q, n in norms if n.q < 1)}; frozen above {p.N}: tau {old[0]:.6e}, {old[1]:.6e}"
          f"{' and ' + str(len(had) - 2) + ' ellipse bounds' if len(had) > 2 else ''}; stored {had[0]:.6e}, {had[1]:.6e}: {'the same' if same else 'NOT THE SAME'}", flush=True)
    if not same: return 1
    at = int(own["freeze"]); assert at >= p.N, "the powers of the window keep H"; new = bound(at)
    v["tV"], v["tF"], v["freeze"] = np.array(new[0]), np.array(new[1]), np.array(at)
    if "B" in v: v["B"] = np.array(new[2:]).reshape(-1, 2); print("ellipses:", " ".join(f"{q:.0f}: {b[0]:.1e}, {b[1]:.1e};" for q, b in zip(ELL, v["B"])))
    np.savez(os.path.join(out, name), **v); print(f"node {i}/{N}: frozen above {at}: tau {new[0]:.2e}, {new[1]:.2e} (above {p.N}: {had[0]:.2e}, {had[1]:.2e}); {time.time() - t0:.0f} s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
