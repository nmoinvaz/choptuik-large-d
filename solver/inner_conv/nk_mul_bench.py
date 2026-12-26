#!/usr/bin/env python3
"""nk_mul_bench.py BOXDIR a b K J M N i [the options of nk_box.py] --pieces=j0,j0,...: nk_point.Matrices.sweep as it is, with the rows below the piece's first power left out (skip),
and with that and real products in the cos/sin basis (real), on the same pieces of columns at one node of a stored box; seconds of each and the largest difference. Survey of notes/CRATE_SURVEY.md, no certificate."""
import sys, time
from fractions import Fraction
import numpy as np
import nk_box, nk_point
from nk_point import Matrices, kw


class Skip(Matrices):
    """a piece's columns start at power j0, and only B lowers a power, by one: the rows below j0 - 1 are zero"""
    lo = 0
    def unit(s, name, ra, j0=0, j1=None): return super().unit(name, ra, j0, j1)[s.lo:]
    def mul(s, name, ra, rb, X):
        T = s.toep(name, ra, rb); n = len(X); out = np.zeros((n, len(ra), X.shape[2]), s.dt)
        for d, t in enumerate(T[:n]):
            if t.any(): out[d:] += np.matmul(t, X[:n - d])
        return out
    def B(s, X): out = np.zeros_like(X); out[:-1] = s.b[s.lo:-1, :, None] * X[1:]; return out
    def I(s, X): out = np.zeros_like(X); out[1:] = X[:-1] * (s.rf / 2 / np.arange(s.lo + 1, s.N1 + 2))[:, None, None]; return out


class Real(Skip):
    """the same with T in the basis cos, sin: real, since every field is real"""
    def real_t(s, name, ra, rb):
        memo = s.__dict__.setdefault("rt", {}); k = (name, len(ra), len(rb), s.ab)
        if k not in memo:
            f = s.f[name]; h = f.shape[1] // 2; n = min(s.N1 + 2, len(f)); at = lambda d, m: np.where(abs(m) <= h, f[d][np.clip(m + h, 0, 2 * h)], 0); p, q = ra[ra > 0], rb[rb > 0]; z0, z1 = (0 in ra), (0 in rb); out = []
            for d in range(n):
                # g = f x, x = sum over q > 0 of (u cos + v sin) + x0; T maps (x0, u, v) to (g0, U, V)
                A, S = at(d, p[:, None] - q[None]), at(d, p[:, None] + q[None]); uu, uv, vu, vv = (A + S).real, (A - S).imag, -(A + S).imag, (A - S).real
                t = np.block([[uu, uv], [vu, vv]])
                if z1: c = at(d, p); t = np.hstack([np.concatenate([2 * c.real, -2 * c.imag])[:, None], t])
                if z0: r = at(d, q); top = np.concatenate([r.real, -r.imag])[None]; t = np.vstack([np.hstack([[[f[d][h].real]], top]) if z1 else top, t])
                out.append(t)
            memo[k] = out
        return memo[k]
    @staticmethod
    def fold(X, r):
        """x_m for +-m to (x0, u, v), u = x_m + x_-m, v = i (x_m - x_-m)"""
        P, Q = X[:, r > 0], X[:, r < 0][:, ::-1]; return np.concatenate(([X[:, r == 0]] if 0 in r else []) + [P + Q, 1j * (P - Q)], 1)
    @staticmethod
    def spread(Y, r):
        z = int(0 in r); n = (r > 0).sum(); u, v = Y[:, z:z + n], Y[:, z + n:]; P, Q = (u - 1j * v) / 2, (u + 1j * v) / 2; return np.concatenate([Q[:, ::-1]] + ([Y[:, :1]] if z else []) + [P], 1)
    def mul(s, name, ra, rb, X):
        T = s.real_t(name, ra, rb); F = np.ascontiguousarray(s.fold(X, rb)); n, w, nk = F.shape; R = F.view(float).reshape(n, w, 2 * nk); out = np.zeros((n, T[0].shape[0], 2 * nk))
        for d, t in enumerate(T[:n]):
            if t.any(): out[d:] += np.matmul(t, R[:n - d])
        return s.spread(out.view(complex), ra)


def main():
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; box = nk_box.Box(Fraction(a[1]), Fraction(a[2]), int(a[3]), a[0], int(a[4]), int(a[5])); x = nk_box.node(int(a[7]), int(a[6])); p = box.point(x); t0 = time.time(); box.read(p); box.at(p, x); p.st.derivative_fields(); print(f"fields {time.time() - t0:.1f} s; N1 {p.N1} Lm {p.Lm} M2 {p.M2}", flush=True)
    keep = Matrices.sweep; Matrices.sweep = lambda s, put: None; mt = {k: c(p.st, p.J, p.M2, p.Lm, p.N1, p.tol) for k, c in (("old", Matrices), ("skip", Skip), ("real", Real))}; Matrices.sweep = keep; step = int(kw.get("chunk", 12)); total = {k: 0.0 for k in mt}
    for j0 in [int(v) for v in kw["pieces"].split(",")]:
        got = {}
        for k, m in mt.items():
            m.lo = max(j0 - 1, 0) if k != "old" else 0; keepf = m.b, m.a, m.h; t = time.time(); got[k] = piece(m, j0, min(j0 + step, m.J1 + 1)); s_ = time.time() - t; total[k] += s_; print(f"  piece {j0}: {k} {s_:.2f} s", flush=True)
        big = np.abs(got["old"]).max(); full = got["old"][max(j0 - 1, 0):]; print(f"  skip against old: bits {'equal' if (full == got['skip']).all() and not got['old'][:max(j0 - 1, 0)].any() else 'DIFFER'}; real against old {np.abs(full - got['real']).max() / big:.1e} of the largest entry, by column sums {(np.abs(full - got['real']).sum((0, 1)) / np.abs(full).sum((0, 1))).max():.1e}", flush=True)
    print({k: round(v, 2) for k, v in total.items()}, "skip %+.1f %%, real %+.1f %%" % tuple(100 * (total[k] / total["old"] - 1) for k in ("skip", "real")))


def piece(s, j0, j1):
    """the body of Matrices.sweep for one piece, for arrays that hold the rows s.lo and up"""
    lo, N1, e = getattr(s, "lo", 0), s.N1, s.e0; S_Z = s.B(s.unit("c", s.o, j0, j1)); S_Y = s.unit("Y1", s.v, j0, j1); H = s.h[lo:, :, None]; d = H * S_Y; m_it = 0
    def rest(d): k = s.I(d); return k, S_Z + s.B(s.mul("W", s.o, s.v, k))
    while e:
        k, dZ = rest(d); new = H * (S_Y + s.mul("Z1", s.v, s.o, dZ) + s.mul("R1", s.v, s.v, d)); rem = float(np.abs(new - d).sum((0, 1)).max()) * s.q / (1 - s.q) * 1.001; d = new; m_it += 1
        if rem < s.tol or m_it >= 12: break
    k, dZ = rest(d); P = s.mul("G", s.o, s.v, k) + s.mul("c", s.o, s.o, dZ); P *= s.a[lo:, :, None]; s.last = m_it; return P[:N1 + 1 - lo]


if __name__ == "__main__": main()
