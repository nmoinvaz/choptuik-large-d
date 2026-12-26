#!/usr/bin/env python3
"""mode_hlu.py: the LU of mode_dd.py's float64 block by its structure in the power j (#361), for mode_dd.py --lu=block.

With the unknowns ordered power by power, (h_0, k_0), (h_1, k_1), ..., the block L couples a power only to the powers below it and to h of the next one, so the
transpose T of L - z is zero below its first block subdiagonal.  Gaussian elimination with partial pivoting then meets nonzeros, in the columns of power b, only
in the rows left over from power b - 1 and in the rows of power b + 1: the pivots are those of a dense LU of T, and the cost falls from order J^3 n^3 to order
J^2 n^3 (n = M + 1).  A dense row and column (the border of the eigenpair's Newton iteration) take part in the pivoting at every step.

StructuredDD does the same elimination in complex double-double on the block's double-double entries, by the kernel mode_hlu_dd.cpp.  A C++ compiler builds it
on first use into the temporary folder (CXX, else g++ or clang++); nothing else needs one.

    mode_hlu.py check [--mutate=fill|pivot]     random matrices of the block's shape: determinant, solves and transposed solves against numpy's dense routines;
                                              exit 1 when the determinant differs by more than 1e-10, or a solve's error is above 30 times the dense one's (and 1e-10).
                                              Then the double-double kernel against python-flint's ball arithmetic on blocks near an eigenvalue, where float64 has
                                              no digit left.  fill leaves out one power's update, pivot takes no pivots."""
import ctypes
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction

import numpy as np
import scipy.linalg as sl
from scipy.linalg.lapack import zgetrf

MUTATE = ""


class HessLU:
    """the LU of a square matrix that is zero below its first block subdiagonal (blocks of nb, the last may be a dense border of size 1)"""

    def __init__(s, T, nb, border=0):
        """T: complex array of order nb * blocks + border, overwritten.  Its last `border` rows and columns are dense."""
        s.T, s.nb, s.border = T, nb, border
        s.n = len(T)
        inner = s.n - border
        assert inner % nb == 0
        s.nblocks = inner // nb
        s.steps = []
        bord = np.arange(inner, s.n)
        carried = np.concatenate([np.arange(0, min(nb, inner)), bord])   # the rows that hold what the earlier steps left
        held = T[carried]                                                # their entries in the columns still to be eliminated
        eye = np.eye(nb, dtype=complex)
        for b in range(s.nblocks):
            c0, c1 = b * nb, (b + 1) * nb
            new = np.arange(c1, c1 + nb) if b + 1 < s.nblocks else np.arange(0)
            rows = np.concatenate([carried, new])
            act = np.concatenate([held, T[c1:c1 + len(new), c0:]]) if len(new) else held      # columns c0 onward
            panel = np.asfortranarray(act[:, :nb])
            if MUTATE == "pivot":
                lu, piv = panel, np.arange(nb)
                for i in range(nb):
                    lu[i + 1:, i] /= lu[i, i]
                    lu[i + 1:, i + 1:] -= np.outer(lu[i + 1:, i], lu[i, i + 1:])
            else:
                lu, piv, info = zgetrf(panel, overwrite_a=True)
                assert info >= 0
            perm = np.arange(len(rows))
            for i, p in enumerate(piv):
                perm[i], perm[p] = perm[p], perm[i]
            trail = act[perm, nb:]
            linv = sl.solve_triangular(lu[:nb], eye, lower=True, unit_diagonal=True, check_finite=False)      # U12 by a product: faster than trsm
            u12 = linv @ trail[:nb]
            rest = trail[nb:]
            if not (MUTATE == "fill" and b == s.nblocks // 2):
                rest -= lu[nb:] @ u12
            T[c0:c1, c1:] = u12
            own = (rows >= c0) & (rows < c1)                              # the positions c0..c1 are among the rows; U goes there
            assert int(own.sum()) == nb
            carried = rows[~own]                                        # the other positions take the Schur complement
            target = np.concatenate([np.arange(c0, c1), carried])
            held = rest
            where = {int(r): i for i, r in enumerate(rows)}
            sign = _parity(perm) ^ _parity(np.array([where[int(r)] for r in target]))
            s.steps.append((rows, perm, np.asfortranarray(lu), c0, c1, target, sign))
        if border:
            assert len(carried) == border
            s.last_rows = carried
            s.last = sl.lu_factor(held, check_finite=False)

    def logdet(s):
        """log det T, up to a multiple of 2 pi i"""
        val = 0j
        swaps = 0
        for rows, perm, lu, c0, c1, target, sign in s.steps:
            val += np.sum(np.log(np.diag(lu[:s.nb])))
            swaps += sign
        if s.border:
            lu, piv = s.last
            val += np.sum(np.log(np.diag(lu)))
            swaps += int(np.sum(piv != np.arange(len(piv))))
        return val + 1j * np.pi * (swaps % 2)

    def solve(s, b):
        """T x = b"""
        y = np.array(b, complex)
        nb = s.nb
        inner = s.n - s.border
        out = np.empty_like(y)
        for rows, perm, lu, c0, c1, target, sign in s.steps:
            v = y[rows][perm]
            v[:nb] = sl.solve_triangular(lu[:nb], v[:nb], lower=True, unit_diagonal=True, check_finite=False)
            v[nb:] -= lu[nb:] @ v[:nb]
            out[c0:c1] = v[:nb]
            y[target[nb:]] = v[nb:]
        x = np.empty_like(y)
        if s.border:
            x[inner:] = sl.lu_solve(s.last, y[s.last_rows], check_finite=False)
        for rows, perm, lu, c0, c1, target, sign in s.steps[::-1]:
            x[c0:c1] = sl.solve_triangular(lu[:nb], out[c0:c1] - s.T[c0:c1, c1:] @ x[c1:], lower=False, check_finite=False)
        return x

    def solve_t(s, b):
        """T^T x = b"""
        c = np.array(b, complex)
        nb = s.nb
        inner = s.n - s.border
        w = np.empty_like(c)                                    # U^T w = b
        for rows, perm, lu, c0, c1, target, sign in s.steps:
            w[c0:c1] = sl.solve_triangular(lu[:nb], c[c0:c1], trans="T", lower=False, check_finite=False)
            c[c1:] -= s.T[c0:c1, c1:].T @ w[c0:c1]
        y = np.zeros_like(c)
        if s.border:
            y[s.last_rows] = sl.lu_solve(s.last, c[inner:], trans=1, check_finite=False)
        for rows, perm, lu, c0, c1, target, sign in s.steps[::-1]:
            v = np.concatenate([w[c0:c1], y[target[nb:]]])
            v[:nb] -= lu[nb:].T @ v[nb:]
            v[:nb] = sl.solve_triangular(lu[:nb], v[:nb], trans="T", lower=True, unit_diagonal=True, check_finite=False)
            y[rows[perm]] = v
        return y


def _parity(perm):
    """the parity of a permutation given as an array"""
    seen = np.zeros(len(perm), bool)
    par = 0
    for i in range(len(perm)):
        if not seen[i]:
            j, length = i, 0
            while not seen[j]:
                seen[j] = True
                j = perm[j]
                length += 1
            par ^= (length - 1) & 1
    return par


class Structured:
    """mode_dd.py's float64 block (A, C, Q, d1, d2) as the transpose of L ordered power by power; lu(z) is its structured LU at z"""

    def __init__(s, b64, n):
        A, C, Q, _, d2 = b64
        N = len(d2)
        J1 = N // n
        s.N, s.n = N, n
        nb = 2 * n
        T = np.zeros((2 * N, 2 * N), complex)
        for r in range(J1):
            hr = slice(r * n, (r + 1) * n)
            for c in range(min(r + 2, J1)):
                hc = slice(c * n, (c + 1) * n)
                block = np.zeros((nb, nb), complex)
                block[:n, :n] = A[hr, hc]
                block[:n, n:] = C[hr, hc]
                block[n:, :n] = Q[hr, hc]
                if r == c:
                    block[n:, n:] = -np.diag(d2[hr])
                T[c * nb:(c + 1) * nb, r * nb:(r + 1) * nb] = block.T
        s.T0 = T
        s.h = (np.arange(J1)[:, None] * nb + np.arange(n)[None, :]).ravel()       # where h and k of the dense order sit
        s.k = s.h + n

    def lu(s, z, column=None, row=None):
        """the LU at z of L - z, or with column (h, k) and row (on h) of [[L - z, -column], [row^T, 0]]"""
        border = 0 if column is None else 1
        m = 2 * s.N
        T = np.zeros((m + border, m + border), complex)
        T[:m, :m] = s.T0
        d = np.arange(m)
        T[d, d] -= z
        if border:
            T[s.h, m] = row
            T[m, s.h] = -column[0]
            T[m, s.k] = -column[1]
        return Factor(s, HessLU(T, 2 * s.n, border))


# ---- the same in complex double-double, by mode_hlu_dd.cpp ----------------------------------------------------------------------------------

_LIB = None


def kernel():
    """the compiled mode_hlu_dd.cpp, built once per source into the temporary folder"""
    global _LIB
    if _LIB is None:
        src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "mode_hlu_dd.cpp")
        cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
        if not cxx: raise SystemExit("mode_hlu_dd.cpp needs a C++ compiler: set CXX")
        flags = ["-O3", "-march=native", "-ffp-contract=off", "-fno-math-errno", "-fno-trapping-math", "-shared"]
        flags += ["-static"] if os.name == "nt" else ["-fPIC"]
        if os.name == "nt" and b"clang" not in subprocess.run([cxx, "--version"], capture_output=True, check=True).stdout:
            flags += ["-Wa,-muse-unaligned-vector-move"]    # MinGW aligns the stack to 16 bytes: a spilled AVX register stored aligned faults (GCC bug 54412)
        tag = hashlib.sha256(open(src, "rb").read() + " ".join([cxx] + flags).encode()).hexdigest()[:16]
        path = os.path.join(tempfile.gettempdir(), f"mode_hlu_dd_{tag}.{'dll' if os.name == 'nt' else 'so'}")
        if not os.path.exists(path):
            part = f"{path}.{os.getpid()}"
            subprocess.run([cxx, *flags, "-o", part, src], check=True)
            try: os.replace(part, path)
            except OSError:                                   # another process built it first
                if not os.path.exists(path): raise
        lib = ctypes.CDLL(path)
        ptr, D = ctypes.c_void_p, ctypes.POINTER(ctypes.c_double)
        lib.hlu_factor.restype = ptr
        lib.hlu_factor.argtypes = [ctypes.c_long, ctypes.c_long] + [ctypes.POINTER(ptr)] * 4 + [D, D, D, D, ctypes.c_int, ctypes.c_int]
        lib.hlu_logdet.argtypes = [ptr, D]; lib.hlu_logdet.restype = None
        lib.hlu_free.argtypes = [ptr]; lib.hlu_free.restype = None
        lib.hlu_solve.argtypes = [ptr, ctypes.c_int, D, D]; lib.hlu_solve.restype = ctypes.c_int
        _LIB = lib
    return _LIB


def _double(a):
    return a.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


class HessDD:
    """the kernel's factors of one T: what HessLU offers, on complex128 vectors (the elimination itself is double-double)"""

    def __init__(s, handle, ncol, keep):
        s.lib, s.handle, s.ncol, s.keep = kernel(), handle, ncol, keep

    def logdet(s):
        out = np.empty(2); s.lib.hlu_logdet(s.handle, _double(out)); return complex(out[0], out[1])

    def _solve(s, b, trans):
        b = np.ascontiguousarray(b, complex); assert len(b) == s.ncol
        x = np.empty_like(b)
        if s.lib.hlu_solve(s.handle, trans, _double(b.view(float)), _double(x.view(float))): raise RuntimeError("factored without keep: no solves")
        return x

    def solve(s, b): return s._solve(b, 0)
    def solve_t(s, b): return s._solve(b, 1)

    def __del__(s):
        if getattr(s, "handle", None): s.lib.hlu_free(s.handle); s.handle = None


class StructuredDD:
    """Structured in double-double. At, Ct, Qt are L's blocks A, C, Q transposed and d2 its diagonal, each [re_hi, re_lo, im_hi, im_lo]; ratio: the radial
    scaling relative to the one the block was built with (entry (row power b', column power b) times ratio^(b - b'))"""

    def __init__(s, At, Ct, Qt, d2, n, ratio=1.0, mutate=""):
        N = len(d2[0]); J1 = N // n
        s.N, s.n, s.mutate = N, n, mutate
        s.parts = [[np.ascontiguousarray(a, float) for a in blk] for blk in (At, Ct, Qt, d2)]
        s.ptrs = [(ctypes.c_void_p * 4)(*[a.ctypes.data for a in blk]) for blk in s.parts]
        r = Fraction(float(ratio))
        s.scale = np.empty(2 * (2 * J1 + 1))
        for d in range(-J1, J1 + 1):
            v = r ** d; hi = float(v); s.scale[2 * (d + J1)] = hi; s.scale[2 * (d + J1) + 1] = float(v - Fraction(hi))
        s.h = (np.arange(J1)[:, None] * 2 * n + np.arange(n)[None, :]).ravel()
        s.k = s.h + n

    def factor(s, z, column=None, row=None, keep=True):
        """the factors of T = (L - z)^T; z complex, or (re_hi, re_lo, im_hi, im_lo)"""
        zz = np.array([z.real, 0.0, z.imag, 0.0] if np.isscalar(z) else z, float)
        m = 2 * s.N
        bcol = brow = None
        if column is not None:
            bc, br = np.zeros(m, complex), np.zeros(m, complex)
            bc[s.h] = row
            br[s.h] = -column[0]
            br[s.k] = -column[1]
            bcol, brow = _double(bc.view(float)), _double(br.view(float))
        handle = kernel().hlu_factor(s.N, s.n, *s.ptrs, _double(s.scale), _double(zz), bcol, brow, int(keep), {"": 0, "fill": 1, "pivot": 2}[s.mutate])
        return HessDD(handle, m + (column is not None), keep)

    def lu(s, z, column=None, row=None, keep=True):
        return Factor(s, s.factor(z, column, row, keep))


class Factor:
    def __init__(s, S, f):
        s.S, s.f = S, f

    def _join(s, h, k, extra=()):
        x = np.empty(2 * s.S.N + len(extra), complex)
        x[s.S.h], x[s.S.k] = h, k
        x[2 * s.S.N:] = extra
        return x

    def solve(s, h, k, g=None):
        """(L - z) x = (h, k), or the bordered system with the right side (h, k, g)"""
        x = s.f.solve_t(s._join(h, k, () if g is None else (g,)))
        return (x[s.S.h], x[s.S.k]) if g is None else (x[s.S.h], x[s.S.k], x[-1])

    def solve_h(s, h, k):
        """(L - z)^H x = (h, k)"""
        x = np.conj(s.f.solve(np.conj(s._join(h, k))))
        return x[s.S.h], x[s.S.k]

    def logdet(s):
        """log det(z - L): L - z has even order, and T is its transpose"""
        return s.f.logdet()


def check(mutate):
    global MUTATE
    MUTATE = mutate
    rng = np.random.default_rng(11)
    worst = 0.0
    for nblocks, nb, border in ((1, 6, 0), (2, 6, 1), (7, 6, 0), (7, 6, 1), (12, 10, 1), (30, 8, 0)):
        n = nblocks * nb + border
        A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        inner = n - border
        for b in range(nblocks):
            A[(b + 2) * nb:inner, b * nb:(b + 1) * nb] = 0
        A[:inner, :inner] *= np.exp(rng.uniform(-6, 6, size=inner))[:, None]      # unequal rows, so that pivoting matters
        d = np.arange(0, inner, nb)
        A[d, d] *= 1e-13                                                          # a first pivot of every block that needs a swap
        f = HessLU(A.copy(), nb, border)
        sign, logabs = np.linalg.slogdet(A)
        ld = f.logdet()
        e_det = abs(np.exp(ld - logabs) - sign)
        x = rng.normal(size=n) + 1j * rng.normal(size=n)
        e_solve = np.linalg.norm(f.solve(A @ x) - x) / np.linalg.norm(x)
        e_t = np.linalg.norm(f.solve_t(A.T @ x) - x) / np.linalg.norm(x)
        ref = np.linalg.solve(A, A @ x)
        floor = np.linalg.norm(ref - x) / np.linalg.norm(x)
        floor_t = np.linalg.norm(np.linalg.solve(A.T, A.T @ x) - x) / np.linalg.norm(x)
        print(f"blocks {nblocks:2d} of {nb:2d}, border {border}: determinant {e_det:.1e}, solve {e_solve:.1e} (dense {floor:.1e}), transposed {e_t:.1e} (dense {floor_t:.1e})")
        worst = max(worst, e_det / 1e-10, e_solve / max(1e-10, 30 * floor), e_t / max(1e-10, 30 * floor_t))
    worst = max(worst, check_dd(mutate))
    ok = worst < 1
    print(("PASS" if ok else "FAIL") + f": largest difference over its limit {worst:.1e}" + (f" (mutation {mutate})" if mutate else ""))
    return 0 if ok else 1


def check_dd(mutate):
    """the double-double kernel on random blocks of mode_dd.py's shape, against python-flint at 400 bits, at a z within a rounding of an eigenvalue. Returns the
    largest difference over its limit"""
    import flint
    old, flint.ctx.prec = flint.ctx.prec, 400
    rng = np.random.default_rng(12)
    worst = 0.0
    for J1, n, ratio in ((1, 4, 1.0), (2, 4, 1.0), (5, 4, 0.8), (8, 5, 1.0), (12, 3, 1.25)):
        N = J1 * n
        jr = np.arange(N) // n
        def block(upper):
            hi = (rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))) * np.exp(rng.uniform(-3, 3, size=N))[:, None]
            hi[jr[None, :] - jr[:, None] > upper] = 0
            lo = hi * 1e-17 * rng.normal(size=(N, N))
            return [hi.real.copy(), lo.real.copy(), hi.imag.copy(), lo.imag.copy()]
        A, C, Q = block(0), block(0), block(1)
        d2h = rng.normal(size=N) + 1j * rng.normal(size=N) + 3
        d2 = [d2h.real.copy(), 1e-17 * d2h.real, d2h.imag.copy(), 1e-17 * d2h.imag]
        z0 = 0.3 + 0.2j
        for i in range(0, N, n):                                                # a first pivot of every power that needs a swap
            A[0][i, i], A[1][i, i], A[2][i, i], A[3][i, i] = z0.real, 1e-25, z0.imag, 0.0

        def exact(blk, i, j): return flint.acb(flint.arb(float(blk[0][i, j])) + flint.arb(float(blk[1][i, j])), flint.arb(float(blk[2][i, j])) + flint.arb(float(blk[3][i, j])))
        r = flint.arb(float(ratio))
        L = flint.acb_mat(2 * N, 2 * N)
        for i in range(N):
            for j in range(N):
                f = r ** int(jr[j] - jr[i])                                      # Factor's T = (L - z)^T, the scale by the row and column powers of L
                L[i, j] = exact(A, i, j) * f; L[i, N + j] = exact(C, i, j) * f; L[N + i, j] = exact(Q, i, j) * f
            L[N + i, N + i] = -flint.acb(flint.arb(float(d2[0][i])) + flint.arb(float(d2[1][i])), flint.arb(float(d2[2][i])) + flint.arb(float(d2[3][i])))
        Lf = np.array([[complex(L[i, j]) for j in range(2 * N)] for i in range(2 * N)])
        ev = np.linalg.eigvals(Lf)
        S = StructuredDD([a.T for a in A], [a.T for a in C], [a.T for a in Q], d2, n, ratio=ratio, mutate=mutate)
        for name, z in (("at z0", z0), ("near an eigenvalue", complex(ev[np.argmin(np.abs(ev - z0))]))):
            M = flint.acb_mat([[L[i, j] - (flint.acb(z.real, z.imag) if i == j else 0) for j in range(2 * N)] for i in range(2 * N)])
            x = rng.normal(size=2 * N) + 1j * rng.normal(size=2 * N)
            acb = lambda v: flint.acb_mat([[flint.acb(float(c.real), float(c.imag))] for c in v])
            vec = lambda m: np.array([complex(m[i, 0].mid()) for i in range(m.nrows())])
            ref, refh = vec(M.solve(acb(x))), vec(M.conjugate().transpose().solve(acb(x)))
            f = S.lu(z)
            got = f.solve(x[:N], x[N:]); goth = f.solve_h(x[:N], x[N:])
            det = M.det()
            d = f.logdet() - complex(det.log().mid())
            e_det = abs(np.exp(complex(d.real, d.imag)) - 1)
            err = lambda a, b: np.linalg.norm(np.concatenate(a) - b) / np.linalg.norm(b)
            e_s, e_h = err(got, ref), err(goth, refh)
            col = (rng.normal(size=N) + 1j * rng.normal(size=N), rng.normal(size=N) + 1j * rng.normal(size=N)); row = rng.normal(size=N) + 1j * rng.normal(size=N)
            B = flint.acb_mat(2 * N + 1, 2 * N + 1)
            for i in range(2 * N):
                for j in range(2 * N): B[i, j] = M[i, j]
            for i in range(N):
                B[i, 2 * N] = -flint.acb(col[0][i].real, col[0][i].imag); B[N + i, 2 * N] = -flint.acb(col[1][i].real, col[1][i].imag)
                B[2 * N, i] = flint.acb(row[i].real, row[i].imag)
            refb = vec(B.solve(acb(np.append(x, 0.5))))
            y = S.lu(z, column=col, row=row).solve(x[:N], x[N:], 0.5)
            e_b = np.linalg.norm(np.append(np.concatenate(y[:2]), y[2]) - refb) / np.linalg.norm(refb)
            f64 = np.linalg.norm(np.linalg.solve(Lf - z * np.eye(2 * N), x) - ref) / np.linalg.norm(ref)
            print(f"double-double, {J1:2d} powers of {n}, scaling {ratio}, {name}: determinant {e_det:.1e}, solve {e_s:.1e}, conjugate solve {e_h:.1e}, bordered {e_b:.1e} "
                  f"(float64's solve {f64:.1e})")
            worst = max(worst, e_det / 1e-10, e_s / 1e-10, e_h / 1e-10, e_b / 1e-10)
    flint.ctx.prec = old
    return worst


if __name__ == "__main__":
    if sys.argv[1:2] != ["check"]:
        print(__doc__)
        sys.exit(2)
    sys.exit(check(next((a.split("=", 1)[1] for a in sys.argv[2:] if a.startswith("--mutate=")), "")))
