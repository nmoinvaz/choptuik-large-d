"""nk_fixed.py: the fields of nk_point.py and nk_box.py in fixed point, and the operations on them (#361, proof/A_all.md section 6).

A field is sum f_(j,mu) t^j e^(i mu theta) over j <= N, |mu| <= L with f_(j,mu) = (a + i b) 2^-P, a and b integers, plus a remainder whose norm (the sum of the moduli) is at most e.
Every bound of the certificate is absolute in that norm, so one common scale loses nothing, and FLINT multiplies integer polynomials much faster than polynomials of balls whose sizes differ.
    nk_fixed.py             compares every operation with nk_cert.py's ball arithmetic on random fields; exit 1 if an enclosure misses
    nk_fixed.py --mutate=1  drops the error of the products: must fail"""
import sys

import numpy as np
from flint import acb, arb, fmpz, fmpz_poly

P = 128; ONE = fmpz(1) << P; ULP = 2.0 ** -P; Z0 = acb(0); TINY = arb(2) ** -P; drop_error = "--mutate=1" in sys.argv and sys.argv[0].endswith("nk_fixed.py")
up = lambda x: float(arb(x).abs_upper()) * (1 + 1e-15)


def fixed(x):
    """the integer below x 2^P for the midpoint of the arb x, and a bound of |x - it 2^-P|"""
    m, k = x.mid().man_exp(); k = int(k) + P; return (m << k if k >= 0 else m >> -k), float(x.rad()) * (1 + 1e-9) + (0.0 if k >= 0 else ULP)
def moduli(a, b): return np.hypot(np.fromiter((int(x) for x in a), float, len(a)), np.fromiter((int(x) for x in b), float, len(b))) * ULP
total = lambda v: float(np.sum(v)) * (1 + 1e-10)
top = lambda *v: float(np.max(v))                                                            # a NaN stays a NaN here, while max() can drop it


class Fld:
    """coefficient (j, mu) sits at index j S + mu + L of the integer polynomials re and im"""
    S = 2 * 640 + 1

    def __init__(s, re, im, N, L, e=0.0): s.re, s.im, s.N, s.L, s.e = re, im, N, L, e

    @staticmethod
    def of(rows, L, e=0.0):
        """from a list of rows of 2 L + 1 numbers acb"""
        a, b, err, pad = [], [], 0.0, [fmpz(0)] * (Fld.S - 2 * L - 1); zero = fmpz(0)
        for r in rows:
            for v in r:
                if v is Z0 or v == 0: a.append(zero); b.append(zero); continue
                x, d = fixed(v.real); y, g = fixed(v.imag); a.append(x); b.append(y); err += d + g
            a += pad; b += pad
        return Fld(fmpz_poly(a), fmpz_poly(b), len(rows) - 1, L, e + err * (1 + 1e-9))

    def lists(s):
        n = (s.N + 1) * s.S; out = []
        for p in (s.re, s.im): c = p.coeffs(); out.append(c + [fmpz(0)] * (n - len(c)))
        return out
    def rows(s):
        a, b = s.lists(); w = 2 * s.L + 1; return [[acb(arb(x) * TINY, arb(y) * TINY) if x or y else Z0 for x, y in zip(a[j * s.S:j * s.S + w], b[j * s.S:j * s.S + w])] for j in range(s.N + 1)]
    def moduli(s):
        """upper bounds of the moduli, (power, harmonic)"""
        a, b = s.lists(); return moduli(a, b).reshape(s.N + 1, s.S)[:, :2 * s.L + 1] * (1 + 1e-12)
    def floats(s):
        """float64 midpoints (power, harmonic) and the norm of what they miss"""
        a, b = s.lists(); f = lambda v: np.fromiter((int(x) for x in v), float, len(v)) * ULP; z = (f(a) + 1j * f(b)).reshape(s.N + 1, s.S)[:, :2 * s.L + 1]; return z, total(np.abs(z)) * 1.6e-16 + s.e
    def norm(s): return total(moduli(*s.lists())) + s.e

    def cut(s, N, L):
        """drop the powers above N and the harmonics above L into the remainder"""
        if N >= s.N and L >= s.L: return s
        a, b = s.lists(); d, l, n, S = max(0, s.L - L), min(L, s.L), min(N, s.N), s.S; pad = [fmpz(0)] * (S - 2 * l - 1); out = total(moduli(a[(n + 1) * S:], b[(n + 1) * S:])) if n < s.N else 0.0; keep = ([], [])
        for j in range(n + 1):
            for c, k in zip((a, b), keep): k += c[j * S + d:j * S + d + 2 * l + 1]; k += pad
        if d: sides = lambda c: [x for j in range(n + 1) for x in c[j * S:j * S + d] + c[j * S + 2 * s.L + 1 - d:j * S + 2 * s.L + 1]]; out += total(moduli(sides(a), sides(b)))
        return Fld(fmpz_poly(keep[0]), fmpz_poly(keep[1]), n, l, (s.e + out) * (1 + 1e-12))
    def widen(s, L):
        """the same field on the box |mu| <= L"""
        k = L - s.L; return Fld(s.re.left_shift(k), s.im.left_shift(k), s.N, L, s.e) if k else s

    def __mul__(s, t):
        assert 2 * (s.L + t.L) < s.S; x, y = s.re * t.re, s.im * t.im; z = (s.re + s.im) * (t.re + t.im) - x - y; n = (s.N + t.N + 1) * (2 * (s.L + t.L) + 1)
        return Fld((x - y) // ONE, z // ONE, s.N + t.N, s.L + t.L, 0.0 if drop_error else (s.e * t.norm() + t.e * s.norm() + 1.5 * n * ULP) * (1 + 1e-12))


def scale(f, a):
    """a f for a real number a"""
    a = a.real if isinstance(a, acb) else arb(a); k, d = fixed(a); return Fld(f.re * k // ONE, f.im * k // ONE, f.N, f.L, (f.e * up(abs(a)) + d * f.norm() + 1.5 * (f.N + 1) * (2 * f.L + 1) * ULP) * (1 + 1e-12))
def add(f, g, a=1, b=1):
    """a f + b g on the larger of the two boxes"""
    L = max(f.L, g.L); f, g = f.widen(L), g.widen(L); f = f if isinstance(a, int) and a == 1 else scale(f, a); g = g if isinstance(b, int) and b == 1 else scale(g, b); return Fld(f.re + g.re, f.im + g.im, max(f.N, g.N), L, (f.e + g.e) * (1 + 1e-12))
def times_u(f, rho): g = scale(f, rho); return Fld(g.re.left_shift(f.S), g.im.left_shift(f.S), f.N + 1, f.L, g.e)
def mid(f): return Fld(f.re, f.im, f.N, f.L)
def diagonal(f, d, bound=1.0): return Fld.of([[x * d(j, i - f.L) if x is not Z0 else x for i, x in enumerate(q)] for j, q in enumerate(f.rows())], f.L, f.e * bound * (1 + 1e-12))
def integral(f, rho):
    """int_0^u f"""
    return Fld.of([[Z0] * (2 * f.L + 1)] + [[x * (rho / (j + 1)) if x is not Z0 else x for x in q] for j, q in enumerate(f.rows())], f.L, f.e * up(rho) * (1 + 1e-12))
def apply_B(f, w, rho): return Fld.of([[x * 2 * (j + 1) / acb(2 * j + 2, (i - f.L) * w) / rho if x is not Z0 else x for i, x in enumerate(q)] for j, q in enumerate(f.rows()[1:])], f.L, f.e / float(rho) * (1 + 1e-12))


def exponential(q, N, L, s=5, d=4, blocks=5):
    """exp(q) kept to N, L: the Taylor polynomial of exp(q / 2^s) of degree d * blocks - 1, grouped by powers of q^d, then s squarings"""
    q = scale(q, arb(1) / 2 ** s); q = (q.widen(L) if q.L < L else q).cut(N, L); pw = [Fld(fmpz_poly([0] * L + [ONE]), fmpz_poly([]), 0, L), q]
    while len(pw) <= d: pw.append((pw[-1] * q).cut(N, L))
    n = q.norm(); f = [arb(1)]
    for k in range(1, d * blocks + 1): f.append(f[-1] * k)
    def group(b):
        out = scale(pw[0], 1 / f[b * d])
        for k in range(1, d): out = add(out, scale(pw[k], 1 / f[b * d + k]))
        return out
    out = group(blocks - 1)
    for b in range(blocks - 2, -1, -1): out = add((out * pw[d]).cut(N, L), group(b))
    out.e += n ** (d * blocks) / up(f[d * blocks]) * np.exp(n) * 1.01
    for _ in range(s): out = (out * out).cut(N, L)
    return out


def main():
    """each operation against the ball arithmetic of nk_cert.py: the two enclosures must meet, and the fixed-point one must not be wide"""
    import nk_cert as C
    rng = np.random.default_rng(3); N, L = 14, 11; Fld.S = C.Fld.S = 4 * 2 * L + 3; w, rho = arb("3.8"), arb("0.04"); bad = 0
    def field(decay, par): return [[acb(*rng.normal(size=2)) / 3 * decay ** (j + abs(m)) if m % 2 == par else Z0 for m in range(-L, L + 1)] for j in range(N + 1)]
    a, b = field(0.5, 1), field(0.4, 0); A, B, a, b = Fld.of(a, L), Fld.of(b, L), C.Fld.of(a, L), C.Fld.of(b, L); b0 = acb(1) / 7
    pairs = {"product": (lambda: A * B, lambda: a * b), "cut": (lambda: (A * B).cut(N, L), lambda: (a * b).cut(N, L)), "scale": (lambda: scale(A, b0), lambda: C.scale(a, b0)), "integral": (lambda: integral(A, rho), lambda: C.integral(a, rho)),
             "B": (lambda: apply_B(A, w, rho), lambda: C.apply_B(a, w, rho)), "exponential": (lambda: exponential(B, N, L), lambda: C.exponential(b, N, L)), "sum": (lambda: add(A, B, 1, b0), lambda: C.Fld(a.p + b.p * b0, N, L)), "u": (lambda: times_u(A, rho), lambda: C.Fld.of([[Z0] * (2 * L + 1)] + [[x * rho for x in q] for q in a.rows()], L)),
             "many": (lambda: ((A * B).cut(N, L) * (B * B).cut(N, L)).cut(N, L), lambda: ((a * b).cut(N, L) * (b * b).cut(N, L)).cut(N, L))}
    for k, (f, g) in pairs.items():
        x, y = f(), g(); gap = sum((abs(p - q) for r, t in zip(x.rows(), y.rows()) for p, q in zip(r, t)), arb(0)); low = float(gap.abs_lower()); ok = low <= (x.e + y.e) * (1 + 1e-9) and x.e <= 2 * y.e + 1e-30 and abs(x.norm() - y.norm()) <= x.e + y.e + 1e-9 * y.norm(); bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {k}: difference {low:.1e}, remainders {x.e:.1e} (fixed point) and {y.e:.1e} (balls)")
    print("all enclosures meet" if not bad else f"{bad} of {len(pairs)} fail"); return 1 if bad else 0


if __name__ == "__main__": sys.exit(main())
