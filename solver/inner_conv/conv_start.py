#!/usr/bin/env python3
"""conv_start.py: a start for conv_v.py's Newton from the center row of a stored full-solver state (#361, #1326).

Y(0, theta) and omega fix the whole center series (the forward recursion of conv_mp.py's Series.run, which this file runs on values only, with the
harmonics as a Laurent polynomial). The row comes from center_from_state.py (its clock and gauge: c(0) = 1, D_(0,1) = -i |D_(0,1)|). The series in u = x^2/n
is then re-expanded in v = u/(u + a) in exact arithmetic: [v^k] u^j = a^j C(k-1, j-1), so v^k needs the u powers up to k only.

The recursion's error grows faster than any power of j (a factorial), so only the first powers are data. `good` measures how many: against a reference series
(`--ref=STATE.npz`, a state of conv_v.py) or between two runs that differ in the harmonics kept and in the bits.

    conv_start.py series ROWS.json KEY --M=13 --J=60 --a=0.07 [--prec=800] [--ref=STATE.npz] [--mutate=clock] [--out=FILE.npz]
        the u series and the v series of the state's center, and their difference from the reference's v series, by power
    conv_start.py check ROWS.json KEY [--ref=STATE.npz --noclock=ROWS.json] [--mutate=clock|sign|e]
        the recursion against conv_mp.py's Series.run (M 7, J 12); with --ref, the first powers of the v series against conv_v.py's state of the same
        D, and the series of the noclock rows (center_from_state.py --mutate=noclock) must miss it; exit 1 when one fails

--mutate=clock: the row of a state with the clock the wrong way is used as the data, so the comparison with the reference must fail.
--mutate=sign: one sign of the recursion flipped, so the comparison with conv_mp.py must fail. --mutate=e: e changed by 0.1%, the same.
Uses python-flint; no 80-bit longdouble."""
import json
import sys
from math import comb

import numpy as np
from flint import acb, acb_poly, arb, ctx, fmpq


class Center:
    """the series in u of one center: D[j], S[j] (odd harmonics, mu = -L..L as a list of acb) from Y(0, .) and omega"""
    def __init__(s, M, e, mutate=None):
        s.M, s.L, s.e, s.mutate = M, M + 1, e, mutate; s.z = acb(0); s.N = 2 * s.L + 1

    def run(s, row, w, J):
        L, N, e, z = s.L, s.N, s.e, s.z; e1 = e / (1 - e); odd = [i for i in range(N) if (i - L) % 2]
        P = lambda c: acb_poly(c)
        def mul(A, B, l0, l1, k):                              # sum over l0 <= l < l1 of A_l B_(k - l), harmonics kept to |m| <= L
            t = acb_poly([z])
            for l in range(l0, l1): t = t + A[l] * B[k - l]
            c = t.coeffs() + [z] * (2 * N); return P(c[L:L + N])
        zero = P([z] * N); one = P([z] * L + [acb(1)] + [z] * L)
        D0 = [z] * N
        for k, v in enumerate(row[:(s.M + 1) // 2]): D0[L + 2 * k + 1] = v; D0[L - 2 * k - 1] = v.conjugate()
        D, S, Se, G, C, H, Q = [P(D0)], [], [], [one], [zero], [zero], [zero]
        diag = lambda p, k: P([c * acb(k, (i - L) * w) if (i - L) % 2 else z for i, c in enumerate(p.coeffs() + [z] * (N - p.length()))])
        for j in range(J + 1):
            t = diag(D[j], 2 * j + 1)
            if j:
                t = t + mul(Se, G, 0, j, j) if s.mutate == "sign" else t - mul(Se, G, 0, j, j)
                if e: t = t - mul(S, C, 0, j, j) * acb(e)
            S.append(t * acb(1 / (1 + e * (2 * j + 1)))); Se.append(t); m = j + 1
            a = mul(D, D, 0, m, j) * acb(0.5)
            if m > 1 and e: a = a + mul(S, S, 0, m - 1, m - 2) * acb(e / 2)
            h = a
            if m > 1 and e: h = h + mul(H, Q, 1, m, m) * acb(e1)
            h = h * acb(1 / (1 + 2 * m * e1)); H.append(h); Q.append(a - h); C.append(mul(G, H, 0, m, m)); G.append(C[m] * acb(fmpq(1, 2 * m)))
            q = diag(S[j], 2 * j + 2) - mul(D, C, 0, j + 1, j + 1)
            if j: q = q - mul([2 * l * d for l, d in enumerate(D)], G, 1, j + 1, j + 1)
            D.append(q * acb(fmpq(1, 2 * (j + 1))))
        return D, S


def harmonics(p, M, L):
    """mu = 1, 3, ..., M of a Laurent polynomial in acb_poly form"""
    c = p.coeffs() + [acb(0)] * (2 * L + 1); return [c[L + m] for m in range(1, M + 1, 2)]


def to_v(F, a, J):
    """the series in u (list of F_j, one entry per harmonic) as a series in v = u/(u + a) to power J, in the precision of F"""
    out = []
    for k in range(J + 1):
        if k == 0: out.append(list(F[0])); continue
        out.append([sum((F[j][i] * (acb(a) ** j) * comb(k - 1, j - 1) for j in range(1, min(k, len(F) - 1) + 1)), acb(0)) for i in range(len(F[0]))])
    return out


def run_state(rows, key, M, J, a, prec, mutate=None):
    """(u-series D, S in harmonics 1..M, v-series Y, Z, omega) from the first row of a center_from_state.py file"""
    ctx.prec = prec; o = rows[key]; D = arb(o["D"]); e = 1 / (D - 2); w = arb(o["omega"])
    row = [acb(arb(x), arb(y)) for x, y in o["coef"][0]][:(M + 1) // 2]; row[0] = acb(0, row[0].imag)
    s = Center(M, e, mutate); U, S = s.run(row, w, J)
    Du = [harmonics(p, M, s.L) for p in U[:J + 1]]; Su = [harmonics(p, M, s.L) for p in S[:J + 1]]
    return Du, Su, to_v(Du, a, J), to_v(Su, a, J), w


def float_rows(F):
    return np.array([[complex(float(x.real.mid()), float(x.imag.mid())) for x in r] for r in F])


def reference(path, a, J):
    """the v-series of a conv_v.py state, re-expanded in this a and J (same layout as run_state's)"""
    from conv_v import ConvV
    z = np.load(path); t = ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])); s = ConvV(t.M, J, a, t.e); Y, Z, w = s.unpack(s.lift(t, z["x"]))
    c = s.o[s.p]; return Y[:, c], Z[:, c], w


def compare(rec, ref, M):
    """by power k: the largest |recursion - reference| over the harmonics to M, relative to the reference's largest at that power"""
    q = min(M + 1, 2 * len(ref[0][0])) // 2; q = min(q, rec[0].shape[1], ref[0].shape[1]); out = []
    for k in range(min(len(rec[0]), len(ref[0]))):
        out.append(max(np.abs(r[k, :q] - f[k, :q]).max() / max(np.abs(f[k, :q]).max(), 1e-300) for r, f in ((rec[0], ref[0]), (rec[1], ref[1]))))
    return np.array(out)


def check(rows, key, kw):
    """recursion against conv_mp.Series.run; then the first powers against a conv_v state and the noclock control; the number of failed checks"""
    import conv_mp
    mut = kw.get("mutate"); bad = 0; M, J = 7, 12; ctx.prec = 300; o = rows[key]; w = arb(o["omega"]); e = 1 / (arb(o["D"]) - 2)
    row = [acb(arb(x), arb(y)) for x, y in o["coef"][0]][:(M + 1) // 2]; row[0] = acb(0, row[0].imag)
    ref = conv_mp.Series(M, e).run(row, w, J); c = Center(M, e * (1.001 if mut == "e" else 1), mut); U, S = c.run(row, w, J); d = 0.0
    for j in (1, 5, 12):
        for m, x in zip(range(1, M + 1, 2), harmonics(U[j], M, c.L)):
            y = ref.val[j][m + 2 * (M + 1)]; d = max(d, float((x - y).abs_upper() / y.abs_lower()))
    ok = d < 1e-50; bad += not ok; print("ok  " if ok else "FAIL", f"recursion against conv_mp.Series.run: largest relative difference {d:.1e}")
    if "ref" in kw:
        use = json.load(open(kw["noclock"])) if mut == "clock" else rows; k2 = key if mut != "clock" else list(use)[0]; A, Jv, Mv = 0.07, 6, 13
        Du, Su, Yv, Zv, w2 = run_state(use, k2, Mv, Jv, A, 300); r = reference(kw["ref"], A, Jv); dd = compare((float_rows(Yv), float_rows(Zv)), (r[0], r[1]), Mv)
        ok = dd[0] < 1e-6 and dd[2] < 1e-2; bad += not ok; print("ok  " if ok else "FAIL", f"v series against conv_v: power 0 {dd[0]:.1e} (limit 1e-6), power 2 {dd[2]:.1e} (limit 1e-2)")
        if "noclock" in kw and mut is None:
            bd = json.load(open(kw["noclock"])); Du, Su, Yv, Zv, w2 = run_state(bd, list(bd)[0], Mv, Jv, A, 300)
            dn = compare((float_rows(Yv), float_rows(Zv)), (r[0], r[1]), Mv); ok = dn[0] > 1e-2; bad += not ok
            print("ok  " if ok else "FAIL", f"control, clock left out: power 0 differs by {dn[0]:.1e} (must exceed 1e-2)")
    return bad


def main():
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if a[0] == "check": bad = check(json.load(open(a[1])), a[2], kw); print("PASS" if not bad else f"{bad} FAILED"); sys.exit(1 if bad else 0)
    if a[0] != "series": sys.exit(__doc__)
    M, J, A, prec = int(kw.get("M", 13)), int(kw.get("J", 60)), float(kw.get("a", 0.07)), int(kw.get("prec", 800)); rows = json.load(open(a[1]))
    Du, Su, Yv, Zv, w = run_state(rows, a[2], M, J, A, prec, kw.get("mutate"))
    rec = (float_rows(Yv), float_rows(Zv)); print(f"{a[2]}: D {rows[a[2]]['D']}, Delta {(2 * arb.pi() / w).str(14, radius=False)}, |Y_(0,1)| {abs(Du[0][0]).str(10, radius=False)}")
    big = [float(max(abs(x).abs_upper() for x in r)) for r in Yv]; print("largest |Y_k| of the v series:", " ".join(f"{k}:{big[k]:.1e}" for k in range(0, J + 1, 5)))
    if "ref" in kw:
        ref = reference(kw["ref"], A, J); ref = (ref[0], ref[1]); d = compare(rec, ref, M); print("relative difference from the reference, by power k:")
        print(" ".join(f"{k}:{d[k]:.0e}" for k in range(0, len(d), 2)))
    if "out" in kw: np.savez(kw["out"], Y=rec[0], Z=rec[1], w=float(w.mid()), a=A, M=M, e=1 / (float(rows[a[2]]["D"]) - 2))


if __name__ == "__main__":
    main()
