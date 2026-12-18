#!/usr/bin/env python3
"""Three readings of the centre pulse on stored low-D states (notes/LOW_D_FORM_S.md, sections 4.3, 5.2 and 5.3).

- `prony STATE...`: p1's odd harmonics on k 41-161 fitted by Prony's method with one and with two geometric terms
  F_k = sum_j A_j r_j^((k - 41) / 2) (one term is the periodized pole pair 1/sin(theta - theta*), whose coefficients
  are exactly geometric), and the remainder |F_k - model| printed at k 1, 21, ..., 301 against |F_k|. This is the
  imbricate (pole-subtracted) form's gain at the same M.
- `tmap STATE...`: p1 resampled at uniform optical time sigma, d sigma / d theta = c0(theta) / <c0>, by the
  trigonometric interpolant of the stored half-grid state, and the (gamma, beta) fit of its spectrum on k 21-121
  against the uniform grid's; the stretch c0(theta_r) / <c0> at the pulse.
- `dmerr LO HI [LO HI ...] --at STATE...`: |Delta(LO) - Delta(HI)| for each pair against the outer floor of the LO
  state (scaling.floor_level, m at x 0.5), the power fitted in logs, and that power's extrapolation to the floors of
  the --at states. An estimate from few pairs, not an error bar.

Planted truth (`selftest`, criteria fixed before any state was read):
- prony: a pure pole pair 30 / sin(theta - 1.94 - 0.03 i) + c.c. over 50 e^{-0.4 k}, relative noise 1e-12: the one-term
  remainder on k 41-161 below 1e-5 of |F_k| (first set at 1e-8, which the smooth part's tail at k 41, 2e-7 of the pole
  term, exceeds through the fitted ratio, 1.3e-6; changed before any state was read). `--mutate=prony` plants an inverse
  square root (k^{-1/2} e^{-beta k}) in place of the pole, which one geometric term cannot remove: the same criterion
  must fail.
- tmap: c0 = 1 + 0.5 cos 2 theta and p = Re 2 / sin(sigma - 0.3 - 0.06 i) with sigma = theta + 0.25 sin 2 theta (the
  map's own sigma), sampled on the uniform M 320 half grid: the mapped fit reads beta 0.06 within 2% and gamma within
  0.1 of 0. `--mutate=tmap` skips the map (sigma = theta), and the same criterion must fail.
- dmerr: planted pairs with |dDelta| = 3 floor^1.6 at floors 1e-7, 1e-6, 1e-5: the power read within 1e-6 of 1.6 and
  the extrapolation to 1e-4 within 1e-6 relative. `--mutate=dmerr` plants power 1.2: the same criterion must fail.
Exit 1 when a criterion fails.

    python3 solver/lowd_form/pulse_forms.py selftest [--mutate=prony|tmap|dmerr]
    python3 solver/lowd_form/pulse_forms.py prony STATE.npz [...]
    python3 solver/lowd_form/pulse_forms.py tmap STATE.npz [...] [--csv=PATH]
    python3 solver/lowd_form/pulse_forms.py dmerr LO.npz HI.npz [LO HI ...] --at STATE.npz [...]
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scaling import floor_level, la, odd_spec, pole_fit, unpack  # noqa: E402

KS_SHOW = np.array([1, 21, 41, 81, 121, 161, 201, 241, 281, 301])


def clstsq(A, b):
    """complex least squares through la.lstsq on the real embedding"""
    Ar = np.block([[A.real, -A.imag], [A.imag, A.real]])
    x = la.lstsq(Ar, np.r_[b.real, b.imag], cov=False).x
    n = A.shape[1]
    return x[:n] + 1j * x[n:]


def prony(F, nexp):
    """roots r_j and amplitudes A_j with F_i = sum_j A_j r_j^i on the samples F_0..F_{N-1}"""
    N = len(F)
    A = np.array([F[i:i + nexp] for i in range(N - nexp)])
    c = clstsq(A, -F[nexp:N])
    r = np.roots(np.r_[1, c[::-1]])
    V = np.array([r ** i for i in range(N)])
    return r, clstsq(V, F)


def prony_remainder(f, nexp, lo=41, hi=161):
    ks, F = odd_spec(f)
    sel = (ks >= lo) & (ks <= hi)
    r, amp = prony(F[sel], nexp)
    model = sum(a * rr ** ((ks - lo) / 2) for a, rr in zip(amp, r))
    return ks, F, F - model, -np.log(np.abs(r)) / 2


def trig_eval(f, t, odd):
    """the half-grid field f's trigonometric interpolant at the points t (odd: antiperiodic, else pi-periodic)"""
    M = len(f)
    N = 2 * M
    C = np.fft.fft(np.r_[f, -f] if odd else np.r_[f, f]) / N
    k = np.fft.fftfreq(N, 1 / N)
    C[N // 2] = 0
    return np.real(np.exp(1j * np.outer(t, k)) @ C)


def optical_resample(p1, c0, skip=False):
    """p1 at uniform sigma on the full grid: sigma(theta) = int c0 / <c0>, inverted by Newton's method"""
    M = len(p1)
    N = 2 * M
    th = np.arange(N) * 2 * np.pi / N
    if skip:
        return trig_eval(p1, th, True)
    Cc = np.fft.rfft(np.r_[c0, c0]) / N
    mean = Cc[0].real
    kk = np.arange(1, len(Cc) - 1)

    def sigma(t):
        return (mean * t + 2 * np.real(((np.exp(1j * np.outer(t, kk)) - 1) / (1j * kk)) @ Cc[1:-1])) / mean

    t = th.copy()
    for _ in range(60):
        t = t - (sigma(t) - th) / (trig_eval(c0, t, False) / mean)
    return trig_eval(p1, t, True)


def mapped_fit(g, lo=21, hi=121):
    """(gamma, beta) of a full-grid antiperiodic field's odd spectrum on k in [lo, hi]"""
    M = len(g) // 2
    F = np.fft.rfft(g) / M
    ks = np.arange(1, M, 2)
    sel = (ks >= lo) & (ks <= hi)
    X = np.c_[np.ones(sel.sum()), np.log(ks[sel]), ks[sel]]
    co = la.lstsq(X, np.log(np.abs(F[1::2][sel])), cov=False).x
    return float(co[1]), float(-co[2]), ks, np.abs(F[1::2])


def c0_at(c0, th):
    return float(trig_eval(c0, np.array([th]), False)[0])


def power_fit(fl, dd):
    q, a = la.polyfit(np.log(fl), np.log(dd), 1)
    return float(q), float(a)


# ------------------------------------------------------------------ planted truth
def selftest(mutate):
    ok = True
    rng = np.random.default_rng(5)
    M = 320
    th = np.arange(M) * np.pi / M
    # prony
    k = np.arange(1, M, 2)
    F = np.zeros(M + 1, complex)
    if mutate == "prony":
        F[k] = 60.0 * k ** -0.5 * np.exp(-0.03 * k) * np.exp(-1j * k * 1.94)
    else:
        F[k] = 60.0 * np.exp(-0.03 * k) * np.exp(-1j * k * 1.94)        # a pole pair: geometric in k
    F[k] += 50.0 * np.exp(-0.4 * k)
    F[k] *= 1 + 1e-12 * rng.standard_normal(len(k))
    f = np.fft.irfft(F * M, n=2 * M)[:M]
    ks, Fs, rem, _ = prony_remainder(f, 1)
    sel = (ks >= 41) & (ks <= 161)
    worst = float(np.max(np.abs(rem[sel]) / np.abs(Fs[sel])))
    good = worst < 1e-5
    ok &= good
    print(f"prony: planted {'inverse square root' if mutate == 'prony' else 'pole pair'}, one-term remainder "
          f"{worst:.1e} of |F_k| on k 41-161 (bound 1e-5) {'ok' if good else 'FAIL'}")
    # tmap
    c0 = 1 + 0.5 * np.cos(2 * th)
    sig = th + 0.25 * np.sin(2 * th)
    p = np.real(2 / np.sin(sig - 0.3 - 0.06j))
    g = optical_resample(p, c0, skip=(mutate == "tmap"))
    gm, bm, _, _ = mapped_fit(g)
    good = abs(bm / 0.06 - 1) < 0.02 and abs(gm) < 0.1
    ok &= good
    print(f"tmap: planted beta 0.06 in sigma, read gamma {gm:.3f} beta {bm:.5f}"
          f"{' (map skipped)' if mutate == 'tmap' else ''} {'ok' if good else 'FAIL'}")
    # dmerr
    q0 = 1.2 if mutate == "dmerr" else 1.6
    fl = np.array([1e-7, 1e-6, 1e-5])
    q, a = power_fit(fl, 3 * fl ** q0)
    ext = float(np.exp(a) * 1e-4 ** q)
    good = abs(q - 1.6) < 1e-6 and abs(ext / (3 * 1e-4 ** 1.6) - 1) < 1e-6
    ok &= good
    print(f"dmerr: planted power {q0}, read {q:.6f}, extrapolation to 1e-4 {ext:.4e} against {3 * 1e-4 ** 1.6:.4e} "
          f"{'ok' if good else 'FAIL'}")
    print("selftest", "PASS" if ok else "FAIL")
    return ok


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    cmd = sys.argv[1]
    mutate = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
    np.set_printoptions(linewidth=200, precision=2)
    if cmd == "selftest":
        return 0 if selftest(mutate) else 1
    if cmd == "prony":
        for path in sys.argv[2:]:
            meta, M, nodes, p1, c0, nd, mh, ah, Delta = unpack(path)
            for nexp in (1, 2):
                ks, F, rem, betas = prony_remainder(p1, nexp)
                idx = [int(np.where(ks == kk)[0][0]) for kk in KS_SHOW if kk < M]
                print(f"{os.path.basename(path)} M {M} terms {nexp} beta_j {np.round(betas, 4)}")
                print("   k          ", ks[idx])
                print("   log10|F_k| ", np.log10(np.abs(F[idx])))
                print("   log10|rem| ", np.log10(np.abs(rem[idx])))
        return 0
    if cmd == "tmap":
        out = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--csv=")), "")
        rows = []
        for path in [a for a in sys.argv[2:] if not a.startswith("--")]:
            meta, M, nodes, p1, c0, nd, mh, ah, Delta = unpack(path)
            g, b, th = pole_fit(p1)
            g0, b0, _, _ = mapped_fit(optical_resample(p1, c0, skip=True))
            g1, b1, ks, F1 = mapped_fit(optical_resample(p1, c0))
            st = c0_at(c0, th) / float(c0.mean())
            print(f"{os.path.basename(path)} M {M}: k 21-121 uniform gamma {g0:.3f} beta {b0:.4f}; optical time gamma "
                  f"{g1:.3f} beta {b1:.4f}; ratio {b1 / b0:.2f}; stretch c0(theta_r)/<c0> {st:.2f} (theta_r {th:.3f})")
            idx = np.arange(0, M // 2, 10)
            print("   k      ", ks[idx])
            print("   mapped ", np.log10(F1[idx] / F1[0]))
            rows.append([os.path.basename(path), meta.get("D", ""), M, f"{g0:.4f}", f"{b0:.6f}", f"{g1:.4f}",
                         f"{b1:.6f}", f"{b1 / b0:.4f}", f"{st:.4f}", f"{th:.4f}"])
        if out:
            import csv
            with open(out, "w", newline="") as h:
                w = csv.writer(h)
                w.writerow(["state", "D", "M", "gamma_uniform", "beta_uniform", "gamma_optical", "beta_optical",
                            "ratio", "stretch", "theta_r"])
                w.writerows(rows)
        return 0
    if cmd == "dmerr":
        args = [a for a in sys.argv[2:] if not a.startswith("--mutate")]
        at = args.index("--at") if "--at" in args else len(args)
        pairs, targets = args[:at], args[at + 1:]
        fl, dd = [], []
        for lo, hi in zip(pairs[0::2], pairs[1::2]):
            ulo, uhi = unpack(lo), unpack(hi)
            i5 = int(np.argmin(np.abs(ulo[2] - 0.5)))
            fl.append(floor_level(ulo[5][i5, 1]))
            dd.append(abs(float(ulo[8]) - float(uhi[8])))
            print(f"{os.path.basename(lo)} vs {os.path.basename(hi)}: floor {fl[-1]:.3e}, |dDelta| {dd[-1]:.3e}")
        q, a = power_fit(np.array(fl), np.array(dd))
        print(f"|dDelta| ~ floor^{q:.2f} over {len(fl)} pairs")
        for t in targets:
            u = unpack(t)
            i5 = int(np.argmin(np.abs(u[2] - 0.5)))
            f5 = floor_level(u[5][i5, 1])
            print(f"  {os.path.basename(t)}: floor {f5:.3e}, extrapolated |dDelta| {np.exp(a) * f5 ** q:.1e}")
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
