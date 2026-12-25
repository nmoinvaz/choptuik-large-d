#!/usr/bin/env python3
"""high_check_361.py CENTRE.json [--rho=1/36] [--bound=0.6519] [--js=...] [--mus=...] [--dtypes=f64,ld] [--mutate=NAME]

A second route to the `high` class of nk_point.py (columns j >= J+2, every mu).  Shares no code with nk_point.py, nk_fixed.py
or nk_cert.py: it builds c = exp(1/4 int Y^2), W = cY, Z = B W from the centre's coefficients with plain FFT products,
applies K e = A(c I_e Z + c B(c I_e Y + c e)) to the single column e_{j,mu} (scaled so |e| = 1), and sums |K e| over every
coefficient.  For j >= J+2 the matrix X' is the identity on e and on K e, so this is the column norm of 1 - X'F'(x0).

Nothing is cut inside a product: arrays hold powers 0..NP and harmonics -LH..LH, a product is computed exactly on their
sum (power truncation is exact, since powers only add), and the mass beyond NP, LH of the result is printed as `tail`.
It runs in float64 and in longdouble (x86 only).  Prints the column norm and norm / bound for every (j, mu), and the
leading term j |K e| -> |c^2| / (2 rho).

Exit 0 when every ratio is <= 1 and the two precisions agree; 1 otherwise.  --mutate=coef multiplies the largest
coefficient of the first column's K e by 1.01, --mutate=Y multiplies the centre's largest coefficient by 1.01, --mutate=B
drops B's 2(p+1)/(2p+2+i mu w) factor (B -> 1/rho), --mutate=I drops the I_e terms.  The controls take --bound as the bound
times a factor near the largest ratio (see REPORT_361s2rev.md)."""
import sys, json, platform
from decimal import Decimal
from fractions import Fraction
import numpy as np

args = [a for a in sys.argv[1:] if not a.startswith("--")]; kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
if platform.machine() in ("arm64", "aarch64") or np.finfo(np.longdouble).eps > 1.1e-19 or np.finfo(np.longdouble).eps < 1e-19:
    sys.exit("high_check_361.py needs the 80-bit np.longdouble of x86; this machine's is not")
rho_f = Fraction(kw.get("rho", "1/36")); bound = float(kw.get("bound", "0.6519")); mutate = kw.get("mutate")
js = [int(x) for x in kw.get("js", "92,93,100,130,200,400").split(",")]; mus = [int(x) for x in kw.get("mus", "1,3,21,41,81,161,321").split(",")]
dts = kw.get("dtypes", "f64,ld").split(","); lim = {}; NP = int(kw.get("NP", "900")); LH = int(kw.get("LH", "800")); lim["np"] = NP
o = json.load(open(args[0])); JY = max(v[0] for v in o["Y"]) + 1; MY = max(abs(v[1]) for v in o["Y"])


def fftlen(n):
    while True:
        m = n
        for p in (2, 3, 5):
            while m % p == 0: m //= p
        if m == 1: return n
        n += 1


def build(dt, cdt):
    """returns the fields and operators at one precision.  Arrays are [power, harmonic + offset], coefficients scaled by rho^power"""
    rho = dt(rho_f.numerator) / dt(rho_f.denominator); om = dt(Decimal(o["omega"]).__format__(".40g")) if dt is np.longdouble else dt(o["omega"])
    Y = np.zeros((JY, 2 * MY + 1), cdt)
    for v in o["Y"]:
        Y[v[0], MY + v[1]] = cdt(complex(dt(v[2]) + dt(v[4]), dt(v[3]) + dt(v[5]))) if dt is np.float64 else np.clongdouble(dt(v[2]) + dt(v[4]) + 1j * (dt(v[3]) + dt(v[5])))
    if mutate == "Y":
        i = np.unravel_index(np.abs(Y).argmax(), Y.shape); Y[i] *= 1.01
    Y *= rho ** np.arange(JY, dtype=dt)[:, None]

    def conv(a, b, cap=True):
        s = (a.shape[0] + b.shape[0] - 1, a.shape[1] + b.shape[1] - 1); f = (fftlen(s[0]), fftlen(s[1]))
        r = np.fft.ifft2(np.fft.fft2(a, f) * np.fft.fft2(b, f))[:s[0], :s[1]]
        return crop(r.astype(cdt, copy=False)) if cap else r.astype(cdt, copy=False)

    def crop(a):
        l = (a.shape[1] - 1) // 2
        if l > LH: a = a[:, l - LH:l + LH + 1]
        return a[:lim["np"] + 1]

    def pw(n): return np.arange(n, dtype=dt)[:, None]
    def hm(a): return (np.arange(a.shape[1], dtype=dt) - (a.shape[1] - 1) // 2)[None, :]
    def Aop(a): return a / (2 * pw(a.shape[0]) + 1 + 1j * hm(a) * om)
    def Bop(a):
        p = pw(a.shape[0] - 1)
        return (2 * (p + 1) / (2 * p + 2 + 1j * hm(a) * om) / rho) * a[1:] if mutate != "B" else a[1:] / rho
    def Iop(a): return np.concatenate([np.zeros((1, a.shape[1]), cdt), rho * a / (pw(a.shape[0]) + 1)])
    def add(a, b):
        n = max(a.shape[0], b.shape[0]); L = max((a.shape[1] - 1) // 2, (b.shape[1] - 1) // 2); r = np.zeros((n, 2 * L + 1), cdt)
        for x in (a, b):
            l = (x.shape[1] - 1) // 2; r[:x.shape[0], L - l:L + l + 1] += x
        return r

    q = Iop(conv(Y, Y, False)) / 4; q = crop(q); s = 6; qs = q / 2 ** s
    c = np.zeros((1, 1), cdt); c[0, 0] = 1; term = c.copy()
    for k in range(1, 14): term = conv(term, qs) / k; c = add(c, term)
    for _ in range(s): c = conv(c, c)
    W = conv(c, Y); Z = Bop(W); cZ = conv(c, Z)
    return dict(rho=rho, om=om, Y=Y, c=c, W=W, Z=Z, cZ=cZ, conv=conv, A=Aop, B=Bop, I=Iop, add=add, dt=dt, cdt=cdt, crop=crop)


def column(S, j, mu):
    """K e for e = rho^-j-scaled unit coefficient at power j, harmonic mu; returns the array [power, harmonic]"""
    cdt = S["cdt"]; lim["np"] = NP + j
    e = np.zeros((j + 1, 2 * abs(mu) + 1), cdt); e[j, abs(mu) + mu] = 1
    Ye = S["conv"](S["Y"], e); Ie = S["I"](Ye) / 2
    if mutate == "I": Ie = Ie * 0
    inner = S["add"](S["conv"](Ie, S["Y"]), e)
    t1 = S["conv"](Ie, S["cZ"]); t2 = S["conv"](S["c"], S["B"](S["conv"](S["c"], inner)))
    K = S["A"](S["add"](t1, t2)); lim["np"] = NP; return K


def main():
    res = {}
    for name in dts:
        dt, cdt = (np.float64, np.complex128) if name == "f64" else (np.longdouble, np.clongdouble)
        S = build(dt, cdt); c = S["c"]; n = lambda a: float(np.abs(a).sum())
        cc = S["conv"](c, c, False)
        print(f"[{name}] |Y| {n(S['Y']):.6f} |c| {n(c):.6f} |c^2| {n(cc):.6f} |W| {n(S['W']):.6f} |cZ| {n(S['cZ']):.6f}  c: mass past power {NP - 100} {n(c[NP - 100:]):.1e}, harmonics beyond {LH - 100} "
              f"{n(c[:, :c.shape[1] // 2 - LH + 100]) + n(c[:, c.shape[1] // 2 + LH - 99:]):.1e}; leading j|Ke| -> |c^2|/(2 rho) = {n(cc) / (2 * float(S['rho'])):.4f}", flush=True)
        for j in js:
            for mu in mus:
                K = column(S, j, mu)
                if mutate == "coef" and (j, mu) == (js[0], mus[0]): i = np.unravel_index(np.abs(K).argmax(), K.shape); K[i] *= 1.01
                nm = n(K); res[name, j, mu] = nm
                print(f"[{name}] j {j:4d} mu {mu:4d}  |K e| {nm:.12f}  ratio {nm / bound:.12f}  j|Ke| {j * nm:.6f}  tail past power {K.shape[0] - 40} {n(K[-40:]):.1e}", flush=True)
    ratios = {k: v / bound for k, v in res.items()}; worst = max(ratios, key=ratios.get)
    dd = max(abs(res["f64", j, m] - res["ld", j, m]) / res["ld", j, m] for j in js for m in mus) if "f64" in dts and "ld" in dts else 0.0
    print(f"largest ratio {ratios[worst]:.12f} at {worst}; bound {bound}; |f64 - ld| / ld at most {dd:.2e}", flush=True)
    ok = ratios[worst] <= 1 and dd < 1e-9
    print("EVERY RATIO <= 1" if ok else "A RATIO EXCEEDS 1 (or the precisions disagree)"); return 0 if ok else 1


if __name__ == "__main__": sys.exit(main())
