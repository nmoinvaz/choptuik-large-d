"""
Step 3 of #1232 (desk): the accuracy of rho on the cut [D_s, 3] that the Cauchy integral

    Delta(D) = Delta_inf + (1/pi) int_{D_s}^{3} rho(x) dx / (x - D)

needs for Delta to 1e-12 at D = 10 and 1e-20 at D = 100, and the nodes the quadrature needs. D_s is the file's n_s_exact + 2.

An error drho(x) enters linearly: dDelta(D) = (1/pi) int drho(x) dx / (x - D). With the kernel of one sign on the cut
(D > 3) the worst case is drho of one sign, |drho| <= eps everywhere, giving |dDelta| <= eps L(D) / pi, L(D) = ln((D - D_s)/(D - 3)).
So eps <= pi tol / L(D). A relative error on rho of size r that follows the shape of rho gives |dDelta| <= r (1/pi) int |rho| dx / (D - x).
Nodes: s = sqrt(3 - x) removes the sqrt(3 - x) endpoint law (rho ~ s) and dx = -2 s ds, so int rho dx/(x - D) = 2 int_0^S rho s ds/(3 - s^2 - D)
with S = sqrt(3 - D_s), an integrand analytic on [0, S] when rho = s h(s^2) is. Gauss-Legendre on [0, S] with N nodes converges as
rho_e^(-2N) for the kernel's poles at s = +-i sqrt(D - 3), rho_e = |z + sqrt(z^2 - 1)|, z = -1 + 2 i sqrt(D - 3)/S. A rho with its own branch
point at D_s (the formula's cut ends there) is not analytic in s at s = S, so the count is a floor, not a promise. The nodes needed
are measured against mp.quad on a planted rho whose Delta is known.

--selftest plants rho = a sqrt(3 - x) + b (3 - x)^(3/2) and checks the uniform bound against mp.quad of a perturbed rho, the
Gauss-Legendre error against rho_e^(-2N), and that a mutated (sign-flipped L) bound fails.

usage: python3 cut_scope.py INPUTS [--shape FILE.json] | --selftest
"""
import argparse, json, os, sys
import mpmath as mp

mp.mp.dps = 50
TOLS = {"10": mp.mpf("1e-12"), "100": mp.mpf("1e-20")}


def Ds_of(inputs, K=48):
    J = json.load(open(os.path.join(inputs, f"formula_cut_refit_ns-18.2_K{K}_allrows.json")))
    return mp.mpf(J["n_s_exact"]) + 2


def L(D, Ds, mut=None):
    v = mp.log((D - Ds) / (D - 3))
    return -v if mut == "sign" else v


def eps_needed(D, tol, Ds, mut=None):
    return mp.pi * tol / L(D, Ds, mut)


def gauss_legendre(N):
    """nodes and weights on [-1, 1] by Newton on mp.legendre"""
    xs, ws = [], []
    for i in range(1, N + 1):
        x = mp.cos(mp.pi * (i - mp.mpf("0.25")) / (N + mp.mpf("0.5")))
        for _ in range(100):
            p, q = mp.legendre(N, x), mp.legendre(N - 1, x)
            dp = N * (x * p - q) / (x * x - 1)
            dx = p / dp
            x -= dx
            if abs(dx) < mp.mpf(10) ** (-mp.mp.dps + 5):
                break
        dp = N * (x * mp.legendre(N, x) - mp.legendre(N - 1, x)) / (x * x - 1)
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


def gauss(rho, D, Ds, N):
    """(1/pi) int rho dx / (x - D) = (1/pi) int_0^S 2 s rho(3 - s^2) ds / (3 - s^2 - D) by N-point Gauss-Legendre on [0, S]"""
    S = mp.sqrt(3 - Ds)
    ts, ws = gauss_legendre(N)
    tot = mp.mpf(0)
    for t, w in zip(ts, ws):
        sv = S * (t + 1) / 2
        x = 3 - sv * sv
        tot += w * 2 * sv * rho(x) / (x - D)
    return tot * S / 2 / mp.pi


def exact(rho, D, Ds):
    return mp.quad(lambda x: rho(x) / (x - D), [Ds, (Ds + 3) / 2, 3]) / mp.pi


def r_D(D, Ds):
    """Bernstein parameter of the kernel's pole s = i sqrt(D - 3) for the interval [0, S]"""
    z = -1 + 2j * mp.sqrt(D - 3) / mp.sqrt(3 - Ds)
    r = z + mp.sqrt(z * z - 1)
    return max(abs(r), 1 / abs(r))


def report(Ds, shape=None):
    rho = shape or (lambda x: mp.sqrt(3 - x))
    out = dict(Ds=float(Ds), rows=[])
    for Dk, tol in TOLS.items():
        D = mp.mpf(Dk)
        ex = exact(rho, D, Ds)
        row = dict(D=Dk, tol=float(tol), L=float(L(D, Ds)), eps_uniform=float(eps_needed(D, tol, Ds)), r_D=float(r_D(D, Ds)),
                   N_gauss_predicted=int(mp.ceil(mp.log(1 / tol) / (2 * mp.log(r_D(D, Ds))))), Delta_minus_inf=mp.nstr(ex, 15))
        # nodes for an absolute error tol in Delta against mp.quad
        for N in range(2, 120):
            if abs(gauss(rho, D, Ds, N) - ex) <= tol:
                row["N_gauss_measured"] = N
                break
        out["rows"].append(row)
    return out


def selftest():
    bad = []
    Ds = mp.mpf("-16.2")
    a, b = mp.mpf("0.7"), mp.mpf("-0.2")
    rho = lambda x: a * mp.sqrt(3 - x) + b * (3 - x) ** mp.mpf("1.5")
    for Dk, tol in TOLS.items():
        D = mp.mpf(Dk)
        eps = eps_needed(D, tol, Ds)
        worst = abs(exact(lambda x: eps, D, Ds))          # one-signed error of size eps everywhere
        if abs(worst - tol) > tol * 1e-8:
            bad.append(f"D {Dk}: uniform bound gives {mp.nstr(worst, 8)} not {mp.nstr(tol, 3)}")
        if abs(abs(exact(lambda x: rho(x) + eps, D, Ds) - exact(rho, D, Ds)) - tol) > tol * 1e-8:
            bad.append(f"D {Dk}: linearity")
        if eps_needed(D, tol, Ds, "sign") >= 0:
            bad.append(f"D {Dk}: the sign-flipped bound is not negative")
        N = int(mp.ceil(mp.log(1 / tol) / (2 * mp.log(r_D(D, Ds)))))
        ex = exact(rho, D, Ds)
        e_hi, e_lo = abs(gauss(rho, D, Ds, N + 6) - ex), abs(gauss(rho, D, Ds, max(2, N // 3)) - ex)
        if not (e_hi < tol and e_lo > tol):
            bad.append(f"D {Dk}: Gauss error {mp.nstr(e_hi, 3)} at N+6 = {N + 6}, {mp.nstr(e_lo, 3)} at {max(2, N // 3)}")
    print("SELFTEST", "FAIL: " + "; ".join(bad) if bad else "PASS")
    sys.exit(1 if bad else 0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs", nargs="?")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    print(json.dumps(report(Ds_of(a.inputs)), indent=1))


if __name__ == "__main__":
    main()
