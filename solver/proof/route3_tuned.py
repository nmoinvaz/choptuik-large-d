#!/usr/bin/env python3
"""P6 route 3: do tuned inputs keep the remainder's form C nu / j^2? A test on the real amplitude expansion
(notes/P6_route3.md sections 10.4 and 10.7, #990, #361).

route3_bound.py bounds the one-step model, whose inputs are Kummer sequences. At harmonic nu's first tuned order
(order nu) the real inputs are the tuned lower harmonics, whose own families are removed (S_mu = 0). This script runs
amp_flint's expansion through order K with its tuning, then takes for each target (nu, k) the exact normalised
multiplier sequence R_j of S_at for every j >= 2 (the sequence S_at fits, without the fit) and reports
j^2 |DR_j / K_nu| / nu, K_nu = 1/(Gamma(a_nu) Gamma(b_nu)). The target's own tuning constant only shifts its R_j by a
constant, so DR_j does not depend on its fit error. The inputs' constants come from the same fit, and their errors
enter DR_j as Kummer inputs: with the legacy fit they set the late increments from nu = 9 on (10.7), so use --fit=phys
there.
The expansion is amp_flint_par.AmpPar's by default: the same algebra and legacy fit as the serial amp_flint.Amp, equal
to it up to the serial code's 50-digit rounding of f, in 3 s against 107 s at K = 7, J = 800. --serial runs
amp_flint.Amp, the reference.

The test (fixed before the run): over the windows j in [J/8, J/4], [J/4, J/2], [J/2, J], the window maxima M1, M2, M3 of
j^2 |DR_j/K_nu| / nu. The form C nu / j^2 survives if M3 / M2 <= 1.25 and M2 / M1 <= 1.25 (bounded up to slow
oscillation; an O(1/j) part would give about 2, a log j factor about log(J)/log(J/2), 1.1 at J = 800). Targets: the
first tuned orders (nu, nu) for nu = 3..K, the later orders (1, 3), (1, 5), (3, 5), and (nu - 2, nu) for nu = 7..K.

The estimators of section 10.7 (fixed before the K = 9 and 11 runs):
  envelope (H1): X-bar_mu = max over 0 <= l <= J of |X_l| / |T^mu_l|, X the d table of harmonic mu at its first tuned
      order mu (the input of label nu - 2 of the target (nu, nu), nu = mu + 2), T^mu_l = (a_mu)_l (b_mu)_l / l!. It is
      converged if that max is at most 1.01 times the max over [0, J/2]. x_mu = X-bar_mu / |X_0|, X_0 = 2 f_mu the
      tuned amplitude. mu = 1 is the order-1 background, X-bar_1 = 1 exactly (a check).
  constant (H2'): C-hat(nu) = max over j0 <= j < J of j^2 |DR_j/K_nu| / (nu X-bar_{nu-2}), j0 = max(2 nu, 10), at the
      first tuned order (nu, nu); defined only where the window test holds there.
  bounded or growing: over the tuned nu (at least 3 values), s = the least-squares slope of ln v against ln nu
      (la.polyfit) and g = v at the last nu over the largest v before it. Bounded if s <= 0.5 and g <= 1.5, else
      growing. sigma, the slope of ln v against nu, is printed beside them.
  late (added after the K = 9 run, tested at nu = 11): the late envelope X-bar-late_mu = max over J/2 <= l <= J of
      |X_l| / |T^mu_l|, and the late C-hat(nu) = M3 / X-bar-late_{nu-2}, with the same trend rule.
A guard fails the run when the ball radii of the d tables used, carried through to R_j, exceed 1e-6 of any |DR_j|.

    python3 route3_tuned.py [K] [J]        defaults K = 7, J = 800 (orders 1..K, harmonics |mu| <= K)
    python3 route3_tuned.py ... --serial   amp_flint.Amp (the serial reference) for the expansion
    python3 route3_tuned.py ... --fit=phys amp_flint_par's phys fit at 640 bits for the tuning (AGENTS.md: past sigma_4),
                                           which also prints each tuned f's fit error
    python3 route3_tuned.py ... --out=F    also writes the sequences and tables as JSON, in a raw-data task folder
    python3 route3_tuned.py --mutate=demix  the de-mixing E x 3/2 in every target: the first tuned orders must fail
                                            (an O(1/j) part). --mutate=psi (h2 x 3/2) changes nothing at a first tuned
                                            order, which has no lower-order sequence of its own harmonic to normalise
    python3 route3_tuned.py [K] [J] --fits  the tuned constants f_mu^(mu) of the legacy fit against the phys fit
    python3 route3_tuned.py --planted       the window test, C-hat, X-bar and the trend rule on synthetic sequences with
                                            known answers (an O(1/j) part, C fixed in nu, C growing with nu; an envelope
                                            with a known max, one growing in mu, one growing in l): PASS, exit 0
    python3 route3_tuned.py --planted --mutate=nonu   C-hat without its 1/nu: misreads the fixed-C plant, FAIL, exit 1
"""
import json
import os
import sys
import time

import mpmath as mp
from flint import acb, arb, ctx

sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)),
                                              "..", "inner_amp"))
import amp_flint as AF                                  # noqa: E402
import amp_flint_par as AFP                             # noqa: E402
import la                                               # noqa: E402

MUT = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
BASE = AF.Amp if "--serial" in sys.argv else AFP.AmpPar
FIT = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--fit=")), "legacy")
OMEGA = 2 * mp.pi / mp.mpf("1.64389375")
RAD_BAR = mp.mpf("1e-6")


def rad_mp(z):
    """the larger radius of an acb's two parts, as an mpf"""
    r = max(z.real.rad(), z.imag.rad())
    m, e = r.mid().man_exp()
    return mp.ldexp(mp.mpf(int(m)), int(e))


class Seq(BASE):
    def R_seq(self, nu, k, jlo=2):
        """amp_flint.Amp.S_at's sequence ys_j = R_j for j = jlo..J (the same code, without the fit), and an upper
        estimate err_j of what the d tables' radii move each R_j by"""
        E, delta = self.theta_series(k)
        H = self.H
        nmax = k // 2 + 1
        s_ = 1j * nu * self.wmp
        a, b = (1 + s_) / 2, (2 + s_) / 2
        hser = [mp.mpc(0)] * (k + 1)
        for kk, v in delta.items():
            if kk <= k:
                hser[kk] = AF.to_mp(v) / 2 * (mp.mpf(3) / 2 if "psi" in MUT else 1)

        def smul(x, y):
            out = [mp.mpc(0)] * (k + 1)
            for i, aa in enumerate(x):
                if aa == 0:
                    continue
                for l in range(k + 1 - i):
                    if y[l] != 0:
                        out[i + l] += aa * y[l]
            return out
        hp = [[mp.mpc(1)] + [mp.mpc(0)] * k]
        for n in range(1, nmax + 1):
            hp.append(smul(hp[-1], [-x for x in hser]))
        Emp = {kk: [AF.to_mp(x) for x in E[kk]] for kk in E}
        ys, errs = [], []
        for j in range(jlo, self.J + 1):
            base = mp.factorial(j) * mp.rgamma(a + j) * mp.rgamma(b + j)
            ps = [(mp.psi(n - 1, a + j) + mp.psi(n - 1, b + j)) / mp.factorial(n) for n in range(1, nmax + 1)]
            Lser = [mp.mpc(0)] * (k + 1)
            for n in range(1, nmax + 1):
                for q in range(k + 1):
                    Lser[q] -= ps[n - 1] * hp[n][q]
            Nser = [mp.mpc(1)] + [mp.mpc(0)] * k
            term = list(Nser)
            for n in range(1, k + 1):
                term = [x / n for x in smul(term, Lser)]
                if all(t == 0 for t in term):
                    break
                Nser = [x + y for x, y in zip(Nser, term)]
            zser = [mp.mpc(0)] * (k + 1)
            zrad = [mp.mpf(0)] * (k + 1)
            for kp in range(1, k + 1, 2):
                if kp not in self.d:
                    continue
                dj = self.d[kp][j]
                for kpp in range(0, k - kp + 1, 2):
                    if kpp not in Emp:
                        continue
                    Ek = Emp[kpp] if kpp == 0 or "demix" not in MUT else [x * mp.mpf(3) / 2 for x in Emp[kpp]]
                    acc = mp.mpc(0)
                    for mu in range(-min(H, kp), min(H, kp) + 1, 2):
                        e_ = Ek[H + nu - mu] if 0 <= H + nu - mu <= 2 * H else 0
                        if e_ != 0:
                            acc += e_ * AF.to_mp(dj[H + mu])
                            zrad[kp + kpp] += 2 * abs(e_) * rad_mp(dj[H + mu])
                    zser[kp + kpp] += acc
            ys.append(base * sum(zser[q] * Nser[k - q] for q in range(k + 1)))
            errs.append(abs(base) * sum(zrad[q] * abs(Nser[k - q]) for q in range(k + 1)))
        return ys, mp.gamma(a) * mp.gamma(b), errs

    def envelope(self, mu):
        """r_l = |X_l| / |T^mu_l|, l = 0..J, for X = the d table of harmonic mu at its first tuned order mu, and the
        change of the complex ratio X_l / T^mu_l from l = J/2 to J relative to its size at J (near 0 when the late orders
        are the own family, an untuned rest of the tuning; of order 1 when a neighbour family, whose phase turns)"""
        X = [row[self.H + mu] for row in self.d[mu]]
        T = kummer(mu, self.w, len(X))
        qa, qb = AF.to_mp(X[self.J // 2] / T[self.J // 2]), AF.to_mp(X[self.J] / T[self.J])
        return ratio_to_kummer(X, mu, self.w), abs(qb - qa) / abs(qb)

    def tuning_error(self, mu):
        """with --fit=phys: the fit's error estimate of f_mu at order mu over |f| (the spread of S over Mf), else None"""
        info = getattr(self, "fit_info", {}).get(f"{mu}_{mu}")
        if FIT != "phys" or info is None or f"{mu}_{mu}" not in self.f_acb:      # mu = 1 is not tuned
            return None
        a, b = (1 + 1j * mu * self.wmp) / 2, (2 + 1j * mu * self.wmp) / 2
        f = AF.to_mp(self.f_acb[f"{mu}_{mu}"])
        return mp.mpf(info[1]) / (2 * abs(mp.rgamma(a) * mp.rgamma(b)) * abs(f))


# ---------- the estimators (also run on the planted sequences, --planted)

def kummer(mu, w, n):
    """T^mu_l = (a_mu)_l (b_mu)_l / l! for l < n, by its recurrence (amp_flint.Amp.add_linear's, T_0 = 1)"""
    s_ = acb(0, mu) * w
    a, b = (1 + s_) / 2, (2 + s_) / 2
    t, out = acb(1), []
    for l in range(n):
        out.append(t)
        t = t * (a + l) * (b + l) / (l + 1)
    return out


def ratio_to_kummer(X, mu, w):
    return [abs(AF.to_mp(x / t)) for x, t in zip(X, kummer(mu, w, len(X)))]


def envelope_stats(r, J):
    """(X-bar = max of r over 0..J, the l of the max, X-bar over the max on [0, J/2], the late envelope = max of r over
    [J/2, J])"""
    lstar = max(range(J + 1), key=lambda l: r[l])
    return r[lstar], lstar, r[lstar] / max(r[: J // 2 + 1]), max(r[J // 2: J + 1])


def scaled_increments(ys, invK, nu):
    """g_j = j^2 |DR_j / K_nu| / nu for j = 2..J - 1 (ys[j - 2] = R_j); --mutate=nonu drops the 1/nu"""
    div = 1 if "nonu" in MUT else nu
    return {j: abs((ys[j - 1] - ys[j - 2]) * invK) * j ** 2 / div for j in range(2, len(ys) + 1)}


def window_test(g, J):
    """the window maxima M1, M2, M3 of g and whether the form C nu / j^2 holds (both ratios at most 1.25)"""
    def win(lo, hi):
        return max(g[j] for j in range(lo, hi + 1))
    M1, M2, M3 = win(J // 8 + 1, J // 4), win(J // 4 + 1, J // 2), win(J // 2 + 1, J - 1)
    return M1, M2, M3, (M3 / M2 <= 1.25 and M2 / M1 <= 1.25)


def c_hat(g, nu, xbar, J):
    """(C-hat = max over j0 <= j < J of g_j / X-bar, the j of the max), j0 = max(2 nu, 10)"""
    jm = max(range(max(2 * nu, 10), J), key=lambda j: g[j])
    return g[jm] / xbar, jm


def trend(vals):
    """vals = [(nu, v)], nu increasing, v > 0: (s, g, sigma, verdict) or None below 3 values"""
    if len(vals) < 3:
        return None
    y = [float(mp.log(v)) for _, v in vals]
    s = float(la.polyfit([float(mp.log(n)) for n, _ in vals], y, 1)[0])
    sig = float(la.polyfit([float(n) for n, _ in vals], y, 1)[0])
    g = float(vals[-1][1] / max(v for _, v in vals[:-1]))
    return s, g, sig, ("bounded" if s <= 0.5 and g <= 1.5 else "growing")


def trend_line(name, vals, var="nu"):
    t = trend(vals)
    if t is None:
        return f"{name}: {len(vals)} value(s), too few for the trend rule (3 needed)"
    s, g, sig, verdict = t
    return (f"{name} over {var} = {', '.join(str(n) for n, _ in vals)}: s = {s:.4g} (ln v against ln {var}), "
            f"g = {g:.4g} (last over the largest before), sigma = {sig:.4g} (ln v against {var}): {verdict}")


# ---------- the planted truth (--planted)

def planted():
    """synthetic sequences through the estimators above; each must read as planted"""
    mp.mp.dps = 60
    J, ok, nus = 800, True, [5, 7, 9, 11]
    invK = mp.mpf("3e-9") * mp.expj(mp.mpf("0.7"))
    xbar = {nu: mp.power(10, -3 * nu) for nu in nus}

    def seq(nu, c, a):
        """R_j (j = 2..J) with DR_j / K_nu = X-bar (c nu (1 + 0.3 cos(2 w ln j)) / j^2 + a / j) e^(i nu w ln j)"""
        R, out = mp.mpc(1), []
        for j in range(2, J + 1):
            out.append(R)
            lj = mp.log(j)
            q = xbar[nu] * (c * nu * (1 + mp.mpf("0.3") * mp.cos(2 * OMEGA * lj)) / j ** 2 + a / j) * mp.expj(nu * OMEGA * lj)
            R += q / invK
        return out

    print("planted C nu / j^2 sequences, J = 800 (C-hat and the late C-hat should read c times the max of 1 + 0.3 cos, "
          "in [c, 1.3 c]):")
    for name, cfun, a, want in (("O(1/j) part", lambda nu: 2, mp.mpf("0.2"), "fails"),
                                ("C fixed in nu", lambda nu: 2, 0, "bounded"),
                                ("C growing with nu", lambda nu: mp.mpf("0.4") * nu, 0, "growing")):
        vals, lvals, read = [], [], []
        for nu in nus:
            g = scaled_increments(seq(nu, cfun(nu), a), invK, nu)
            M1, M2, M3, good = window_test(g, J)
            ch, jm = c_hat(g, nu, xbar[nu], J)
            late = M3 / xbar[nu]                            # the plant's envelope is X-bar at every l
            if good:                                        # C-hat is defined only where the form holds
                vals.append((nu, ch))
                lvals.append((nu, late))
            inside = all(cfun(nu) <= v <= mp.mpf("1.3") * cfun(nu) for v in (ch, late))
            read.append(not good if want == "fails" else good and inside)
            print(f"  {name}, nu {nu}: M2/M1 {mp.nstr(M2 / M1, 3)}, M3/M2 {mp.nstr(M3 / M2, 3)}, form "
                  f"{'holds' if good else 'fails'}; C-hat "
                  f"{mp.nstr(ch, 5) + ' (planted c ' + mp.nstr(cfun(nu), 4) + ') at j ' + str(jm) if good else 'undefined'}"
                  f"{', late C-hat ' + mp.nstr(late, 5) if good else ''}")
        t, tl = trend(vals), trend(lvals)
        hit = all(read) and (t is None and tl is None if want == "fails" else
                             t is not None and t[3] == want and tl is not None and tl[3] == want)
        print(f"  {trend_line('C-hat', vals)}")
        print(f"  {trend_line('late C-hat', lvals)}; planted {want}: {'read as planted' if hit else 'MISREAD'}")
        ok &= hit

    print("planted envelopes |X_l| / |T^mu_l| = |p_mu| phi(l), J = 800:")
    ctx.prec = 320
    w = acb(arb(mp.nstr(OMEGA, 60)))
    L, beta = 40, mp.mpf("0.05")
    for name, phi, grow, want in (
            ("max known, fixed in mu", lambda mu, l: 1 + beta * l * mp.exp(-mp.mpf(l) / L), False, "bounded"),
            ("max known, growing in mu", lambda mu, l: 1 + beta * mp.exp(mu / mp.mpf(2)) * l * mp.exp(-mp.mpf(l) / L),
             False, "growing"),
            ("growing in l", lambda mu, l: 1 + mp.log(1 + l), True, None)):
        vals, hit = [], True
        for mu in (3, 5, 7, 9):
            p = mp.power(10, -3 * mu) * mp.expj(mu)
            T = kummer(mu, w, J + 1)
            X = [acb(arb(mp.nstr((p * phi(mu, l)).real, 60)), arb(mp.nstr((p * phi(mu, l)).imag, 60))) * t
                 for l, t in enumerate(T)]
            xb, lstar, conv, late = envelope_stats(ratio_to_kummer(X, mu, w), J)
            x = xb / abs(p)
            vals.append((mu, x))
            if grow:                                        # phi increases: the late envelope is phi(J)
                hit &= conv > mp.mpf("1.01") and abs(late / abs(p) / phi(mu, J) - 1) < mp.mpf("1e-40")
            else:                                           # the bump falls beyond L: the late envelope is phi(J/2)
                exact = phi(mu, L)
                hit &= (lstar == L and abs(x / exact - 1) < mp.mpf("1e-40") and conv <= mp.mpf("1.01")
                        and abs(late / abs(p) / phi(mu, J // 2) - 1) < mp.mpf("1e-40"))
            print(f"  {name}, mu {mu}: x = X-bar / |X_0| {mp.nstr(x, 8)} at l {lstar}, max over [0, J] / over [0, J/2] "
                  f"{mp.nstr(conv, 4)}, late envelope / |X_0| {mp.nstr(late / abs(p), 8)}")
        if want:
            t = trend(vals)
            hit &= t[3] == want
            print(f"  {trend_line('x', vals, 'mu')}")
        print(f"  planted {want or 'not converged in l'}: {'read as planted' if hit else 'MISREAD'}")
        ok &= hit
    return ok


def compare_fits(K, J):
    """the tuned constants f_mu^(mu) of the legacy fit (320 bits) against the phys fit (640 bits), mu = 3..K"""
    L = AFP.AmpPar(1.0, K, J, prec=320)
    L.run(verbose=False)
    F = AFP.AmpPar(1.0, K, J, prec=640, fit="phys")
    F.run(verbose=False)
    mp.mp.dps = 60
    print(f"tuned constants f_mu^(mu), legacy fit against phys fit, K = {K}, J = {J}")
    print("| μ | \\|f\\| (phys) | \\|f_legacy − f_phys\\| / \\|f\\| | phys fit error / \\|f\\| |")
    print("|---|---|---|---|")
    for mu in range(3, K + 1, 2):
        key = f"{mu}_{mu}"
        fl, fp = AF.to_mp(L.f_acb[key]), AF.to_mp(F.f_acb[key])
        a, b = (1 + 1j * mu * F.wmp) / 2, (2 + 1j * mu * F.wmp) / 2
        err = mp.mpf(F.fit_info[key][1]) / (2 * abs(mp.rgamma(a) * mp.rgamma(b)) * abs(fp))
        print(f"| {mu} | {mp.nstr(abs(fp), 6)} | {mp.nstr(abs(fl - fp) / abs(fp), 4)} | {mp.nstr(err, 3)} |", flush=True)
    return True


def main():
    if "--planted" in sys.argv:
        return planted()
    if "--fits" in sys.argv:
        a = [x for x in sys.argv[1:] if not x.startswith("--")]
        return compare_fits(int(a[0]) if a else 9, int(a[1]) if len(a) > 1 else 800)
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    out = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--out=")), None)
    if out:
        sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "hp"))
        from raw_out import require_raw
        require_raw(out, allow="--allow_unraw" in sys.argv)
    K = int(args[0]) if args else 7
    J = int(args[1]) if len(args) > 1 else 800
    t0 = time.time()
    if FIT == "phys" and BASE is AF.Amp:
        raise SystemExit("--fit=phys needs amp_flint_par (drop --serial)")
    prec = 640 if FIT == "phys" else 320
    A = Seq(1.0, K, J, prec=prec, **({"fit": "phys"} if FIT == "phys" else {}))
    A.run(verbose=False)
    print(f"amp_flint to order {K}, J = {J}, tuned [{time.time() - t0:.0f} s]", flush=True)
    t_run = time.time() - t0
    targets = ([(nu, nu) for nu in range(3, K + 1, 2)] + [(1, 3), (1, 5), (3, 5)]
               + [(nu - 2, nu) for nu in range(7, K + 1, 2)])
    ok = True
    rec = {"K": K, "J": J, "prec": prec, "fit": FIT, "base": BASE.__name__, "mutate": MUT, "targets": {}, "envelope": {}}
    gs, forms, worst = {}, {}, mp.mpf(0)
    print("| ν | order | first tuned order | M1 [J/8, J/4] | M2 [J/4, J/2] | M3 [J/2, J] | M2/M1 | M3/M2 | form C ν/j² |")
    print("|---|---|---|---|---|---|---|---|---|")
    for nu, k in targets:
        ys, invK, errs = A.R_seq(nu, k)
        g = scaled_increments(ys, invK, nu)
        M1, M2, M3, good = window_test(g, J)
        worst = max(worst, max((errs[j - 1] + errs[j - 2]) / abs(ys[j - 1] - ys[j - 2]) for j in range(2, J)))
        ok &= good if k == nu else True
        gs[(nu, k)], forms[(nu, k)] = g, good
        print(f"| {nu} | {k} | {'yes' if k == nu else 'no'} | {mp.nstr(M1, 4)} | {mp.nstr(M2, 4)} | {mp.nstr(M3, 4)} | "
              f"{mp.nstr(M2 / M1, 3)} | {mp.nstr(M3 / M2, 3)} | {'holds' if good else 'does not hold'} |", flush=True)
        rec["targets"][f"{nu}_{k}"] = {"M": [mp.nstr(x, 12) for x in (M1, M2, M3)], "form": good,
                                       "g": [mp.nstr(g[j], 10) for j in range(2, J)]}
    print(f"[{time.time() - t0:.0f} s]")
    print(f"precision guard: largest radius estimate of R_j over |DR_j|, all targets: {mp.nstr(worst, 3)} "
          f"(bar {mp.nstr(RAD_BAR, 1)})")
    if worst > RAD_BAR:
        print("precision guard FAILS: the d tables' radii reach the increments")
        ok = False

    print()
    print("Envelope (H1) of the inputs: X-bar_μ = max over 0 ≤ l ≤ J of |X_l| / |T^μ_l|, X = harmonic μ at order μ")
    print("| μ | input of ν | \\|X_0\\| = 2\\|f\\| | X-bar_μ | at l | max [0, J] / max [0, J/2] | converged | "
          "x_μ = X-bar / \\|X_0\\| | late envelope, max [J/2, J] | late / \\|X_0\\| | late ratio change [J/2, J] | "
          "fit error of f / \\|f\\| |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    xbars, lates = {}, {}
    for mu in range(1, K - 1, 2):
        r, turn = A.envelope(mu)
        xb, lstar, conv, late = envelope_stats(r, J)
        te = A.tuning_error(mu)
        x0 = r[0]
        xbars[mu], lates[mu] = xb, late
        print(f"| {mu} | {mu + 2} | {mp.nstr(x0, 4)} | {mp.nstr(xb, 4)} | {lstar} | {mp.nstr(conv, 4)} | "
              f"{'yes' if conv <= mp.mpf('1.01') else 'no'} | {mp.nstr(xb / x0, 4)} | {mp.nstr(late, 4)} | "
              f"{mp.nstr(late / x0, 4)} | {mp.nstr(turn, 3)} | {'—' if te is None else mp.nstr(te, 3)} |", flush=True)
        rec["envelope"][str(mu)] = {"X0": mp.nstr(x0, 12), "Xbar": mp.nstr(xb, 12), "lstar": lstar,
                                    "conv": mp.nstr(conv, 8), "late": mp.nstr(late, 12), "turn": mp.nstr(turn, 8),
                                    "fit_err_rel": None if te is None else mp.nstr(te, 8), "r": [mp.nstr(v, 10) for v in r]}
    if abs(xbars[1] - 1) > mp.mpf("1e-30"):
        print(f"X-bar_1 = {mp.nstr(xbars[1], 20)} is not 1: the envelope code does not read the background")
        ok = False

    print()
    print("C-hat(ν) = max over j0 ≤ j < J of j² \\|ΔR_j/K_ν\\| / (ν X-bar_{ν−2}), j0 = max(2ν, 10), at (ν, ν)")
    print("and the late C-hat(ν) = M3 / (late envelope of ν − 2), M3 the window maximum over [J/2, J]")
    print("| ν | X-bar_{ν−2} | max j²\\|ΔR_j/K_ν\\|/ν (at j) | C-hat(ν) | M3 | late envelope_{ν−2} | late C-hat(ν) | form |")
    print("|---|---|---|---|---|---|---|---|")
    chs, lchs, xs = [], [], []
    for nu in range(3, K + 1, 2):
        g = gs[(nu, nu)]
        ch, jm = c_hat(g, nu, xbars[nu - 2], J)
        M3 = window_test(g, J)[2]
        lch = M3 / lates[nu - 2]
        good = forms[(nu, nu)]
        print(f"| {nu} | {mp.nstr(xbars[nu - 2], 4)} | {mp.nstr(g[jm], 4)} ({jm}) | "
              f"{mp.nstr(ch, 4) if good else 'undefined'} | {mp.nstr(M3, 4)} | {mp.nstr(lates[nu - 2], 4)} | "
              f"{mp.nstr(lch, 4) if good else 'undefined'} | {'holds' if good else 'does not hold'} |")
        rec["targets"][f"{nu}_{nu}"]["C_hat"] = mp.nstr(ch, 12)
        rec["targets"][f"{nu}_{nu}"]["C_hat_late"] = mp.nstr(lch, 12)
        if nu >= 5 and good:
            chs.append((nu, ch))
            lchs.append((nu, lch))
    for mu in range(3, K - 1, 2):
        r0 = mp.mpf(rec["envelope"][str(mu)]["X0"])
        xs.append((mu + 2, xbars[mu] / r0))
    print(trend_line("C-hat (tuned nu)", chs))
    print(trend_line("late C-hat (tuned nu)", lchs))
    print(trend_line("x_{nu-2} (tuned inputs, by the target nu)", xs))
    print(f"[{time.time() - t0:.0f} s: expansion {t_run:.0f} s, sequences and estimators {time.time() - t0 - t_run:.0f} s]")
    if out:
        rec["seconds"] = round(time.time() - t0, 1)
        rec["seconds_expansion"] = round(t_run, 1)
        with open(out, "w") as fh:
            json.dump(rec, fh)
    return ok


if __name__ == "__main__":
    good = main()
    print("PASS" if good else "FAIL")
    sys.exit(0 if good else 1)
