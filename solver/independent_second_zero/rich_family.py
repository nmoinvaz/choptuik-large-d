"""Richer planted families for the second zero (issue #434): sums of Laplace integrals over arcs, fitted per node.

    S(x; w) = sum_j int_0^1 e^{x gamma_j(s)} rho_j(s) ds / B(al_j, be_j)  /  (the same at x = 0),
    gamma_j(s) = za_j + s (zp_j - za_j) + kap_j s (1 - s) + mu_j s^2 (1 - s),
    rho_j(s)   = s^{al_j-1} (1 - s)^{be_j-1} (e0_j + e1_j s + ... + ed_j s^d).

Kinds (KINDS): arc3, one arc with mu = 0 and d = 3 (an arc density of degree 3); cubic, one arc with mu free and d = 1
(a cubic arc); arc2, two arcs with mu = 0 and d = 1; cubic3, one arc with mu free and d = 3 (the cubic arc with the
density of degree 3, since cubic misses the fit bar of 1e-5).  #214's arc family (arc_family.py) is one arc with
mu = 0 and d = 1.  fit_rich.py fits each kind at w = 1.09, 1.10 and 1.11 separately (rich_fit_<kind>.json), and every parameter
here is the quadratic in w through its three node values, so the family equals the per-node fit at each node.
The coefficients are the arcs' moments,
    c_n = n! sigma_n = sum_j sum_k [s^k] gamma_j(s)^n  sum_m e_{j,m} (al_j)_{k+m} / (al_j + be_j)_{k+m},
normalized to c_0 = 1.  The coefficients of gamma^n cancel, so they are summed at 60 digits plus n_max log10 of the
sum of |[s^k] gamma_j|; `check` recomputes them 40 digits higher and compares.  When every Re al_j and Re be_j is
positive, `check` also compares the series with tanh-sinh quadrature of the integrals.
Planting (Family) is #214's shift in w: S_p(x; w) = S(x; w - (w_p - w_nat)), where Im x1(w_nat) = 0.

    python3 rich_family.py check --kind arc3 --data DIR [--mutate=wrong_node]
    (DIR holds I82-win2's sigF_*.json)

prints the family's max over n = 1..22 of |log(sigma_family/sigma_data)| at each node, its exact zero x1 at the nodes
and w_nat, and the precision and quadrature checks, and exits 0 when the fit is within FIT_BAR (1e-5) at every node,
1 otherwise.  --mutate=wrong_node compares the family at each node with the data of the next node (1.09 with 1.10,
1.10 with 1.11, 1.11 with 1.09); that control must exit 1.
"""
import json
import math
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import arc_family  # noqa: E402

KINDS = {"arc3": {"arcs": [(2, 3)]}, "cubic": {"arcs": [(3, 1)]}, "arc2": {"arcs": [(2, 1), (2, 1)]},
         "cubic3": {"arcs": [(3, 3)]}}
WS = ["1.09", "1.10", "1.11"]
FIT_BAR = 1e-5
NSER = arc_family.NSER


def nonlinear_names(gdeg):
    return ["za", "zp", "kap", "mu", "al", "be"] if gdeg == 3 else ["za", "zp", "kap", "al", "be"]


def fit_path(kind):
    return os.path.join(HERE, f"rich_fit_{kind}.json")


def gamma_poly(p, gdeg):
    """[s^k] gamma(s), k = 0..gdeg"""
    za, zp, kap = p["za"], p["zp"], p["kap"]
    if gdeg == 3:
        mu = p["mu"]
        return [za, zp - za + kap, -kap + mu, -mu]
    return [za, zp - za + kap, -kap]


class RichBase(arc_family.ArcBase):
    """The fitted family, unplanted.  S, x1 and w_nat are ArcBase's, on these coefficients."""

    def __init__(self, kind, fit=None):
        self.kind = kind
        self.fit = fit or json.load(open(fit_path(kind)))
        assert self.fit["kind"] == kind, (self.fit["kind"], kind)
        self.arcs = KINDS[kind]["arcs"]
        self._cache = {}

    def params(self, w):
        """per arc: the nonlinear parameters by name and the density coefficients 'e', each quadratic in w"""
        t = (mp.mpf(w) - mp.mpf("1.10")) / mp.mpf("0.01")
        nodes = [self.fit["nodes"][v]["arcs"] for v in WS]

        def quad(vals):
            m, z, p = [mp.mpc(*v) for v in vals]
            return z + t * (p - m) / 2 + t * t * (p - 2 * z + m) / 2
        out = []
        for j, (gdeg, d) in enumerate(self.arcs):
            a = {k: quad([nd[j][k] for nd in nodes]) for k in nonlinear_names(gdeg)}
            a["e"] = [quad([nd[j]["e"][m] for nd in nodes]) for m in range(d + 1)]
            out.append(a)
        return out

    def work_dps(self, w, nmax=NSER):
        """digits for the moment sums: 60 plus the cancellation in the coefficients of gamma^nmax"""
        with mp.workdps(30):
            big = max(sum(abs(g) for g in gamma_poly(a, gdeg)) for a, (gdeg, _) in zip(self.params(w), self.arcs))
        return 60 + int(math.ceil(nmax * max(0.0, float(mp.log10(big)))))

    def coeffs(self, w, nmax=NSER, extra=0):
        """c_0..c_nmax (c_0 = 1)"""
        key = (mp.nstr(mp.mpf(w), 40), nmax, extra)
        if key in self._cache:
            return self._cache[key]
        dps = self.work_dps(w, nmax) + extra
        with mp.workdps(dps):
            c = [mp.mpc(0)] * (nmax + 1)
            for a, (gdeg, d) in zip(self.params(w), self.arcs):
                g = gamma_poly(a, gdeg)
                al, be, e = a["al"], a["be"], a["e"]
                K = gdeg * nmax + d + 1
                pr = [mp.mpc(1)]
                for k in range(1, K):
                    pr.append(pr[-1] * (al + k - 1) / (al + be + k - 1))
                # mom[k] = sum_m e_m (al)_{k+m}/(al+be)_{k+m}, the density's k-th moment
                mom = [mp.fsum(e[m] * pr[k + m] for m in range(d + 1)) for k in range(gdeg * nmax + 1)]
                P = [mp.mpc(1)]
                for n in range(nmax + 1):
                    c[n] += mp.fsum(P[k] * mom[k] for k in range(len(P)))
                    Q = [mp.mpc(0)] * (len(P) + gdeg)
                    for k, v in enumerate(P):
                        for i, gi in enumerate(g):
                            Q[k + i] += v * gi
                    P = Q
            c0 = c[0]
            c = [x / c0 for x in c]
        self._cache[key] = c
        return c

    def check_quad(self, x, w):
        """S(x; w) by tanh-sinh quadrature of the arc integrals, or None when some Re al or Re be is not positive"""
        with mp.workdps(50):
            ps = self.params(w)
            if any(a["al"].real <= 0 or a["be"].real <= 0 for a in ps):
                return None
            num = den = mp.mpc(0)
            for a, (gdeg, d) in zip(ps, self.arcs):
                g = gamma_poly(a, gdeg)
                al, be, e = a["al"], a["be"], a["e"]

                def rho(s, al=al, be=be, e=e, d=d):
                    return s ** (al - 1) * (1 - s) ** (be - 1) * mp.fsum(e[m] * s ** m for m in range(d + 1))

                def gam(s, g=g):
                    return mp.fsum(gi * s ** i for i, gi in enumerate(g))
                nb = mp.beta(al, be)
                pts = [0, mp.mpf(1) / 4, mp.mpf(1) / 2, mp.mpf(3) / 4, 1]
                num += mp.quad(lambda s: mp.exp(mp.mpc(x) * gam(s)) * rho(s), pts) / nb
                den += mp.quad(rho, pts) / nb
            return num / den


class Family(arc_family.Family):
    """RichBase shifted in w so that Im x1 = 0 at w = wp.  Same interface as arc_family.Family."""

    def __init__(self, wp, kind, fit=None):
        self.base = RichBase(kind, fit)
        self.wp = mp.mpf(wp)
        self.wnat = self.base.w_nat()
        self.shift = self.wp - self.wnat
        self.da = self.shift


def load_data_sigma(D, w):
    import lapl
    return lapl.load_sigma(os.path.join(D, f"sigF_w{w}_K45_J1500_p1280.json"))[0]


def fit_error(sm, sd):
    return max(abs(mp.log(sm[n] / sd[n])) for n in range(1, 23))


def check(kind, D, mutate=None):
    mp.mp.dps = 50
    b = RichBase(kind)
    ok = True
    for i, w in enumerate(WS):
        wd = WS[(i + 1) % 3] if mutate == "wrong_node" else w
        sd = load_data_sigma(D, wd)
        sm = b.sigma(mp.mpf(w))
        lr = fit_error(sm, sd)
        ok &= lr <= FIT_BAR
        print(f"w {w}: max |log(sigma_family/sigma_data at {wd})|, n = 1..22: {mp.nstr(lr, 3)}"
              f"{' (MUTATED: data of the next node)' if wd != w else ''}; within {FIT_BAR:g}: {lr <= FIT_BAR}",
              flush=True)
    if mutate:
        print(f"mutation {mutate}: fit check {'passes (the mutation did not fire)' if ok else 'fails (fired)'}")
        return 0 if ok else 1
    for w in WS:
        x = b.x1(mp.mpf(w))
        print(f"w {w}: x1 {mp.nstr(x, 15)} (last series term / largest {mp.nstr(b.last_rel, 3)}); "
              f"moment digits {b.work_dps(mp.mpf(w))}", flush=True)
    # precision: the moments 40 digits higher
    with mp.workdps(60):
        lo, hi = b.coeffs(mp.mpf("1.10")), b.coeffs(mp.mpf("1.10"), extra=40)
        prec = max(abs(lo[n] - hi[n]) / abs(hi[n]) for n in range(len(hi)))
    print(f"precision: max over n <= {NSER} of |c_n - c_n(40 more digits)|/|c_n| at 1.10: {mp.nstr(prec, 3)}")
    xq = mp.mpc("13.47", "-0.01")
    q, s = b.check_quad(xq, mp.mpf("1.10")), b.S(xq, mp.mpf("1.10"))
    if q is None:
        print("quadrature: skipped, some Re al or Re be is not positive (the moments are the continuation)")
    else:
        print(f"S(13.47 - 0.01i; 1.10): series {mp.nstr(s, 20)}, quadrature {mp.nstr(q, 20)}, rel diff "
              f"{mp.nstr(abs(q - s) / abs(s), 3)}")
    wn = b.w_nat()
    print(f"w_nat (Im x1 = 0) {mp.nstr(wn, 15)}, x1(w_nat) {mp.nstr(b.x1(wn), 15)}")
    # information: between the nodes, against the quadratic in w through the data's three sigma_n
    sds = [load_data_sigma(D, w) for w in WS]
    for wm in ["1.095", "1.105"]:
        t = (mp.mpf(wm) - mp.mpf("1.10")) / mp.mpf("0.01")
        si = [sds[1][n] + t * (sds[2][n] - sds[0][n]) / 2 + t * t * (sds[2][n] - 2 * sds[1][n] + sds[0][n]) / 2
              for n in range(23)]
        print(f"w {wm} (information): max |log(sigma_family/quadratic through the data)|, n = 1..22: "
              f"{mp.nstr(fit_error(b.sigma(mp.mpf(wm)), si), 3)}")
    for wp in ["1.095"]:
        f = Family(wp, kind)
        for w in WS:
            sm = f.sigma(mp.mpf(w))
            print(f"planted w_p {wp} (shift {mp.nstr(f.shift, 6)}): x1({w}) {mp.nstr(f.x1(mp.mpf(w)), 12)}; "
                  f"max |log(sigma_planted/sigma_data)| {mp.nstr(fit_error(sm, sds[WS.index(w)]), 3)}", flush=True)
    print(f"fit check: {'pass' if ok else 'FAIL'} (bar {FIT_BAR:g} at every node)")
    return 0 if ok else 1


if __name__ == "__main__":
    argv = sys.argv[1:]
    opt = {}
    for a in argv[1:]:
        if a.startswith("--mutate="):
            opt["mutate"] = a.split("=", 1)[1]
    i = 1
    while i < len(argv):
        if argv[i] in ("--kind", "--data"):
            opt[argv[i][2:]] = argv[i + 1]
            i += 2
        else:
            i += 1
    if argv[0] != "check":
        raise SystemExit(f"unknown mode {argv[0]}")
    if opt.get("mutate") not in (None, "wrong_node"):
        raise SystemExit(f"unknown mutation {opt['mutate']}")
    sys.exit(check(opt["kind"], opt["data"], opt.get("mutate")))
