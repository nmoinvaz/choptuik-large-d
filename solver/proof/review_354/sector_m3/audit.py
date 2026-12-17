"""(P5) term audit and (P5b) group check of the M = 3 lemma S review (#354), in double precision (a test, not a proof).

(P5) For each group g of common.GROUPS and each entry (i <- j), the group's operator at eta = 0 and x^ is applied to
the test function d eta_j = t^{k_j} (norm 1) and evaluated at sample points z of the domain by quadrature: slow rows
along [0, z], lemma S's fast rows along 1/t = 1/z + s e^{-3 i pi / 4}, the old sector lemma's fast rows along the ray
with the diag kernel e^{1/(2t) - 1/(2z)} (t/z)^{(3 + 2 s_mu)/2}. Its weighted size |value| / |z|^{k_i} must not exceed
the group's majorant entry. A dropped or understated group fails where the actual term is larger than its bound.

(P5b) The groups add up to the derivative of the system's right-hand side G (common.forms, which (P0) ties to
inner_np): at points t of the domain, sum_g g(d) / (2 t^a) against a central difference of G along each unit e_j.
"""

import numpy as np

import common as cm

KB = {"p": 0, "v": 0, "c": 1}


def _gl(a, b, n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w


def _panels(edges, n):
    xs, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        x, w = _gl(a, b, n)
        xs.append(x)
        ws.append(w)
    return np.concatenate(xs), np.concatenate(ws)


def coeffs(P, V, C, N):
    mid = lambda x: complex(float(x.real.mid), float(x.imag.mid))     # noqa: E731
    out = {}
    for name, L, space in (("P", P, cm.ODD), ("V", V, cm.ODD), ("C", C, cm.EVEN)):
        out[name] = {h: np.array([mid(L[j][h]) if h in L[j] else 0j for j in range(N)]) for h in space}
    return out


def state_at(co, w, t):
    alg = cm.Num(w)
    ev = lambda c: np.polyval(c[::-1], t)                             # noqa: E731
    st = {"P": {h: ev(c) for h, c in co["P"].items()}, "V": {h: ev(c) for h, c in co["V"].items()},
          "C": {h: ev(c) for h, c in co["C"].items()}}
    st["C1"] = dict(st["C"])
    st["C1"][0] = st["C1"][0] - 1
    cm.derived(alg, st)
    return alg, st


class Nodes:
    """quadrature for one row kind at one sample point z: t nodes and the factor that multiplies the integrand"""

    def __init__(self, kind, z, w=None, mu=None):
        self.kind = kind
        if kind == "slow":
            tau, wt = _gl(0.0, 1.0, 200)
            self.t = z * tau
            self.fac = z * wt
        elif kind == "S":
            e = np.exp(-3j * np.pi / 4)
            s, wt = _panels([0, 5, 12, 25, 50, 100, 200, 400], 64)
            self.t = 1 / (1 / z + s * e)
            self.fac = np.exp(s * e / 2) * e * self.t ** 2 * wt
        elif kind == "ray":
            rate = -np.real(1 / (2 * z))
            W = 80.0 / rate
            x, wt = _panels([0, W / 64, W / 16, W / 4, W / 2, W], 96)
            self.t = z / (1 + x)
            self.base = z * np.exp(x / (2 * z)) * (1 + x) ** (-2.0) * wt
            self.x = x
            self.w = w

    def factor(self, mu):
        if self.kind != "ray":
            return self.fac
        s = 1j * mu * self.w
        return self.base * (1 + self.x) ** (-(3 + 2 * s) / 2)


def audit(P, V, C, N, k, w, Lg, splitting, zs, fast_kind):
    """max ratio actual / majorant per group, over entries and sample points"""
    co = coeffs(P, V, C, N)
    groups = cm.groups_for(splitting)
    worst = {g[0]: 0.0 for g in groups}
    where = {}
    for z in zs:
        nodes = {"slow": Nodes("slow", z), "fast": Nodes(fast_kind, z, w)}
        states = {key: state_at(co, w, nd.t) for key, nd in nodes.items()}
        for j, comp in enumerate(cm.COMPS):
            for name, row, a, fn in groups:
                key = "fast" if row == "v" else "slow"
                alg, st = states[key]
                nd = nodes[key]
                d = cm.unit_d(alg, comp, nd.t ** (k + KB[comp[0]]))
                out = fn(alg, st, d)
                for h, val in out.items():
                    i = cm.IDX[(row, h)]
                    integrand = val / (2 * nd.t ** a)
                    actual = abs(np.sum(integrand * nd.factor(h))) / abs(z) ** (k + KB[row])
                    bound = float(cm.hi(Lg[name][i][j])) if name in Lg else 0.0
                    if actual < 1e-300:
                        continue
                    ratio = actual / bound if bound > 0 else np.inf
                    if ratio > worst[name]:
                        worst[name] = ratio
                        where[name] = (cm.COMPS[i], comp, complex(z))
    return worst, where


def group_check(P, V, C, N, w, ts, eps=1e-6):
    """(P5b): sum of the plain groups against the central difference of G, worst relative difference per row"""
    co = coeffs(P, V, C, N)
    worst = 0.0
    for t in ts:
        tt = np.array([t])
        alg, st = state_at(co, w, tt)

        def G(stv):
            s2 = {kk: dict(v) for kk, v in stv.items() if kk in ("P", "V", "C", "C1")}
            Np, Nv2, Nv1, Nc = cm.forms(alg, s2)
            out = np.zeros(cm.NC, complex)
            for h in cm.ODD:
                out[cm.IDX[("p", h)]] = (Np.get(h, 0) / (2 * tt))[0] if h in Np else 0
                out[cm.IDX[("v", h)]] = ((Nv2.get(h, 0) + tt * Nv1.get(h, 0)) / (2 * tt ** 2))[0]
            for h in cm.EVEN:
                out[cm.IDX[("c", h)]] = (Nc.get(h, 0) / 2)[0] if h in Nc else 0
            return out

        for j, comp in enumerate(cm.COMPS):
            key = {"p": "P", "v": "V", "c": "C"}[comp[0]]
            plus = {kk: dict(v) for kk, v in st.items()}
            minus = {kk: dict(v) for kk, v in st.items()}
            plus[key][comp[1]] = plus[key][comp[1]] + eps
            minus[key][comp[1]] = minus[key][comp[1]] - eps
            if key == "C":
                plus["C1"][comp[1]] = plus["C1"][comp[1]] + eps
                minus["C1"][comp[1]] = minus["C1"][comp[1]] - eps
            fd = (G(plus) - G(minus)) / (2 * eps)
            grp = np.zeros(cm.NC, complex)
            d = cm.unit_d(alg, comp, np.ones(1, complex))
            for name, row, a, fn in cm.groups_for("plain"):
                for h, val in fn(alg, st, d).items():
                    grp[cm.IDX[(row, h)]] += (val / (2 * tt ** a))[0]
            scale = max(np.max(np.abs(fd)), 1e-300)
            worst = max(worst, float(np.max(np.abs(grp - fd)) / scale))
    return worst
