"""
Analytic continuation of the cut formula to complex D, in mpmath.

  Delta_f(D) = sum_k c_k T_k(2 zeta - 1),  zeta = u - sqrt(u - 1) sqrt(u + 1),  u = (2D - 3 - D_s) / (3 - D_s),
  D_s = n_s_exact + 2,

with the principal square roots, so |zeta| < 1 off the cut [D_s, 3]. The coefficients c_k and n_s_exact are read as
decimal strings from hp/data/formula_cut_refit_ns-18.2_K40_exactD.json and D_s is exact in the string, never a float.
D is built from decimal strings of its real and imaginary parts.

usage: python3 formula_cont.py [RE IM ...]       prints Delta_f and dDelta_f/dD at each point
       python3 formula_cont.py --selftest       checks the derivative against mpmath's numerical one and the real
                                                axis against the real-variable formula
"""
import json, os, sys
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
FORMULA = os.path.join(HERE, "..", "..", "hp", "data", "formula_cut_refit_ns-18.2_K40_exactD.json")
DPS = 60   # set under the main guard, so that an import leaves the caller's precision alone


class Formula:
    def __init__(self, path=FORMULA):
        js = json.load(open(path))
        self.c = [mp.mpf(s) for s in js["c"]]
        self.Ds = mp.mpf(js["n_s_exact"]) + 2
        self.Delta_inf = mp.mpf(js["Delta_inf"])

    @staticmethod
    def D(re, im="0"):
        return mp.mpc(mp.mpf(str(re)), mp.mpf(str(im)))

    def _uzeta(self, D):
        u = (2 * D - 3 - self.Ds) / (3 - self.Ds)
        return u, u - mp.sqrt(u - 1) * mp.sqrt(u + 1)

    def value(self, D):
        u, zeta = self._uzeta(D)
        w = 2 * zeta - 1
        # Clenshaw for sum c_k T_k(w)
        b1 = b2 = mp.mpf(0)
        for ck in reversed(self.c[1:]):
            b1, b2 = 2 * w * b1 - b2 + ck, b1
        return w * b1 - b2 + self.c[0]

    def deriv(self, D):
        u, zeta = self._uzeta(D)
        w = 2 * zeta - 1
        dw_dD = 2 * (1 - u / (mp.sqrt(u - 1) * mp.sqrt(u + 1))) * 2 / (3 - self.Ds)
        dF_dw = sum(ck * k * mp.chebyu(k - 1, w) for k, ck in enumerate(self.c) if k > 0)
        return dF_dw * dw_dD


def selftest():
    f = Formula()
    D = f.D("10", "0.5")
    num = mp.diff(f.value, D)
    ana = f.deriv(D)
    print("deriv analytic vs mp.diff at 10+0.5i: rel diff", mp.nstr(abs(ana - num) / abs(ana), 3))
    assert abs(ana - num) < 1e-30 * abs(ana)
    D = f.D("10")
    u = (2 * D - 3 - f.Ds) / (3 - f.Ds)
    zeta = u - mp.sqrt(u * u - 1)
    direct = sum(ck * mp.chebyt(k, 2 * zeta - 1) for k, ck in enumerate(f.c))
    print("real axis vs chebyt sum at D = 10: diff", mp.nstr(abs(direct - f.value(D)), 3))
    assert abs(direct - f.value(D)) < 1e-40
    mp.mp.dps = 60
    print("|zeta| at 10+2i:", mp.nstr(abs(f._uzeta(f.D("10", "2"))[1]), 6))
    print("Delta_f(10) =", mp.nstr(f.value(f.D("10")), 20), " dDelta_f/dD(10) =", mp.nstr(f.deriv(f.D("10")), 20))


if __name__ == "__main__":
    mp.mp.dps = DPS
    if "--selftest" in sys.argv:
        selftest()
    else:
        f = Formula()
        a = sys.argv[1:]
        for re, im in zip(a[0::2], a[1::2]):
            D = f.D(re, im)
            print(re, im, mp.nstr(f.value(D), 25), mp.nstr(f.deriv(D), 25))
