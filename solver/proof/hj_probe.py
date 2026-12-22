#!/usr/bin/env python3
"""(H-J) below ln n0 = 73.89 (#366; proof/HJ_scope.md): numerical probe.  Numerical evidence, not a certificate.

Lemma J (proof/B_chain.md section 14, solver/proof/b8m_lcj.py) needs, on the Stokes segment (1, x*], x* = (n u*)^(1/2),
u* = 0.0081 (--ustar=U for another), the class K_h of Lemma LC (b8m_lc.py) in the bands L, Na, Nb, F. The arc-mode record of Lemma LC at ln n0
from 45 stops at |x| = n^0.3, and x*/n^0.3 = u*^(1/2) n^0.2. Subcommands:

  segment            the segment's geometry at ln n = 45, 50, 73.89 (analytic)
  route2 L0          Route 2 of HJ_scope.md: the b8m_lc.py closure (--lip) and b8m_lcj.py with the outer radius held at
                     Z_B (--kappa1=0.6/73.89, so R_out(n0)^2/n0 = 0.6/(cos(0.3) 73.89), Lemma D' of B_chain.md
                     section 1) instead of kappa1 = 0.6; --zb=Z sets Z_B = Z.
                     Writes ROUTE2_DIR/route2_L<L0>.log, _lip.json, _lcj.json, _lcj.out
  series L0          quantities Lemma J reads that come from the formal series alone, at x*, evaluated by mpmath from
                     b8m_formal's series with no bound algebra: ||Lambda^-1(x*)||, |Phi^-(x*)|, sup||H'|| ; and the
                     remainder proxy R_K' = Z^K' - Z^K along the segment against h w of a record
  b5                 B5(1)'s state bound on the segment: W = Z_out^K' - Z_in in B5's variables against x_j m_j / n
  monotone           the signs that make b8m_lc.py's n-evaluations (kernel_lc, d0) monotone in n: coefficients c >= 0 and
                     n^-j with j >= 0 in Neta, det-1, Gamma, and j >= K + 1 in rho4 (HJ_scope.md 3.6); --mutate=jneg
                     lowers every j by 2 and must fail
  check              the planted case and the controls (exit 0 only if every check passes and every mutation is caught)

    python3 hj_probe.py check [--mutate=NAME]
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import la  # noqa: E402
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate", "")
USTAR_S = OPTS.get("ustar", "0.0081")      # u*: 0.00850084 for the flow chain of B_chain.md section 16
USTAR = float(USTAR_S)
ZB_L0 = "73.89"          # the certified run: kappa1 = 0.6 at ln n0 = 73.89, so Z_B = 0.6 / (cos(0.3) 73.89) = 0.0085


def segment(L):
    import math
    from flint import arb
    n03 = float(la.exp(arb(0.3 * L)))
    xs = math.sqrt(USTAR) * float(la.exp(arb(L / 2)))
    return dict(L=L, n03=n03, xstar=xs, ratio=xs / n03)


def cmd_segment():
    print("ln n    n^0.3        x*           x*/n^0.3")
    for L in (45, 50, 73.89):
        s = segment(L)
        print(f"{L:<7} {s['n03']:.3e}   {s['xstar']:.3e}   {s['ratio']:.3e}")


def cmd_route2():
    L0 = ARGS[1]
    out = os.path.expanduser(OPTS.get("dir", "~/out366j"))
    tag = f"route2_L{L0}" + (f"_zb{OPTS['zb']}" if "zb" in OPTS else "")
    log, lip = os.path.join(out, tag + ".log"), os.path.join(out, tag + "_lip.json")
    # the outer radius: the option of b8m_lc.py and b8m_lcj.py (kappa_1 = 0.6 L0/73.89, or Z_B = --zb)
    rad = f"--zb={OPTS['zb']}" if "zb" in OPTS else f"--kappa1=0.6/{ZB_L0}"
    sys.argv = ["b8m_lc.py", "4", L0, "--rA=2e-6", "--rW=2e-6", f"--log={log}", f"--lipout={lip}", rad] + \
        (["--lip"] if "nolip" not in OPTS else [])
    import b8m_lc as LC
    rc = 0 if "jonly" in OPTS else LC.main()
    print(f"b8m_lc closure exit {rc}", flush=True)
    if rc != 0 or "noj" in OPTS:
        return rc
    sys.argv = ["b8m_lcj.py", f"--log={log}", f"--L0={L0}", rad, f"--ustar={USTAR_S}",
                f"--json={os.path.join(out, tag + ('_jmut_' + OPTS['jmut'] if 'jmut' in OPTS else '') + '_lcj.json')}"] + \
        ([f"--mutate={OPTS['jmut']}"] if "jmut" in OPTS else [])
    import b8m_lcj as J
    rc = J.main()
    print(f"b8m_lcj exit {rc}")
    return rc


# ---------------------------------------------------------------------------------------------------------------
# series-state quantities (mpmath over b8m_formal's series; no bound algebra)
def _series_setup(K):
    import mpmath as mp
    from flint import ctx
    import b8m_formal as FM
    mp.mp.dps = 80
    ctx.prec = 400
    F, om = FM.params()
    fs = FM.formal(K, F, om, mutate="coef" if MUT == "coef" else "")
    to_mp = lambda z: mp.mpc(mp.mpf(z.real.mid().str(100, radius=False)), mp.mpf(z.imag.mid().str(100, radius=False)))
    co = {c: {k: {m: [to_mp(z) for z in fs[c][k][m].coeffs()] for m in (fs["O"] if c in ("V", "S", "Dl") else fs["E"])}
              for k in range(len(fs[c]))} for c in ("V", "S", "Dl", "be", "c")}
    return dict(co=co, w=to_mp(om), O=fs["O"], E=fs["E"], K=K)


def sev(st, comp, m, x, n, order=None, der=False):
    """series value (or d/dx) of component comp, harmonic m, truncated at 1/n^order"""
    import mpmath as mp
    tot = mp.mpc(0)
    top = st["K"] if order is None else order
    for k in range(top + 1):
        cs = st["co"][comp][k][m]
        v = sum(j * cs[j] * x ** (j - 1) for j in range(1, len(cs))) if der else sum(cs[j] * x ** j for j in range(len(cs)))
        tot += v / mp.mpf(n) ** k
    return tot


def state(st, x, n, order=None):
    O, E = st["O"], st["E"]
    g = lambda c, ms, d=False: {m: sev(st, c, m, x, n, order, d) for m in ms}
    return dict(V=g("V", O), S=g("S", O), Dl=g("Dl", O), be=g("be", E), c=g("c", E), dS=g("S", O, True),
                dV=g("V", O, True), dbe=g("be", E, True), dc=g("c", E, True))


def _l1v(v):
    return sum(abs(z) for z in v.values()) if isinstance(v, dict) else sum(abs(v[i]) for i in range(len(v)))


def _l1m(M):
    return max(sum(abs(M[i, j]) for i in range(M.rows)) for j in range(M.cols))


def lemmaJ_data(st, x, n):
    """||Lambda^-1(x)|| = ||(A^K)^-1 D^K||, |Phi^-(x)| = |C^-1 (Om S + x S' + [x c' P])| and
    hH(x) = ||eta|| / ((n - 1)(1 - ||Gamma||)), eta = A^K - (n - 1)(I - Gamma), Gamma = (C^2 - I)/(x^2 - 1),
    for the series Z^K at (x, n); norms are the induced l1 norm of the harmonic vectors"""
    import mpmath as mp
    import b8m_model as BM
    O, E = st["O"], st["E"]
    s = state(st, x, n)
    w = st["w"]
    Cm = BM.mult_matrix(s["c"], O)
    cb = BM.proj(s["c"], s["be"], E)
    Bb = BM.mult_matrix(cb, O)
    Om = mp.diag([1j * m * w for m in O])
    I = mp.eye(len(O))
    Ci = Cm ** -1
    B = I - Bb * Ci + Cm * Om * Ci
    A = (n - 1) * Cm * Cm + Cm * Bb - x ** 2 * Om - x ** 2 * B
    D = x ** 2 * I - Cm * Cm
    Linv = _l1m((A ** -1) * D)
    Gam = (Cm * Cm - I) / (x ** 2 - 1)
    eta = A - (n - 1) * (I - Gam)
    hH = _l1m(eta) / ((n - 1) * (1 - _l1m(Gam)))
    Sv, Vv = BM.vec(s["S"], O), BM.vec(s["V"], O)
    Y = Vv + Sv
    P = Ci * Y
    xYp = Om * Sv + x * BM.vec(s["dS"], O)
    xcP = BM.proj(cb, BM.unvec(P, O), O)                  # [x c' P], x c' = [c beta]
    Phi = Ci * (xYp - BM.vec(xcP, O))
    return dict(Linv=float(Linv), Phim=float(_l1v(Phi)), hH=float(hH), x=float(x))


def seg_points(L, npts=9):
    """geometric points on (n^0.3, x*], ending at x*"""
    import mpmath as mp
    n = mp.exp(mp.mpf(L))
    lo, hi = mp.mpf(0.3) * mp.mpf(L), mp.log(mp.sqrt(mp.mpf(USTAR_S) * n))
    return n, [mp.exp(lo + (hi - lo) * i / (npts - 1)) for i in range(1, npts)]


def load_rec(path, L0, outer="full"):
    rec = None
    for line in open(os.path.expanduser(path)):
        r = json.loads(line)
        if r.get("closes") and abs(r["L0"] - float(L0)) < 1e-9 and not r.get("mutate") and r.get("outer", "full") == outer:
            rec = r
    return rec


def membership(st8, L, h, scale=1.0, npts=9):
    """remainder proxy R = Z^8 - Z^4 on the segment against h_F w (K_h on F): rows (x, rho, ratio V, S, b, c)"""
    import mpmath as mp
    n, xs = seg_points(L, npts)
    rows = []
    for x in xs:
        s8, s4 = state(st8, x, n, 8), state(st8, x, n, 4)
        X = 1 + x
        th, rho = x / X, X * X / n
        R = dict(V=_l1v({m: s8["V"][m] - s4["V"][m] for m in s8["V"]}), S=_l1v({m: s8["S"][m] - s4["S"][m] for m in s8["S"]}),
                 b=_l1v({m: s8["be"][m] - s4["be"][m] for m in s8["be"]}), c=_l1v({m: s8["c"][m] - s4["c"][m] for m in s8["c"]}))
        wt = dict(V=rho ** 5, S=th * rho ** 5, b=th * rho ** 5, c=rho ** 5)
        rows.append((float(x), float(rho), {j: float(scale * R[j] / (h[f"{j}.F"] * wt[j])) for j in "VSbc"}))
    return rows


def b5vars(st, x, n):
    """B5's variables (P, Phi, C, theta) per harmonic from the series state at (x, n): P = C^-1 Y,
    Phi = C^-1 (x Y' - [x c' P]), C = c, vartheta = beta / ((1 - eps) z) - [P P]/2, z = x^2/n"""
    import mpmath as mp
    import b8m_model as BM
    O, E = st["O"], st["E"]
    s = state(st, x, n)
    Cm = BM.mult_matrix(s["c"], O)
    Ci = Cm ** -1
    Y = BM.vec(s["V"], O) + BM.vec(s["S"], O)
    Pv = Ci * Y
    Om = mp.diag([1j * m * st["w"] for m in O])
    cb = BM.proj(s["c"], s["be"], E)
    Phi = Ci * (Om * BM.vec(s["S"], O) + x * BM.vec(s["dS"], O) - BM.vec(BM.proj(cb, BM.unvec(Pv, O), O), O))
    z = x * x / n
    P = BM.unvec(Pv, O)
    PP = BM.proj(P, P, E)
    th = {k: s["be"][k] / ((1 - 1 / mp.mpf(n)) * z) - PP[k] / 2 for k in E}
    return dict(P=P, Phi=BM.unvec(Phi, O), C=s["c"], th=th, z=z)


def b5_slack(st8, L, xb5, npts=9):
    """|W_j| / (x_j m_j / n) along the segment, W = B5vars(outer, n) - B5vars(same z, n -> 1e45) (the eps -> 0 limit
    is the inner series); xb5 = B5(1)'s super-solution (P, Phi, C, theta), m_Phi = |z|, the others 1"""
    import mpmath as mp
    n, xs = seg_points(L, npts)
    nb = mp.mpf(10) ** 45
    rows = []
    for x in xs:
        z = x * x / n
        o, i = b5vars(st8, x, n), b5vars(st8, mp.sqrt(nb * z), nb)
        W = {j: max(abs(o[j][m] - i[j][m]) for m in o[j]) for j in ("P", "Phi", "C", "th")}
        rat = {j: float(W[j] * n / (xb5[j] * (z if j == "Phi" else 1))) for j in W}
        rows.append((float(x), float(z), {j: float(W[j]) for j in W}, rat))
    return rows


CERT = dict(Linv=9.533e-3, Phim=2.000, hH=0.1080)       # b8m_lcj.log, ln n0 = 73.89 (b8m_lcj.json holds the digits)
B5X = dict(P=169.9, Phi=3.98e4, C=8.24, th=15.5)        # B5_inner.md 5.2: super-solution for the leading (H8) data
LEAD = dict(Phi=76.560, C=3.2313, th=6.4625)            # B8_constants.md 8.2 (T): eps z, eps, eps coefficients of W
ROUTE2_DIR = os.path.expanduser(OPTS.get("dir", "~/out366j"))


def _cert():
    try:
        j = json.load(open(os.path.join(HERE, "b8m_lcj.json")))
        return dict(Linv=j["Linv"], Phim=j["Phim"], hH=j["hH"])
    except OSError:
        return dict(CERT)


def cmd_report():
    import mpmath as mp
    st4, st8 = _series_setup(4), _series_setup(8)
    cert = _cert()
    print("certified at 73.89 (b8m_lcj.json): " + ", ".join(f"{k} {v:.4g}" for k, v in cert.items()))
    for L in (45, 50, 73.89):
        s = segment(L)
        n = mp.exp(mp.mpf(L))
        print(f"\nln n = {L}: n^0.3 = {s['n03']:.3e}, x* = {s['xstar']:.3e}, x*/n^0.3 = {s['ratio']:.3e}")
        d = lemmaJ_data(st4, mp.sqrt(mp.mpf(USTAR_S) * n), n)
        print("  series state at x* (K = 4): " + ", ".join(f"{k} {d[k]:.4g} ({d[k] / cert[k]:.2f} of cert)" for k in cert))
        recs = {"full 73.89 (certified)": load_rec(os.path.join(HERE, "b8m_lc_K4.log"), 73.89)}
        p = os.path.join(ROUTE2_DIR, f"route2_L{L}.log")
        if os.path.exists(p):
            recs[f"route 2 at {L}"] = load_rec(p, L)
        for nm, r in recs.items():
            if r is None:
                print(f"  K_h from {nm}: no closing record")
                continue
            rows = membership(st8, L, r["hyp"])
            mx = {j: max(rw[2][j] for rw in rows) for j in "VSbc"}
            print(f"  |R_K'=8 - R_K=4| / (h_F w) over (n^0.3, x*], K_h of {nm}: max " +
                  ", ".join(f"{j} {mx[j]:.3g}" for j in mx))
        rows = b5_slack(st8, L, B5X)
        mx = {j: max(rw[3][j] for rw in rows) for j in B5X}
        print("  |W_j| / (x_j m_j / n) over the segment (B5(1)): max " + ", ".join(f"{j} {mx[j]:.3g}" for j in mx))


def cmd_monotone():
    """the coefficient dictionaries b8m_lc.py evaluates at n0 as sum c n0^-j m^..: each term must not grow with n"""
    import b8m_atoms as AT
    D, _ = AT.atoms(4, "2e-6", "2e-6")
    shift = 2 if MUT == "jneg" else 0
    need = dict(Neta=0, **{"det-1": 0, "Gamma": 0, "rho4": 4 + 1})       # lowest allowed j (K = 4: rho4 is O(n^-(K+1)))
    bad = []
    for nm, jmin in need.items():
        cf = D[nm]["coef"]
        for (j, m), c in cf.items():
            if j - shift < jmin or not c.lower() >= 0:
                bad.append((nm, j - shift, m))
        print(f"{'ok  ' if not any(b[0] == nm for b in bad) else 'FAIL'} {nm}: {len(cf)} terms, j in "
              f"[{min(j for j, _ in cf) - shift}, {max(j for j, _ in cf) - shift}] (need >= {jmin}), min c {float(min(c.lower() for c in cf.values())):.4g}")
    print("exit 1" if bad else "exit 0")
    return 1 if bad else 0


def cmd_check():
    import mpmath as mp
    bad = []

    def chk(name, ok, detail):
        print(f"{'ok  ' if ok else 'FAIL'} {name}: {detail}")
        if not ok:
            bad.append(name)
    st4, st8 = _series_setup(4), _series_setup(8)
    cert = _cert()
    # C0: u* is inside the pinned domain
    ustar = 0.0090 if MUT == "ustar" else USTAR
    zb = 0.6 / (float(mp.cos(0.3)) * float(ZB_L0))
    chk("C0 u* <= Z_B", ustar <= zb, f"u* {ustar}, Z_B {zb:.5f}")
    # C1 (planted: the certified answer): the series-state values at x* are below the certificate's bounds, and not
    # vacuously (the certificate is within a factor 2 for Linv and hH)
    L = 73.89
    n = mp.exp(mp.mpf(L))
    d = lemmaJ_data(st4, mp.sqrt(mp.mpf(USTAR_S) * n), n)
    if MUT == "scale":
        d["Linv"] *= 100
    for k in cert:
        chk(f"C1 {k} at 73.89 below the certified value", d[k] <= cert[k] and (k == "Phim" or d[k] >= cert[k] / 2),
            f"{d[k]:.4g} vs {cert[k]:.4g}")
    # C1b: the same at 45 (fixed z: n-independent up to eps)
    n45 = mp.exp(mp.mpf(45))
    d45 = lemmaJ_data(st4, mp.sqrt(mp.mpf(USTAR_S) * n45), n45)
    chk("C1b series data at 45 equal those at 73.89 to 1e-9", all(abs(d45[k] - d[k]) <= 1e-9 * abs(d[k]) for k in cert),
        ", ".join(f"{k} {d45[k]:.6g}" for k in cert))
    # C2: the series solves the model: the residual of b8m_formal's check falls like n^-(K+1) (n^-K for diff + b)
    import b8m_formal as FM
    sl = FM.check_model_residual(8, xs=("0.6+0.3j",), ns=(1e3, 1e4, 1e5), mutate="coef" if MUT == "coef" else "")
    chk("C2 model residual exponents", all(abs(a - b) < 0.5 for a, b in sl), ", ".join(f"{a:.2f} (expect {b})" for a, b in sl))
    # C3 (planted: B8_constants.md 8.2): the leading W of B5's variables at the smallest segment point
    n8, xs = seg_points(L, 9)
    x = xs[0]
    z = x * x / n8
    o, i = b5vars(st8, x, n8), b5vars(st8, mp.sqrt(mp.mpf(10) ** 45 * z), mp.mpf(10) ** 45)
    W = {j: max(abs(o[j][m] - i[j][m]) for m in o[j]) for j in ("Phi", "C", "th")}
    eps = 1 / n8
    got = dict(Phi=W["Phi"] / (eps * z), C=W["C"] / eps, th=W["th"] / eps)
    chk("C3 leading W: |phi1| 76.560, [F^2] 3.2313, 2[F^2] 6.4625 (0.01%)",
        all(abs(got[j] / LEAD[j] - 1) < 1e-4 for j in LEAD), ", ".join(f"{j} {float(got[j]):.4f}" for j in got))
    # C4: the remainder proxy sits inside K_h of the certified record (every ratio < 1); the planted scale makes it leave
    rec = load_rec(os.path.join(HERE, "b8m_lc_K4.log"), 73.89)
    sc = 1e6 if MUT == "member" else 1.0
    mx = max(max(rw[2].values()) for rw in membership(st8, 73.89, rec["hyp"], scale=sc))
    chk("C4 remainder proxy inside K_h (max ratio < 1)", mx < 1, f"max ratio {mx:.3g}")
    # C4b: the controls are able to fire: scaling the proxy by 1/max leaves K_h exactly at ratio 1
    mx1 = max(max(rw[2].values()) for rw in membership(st8, 73.89, rec["hyp"], scale=1 / mx))
    chk("C4b planted scale 1/max gives ratio 1", abs(mx1 - 1) < 1e-9, f"{mx1:.12f}")
    print("exit 1" if bad else "exit 0")
    return 1 if bad else 0


if __name__ == "__main__":
    cmd = ARGS[0] if ARGS else "check"
    sys.exit({"segment": cmd_segment, "route2": cmd_route2, "report": cmd_report, "check": cmd_check,
                "monotone": cmd_monotone}.get(cmd, lambda: 2)() or 0)
