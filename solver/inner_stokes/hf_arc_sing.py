#!/usr/bin/env python3
"""Where does the inner solution's arc run into a singularity? (#1326) The trajectory alone (no derivative columns)
along third_zero.py's path at M = 3, with the nearest singularity of the solution estimated at each step from the
last Taylor coefficients of the state (leg parameter t): c_k / c_{k+1} -> t_s, c_k ~ k^(p-1) t_s^-k, so the singularity
sits at xi(t + t_s) and has a pole of order p (p is the fit's, not a proof). Not a certificate.

    python3 hf_arc_sing.py trace --from=rec.json --A=a --w=w [--p=A,w,B3,C3] [--rho=0.12] [--prec=128] [--num_tol=1e-22]
                              [--num_n=20] [--arg=2.5 (units of pi/8)] [--r0=] [--out=f.csv]
                              [--cpu_limit=s] [--every=n] [--cols=1] [--num_rate=2]
        the start harmonics are --p (A, w, B3, C3) or --from's tuned record moved to (A, w) as m7_wind.py tune does.
        --cols=1 also carries the derivative columns and the step rule of the real runs (m7_wind.py tune), and
        adds the binding rule (traj, rate or colJ), A0 (the linearization's row-sum norm), h_rate, h_col, Wmax.
        one CSV row per --every-th step: leg, t, h, |xi|, arg xi, the singularity's xi_s (re, im), its distance to the
        path point in units of h, the pole order p, the fit's spread, and the largest |D|.
"""
import csv
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PROOF = os.path.normpath(os.path.join(HERE, "..", "proof"))
sys.path.insert(0, PROOF)
import m7_wind as W  # noqa: E402
import third_zero as T  # noqa: E402


def sing_est(Ys, N, nd):
    """(t_s, p, spread) from the ratios of the last coefficients of the state component with the largest |c_N|"""
    best = None
    for Y in Ys[:nd]:
        c = Y.coeffs()
        if len(c) <= N:
            continue
        m = float(abs(c[N]).mid())
        if best is None or m > best[0]:
            best = (m, c)
    if best is None or best[0] == 0:
        return None
    c = best[1]
    ks = list(range(N - 6, N))
    r = [complex(c[k] / c[k + 1]) for k in ks]
    # log r_k = log t_s + (p - 1) log(k / (k + 1)): p from the real parts, then t_s
    xs = [math.log(k / (k + 1)) for k in ks]
    ys = [math.log(abs(z)) for z in r]
    n = len(ks)
    mx, my = sum(xs) / n, sum(ys) / n
    sl = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    p = sl + 1
    ts = [z / math.exp(sl * x) for z, x in zip(r, xs)]
    mean = sum(ts) / n
    spread = max(abs(z - mean) for z in ts) / abs(mean)
    return mean, p, spread


def trace(o):
    import certify_M_lohner as CL
    import certify_M_sys as CS
    from flint import acb, arb, ctx, acb_mat
    MZ, CM, path = W.setup(o)
    CM.NUM_N = int(o.get("num_n", 20))
    M = MZ.M
    A, w = str(o["A"]), str(o["w"])
    pstr, src = W.start_from(o, CM, M, A, w)
    if "r0" in o or "arg" in o:
        path = (o.get("r0", path[0]), arb(o.get("arg", "2.5")) * arb.pi() / 8, path[2], path[3])
    ctx.prec = CM.PREC
    s = CS.SysM(M)
    p = CM.exact_p(pstr)
    m = M + 1
    dirs = [[arb(1) if i == k else arb(0) for i in range(m)] for k in range(m)]
    old = os.environ.get("CERTIFY_M_START")
    os.environ["CERTIFY_M_START"] = "placeholder"
    vals, _, _, _ = CM.start_data(M, p, dirs)
    if old is None:
        del os.environ["CERTIFY_M_START"]
    else:
        os.environ["CERTIFY_M_START"] = old
    ctx.prec = CM.PREC
    N, tol = CM.NUM_N, CM.NUM_TOL
    y = [acb(v.mid()) for v in vals] + [acb((CS.W0() * p[1]).mid())]
    nd = s.nd
    limit = float(o.get("cpu_limit", 1e9))
    every = int(o.get("every", 50))
    rows, t00 = [], time.process_time()
    fh = open(o["out"], "w", newline="") if "out" in o else None
    wr = csv.writer(fh) if fh else None
    hdr = ["leg", "t", "h", "xi_re", "xi_im", "xs_re", "xs_im", "dist_over_h", "pole_p", "spread", "Dmax", "steps"]
    hdr += ["why", "A0", "h_rate", "h_col", "Wmax"] if "cols" in o else []
    if wr:
        wr.writerow(hdr)
    stop = None
    Wc = None
    if "cols" in o:
        from flint import acb_mat
        old = os.environ.get("CERTIFY_M_START")
        os.environ["CERTIFY_M_START"] = "placeholder"
        _, cols_, _, _ = CM.start_data(M, p, dirs)
        if old is None:
            del os.environ["CERTIFY_M_START"]
        else:
            os.environ["CERTIFY_M_START"] = old
        ctx.prec = CM.PREC
        W0 = CS.W0()
        cols = [list(cols_[k]) + [acb(W0 if k == 1 else 0)] for k in range(m)]
        Wc = acb_mat([[acb(cols[j][i].mid()) for j in range(m)] for i in range(s.n)])
    for leg in CS.legs_for(path):
        t, ns = 0.0, 0
        while t < 1.0:
            Ys, ctxs = CL.taylor_Y(s, leg, acb(t), y, N)
            cs = [Y.coeffs() for Y in Ys[:nd]]

            def cmax(k):
                return max(float(abs(c[k]).mid()) if k < len(c) else 0.0 for c in cs) + 1e-300
            ymax = max(1.0, max(float(abs(c[0]).mid()) for c in cs))
            h = min(math.exp(math.log(tol * ymax / cmax(N)) / N), math.exp(math.log(tol * ymax / cmax(N - 1)) / (N - 1)),
                    1.0 - t)
            g40 = 2.0 ** -40
            h = min(max(int(h / g40), 1) * g40, 1.0 - t)
            why = "traj"
            if Wc is not None:
                Vk, A0 = CL.taylor_V_cols(s, ctxs, N, Wc, with_A0=True)
                hr = CL.NUM_RATE / A0
                hc, jc = 1e9, None
                for j in range(Wc.ncols()):
                    wj = max(float(abs(Wc[i, j]).mid()) for i in range(s.n)) + 1e-300
                    for k in (N - 1, N):
                        ck = max(float(abs(Vk[k][i, j]).mid()) for i in range(s.n)) / wj + 1e-300
                        hk = math.exp(math.log(tol / ck) / k)
                        if hk < hc:
                            hc, jc = hk, j
                h0 = h
                h = min(h, hr, hc)
                why = "traj" if h == h0 else "rate" if h == hr else f"col{jc}"
                h = min(max(int(h / g40), 1) * g40, 1.0 - t)
                diag = (A0, hr, hc)
            if ns % every == 0 or t + h >= 1.0:
                est = sing_est(Ys, N, nd)
                x0 = leg.xi(acb(t))
                row = [leg.kind, t, h, float(x0.real.mid()), float(x0.imag.mid())]
                if est:
                    ts, pp, sp = est
                    # xi at t + t_s (complex t): the leg's analytic formula
                    xs = leg.xi(acb(t) + acb(ts.real, ts.imag))
                    row += [float(xs.real.mid()), float(xs.imag.mid()), abs(ts) / h, pp, sp]
                else:
                    row += [None] * 5
                row += [max(float(abs(c[0]).mid()) for c in cs[:s.no]), ns]
                if Wc is not None:
                    wmax = max(float(abs(Wc[i, j]).mid()) for i in range(s.n) for j in range(Wc.ncols()))
                    row += [why, diag[0], diag[1], diag[2], wmax]
                if wr:
                    wr.writerow(row)
                    fh.flush()
                else:
                    print(row)
            if time.process_time() - t00 > limit:
                stop = (leg.kind, t, h, ns)
                break
            if Wc is not None:
                Wn = Vk[N]
                for k in range(N - 1, -1, -1):
                    Wn = Wn * acb(h) + Vk[k]
                Wc = acb_mat([[acb(Wn[i, j].mid()) for j in range(Wc.ncols())] for i in range(s.n)])
            y = [acb(CL.VI.evalpoly(Ys[i], acb(h), N).mid()) for i in range(nd)] + y[nd:]
            t += h
            ns += 1
        if stop:
            break
    print("stopped" if stop else "done", stop, f"{time.process_time() - t00:.0f} s CPU", flush=True)
    return 0


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    o = T.opts(sys.argv[2:]) if hasattr(T, "opts") else W.opts_of(sys.argv[2:])
    if cmd == "trace":
        return trace(o)
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
