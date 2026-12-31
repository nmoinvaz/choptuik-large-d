#!/usr/bin/env python3
"""l2_line.py: the l = 2 even-class modes of solution 1 as a line in D (#1335, notes/L2_LINE.md).

The shooting program is cone_match.py on cone_match_bg.py's background, with two changes of method. The centre leg's steps are
chosen for the stiffness at large D. The light-cone side is Frobenius' series alone, out to x = 1 - us, with no Runge-Kutta
leg, so both legs meet at xm = 1 - us. us is taken inside the radius to which the background's own cone series holds.

The rate is found as a zero of det M, M the matching matrix, by the secant method. From D about 16 up, M has two more small
singular values at every rate (the top time harmonics, nearly regular at both ends), and cone_match.py's own step, the
smallest of eig(M, -M'), then returns the guess. The column `dip` is sigma_min(M) at rate + 0.01 over sigma_min at the rate:
near 1 there is no signal (in float64 from D about 32 up) and the row is no result.

    l2_line.py shoot --raw=DIR --guess=RE,IM STATE...   the rate on each state in turn, at two settings; the next state's guess
                                                        is extrapolated from the last two. One line per state in DIR/shoot.jsonl
                                                        and the eigenvector in DIR/<D>_<name>.npz. Exit 1 if a row is no result
      --name=NAME       which line is followed (default pair)
      --J=J             harmonics of the mode at the first setting (default 10, and 8 above D 16)
      --mutate=coupling  drop kappa d(delta phi) d phi0 from the equations other than the field.s (a control: the rate must move)

A STATE is an npz with zh and meta (M, nodes, D), as hp/data/states and the lift1231 states. Float64 only; no 80-bit longdouble."""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cone_match as cm  # noqa: E402
import cone_match_bg  # noqa: E402

XS = (0.1, 0.2, 0.3, 0.4, 0.5)                    # where the eigenvector is stored
FIELDS = ("H1", "H2", "K", "chi")


def settings(radius, J, D):
    """two settings of the shooting program, inside the radius to which the background's cone series holds"""
    U = min(0.3, radius / 1.27)
    a = dict(J=J, us=U, rho=1.27 * U, ku=100, ncirc=200, hlog=0.03, hlin=1e-3)
    if D > 16:                  # a smaller us drops the signal below rounding, so only the harmonics and the steps change
        b = dict(a, J=J + 2, ku=120, ncirc=240, hlog=0.025, hlin=8e-4)
    else:
        b = dict(J=J + 2 + J // 8, us=0.85 * U, rho=1.19 * U, ku=110, ncirc=200, hlog=0.025, hlin=8e-4)
    return a, b


class Shoot(cm.Problem):
    def __init__(p, bg, l, J, us, rho, ku, ncirc, hlog, hlin, mutate=None):
        p.hlog, p.hlin = hlog, hlin
        super().__init__(bg, l, J=J, us=us, xm=1 - us, rho=rho, ku=ku, ncirc=ncirc, mutate=mutate)

    def grid_centre(p):
        a = np.exp(np.linspace(np.log(p.x0), np.log(0.05), int(np.ceil(np.log(0.05 / p.x0) / p.hlog)) + 1))
        b = np.linspace(0.05, p.xm, int(np.ceil((p.xm - 0.05) / p.hlin)) + 1)
        pts = np.concatenate([a, b[1:]])
        pts[0], pts[len(a) - 1], pts[-1] = p.x0, 0.05, p.xm
        p.na = len(a)
        return pts

    def grid_cone(p):
        return np.array([p.xm])


def background(path):
    """the state's background; the largest u = 1 - x at which its cone series agrees with the march from the last node; and
    the largest mismatch of the march from one node against the next"""
    M = int(json.loads(str(np.load(path)["meta"]))["M"])
    bg = cone_match_bg.Background(path, h=min(5e-4, 0.02 / M))     # many harmonics need shorter steps
    cone_match_bg.Background.XC = max(0.0101, bg.nodes[0] + 1e-4)   # the centre series must reach past the first node
    nodes = 0.0
    for i in range(len(bg.nodes) - 1):
        x, end = bg.nodes[i], bg.nodes[i + 1]
        y, h = bg.states[i].copy(), (end - x) / int(np.ceil((end - x) / bg.h))
        for _ in range(int(np.ceil((end - x) / bg.h))):
            k1 = bg.rhs(x, y)
            k2 = bg.rhs(x + h / 2, y + h / 2 * k1)
            k3 = bg.rhs(x + h / 2, y + h / 2 * k2)
            k4 = bg.rhs(x + h, y + h * k3)
            y, x = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4), x + h
        nodes = max(nodes, float(np.abs(y - bg.states[i + 1]).max()))
    assert nodes < 1e-6, f"{path}: the march misses the next node by {nodes:.1e}"
    for radius in (0.45, 0.4, 0.35, 0.3, 0.25, 0.2, 0.15, 0.1):
        x = 1 - radius
        with np.errstate(all="ignore"):
            cone_match_bg.Background.UC = radius + 1e-7
            series = bg.fields([x])[x][0]
            cone_match_bg.Background.UC = 1e-9
            march = bg.at_points([x])[x]
        if np.abs(march - series).max() < 1e-6:
            cone_match_bg.Background.UC = radius + 1e-7
            return bg, radius, nodes
    raise SystemExit(f"{path}: the cone series and the march agree nowhere")


def secant(p, guess, d=1e-3, tol=2e-7, maxit=14, far=0.3):
    """a zero of det M from guess, the last step and the slope b. det M is close to exp(b lam) times its zeros' factors, with
    b about 60, and a secant on it reaches only about 1/b far. So the secant runs on det M exp(-b lam), b from two points far off"""
    fixed = {}

    def det(lam):
        return np.linalg.slogdet(p.matching(lam, fixed))

    b = float(det(guess + far)[1] - det(guess - far)[1]) / (2 * far)
    a, c = complex(guess), complex(guess) + d
    fa, fc = det(a), det(c)
    for _ in range(maxit):
        ratio = fa[0] / fc[0] * np.exp(fa[1] - fc[1] - b * (a - c))
        step = (c - a) / (ratio - 1)
        step *= min(1.0, 0.1 / abs(step))
        a, fa, c = c, fc, c + step
        if abs(step) < tol:
            break
        fc = det(c)
    return c, abs(step), b


def solve(bg, setting, guess, mutate=None):
    p = Shoot(bg, 2, mutate=mutate, **setting)
    p.build()
    lam, step, slope = secant(p, guess)
    fixed = {}
    low = [np.linalg.svd(p.matching(x, fixed), compute_uv=False) for x in (lam, lam + 0.01)]
    dip = (low[1][-1] / low[1][0]) / (low[0][-1] / low[0][0])
    cen, con, sigma = p.mode(lam, fixed)
    res = cm.residual(p, lam, cen, con)
    keys = np.array(sorted(cen))
    vec = {}
    for f in FIELDS:
        i = ("H1", "H2", "K", "chi", "z").index(f)
        Y = np.array([cen[k][p.off[i]:p.off[i + 1]] for k in keys])
        V = np.array([[np.interp(x, keys, c.real) + 1j * np.interp(x, keys, c.imag) for c in Y.T] for x in XS])
        vec[f] = (np.asarray(p.harm[f]), V)
    return lam, step, float(dip), max(res.values()), sigma, vec, slope


def shoot(states, raw, guess, name, mutate, J):
    os.makedirs(raw, exist_ok=True)
    history, bad = [], 0                           # (D, lam); rows that are no result
    for path in states:
        t0 = time.time()
        bg, radius, nodes = background(path)
        A, B = settings(radius, J if J else 8 if bg.D > 16 else 10, bg.D)
        if len(history) >= 2:
            (d0, l0), (d1, l1) = history[-2:]
            guess = l1 + (l1 - l0) * (bg.D - d1) / (d1 - d0)
        elif history:
            guess = history[-1][1]
        la, stepa, dipa, resa, siga, vec, slope = solve(bg, A, guess, mutate)
        lb, stepb, dipb, resb, sigb, _, _ = solve(bg, B, la, mutate)
        row = dict(D=bg.D, omega=bg.om, state=os.path.basename(path), line=name, re=la.real, im=la.imag, re_b=lb.real, im_b=lb.imag,
                   change=abs(la - lb), step=stepa, step_b=stepb, dip=dipa, dip_b=dipb, res=resa, res_b=resb, sigma=float(siga), J=A["J"], J_b=B["J"], mutate=mutate, slope=slope, guess_re=guess.real, guess_im=guess.imag, radius=radius, us=A["us"], bg_nodes=nodes, seconds=time.time() - t0)
        row["void"] = bool(min(dipa, dipb) < 1.5 or abs(la - lb) > 1e-3)
        bad += row["void"]
        tag = f"{bg.D:.6f}_{name}" + (f"_{mutate}" if mutate else "")
        np.savez(os.path.join(raw, tag + ".npz"), x=XS, lam=la, omega=bg.om,
                 **{f"m_{f}": vec[f][0] for f in FIELDS}, **{f: vec[f][1] for f in FIELDS})
        with open(os.path.join(raw, "shoot.jsonl"), "a") as out:
            out.write(json.dumps(row) + "\n")
        print(f"D {bg.D:.6f} om {bg.om:.6f} {name}: {la.real:+.9f} {la.imag:+.9f}i change {abs(la - lb):.1e} "
              f"step {max(stepa, stepb):.0e} dip {min(dipa, dipb):.1e} res {resa:.1e} "
              f"{row['seconds']:.0f} s{' VOID' if row['void'] else ''}", flush=True)
        if not row["void"]:
            history.append((bg.D, la))
    return bad


def main(argv):
    args = [v for v in argv if not v.startswith("--")]
    kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in argv if v.startswith("--"))
    assert args and args[0] == "shoot", __doc__
    guess = complex(*map(float, kw["guess"].split(",")))
    assert kw.get("mutate") in (None, "coupling"), kw["mutate"]
    bad = shoot(args[1:], kw["raw"], guess, kw.get("name", "pair"), kw.get("mutate"), int(kw.get("J", 0)))
    sys.exit(f"{bad} row(s) are no result (dip under 1.5 or change over 1e-3)" if bad else 0)


if __name__ == "__main__":
    main(sys.argv[1:])
