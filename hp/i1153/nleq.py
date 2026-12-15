"""#1153: a Newton call damped by the error-oriented rule of NLEQ-ERR instead of newton_solve's Armijo search on |F|_2.

One call: the Newton step dz = -J^-1 F with the f64 Jacobian (driver.newton_step, whose LU stays in the solver), then
trial points z + lam dz. Each trial costs one residual and one solve with that LU: the simplified correction
dzb = -J^-1 F(z + lam dz). A trial passes the restricted monotonicity test |dzb| <= (1 - lam/4) |dz|. A trial that
fails sets lam to min(mu', lam/2), with the Kantorovich estimate mu' = |dz| lam^2 / (2 |dzb - (1 - lam) dz|). A trial
that passes, and whose mu' allows 4 lam or more, is tried once more at min(1, mu'). The next call starts from
lam = min(1, mu), mu = |dz_prev| |dzb_prev| lam_prev / (|dzb_prev - dz| |dz|), where dzb_prev is the last accepted
trial's simplified correction.

The norm is scaled: each block of M values (one field at one node, the centre or the horizon) is divided by its
largest |z|, and Delta by |Delta|. Near D 3 the centre field is 2000 times the others, so an unscaled norm would leave
the test to that one field.

Reference: P. Deuflhard, Newton Methods for Nonlinear Problems: Affine Invariance and Adaptive Algorithms, Springer
Series in Computational Mathematics 35 (2004), the algorithm NLEQ-ERR (p. 148, per PETSc's SNESLINESEARCHNLEQERR).

mutate "sign": the control. The Newton step's sign is flipped, so every trial moves away from the root: the test must
reject every lam and the call must fail.
"""
import time

import numpy as np

from hpkernel.driver import dd_add, dd_norm, newton_step

FLOOR = 1e-12


def scales(z, M):
    """per block of M values its largest |z| (at least FLOOR), and |Delta| for the last entry"""
    w = np.empty_like(z)
    nb = (len(z) - 1) // M
    for b in range(nb):
        w[b * M:(b + 1) * M] = max(float(np.abs(z[b * M:(b + 1) * M]).max()), FLOOR)
    w[-1] = max(abs(float(z[-1])), FLOOR)
    return w


def call(s, zh, zl, prev=None, jac="f64", lam_min=1 / 1024, max_trials=16, mutate="", log=print):
    """one damped Newton call: (zh, zl, rec, carry). rec has newton_solve's keys (F, dz, lam, dDelta, piv, t and the
    step's seconds) plus the trials [(lam, theta, max |F|)]; rec["failed"] is set when no lam passes. carry is the
    state the next call's lam prediction needs (None on failure)."""
    t0 = time.time()
    M = s.m
    dh, dl, Fh, Fl, pmin, pmax, info = newton_step(s, zh, zl, jac=jac)
    if mutate == "sign":
        dh, dl = -dh, -dl
    w = scales(zh + zl, M)
    dz = dh + dl

    def nrm(v):
        return float(np.sqrt(np.mean((v / w) ** 2)))

    ndz = nrm(dz)
    nF = dd_norm(Fh, Fl)
    lam = 1.0
    if prev is not None:
        mu = prev["ndz"] * prev["ndzb"] * prev["lam"] / max(nrm(prev["dzb"] - dz) * ndz, 1e-300)
        lam = min(1.0, mu)
        log(f"  nleq: predicted lam {lam:.4g} (mu {mu:.4g})")
    lam = max(lam, lam_min)
    trials, raised = [], False
    best = None  # the last trial that passed: (lam, th, tl, dzb)
    for _ in range(max_trials):
        th, tl = dd_add(zh, zl, dh * lam, dl * lam)
        Th, Tl = s.residual(th, tl)
        Th, Tl = np.asarray(Th), np.asarray(Tl)
        F1 = dd_norm(Th, Tl)
        if not np.isfinite(F1):
            trials.append((lam, float("inf"), float("inf")))
            log(f"  nleq: lam {lam:.4g}: residual not finite")
            lam /= 2
            if lam < lam_min:
                break
            continue
        bh, bl = s.lu_solve(np.ascontiguousarray(-Th), np.ascontiguousarray(-Tl))[:2]
        dzb = np.asarray(bh) + np.asarray(bl)
        theta = nrm(dzb) / ndz
        mup = 0.5 * ndz * lam * lam / max(nrm(dzb - (1 - lam) * dz), 1e-300)
        trials.append((lam, theta, F1))
        log(f"  nleq: lam {lam:.4g}: theta {theta:.4g}, mu' {mup:.4g}, max|F| {F1:.3e}")
        if theta > 1 - lam / 4:
            if best is not None:
                break  # the raised trial failed: keep the one that passed
            lam_new = min(mup, lam / 2)
            if lam_new < lam_min:
                break
            lam = lam_new
            continue
        best = (lam, th, tl, dzb, theta)
        up = min(1.0, mup)
        if up >= 4 * lam and not raised:
            raised = True
            lam = up
            continue
        break
    rec = dict(F=nF, dz=dd_norm(dh, dl), piv=(pmin, pmax), t=round(time.time() - t0, 1), damping="nleq",
               trials=trials, ndz=ndz)
    rec.update(info)
    if best is None:
        rec["failed"] = "nleq: no lam passes the monotonicity test"
        return zh, zl, rec, None
    lam, th, tl, dzb, theta = best
    rec.update(lam=lam, dDelta=float(dz[-1]) * lam, Delta=float(th[-1]), theta=theta)
    return th, tl, rec, dict(ndz=ndz, ndzb=nrm(dzb), lam=lam, dzb=dzb)
