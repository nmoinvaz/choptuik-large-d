"""#1206: the K scan over one n_s for several data vectors (plants, the real values) on the same rows (criteria.md, "Scan, selection and pass rule").

For each K the held-out system (rows with role fit) is built once at 256 and at 1024 bits; every data vector is solved against it.
metrics() gives the held-out residuals and the Delta_inf error; valid() is the precision rule (256 against 1024 bits); passes() is rules
(a)-(d) of criteria.md; select() is the selected-K rule. Rules are written there, not here.
"""
import os
import sys

import numpy as np
from flint import arb, ctx

HP = os.path.expanduser(os.environ.get("HP_DIR", "~/Source/choptuik-1206/hp"))
sys.path.insert(0, HP)
import formula_cut_refit as R  # noqa: E402


def _set_roles_by_list(rows):
    """Amendment 7: H_d is the registered list of nine D, not every third direct row, so that rows added to the table
    (D 216.13125, 228.13125 at main b540c8c9e) leave it unchanged; at fae52d9b the two rules give the same roles"""
    for r in rows:
        if r.group == "direct" and any(abs(r.D - e) < 1e-9 * e for e in R.EXCLUDED):
            r.role = "excl"
    for r in sorted((r for r in rows if r.group == "tilted"), key=lambda r: r.D)[:4]:
        r.role = "Ht"
    for r in rows:
        if r.group == "direct" and any(abs(r.D - h) < 1e-9 * h for h in R.HELD_D_EXPECTED):
            r.role = "Hd"
    assert tuple(sorted(r.D for r in rows if r.role == "Hd")) == R.HELD_D_EXPECTED
    assert sum(1 for r in rows if r.role == "excl") == len(R.EXCLUDED)


R.set_roles = _set_roles_by_list

MAXS = R.MAXS
COEF_BAR = 4.5
PREC_TOL = 1e-3


def build(rows, ns, Ks, bits_list=(256, 1024)):
    """{K: {bits: System}} for the held-out fit rows; the basis is made once per bits at max(Ks)"""
    Kmax = max(Ks)
    out = {K: {} for K in Ks}
    fit = R.indices(rows, ("fit",))
    for bits in bits_list:
        T = R.basis(rows, ns, Kmax, bits)
        for K in Ks:
            out[K][bits] = R.System(rows, T, fit, K, bits)
    return out


def pred_var(sy, idx):
    """v_i = w_i^T N^-1 w_i, w_i = T_i / sigma_i, for the rows idx at the system sy (use the 1024-bit one): the held-out residual
    r = formula - Delta has variance sigma^2 (1 + v) under the fit's sigma (criteria.md Amendment 3)"""
    ctx.prec = sy.bits
    Ni = sy.N.inv()
    out = []
    for i in idx:
        w = [t / arb(sy.rows[i].sigma) for t in sy.T[i][:sy.K + 1]]
        out.append(float(sum((w[a] * Ni[a, b].mid() * w[b] for a in range(sy.K + 1) for b in range(sy.K + 1)), arb(0))))
    return np.array(out)


def metrics(sy, c, y, dinf_ref, bits, v):
    """held-out residuals r (in sigma) and z = r / sqrt(1 + v) (v = {"Ht": ..., "Hd": ...}), and Delta_inf - dinf_ref as float"""
    rows = sy.rows
    ht, hd = R.indices(rows, ("Ht",)), R.indices(rows, ("Hd",))
    ctx.prec = bits
    rHt, rHd = sy.resid(c, ht, y), sy.resid(c, hd, y)
    return dict(rHt=rHt, rHd=rHd, zHt=rHt / np.sqrt(1 + v["Ht"]), zHd=rHd / np.sqrt(1 + v["Hd"]),
                dinf=float(sy.delta_inf(c) - arb(dinf_ref)))


def valid(m256, m1024, E):
    """criteria.md: Delta_inf to 1e-3 E and every held-out residual to 1e-3 sigma between the 256-bit and the 1024-bit fit"""
    return (abs(m256["dinf"] - m1024["dinf"]) <= PREC_TOL * E and np.abs(m256["rHt"] - m1024["rHt"]).max() <= PREC_TOL
            and np.abs(m256["rHd"] - m1024["rHd"]).max() <= PREC_TOL)


def worst(m, E):
    """W = max(max|z_Ht| / 3.5, max|z_Hd| / 3.5, |dDelta_inf| / E)"""
    return max(np.abs(m["zHt"]).max() / MAXS, np.abs(m["zHd"]).max() / MAXS, abs(m["dinf"]) / E)


def passes(m256, m1024, E):
    """rules (a)-(d) (criteria.md, Amendment 3: a, b on z) on the 256-bit fit; when the precision rule fails, (a)-(c) are read from the
    1024-bit fit. a0, b0 are the original r/sigma bars, reported only"""
    ok = valid(m256, m1024, E)
    m = m256 if ok else m1024
    return dict(a=bool(np.abs(m["zHt"]).max() <= MAXS), b=bool(np.abs(m["zHd"]).max() <= MAXS), c=bool(abs(m["dinf"]) <= E), d=bool(ok),
                a0=bool(np.abs(m["rHt"]).max() <= MAXS), b0=bool(np.abs(m["rHd"]).max() <= MAXS), W=worst(m, E), source=256 if ok else 1024)


def select(Ks, ok):
    """the smallest K whose PASS and the next K's PASS both hold; None if there is none (K is the last: its PASS alone does not select)"""
    for i, K in enumerate(Ks[:-1]):
        if ok[K] and ok[Ks[i + 1]]:
            return K
    return None


def coef_rule(c, c0, sj):
    """max_j |c_j - c0_j| / sigma_j, the largest in units of the formal sigma"""
    return max(abs(float(a - b)) / s for a, b, s in zip(c, c0, sj))
