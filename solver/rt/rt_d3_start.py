"""A start at eps = 0 (or any eps) for the RT shooting solver in W = eps w and eps: the unknowns of states in W and eps
(`rtshoot convert --vars=W`, same M and nodes) are fitted pointwise as a polynomial in eps and evaluated at the target.

    python3 solver/rt/rt_d3_start.py OUT.rts --order=2 [--eps=0] STATE_W.rts [STATE_W.rts ...]

The states are the double-double ones rounded to float64 (the start of a Newton solve needs no more). Each of the
unknowns (d_i(t, 0), the seven fields at each node, the light cone's four, mu) is one entry of the state; the t origin is the
same in all states because the solver fixes it by a row. The polynomial has degree --order in (eps - eps_mean) / eps_spread,
by least squares (la.lstsq, one column per unknown) when there are more states than order + 1. The eps of each state is its `eps` line.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "proof"))
import la
import rt_shoot as rs


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    out, files = pos[0], pos[1:]
    order, target = int(kw["order"]), float(kw.get("eps", 0.0))
    hs, zs = [], []
    for f in files:
        h, z = rs.read(f, W=True)
        assert h["wvars"], f"{f} is not in W and eps"
        hs.append(h)
        zs.append(z.sum(axis=0))
    assert all(h["M"] == hs[0]["M"] and h["nodes"] == hs[0]["nodes"] for h in hs), "states on different grids"
    eps = np.array([h["eps"] for h in hs])
    assert len(eps) > order, "fewer states than the order needs"
    c, s = eps.mean(), eps.std() or 1.0
    x = (eps - c) / s
    V = np.vander(x, order + 1, increasing=True)
    Z = np.array(zs)
    coef = np.column_stack([la.lstsq(V, Z[:, j], cov=False).x for j in range(Z.shape[1])])
    xt = (target - c) / s
    z0 = (xt ** np.arange(order + 1)) @ coef
    fit = V @ coef
    print(f"{len(files)} states, eps {eps.min():.6f} to {eps.max():.6f}, order {order}, target {target}: "
          f"largest miss of a state {np.abs(fit - np.array(zs)).max():.2e}, mu {z0[-1]:.9f}")
    rs.write(out, target, hs[0]["M"], hs[0]["nodes"], [z0], wvars=True)


if __name__ == "__main__":
    main()
