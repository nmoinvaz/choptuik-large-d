"""States of the RT shooting solver (solver/rt/shoot, `rtshoot`): made from a collocation state (rt_run.py) or from one of
our own solutions mapped into RT's gauge (gg_to_rt.py), and read back.

    python3 solver/rt/rt_shoot.py from_rt STATE.npz OUT.rts [--M=48] [--nodes=0.1,0.2,...]
    python3 solver/rt/rt_shoot.py from_gg PROFILE.npz OUT.rts [--M=48] [--nodes=...]     (gg_to_rt.py profile's file)
    python3 solver/rt/rt_shoot.py regrid IN.rts OUT.rts --M=64 [--vars=W]                (another number of t points)
    python3 solver/rt/rt_shoot.py info IN.rts

The unknowns are, on M points t_j = 2 pi j / M: d_i(t, 0) for i = 2, 3, 4; at each node omega_1, s_2, d_2, s_3, d_3, s_4,
d_4 with s_i = omega_i^+ + omega_i^-, d_i = omega_i^+ - omega_i^-; at xi = 1 omega_2^+, omega_2^-, omega_3^-, omega_4^-; mu.
t's origin is moved so that omega_4^-(t, 0) has no cos(t/2) part, the condition rtshoot imposes.
"""
import os
import sys
import struct
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
NODES = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]
ODD = [False, False, False, False, False, True, True]


def fourier(f, t, anti):
    """The trigonometric interpolant in t of f (rows: the points 2 pi j / N) at the points t."""
    f = np.asarray(f, float)
    N = f.shape[0]
    tg = 2 * np.pi * np.arange(N) / N
    sh = (-1,) + (1,) * (f.ndim - 1)
    G = np.fft.fft(f * np.exp(-0.5j * tg).reshape(sh) if anti else f.astype(complex), axis=0) / N
    k = np.fft.fftfreq(N, 1.0 / N)
    if anti:
        return (np.exp(1j * np.outer(t, k + 0.5)) @ G.reshape(N, -1)).real.reshape((len(t),) + f.shape[1:])
    G = np.concatenate([G, 0.5 * G[N // 2:N // 2 + 1]])
    G[N // 2] *= 0.5
    k = np.r_[k, -k[N // 2]]
    return (np.exp(1j * np.outer(t, k)) @ G.reshape(N + 1, -1)).real.reshape((len(t),) + f.shape[1:])


def write(path, D, M, nodes, parts, wvars=False):
    """wvars: the file holds W = eps w and eps (`vars W`, line `eps`), D being eps then"""
    lo = 0.0
    with open(path, "w") as o:
        o.write(f"rtshoot 1\n{'vars W' + chr(10) + 'eps' if wvars else 'D'} {D!r} {lo!r}\nM {M}\nnodes {' '.join(repr(float(v)) for v in nodes)}\n")
        o.write(f"parts {len(parts)}\nn {len(parts[0])}\n")
        for row in zip(*parts):
            o.write(" ".join(struct.pack(">d", float(v)).hex() for v in row) + "\n")


def read(path, W=False):
    """(header, parts). A file in W and eps is refused unless W=True, and then has `eps` and no `D`."""
    head, z = {}, []
    with open(path) as f:
        assert f.readline().strip() == "rtshoot 1", path
        for line in f:
            w = line.split()
            if w[0] == "n":
                head["n"] = int(w[1])
                break
            head[w[0]] = [float(v) if w[0] != "vars" else v for v in w[1:]]
        for line in f:
            z.append([struct.unpack(">d", bytes.fromhex(v))[0] for v in line.split()])
    wv = head.get("vars", ["w"])[0] == "W"
    if wv != ("eps" in head) or wv == ("D" in head):
        sys.exit(f"{path}: the variables and the parameter line do not go together")
    if wv and not W:
        sys.exit(f"{path}: a state in W = eps w and eps (vars W); this reader takes w and D (read(path, W=True))")
    out = dict(M=int(head["M"][0]), nodes=head["nodes"], wvars=wv)
    out.update(eps=head["eps"][0]) if wv else out.update(D=head["D"][0])
    return out, np.array(z).T


def from_fields(rt, z, M, nodes):
    """The unknowns from a collocation state z on the grid of rt (rt_model.RT)."""
    from rt_model import cheb_interp_row
    w1, w2, w3, w4, mu = rt.unpack(z)
    w1, om = w1[0], [w2[0], w3[0], w4[0]]
    at = lambda f, x: f @ cheb_interp_row(rt.xi, x)
    m40 = at(om[2], 0.0)
    a, b = m40 @ np.cos(rt.t / 2), m40 @ np.sin(rt.t / 2)
    t = 2 * np.pi * np.arange(M) / M + 2 * np.arctan2(-a, b)
    pm = lambda i, x: (fourier(-at(om[i], -x), t, i == 2), fourier(at(om[i], x), t, i == 2))
    out = [-2 * pm(i, 0.0)[1] for i in range(3)]
    for x in nodes:
        out.append(fourier(at(w1, x), t, False))
        for i in range(3):
            p, m = pm(i, x)
            out += [p + m, p - m]
    out += [pm(0, 1.0)[0]] + [pm(i, 1.0)[1] for i in range(3)]
    return np.concatenate(out + [[float(mu[0, 0, 0])]])


def regrid(z, M, M2, K):
    t = 2 * np.pi * np.arange(M2) / M2
    odd = [False, False, True] + ODD * K + [False, False, False, True]
    return np.concatenate([fourier(z[i * M:(i + 1) * M], t, o) for i, o in enumerate(odd)] + [z[-1:]])


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    nodes = [float(v) for v in kw["nodes"].split(",")] if "nodes" in kw else NODES
    if pos[0] == "from_rt":
        from rt_model import RT
        d = np.load(pos[1])
        rt = RT(float(d["D"]), int(d["Nt"]), int(d["N"]))
        M = int(kw.get("M", rt.Nt))
        write(pos[2], float(d["D"]), M, nodes, [from_fields(rt, d["z"], M, nodes)])
    elif pos[0] == "from_gg":
        from rt_model import RT
        from gg_to_rt import GGMap
        g = GGMap(pos[1])
        M = int(kw.get("M", 48))
        rt = RT(g.D, max(64, M), int(kw.get("N", 61)))
        z, err, _ = g.to_rt_phased(rt)
        print(f"  inversion error {err:.1e}, collocated residual {np.abs(rt.residual(z)[0]).max():.1e}")
        write(pos[2], g.D, M, nodes, [from_fields(rt, z, M, nodes)])
    elif pos[0] == "regrid":
        h, z = read(pos[1], W="W" in kw.get("vars", ""))
        M2 = int(kw["M"])
        write(pos[2], h.get("eps", h.get("D")), M2, h["nodes"], [regrid(p, h["M"], M2, len(h["nodes"])) for p in z[:1]], h["wvars"])
    elif pos[0] == "info":
        h, z = read(pos[1], W=True)
        s = z.sum(axis=0)
        M = h["M"]
        print(h, "parts", len(z), "mu", s[-1], "Delta", 4 * np.pi * s[-1] + 2 * np.pi * s[M:2 * M].mean())
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
