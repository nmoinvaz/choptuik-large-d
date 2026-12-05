"""
Converge solver/dss.py (unchanged) at real D on the multiple-shooting layout of the stored solutions of the Rust-era solver:
nodes to 0.6, horizon series with Ks = 60 terms at u0 = 0.4, x0 = 1e-4, Kc = 4, 150 log steps, seg_h = 0.002. (The layout of
dss.py's own driver, scratch/solve_ms.py, nodes to 0.9 with Ks = 8 at u0 = 0.03, has a Jacobian of condition 8e11 at
D = 8.7 against 3e10 here, and a plain Newton step from the stored solution fails on it.)

The start is the stored spectral state solver/data/neB_kc39_D8.7100.npy resampled to N time points. D is continued with
Newton steps to the target (secant predictor on the whole state, step halved on a failed solve). Writes <out>/base_N<N>_D<D>.npz.

usage: python3 real_baseline.py OUT_DIR D_target [--N 64] [--stored neB_kc39_D8.7100.npy --kc 39 --D0 8.71]
"""
import argparse, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SOLVER = os.path.join(HERE, "..")
sys.path.insert(0, SOLVER)
sys.path.insert(0, HERE)
from dss_frozen import DSSMultiFrozen          # noqa: E402
from spec import DSSSpec                        # noqa: E402
from dss_c import newton_floor                  # noqa: E402

NODES = [0.02, 0.05, 0.1, 0.16, 0.23, 0.3, 0.4, 0.5, 0.6]       # rust_solver.NODES_L
KW = dict(Ks=60, u0=0.4, seg_h=0.002, log_steps=150)


def resample(full, N):
    """Full-period samples (parity-symmetric) to N points by truncating or padding the spectrum."""
    F = np.fft.rfft(full) * (N / len(full))
    G = np.zeros(N // 2 + 1, complex)
    m = min(len(F), len(G))
    G[:m] = F[:m]
    G[-1] = 0.0
    return np.fft.irfft(G, n=N)


def seed_from_stored(path, kc, D0, N, Delta_ref):
    zs = np.load(path)
    sp = DSSSpec(kc=kc, nodes=NODES, n=D0 - 2, Ks=8, u0=0.03)
    sizes, K, L = sp.layout()
    assert len(zs) == L, (len(zs), L)
    H = N // 2
    blocks, o = [], 0
    for sz, par in zip(sizes, sp.parities()):
        full = sp.phys(zs[None, o:o + sz], par)[0]
        blocks.append(resample(full, N)[:H])
        o += sz
    z = np.concatenate(blocks + [[float(zs[-1])]])
    S = DSSMultiFrozen(NODES, Delta_ref, n=D0 - 2, N=N, **KW)
    assert len(z) == S.layout()[2]
    return S, z


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("D", type=float)
    ap.add_argument("--N", type=int, default=64)
    ap.add_argument("--stored", default=os.path.join(SOLVER, "data", "neB_kc39_D8.7100.npy"))
    ap.add_argument("--kc", type=int, default=39)
    ap.add_argument("--D0", type=float, default=8.71)
    ap.add_argument("--step", type=float, default=0.05)
    ap.add_argument("--tol", type=float, default=1e-9)
    ap.add_argument("--delta_ref", type=float, default=2.52, help="fixes the RK step counts (Delta of the target, rounded down)")
    ap.add_argument("--hmin", type=float, default=1e-3)
    ap.add_argument("--maxit", type=int, default=12)
    ap.add_argument("--cut", type=float, default=1e-9, help="singular values of J below cut * the largest are dropped")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()
    S, z = seed_from_stored(a.stored, a.kc, a.D0, a.N, a.delta_ref)
    print(f"N {a.N}  unknowns {len(z)}  seed |F|max = {np.max(np.abs(S.residual(z[None, :])[0])):.3e}  Delta {z[-1]!r}", flush=True)
    D = a.D0
    S.n = D - 2.0
    z, hist, status = newton_floor(S, z, maxit=12, cut=a.cut)
    print(f"D = {D:.6f}  {status}  max|F| = {hist[-1][0]:.3e}  Delta = {z[-1]!r}  ({time.time() - t0:.0f} s)", flush=True)
    zprev, Dprev = None, None
    h = a.step
    while abs(D - a.D) > 1e-12:
        sgn = 1.0 if a.D > D else -1.0
        Dn = D + sgn * min(h, abs(a.D - D))
        zn = z.copy()
        if zprev is not None:                    # secant predictor on the whole state
            zn = z + (z - zprev) * ((Dn - D) / (D - Dprev))
        S.n = Dn - 2.0
        zc, hist, status = newton_floor(S, zn, maxit=a.maxit, verbose=False, floor_from=1e-8, cut=a.cut)
        ok = status == "floor" and hist[-1][0] < a.tol
        print(f"D = {Dn:.6f}  h = {h:.4f}  {'ok' if ok else 'FAIL'}  it {len(hist) - 1}  max|F| = {hist[-1][0]:.3e}  "
              f"Delta = {zc[-1]!r}  ({time.time() - t0:.0f} s)", flush=True)
        if not ok:
            h /= 2
            if h < a.hmin:
                sys.exit("step below hmin")
            continue
        zprev, Dprev, D, z = z, D, Dn, zc
        if len(hist) - 1 <= 3:
            h = min(h * 1.5, a.step)
        np.savez(os.path.join(a.out, f"last_N{a.N}.npz"), z=z, D=repr(D), N=a.N)
    f = os.path.join(a.out, f"base_N{a.N}_D{a.D:g}.npz")
    np.savez(f, z=z, D=repr(a.D), N=a.N, nodes=NODES, Delta=z[-1], **KW)
    print("saved", f)


if __name__ == "__main__":
    main()
