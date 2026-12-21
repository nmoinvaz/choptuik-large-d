#!/usr/bin/env python3
"""weak_subspace, weak_subspace_q and octo_corrector.weak_subspace_o on multisolver (engine "rust",
Solver.weak_subspace) against their Python iterations (engine "py"): the same weakest directions and singular values of
a stored state's Jacobian.

    cd hp && python3 subspace_check.py [--cases=dd,qd,od,od_s] [--threads=4] [--mutate=lu|sign|seed|order]

The check is sized, not bit for bit: the two iterations start from different vectors (numpy's generator, multisolver's
xorshift), orthonormalize differently (QR, Gram-Schmidt twice) and round each product's transpose solve differently, so
they agree to their convergence. Inverse subspace iteration on (J^T J)^-1 with w vectors brings the span of the k
weakest directions to the true one, from a start at angle theta_0, to within tan(theta_0) (sigma_k / sigma_(w+1))^(2
iters) (Golub and Van Loan, Matrix Computations, section 8.2.4); a random start has tan(theta_0) of about sqrt(n / w).
The check takes sigma_1 <= ... <= sigma_(w+4) from a longer run of the rust engine (w + 4 vectors, 3 iters) and splits
them into clusters: consecutive values whose relative gap (sigma_(k+1) - sigma_k) / sigma_(k+1) is below 1e-4 are one
cluster (near-degenerate values, whose single vectors no arithmetic of the engines separates). Spans are compared only
at a cluster's end k, where the k weakest directions are whole clusters, with the bound
    b_k = 10 sqrt(n) (sigma_k / sigma_(w+1))^(2 iters) / g_k + 1e-10,
    g_k = min(1, (sigma_(k+1) - sigma_k) / sigma_(k+1))
with sigma_(k+1) the next cluster's first value, the cluster's gap to the rest of the spectrum (the Rayleigh-Ritz split
of the subspace at k is good to the subspace's error over the relative gap there). Each cluster end k <= w with
b_k <= 1e-6 is checked, of which there must be one: the sine of the largest principal angle between the spans of the
k weakest Ritz vectors of the two engines, ||(I - Qa Qa^T) Qb||_2, and each of their k weakest singular values
(relative to the rust value's size, one by one: a singular value needs no gap), are at most b_k; every rust singular
value must be positive.
The Python engine's Ritz pairs are formed here from its basis with Python's own products (driver._normal_solve, the
quad-double solves of weak_subspace_q, or the octo-double ones of weak_subspace_o), the Gram matrix Q^T (J^T J)^-1 Q in
f64 and its eigenvalues in 40 digits (mpmath); the rust engine's are its own. numpy's f64 eigh of that Gram matrix
(the Rayleigh-Ritz of driver.junk_subspace and junk_subspace_q) has an error of about u / sigma_1^2, which relative to
1 / sigma_k^2 is u (sigma_k / sigma_1)^2: it squares the condition, and on the qd state it loses sigma_7 and sigma_8
(raw I1239-mac/rulings/pr6/sigma_diag.log).
Its values are printed beside the others, not judged.
Cases: dd  hp/data/lowD_states/lowD_D4.0000_M48.npz, the LU of Solver.newton at the state (planned from itself);
       qd  T81/conv_pin7_D72.8000_D72.800000.npz of the raw-data repository (--qd_state), the LU of Solver.newton_q.
       od  the qd case's state (M 32) in eight parts, its lower four zero, the LU of Solver.newton_o.
       od_s  the od case's state in form S (form_s.a_to_s) on form_s.make_solver_s: Solver.newton_s keeps an
           octo-double LU of form S's order, and Solver.weak_subspace(lu="od") must refuse it with an error that names
           the order.
Both engines solve with the same stored LU. Each case then calls the routine with engine "auto" and seed None and with
a numpy Generator (seeds the binding cannot take, which go to the Python iteration), w 2 and 1 iteration, and each must
return an (L, 2) basis; with engine "rust" and seed None it must raise ValueError.
Controls (each must make the check fail): --mutate=lu, the rust engine runs on the LU of the state with Delta moved by
1e-3 (newton, or newton_q, there), a stale LU; --mutate=sign, the rust singular values negated (their ratios, and so
the clusters and bounds, unchanged); --mutate=seed, the driver passes every seed to the binding plus 1, as before seeds
were sorted, so seed None fails in the auto engine; --mutate=order (od_s), the LU of Solver.newton_o in form A,
which the binding takes.
"""
import argparse
import sys
import time

import mpmath as mp
import numpy as np

from hpkernel import driver as drv
from octo_corrector import _olu_normal, o8_of_q, weak_subspace_o

DD_STATE = "data/lowD_states/lowD_D4.0000_M48.npz"
QD_STATE = "../../choptuik-large-d-raw/T81/conv_pin7_D72.8000_D72.800000.npz"


def ritz(V, apply):
    """(sigma ascending, the Ritz vectors as columns, numpy's f64 sigma ascending) of the span of V for
    (J^T J)^-1 = apply: the Gram matrix in f64, its eigenpairs in 40 digits"""
    Q = np.linalg.qr(V)[0]
    H = Q.T @ apply(Q)
    H = (H + H.T) / 2
    with mp.workdps(40):
        ev, U = mp.eigsy(mp.matrix(H.tolist()))
        pairs = sorted(((ev[i], [float(U[r, i]) for r in range(U.rows)]) for i in range(len(ev))), key=lambda p: -p[0])
        sig = np.array([float(1 / mp.sqrt(e)) for e, _ in pairs])
    U = np.array([u for _, u in pairs]).T
    ev64 = np.linalg.eigh(H)[0]
    return sig, Q @ U, np.sort(1 / np.sqrt(ev64))


def max_sine(A, B):
    """sine of the largest principal angle between the spans of A and B (orthonormalized): ||(I - Qa Qa^T) Qb||_2,
    accurate down to u, where sqrt(1 - cos^2) of the cosines stops at about 1e-8"""
    qa, qb = np.linalg.qr(A)[0], np.linalg.qr(B)[0]
    return float(np.linalg.norm(qb - qa @ (qa.T @ qb), 2))


def cluster_ends(ref, tol=1e-4):
    """the indices k (1-based) that end a cluster of ref: (ref[k] - ref[k - 1]) / ref[k] >= tol, or k = len(ref)"""
    return [k for k in range(1, len(ref) + 1) if k == len(ref) or (ref[k] - ref[k - 1]) / ref[k] >= tol]


def qd_apply(s, V):
    """(J^T J)^-1 V with the stored quad-double LU, as weak_subspace_q's products"""
    zero = np.zeros(V.shape[0])
    W = np.empty_like(V)
    for j in range(V.shape[1]):
        y = s.qlu_solve(np.ascontiguousarray(V[:, j]), zero, zero, zero, transpose=True)
        x = s.qlu_solve(*(np.ascontiguousarray(np.asarray(p)) for p in y))
        W[:, j] = np.asarray(x[0]) + np.asarray(x[1])
    return W


def seeds(s, weak, L, mutate):
    """the differences of the seed forms: None and a Generator in the auto engine (the Python iteration), None refused
    by the rust engine"""
    out = []
    if mutate == "seed":
        drv._rust_seed = lambda seed: seed + 1
    for name, seed in (("None", None), ("a Generator", np.random.default_rng(3))):
        try:
            V = np.asarray(weak(s, 2, iters=1, seed=seed))
            if V.shape != (L, 2):
                out.append(f"seed {name}, engine auto: basis of shape {V.shape}, not {(L, 2)}")
        except Exception as e:  # noqa: BLE001
            out.append(f"seed {name}, engine auto: {type(e).__name__}: {e}")
    try:
        weak(s, 2, iters=1, seed=None, engine="rust")
        out.append("seed None, engine rust: not refused")
    except ValueError:
        pass
    except Exception as e:  # noqa: BLE001
        out.append(f"seed None, engine rust: {type(e).__name__}: {e}, not ValueError")
    return out


def case(name, path, w, iters, threads, mutate):
    """the differences of one case (none: within the bounds) and a line"""
    if name == "dd":
        zh, zl, meta = drv.load(path)
        z = (zh, zl)
    else:
        z, meta = drv.load_q(path)
        if name == "od":
            z = o8_of_q(z)
    s = drv.make_solver(meta["D"], meta["M"], nodes=list(meta["nodes"]), kt=meta["kt"], kc=meta["kc"], ks=meta["ks"],
                        segs=meta.get("segs"), threads=threads, kfreeze=meta.get("kfreeze"))
    if not meta.get("segs"):
        s.set_segs(s.plan(z[0], z[1], 1e-32, 0.05))
    zm = [np.array(p) for p in z]
    zm[0][-1] += 1e-3
    if name == "dd":
        form = lambda x: s.newton(x[0], x[1])  # noqa: E731
        weak, apply = drv.weak_subspace, lambda V: drv._normal_solve(s, V)  # noqa: E731
    elif name == "od":
        form = lambda x: s.newton_o([np.ascontiguousarray(p) for p in x])  # noqa: E731
        weak, apply = weak_subspace_o, lambda V: _olu_normal(s, V, np.zeros(V.shape[0]))  # noqa: E731
    else:
        form = lambda x: s.newton_q(*x)  # noqa: E731
        weak, apply = drv.weak_subspace_q, lambda V: qd_apply(s, V)  # noqa: E731
    t0 = time.time()
    form(z)
    Vp = weak(s, w, iters=iters, engine="py")
    sp, Xp, sp64 = ritz(Vp, apply)
    if mutate == "lu":
        form(zm)
    Xr = weak(s, w, iters=iters, engine="rust")
    # the same call as the driver's (seed 0 + 1), for the singular values: the same bits
    X2, sr = s.weak_subspace(w, iters, seed=1, lu=name)
    _, ref = s.weak_subspace(w + 4, 3 * iters, seed=7, lu=name)
    t1 = time.time()
    sr, ref = np.asarray(sr), np.asarray(ref)
    if mutate == "sign":
        sr, ref = -sr, -ref
    out, checked = [], []
    if not np.all(sr > 0):
        out.append(f"rust singular values not all positive: {sr}")
    if np.asarray(X2).tobytes() != np.asarray(Xr).tobytes():
        out.append("Solver.weak_subspace gave other bits on a second call")
    ends = [k for k in cluster_ends(ref) if k <= w]
    for k in ends:
        gap = min(1.0, (ref[k] - ref[k - 1]) / ref[k]) if k < w + 4 else 1.0
        b = 10 * np.sqrt(len(Xp)) * (ref[k - 1] / ref[w]) ** (2 * iters) / max(gap, 1e-300) + 1e-10
        if not b <= 1e-6:
            continue
        sine = max_sine(Xp[:, :k], Xr[:, :k])
        rel = float(np.max(np.abs(sp[:k] - sr[:k]) / np.abs(sr[:k])))
        checked.append((k, b, sine, rel))
        if not (sine <= b and rel <= b):
            out.append(f"k {k}: sine {sine:.1e}, sigma rel {rel:.1e}, above the bound {b:.1e}")
    if not checked:
        out.append(f"no k with a bound below 1e-6: sigma_1..{w + 1} {ref[:w + 1]}")
    worst = max(checked, key=lambda c: c[2] / c[1]) if checked else None
    line = (f"{name} M {meta['M']} D {meta['D']}: w {w} iters {iters}, sigma {ref[0]:.2e}..{ref[w - 1]:.2e} "
            f"(sigma_(w+1) {ref[w]:.2e}), k checked {[c[0] for c in checked]}"
            + (f", worst k {worst[0]}: sine {worst[2]:.1e} rel {worst[3]:.1e} bound {worst[1]:.1e}" if worst else "")
            + f" ({t1 - t0:.0f} s)")
    out += seeds(s, weak, len(Xp), mutate)
    clusters = [(a + 1, b) for a, b in zip([0] + ends[:-1], ends)]
    line += "; clusters " + " ".join(f"{a}-{b}" if b > a else f"{a}" for a, b in clusters)
    for c in checked:
        line += f"\n    k {c[0]}: sine {c[2]:.2e}, sigma rel {c[3]:.2e}, bound {c[1]:.2e}"
    e64 = np.abs(sp64[:w] - sr[:w]) / np.abs(sr[:w])
    line += ("\n    not judged: numpy's f64 eigh of the Python Gram matrix (junk_subspace's Rayleigh-Ritz) against "
             "rust, sigma rel " + " ".join(f"{x:.1e}" for x in e64))
    return out, line


def case_order(path, threads, mutate):
    """the od_s case: its differences (none: the binding refused form S's LU) and a line"""
    from form_s import a_to_s, make_solver_s
    zq, meta = drv.load_q(path)
    z = o8_of_q(zq)
    M, nodes = meta["M"], list(meta["nodes"])
    s = make_solver_s(meta["D"], M, nodes, kt=meta["kt"], kc=meta["kc"], ks=meta["ks"], threads=threads,
                      kfreeze=meta.get("kfreeze"), segs=meta.get("segs"))
    if not meta.get("segs"):
        s.set_segs(s.plan(z[0], z[1], 1e-32, 0.05))
    t0 = time.time()
    if mutate == "order":
        s.newton_o([np.ascontiguousarray(p) for p in z])
    else:
        s.newton_s([np.ascontiguousarray(p) for p in a_to_s(z, M, len(nodes))])
    head = f"od_s M {M} D {meta['D']}: form A order {s.size}"
    try:
        s.weak_subspace(2, 1, seed=1, lu="od")
    except ValueError as e:
        line = f"{head}, refused: {e} ({time.time() - t0:.0f} s)"
        return ([] if "order" in str(e) else [f"refused for another reason: {e}"]), line
    return ["Solver.weak_subspace took the stored LU"], f"{head}, taken ({time.time() - t0:.0f} s)"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--cases", default="dd,qd,od,od_s")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--w", type=int, default=8)
    ap.add_argument("--iters", type=int, default=8)
    ap.add_argument("--dd_state", default=DD_STATE)
    ap.add_argument("--qd_state", default=QD_STATE)
    ap.add_argument("--mutate", default="", choices=["", "lu", "sign", "seed", "order"])
    a = ap.parse_args()
    s0 = drv.make_solver(4.0, 8, threads=1)
    if not hasattr(s0, "weak_subspace"):
        sys.exit("subspace_check: this hpkernel has no Solver.weak_subspace")
    bad = 0
    for name in a.cases.split(","):
        path = {"dd": a.dd_state, "qd": a.qd_state, "od": a.qd_state, "od_s": a.qd_state}[name]
        if name == "od_s":
            diff, line = case_order(path, a.threads, a.mutate)
        else:
            diff, line = case(name, path, a.w, a.iters, a.threads, a.mutate)
        head, _, rest = line.partition("\n")
        print(f"{head}: {'within the bounds' if not diff else 'DIFFERS'}" + ("\n" + rest if rest else ""), flush=True)
        for x in diff:
            print("    " + x)
        bad += bool(diff)
    if bad:
        print(f"FAIL: {bad} case(s) differ" + (f" (control {a.mutate}: fires)" if a.mutate else ""))
        sys.exit(1)
    print("PASS: every case within its bounds" + (f" (control {a.mutate} did NOT fire)" if a.mutate else ""))
    sys.exit(0)


if __name__ == "__main__":
    main()
