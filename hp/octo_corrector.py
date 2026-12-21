"""The octo-double corrector of the large-D chain (notes/OCTO_DOUBLE.md 5): the pinned system's Newton in octo-double
(eight f64 parts, Solver.residual_o, newton_o and olu_solve, M = 32 only), with the horizon data eliminated by the
quad-double projection above its switch, as the quad-double corrector (hpkernel.driver.newton_qd on pinning.PinnedQ,
reseed.ElimQ) does one level down. anm_run.py --corrector od runs it.

PinnedO: the held harmonics' offset c (PinnedSolver's ch, cl) on the octo-double methods: F - c, and the step
-J^-1 (F - c) = dz + J^-1 c through the octo-double LU. newton_od: newton_qd's 'full' mode in octo-double (a trial
z + lam dz is accepted when its own correction is smaller than dz, or its max |F| <= tol). ElimO: ElimQ for
eight-part iterates. save_o, load_o: eight-part states in save_q's layout plus four more parts, which load_q reads as
the first four.

The octo-double helpers (od_add_dd, od_axpy) are multidouble's from f092018 on; they are imported where they are
used, so that a module importing this one runs on the older packages the runners have.

    python3 octo_corrector.py planted RAW STATE.npz [--threads 3] [--rel 1e-12] [--seed 1] [--qd 1] [--od 1]
        [--Delta_ref D] [--last 0] [--mutate_offset qd] [--mutate 10] [--out PREFIX]
    python3 octo_corrector.py wall RAW PRED.npz [--threads 3] [--qd 0] [--F_max 1e-36] [--mutate_offset qd]
        [--mutate 10] [--out PREFIX] [--reseed_o 0] [--held_o 0]
    (planted and wall take --switch S, ElimO's projection switch, 1e-15 by default; anm_run.py --elim_switch, #700;
    and --full_drop F, newton_od's full_drop with either test, 0 by default; anm_run.py --od_full_drop, #709, #777;
    and --broyden 1, newton_od's Broyden updates, with --accept natural; anm_run.py --od_broyden)
    python3 octo_corrector.py horizon RAW STATE.npz [--threads 3] [--steps 3] [--mutate_h sign]
    python3 octo_corrector.py digits [--mutate 2]

`planted` is check (a) of notes/OCTO_DOUBLE.md 5 (a converged state moved by a known amount, corrected in
octo-double and in quad-double), `wall` check (b) (a stored prediction where the quad-double corrector stalls). The
controls --mutate_offset qd and --mutate 10 must make them fail. `horizon` is the planted check of
Reseeder.refine_o (its docstring); --steps 0, --mutate_h sign and --mutate_h badlu_keep must make it fail, and
--mutate_h badlu (a poor first LU that refine_o refactors) must pass. Each exits 1 when its check
fails. `digits` checks delta_digits, the 40-digit Delta anm_run.py prints (#556); --mutate 2 must make it fail."""
import json

import numpy as np
from hpkernel.driver import Solver, _ladder_own, _newton_qd_ladder, _weak_rust, qmax, qparts
from multidouble import qd_add_dd


def o8(z):
    """an octo-double vector's eight parts as contiguous float64 arrays"""
    return tuple(np.ascontiguousarray(np.asarray(p, dtype=float)) for p in z)


def o8_of_q(zq):
    """a quad-double vector's four parts promoted to eight (the lower four zero): the same values exactly"""
    zero = np.zeros(len(zq[0]))
    return o8(tuple(zq) + (zero, zero, zero, zero))


def q4_of_o(zo):
    """an octo-double vector rounded to quad-double: its first four parts plus the rest's sum (float64, from the
    smallest up), renormalized by qd_add_dd, as OD::to_qd does; the rounding is about 2^-212 of each entry"""
    zo = o8(zo)
    tail = zo[4] + (zo[5] + (zo[6] + zo[7]))
    return tuple(np.ascontiguousarray(np.asarray(p)) for p in qd_add_dd(zo[0], zo[1], zo[2], zo[3], tail, np.zeros(len(tail))))


def omax(F):
    """max |F| of a residual in parts (two, four or eight), to f64 accuracy"""
    return float(np.abs(np.asarray(F[0]) + np.asarray(F[1])).max())


def floor_accept(F, dz, dDelta, delta_tol, F_max, dz_max):
    """newton_od's floor rule (#966): an iterate is accepted when its own Newton correction is small in Delta
    (|dDelta| <= delta_tol) and in every unknown (max |dz| <= dz_max), with max |F| <= F_max. Off at delta_tol 0."""
    return bool(delta_tol > 0 and F <= F_max and dz <= dz_max and abs(dDelta) <= delta_tol)


def delta_digits(z, digits=40, parts=None):
    """Delta, the last unknown, as the exact sum of the last entries of all parts of z (or of the first `parts`), to
    `digits` significant digits (#556). The sum is taken at 64 x 53 bits, beyond any exponent spread that matters
    at 40 digits."""
    import mpmath as mp
    with mp.workprec(64 * 53):
        s = mp.fsum(mp.mpf(float(np.asarray(p)[-1])) for p in list(z)[:parts])
        return mp.nstr(s, digits, strip_zeros=False)


def digits_check(argv):
    """delta_digits on a planted eight-part value (140 digits split greedily into doubles) must give its first 40
    digits, and the first two parts alone must give a different value (the print reads more than double-double).
    One ulp of the last part does not show at 40 digits (it is about 1e-128 relative), which is printed. --mutate 2
    sums only two parts, and the check must then fail."""
    import mpmath as mp
    mutate = int(argv[argv.index("--mutate") + 1]) if "--mutate" in argv else None
    mp.mp.dps = 150
    x = mp.pi / 2 + mp.e * mp.mpf(10) ** -37
    r, z = x, []
    for _ in range(8):
        h = float(r)
        z.append(np.array([0.0, h]))
        r -= mp.mpf(h)
    want = mp.nstr(x, 40, strip_zeros=False)
    got = delta_digits(z, parts=mutate)
    two = delta_digits(z, parts=2)
    z_ulp = list(z)
    z_ulp[7] = np.array([0.0, float(np.nextafter(z[7][-1], np.inf))])
    ulp = delta_digits(z_ulp)
    ok = got == want and two != want
    print(f"  planted {want}\n  printed {got}{'  (--mutate ' + str(mutate) + ')' if mutate else ''}\n"
          f"  two parts {two}\n  last part one ulp up {ulp} ({'same' if ulp == delta_digits(z) else 'differs'} at 40 digits)", flush=True)
    print(f"  {'PASS' if ok else 'FAIL'}: the print equals the planted value to 40 digits and the two-part sum differs",
          flush=True)
    return 0 if ok else 1


def save_o(path, z, meta):
    """an eight-part state: save_q's keys (zh, zl, z2, z3: load_q reads the first four parts) and z4..z7"""
    z = o8(z)
    np.savez(path, zh=z[0], zl=z[1], z2=z[2], z3=z[3], z4=z[4], z5=z[5], z6=z[6], z7=z[7], meta=json.dumps(meta))


def load_o(path):
    """(z, meta) with z eight parts; a state saved by save_q or save has zero lower parts"""
    d = np.load(path)
    z = qparts(d["zh"], d["zl"], d["z2"] if "z2" in d else None, d["z3"] if "z3" in d else None)
    zero = np.zeros(len(z[0]))
    z = tuple(z) + tuple(np.asarray(d[k]) if k in d else zero for k in ("z4", "z5", "z6", "z7"))
    return o8(z), json.loads(str(d["meta"]))


def has_o(path):
    """whether a stored state carries eight parts (save_o)"""
    return "z7" in np.load(path)


_NOTICED = set()        # the fallback notices printed once per run


class PinnedO:
    """PinnedQ's offset for the octo-double methods: the kernel's frozen rows read coefficient - held value, so the
    octo-double Newton converges to the pinned solution. ch, cl: the PinnedSolver's offset. residual_o returns F - c in
    eight parts. newton_o returns (dz, F hi, F lo, pivots) as Solver.newton_o does, with dz + J^-1 c in octo-double and
    F - c formed from an octo-double residual_o: the kernel's F there is rounded to double-double, 2^-106 |c| ~ 1e-35
    on the held rows (|c| ~ 8e-4), above the tolerance. mutate_offset (the control): 'qd' adds J^-1 c through the
    quad-double LU at the point's quad-double rounding instead of the octo-double one. c8: the offset in eight parts
    (PinnedSolver's c8, anm_run.py --held_o 1), used instead of ch, cl in residual_o and in the step. newton_o takes
    F from the kernel's newton_o itself (kept_residual), the same bits as residual_o at its point."""

    def __init__(self, s, ch, cl, mutate_offset="", c8=None):
        self.s = s
        self.ch, self.cl = np.ascontiguousarray(ch), np.ascontiguousarray(cl)
        self.zero = np.zeros(len(self.ch))
        self.mutate_offset = mutate_offset
        self.c8 = None if c8 is None else o8(c8)

    def __getattr__(self, name):
        return getattr(self.s, name)

    def minus_c(self, F):
        """F - c in eight parts, F a residual of the kernel in eight parts"""
        from multidouble import od_add_dd, od_axpy
        if self.c8 is not None:
            return o8(od_axpy(-1.0, *self.c8, *o8(F)))
        return o8(od_add_dd(*o8(F), -self.ch, -self.cl))

    def residual_o(self, z, mutate=0):
        return self.minus_c(self.s.residual_o(list(o8(z)), mutate=mutate))

    def kept_residual(self, z, mutate=0):
        """the octo-double residual the last newton_o formed, when it was at z with mutate (Solver.newton_o_residual,
        residual_o's bits there), else None. None also when s is not the kernel's Solver itself (a wrapper's newton_o
        may not be its residual's), when residual_o is overridden, or when the build has no newton_o_residual (with a
        notice)."""
        if not isinstance(self.s, Solver) or type(self).residual_o is not PinnedO.residual_o or "residual_o" in vars(self):
            return None
        if not hasattr(self.s, "newton_o_residual"):
            if "newton_o_residual" not in _NOTICED:
                _NOTICED.add("newton_o_residual")
                print("  PinnedO: this hpkernel has no Solver.newton_o_residual; each step forms its residual again",
                      flush=True)
            return None
        return self.s.newton_o_residual(list(z), mutate=mutate)

    def newton_o(self, z, mutate=0):
        from multidouble import od_axpy
        z = o8(z)
        d, _, _, pmin, pmax = self.s.newton_o(list(z), mutate=mutate)
        F = self.kept_residual(z, mutate=mutate)          # this newton_o's residual, read before any other call
        if self.mutate_offset == "qd":
            self.s.newton_q(*q4_of_o(z), mutate=mutate)
            x = o8_of_q(self.s.qlu_solve(self.ch, self.cl, self.zero, self.zero))
        elif self.c8 is not None:
            x = o8(self.s.olu_solve(list(self.c8)))
        else:
            x = o8(self.s.olu_solve([self.ch, self.cl] + [self.zero] * 6))        # J^-1 c
        d = o8(od_axpy(1.0, *x, *o8(d)))
        F = self.residual_o(z, mutate=mutate) if F is None else self.minus_c(F)
        return d, F[0], F[1], pmin, pmax


def _od_ladder_why(s, mutate, accept, junk_w, lam_stall, on_first, scale_c, trace, strong_chord, full_drop,
                   abort_theta, weak_first, floor_delta, broyden, info, times, it_max):
    """None when newton_od's call can run on the ladder (Solver.newton_ladder with an offset), else why not"""
    # a wrapper's newton_ladder would solve the wrapped equations: only PinnedO itself over a bare Solver
    if type(s) is not PinnedO or not isinstance(s.s, Solver):
        return f"the ladder runs PinnedO over a bare Solver only, not a {type(s).__name__}"
    if s.mutate_offset or mutate:
        return "mutate and mutate_offset are the Python loop's controls"
    if accept != "own":
        return f"accept {accept!r} runs in the Python loop"
    if it_max < 1:
        return "it_max 0: the Python loop judges the start, which the ladder does not"
    opts = dict(lam_stall=lam_stall, strong_chord=strong_chord, full_drop=full_drop, abort_theta=abort_theta,
                weak_first=weak_first, floor_delta=floor_delta, broyden=broyden, times=times)
    on = [k for k, v in opts.items() if v] + [k for k, v in dict(on_first=on_first, scale_c=scale_c, trace=trace,
                                                                 info=info).items() if v is not None]
    if on:
        return f"{', '.join(on)} run in the Python loop"
    if not _ladder_own(s.s, offset=True):
        if "newton_ladder_od" not in _NOTICED:
            _NOTICED.add("newton_ladder_od")
            print("  note: this hpkernel has no Solver.newton_ladder with an offset; newton_od runs its Python loop",
                  flush=True)
        return "this hpkernel has no Solver.newton_ladder with an offset"
    if junk_w and "8, 8, od" not in (type(s.s).newton_ladder.__doc__ or ""):
        if "newton_ladder_od_basis" not in _NOTICED:
            _NOTICED.add("newton_ladder_od_basis")
            print("  note: this hpkernel's Solver.newton_ladder removes directions in quad-double only; newton_od's "
                  "junk_w runs its Python loop", flush=True)
        return "this hpkernel's Solver.newton_ladder removes directions in quad-double only"
    return None


def chord_strong(s, z, d, k, it_max=10, tol=1e-40, tol_dz=1e-45, mutate=0, verbose=True):
    """#528/#674: the full first step z + d, then the strong rows solved by the chord through the LU factored at z
    (s's last newton_o), keeping the step's weak coordinates. V: the k weakest right singular directions of J0
    (junk_subspace_o with every direction kept). Per step x = J0^-1 F(z_c) and dw = (I - V V^T) x, applied twice:
    J0^-1 (I - U U^T) F for exact singular vectors, but with the f64 projection's error relative to |x| instead of to
    the strong rows' residual, which J0^-1 would amplify by 1/sigma into the weak coordinates. One residual and one
    solve per step. Stops when |dw| (max of its leading part) < tol_dz or max |F| <= tol, when two steps in a row cut
    |dw| by less than 0.3 (one non-contracting step is allowed, as #528's strong_solve), or when |dw| grows by more
    than 2 (a failure). mutate_chord="noproj" (the control) keeps V's components. Returns (z_c, ok, dict)."""
    import time
    from multidouble import od_axpy
    t0 = time.time()
    V, sig, _ = junk_subspace_o(s, k, delta_max=2.0)       # |component| <= 1 always, so every direction is kept
    zero8 = np.zeros(len(z[0]))

    def drop_V(x):
        for _ in range(2):
            c = V @ (V.T @ (np.asarray(x[0]) + np.asarray(x[1])))
            x = o8(od_axpy(-1.0, np.ascontiguousarray(c), *([zero8] * 7), *x))
        return x
    zc = o8(od_axpy(1.0, *o8(d), *o8(z)))
    steps, ok = [], True
    for j in range(it_max):
        try:
            Fc = o8(s.residual_o(zc, mutate=mutate))
            fmax = omax(Fc)
            if not np.isfinite(fmax):
                ok = False
                break
            if fmax <= tol:
                steps.append((fmax, 0.0))
                break
            x = o8(s.olu_solve([np.ascontiguousarray(q) for q in Fc]))
        except ValueError:
            ok = False
            break
        dw = x if CHORD_MUT.get("noproj") else drop_V(x)
        ndw = float(np.abs(np.asarray(dw[0])).max())
        steps.append((fmax, ndw))
        if verbose:
            print(f"    on 0 chord {j}: max|F| {fmax:.2e}, |dw| {ndw:.3e}", flush=True)
        if not np.isfinite(ndw) or (len(steps) >= 2 and ndw > 2 * steps[-2][1]):
            ok = False
            break
        zc = o8(od_axpy(-1.0, *dw, *zc))
        if ndw < tol_dz:
            break
        if len(steps) >= 3 and ndw > 0.3 * steps[-2][1] and steps[-2][1] > 0.3 * steps[-3][1]:
            break
    return zc, ok, dict(sigma=[float(x) for x in sig], steps=steps, seconds=round(time.time() - t0, 2))


CHORD_MUT = {}          # chord_strong's control: {"noproj": True} keeps the weak components of each correction
# newton_od_toy.py's controls of full_drop (#709): 'floor1' accepts a full step on any decrease of |F|.
# 'noline' omits the own test's line for a trial accepted by the drop (#816).
DROP_MUT = {"floor1": False, "noline": False}
# newton_od_toy.py's control of a failed projection's reason (#824): 'nowhy' omits newton_od's line. proj_check.py's
# control of ElimO's octo-double projection (#1032): 'o_nobar' accepts it whatever it ends at.
PROJ_MUT = {"nowhy": False, "o_nobar": False}
# od_broyden_check.py's controls of newton_od's Broyden updates: 'norank1' drops their rank-one terms, so each update
# step is the chord's simplified Newton step through the last factors; 'norefuse' takes every update step, whatever
# its contraction
QN_MUT = {"norank1": False, "norefuse": False}
QN_PREC = 160           # bits of the updates' scalars, formed from double-double inner products
QN_TINY = 1e-290        # |s|^2 below this leaves double-double's range (its lower part subnormal): factors anew


def _qn_dot(a, b):
    """<a, b> of two eight-part vectors from their leading two parts in double-double (multidouble's dd_dot, to about
    (n / 8 + 12) 2^-106 of sum |a_i b_i|), as an mpf at QN_PREC bits"""
    import mpmath as mp
    from multidouble import dd_dot
    h, lo = dd_dot(*(np.ascontiguousarray(np.asarray(p, dtype=float)) for p in (a[0], a[1], b[0], b[1])))
    with mp.workprec(QN_PREC):
        return mp.mpf(float(h)) + mp.mpf(float(lo))


def _qn_axpy(c, x, y=None):
    """y + c x in octo-double (y = 0 when None), the mpf c applied as its double-double rounding, c_hi x then c_lo x"""
    import mpmath as mp
    from multidouble import od_axpy
    with mp.workprec(QN_PREC):
        ch = float(c)
        cl = float(c - ch)
    x = o8(x)
    y = o8([np.zeros(len(x[0]))] * 8) if y is None else o8(y)
    r = o8(od_axpy(ch, *x, *y))
    return o8(od_axpy(cl, *x, *r)) if cl != 0.0 else r


def _olu_owner(s):
    """the Solver whose octo-double LU s's olu_solve solves with: s itself, or the Solver under wrappers that pass
    olu_solve on to it (PinnedO, ElimO); None when a class on the way has an olu_solve of its own"""
    while not isinstance(s, Solver):
        own = getattr(s, "__dict__", {})
        if "olu_solve" in own or any("olu_solve" in vars(c) for c in type(s).__mro__):
            return None
        s = own.get("so", own.get("s"))
        if s is None:
            return None
    return s


def _weak_o(s, w, iters, seed, engine):
    """(basis, sigma) of Solver.weak_subspace on the octo-double LU (multisolver's subspace::weak_subspace, lu "od",
    driver._weak_rust) for weak_subspace_o and junk_subspace_o, or None for their Python iteration: "auto" takes it
    where the build has it and s solves with its Solver's LU (_olu_owner), "rust" takes it or raises"""
    if engine not in ("auto", "py", "rust"):
        raise ValueError(f"engine must be 'auto', 'py' or 'rust', not {engine!r}")
    if engine == "py":
        return None
    base = _olu_owner(s)
    if base is not None and hasattr(base, "weak_subspace") and '"od"' not in (type(base).weak_subspace.__doc__ or ""):
        if engine == "rust":
            raise ValueError("engine 'rust': this hpkernel's Solver.weak_subspace takes no octo-double LU")
        if "weak_subspace_od" not in _NOTICED:
            _NOTICED.add("weak_subspace_od")
            print("  note: this hpkernel's Solver.weak_subspace takes no octo-double LU; the octo-double weak "
                  "directions come from the Python iteration", flush=True)
        return None
    return _weak_rust(base if base is not None else s, w, iters, seed, engine, "od")


def weak_subspace_o(s, w, iters=6, seed=0, engine="auto"):
    """orthonormal basis (L, w) of the w weakest right singular directions of the Jacobian of s's last octo-double LU:
    subspace iteration on (J^T J)^-1 by olu_solve, transposed then plain, each product's leading part (f64
    directions). engine (_weak_o): "auto" multisolver's subspace::weak_subspace on that LU where it can, else the
    iteration here; "py" the iteration here; "rust" the binding or an error. They agree to the iteration's
    convergence, not bit for bit (hp/subspace_check.py --cases=od); multisolver's basis is its Rayleigh-Ritz vectors,
    weakest first."""
    r = _weak_o(s, w, iters, seed, engine)
    if r is not None:
        return r[0]
    L = s.size
    zero = np.zeros(L)
    V = np.linalg.qr(np.random.default_rng(seed).standard_normal((L, w)))[0]
    for _ in range(iters):
        V = np.linalg.qr(_olu_normal(s, V, zero))[0]
    return V


def _olu_normal(s, V, zero):
    """(J^T J)^-1 V column by column with s's octo-double LU, as weak_subspace_o's products: the transposed solve's
    leading part, then the plain solve's"""
    def apply(v):
        y = s.olu_solve([np.ascontiguousarray(v)] + [zero] * 7, True)
        return np.asarray(s.olu_solve([np.ascontiguousarray(np.asarray(y[0]))] + [zero] * 7, False)[0])
    return np.column_stack([apply(V[:, j]) for j in range(V.shape[1])])


def junk_subspace_o(s, w, delta_max=1e-2, iters=6, seed=0, engine="auto"):
    """the w weakest right singular directions of the Jacobian of s's last octo-double LU (weak_subspace_o),
    Rayleigh-Ritz, keeping those whose Delta component is below delta_max ("junk": at large D p1's highest harmonics,
    which carry no Delta; notes/QUAD_DOUBLE.md 13.29), orthonormal; with the kept and the other singular values
    (junk_subspace_q's octo twin). engine: as weak_subspace_o's; multisolver's directions are already its
    Rayleigh-Ritz vectors, and a direction whose Rayleigh-Ritz eigenvalue is not positive is not weak and is in
    neither list, as in junk_subspace_q."""
    L = s.size
    r = _weak_o(s, w, iters, seed, engine)
    if r is not None:
        X, sig = r
        weak = np.isfinite(sig)
        keep = weak & (np.abs(X[-1, :]) < delta_max)
        return (np.linalg.qr(X[:, keep])[0] if keep.any() else np.zeros((L, 0))), sig[keep], sig[weak & ~keep]
    V = weak_subspace_o(s, w, iters=iters, seed=seed, engine="py")
    W = _olu_normal(s, V, np.zeros(L))
    H = V.T @ W
    ev, U = np.linalg.eigh((H + H.T) / 2)
    X = V @ U
    X /= np.linalg.norm(X, axis=0)
    sig = 1 / np.sqrt(np.maximum(ev, 1e-300))
    keep = (ev > 0) & (np.abs(X[-1, :]) < delta_max)
    return (np.linalg.qr(X[:, keep])[0] if keep.any() else np.zeros((L, 0))), sig[keep], sig[~keep]


def newton_od(s, z, tol=1e-40, it_max=12, max_halvings=8, verbose=True, mutate=0, junk_w=0, delta_max=1e-2, tol_dz=1e-45,
              lam_stall=0.0, on_first=None, scale_c=None, trace=None, accept="own", strong_chord=0, chord_it=10,
              full_drop=0.0, abort_theta=0.0, abort_it=1, weak_first=0, floor_delta=0.0, floor_F=1e-30, floor_dz=1e-30,
              broyden=0, broyden_theta=0.5, broyden_max=20, info=None, times=0, engine="auto"):
    """Newton in octo-double from the eight-part state z on s (PinnedO, or ElimO around it): newton_qd's mode 'full'
    one level up (hpkernel.driver.newton_qd, its acceptance rule). A trial z + lam dz (lam = 1, 1/2, ...,
    2^-max_halvings) is accepted when the Newton correction there, with its own Jacobian, is smaller than dz (max norms
    of the leading parts), or when its max |F| <= tol. Stops when max |F| <= tol (converged), when no trial is accepted
    (stalled), or after it_max steps. A trial whose Jacobian is not finite or singular is rejected. Returns (z, hist,
    converged), hist one record per step as newton_qd's. junk_w > 0: as newton_qd's junk mode, the junk among the
    junk_w weakest directions of the first Jacobian (junk_subspace_o: no Delta content) is removed from every step and
    every correction it is judged by, and the iteration also ends converged when that projected correction falls below
    tol_dz (the residual left is the junk's). lam_stall > 0: the iteration also stops, not converged, when two
    accepted steps in a row had lam at or below lam_stall: past D 232 a step that is too long creeps at lam 1/64 to
    1/32 with max |F| falling one percent per iteration, and it_max of those cost an hour (#461). on_first: called
    once as on_first(z, dz) with the start and its first Newton step (eight parts each), before any trial.

    scale_c (f64, one per unknown): the test compares the corrections in the unknowns y = D_c^-1 z of the equilibrated
    system D_r J D_c (near_null_eq.py, #504), max |D_c^-1 dz_trial| < max |D_c^-1 dz| instead of the leading parts' max
    norms. A row scaling does not change the Newton correction, a column scaling does. Each record then also carries
    dz_eq, dz_eq_new and every trial (lam, max |F|, both sides of both tests). verbose >= 2 prints every trial, verbose 1
    the refused ones (#666). trace: a
    list that gets each trial's leading parts of dz and of its correction (#504's planted check).

    accept="natural": Deuflhard's natural monotonicity test (Newton Methods for Nonlinear Problems, Springer 2004, sec.
    3.3; NLEQ's restricted form). A trial z + lam dz is judged by the simplified Newton correction there, J(z)^-1
    F(z + lam dz) through the LU already factored at z (s.olu_solve: one residual and one solve per trial, no new
    Jacobian; on ElimO the trial is projected first and the projection's displacement is part of the correction, as
    in ElimO.newton_o), and accepted when it is at most (1 - lam/4) times dz in the same norm, or when its max |F| <= tol; the
    Jacobian and LU at the accepted point are formed once, for the next step. The default ("own") judges each trial by
    its own Newton correction, a new Jacobian and LU per trial: near a nearly singular root the weak directions of
    J(z + lam dz) turn against z's, and that correction can be large for a step that brought z closer (#634, #644).
    full_drop=f > 0 (the natural test, #709; the own test, #777): a full-step trial (lam = 1) is also accepted when its
    max |F| is at most f times the iterate's, whatever its theta or its own correction. Near a nearly singular root the
    simplified correction is the weak directions' amplification of a tiny residual, and the trial's own correction can
    lie wholly in junk directions its Jacobian cannot see (#752: p1's harmonic-13 pair at D 118), so neither test's
    refusal there need mean the step failed. It is not affine-invariant, and 0 (the default) leaves both tests as they
    were.

    abort_theta=R > 0 (with accept="natural", #784): the attempt stops, not converged, when the full-step trial of
    iteration 1 has theta above R. Over #603's and #608's logs every attempt with theta there above 7e9 ran to the step
    limit and every converged one had at most 5.8e6 (hp/abort_replay.py), so R = 1e8 refuses at iteration 1 what would
    otherwise cost an hour or more. 0 (the default) leaves the test as it was. abort_it=K applies the same test at
    iterations 1 to K: #608's d10 attempt at a = 0.4547 had theta 2.8e-7 at iteration 1 and 6.0e12 at iteration 2,
    where no converged attempt in those logs exceeds 1.5e5.

    strong_chord=k > 0 (#674): the first step is taken whole, and then only the strong rows are solved, by the chord
    dw = (I - V V^T) J0^-1 F through the start's LU (chord_strong, V the k weakest right singular directions of J0), at
    most chord_it steps. At #499's starts the weak equations are affine once the strong rows are solved, with the
    first move as their root (#528), so the chord's point is the solution to the chord's precision. It is accepted by
    the natural test against the first step (theta at most 0.75, or max |F| <= tol), and the iteration continues from
    it with the chosen test; refused, the first step's trials run as without the chord.
    weak_first=1 (with strong_chord k, #944): for the first iteration the k weakest right directions of J0 take the junk
    subspace's place: the first step and the correction each of its trials is judged by leave them out, so the weak
    coordinates stay at the start's while the strong rows are solved, and only the later Newton steps move them. Past D 233 at orders 150 and 160 the whole first step moves |F| from 1.8e-33 to 7.9e9
    along those directions, whose second derivative is about 6e37, so their basin is far below the step's size.

    floor_delta=B > 0 (#966): the iteration also ends converged, above tol, at an iterate whose own Newton correction
    has |dDelta| <= B and max |dz| <= floor_dz, with max |F| <= floor_F (floor_accept). Delta's first-order error is
    then |dDelta|. At D 251.2845 a state at max |F| 3.5e-35 had dDelta 3.1e-39, and its re-solve at a lower tol moved
    Delta by that amount (notes/LARGE_D_WALL.md). 0 (the default) leaves the iteration as it was.

    broyden=1 (with accept="natural", junk_w 0 and no scale_c): Broyden's good updates between factorizations (C. G.
    Broyden, Math. Comp. 19 (1965) 577), in the error-oriented form QNERR (Deuflhard, Newton Methods for Nonlinear
    Problems, Springer 2004, ch. 2) as multisolver's newton_quasi (quasi.rs, 0.2.1) applies it. After a full-step trial
    (lam 1, no direction removed) accepted with |db| / |dz| < broyden_theta (2-norms, db its simplified correction
    through the factors at z), no Jacobian is formed there: the next step is s = v / (1 - alpha), v the simplified
    correction, alpha = <s_k, v> / |s_k|^2, and at its point v is the simplified correction through the same factors
    followed by the updates v += s_i <s_(i-1), v> / |s_(i-1)|^2. An update step is taken when Theta = |v| / |s| <
    broyden_theta, or when its max |F| <= tol. Refused, the factors are formed at the iterate it started from and that
    iteration's trials run as without the updates. Each update step costs one projection, one residual and one solve. On
    ElimO the simplified correction includes the projection's displacement, as the natural test's does, so the updates
    solve F(P(z)) + J_r (z - P(z)) = 0 with J_r the last factors, whose root near the solution is the projected
    system's. The factors are formed again at the new iterate after broyden_max updates, when 1 / |s|^2 is not finite,
    and with floor_delta > 0 at an iterate with max |F| <= floor_F, so that the floor rule reads its own Newton
    correction. A trial (or the strong chord's point) with max |F| <= tol ends the iteration converged without the
    factors there: a caller that needs them forms them (anm_run.base_lu_o). The scalars are formed in QN_PREC bits from
    double-double inner products of the leading two parts (_qn_dot) and applied in octo-double as double-double numbers
    (_qn_axpy). info (a dict) receives the factorizations formed (lus), the update steps taken (quasi) and refused
    (refused). 0 (the default) leaves the iteration as it was.

    times=1 (anm_run.py --od_times 1): the line "od times: ..." at the end, the seconds of the factorizations (newton_o;
    on ElimO the start's and the strong chord's include their point's projection), of the trials' projections, of their
    residuals and solves, and of the updates' vector operations (_qn_dot, _qn_axpy), with their counts. The seconds are
    only measured and printed. 0 (the default) prints nothing.

    engine: "auto" runs the plain path (a PinnedO over a bare Solver, accept "own", none of the options above,
    junk_w 0) on multisolver's ladder, one octo-double stage with the trial's own correction rule on F - c
    (Solver.newton_ladder with PinnedO's offset; driver._newton_qd_ladder), where the build has it, and this loop
    otherwise; "py" this loop; "rust" the ladder or an error. junk_w runs on the ladder only with "rust": there the
    start's Jacobian is factored twice and the stage stops on tol_dz alone. With junk_w the stage removes
    junk_subspace_o's directions of the start's Jacobian from every correction in octo-double, where this loop
    removes them in f64, and ends converged at a correction at most tol_dz. The two agree to the solve's tolerance,
    not bit for bit: the ladder solves J dz = -(F - c) once, where PinnedO adds J^-1 c to the kernel's step
    (hp/newton_od_check.py)."""
    import time
    from multidouble import od_axpy
    if engine not in ("auto", "py", "rust"):
        raise ValueError(f"engine must be 'auto', 'py' or 'rust', not {engine!r}")
    if engine != "py":
        why = _od_ladder_why(s, mutate, accept, junk_w, lam_stall, on_first, scale_c, trace, strong_chord, full_drop,
                             abort_theta, weak_first, floor_delta, broyden, info, times, it_max)
        if why is None and junk_w and engine == "auto":
            why = "junk_w"
        if why is None:
            c = s.c8 if s.c8 is not None else (s.ch, s.cl)
            V = None
            if junk_w:
                s.s.newton_o(list(o8(z)))
                V, sk, sd = junk_subspace_o(s.s, junk_w, delta_max)
                if verbose:
                    print(f"  od: {V.shape[1]} junk directions frozen (sigma {sk.min() if len(sk) else 0:.0e}.."
                          f"{sk.max() if len(sk) else 0:.0e}), {len(sd)} weak ones with Delta content kept", flush=True)
            try:
                return _newton_qd_ladder(s.s, z, tol, it_max, max_halvings, verbose, 0, 0, False, delta_max,
                                         tol_dz if V is not None and V.shape[1] else 0.0, "dz", V, parts=8, offset=c)
            except ValueError as e:     # the ladder stops on a trial's residual error, which this loop refuses
                if engine == "rust":
                    raise
                if verbose:
                    print(f"  od: multisolver's ladder stopped ({e}); newton_od runs its Python loop from the start",
                          flush=True)
        elif engine == "rust":
            raise ValueError(f"engine 'rust': {why}")
    if broyden and (accept != "natural" or junk_w or scale_c is not None or trace is not None):
        raise ValueError("newton_od: broyden needs accept='natural', junk_w 0, no scale_c and no trace")
    if broyden and not 0.0 < broyden_theta <= 0.5:
        raise ValueError(f"newton_od: broyden_theta must lie in (0, 1/2], not {broyden_theta}")
    z = o8(z)
    eq = scale_c is not None
    if eq:
        scale_c = np.asarray(scale_c, dtype=float)

    def size(d, scaled=eq):
        """the max norm the test compares: of the leading part, or of D_c^-1 times it"""
        return float(np.abs(np.asarray(d[0]) / scale_c).max()) if scaled else float(np.abs(d[0]).max())
    tm = dict(lu=0.0, n_lu=0, proj=0.0, n_proj=0, rs=0.0, n_rs=0, upd=0.0)     # times: seconds and counts

    def timed(key, f, *args, **kw):
        """f(*args, **kw), its seconds added to tm[key] and its count to tm['n_' + key]"""
        t_ = time.time()
        try:
            return f(*args, **kw)
        finally:
            tm[key] += time.time() - t_
            tm["n_" + key] += 1
    st = timed("lu", s.newton_o, z, mutate=mutate)
    hist = []
    V = None
    if junk_w:
        V, sk, sd = junk_subspace_o(s, junk_w, delta_max)
        if verbose:
            print(f"  od: {V.shape[1]} junk directions frozen (sigma {sk.min() if len(sk) else 0:.0e}..{sk.max() if len(sk) else 0:.0e}), "
                  f"{len(sd)} weak ones with Delta content kept", flush=True)
    zero8 = np.zeros(len(z[0]))
    small = 0
    # weak_first (#944): for the first iteration the k weakest right directions of J0 (every one, Delta content or not)
    # take the junk subspace's place, so the first step and the correction it is judged by both leave them out
    weak_V, V_base = None, V
    if weak_first and strong_chord:
        weak_V, _, _ = junk_subspace_o(s, strong_chord, delta_max=2.0)
        if verbose:
            print(f"  od: --od_weak_first: the first step leaves out the {strong_chord} weakest directions", flush=True)

    def proj(d):
        """the eight-part step with its components along V removed"""
        if V is None or V.shape[1] == 0:
            return d
        c = V @ (V.T @ (np.asarray(d[0]) + np.asarray(d[1])))
        return o8(od_axpy(-1.0, np.ascontiguousarray(c), *([zero8] * 7), *o8(d)))
    cnt = dict(lus=1, quasi=0, refused=0)     # factorizations formed (the start's above), update steps taken, refused
    qn = None           # broyden: the updates' steps since the factors, 1 / |s_i|^2, the next step, the iterate's max |F|
    here = None         # broyden: the iterate's projection and displacement, for factors formed there later
    qn_ref = None       # broyden: the refused update step, recorded with the Newton step that follows it
    elim0 = isinstance(s, ElimO)
    base0 = s.so if elim0 else s
    if broyden:
        import mpmath as mp

    def fin(conv):
        """the return value, the counts given to info, and with broyden their line"""
        if info is not None:
            info.update(cnt)
        if broyden and verbose:
            print(f"  od Broyden: {cnt['lus']} factorizations, {cnt['quasi']} update steps, {cnt['refused']} refused",
                  flush=True)
        if times and verbose:
            print(f"  od times: {tm['n_lu']} factorizations {tm['lu']:.1f} s, {tm['n_proj']} trial projections "
                  f"{tm['proj']:.1f} s, {tm['n_rs']} trial residuals and solves {tm['rs']:.1f} s, updates {tm['upd']:.1f} s",
                  flush=True)
        return z, hist, conv

    def factor_at(h):
        """broyden: the factors at an iterate already projected (h: its projection and displacement) and its Newton
        step from the unprojected iterate, as the natural test forms them at an accepted trial; ValueError when not
        finite"""
        cnt["lus"] += 1
        s0 = timed("lu", base0.newton_o, h[0], mutate=mutate)
        sh = (o8(od_axpy(1.0, *h[1], *s0[0])), *s0[1:])
        if not (np.isfinite(sh[0][0]).all() and np.isfinite(sh[1]).all()):
            raise ValueError("the factors at the iterate are not finite")
        return sh

    def qn_line(it, rec, tail):
        if verbose:
            print(f"  on {it}: |F| {rec['F']:.2e} -> {rec['F_new']:.2e}, |dz| {rec['dz']:.2e} -> {rec['dz_new']:.2e}, lam {rec['lam']:g}, "
                  f"dDelta {rec['dDelta']:+.2e}, piv {rec['piv'][0]:.1e}..{rec['piv'][1]:.1e}, {rec['seconds']} s; {tail}",
                  flush=True)

    def qn_begin(d, db, ft, lam):
        """broyden, at an accepted natural trial z + lam d with simplified correction db and max |F| ft: 'converged'
        when ft <= tol; the updates' state when the step is full (lam 1, no direction removed), the floor rule cannot
        apply there and |db| / |d| < broyden_theta (2-norms); else None (the factors are formed there)"""
        if ft <= tol:
            return "converged"
        if lam != 1.0 or not (V is None or V.shape[1] == 0) or (floor_delta > 0 and ft <= floor_F):
            return None
        t_ = time.time()
        with mp.workprec(QN_PREC):
            n2 = _qn_dot(d, d)
            if not n2 > QN_TINY:
                return None
            th2 = float(mp.sqrt(_qn_dot(db, db) / n2))
            if not th2 < broyden_theta:
                return None
            inv0 = 1 / n2
            c = 1 / (1 - _qn_dot(d, db) * inv0)
        nxt = o8(db) if QN_MUT["norank1"] else _qn_axpy(c, db)
        tm["upd"] += time.time() - t_
        return dict(S=[o8(d)], inv=[inv0], next=nxt, F=ft, piv=[st[3], st[4]], theta2=th2)

    for it in range(it_max + 1):
        if it == 1 and weak_V is not None:
            V = V_base          # from the second step on, the weak directions move
        if qn is not None:
            # broyden: the update step s = v / (1 - alpha) from z, through the factors of the last factorization
            if it == it_max:
                break
            nf, t0, sk = qn["F"], time.time(), qn["next"]
            zt = o8(od_axpy(1.0, *sk, *z))
            nwhy = len(s.why) if elim0 else 0
            try:
                ztp = timed("proj", s.project, zt) if elim0 else zt
                disp = o8(od_axpy(-1.0, *zt, *ztp))
                t_ = time.time()
                Ft = o8(base0.residual_o(ztp, mutate=mutate))
                v = o8(od_axpy(-1.0, *o8(s.olu_solve([np.ascontiguousarray(q) for q in Ft])), *disp))
                tm["rs"] += time.time() - t_
                tm["n_rs"] += 1
                good = bool(np.isfinite(np.asarray(v[0])).all() and np.isfinite(np.asarray(Ft[0])).all())
            except ValueError:
                good = False
            ft, Theta = (omax(Ft) if good else float("nan")), float("inf")
            t_ = time.time()
            with mp.workprec(QN_PREC):
                n2 = _qn_dot(sk, sk)
                S, inv = qn["S"] + [sk], qn["inv"] + [1 / n2 if n2 > QN_TINY else mp.inf]
                if good:
                    if not QN_MUT["norank1"]:
                        for i in range(1, len(S)):          # J_(k+1)^-1 = (I + s_i s_(i-1)^T / |s_(i-1)|^2) ... J_r^-1
                            v = _qn_axpy(_qn_dot(S[i - 1], v) * inv[i - 1], S[i], v)
                    Theta = float(mp.sqrt(_qn_dot(v, v) * inv[-1])) if mp.isfinite(inv[-1]) else float("inf")
            tm["upd"] += time.time() - t_
            ok = good and (Theta < broyden_theta or ft <= tol or QN_MUT["norefuse"])
            if verbose:
                print(f"    on {it} update trial {len(S) - 1}: max|F| {ft:.2e}; Theta = |v| / |s| = {Theta:.3e} (bound "
                      f"{broyden_theta:.3f}); {'accepted' if ok else 'refused'}, {round(time.time() - t0, 2)} s", flush=True)
            _why(s, it, 1.0, nwhy, verbose)
            if ok:
                cnt["quasi"] += 1
                z, here = zt, (ztp, disp)
                rec = dict(it=it, F=nf, dz=float(np.abs(sk[0]).max()), dDelta=float(sk[0][-1] + sk[1][-1]), piv=qn["piv"],
                           mode="quasi", lam=1.0, F_new=ft, update=len(S) - 1, Theta=Theta)
                if ft <= tol:
                    rec.update(dz_new=float("nan"), seconds=round(time.time() - t0, 2))
                    hist.append(rec)
                    qn_line(it, rec, f"update {len(S) - 1}, Theta {Theta:.3e}, quasi-Newton")
                    if verbose:
                        print(f"  on {it + 1}: |F| {ft:.2e} converged, Delta {z[0][-1]:.17f} {z[1][-1]:+.4e}", flush=True)
                    hist.append(dict(it=it + 1, F=ft, dz=float("nan"), mode="quasi"))
                    return fin(True)
                why = ("max |F| at most floor_F (the floor rule)" if floor_delta > 0 and ft <= floor_F else
                       f"{len(S) - 1} updates" if len(S) > broyden_max else
                       "|s|^2 out of range" if not mp.isfinite(inv[-1]) else "")
                if not why:
                    t_ = time.time()
                    with mp.workprec(QN_PREC):
                        c = 1 / (1 - _qn_dot(S[-1], v) * inv[-1])
                    nxt = v if QN_MUT["norank1"] else _qn_axpy(c, v)
                    tm["upd"] += time.time() - t_
                    qn = dict(qn, S=S, inv=inv, next=nxt, F=ft)
                    rec.update(dz_new=float(np.abs(nxt[0]).max()), seconds=round(time.time() - t0, 2))
                    hist.append(rec)
                    qn_line(it, rec, f"update {len(S) - 1}, Theta {Theta:.3e}, quasi-Newton")
                    small = 0
                    continue
                # the updates end at the new iterate: its factors, and the next step is Newton's
                qn = None
                try:
                    st = factor_at(here)
                except ValueError:
                    rec.update(dz_new=float("nan"), seconds=round(time.time() - t0, 2))
                    hist.append(rec)
                    if verbose:
                        print(f"  on {it}: the factors at the update step's point are not finite, stopping", flush=True)
                    return fin(False)
                rec.update(dz_new=float(np.abs(st[0][0]).max()), piv=[st[3], st[4]], refactor=why,
                           seconds=round(time.time() - t0, 2))
                hist.append(rec)
                qn_line(it, rec, f"update {len(S) - 1}, Theta {Theta:.3e}, quasi-Newton, factors formed again ({why})")
                small = 0
                continue
            # refused: the factors at z, where the step started, and this iteration's trials as without the updates
            cnt["refused"] += 1
            qn_ref, qn = dict(update=len(S) - 1, Theta=Theta, F=ft), None
            try:
                st = factor_at(here)
            except ValueError:
                hist.append(dict(it=it, F=nf, mode="quasi", lam=0.0, quasi_refused=qn_ref))
                if verbose:
                    print(f"  on {it}: the factors at the iterate are not finite, stopping", flush=True)
                return fin(False)
        nf = omax(st[1:3])
        if V is not None and V.shape[1] and float(np.abs(proj(st[0])[0]).max()) < tol_dz:
            if verbose:
                print(f"  on {it}: projected correction below {tol_dz:.0e} with the junk frozen: converged at |F| {nf:.2e}, "
                      f"Delta {z[0][-1]:.17f} {z[1][-1]:+.4e}", flush=True)
            hist.append(dict(it=it, F=nf, dz=float(np.abs(proj(st[0])[0]).max()), mode="sel", junk_floor=True))
            return fin(True)
        if nf <= tol:
            if verbose:
                print(f"  on {it}: |F| {nf:.2e} converged, Delta {z[0][-1]:.17f} {z[1][-1]:+.4e}", flush=True)
            hist.append(dict(it=it, F=nf, dz=float(np.abs(st[0][0]).max()), mode="full"))
            return fin(True)
        dzf, dDf = float(np.abs(st[0][0]).max()), float(st[0][0][-1] + st[0][1][-1])
        if floor_accept(nf, dzf, dDf, floor_delta, floor_F, floor_dz):
            if verbose:
                print(f"  on {it}: |F| {nf:.2e} above tol at the floor, own correction |dz| {dzf:.2e}, dDelta {dDf:+.2e}: "
                      f"converged by the floor rule (|dDelta| <= {floor_delta:.0e}), Delta {z[0][-1]:.17f} "
                      f"{z[1][-1]:+.4e}", flush=True)
            hist.append(dict(it=it, F=nf, dz=dzf, dDelta=dDf, mode="full", floor=True))
            return fin(True)
        if it == it_max:
            break
        if it == 0 and weak_V is not None:
            V = weak_V
        d = proj(st[0])
        if it == 0 and on_first is not None:
            on_first(z, d)
        nd = size(d)
        t0 = time.time()
        rec = dict(it=it, F=nf, dz=float(np.abs(d[0]).max()) if eq else nd, dDelta=float(d[0][-1] + d[1][-1]), piv=[st[3], st[4]],
                   mode="sel" if V is not None else "full")
        if eq:
            rec.update(dz_eq=nd, trials=[])
        if qn_ref is not None:
            rec["quasi_refused"], qn_ref = qn_ref, None
        if strong_chord and it == 0:
            # #528/#674: keep the first step's weak coordinates and solve the strong rows by the chord through the
            # start's LU (chord_strong). With the strong rows solved the weak equations are affine there (3S = T), and
            # their root is the first move.
            if weak_V is not None:
                rec["weak_first"] = True
            zc, ok_c, chord = chord_strong(s, z, d, strong_chord, chord_it, tol, tol_dz, mutate, verbose)
            theta = float("inf")
            if ok_c:
                # the natural test at the chord's point, through J0's LU (still factored: no newton_o since z)
                try:
                    Fz = o8(s.residual_o(zc, mutate=mutate))
                    xb = o8(s.olu_solve([np.ascontiguousarray(q) for q in Fz]))
                    theta = size(proj(xb)) / nd if nd > 0 else float("inf")
                    ok_c = bool(np.isfinite(theta)) and (theta <= 0.75 or omax(Fz) <= tol)
                except ValueError:
                    ok_c = False
            rec["chord"] = dict(chord, theta=theta, accepted=bool(ok_c))
            if verbose:
                print(f"  on 0: strong chord ({strong_chord} weak directions), {len(chord['steps'])} steps after the full "
                      f"first step; theta at its point {theta:.3e} (bound 0.750): {'accepted' if ok_c else 'refused'}, "
                      f"{round(time.time() - t0, 2)} s", flush=True)
            if ok_c and broyden and omax(Fz) <= tol:
                # broyden: the chord's point is converged, so no factors are formed there
                z = zc
                rec.update(lam=1.0, F_new=omax(Fz), dz_new=float("nan"), seconds=round(time.time() - t0, 2))
                hist.append(rec)
                if verbose:
                    print(f"  on {it}: |F| {nf:.2e} -> {rec['F_new']:.2e}, |dz| {rec['dz']:.2e} -> nan, lam 1, dDelta "
                          f"{rec['dDelta']:+.2e}, piv {st[3]:.1e}..{st[4]:.1e}, {rec['seconds']} s; the chord's point at "
                          f"tol, no factors there", flush=True)
                    print(f"  on {it + 1}: |F| {rec['F_new']:.2e} converged, Delta {z[0][-1]:.17f} {z[1][-1]:+.4e}",
                          flush=True)
                hist.append(dict(it=it + 1, F=rec["F_new"], dz=float("nan"), mode="full"))
                return fin(True)
            refactored = False
            if ok_c:
                refactored = True
                try:
                    cnt["lus"] += 1
                    stt = timed("lu", s.newton_o, zc, mutate=mutate)
                    ok_c = bool(np.isfinite(stt[0][0]).all() and np.isfinite(stt[1]).all())
                except ValueError:
                    ok_c = False
            if ok_c:
                z, st = zc, stt
                rec.update(lam=1.0, F_new=omax(st[1:3]), dz_new=float(np.abs(proj(st[0])[0]).max()),
                           seconds=round(time.time() - t0, 2))
                hist.append(rec)
                if verbose:
                    print(f"  on {it}: |F| {nf:.2e} -> {rec['F_new']:.2e}, |dz| {rec['dz']:.2e} -> {rec['dz_new']:.2e}, "
                          f"lam 1, dDelta {rec['dDelta']:+.2e}, piv {st[3]:.1e}..{st[4]:.1e}, {rec['seconds']} s", flush=True)
                continue
            # refused: unless newton_o ran at zc (and failed), J0's LU is still the one factored at z, and the trial
            # loop below runs as without the chord; otherwise it is factored at z again
            if refactored:
                cnt["lus"] += 1
                st = timed("lu", s.newton_o, z, mutate=mutate)
        lam = 1.0
        qn_new = None
        for _ in range(max_halvings + 1):
            qn_new = None
            zt = o8(od_axpy(lam, *d, *z))
            t1 = time.time()
            nwhy = len(s.why) if isinstance(s, ElimO) else 0
            if accept == "natural":
                # The simplified Newton correction at the trial, through the LU factored at z (no newton_o yet).
                # ElimO projects the trial first, so the correction is (zt' - zt) - J^-1 F(zt'), as its newton_o's.
                elim = isinstance(s, ElimO)
                base = s.so if elim else s
                try:
                    ztp = timed("proj", s.project, zt) if elim else zt
                    disp = o8(od_axpy(-1.0, *zt, *ztp))
                    t_ = time.time()
                    Ft = o8(base.residual_o(ztp, mutate=mutate))
                    xb = o8(s.olu_solve([np.ascontiguousarray(q) for q in Ft]))
                    tm["rs"] += time.time() - t_
                    tm["n_rs"] += 1
                    db = o8(od_axpy(-1.0, *xb, *disp))
                    good = bool(np.isfinite(np.asarray(db[0])).all() and np.isfinite(np.asarray(Ft[0])).all())
                except ValueError:
                    good = False
                theta = size(proj(db)) / nd if good and nd > 0 else float("inf")
                ft = omax(Ft) if good else float("nan")
                ok = good and (theta <= 1 - lam / 4 or ft <= tol)
                fd = 1.0 if DROP_MUT["floor1"] and full_drop > 0 else full_drop
                by_drop = bool(not ok and good and fd > 0 and lam == 1.0 and ft <= fd * nf)
                ok = ok or by_drop
                if verbose:     # each trial, since anm_run's records keep no corrector history
                    print(f"    on {it} trial lam {lam:g}: max|F| {ft:.2e}; simplified correction / |dz| = {theta:.3e} "
                          f"(bound {1 - lam / 4:.3f}); {'accepted' if ok else 'refused'}"
                          + (f" by the full step's drop (max|F| at most {full_drop:g} of {nf:.2e})" if by_drop else "")
                          + f", {round(time.time() - t1, 2)} s", flush=True)
                _why(s, it, lam, nwhy, verbose)
                if by_drop:
                    rec["by_drop"] = True
                if abort_theta > 0 and 1 <= it <= abort_it and lam == 1.0 and not ok and theta > abort_theta:     # #784
                    rec.update(lam=0.0, aborted=theta, seconds=round(time.time() - t0, 2))
                    hist.append(rec)
                    if verbose:
                        print(f"  on {it}: theta at lam 1 {theta:.3e} above abort_theta {abort_theta:g}: attempt refused at "
                              f"iteration {it}", flush=True)
                    return fin(False)
                if ok and broyden:
                    qn_new = qn_begin(d, db, ft, lam)
                if ok and qn_new is None:
                    # the Jacobian at the accepted point, once, for the next step (ElimO.newton_o without a second
                    # projection)
                    try:
                        cnt["lus"] += 1
                        s0 = timed("lu", base.newton_o, ztp, mutate=mutate)
                        stt = (o8(od_axpy(1.0, *disp, *s0[0])), *s0[1:])
                        ok = bool(np.isfinite(stt[0][0]).all() and np.isfinite(stt[1]).all())
                    except ValueError:
                        ok = False
                rec.setdefault("thetas", []).append([lam, theta])
                if ok:
                    break
                lam *= 0.5
                continue
            try:
                cnt["lus"] += 1
                stt = timed("lu", s.newton_o, zt, mutate=mutate)
                good = np.isfinite(stt[0][0]).all() and np.isfinite(stt[1]).all()
            except ValueError:          # a non-finite or singular Jacobian at the trial point
                good = False
            ok = good and (size(proj(stt[0])) < nd or omax(stt[1:3]) <= tol)
            fd = 1.0 if DROP_MUT["floor1"] and full_drop > 0 else full_drop
            by_drop = bool(not ok and good and fd > 0 and lam == 1.0 and omax(stt[1:3]) <= fd * nf)     # #777
            ok = ok or by_drop
            if by_drop:
                rec["by_drop"] = True
            if eq or verbose >= 2 or trace is not None or (verbose and (not ok or by_drop)):
                dt = proj(stt[0]) if good else None
                tr = dict(lam=lam, good=bool(good), accepted=bool(ok), F=omax(stt[1:3]) if good else float("nan"),
                          dz=rec["dz"], dz_t=size(dt, False) if good else float("nan"), seconds=round(time.time() - t1, 2))
                if eq:
                    tr.update(dz_eq=nd, dz_eq_t=size(dt, True) if good else float("nan"))
                    rec["trials"].append(tr)
                # every trial at verbose 2; at 1 the refused ones (#666) and the one the drop accepted (#816)
                if verbose >= 2 or (verbose and (not ok or (by_drop and not DROP_MUT["noline"]))):
                    line = (f"    on {it} trial lam {lam:g}: max|F| {tr['F']:.2e}; raw |dz_t| {tr['dz_t']:.3e} vs |dz| {tr['dz']:.3e}"
                            f" ({'<' if tr['dz_t'] < tr['dz'] else 'not <'})")
                    if eq:
                        line += (f"; eq |dz_t/D_c| {tr['dz_eq_t']:.3e} vs |dz/D_c| {nd:.3e} "
                                 f"({'<' if tr['dz_eq_t'] < nd else 'not <'})")
                    print(line + f"; {'accepted' if ok else 'refused'}"
                          + (f" by the full step's drop (max|F| at most {full_drop:g} of {nf:.2e})" if by_drop else "")
                          + f", {tr['seconds']} s", flush=True)
                if trace is not None:
                    trace.append(dict(it=it, lam=lam, accepted=bool(ok), F=tr["F"], d=np.array(d[0]),
                                      dt=np.array(dt[0]) if good else None))
            _why(s, it, lam, nwhy, verbose)
            if ok:
                break
            lam *= 0.5
        else:
            rec.update(lam=0.0, seconds=round(time.time() - t0, 2))
            hist.append(rec)
            if verbose:
                print(f"  on {it}: |F| {nf:.2e}, |dz| {rec['dz']:.2e}: no trial step accepted, stopping", flush=True)
            return fin(False)
        if qn_new is not None:
            # broyden: no factors at the accepted point; the iteration ends there, or the updates begin
            z, here = zt, (ztp, disp)
            rec.update(lam=lam, F_new=ft, seconds=round(time.time() - t0, 2))
            if qn_new == "converged":
                rec["dz_new"] = float("nan")
                hist.append(rec)
                qn_line(it, rec, "at tol, no factors there")
                if verbose:
                    print(f"  on {it + 1}: |F| {ft:.2e} converged, Delta {z[0][-1]:.17f} {z[1][-1]:+.4e}", flush=True)
                hist.append(dict(it=it + 1, F=ft, dz=float("nan"), mode="full"))
                return fin(True)
            qn = qn_new
            rec.update(dz_new=float(np.abs(qn["next"][0]).max()), theta2=qn["theta2"])
            hist.append(rec)
            qn_line(it, rec, f"updates begin (|db| / |dz| {qn['theta2']:.3e}), no factors there")
            small = 0
            continue
        z, st = zt, stt
        rec.update(lam=lam, F_new=omax(st[1:3]), dz_new=float(np.abs(proj(st[0])[0]).max()), seconds=round(time.time() - t0, 2))
        if eq:
            rec["dz_eq_new"] = size(proj(st[0]))
        hist.append(rec)
        if verbose:
            print(f"  on {it}: |F| {nf:.2e} -> {rec['F_new']:.2e}, |dz| {rec['dz']:.2e} -> {rec['dz_new']:.2e}, lam {lam:g}, "
                  f"dDelta {rec['dDelta']:+.2e}, piv {st[3]:.1e}..{st[4]:.1e}, {rec['seconds']} s"
                  + (f"; |dz/D_c| {nd:.1e} -> {rec['dz_eq_new']:.1e}" if eq else ""), flush=True)
        small = small + 1 if (lam_stall and lam <= lam_stall) else 0
        if small >= 2:
            if verbose:
                print(f"  on {it}: lam at or below {lam_stall:g} twice in a row, stopping (stalled)", flush=True)
            return fin(False)
    return fin(False)


def od_qn_kw(opt):
    """newton_od's arguments for anm_run.py --od_broyden 1 (its counts are printed in the line "od Broyden: ...") and
    --od_times 1 (the line "od times: ..."); {} when both are off, so that the call is the one without them"""
    kw = {"times": 1} if opt.get("od_times") else {}
    if opt.get("od_broyden"):
        kw.update(broyden=1, broyden_theta=opt["od_broyden_theta"], broyden_max=opt["od_broyden_max"])
    return kw


def _why(s, it, lam, n0, verbose):
    """newton_od at verbose 1: why each projection of this trial failed, from ElimO's record (reseed.why_failed: the
    point's max|F| and each stage's residuals, #824); not printed when ElimO logs them itself (log=True)"""
    if verbose and isinstance(s, ElimO) and not s.log and not PROJ_MUT["nowhy"]:
        for c, w in s.why[n0:]:
            print(f"      on {it}, lam {lam:g}: projection failed ({c}): {w}", flush=True)


def with_horizon(z8, z4, rs):
    """z8 (eight parts) with its horizon data (m_h, a_h) taken from z4 (four parts), their parts 4-7 zero: a re-seed or
    projection (rs, a reseed.Reseeder of the layout, changes only those) put back on an octo-double point. With
    rs.od > 0 the data are then corrected in octo-double against the point's own eight parts (Reseeder.refine_o), and
    the rung residuals of that are kept in rs.last_o."""
    sl = slice(rs.off["mh"], rs.off["mh"] + 2 * rs.M)
    out = [np.array(p, dtype=float) for p in o8(z8)]
    for q in range(8):
        out[q][sl] = np.asarray(z4[q])[sl] if q < 4 else 0.0
    if getattr(rs, "od", 0):
        out, rs.last_o = rs.refine_o(out)
    return o8(out)


def project_o(rs, z8, bar=2e-34, mutate=""):
    """ElimO's octo-double projection (proj_o, #1032): the rung's horizon data of z8 (eight parts) corrected by
    rs.refine_o from the point's own eight parts, with the stop at the floor and rs.od + OD_EXTRA corrections per LU,
    so that the corrections run on to the floor instead of ending after rs.od of them. Returns (z', hist, end,
    accepted): accepted when |R| ends finite, at most bar, and by the floor or the requested corrections, not by the
    step cap (PROJ_MUT o_nobar: whatever it ends at). mutate: refine_o's (the checks' controls)."""
    from reseed import OD_EXTRA
    zo, ho = rs.refine_o(o8(z8), steps=max(int(rs.od), 1) + OD_EXTRA, mutate=mutate, stop=True)
    end = getattr(rs, "last_o_end", "")
    ok = PROJ_MUT["o_nobar"] or bool(np.isfinite(ho[-1]) and ho[-1] <= bar and end in ("floor", "steps"))
    return o8(zo), ho, end, ok


class ElimO:
    """reseed.ElimQ for eight-part iterates: residual_o and newton_o project the point first while its pinned max |F|
    exceeds switch, and newton_o's step includes the projection's displacement. The projection is the quad-double one
    (Reseeder.project at the point's quad-double rounding); its horizon data are put back in eight parts with parts
    4-7 zero, the other unknowns keeping all eight. Below switch the point is not projected (plain octo-double Newton
    finishes). start_F: a start whose projection fails at max |F| above start_F raises reseed.StartNotProjected
    (None: never), as ElimQ. The switch test is the pinned quad-double residual of the rounding (PinnedQ), far above
    its floor there.

    proj_o (#1032): a point above the switch is first projected by the octo-double rung refinement alone (project_o:
    Reseeder.refine_o from its own eight parts, on to its floor), counted 'u0o', and the quad-double projection runs
    only when that ends above proj_o_bar or by its step cap, or not finite ('u0o_refused'). The rung rows are rows of
    the corrector's residual, so proj_o_bar is its tolerance (anm_run.py passes --tol_od): a projection that ends above
    it cannot give a converged iterate. A quad-double projection whose octo-double corrections cannot form the rung
    block (refine_o's 'error', a ValueError before #1032) is counted 'failed', and the point is returned as it was. A corrector's iterate and
    trials keep their horizon data within the Newton step's second-order term of the rung's solution, inside the
    refinement's basin, while each quad-double polish forms up to 16 rung Jacobians per sweep. 0, the default, leaves
    the projection as it was."""

    def __init__(self, so, rs, switch=1e-15, start_F=1e-6, log=False, proj_o=0, proj_o_bar=2e-34):
        from pinning import PinnedQ
        self.so, self.rs, self.switch, self.start_F = so, rs, switch, start_F
        self.sq = PinnedQ(so.s, so.ch, so.cl)
        self.counts = dict(u0=0, u0q=0, ladder=0, failed=0, skipped=0)
        self.first = True
        self.log = log                  # log=True prints one line per failed projection (reseed.why_failed, #743)
        self.why = []                   # (count, reason) of each failed projection, for newton_od's lines (#824)
        self.proj_o, self.proj_o_bar = int(proj_o), proj_o_bar
        if self.proj_o and (getattr(rs, "od", 0) <= 0 or proj_o_bar is None):
            raise ValueError("proj_o needs the Reseeder's octo-double corrections (od > 0, anm_run.py --reseed_o) and "
                             "proj_o_bar, the corrector's tolerance")
        self.o_refused = []             # (count, max |R| history, end) of each refused octo-double projection

    def __getattr__(self, name):
        return getattr(self.so, name)

    def project(self, z):
        """z (eight parts) projected when its pinned max |F| exceeds switch (the point ElimO's residual is that of),
        else z; counted"""
        from reseed import StartNotProjected, why_failed
        first, self.first = self.first, False
        z = o8(z)
        z4 = q4_of_o(z)
        nf = qmax(self.sq.residual_q(*z4))
        if nf <= self.switch:
            self.counts["skipped"] += 1
            return z
        if self.proj_o:
            zo, ho, end, ok = project_o(self.rs, z, self.proj_o_bar)
            if ok:
                self.counts["u0o"] = self.counts.get("u0o", 0) + 1
                self.rs.last_o = ho
                return zo
            self.o_refused.append((self.counts.get("u0o_refused", 0) + 1, ho, end))
            self.counts["u0o_refused"] = self.counts.get("u0o_refused", 0) + 1
        zp, how = self.rs.project(z4)
        self.counts[how] = self.counts.get(how, 0) + 1          # 'pred' appears once it occurs (#1032)
        if how == "failed":
            self.why.append((self.counts["failed"], why_failed(nf, getattr(self.rs, "last_project", None))))
            if self.log:
                print(f"      projection failed ({self.counts['failed']}): {self.why[-1][1]}", flush=True)
        if how != "failed":
            zw = with_horizon(z, zp, self.rs)
            if getattr(self.rs, "od", 0) and getattr(self.rs, "last_o_end", "") == "error":
                # the octo-double corrections could form no rung block or LU there (#1032; a ValueError before)
                self.counts[how] -= 1
                how = "failed"
                self.counts["failed"] += 1
                self.why.append((self.counts["failed"], f"point max|F| {nf:.2e}; the quad-double projection converged, "
                                 "its octo-double corrections could not form the rung block"))
                if self.log:
                    print(f"      projection failed ({self.counts['failed']}): {self.why[-1][1]}", flush=True)
        if how == "failed" and first and self.start_F is not None and nf > self.start_F:
            raise StartNotProjected(dict(self.counts))
        return z if how == "failed" else zw

    def residual_o(self, z, mutate=0):
        return self.so.residual_o(self.project(z), mutate=mutate)

    def newton_o(self, z, mutate=0):
        from multidouble import od_axpy
        z = o8(z)
        zp = self.project(z)
        st = self.so.newton_o(zp, mutate=mutate)
        disp = o8(od_axpy(-1.0, *z, *zp))                         # z' - z
        return (o8(od_axpy(1.0, *disp, *st[0])), *st[1:])


def D_of(meta):
    """the state's D from its D_str (50 digits) at 60 digits or more, whatever the caller's precision (#831)"""
    import mpmath as mp
    with mp.workdps(max(mp.mp.dps, 60)):
        return mp.mpf(meta["D_str"])


def pinned_o(meta, z, threads=2, plan_tol=1e-32, mutate_offset="", held_exact=False, segs=None):
    """reseed.pinned's solver at the state's D, with the segments planned at z at plan_tol (segs: a stored plan
    instead, #837), and its PinnedO wrapper: (s, PinnedSolver, PinnedQ, PinnedO). The held values are z's own, as
    floats, or with held_exact taken from all of z's parts and carried in eight (anm_run.py --held_o 1)."""
    import mpmath as mp
    from hpkernel.driver import make_solver
    from pinning import PinnedQ, PinnedSolver, band_coeffs, band_field
    M = int(meta["M"])
    D = D_of(meta)
    s = make_solver(D, M, nodes=meta["nodes"], kt=meta.get("kt", 36), kc=meta.get("kc", 146), ks=meta.get("ks", 130),
                    threads=threads, kfreeze=meta["kfreeze"])
    s.set_segs(segs if segs else s.plan(np.asarray(z[0]), np.asarray(z[1]), plan_tol, 0.05))
    ks_held = [k for k in range(int(meta["kfreeze"]) + 1, 14) if k % 2 == 1]
    co = band_coeffs(np.asarray(z[0])[:M], np.asarray(z[1])[:M], M, ks_held, exact=held_exact,
                     rest=[np.asarray(p)[:M] for p in z[2:]] if held_exact else ())
    h = band_field(co, ks_held, M, parts=8 if held_exact else 2)
    sp = PinnedSolver(s, M, h[0], h[1], h_rest=h[2:])
    return s, sp, PinnedQ(s, sp.ch, sp.cl), PinnedO(s, sp.ch, sp.cl, mutate_offset=mutate_offset, c8=sp.c8)



# ------------------------------------------------------------------ the checks (notes/OCTO_DOUBLE.md 5)
def _delta(z):
    """Delta (the last unknown) summed from its parts in mpmath, 40 digits"""
    import mpmath as mp
    with mp.workdps(140):
        return sum((mp.mpf(float(p[-1])) for p in z), mp.mpf(0))


def _parse(argv, opt):
    unknown = [a for a in argv if a.startswith("--") and a[2:] not in opt]
    if unknown:     # an unknown option is refused, not ignored (#777 lost a run to one)
        raise SystemExit(f"octo_corrector.py: unknown options {unknown}; known: {sorted(opt)}")
    for k in list(opt):
        if "--" + k in argv:
            i = argv.index("--" + k)
            opt[k] = type(opt[k])(argv[i + 1])
    return opt


class _Dz0Saved(Exception):
    """planted --save_dz0: newton_od's on_first wrote the start and its first step, and the run stops there (#823)"""


def _run_od(so, rs, z8, opt, on_first=None):
    """ElimO around so (PinnedO), newton_od to opt's tol and it_max; the final point (its projection, the point whose
    residual converged), the history, converged, the octo-double pinned max |F| there and the projections. on_first:
    newton_od's; a _Dz0Saved it raises carries the projections so far (counts)"""
    el = ElimO(so, rs, switch=float(opt.get("switch", 1e-15)))
    try:
        z, hist, conv = newton_od(el, z8, tol=opt["tol"], it_max=opt["it_max"], mutate=opt["mutate"],
                                  junk_w=opt.get("junk", 0), accept=opt.get("accept", "own"),
                                  strong_chord=int(opt.get("strong", 0)), full_drop=float(opt.get("full_drop", 0.0)),
                                  on_first=on_first, **({"broyden": 1} if opt.get("broyden") else {}))
    except _Dz0Saved as e:
        e.counts = dict(el.counts)
        raise
    z = el.project(z)
    return z, hist, conv, omax(so.residual_o(z)), dict(el.counts)


def _run_qd(sq, so, rs, z4, tol, it_max):
    """the quad-double corrector of anm_run.py --corrector qd --reseed 2 (ElimQ, newton_qd, the last iterate
    projected) from z4; its final point, history, converged and the octo-double pinned max |F| there"""
    from hpkernel.driver import newton_qd
    from reseed import ElimQ
    el = ElimQ(sq, rs)
    z, hist, conv = newton_qd(el, z4, tol=tol, it_max=it_max, verbose=True)
    z = rs.project(z)[0]
    return o8(z), hist, conv, omax(so.residual_o(o8_of_q(z))), dict(el.counts)


def plant_start(z4, rs, rel, seed, last):
    """planted's start from the converged state z4, in its own parts (four, or eight from an eight-part read, #837),
    and the number n of moved unknowns: the centre data and the nodes but the last (last: all nodes) moved by rel r
    relative, r uniform in +-[0.5, 1] (seed). A last node moved by 1e-12 leaves the regular family by G 1e-12 at the
    horizon, and its projection fails (180.5246, 2026-11-06)"""
    from hpkernel.driver import qd_axpy
    from multidouble import od_axpy
    n = rs.off["mh"] if last else rs.off["node"](rs.K - 1)
    rng = np.random.default_rng(seed)
    r = rng.uniform(0.5, 1.0, n) * rng.choice([-1.0, 1.0], n)
    dz = np.zeros(len(z4[0]))
    dz[:n] = rel * r * z4[0][:n]
    zero = np.zeros(len(dz))
    if len(z4) == 8:
        return o8(od_axpy(1.0, dz, *([zero] * 7), *o8(z4))), n
    return o8(qd_axpy(1.0, dz, zero, zero, zero, *z4)), n


def o8_any(z):
    """z in eight parts: a four-part vector promoted (o8_of_q), an eight-part one as it is"""
    return o8(z) if len(z) == 8 else o8_of_q(z)


def truth_system(raw, path, threads=3, read="auto", held="auto", plan="auto", mutate_offset=""):
    """a stored state and the pinned system of the checks (#837): (z, meta, (s, PinnedSolver, PinnedQ, PinnedO), info).
    auto: a state saved in eight parts (anm_run.py --corrector od) is read in eight and solved in its chain's own
    system, the held values carried in eight parts from all of its parts (as --held_o 1 holds them) and its stored plan
    (as --keep_plan 1 keeps it); a four-part state is read in four, with its held values as floats and a plan made at
    it, as before. The controls each restore one old behaviour: read '4' (load_q), held 'float', plan 'state'. z is in
    the parts read (four or eight)."""
    import os
    from hpkernel.driver import load_q
    fp = os.path.join(raw, path)
    eight = has_o(fp)
    if read == "8" or (read == "auto" and eight):
        z, meta = load_o(fp)
        nread = 8
    else:
        z, meta = load_q(fp)
        z, nread = o8(z), 4
    exact = held == "exact" or (held == "auto" and eight)
    stored = plan == "stored" or (plan == "auto" and eight)
    if stored and not meta.get("segs"):
        raise SystemExit(f"{path}: no stored plan (segs) in its meta")
    sysm = pinned_o(meta, z, threads=threads, mutate_offset=mutate_offset, held_exact=exact,
                    segs=meta["segs"] if stored else None)
    info = dict(file_parts=8 if eight else 4, read=nread, held="eight parts" if exact else "floats",
                plan="stored" if stored else "made at the state")
    return z, meta, sysm, info


def planted(argv):
    """check (a): the converged chain state RAW/STATE with its centre data and nodes but the last (--last 1: all
    nodes; not m_h, a_h, Delta) moved by rel r relative, r uniform in +-[0.5, 1] (--seed), is the start. Pass, fixed
    before the first run: the octo-double
    corrector (ElimO, newton_od, tol 1e-40) converges with the octo-double pinned max |F| below 1e-40, and its Delta
    agrees with the quad-double corrector's from the same start (ElimQ, newton_qd to tol 1e-45 in 12 steps, its
    floor) to 1e-30. The pinned system is the state's own (held harmonics at its values, the plan at it at 1e-32).
    Controls, which must fail: --mutate_offset qd (PinnedO's J^-1 c through the quad-double LU), --mutate 10 (the
    kernel's OD_MUT_STATE_QD, the state read in its quad-double part). --qd 0 skips the quad-double run and --od 0 the
    octo-double one; --Delta_ref then gives the other's Delta (a passing run's) to compare with, else only the
    residual is judged. Exit 1 on failure. --save_dz0 PATH writes the start and its first Newton step to PATH in
    anm_run.py's dz0 format (#499; a 0), with this system's plan (segs) and held offset (c0..c7) for reduced_cubic.py,
    and stops before the step's trials, exit 0 (#823)."""
    import os
    import time
    import mpmath as mp
    from reseed import Reseeder
    raw, path = argv[0], argv[1]
    opt = _parse(argv[2:], dict(threads=3, rel=1e-12, seed=1, mutate_offset="", mutate=0, it_max=12, qd=1, tol=1e-40, out="",
                                Delta_ref="", last=0, od=1, accept="own", strong=0, switch=1e-15, full_drop=0.0, reseed_o=0,
                                reseed_start="ladder", save_dz0="", read="auto", held="auto", plan="auto", broyden=0))
    # the truth and its system: an eight-part state's chain's own system, a four-part state's as before (#837)
    z4, meta, (s, sp, sq, so), info = truth_system(raw, path, threads=opt["threads"], read=opt["read"],
                                                   held=opt["held"], plan=opt["plan"],
                                                   mutate_offset=opt["mutate_offset"])
    D = D_of(meta)
    rs = Reseeder(meta, D, threads=opt["threads"], qd=True, od=opt["reseed_o"], qd_start=opt["reseed_start"])
    zs, n = plant_start(z4, rs, opt["rel"], opt["seed"], opt["last"])
    F_truth, F_start = omax(so.residual_o(o8_any(z4))), omax(so.residual_o(o8_any(zs)))
    print(f"planted {path}: D {mp.nstr(D, 12)}, start = truth moved by {opt['rel']:.0e} relative in [0, {n}); pinned max|F| (octo) "
          f"truth {F_truth:.2e}, start {F_start:.2e}; mutate_offset '{opt['mutate_offset']}', mutate {opt['mutate']}",
          flush=True)
    print(f"  the system (#837): truth read in {info['read']} of {info['file_parts']} parts, held values "
          f"{info['held']}, plan {info['plan']}; pinned max|F| (octo) at the truth {F_truth:.4e}", flush=True)
    import json
    rec = dict(test="planted", state=path, D_str=meta["D_str"], rel=opt["rel"], seed=opt["seed"], mutate_offset=opt["mutate_offset"],
               mutate=opt["mutate"], last=opt["last"], system=info, F_truth=F_truth, F_start=F_start)

    def dump():
        if opt["out"]:
            with open(opt["out"] + ".json", "w") as f:
                f.write(json.dumps(rec, default=float) + "\n")
    ok, judged = True, []
    on_first = None
    if opt["save_dz0"]:
        def on_first(z, d):
            # the dz0 file of anm_run.py's save_dz0 (z0..z7, d0..d7, meta), plus this system's plan and offset (#823)
            c8 = so.c8 if so.c8 is not None else o8([so.ch, so.cl] + [so.zero] * 6)
            md = dict(D=float(D), D_str=meta["D_str"], a=0.0, M=int(meta["M"]), nodes=meta["nodes"],
                      kfreeze=meta["kfreeze"], source=path, segs=[[float(x) for x in sg] for sg in s.get_segs()],
                      rel=opt["rel"], seed=opt["seed"], last=opt["last"], switch=opt["switch"], planted=True)
            np.savez(opt["save_dz0"], **{f"z{q}": np.asarray(z[q]) for q in range(8)},
                     **{f"d{q}": np.asarray(d[q]) for q in range(8)}, **{f"c{q}": np.asarray(c8[q]) for q in range(8)},
                     meta=json.dumps(md))
            print(f"  --save_dz0: the start and its first step written to {opt['save_dz0']}: |dz| "
                  f"{float(np.abs(d[0]).max()):.6e}, dDelta {float(d[0][-1] + d[1][-1]):+.6e}", flush=True)
            raise _Dz0Saved()
    if opt["od"]:
        t0 = time.time()
        try:
            zo, ho, co, Fo, counts = _run_od(so, rs, o8_any(zs), opt, on_first=on_first)
        except _Dz0Saved as e:
            print(f"  --save_dz0: stopped before the first step's trials; projections {e.counts}, "
                  f"{time.time() - t0:.0f} s", flush=True)
            return 0
        Do = _delta(zo)
        print(f"  od: {len(ho)} steps, {'converged' if co else 'NOT converged'}, pinned max|F| (octo) {Fo:.2e}, Delta {mp.nstr(Do, 40)}, "
              f"projections {counts}, {time.time() - t0:.0f} s", flush=True)
        print(f"  od against the truth: dDelta {mp.nstr(Do - _delta(z4), 5)}", flush=True)
        ok = bool(co) and Fo < 1e-40
        judged.append(f"od max|F| {Fo:.2e} < 1e-40")
        rec["od"] = dict(steps=len(ho), converged=bool(co), F=Fo, Delta=mp.nstr(Do, 40), hist=ho, counts=counts)
        if opt["out"]:
            save_o(opt["out"] + ".npz", zo, dict(meta, D_str=meta["D_str"], planted=True))
        dump()
    else:
        # --od 0: the quad-double run alone, against the octo-double Delta of an earlier run (--Delta_ref)
        Do = None
    ref = None
    if opt["Delta_ref"]:
        with mp.workdps(60):
            ref = mp.mpf(opt["Delta_ref"])
    if opt["qd"]:
        t0 = time.time()
        zq, hq, cq, Fq, cntq = _run_qd(sq, so, rs, q4_of_o(zs) if len(zs) == 8 else zs, 1e-45, 12)
        Dq = _delta(zq)
        print(f"  qd: {len(hq)} steps, {'converged' if cq else 'stopped'}, its last max|F| {hq[-1]['F']:.2e} (octo at the projected point "
              f"{Fq:.2e}), Delta {mp.nstr(Dq, 40)}, projections {cntq}, {time.time() - t0:.0f} s", flush=True)
        rec["qd"] = dict(steps=len(hq), converged=bool(cq), F_last=hq[-1]["F"], F_octo=Fq, Delta=mp.nstr(Dq, 40), hist=hq)
        Da, Db = (Do, Dq) if Do is not None else (ref, Dq)
    else:
        Da, Db = Do, ref
    if Da is not None and Db is not None:
        dD = abs(Da - Db)
        print(f"  |Delta_od - Delta_qd| {mp.nstr(dD, 5)}" + (f" (Delta_ref {opt['Delta_ref']})" if ref is not None else ""), flush=True)
        ok = ok and dD <= 1e-30
        judged.append("|Delta_od - Delta_qd| <= 1e-30")
        rec["dDelta"] = float(dD)
    rec["passed"] = bool(ok)
    dump()
    print(f"  (a) {'PASS' if ok else 'FAIL'}: " + ", ".join(judged), flush=True)
    return 0 if ok else 1


def wall(argv):
    """check (b): a stored prediction RAW/PRED (anm_run.py --save_pred 1, four parts, before its re-seed), re-seeded
    (Reseeder, quad-double polish) and corrected by the octo-double corrector (ElimO, newton_od, tol 1e-40). Pass,
    fixed before the first run: the octo-double pinned max |F| of the result below 1e-36. The pinned system is that
    of reseed.pinned on the re-seeded prediction (its own held values, the plan at it at 1e-32). --qd 1 also runs the
    chain's quad-double corrector (ElimQ, newton_qd, tol 1e-28, 12 steps) from the same start, for its Delta.
    Controls as planted's. Exit 1 on failure."""
    import os
    import time
    import mpmath as mp
    from hpkernel.driver import load_q
    from reseed import Reseeder
    raw, path = argv[0], argv[1]
    opt = _parse(argv[2:], dict(threads=3, mutate_offset="", mutate=0, it_max=12, qd=0, tol=1e-40, out="", F_max=1e-36, junk=0,
                                reseed_o=0, held_o=0, switch=1e-15, accept="own", full_drop=0.0, reseed_start="ladder",
                                broyden=0))
    z4, meta = load_q(os.path.join(raw, path))
    D = D_of(meta)
    rs = Reseeder(meta, D, threads=opt["threads"], qd=True, od=opt["reseed_o"], qd_start=opt["reseed_start"])
    t0 = time.time()
    zr, diag = rs.reseed(o8(z4))
    zr = o8(zr)
    s, sp, sq, so = pinned_o(meta, zr, threads=opt["threads"], mutate_offset=opt["mutate_offset"],
                             held_exact=bool(opt["held_o"]))
    print(f"wall {path}: D {mp.nstr(D, 12)}, re-seed {'ok' if diag['ok'] else 'FAILED'} ({diag['seconds']} s), pinned max|F| (octo) "
          f"{omax(so.residual_o(o8_of_q(zr))):.2e}; mutate_offset '{opt['mutate_offset']}', mutate {opt['mutate']}", flush=True)
    start = o8_of_q(zr)
    if rs.od:
        # as anm_run.py does at the prediction: the re-seeded horizon data refined before the corrector starts
        start, hr = rs.refine_o(start)
        print("  horizon data refined in octo-double, rung max|R| " + " -> ".join(f"{r:.2e}" for r in hr), flush=True)
    zo, ho, co, Fo, counts = _run_od(so, rs, start, opt)
    Do = _delta(zo)
    print(f"  od: {len(ho)} steps, {'converged' if co else 'NOT converged'}, pinned max|F| (octo) {Fo:.2e}, Delta {mp.nstr(Do, 40)}, "
          f"projections {counts}, {time.time() - t0:.0f} s", flush=True)
    import json
    ok = Fo < opt["F_max"]
    rec = dict(test="wall", pred=path, D_str=meta["D_str"], mutate_offset=opt["mutate_offset"], mutate=opt["mutate"],
               od=dict(steps=len(ho), converged=bool(co), F=Fo, Delta=mp.nstr(Do, 40), hist=ho, counts=counts), passed=bool(ok))

    def dump():
        if opt["out"]:
            with open(opt["out"] + ".json", "w") as f:
                f.write(json.dumps(rec, default=float) + "\n")
    if opt["out"]:
        save_o(opt["out"] + ".npz", zo, dict(meta, D_str=meta["D_str"], prediction=False, corrected="od"))
    dump()
    print(f"  (b) {'PASS' if ok else 'FAIL'}: od max|F| {Fo:.2e} < {opt['F_max']:.0e}", flush=True)
    if opt["qd"]:
        t0 = time.time()
        zq, hq, cq, Fq, cntq = _run_qd(sq, so, rs, zr, 1e-28, 12)
        Dq = _delta(zq)
        print(f"  qd: {len(hq)} steps, {'converged' if cq else 'stopped'}, its last max|F| {hq[-1]['F']:.2e} (octo at the projected point "
              f"{Fq:.2e}), Delta {mp.nstr(Dq, 40)}, projections {cntq}, {time.time() - t0:.0f} s; Delta_od - Delta_qd {mp.nstr(Do - Dq, 5)}",
              flush=True)
        rec["qd"] = dict(steps=len(hq), converged=bool(cq), F_last=hq[-1]["F"], F_octo=Fq, Delta=mp.nstr(Dq, 40))
        dump()
    return 0 if ok else 1


def horizon(argv):
    """the planted check of Reseeder.refine_o. The truth is built from a converged eight-part state RAW/STATE (anm_run.py
    --corrector od): its horizon data refined until the rung residual stops falling, so that they solve the rung's
    equations far below the state's own residual (the state's data solve them only to its residual, and along the
    block's weak directions that leaves them 1e-62 from the rung's solution at D 221). The truth's data are then
    rounded to quad-double (parts 4-7 zero, what with_horizon makes of the best quad-double re-seed) and refined
    again. Pass, fixed before the run: the plant shows (the rung's max |R| at the rounded data is at least 1e6 times
    the truth's and at least 1e-36; exit 2 if not, since nothing is tested then), the refined residual is at most
    1e-10 of the rounded one, and the data's distance from the truth's falls to at most 1e-10 of the rounding's.
    Controls: --steps 0 (no correction) and --mutate_h sign (each correction with the wrong sign) must fail. Exit 1 on
    failure."""
    import os
    import time
    import mpmath as mp
    from reseed import Reseeder
    raw, path = argv[0], argv[1]
    opt = _parse(argv[2:], dict(threads=3, steps=3, mutate_h=""))
    if not has_o(os.path.join(raw, path)):
        print(f"horizon {path}: not an eight-part state, nothing to test")
        return 2
    z8, meta = load_o(os.path.join(raw, path))
    D = D_of(meta)
    rs = Reseeder(meta, D, threads=opt["threads"], qd=True, od=opt["steps"])
    sl = slice(rs.off["mh"], rs.off["mh"] + 2 * rs.M)
    t0 = time.time()
    R_state = rs.refine_o(o8(z8), 0)[1][0]
    zt, ht = rs.refine_o(o8(z8), 4)
    zq = [np.array(p) for p in zt]
    for q in range(4, 8):
        zq[q][sl] = 0.0
    zr, hist = rs.refine_o(zq, opt["steps"], mutate=opt["mutate_h"])

    def dist(z):
        """the largest distance of z's horizon data from the truth's, relative to the largest datum"""
        with mp.workdps(160):
            v = [abs(sum(mp.mpf(float(z[q][i])) for q in range(8)) - sum(mp.mpf(float(zt[q][i])) for q in range(8)))
                 for i in range(sl.start, sl.stop)]
            top = max(abs(mp.mpf(float(zt[0][i]))) for i in range(sl.start, sl.stop))
            return float(max(v) / top)
    e_q, e_r = dist(zq), dist(zr)
    print(f"horizon {path}: D {mp.nstr(D, 12)}, steps {opt['steps']}, mutate_h '{opt['mutate_h']}', {time.time() - t0:.0f} s", flush=True)
    print(f"  rung max|R|: the state's own {R_state:.2e}; the truth's {ht[-1]:.2e}; rounded to quad-double {hist[0]:.2e}; after "
          "each correction " + (", ".join(f"{r:.2e}" for r in hist[1:]) or "none"), flush=True)
    print(f"  horizon data's distance from the truth's: rounded {e_q:.2e}, refined {e_r:.2e}", flush=True)
    if not (hist[0] >= 1e6 * ht[-1] and hist[0] >= 1e-36):
        print("  the plant does not show in the rung residual: nothing tested", flush=True)
        return 2
    ok = bool(np.isfinite(hist[-1]) and hist[-1] <= 1e-10 * hist[0] and e_r <= 1e-10 * e_q)
    print(f"  {'PASS' if ok else 'FAIL'}: residual {hist[-1]:.2e} against 1e-10 x {hist[0]:.2e}, distance {e_r:.2e} against "
          f"1e-10 x {e_q:.2e}", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    import os
    import sys
    import mpmath
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    mpmath.mp.dps = 50          # the command line's precision, reseed's (#831: reseed no longer sets it on import)
    if len(sys.argv) > 1 and sys.argv[1] == "digits":
        sys.exit(digits_check(sys.argv[2:]))
    if len(sys.argv) > 3 and sys.argv[1] in ("planted", "wall", "horizon"):
        sys.exit(dict(planted=planted, wall=wall, horizon=horizon)[sys.argv[1]](sys.argv[2:]))
    print(__doc__)
    sys.exit(2)
