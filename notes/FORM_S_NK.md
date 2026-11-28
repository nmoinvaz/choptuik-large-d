# Form S releases by Newton–Krylov with a reused Jacobian (#1117)

Form S's releases (`hp/form_s.py release_ls`) spend nearly all their time forming Jacobians. Each outer step forms
one quad-double Jacobian for the target system's step and one for every step of the inner held solve. At D 1291 that
is about 150 s per Jacobian on 6 threads, and at D 8000 about 900 s (raw `I1098-mm5/ladder/D1291/rls/rls.log` and
`I1098-mm5/ladder/D8000/rls/rls.log`). This note gives a Newton–Krylov step that forms one Jacobian and reuses it
across steps, outer iterations and harmonics. The step is behind `--inner nk` and `--target nk`, off by default.

## 1. The step

The Newton step d solves J d = −F, with F the octo-double residual of the held system, as now. It is found by an
inexact Newton method[^des] (the linear system solved only to a set relative residual) with a Krylov solver and no
fresh Jacobian[^kk]:

- **Krylov method:** GCR, the GCR form of right-preconditioned GMRES[^gmres] (`form_s_nk.gcr_q`). Its vectors u, w, x
  and r are quad-double. Its coefficients are double-double, from the leading two parts. Because u, w, x and r are
  updated with the same coefficients, r stays b − A x to quad-double rounding without being recomputed.
- **Preconditioner:** the quad-double LU (multidouble's `QDLu`) of a quad-double Jacobian formed once
  (`form_s_nk.Pc`). The systems of one release differ from each other only in the horizon block's p rows. Raising
  kfreeze by 2 adds the projector onto one more harmonic there, a change of rank 2, which GCR absorbs in about 2 extra
  products. So one Jacobian serves every system of a stage: the inner system of harmonic k is the target system of
  harmonic k − 2.
- **jvp:** J u is a forward difference of octo-double residuals, (F(z + h u′) − F(z)) / h times 2^e, where
  u′ = u / 2^e has max |u′| in [1/2, 1) and h = 2^−hexp (`form_s_nk.Jvp`). Every scaling is a power of two. The
  error is the truncation, about h |F″|, plus the residual's rounding divided by h. Each product costs one octo-double
  residual. hp exposes no form-S jvp: `Solver.jvp` is form A's, in double-double. multishoot's `Shooting::jvp::<P>` is
  generic over the precision, so an exact form-S jvp would be a short Rust change, but it needs a release build of hp.
  The difference jvp needs none, so the fastmul7 builds of the far points run it as they are.
- **Stopping rule of the linear solve:** |r| ≤ η |b|, together with an update |c u| ≤ 10⁻¹² |x| (the residual barely
  shows an error along a weak direction, notes/MIXED_PRECISION.md item 7). The forcing term is η = min(10⁻³, max(10⁻²⁶,
  0.1 tol / max |F|)). Products are capped at 25, and a solve that stagnates (from the 6th product on, |r| above half
  its value 3 products earlier) stops unconverged.
- **Newton loop** (`form_s_nk.NK.newton`): newton_o_s's rules. The step is halved while max |F| does not fall, the
  solve has converged at max |F| ≤ tol, and a floor is an accepted full step that cuts max |F| by less than 10× with
  max |dz| ≤ 10⁻¹². Its records have the keys `release_ls` reads (`F_new`, `floor`), so the outer logic is unchanged.

## 2. When the preconditioner is refreshed

A fresh Jacobian is formed at the current state of the system in use, and the step is solved again, when:

- a GCR solve reaches its product cap without meeting its stopping rule;
- a Newton step is rejected (no halving lowers max |F|) or ends at a floor above tol.

A step is refreshed at most once. Each refresh is logged with its reason.

## 3. What is saved for restarts

When a new preconditioner has been formed since the last save, it is written beside the step state that release_ls
saves (`release_ls_h<k>_D<D>_step.npz` gets `release_ls_h<k>_D<D>_step_pc.npz`). The file holds the Jacobian's four
parts (577² × 4 × 8 bytes ≈ 10.7 MB at M 32, 24 MB at M 48), and its meta holds D, the layout's hash (M, D_str,
nodes, kt, kc, ks, segs and the Moebius a), the blob of the state it was formed at, its kfreeze and its seconds. On a
restart, `--nk_pc PATH`, or by default the `_pc.npz` beside the start state, is loaded and factored again (QDLu)
instead of formed. A file whose layout hash differs from the state's is refused. Saved files go into the run's
raw-data folder, never into main.

## 4. Pass criteria (written before the test runs, 2026-11-28 21:20 UTC)

Each is a check that can fail.

1. **jvp.** At D 1291's h5 start state (raw `I1098-mm5/ladder/D1291/jump/jump_s_D1291.0000.npz`), inner system
   (kfreeze 3, harmonics 5–13 held): for one column of each group (p1, c0, node 0's p, m and c, the last node's p, m
   and c, m_h, Δ), the difference jvp of e_j agrees with the quad-double Jacobian's column j to
   max |jvp − J e_j| ≤ 10⁻⁴⁵ max |J e_j| at the best of hexp 150, 180, 210, 240 (`form_s_nk.py jvpcheck`).
   Control: `--mutate delta` (u's Δ entry dropped) must fail.
2. **Release, h5.** At D 1291 from the same state, `--harm 5 --kmax 13 --res od --tol 1e-48 --tol_h 1e-60
   --ddelta 1e-42`, run A (`--jac qd --inner_chord 0`, the ladder's path) and run B (`--inner nk --target nk`) on the
   same machine, build and threads. These are stricter than the ladder's h5 options, so that each run's released Δ is
   fixed to about 10⁻⁴² by its own pending step and the comparison can pass. Pass:
   (a) B releases h5; (b) |Δ_B − Δ_A| ≤ 10⁻⁴⁰ (if A does not release, against A's last state, and A's pending dDelta
   is reported); (c) B's final target max |F| ≤ 10⁻⁴⁸; (d) B's mean seconds per inner solve are below A's, from the
   two logs.
3. **Release, h13.** The same at D 1291 from the ladder's h11 state (`release_ls_h11_D1291.0000.npz`), `--harm 13`.
   This is the case where the inner solves with the quad-double Jacobian and a double-double solve floor (D 2000,
   D 8000).
4. **Control.** Run B of 2 with `--nk_mutate delta` must fail (a), (b) or (c).
5. **D 8000.** On dh370 when it is free: run B at D 8000's h5 start (raw `I1098-mm5/ladder/D8000/jump/jump_ks8600.npz`)
   with criterion 2's options, against a run A there, or against the logged run with its pending dDelta named; time
   per inner solve against the logged seconds.

## References

[^des]: R. S. Dembo, S. C. Eisenstat and T. Steihaug, Inexact Newton methods, SIAM J. Numer. Anal. 19 (1982) 400,
    doi:10.1137/0719025.
[^kk]: D. A. Knoll and D. E. Keyes, Jacobian-free Newton–Krylov methods: a survey of approaches and applications,
    J. Comput. Phys. 193 (2004) 357, doi:10.1016/j.jcp.2003.08.010.
[^gmres]: Y. Saad and M. H. Schultz, SIAM J. Sci. Stat. Comput. 7 (1986) 856, doi:10.1137/0907058; S. C. Eisenstat,
    H. C. Elman and M. H. Schultz, SIAM J. Numer. Anal. 20 (1983) 345, doi:10.1137/0720023 (as cited by
    multidouble's `gcr`).
