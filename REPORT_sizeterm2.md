# #1335 phase 2 report: the sign of Re c at D = 4 is NOT settled

Machine dh170-fedora. Phase 2 started 2026-12-30 21:41 UTC, stopped 2026-12-31 03:21 UTC (`date -u`). Branch
`wip/i1335-sizeterm2`, tip **5543a5a14** (the REPORT_sizeterm2.md commit follows it).

## Verdict

Step 1 (collocation against shooting at the same J) is **not achieved**: the collocation order-2 solutions fail the
full nonlinear residual by O(1) where shooting passes at 1e-4. The two share their residual jets, Cauchy sums, background
and `cone_match` blocks; only the linear solvers differ. No manufactured case discriminates them. So there is still no
second way to a value.

Step 2: the J table at D 4 is below. Re c is −5.58, −16.64, **+1.46**, −8.26, −7.69 at J = 14, 16, 18, 20, 22; J = 24
fails. The cubic, l = 2 and l = 4 pieces are stable in J. The whole J dependence is in the two l = 0 pieces. The l = 0 (1, 1)
second-order residual ratio falls by about 2 per step of 2 in J (0.33, 0.15, 0.073, 0.033, 0.015 at x 0.55), which is
*numerical evidence* that J = 20 and 22 are the better ones, not a bound. Causes:

- J = 24: localized and tested. The centre-leg particular solution of the l = 0 (1, 1) system ends at 1657 (J 24) against
  1.013 (J 20), all in the top odd harmonics of the z block, and it moves erratically with the source interpolation width.
  The mechanism (an edge mode growing in the unrenormalized particular solution) is a *conjecture*, not tested.
- J = 18: localized, cause not found. Its right side is the same as J = 20 (1.0130 and 0.2391 at both); the solutions differ
  through the ill-conditioned matrix (singular values to 1e-8). Dropping the two smallest singular directions at J = 20
  moves g20 and g11 at l = 0 by ±0.36 each and Re c by 0.03%, so they do not explain the 9.7 between J = 18 and 20.

So the first paragraph of notes/SIZE_TERM.md says the sign is not settled; it rests on J = 20 and 22 of one method.

## J table, D 4, M96 state, ku 36 (`r3/js/jtable.md`)

| J | Re c | Re cubic | Re g11 l0 | Re g11 l2 | Re g11 l4 | Re g20 l0 | Re g20 l2 | Re g20 l4 | l0 (1,1) ratio |
|---|---|---|---|---|---|---|---|---|---|
| 14 | −5.579 | −0.014 | −5.983 | 0.177 | −0.065 | 0.334 | −0.021 | −0.007 | 3.3e-1 |
| 16 | −16.638 | −0.014 | −13.711 | 0.587 | −0.170 | −3.996 | 0.497 | 0.170 | 1.5e-1 |
| 18 | **+1.455** | −0.014 | −5.163 | 0.245 | −0.064 | **6.568** | −0.164 | 0.048 | 7.3e-2 |
| 20 | −8.263 | −0.014 | −8.302 | 0.172 | −0.064 | −0.030 | −0.023 | −0.002 | 3.3e-2 |
| 22 | −7.688 | −0.014 | −8.051 | 0.172 | −0.065 | 0.299 | −0.026 | −0.003 | 1.5e-2 |
| 24 | void | | | | | | | | 51 to 658 |

The ratio is the l = 0 (1, 1) second-order residual over its source at x 0.55. The (2, 0) l = 0 ratio is 3.9e-3 at J 18, 20
and 22 alike, so the residual cannot tell the g20 values apart. J = 26 was not run.

## Commits (code repository, `wip/i1335-sizeterm2`, phase 2)

```
5543a5a14 notes: record the J 18 right side and the near-null test of c
df7940fb3 notes: tabulate the J sweep with its pieces and localize the J 24 failure
308a812f8 newmath: return the residual harmonics of each row from check_order2
cab991df4 newmath: add exact second derivatives, a stencil width and per-row residuals to size_match
f038c7ad1 newmath: add the constraint-row check to size_colloc and a derivative width option
c6ff15680 newmath: record the colloc chain debug state
abba72bdc newmath: split c into the pieces of its source and add the colloc chain driver
b12e7433e newmath: add size_colloc, the cubic coefficient by collocation
d83bb07a1 notes: state that the sign of c is not settled
```

`f038c7ad1`'s message says the violation appears "only when the sources are resolved"; that is unsupported. I did not
rewrite history to fix it. Raw2 folder `I1335-sizeterm2-dh170/r3/`, last commit 7bcee57e. New files: `size_colloc.py`;
extended: `size_match.py` (`check_order2` options `by_row`, `lin_only`, `raw`; `DERIV_EXACT`), `size_term.py` (`Colloc` keeps
`b`), `notes/SIZE_TERM.md`; `SOFTWARE.md` changed only by `make_doc_index.py write` (newmath count 143).

## Commands and results

| command | exit | decisive line |
|---|---|---|
| `size_colloc.py plumbing` | 0 | 5.7e-14 |
| `size_colloc.py plumbing --mutate=scramble` | 1 | fires |
| `size_colloc.py constraints --mutate=notie` | 1 | **cannot discriminate**: the unmutated `constraints` also exits 1 (G/T rows 15 to 60× their sources) |
| `svdc3.py ... k=0` (control) | 0 | Re c −8.262685349827468, the chain's value bit for bit |
| `svdc3.py ... k=2` | 0 | Re c −8.265499 (0.03%), Im c −56.21 (4.5%) |
| `svdcut.py` k = 0, 2, 4 | 0 | k 0 reproduces `js/J20.log` ratios; k 2, 4 change them by under 1% |
| `wrap_prose.py --since origin/main` | 0 | 0 of 404 files gained long lines |
| `proof_status_lint.py`, `check_links.py`, `check_csv_makers.py`, `check_la_sites.py` | 0 | |
| `make_doc_index.py write`, then `check` | 0 | pass |

Not run: `size_match.py verify ... --mutate=droppiece` and the unmutated `verify` on the finished J caches (memory and
time). The new tests are drivers in `r3/drivers/`; `l0cut` has a control (all sources 0 gives 0), `l0noise` has two (eta 0
gives 0, eta 0.1 gives 1.0).

## D 3.97 and D 3.90 (step 3)

Tests at D 3.97, J 12 (`r3/s3/`): stencil width and exact derivatives change nothing; ρ 0.02 against 0.005 leaves the
l = 0 (1, 1) ratio near 6; **an explicit shift unknown with a phase condition (bordered system) gives u2 = u to 1e-12, so
the conjecture is refuted**; the error is in the unsolved rows tt, tr, rr, and the solved rows W and trace are right; a
near-null cluster combination removes only 18% of the residual. Cause not found; remaining *conjecture*: the unused row
E_tr and constraint propagation at ν ≈ 0. D 3.90 was not rerun.

## Not done

- A second way to a value (colloc fails, above); a manufactured case that both must pass.
- ku (28, 36, 44, 52) and the matching point on their own at J 20 or 22. The ρ test of the order-3 sums at J 20 (`rho3`,
  killed for memory, no result). J = 26. D 3.90 tests. The period shift (not validated).
- Mechanism of the J = 24 growth and cause of the J = 18 outlier (above).

## Events

- 01:43 UTC t5 reported 2 GB free: I had four `size_match` chains and an `l0src` (about 5 large jobs). I killed the J 24 chain
  and lane A, told t5, and ran at most two large jobs afterwards. The system reaped two of my background waiters.
- The tmpfs quota (12.8 GB) reached 100% at 02:55; I moved `js14`, `js16`, `js24`, `js18`, `js20`, `js22` and two partial copies
  to `$HOME/.local/share/Trash/files/sizeterm2-scratch-1231/` (also holds an unused `svdcut.py` draft). Phase 1's
  `sizeterm2-scratch-1230b/c` hold earlier chains.
- I started `svdc3` at 03:17 and 03:19 after my own 03:15 stop rule, because the k = 0 run had just ended; the forecast
  file says so.

## Forecast scoring (`forecast.md`, full list there)

| forecast | outcome |
|---|---|
| step 1: colloc agrees with shooting to 1% (P 0.5) | **missed**, it fails by O(1) |
| J 18 reproduces +1.46 (P 0.95) | hit |
| J 14 or J 16 positive (P 0.5) | missed: −5.6 and −16.6 |
| the l = 0 (1, 1) piece changes sign | partly: the sign flip is in g20 at l = 0; g11 at l = 0 stays negative |
| cubic source stable in J (P 0.7) | hit |
| J 18 and J 24 have one cause | **missed**: J 18's right side equals J 20's, J 24's is 1600× larger |
| conditioning named as cause (P 0.4) | partly: noise amplified 1e-8 to 1e-4 (J 20) and 1.5e-2 (J 24) |
| ku and matching point move Re c under 2% (P 0.6) | not run |
| l0noise: > 1e-2 at J 20 | missed (1.2e-4) |
| l0src: the cone leg carries the J 24 growth | **missed**: it is the centre leg |
| l0blk: top harmonics \|m\| ≥ 2J−4 | hit |
| l0cut: below 10 after the 0.05 cut | missed |
| svdcut: (2, 0) moves over 10% | hit (91%); (1, 1) missed (4.9%) |
| svdc3: Re g20 moves over 1; Re c over 10% | missed (0.36; 0.03%); Re c under 1%: hit |
| l0src J 18: \|Zc\| in 0.5 to 5 | hit (1.013) |

## Proposed findings row

`#1335: Re c at D 4 is -5.6, -16.6, +1.5, -8.3, -7.7 at J 14 to 22, J 24 fails; the swing is in the l = 0 pieces, collocation check fails (numerical evidence; sign NOT settled; J 24 localized to the centre-leg particular solution, J 18 not explained).`

## Proposed issue comment

Phase 2 of the size term: the sign of Re c at D = 4 is not settled. Re c is −5.58, −16.64, +1.46, −8.26, −7.69 at J = 14,
16, 18, 20, 22, and J = 24 fails the second-order check. The cubic, l = 2 and l = 4 pieces are stable; the swing is in the
two l = 0 pieces, and the l = 0 (1, 1) residual halves per step of 2 in J. J = 24 is localized to the centre-leg particular
solution of the l = 0 (1, 1) system; J = 18 has the same right side as J = 20 and is not explained. The collocation
cross-check fails the full second-order residual, so there is still one method. D 3.97 and 3.90: the explicit shift
unknown does not cure the l = 0 (1, 1) failure. *Numerical evidence* only.
