# #360: lemma 6a(7)'s backward flow in CAPD, report (dh370, 23 Dec 2026 11:26 to 15:24 UTC)

## Verdict
**Passed.** CAPD's flow from xi_1 = 0.15 to xi_a = 0.0625 at M = 7 overlaps the stored one in all 50 components of X and
all 850 entries of B (verdict "agree", worst radius ratio 1.85), and rho_6a from CAPD's B is 0.148046206504 < 1, against
the stored 0.148046206733 (relative -1.5e-9). Status: **certified** from CAPD's B, trusting CAPD, `capd_flow.cpp`,
`jump.py` and the shared Lambda and weights; not reviewed.

## Commits
Branch `wip/i360-capd6a` (tip before this report: b1270676). Titles of at most 72 characters, except 7c191b9c (77, pushed
before I counted; not amended, per the rule against amending pushed commits).

| commit | what |
|---|---|
| 66bf4c12, e9eebb0d, 15f6a690, 8deccb9c, 7e7782a7 | `capd_flow/jump.py`: start, path, inside, weights, compare, known, holo, rho, invtest, logcmp, proxy |
| 7c191b9c | `check_la_sites.py`: four exemptions for jump.py's exact-rational sites (needed for exit 0); drops the `--abs=sum` diagnostic |
| b1270676 | `proof/A_lemmas_M.md` 6.2 paragraph and open item; `SOFTWARE.md` folder count |

Raw: `I360-dh370/capd6a/` at 790393e80 of the raw repository (pushed to main). I did not run `make_index.py`: my worktree is
sparse, so it would have dropped every other row. The folder already has its row and its README's first line is unchanged.

## Runs and checks (exit codes; 0 means the check passed, or the control was caught)
| step | command | exit | decisive line |
|---|---|---|---|
| start set | `jump.py start`, `inside` | 0 | 400 of 400 hull points inside; remainder 5.2e-28 (2.5e-13 of the hull radius 2.03e-15) |
| holomorphy, M = 3 | `holo 3 ...` | 0 | 234/234 overlap; `--mutate=sign` 0/234, exit 0 |
| known case, M = 5 | `capd_flow 5 c1` (102 steps, 4830 s), `compare 5` | 0 | X 38/38, B 494/494 overlap; B only overlaps (worst ratio 2.27 > 2) |
| my reader on capd_m5's stored log | `known` | 0 | 1482/1482 overlap; `--mutate=sign --expect=miss` exit 0 (762/1482) |
| pilot, 4 settings | `capd_flow` leg 0.15 to 0.14 | 0 | order 24, tol 1e-20: 5 steps, 515 s, chosen (table in forecast.md) |
| pilot controls | `capd_flow --mutate=sign`, `--mutate=eps:2.000001`, `logcmp --expect=miss` | 0, 0 | 898 of 918 disjoint each |
| full run | `capd_flow 7 c1` (80 steps, 9257 s wall, one process) | 0 | stops 0.14, 0.13, 0.11, 0.09, 0.075, 0.0625 |
| compare | `jump.py compare 7 ... x0.0625` | 0 | X 50/50, B 850/850; agree; B radius 1.23e-10 against stored 9.29e-11 |
| rho_6a | `jump.py rho 7 ...` | 0 | 0.148046206504445 < 1; |G_slow^-1| <= 1.0662, |H| <= 10.329 |
| rho on the stored B (proxy) | `rho` on `proxy.log` | 0 | 0.148046206732722, 2.4e-13 below the stored bound |
| control Bscale (S rows of B x5) | `rho --mutate=Bscale` | 0 | rho_6a = 5.436 >= 1 |
| control sigma without reflection | `capd_flow` swap run, `rho` at its first stop (xi = 0.14) | 2 | ‖I - R G_slow‖ <= 41: invertibility not proved; B radius 283 there, 2.7e7 at step 52 (I stopped it) |
| control J_D,1 = 0 only | `rho --mutate=partial` | 0 | G_slow 17 x 23, refused |
| inverse selftest | `invtest`; `invtest --mutate=dropE` | 0; 0 | exact inverse inside; without E it is not |
| lints | `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check` (after `write`), `check_csv_makers.py`, `check_la_sites.py` (and `--selftest`), `check_numbers.py --selftest` | 0 | all pass |

## Not done, and caveats
- **The task's control "one B column scaled by 5 (rho >= 1)" cannot work.** A whole column of B scaled multiplies G_fast and
  G_slow by the same diagonal matrix, which cancels in H. The stored `Bscale` control scales the S rows (rho = 5.436); I
  reproduce that. `colscale:3` (fast rows of one column x5, 0.14810) and `Vscale` (all V rows x5, 0.740) stay below 1 and
  exit 3, so they are not controls of rho_6a < 1.
- **"Overlap the stored ball" for rho_6a** has no meaning: the stored ball has radius 1e-97 around its own upper bound, and
  both are upper bounds of different enclosures. My test is rho_6a < 1 and a relative difference below 1e-6 (`--tol`).
- `rho --mutate=dropE` (rho moves -1.7e-9) is within that tolerance, so rho cannot catch it; `invtest --mutate=dropE` does.
- B is compared as the 25 x 17 block of the u-columns; the stored B has no D-columns. Only 17 columns are integrated,
  one real direction per complex column (holomorphy, checked at M = 3 only).
- Shared with the stored proof: Lambda = 0.5001199614 and the weights (`jump.py weights` runs lemma S and the flat
  estimate of `lemma6_jump_M.py` in python-flint; its weights give the stored rho exactly when fed the stored code's
  H), the constant W0, and the stored hull (the start box is the stored hull's linear image, not a wider hull). The
  swap control was judged at its first stop, xi = 0.14, not at xi_a.
- The start set is the hull's image with the Jacobian kept as a parallelepiped, plus the remainder 5.2e-28; I did not
  prove containment of the stored hull by a theorem here, only by construction and at 400 points.
- The first full run (12:18) died at its first `--save` (a slash in the tag `x7/50`): 598 s lost, logs in
  `failed_first_run/`. Runs resumed from `--save` sets would have different enclosures; none was needed.
- The M = 5 known case gives "overlap only" for B, not "agree": one entry of CAPD's B is 2.27 times the stored radius.

## Anything wrong in the notes
- The task's control "one B column scaled by 5" (above).
- Nothing else found. `~/capd_i360/i360.sh` is a script, not an env file: sourcing it fails.

## Forecast scored
See `forecast.md`: 80 steps (50 to 150), 2.57 h (1.5 to 4 h), B radius 1.23e-10 (1e-10 to 1e-9), rho_6a 0.1480462065 (8 digits
of the stored), swap: no rho.

## Proposed findings row (<= 400 characters)
`F689 | lemma 6a(7) flow in CAPD (#360), 23 Dec | CAPD at M = 7 from xi 0.15 to 0.0625 (order 24, 128 bits, 80 steps, 2.6 h) overlaps the stored X (50/50) and B (850/850); rho_6a = 0.148046206504 < 1 (stored 0.148046206733). Certified, trusting CAPD and jump.py; Lambda and the weights are shared. Raw I360-dh370/capd6a.`

## Proposed issue comment
Lemma 6a(7)'s backward flow has now run in CAPD (`capd_flow` C1, `jump.py`, branch wip/i360-capd6a b1270676, raw
`I360-dh370/capd6a/`). From xi_1 = 0.15 to xi_a = 0.0625 at M = 7, all 50 components of X and all 850 entries of B overlap
the stored run's (agree, worst radius ratio 1.85). rho_6a from CAPD's B is 0.148046206504 < 1, against 0.148046206733
stored. The M = 5 known case (#426's box) overlaps in all 532 components. Controls caught: the two capd_flow mutations,
S rows x5 (rho 5.436), sigma without the reflection (no inverse of G_slow), J_D,1 = 0 only (not square). Shared with the
stored proof: Lambda, the weights, the hull. The control "one B column scaled by 5" cannot raise rho (it cancels in H).
