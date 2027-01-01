# REPORT u2rev (#1326): independent review of b = 1.5356e4, chain u2

Started 2027-01-01 17:37 UTC, finished about 18:15 UTC. Branch wip/i1326-u2rev.

## Verdict

I could not break b = 1.5356e4. In ball arithmetic (python-flint, no code of exb_split.py or cone_tail.py), all 560 parts × 15 links of
the chain u2 are recorded at 1 + 1.0000e-9 above the exact value of the scheme (from 9.9999e-10 to 1.0000e-09), and the largest exact b
is 1.535603e4 at part 506. The scheme is above the true norm (largest lower bound 573.67). My hand derivation of u gives the note's
equation (su)' = -2cu - sβδW, u(0) = 0. Both planted errors are caught.

No gap in the inequality chain. Two places need a sentence in the note: the ray reading (proof in note section 5.3, which makes the
*conditional* status *proved* from the chain), and that b is the bound at the stored orbit, not on the tube (5.4).
The closing-test value in the task (0.36) is not the one of the note's table (0.276).

## Commits (branch wip/i1326-u2rev, tip listed by `git log`)

| commit | what |
|---|---|
| fd13fc317 | u2_review.py: derive, dn, balls |
| 8c316c41b | round and sens commands |
| 1796a93eb | data/u2_review_six.csv |
| 697063501 | notes/SECOND_EXISTENCE_U2_review.md, doc index |
| e2e94ad85 | closing-test values in the note |
| last | REPORT_u2rev.md (t5 drops it) |

Raw: choptuik-large-d-raw2, folder I1326-u2rev-dh370 (commit c8f5c52c).

## Commands

| command | exit | decisive line |
|---|---|---|
| `u2_review.py derive` | 0 | residual 0; numeric 2.4e-08 |
| `derive --mutate=sign` | 1 | residual -2*B(s)*w(s) |
| `dn s2_n100_h2.npz` | 0 | 3.2e-13, 3.3e-12, 8.7e-13 |
| `dn --mutate=sign` | 1 | 1.2e-02, 9.1e-01, 5.2e-02 |
| `balls --parts 506,531,341,0,250,559 --procs 3 --csv data/u2_review_six.csv` | 0 | largest b 1.535603e+04 (part 506) |
| `balls --parts all --procs 3` | 0 | 560 parts x 15 links, gap 9.9999e-10 to 1.0000e-09 |
| `balls --parts 506,531 --sandwich 506,531` | 0 | fine -2.668%, coarse +4.416% (506) |
| `balls --parts 506 --mutate=sign` / `low` / `low:Psi` | 1 / 1 / 1 | link gaps -2.37 to +3.70; profile below float orbit |
| `round` | 0 | weights 0.0u 1.8u 3.1u, powers 1.0u 2.8u 3.4u |
| `round --mutate=pow` | 1 | x^3 error 53.4u above the assumed 6u |
| `exb_round.py` | 0 | 3.04e-11 against 1e-9 |
| `exb_round.py --mutate=up` / `exact32` | 1 / 1 | |
| `sens --factor 1 / 40 / 50 / 1000` | 0 / 0 / 1 / 1 | 3.04e-11, 8.83e-10, 1.10e-09, 2.19e-08 |
| wrap_prose.py --since origin/main | 0 | 0 of 485 files |
| proof_status_lint.py, check_links.py | 0, 0 | |
| make_doc_index.py check | 0 (after `write`) | check: pass |
| check_la_sites.py (solver/proof) | 0 | 0 left, 0 stale |
| check_csv_makers.py | 0 | 1577 tracked CSVs |

## Rounding

`exb_round.py` assumes correctly rounded IEEE float64 +,-,*,/ (no FMA), left-to-right `np.cumsum` and `np.cumprod`, and cell weights and
powers with errors at most 2u, 5u, 12u and 2u, 4u, 6u. Not proved; measured here on the real grid and below them (0.0u, 1.8u, 3.1u;
1.0u, 2.8u, 3.4u), cumsum and cumprod bit for bit sequential, numpy's x*x and x**3 at most 1.00u on 50000 points. The assumed errors could be
between 40 and 50 times larger before part A fails. Nothing like multidouble's double-double product constant is used (the files
have no multidouble, double-double, fused product or 80-bit float). The ball check shows directly that each recorded float is above the
exact value, on this machine and numpy build; a rerun elsewhere is covered by the argument only.

## Not done

- No second implementation of the certificate float run (`cone_tail.run`) on another machine or numpy build.
- The chain of the old b (part 531: 2.12e5) was not run as a control; its value is taken from the note.
- How K₂ uses b on the tube (5.4 of the note) is not followed.
- `dn` is on three states of one orbit, real s.
- The profiles `Shells.bound` were read, not rerun in ball arithmetic.

## Wrong or unclear in the notes

- 0.36 (task, relations.csv R228) against 0.276 = 1/3.62 in the table of 7.2 at 280 groups; R228's 3.5 for the old b against 1/0.37 = 2.7
  (line 22 of the note: 2.71).
- The note says the ray reading is *conditional* and "not separately checked". It follows from the chain (no derivatives, only products and
  ray integrals); see section 5.3 of my note.
- `exist2_ball.csv` L, ρ, S are float64, not enclosures (known in the note).
- The task text says the folder `in` holds the inputs; it was empty (fetched with git archive from raw2).
- The generic task template asks for a "started" comment and a `running` label; the task forbids issue comments. I posted nothing.

## Proposed findings row

`*numerical evidence*: b = 1.5356e4 of the chain u2 reproduced in ball arithmetic on 560 parts (every link 1e-9 above exact, the derivation of u matches); the partition is 2.7% to 4.4% loose; b is 26 times the true norm 5.8e2; review by reading, run by ball check.`

## Proposed issue comment

Independent review of b = 1.5356e4 (chain u2): my hand derivation of u gives (su)' = -2cu - sβδW with u(0) = 0, as in 7.2. A second program in python-flint balls (no code of exb_split.py) gives, for all 560 parts, every link of the majorant within 1e-13 of 1 + 1e-9 above the exact value, largest b 1.535603e4 (part 506). The true norm is about 580. The planted errors (sign of u's source; a profile 1% low) exit 1. Two sentences are needed in the note: the ray reading follows from the chain, and b is the value at the stored orbit. Closing test at 280 groups: 0.276 from the table, not 0.36. Branch wip/i1326-u2rev, raw I1326-u2rev-dh370.

## relations.csv

- R228: confirmed in direction (u2 closes at 280 groups); its numbers 0.36 and 3.5 do not match the table of 7.2 (0.276 and 2.7): sharpened, to be checked by t5.
- New row, no id: topic Structure of the problem; thing_a: b of the chain u2 at D = 4; thing_b: true norm of DN; relation: the certified b is 26 times the true norm and reproduced in balls; kind: bound; status: numerical evidence; valid_for: solution 2, D 4, 280 groups; how_well: 15356 against 580; source: notes/SECOND_EXISTENCE_U2_review.md.
