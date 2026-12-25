# Report: review of the no-echo proof at every large D (#1326), surface-laptop-4

## Verdict

The large-D theorem (NO_ECHO_LARGE_D.md, steps 0 to 7) holds: no gap found. Steps 0, 2 and 7 and the D = infinity
sentence need short repairs. Theorem 2 holds, with one missing restriction in step 2. Theorem 1 (a) is false for
3 < D < 4 at r^2 <= (D-2)(4-D)/2 (sent to t5 by hc at once; t5 confirmed it). Theorem 1 (b), (c) are unaffected.

| Text | Verdict |
|---|---|
| Large D steps 1, 3 (finite D), 4, 5, 6 | hold as written |
| Large D steps 0, 2, 7; "At D = infinity the same holds" | hold with a repair |
| Theorem 1 step 1 | holds with a repair |
| Theorem 1 step 2 and part (a) | gap for N <= 1 |
| Theorem 1 steps 3, 4; Theorem 2 steps 1, 3, 4 | hold as written |
| Theorem 2 step 2 | holds with a repair |

Repairs and reasons: notes/NO_ECHO_LARGE_D_review.md.

## Branch

wip/i1326-no-echo-review, from 4be8fe228.

| Commit | Title |
|---|---|
| a240856db | newmath: add a referee's checks of the large-D no-echo proof |
| a8252c72a | newmath: check the strip bounds, formula (4) and the member count |
| c02745585 | newmath: check Theorems 1 and 2 and keep the review's numbers |
| b1f025b63 | notes: add the review of the large-D no-echo proof and Theorems 1 and 2 |
| 5fe9961e4 | newmath: take the corner control on the wrong line and index the review |
| 2dca7962b | notes: correct three counts in the no-echo review |

The last commit on the branch adds only this report; drop it.

## Commands (from the worktree root; python is venv-i1326u)

S = solver/newmath/no_echo_large_D_review.py. The four runs were made on the script of 5fe9961e4, unchanged since.

| Command | Exit | Decisive line |
|---|---|---|
| python S --csv=../out-1326ner/review_rerun.csv | 0 | 113 OK, 0 FAIL; CSV identical to the committed one |
| python S --mutate=sign | 1 | FAIL (13): plane equation (S3); members off by 0.2-0.4 |
| python S --mutate=term | 1 | FAIL (7): (2) follows from (1); count at members not whole |
| python S --mutate=corner | 1 | FAIL (10): residual of (4) 5e2 to 3e4 pi |
| wrap_prose.py --since origin/main | 1 | only notes/NO_ECHO_LARGE_D.md, unchanged from the base |
| proof_status_lint.py | 0 | 0 lines listed |
| check_links.py | 0 | 2312 links checked, 0 broken |
| make_doc_index.py check | 0 | check: pass |
| check_csv_makers.py | 1 | three CSVs of the base commit; the review's CSV passes |
| solver/proof/check_la_sites.py | 0 | 3081 sites, 0 left, 0 false premises |

So two of the six checks do not exit 0, because of files this task may not edit. The forecasts are in
out-1326ner/forecast.md.

## Not done

- The whole-D results added on wip/no-echo-large-d after 4be8fe228 (no_echo_whole_D.py): not reviewed, as t5 said.
- All checks are mpmath or double precision, no enclosures. Theorem 2's finite part was rechecked at the 30 D other
  than 6, in mpmath, not ball arithmetic.
- The author's scripts were not run.

## Wrong or incomplete in the notes (reported, not edited)

- NEW_MATH.md Theorem 1 (a) and step 2 ("N > 1"): false for N <= 1. t5 is correcting it.
- NO_ECHO_LARGE_D.md step 2: "{lower side, x >= R}" must be the strip {y <= 0, x >= R}.
- NO_ECHO_LARGE_D.md step 0 cites Theorem 1 step 1 for a uniqueness it does not state.
- NEW_MATH.md Theorem 2 step 2: T_j lacks 1 <= p, s <= j+1-l.
- no_echo_plane.csv leaves out the member N = (D-1)/2 at D 5 and 7 (its script allows this).
- Failing at the base commit, not from this branch: check_csv_makers.py (no_echo_large_D.csv, no_echo_late.csv,
  no_echo_late_forecast.csv are named by no script) and wrap_prose.py --since origin/main (NO_ECHO_LARGE_D.md, 40 lines).

## My own slips

- One bounds run passed 10 minutes with no forecast (my map inversion stalled on the slit); stopped and fixed.
- The first corner mutation hung; it was stopped and redefined.
- The generated rows of notes/README.md and SOFTWARE.md from make_doc_index.py write are committed.

## Proposed findings row (status: proved by hand in the note, reviewed; the gap: proved)

"Referee check of the large-D theorem on solutions without an echo: steps 0-7 hold, with short repairs to 0, 2, 7 and
D = infinity; Theorem 2 holds with p, s <= j+1-l added. Theorem 1(a) is false for 3 < D < 4 with r^2 <= (D-2)(4-D)/2:
there N <= 1 and the scalar's derivative diverges at the cone."

## Proposed issue comment

The proof for every large D (notes/NO_ECHO_LARGE_D.md) has had an independent review. No gap was found in steps 0 to 7.
Three steps and the D = infinity sentence need short repairs, written out in notes/NO_ECHO_LARGE_D_review.md. Theorem 2
holds once its band sum says p, s <= j+1-l. Theorem 1 (a) is wrong for 3 < D < 4 at small r: there the scalar's
derivative diverges at the cone. Parts (b) and (c) and the large-D theorem do not depend on it.
