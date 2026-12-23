# REPORT: independent review of the CAPD check of Theorem A(7) (#360)

Reviewer: a Claude session on dh170-fedora (x86-64 Linux), 11:26 to 12:58 UTC 23 Dec 2026. Branch `wip/i360-capd-review`.
Document: `proof/A7_capd_review.md`. Code: `solver/proof/review_360/capd_*.py`.

## Verdict

No error found. The CAPD check of Theorem A(7) stands as written (certified, trusting CAPD and its build): my own field,
Taylor path, Krawczyk test and covering recount all agree with it. Three should-fix items: `box_test.py zero` does not tie
X' to the C1 run (chart X doubled or times 1000 still passes); the logs' decimals are narrower than the hull I rebuild
from the saved exact sets (cause open; the Krawczyk test passes on either); the covering's controls never reach the `end` stop.

## Commits (branch tip e0890672, before the REPORT commit)

362f05cd field check; b611a48b Krawczyk; e0f2802a path and recount; 14226d89 readback; 464b823d --sets;
cd8f9609 draft review; 74d25549 la routing and final tables; e0890672 wrap.

## Commands

| command | exit | decisive line |
|---|---|---|
| capd_field_check.py | 0 | M 7: 2.5e-81, M 5: 4.1e-81; sign, eps, halfsq, cdelta exit 3 each |
| capd_krawczyk_check.py ... arc8 --ref=zero.txt | 0 | PASS, shares agree to 3.7e-4; shift, loose, perm, tag exit 3; zeroJ exit 0 (probe) |
| same with --sets | 0 | PASS, slope shares at most 5.6e-5 |
| capd_path_taylor.py run + compare (centre) | 0 | 10 stops, 0 outside; mut eq / start exit 3 (500 outside) |
| capd_path_taylor.py jac, h = 1e-22, columns 0 to 7 | 0 each | 0 of 510 outside; column 2/3 mismatch exit 3 |
| capd_cover_recount.py | 0 | 613, 601, 12, 0, ratio 6.757; stored, rule exit 3 |
| capd_readback_check.py arc8 | 3 | log narrower than rebuilt hull in 51 + 51 + 408 intervals |
| box_test.py zero / inside | 0 / 0 | PASS; shift, loose, wide exit 3; chart X x2, x1000 exit 0 |
| run_full.py replay ... 21 row21_mp_k.log | 0 | 14 of 14 agree, ratio 1.757; stored exit 3, wide exit 5 |
| wrap_prose, proof_status_lint, check_links, make_doc_index check, check_la_sites, check_csv_makers | 0 | all pass |

## Not done

CAPD not built, so the integrator, its autodiff and `field_check.py` were not run; the cause of the readback gap; the
resume path; the chart's omega units; the box runs themselves; the covering runs; one machine only.

## Wrong in the notes

Nothing wrong found in A_lemmas_M.md §6.2. Open points: the "uniqueness in X" and the box path's end comparison rest on
the stored certificate and on J(0) being a true enclosure; the text does not say the logs were not compared with the saved sets.

## Proposed findings row

capd review (#360): no error; certified status unchanged. Should fix: box_test zero ignores that X' equals the C1 run's r0 (x2, x1000 pass); logs narrower than the saved sets' hulls (open); covering controls never reach the end stop.

## Proposed issue comment

Independent review of the CAPD check of Theorem A(7) is on `wip/i360-capd-review` (proof/A7_capd_review.md). No error.
My field transcription, 60-digit Taylor path (510 of 510 inside), Krawczyk test (16 shares) and covering recount (613 / 601 / 12 / 0 / 6.757) agree.
Should fix: (1) tie X' to the C1 run in box_test.py zero; (2) the logs are narrower than the hull of the saved sets (cause open); (3) the covering controls never reach the end stop.
