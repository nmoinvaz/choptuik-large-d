# #1335: the light paper read as a student and as a referee

## Verdict

Both readings are done. In the rewrite (6b7a4f3a3) the quoted numbers I checked agree with their files, but seven
sentences are false: six carried over from f23dd92b1 and one new ("Apart from the change of size nothing in them
changes", the field shifts). Fig. 4 uses V and kappa a section before they are explained. Status: reading only, no new
computation.

```text
 REPORT_lightref.md    f23dd92b1    1-19 student, 20-25 false, 26-34 too strong, 35-36 against be942409d, 37-41 figures
 REPORT_lightref2.md   6b7a4f3a3    1-13 student, 14 false, 15-22 too strong, 23-27 captions, table: first reading now
```

## Commits (wip/i1335-lightref)

| commit | what |
|---|---|
| e9e0cecd3 | first review |
| bced3f57d | corrects a quote, the source count and two details |
| f1046018f | second review |
| b4ec17c65 | wraps the long lines of the first review |
| 61dd0ec78 | corrects "five" to six false sentences, and restores "echoing part" to the 36-59% range in both |

The commit after these holds this file as REPORT_lightref_run.md, to be dropped. The task names REPORT_lightref.md for
this copy, which is the first review's own name, so I did not overwrite it.

## Commands

At 61dd0ec78 with a clean worktree, unless said otherwise. One process, one thread, nice 10.

| command | exit | decisive line |
|---|---|---|
| wrap_prose.py --since origin/main | 0 | 0 files gained prose lines over 120 |
| proof_status_lint.py | 0 | 0 lines listed, 59 results |
| check_links.py | 0 | 4806 links checked, 0 broken |
| make_doc_index.py check | 0 | passes on the committed tree |
| check_csv_makers.py | 0 | 1498 tracked CSVs |
| solver/proof/check_la_sites.py | 0 | 0 left, 0 stale exemptions |
| make_doc_index.py write | 0 | run with merge/light2's files checked out: one folder count 209 to 211; restored, not committed |
| paper/light/check_paper.py (f23dd92b1) | 0 | PASS |
| paper/light/check_paper.py (6b7a4f3a3 files) | 0 | PASS |
| light_ring_size.py --check | 0 | both rings back, ln r falls by Delta/2 |
| light_ring_size.py --check --mutate=half | 1 | FAIL on both rings |
| light_and_waves.py --check | 0 | PASS |
| light_and_waves.py --check --mutate=rate | 1 | FAIL on 3 of 5 rows (the other 2 have no stored rate) |

## Not done

- No computation was repeated. The numbers were compared with notes and stored tables.
- notes/OUT_OF_ROUND_PUZZLE.md's sources (the simulation papers) were not opened.
- relations.csv: nothing here confirms, sharpens or refutes a row, and there is no new row. R059 is cited as it stands.

## Wrong or weak in the files (not changed)

1. solver/newmath/light_and_waves.py --check cannot fail on a row with no stored rate: D 3.625, l 16, the bottom panel
   of Fig. 6, prints "ok" under --mutate=rate. No file holds a second value or a convergence record for that rate.
2. notes/SCALAR_WAVES.md L148: the rate table says "none kept" for l = 4 at D = 4, superseded by
   notes/OUT_OF_ROUND_EDGES.md section 6.
3. notes/RING_THRESHOLD.md L243: "exact in none", while the same paragraph gives agreement within 1e-10 at D 5.

## Proposed findings row

> Light paper (6b7a4f3a3) read against its files: the checked numbers agree; 7 sentences are false (m = 0 called a
> resonance, m on the stable ring, slicing of "half the time", threshold at D 5, unrestricted L^(1/5) scaling, mode
> period, a steady field "unchanged") and several claim more than shown. *(reading, no new computation)*

## Proposed issue comment

> Read the light paper twice, as a student and as a referee, at f23dd92b1 and at the rewrite 6b7a4f3a3. The rewrite
> fixes most of the reading problems and drops the claim that the rings cause both changes. Six false sentences remain
> from the first reading (findings 20-25) and one is new (finding 14 of the second: a steady collapse's field does
> change). Fig. 4 needs its symbols before it. Findings with replacement text: REPORT_lightref.md and
> REPORT_lightref2.md on wip/i1335-lightref (61dd0ec78).
