# paper/lowd on origin/main: run report

**Verdict.** No headline number was found wrong. One sentence of a table caption is false, two claim more than the
paper or its files show, and the section on the second and third solutions is the largest side trip. Findings and
replacement text: REPORT_lowref.md.

## Commits

- a4265c4b3 "paper/lowd: list findings of a student and a referee reading" (wip/i1326-paperref)

## Commands

| command | exit | decisive line |
|---|---|---|
| paper/lowd/check_paper.py | 0 | PASS |
| solver/newmath/paper_review_phys_table3.py with its three files | 0 | 130 rows to D = 4, largest difference 2.6e-06 |
| the same, --mutate=shift (control) | 1 | |
| lowref_numbers.py | 0 | Delta shift 4.0e-07; delta rises as D falls: True |
| lowref_numbers.py --mutate=exact (control) | 1 | |
| lowref_numbers.py --mutate=flip (control) | 1 | |
| quotes of the paper against main.tex | 0 | 10 quotes, 0 not found |
| wrap_prose.py --since origin/main, check_links.py, proof_status_lint.py | 0 | |
| make_doc_index.py check, check_la_sites.py, check_csv_makers.py | 0 | |

## Not done

- The mutations of paper/lowd/check_paper.py were not run.
- References were not checked against publishers. The exponent's minimum and Ref. Goncalves were not recomputed.
- The figures were read as rendered images; the typeset pages were not.

## Wrong or out of date in notes

- notes/LOW_D_LIMIT.md, "W has a limit at the horizon: 0.2215 at D 3.003 and 3.005": it stops at D 3.003.
  solver/rt/data/rt_d3_profile.csv has the largest W on the cone rising to 0.62 at D - 3 = 6.9e-6.

## relations.csv

R084 and R094 were read against their files and agree. R088 and R089 are cited as they stand. No new row.

## Proposed findings row

numerical evidence: the pole distance of solution 1 rises as D falls only among three states within 4e-9 in D near
D - 3 = 5.7e-6 (4.6e-4 to 4.9e-4); none was read between there and 2.2e-4, or at the lowest D computed.

## Proposed issue comment

paper/lowd was read as a student and as a referee. One sentence is false, two claim more than the files show, and the
side-trip paragraphs are listed. Replacement text is in REPORT_lowref.md on wip/i1326-paperref.
