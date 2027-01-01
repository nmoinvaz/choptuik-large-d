# paper/family at 08a112d37: run report

**Verdict.** Seven sentences are wrong or claim more than the files show: one false, six too strong. No number or
citation key was found wrong. Findings and replacement text: REPORT_famref.md.

## Commits

- 2c542c0a0 "paper/family: report factual errors of the trimmed text" (wip/i1326-paperref)

## Commands

| command | exit | decisive line |
|---|---|---|
| paper/family/check_paper.py, trimmed tree | not recorded | `FAIL  cause of the meeting  not in the text`, `FAIL: 1` |
| center_rate.py family_fields.csv | 0 | solution 1: median rate 2.595 |
| center_rate.py family_fields.csv 0.5 (control) | 0 | solution 1: median rate 1.298, so the number follows the data |
| wrap_prose.py --since origin/main, check_links.py, proof_status_lint.py | 0 | |
| make_doc_index.py check, solver/proof/check_la_sites.py | 0 | |

## Not done

- Wording and layout, as asked. Sentences rewritten after 08a112d37 were not read.

## Wrong in notes or checks

- paper/family/check_paper.py fails on the trimmed tree: it still looks for "Without it the pair stays complex".

## relations.csv

Nothing computed here confirms, sharpens or refutes a row. No new row.

## Proposed findings row

numerical evidence: on the past light cone a higher solution comes close to the static solution, not at the center,
where the rate |sqrt2 dphi/dln T| is between 0.9 and 1.1 for at most 1% of a half period (solutions 1 to 6, D 4).

## Proposed issue comment

paper/family at 08a112d37 was read for factual errors. One sentence is false and six claim more than the files show.
Replacement text is in REPORT_famref.md on wip/i1326-paperref.
