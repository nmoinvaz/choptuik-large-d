# Graph audit: are the graphs still true? (#1326)

**Verdict.** 119 of the 185 current graphs are true as they stand. 66 need a change of text, a finding or a redraw.
12 of those are outdated.

    true             119  ████████████████████████
    overclaims        31  ██████
    finding missing   14  ███
    outdated          12  ██▌
    cannot tell        8  █▌
    wrong number       1  ▏
    (graphs per verdict; one block is 5 graphs)

`graph_audit.csv` has one row per graph with the sentence, the finding or file, and a proposed title and text. No row
proposes `replaced` or `withdrawn`. Nothing was pushed to the graphs repository.

Inputs: the main repository at df821aef2 (findings.csv to F1420), the graphs repository at cb183f0.

## The ten that matter most

| | graph | verdict | what a reader would take wrongly | shown by |
|-|-------|---------|----------------------------------|----------|
| 1 | P008 | outdated | The one formula is within 0.01 % from D 4 up. Solution 5 at D 4 misses by 8.4 %. | F1420 |
| 2 | G043, G044 | overclaims | The half-turn lines have nothing fitted. Two constants are fitted at D 4. | F1402, R035 |
| 3 | S005 | outdated | Solution 4 ends at D 5 and solution 5 at 6.25. They reach 3.15 and 4. Needs a redraw. | F1382, F1404 |
| 4 | P002 | outdated | "Every solution found so far" stops at 11. Solutions up to 125 are solved at infinite D. Needs a redraw. | F1215, F1313 |
| 5 | P016 | overclaims | The series stops working below the listed D. The data only stop there, at a miss of 0.02 % or less. | large_d_period_test.csv, F1308 |
| 6 | G042 | outdated | Echo-free modes from index 9 up are not counted. They are, to 20. | F1354 |
| 7 | K007 | outdated | D 3.4 and 3.5 are only predicted. They are computed to squashes of 15 and 16 %. | F1380, K008 |
| 8 | M008 | overclaims | A tuned collapse lands on solution 1 at D 12 and 20. Those runs started from its own fields. | F1144, F1406 |
| 9 | L012, M002 | outdated | Solution k has k pairs of light rings. Solutions 1 to 3 have one more near D 3. | R107, F1304, F1355 |
| 10 | M004, M003 | outdated | The maps of what is missing lack solution 5 at D 4 and solution 4's light rings. | F1404, F1401, F1393 |

## The known cases

| case | found |
|------|-------|
| solution 5 below D 6.25 from the old solver | 14 graphs hold such values in their data: C003 C010 F006 F012 G043 G044 G045 G046 G048 G049 L028 L032 P015 P022 |
| the scaling law said to hold at low D (F1410) | no current graph says it; P018, P019 and P020 state their own D ranges |
| a symmetric growth rule (F1408) | G044 ("two opposite directions"), marked overclaims |
| solution 5 with fewer than nine modes at D 4 (F1408) | no current graph says it; G046 says nine |

The old values differ by 2.9e-6 to 5.5e-5, which changes no claim and no visible dot. So they do not make a graph
outdated. The five graphs that are otherwise true (C003 C010 F012 L028 P015) carry a note to redraw when the data is
remade. A scan up to D 7.5 (F1395's range) finds the same 14.

## Commands

From the main checkout, `W=/home/nathan/Source/out-graphaudit`.

| command | exit | decisive line |
|---------|------|---------------|
| `$W/work/run_audit.sh . $W/in/graphs $W/graph_audit.csv --complete` | 0 | 185 of 185 graphs |
| same with `--mutate=badid` | 1 | Z999: not a current graph |
| same with `--mutate=badfinding` | 1 | L032: unknown F9999 |
| same with `--mutate=dup` | 1 | P001: twice |
| same with `--mutate=empty` | 1 | L032: no sentence or no source |
| same with `--mutate=missing` | 1 | 1 current graphs have no row |
| `python3 -I $W/work/numbers.py . $W/in/graphs` | 0 | 267 rates and 6120 periods; 0 differ |
| same with `--mutate=shift` | 1 | 6384 differ |
| `python3 -I $W/work/old_s5.py . $W/in/graphs` | 1 | 14 graphs (exit 1 means found) |
| same with `--mutate=shift` | 1 | 23 graphs |

The repository checks, run from the branch with the report committed, each exit 0: `wrap_prose.py --since
origin/main`, `proof_status_lint.py`, `check_links.py`, `check_csv_makers.py`, `make_doc_index.py write` and `check`,
and `check_la_sites.py` in `solver/proof`.

## Commits

* Raw output, repository choptuik-large-d-raw2, folder `I1326-rpi5-graphaudit`: 9adaec8, b9e9954, b8ced22, 234060f,
  c638e84, 2323125 (batches of 30), 6c8d094, 3efa821, af6af55.
* Branch `wip/i1326-graphaudit`: one commit, this report. No CSV is added to the main repository.

## What is not done

* The verdicts are one reading, with no second reader. The scripts check ids and numbers, not judgments.
* The graphs were read as text (labels, hover titles, `sees`, `says`). None was rendered and looked at.
* `numbers.py` covers periods in hover titles (P008, P013, S001, S005), G046's rates and one quoted value of K001.
  Other numbers, the ends of the light rings among them, were compared by reading.
* `numbers.py` accepts any stored row, preliminary ones included. A graph drawn from a superseded row passes.
* 8 graphs are "cannot tell": part of what they show is in no tracked file or finding.

## Seen outside the graphs (not changed)

* F1325 gives the meetings for solutions 2 to 6; notes/DERIVED_RATES.md says 2 to 7. The 7th misses its solved curve
  by 0.2 in `large_d_rates_meet.csv`.
* notes/MODE_FIELD_DD.md says solution 20 has not been run. G028 shows it solved by `mode_field_dd.py`.
* L032, G048 and G049 draw solution 6 values that are in no tracked file. notes/FLOW_PERIOD.md says nothing there looks
  for a sixth solution at D 4.

No relation of relations.csv was confirmed, sharpened or refuted by new work here. No new relation is proposed.

## Proposed findings row

*numerical evidence*: Of 185 current graphs in choptuik-large-d-graphs (cb183f0), read against findings to F1420, 119
are true, 31 claim more than their finding, 14 name none though one is needed, 12 are outdated, 8 cannot be checked
from tracked files and 1 has a wrong number. Periods in hover titles match the stored tables.

## Proposed issue comment

Graph audit done: 119 of 185 current graphs are true, 31 overclaim, 14 lack a finding, 12 are outdated, 8 cannot be
checked, 1 has a wrong number. Fix first: P008 (formula fails below its fitted D), L012 and M002 (light-ring count),
G043 and G044 ("nothing fitted"), S005 and P002 (redraw). Table and proposed texts: raw2 folder
`I1326-rpi5-graphaudit`.
