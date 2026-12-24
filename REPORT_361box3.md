# #361: the second program toward smaller D (macm3, 2026-12-24)

## Verdict

`nk_box_second.py` closes for every real e = 1/(D − 2) in **[0, 9/2500], so every D from 279.8 up**, in 32 intervals
that `cover` joins into one unbroken range (*certified*: computer-assisted). The extension beyond e = 1/2000 is not
reviewed. It does not reach D = 200.

| e | D | intervals | Z | r_min ≤ | r_max ≥ |
|---|---|---|---|---|---|
| [0, 1/2000] | 2002 and up | 4 | 0.7501 | 3.29e-12 | 1.01e-10 |
| [1/2000, 13/10000] | 771.24 to 2002 | 7 | 0.7250 | 2.94e-12 | 6.80e-11 |
| [13/10000, 21/6250] | 299.62 to 771.23 | 17 | 0.9568 | 1.27e-12 | 2.64e-12 |
| [21/6250, 9/2500] | 279.78 to 299.61 | 4 | 0.8445 | 1.05e-13 | 8.36e-12 |

**Where it stops.** The bound that reaches 1 is Z, at the near column (61, 1): with J = 60, Z = 1.041 on
[123/31250, 1/250], and a straight line puts Z = 1 near e = 0.0037. The one repair tried, J = 72 on a disc of radius
1/2000, closes to 9/2500. Next: J = 66 at that disc, then a smaller disc with narrower intervals. At e = 0.00376 the
contraction constant of Lemma 1 is 0.88 for J = 66 and 1.00 for J = 72. The program gives up between 0.90 and 0.95.

## Commits (branch wip/i361-box-lower)

| commit | what |
|---|---|
| 2061371ed | `centre --amin`, `cover` over several ranges |
| 6964430e9 | CSV script |
| 0fc83c536 | `--ratio` |
| ec85a5242 | `--pd` |
| 58c82d459 | CSV columns for the second radius, disc and degree |
| 94bf887f3 | stored-Δ check |
| e960d769b | CSV script `--md` |
| 2ead8974e | the review's edits A, B, C |
| b57c1d07a | merge of origin/wip/i361-convergent into this branch, to take the review into the note |
| cef7023b9 | CSV rows to e = 9/2500 |
| b61d2bfd1 | section 14 of proof/A_all_box_second.md |
| 76b82bd53 | SOFTWARE.md file count |

Raw data: folder `I361-box-lower-macm3` of choptuik-large-d-raw (39377f3ad). Program sha256 7c2be77483b3166c, the same
in all 32 records.

## Commands and exit codes

The full commands are in section 14 of the note and in the logs.

| command | exit | decisive line |
|---|---|---|
| `centre` for r1, r2b, r3b | 0 | largest node residual 1.34e-25, 1.66e-25, 1.75e-25 |
| 32 × `interval` | 0 | each closes |
| `cover --parts` | 0 | `[0, 9/2500] is covered by 32 intervals that close and join` |
| `cover --mutate=gap` | 1 | `gap or overlap: covered up to 81/42500` |
| `cover --mutate=join` | 1 | `NOT shown to be the same` |
| `cover --mutate=radius` | 1 | `does not close` |
| 3 × `--mutate=e0centre` | 1 | Lemma 1 does not close |
| 3 × `--mutate=drope` | 1 | Y0 = 81, 478, 279 |
| 3 × `--mutate=ainv` | 1 | Z = 1.7e4, 4.2e4, 2.2e4 |
| 3 × `--probe_mutate=noinverse` | 1 | 5 of 12 columns above their bound |
| J = 60 at e = 1/250 | 1 | `Z = 1.0409` at (61, 1) |
| `nk_box_second_table.py --check` | 0 | `matches the records, 32 rows` |
| table `--mutate=stale`, `gap`, `--check --mutate=value` | 1 | |
| `nk_box_second_delta.py` | 0 | `45 of 45 stored rows lie in the enclosures` |
| delta `--mutate=shift` | 1 | `0 of 45` |
| `diag/node_residual.py`, 1e-22 added | 1 | 7.19e-22 |

Repository checks, all exit 0: `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`,
`make_doc_index.py write` then `check`, `check_la_sites.py`, `check_csv_makers.py`, `hp/dd_parts.py check`.

## t5's two requests

- The review's edits A, B and C are in (2ead8974e). A J = 12 interval gives the same record before and after. A
  tampered record now fails `cover`.
- Center residuals: largest |F| at the nodes is 1.24e-25 to 1.75e-25 on the certified ranges. That is slightly above
  the 1e-25 asked for and eight orders below 1e-17. Range 2's first failure was the center's degree in e, not its
  Newton residual.

## Not done

- D = 200.
- J = 66, a longer radius search in Lemma 1, a disc below 1/2000.
- Review of the new ranges.
- No `check_numbers.py` entry: no README number changed.

## Wrong or stale in the notes (not fixed)

- proof/A_all.md line 8 says the second program closes for D ≥ 2002. It now reaches 279.8; update after review.
- `cover`'s line `every solution within 3.287e-12 of its centre, unique within 2.642e-12` reads as a contradiction.
  The two numbers come from different intervals. Changing it changes the program's hash, so all 32 would rerun.

## Proposed findings row

`nk_box_second.py certifies the first echoing solution, all harmonics, for every real e = 1/(D−2) in [0, 9/2500]
(D ≥ 279.8), in 32 intervals. At the top Z = 0.84 with J = 72; J = 60 gives Z = 1.04 at e = 1/250. (certified,
computer-assisted; e > 1/2000 not reviewed)`

## Proposed issue comment

The second program now closes for every real e = 1/(D − 2) in [0, 9/2500], so every D ≥ 279.8, in 32 intervals that
join into one range (*certified*; beyond e = 1/2000 not reviewed). It stops at Z: J = 60 gives Z = 1.041 at
e = 1/250. J = 72 on a smaller disc reaches 9/2500. Section 14 of proof/A_all_box_second.md, branch
wip/i361-box-lower; raw data in I361-box-lower-macm3.
