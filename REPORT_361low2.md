# #361: the second program carried below D 279.8 (macm3, 2026-12-25 UTC)

## Verdict

`nk_box_second.py` with J = 66 closes for every real e = 1/(D − 2) in **[9/2500, 21/5000]**. With the earlier ranges
it covers **[0, 21/5000], every D from 240.1 up**, in 49 intervals that `cover` joins (*certified*:
computer-assisted, not reviewed). It does not reach D = 200. No control fired on real data.

| e | D | intervals | Z | r_min ≤ | r_max ≥ | disc |
|---|---|---|---|---|---|---|
| [9/2500, 1/250] | 252 to 279.77 | 10 | 0.9430 | 2.18e-13 | 2.48e-12 | 1/2000, 1/4000 |
| [1/250, 41/10000] | 245.91 to 252 | 2 | 0.9668 | 4.51e-13 | 1.36e-12 | 1/4000 |
| [41/10000, 21/5000] | 240.10 to 245.90 | 5 | 0.9663 | 4.74e-13 | 1.31e-12 | 1/8000 |

J = 66 closed on the first interval, so none of the four attempts was used.

**Where it stops.** Run time, not a bound: at e = 21/5000, Z = 0.9663 at (67, 1) and (1 − Z)² = 1.1e-3 against
2Z₂Y₀ = 6.7e-4. The next limit is Lemma 1 on the complex disc, not Z. With J = 66 it closes at e + disc = 0.004338 and
not at 0.004361 (J = 60: 0.004551 and 0.004601; J = 72: not at 0.004200). D = 200 (e = 0.00505) needs a change to the
program: a larger J lowers the Lemma's reach, and a smaller one puts Z above 1.

## Commits (branch wip/i361-box-lower2, from f2970c620)

| commit | what |
|---|---|
| 4c4e2e946 | table script: `--program-sha` |
| ce96da8b5 | table and stored-value scripts skip absent intervals of a cut |
| c27e1b784 | `data/nk_box_second.csv`, 49 rows |
| 8371080cc | section 15 of proof/A_all_box_second.md, status line, two lines of section 14 |
| fc3d9928a | section 15: D bounds rounded inward |

Raw data: folder `I361-box-lower2-macm3` of choptuik-large-d-raw (595831da6). The records carry program sha256
7c2be77483b3166c, as the earlier 32 do.

## Commands and exit codes

The full commands are in section 15 of the note and in the logs.

| command | exit | decisive line |
|---|---|---|
| `centre` r3, r4, r5 | 0 | |
| `diag/node_residual.py` on r3, r4, r5 | 0 | largest 1.82e-25, 2.01e-25, 2.03e-25 |
| `diag/node_residual.py --mutate` | 1 | 7.23e-22 |
| 17 × `interval` | 0 | each closes |
| `interval` upper half of [1/250, 41/10000], `--probe=12` | 0 | `12 columns, 0 above their bound`, largest 0.86 of its bound |
| `cover --parts` | 0 | `[0, 21/5000] is covered by 49 intervals that close and join` |
| `cover --mutate=gap` | 1 | `gap or overlap: covered up to 611/212500` |
| `cover --mutate=join` | 1 | `NOT shown to be the same` |
| `cover --mutate=radius` | 1 | `[611/212500, 2547/850000] does not close` |
| `--mutate=e0centre` | 1 | `Lemma 1 does not close at level 67` |
| `--mutate=drope` | 1 | Y0 = 3.235e+02 |
| `--mutate=ainv` | 1 | Z = 22446.8 |
| `--probe=12 --probe_mutate=noinverse` | 1 | `12 columns, 5 above their bound` |
| `nk_box_second_table.py --check --program-sha=…` | 0 | `matches the records, 49 rows` |
| table `--mutate=stale`, `gap`, `value`, each with `--check` | 1 | |
| `nk_box_second_delta.py` | 0 | `216 of 216 stored rows lie in the enclosures` |
| the same on each new range alone | 0 | 147, 14 and 10 rows, all inside |
| delta `--mutate=shift` | 1 | `0 of 216` |
| `diag/scan_lemma.sh` | | disc step only; where Lemma 1 closes, above |

Repository checks, all exit 0: `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`,
`make_doc_index.py write` then `check`, `check_la_sites.py`, `check_csv_makers.py`, `hp/dd_parts.py check`,
`check_numbers.py --selftest` (3244 of 3244)..

## Forecast

Written before the first run (`forecast.md`). J = 66 closing and Z at e = 1/250 came out as forecast (0.94). I expected
the lowest D to be 250 to 265, and it is 240.1. `M2` is not an option of this program (it is `nk_point.py`'s); ρ stayed
5/128 and ν₁ 91.

## Wrong in the notes or code before this task

- At f2970c620, section 14's `nk_box_second_table.py ... --check` exits 1, `[0, 1/8000] was made by another program`.
  My zero-width edit of #89 (10a80e1a6) changed the program's hash. Fixed here with `--program-sha`; section 15's
  command checks all rows.
- Section 15 cites commit b1e7dc032 for the program that made the records. It is in this branch's history, not yet in
  main. If wip/i361-box-lower is rebased or squashed into main, that hash needs updating.

## Not done

- D = 200, and anything past e = 21/5000.
- Review of sections 14 and 15.
- No `check_numbers.py` entry: no README number changed.
- The Lemma 1 scans are the disc step alone, run through `diag/disc_only.py` in the raw folder, not an option of the
  program.

## Proposed findings row

*certified* (not reviewed): `nk_box_second.py` with J = 66 carries the second certificate to e = 21/5000 (D ≥ 240.1),
49 intervals joined. Lemma 1 on the disc, not Z, is the next limit, near e + disc = 0.0043; D = 200 needs a program
change (numerical evidence).

## Proposed issue comment

The second program now covers every real e in [0, 21/5000], so every D from 240.1 up, in 49 joined intervals
(computer-assisted, not reviewed; section 15 of proof/A_all_box_second.md).

| range of D | intervals | J | largest Z |
|---|---|---|---|
| 279.8 and up | 32 | 60, 72 | 0.957 |
| 252 to 279.8 | 10 | 66 | 0.943 |
| 245.9 to 252 | 2 | 66 | 0.967 |
| 240.1 to 245.9 | 5 | 66 | 0.966 |

D = 200 is not reached. Lemma 1 on the complex disc stops near e = 0.0043 with J = 66, and a smaller J puts Z above 1.
Going there needs a change to the Lemma's constants on the disc or to the near columns' bound.
