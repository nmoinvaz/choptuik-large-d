# I1335 waves4: where do test fields of large angular number stop growing on solution 4?

## Verdict (numerical evidence)

The forecast from the light rings alone, written first, holds on solution 4. It said growth stops at D 4.353 (l = 16)
and 4.185 (l = 32). The runs give 4.347 to 4.364 and 4.183 to 4.190, as ranges over grids and dampings, not error bars.
The forecast that moves solution 3's distances over (4.213, 4.102) missed. My own guess, between the two, was wrong.

Solution 3 also gains l = 8 (4.359) and l = 64 (3.978). With them its limit in l is 3.881 by the rule fixed before the
first runs, 0.011 above its ring end 3.870 (bar 0.02).

Three limits on this:

- The solution 4 ends need `ring_waves.py` with damping 1000, not the 100 used before. That was chosen after damping 100
  runs had been seen. At l = 16 damping 3000 gives the same rate. At l = 32 the rate still moves (0.008 in D).
- The second program confirms only the growing side at D 4.2, l = 16 (difference 1.5e-3). Even there it fails its own
  agreement rule: the frequency moves with degree and time step. It does not find the wave on any decaying side.
- Solution 3's l = 64 end rests on one grid at damping 100. With damping 1000 it was 3.971, and the limit then landed
  0.05 below the ring end.

Branch `wip/i1335-waves4`, tip 2c64c2bd3 before this report's commit.

## Commits

All signed. The forecast commit is 21face8e9, pushed before any test field was run on solution 4. I reworded two titles
that were over 72 characters and force-pushed my own branch.

```
2c64c2bd3 WAVES_HIGHER: quote only numbers that a table holds
c7b635d94 WAVES_HIGHER: add the half step and half edge checks on solution 4
8576cd1ad WAVES_HIGHER: add solution 3's l = 64 end and its limit in l
3829c5078 notes: index WAVES_HIGHER's new title
1ce84ef15 WAVES_HIGHER: add D 4.18 on the finer grid
79e40c72b WAVES_HIGHER: rewrap three long lines
4f5892b65 waves_higher: run the second program's speed control on solution 3
03de71e88 WAVES_HIGHER: add solution 4's ends at l = 16 and 32 and their score
00fb09786 waves_higher: check the states solved at D 3.97, 4.18, 4.35 and 4.4
426ad548c waves_higher: add solution 4's ends so far and draw them
f33b2a730 waves_higher: add the wrong-D control to the known case
f3a287c1e waves_higher: fit the limit in l from the ends of several tables
0580b7aac waves_higher: name the commands of solution 4's tables
d4f76c9f0 waves_higher: record the known case with the angular term dropped
ca15f4769 waves_higher: add the damped runs to solution 4's rate tables
5b38f6c26 waves_higher: gather one end per solution and l over the damped grids
4426632ab waves_higher: keep runs with a damped outer region apart
8f3ddf4d4 waves_higher: record solution 3's known rate from a rebuilt sample
66ba5e913 waves_higher: keep the modes that sit off the light cone apart
1eba38b8e waves_higher: add a known-rate check and solution 4's periods
21face8e9 waves_higher: forecast solution 4's wave ends from its light rings
```

`origin/main` has moved on. The only file changed on both sides is `notes/README.md`, and a trial merge is clean.

## Commands, exit codes, decisive lines

All from `solver/newmath` with venv-i1326u unless named. Logs in raw2 `I1335-waves4-surface/logs/`.

| command | exit | decisive line |
|---|---:|---|
| `waves_higher.py known`, solution 3, D 4.1, l = 16 | 0 | +0.181559 + 0.050120i against +0.1816 + 0.0501i, difference 4.6e-5 (bar 1e-3) |
| `waves_higher.py echo st/s4_D*.rts --solution=4` | 0 | 13 states ok against the stored table; D 4.18 and 4.35 have no stored row |
| `waves_higher.py score` | 0 | rings alone: -0.005 and -0.001, pass; shift of solution 3: +0.13 and +0.08, miss |
| `waves_higher.py agree`, D 4.2, l = 16 | 1 | difference 1.5e-3, not converged (frequency 0.201, 0.186, 0.131) |
| `plot_waves_higher.py --check` | 0 | 19 dots match the CSVs, four ring-end lines |
| control: `known` on the `--mutate=noang` run | 1 | FAIL, +0.513 + 0.496i |
| control: `known` on the sample of D 4.22 | 1 | FAIL, -0.212 + 0.333i |
| control: `agree` on spectra with `--mutate=speed` | 1 | FAIL, +0.545 + 0.452i against +0.182 + 0.050i |
| control: `echo --mutate=delta` | 1 | FAIL, relative 1.0e-4 at D 4.2 |
| control: `rings4 --mutate=state` | 1 | FAIL, no ring |
| control: `plot_waves_higher.py --check --mutate=drop`, `=move` | 1, 1 | FAIL, the dots are not the rows |
| `wrap_prose.py --since origin/main` | 0 | 0 of 443 files gained long lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 4011 links, 0 broken |
| `make_doc_index.py write`, then `check` | 0, 0 | pass |
| `check_csv_makers.py` | 0 | 1401 tracked CSVs |
| `solver/proof/check_la_sites.py` | 0 | 0 left |

The old tables (`waves_higher_ends.csv`, `waves_higher_limit.csv`) come out unchanged from the edited script.

## Forecast scores (`forecast.md`)

| what | score |
|---|---|
| F1: rings alone, solution 4 | right at both l |
| F1: shift of solution 3, and my guess between | wrong |
| F2: second program brackets l = 16 | wrong |
| F3: damping only the outer region | wrong; that option moves the known case and is not used |
| F4 to F8 | mixed; see the file |
| F9: solution 4, l = 8 | not run |
| F11: damping 3000 | right at l = 16, wrong at l = 32 |
| F12: l = 64 at damping 100 | right |
| F13: half time step and half inner edge | right on the rate |

## Not done

- No second program on a decaying side of solution 4, and none at l = 32. Degree 192 finds -0.36 and degree 320 leads
  with +0.110; the agreement set at degrees 320 and 384 would not have finished.
- Solution 4 has no limit in l: two ends only. l = 8 was not run to its end and l = 64 not run.
- Solution 4 at D 4 fails the sample checks up to Nq 6400, Nt 3072. No end needed it.
- Three runs were stopped to free cores: D 4.5, l = 16 and D 4.3, l = 32 on second grids, and two l = 64 runs on the
  0.0075 grid. The log of the latter shows -0.194 at D 3.95 against +0.175 on 0.0059.
- `ring_waves.py --xs` moves the known case and is not used.

## Slips

- Three workers once claimed one queue file (Git Bash lets concurrent `mv` of one file all succeed). I stopped my own
  duplicates and claim with `mkdir` now.
- The job limit was passed twice for a few minutes: 7 jobs when it was 6, and 8 threads when it was 7.
- Some runs over 10 minutes had no forecast first: the two solves (noted in F10), and the F13 runs, whose forecast was
  written after they started.

## Wrong in the notes

Nothing found wrong in the existing text. Two things it does not say:

- A damping of 100 can leave rough light-cone modes above a weak wave. Sections 4 and 5 rest on ends that both programs
  agree on, so those stand.
- The damping grows as (kh)^8, so at l = 64 a large coefficient damps the wave itself. Solution 2's l = 64 runs used
  damping 5 and 100; I did not re-test them.

## Relations rows (relations.csv not edited)

- R134. valid_for: "solutions 1 to 3; solution 4 at l = 16 and 32". how_well: "solution 2 extrapolates to 3.751 against
  its ring end 3.741 and solution 3 to 3.881 against 3.870 (its l = 64 end on one grid); solution 4 stops at 4.35 (l =
  16) and 4.18 (l = 32), its rings at 3.927".
- R136. valid_for: "solution 1, l = 2 to 128, D 3.463 to 4; solution 4, l = 16 and 32, D 4.1 to 4.4". how_well, add: "on
  solution 4 the formula, written first, gives the ends to 0.005 and the rates within 0.035".
- New row. topic: Waves and light rings. thing_a: damping term of the time-domain program. thing_b: rate of a weak wave.
  relation: "With damping 100 rough light-cone modes lie above a weak wave; 1000 removes them but at l = 64 takes the
  wave itself down." kind: condition. status: numerical evidence. valid_for: solutions 3 and 4. how_well: "l = 64, D
  3.97: +0.007 at damping 1000, +0.074 at 100". source: notes/WAVES_HIGHER.md.

## Proposed findings row

Numerical evidence: on solution 4, new to the test, the ring formula written first (4.353, 4.185) gives where l = 16 and
32 test fields stop growing (4.347-4.364, 4.183-4.190). ring_waves needs damping 1000 there, which at l = 64 damps the
wave itself. With l = 64 (one grid) solution 3's limit in l is 3.881 against its ring end 3.870.

## Proposed issue comment

Solution 4 took no part in earlier work on this. Its forecast from the light rings alone, pushed first, was that test
fields stop growing at D 4.353 (l = 16) and 4.185 (l = 32). They do, at 4.347 to 4.364 and 4.183 to 4.190 over grids and
dampings (numerical evidence). Moving solution 3's distances over misses by 0.13 and 0.08.

Solution 3 gains l = 8 (4.359) and l = 64 (3.978), and its limit in l is then 3.881 against a ring end of 3.870.

The time-domain program needed more damping than before on solution 4 and less at l = 64. The second program confirms
only a growing side.
