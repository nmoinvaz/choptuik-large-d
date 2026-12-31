# Waves with many lobes on solutions 2 and 3 (#1335)

## Verdict (numerical evidence)

On solution 2 the D where a wave of l lobes stops growing comes down toward that solution's own ring end, 3.7412:
4.61, 4.19, 4.00, 3.90, 3.84 for l = 2, 4, 8, 16, 32. By the rule fixed before the runs the limit in l is 3.760, 0.019
above the ring end against a bar of 0.02. Other fits give 3.58 to 3.79, so l <= 32 does not pin the limit. A formula
that uses the rings alone, written down first, gives the ends at l = 8, 16, 32 to 0.007.

Solution 3 has two crossings: l = 16 at 4.156 and l = 32 near 4.045, above its ring end 3.870. That is too few for a
limit, and no second program confirms solution 3.

Nothing found puts growth far above a ring end.

Full account: `notes/WAVES_HIGHER.md` on `wip/i1335-waves2`.

## Commits

Branch `wip/i1335-waves2`, from `origin/main` (`git log --oneline origin/main..HEAD`), oldest first:

a0a6578e3, 59d30e1be (forecast, pushed 16:21 UTC, before any run on solution 2 or 3), 53f50b094, f4fac38b1, 2b75c7523,
8e6acc6f8, 9b612c526, 36dc7d46b, 61c63656b, e638b7319, f27fa5b67, 6e5821813, 4553c49c8, 35445b25f, 190e29956,
9f29e0dc6, 671310d9c, 03496dcae, 92821b21d, 1fc8c4100, 8c1ec31c8, then one commit that adds this file's copy, to be dropped.

## Commands, exit codes, decisive lines

From `solver/newmath` (`waves_higher.py`):

| command | exit | decisive line |
|---|---:|---|
| `road` on solution 1, l = 4, 8 | 0 | differences 1e-6 and 2e-6 from the stored rates |
| `road` on the background shifted by 1% | 1 | l = 4 off by +2.3e-4 +0.26i |
| `road` with the angular term dropped | 1 | l = 4 gives +0.001006 |
| `road` in the rays' frame | 1 | l = 4 gives +0.994, l = 8 +0.863 |
| `compare` / `compare --mutate=a` | 0 / 1 | 5.6e-7 / 9.5e-3 |
| `sample` of solution 2 D 3.53 / `--mutate=a` / `=flat` | 0 / 1 / 1 | slicing check 5.2e-7 / 4.9e-2 / inf |
| `echo` solutions 2 and 3 / `--mutate=delta` | 0 / 1 | stored rows agree to 2.3e-16 / off by 1e-4 |
| `own --diss=0` | 1 | passes D 3.53 and D 4; constant at D 4.34 is 3.4e-4 (bar 1e-4) |
| `own --diss=5` | 1 | solution 3 field off by 0.076 and 0.054 |
| `own --mutate=a1` | 1 | 3.4e-2, 1.2e-2 (bar 3e-3) |
| `second` at solution 2 (D 3.53 l 2, D 3.73 l 4, D 3.93 l 8) | 0 | differences 4e-5, 1e-6, 3e-4 |
| `second --mutate=speed` | 1 | difference 0.16 |
| `second` at solution 3 D 4.1 l 16 | 1 | -1.993+0.572i against +0.179+0.047i |
| `collect`, `ends`, `score` | 0 | the tables |
| `plot_waves_higher.py --check` / `--mutate=drop` / `=move` | 0 / 1 / 1 | 14 dots match |

From the root: `wrap_prose.py --since origin/main` 0, `proof_status_lint.py` 0, `check_links.py` 0,
`make_doc_index.py check` 0, `solver/proof/check_la_sites.py` 0, `check_csv_makers.py` 0.

## What is not done

- Solution 3: no limit in l. The l = 32 crossing rests on the main grid at D 4.1. The end of l = 8 lies beyond D 4.34,
  where the runs do not converge. l = 2 and 4 are not determined. No second program agrees with its rates.
- Solution 2: nothing above l = 32. One side of the l = 2 and l = 32 crossings is not converged.
- The l = 32 run at D 3.856 and the second program at solution 3 D 4.22, l = 4, were stopped at the time limit.
- The damping term's effect on the rates is measured at six points only (largest change 0.0006).
- The forecast's scores are in `forecast.md`.

## What is wrong elsewhere (not fixed)

1. The stored state of solution 2 at D 3.43125 is not a solution. `RT_SHOOT_REVIEW.md` says so (`second_b`), but
   `ring_map.py`, `light_rays_higher_rings.csv` and `ring_map_pairs.csv` still use it. Solved again here:
   Delta 8.853566, constraint 7.6e-7, against the stored 8.933576.
2. `ring_waves.py`'s default inner edge and time step do not carry to solutions 2 and 3.
3. `ring_waves.py own` fails on solution 3 (0.10 at D 4). The damping term moves that one wave.

## The machine

The laptop was in standby from 20:44 to 00:35 UTC and on battery afterwards (82% at 00:52).
At most 6 long runs went at once; short table and check commands ran beside them, so
briefly 7 processes. Peak memory was not measured.

## The raw folder

`C:/Users/nathan/Source/out-waves2` is the folder `I1335-waves2-surface` (26.7 MB, see its README.md). The samples and
the rtshoot build are in `out-waves2-big/` beside it and are not to be pushed.

## Proposed findings row

*Numerical evidence:* on solution 2 the D where test waves of l = 2 to 32 lobes stop growing falls from 4.61 to 3.84,
toward that solution's ring end 3.7412 (fitted limit 3.760; other fits 3.58 to 3.79). On solution 3, l = 16 and 32
stop at 4.156 and 4.045, above its ring end 3.870; no limit, no second program there.

## Proposed issue comment

On solution 2 the growth ends of waves with l = 2, 4, 8, 16, 32 are D 4.61, 4.19, 4.00, 3.90, 3.84. The fitted limit is
3.760, against a ring end of 3.7412. The fit choice moves it between 3.58 and 3.79. Solution 3 gives 4.156 (l = 16) and
4.045 (l = 32) against 3.870, without a limit or a second program. Branch `wip/i1335-waves2`, note
`notes/WAVES_HIGHER.md`.

| scenario | expected |
|---|---|
| solution 2, l to 32 | ends fall toward 3.7412; limit 3.760 by the rule fixed before the runs |
| solution 3, l = 16, 32 | ends fall toward 3.870; no limit |
| solution 2 or 3 at `ring_waves.py`'s default settings | rates not converged |
