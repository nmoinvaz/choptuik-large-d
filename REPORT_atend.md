# #1335 report: waves where the light rings end

## Verdict (*numerical evidence*)

At D_end = 3.46268 every l from 4 to 256 still grows: Re λ = 0.270, 0.341, 0.399, 0.448, 0.485, 0.523, 0.551 for
l = 4, 8, 16, 32, 64, 128, 256 (two resolutions agree to 4.2e-3 at most). The collapse the task states, L^(1/6) × loss
against L^(2/3) ε, **fails** the 5 % bar (worst 86.8 % over all points, 13.9 % for s ≥ 0.05). The equation gives the
exponent 1/5 and the variable L^(4/5) ε; in those, all 24 tested points with s_C ≥ −0.1 lie within 3.9 % of one curve,
and the deep side below the end (D 3.45, l 64, s_C = −0.35) fails at 38.3 %. The largest growing l follows the
forecast end to +1 to +5 % in ε but not ε^(−3/2) with the classical constant (L ε^(3/2) is 0.12 to 0.19, not 0.356).
The wave sits on the stable ring below the end and leaves the ring pair above it. Step 7 (gravity, cone_match.py at
D 3.45) is not done.

## Commits (branch wip/i1335-atend, tip b9c8e4c0c before this report)

    4358599b0 forecast            726a26d9a rate command         74ab68947 table and collapse
    de3d75e4c wave position       b4af8ae3b collapse curve       3bd836009 onsets
    3254e2538 plot script         13cbdb5df tables and pictures  71939ce2e l 256 pair at D 3.475
    6a556f948 notes               f944eb8fd, b9c8e4c0c note fixes
Raw: choptuik-large-d-raw2, folder I1335-atend-dh370 (commits 45b8dbe0, 645223aa).

## Commands, exit codes, decisive lines

| command | exit | decisive line |
|---|---|---|
| `at_ring_end.py collapse --form=A` (all s / s ≥ −0.1 / s ≥ 0.05) | 1 | worst 86.8 / 22.8 / 13.9 % |
| `… --form=B` | 1 | 86.6 / 20.9 / 9.0 % |
| `… --form=C --smin=-0.1` | 0 | worst 3.9 % (s ≥ 0.05: 3.5 %) |
| `… --form=C` (all s) | 1 | 38.3 % (l 64, D 3.45) |
| `… --mutate=exp3` (A, B, C, smin −0.1) | 1, 1, 1 | spread 41.3, 30.9, 24.7 % |
| `… --mutate=dend` (A, B, C, smin −0.1) | 1, 1, 1 | spread 82.1, 82.0, 66.9 % |
| `at_ring_end.py onsets` | 0 | forecast end within 10 % of ε for l ≥ 16, slope within 0.03 |
| `at_ring_end.py onsets --mutate=dend` | 1 | |
| `waves_higher.py own` (six samples) | 0 | field 2.3e-3 at most (bar 3e-3), constant 3.7e-11 |
| `waves_higher.py own --mutate=a1` | 1 | field error 1.8 |
| `plot_at_ring_end.py` / `--check` / `--check --mutate=stale` | 0 / 0 / 1 | three SVGs "is current" |
| `wrap_prose.py --since origin/main` | 0 | 0 of 423 files gained long lines |
| `proof_status_lint.py` | 0 | |
| `check_links.py` | 0 | 3614 links, 0 broken |
| `make_doc_index.py check` | 0 | pass |
| `check_la_sites.py` (solver/proof) | 0 | 3262 sites, all exempt |
| `check_csv_makers.py` | 0 | 1218 tracked CSVs |

The ± in the rate table is the difference of the two finest resolutions (an upper bound on the finer value's error,
which is about 1/30 of it for a fifth-order scheme: assumed from the scheme, not measured). The collapse deviation is
the distance from the median of the other l's curves (a spread over l, not an enclosure).

## Not done

- Step 7: cone_match.py at D 3.45, l 6. Stock settings give NaN (RK4 step 5e-4, centre series beyond x 0.005, cone
  series beyond u 0.2). With them cut, eight guesses did not converge. No gravity rate is quoted.
- D 3.49 and 3.50 rates: no stored rate or state; the 3.5 and 3.475 points for l 8 to 128 are stored rows.
- At D 3.46268 and 3.475 the ring places come from D 3.4575 (no closed rays above the end).
- No `open` of pictures: this machine is not the coordinator's.

## Wrong or unclear in the notes

- The task's premise (exponent 1/6, variable L^(2/3) ε) does not follow from RING_END.md's equation: at D_end the loss
  goes as L^(−1/5) with L^(4/5) ε (notes/RINGS_MERGE_WAVES.md section 7).
- `ring_end_rings.csv` gives x = 0.3418 (stable) and 0.3963 (unstable) at D 3.45; closed rays of fresh samples give
  0.049 and 0.064 at phase 0. Probably a time-origin difference; undocumented.
- Raw folders I1335-ringend-dh170 and I1335-ringsup-dh610 hold no states (the .rts were in I1335-ringstay-dh170).
- cone_match.py is validated only for D ≥ 3.85; the docs do not say so.

## Proposed findings row

*numerical evidence*: at the end of the light rings (D 3.46268) every l to 256 still grows, Re λ 0.27 (l 4) to 0.55
(l 256). L^(1/6) loss vs L^(2/3) ε fails (86.8 %); the oscillator form L^(1/5) loss vs L^(4/5) ε holds to 3.9 % for
s_C ≥ −0.1. Largest growing l follows the forecast to +1 to +5 % in ε, not ε^(−3/2) at l ≤ 256. Gravity at D 3.45 not
solved.

## Proposed issue comment

#1335 done on wip/i1335-atend (notes/RINGS_MERGE_WAVES.md, raw I1335-atend-dh370 in raw2). Rates at D_end for l 4 to 256
(*numerical evidence*): all grow, 0.27 to 0.55. The stated collapse (1/6, L^(2/3) ε) fails the 5 % bar; the exponents of
the cubic oscillator (1/5, L^(4/5) ε) hold to 3.9 % for s_C ≥ −0.1 and fail below it. The largest growing l follows
the forecast end (+1 to +5 % in ε), not ε^(−3/2) with 0.356. The wave leaves the stable ring as D passes the end.
Not done: gravity at D 3.45 (cone_match.py does not converge there), D 3.49 and 3.50.
