# REPORT: arms (#1326), the two parts of the misfit apart, by one tangent

Written 2027-01-02 03:35 UTC on dh370-fedora. Branch `wip/i1326-arms`, tip before this file fc4b067e5.

## Verdict

One tangent run of the recursion at a stored solution reads the tail factor τ and the source 𝒦 apart. It was read at
eleven solutions (8, 12, 16, 20, 28, 36, 45, 50, 60, 75, 100), and at every one two or more readings (another J, another
M) agree within 0.03 in ln and 0.01 in turns (*numerical evidence*). The tail factor has a flat minimum at 20 to 28
(ln|τ| = −4.14 at S/S₀ = 0) and rises to −2.39 at 100, which is the part that turns a_k back. The source grows without a
bend (ln|𝒦| 3.34 at 8, 5.81 at 100) and is a function of ω alone.

One check fails and stays failing: the tangent value of ln|τ| less the stored tail solves at 8, 12 and 16 is +0.038,
+0.055 and +0.049 (limit 0.03, `arms_apart.py flat` exits 1). The stored solves' two-row line can miss that much
(`plainline`), so neither method is shown wrong. Solution 150 is not solved by me: it does not fit the limits (below).

## Commits (22, oldest first, all pushed to `wip/i1326-arms`)

```
5eb1519f7 ladder: add a tangent command for the held problem
041cfe8df arms_apart: read the misfit parts from one tangent of the held problem
591645b09 arms_apart: add zero, law and reach; read 8 to 36 at the stored J
9fed0ea65 arms_apart: add kfit, ln|K| at S/S0 = 0 against ell, ln omega and omega
872095ad2 arms_apart: add agree, a planted-source check state option and digits log
9d2a8fb8a arms_apart: add the zero table and a three-panel figure with --check
38d1211c3 arms_apart: add shift, the tangent-minus-apart angle against five variables
9616027d5 ARMS_APART: write the note, add rate, and date the stored tau values
13c3cb748 arms_apart: fit ln K in omega alone in kfit, update the note
86e297ce0 arms_apart: add amode and --law=A, taking readings to zero by the mode factor
a5d203ef1 arms_apart: take the stored solves to zero by A, add solution 100, redraw
5a26824f4 arms_apart: add the omega terms of K and tau to the slow terms
9e7fe3e8a arms_apart: add the second J at 36 and an again check
9b79cebc0 arms_apart: add wcompare and the slope-term table it reads
0566c7b21 notes: rewrite ARMS_APART in the A law with the terms in omega
bcca659c1 arms_apart: add the second J at 50 and a J 422 reading at 45
5c53fe35d arms_apart: add the second J at 75
5c53fe35d arms_apart: add the second J at 75
7f9ff6e99 arms_apart: add the second J at 12 and 20
18eb9758c arms_apart: add the second J at 28
c8257526d arms_apart: add the J 402 reading at 45
e5f8c7838 arms_apart: add the first reading at 60
15b7d3bbe arms_apart: add the second J at 60
fc4b067e5 arms_apart: add 45 and 60, second readings at 12 to 100, refit
```

(The last commit of this task adds this file as `REPORT_arms.md`.) Raw output:
`choptuik-large-d-raw2/I1326-arms-dh370` (commit ab15fdbc and one after it).

## Commands, exit codes and the decisive line

All from `solver/inner_conv` of the worktree, venv `/home/nathan/Source/venv-exb/bin/python`.

| command | exit | decisive line |
|---|---|---|
| `arms_apart.py again N` for N = 8, 12, 16, 20, 28, 36, 45, 50, 60, 75, 100 | 0 each | ranges in ln 0.0118, 0.0018, 0.0183, 0.0156, 0.0182, 0.0048, 0.0070, 0.0027, 0.0004, 0.0009, 0.0075; in turns at most 0.0067 |
| `arms_apart.py again 36 --mutate=noA` | 1 | range 0.0805 in ln (A left out) |
| `arms_apart.py check --state=n8.txt` | 0 | planted τ recovered, error 0 |
| `check ... --mutate=backward` / `power` / `swing` / `wsign` | 1 each | errors 1.204, 6.099, 0.928, 0.071 in ln\|τ\| |
| `arms_apart.py flat` | 1 | fails at 8 (+0.0384), 12 (+0.0547), 16 (+0.0487); passes at 20, 28; part 1 ranges 0.0118 and 0.0183 ok |
| `arms_apart.py flat --mutate=noA` / `--mutate=halfA` | 1 each | part 1 fails |
| `arms_apart.py wcompare` | 0 | 100 forecast from 8..75 misses by +0.0004 and −0.0043 with terms in ω, −0.0154 and −0.0142 without |
| `arms_apart.py kfit --law=A` | 0 | ln\|𝒦\| = 1.5 ln ω + 2.3229 − 9.485/ω (rms 0.0064); 2 ln ω + 0.4342 − 21.279/ω² (rms 0.0081) |
| `arms_apart.py rate` | 0 | −0.0423 turns of τ per unit ω over 8..100, one turn per 23.6; local rate −0.0644 to −0.0202 |
| `plot_arms_apart.py --check` | 0 | 11 solutions, the stored picture is the same |
| `plot_arms_apart.py --mutate=drop` | 1 | the stored picture differs |
| `wrap_prose.py --since origin/main` | 0 | 0 of 493 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | |
| `check_links.py` | 0 | 5058 links, 0 broken |
| `make_doc_index.py write`, then `check` | 0 | check: pass |
| `solver/proof/check_la_sites.py` | 0 | 0 left, 0 stale exemptions |
| `check_csv_makers.py` | 0 | 1604 tracked CSVs |

The ω-term passes (`r10/redo_final.sh 1` and `2`) ran over every stored log: pass 2 moves ln|τ| at S/S₀ = 0 by at most
1×10⁻⁴ (at 8).

## Forecasts and scores (forecast.md)

Every forecast was written before its run, scored after. Hits: 36 (second reading), 45 (−3.8620 against −3.868 and
−3.863, turns −0.2510 against −0.250), 50, 60 (−3.5073 against −3.515 and −3.510, turns −0.3058 against −0.305), 75, 100
(−2.3923 against −2.376 the other agent's; read −2.393 with A). Misses: the run times of the first rounds (most ran
faster than forecast: 12 in 1:10 against ~6 min, 20 in 2:49 against ~10, 28 in 5:09 against ~15, 100 second reading 1:34
against ~2:30, 50 in 17:45 against 12); my square-root forecast of 100 (−3.3 ± 0.5, read −2.657). The forecasts of 45
and 60 are interpolations between solutions already read, from forms fitted to them.

## Not done

- Solution 150 at D = ∞ from the state of 125 (asked at 02:25 UTC). Estimate before starting: J about 1300, M 113 to
  121, 7 words; about 10 to 12 GB and 66 to 77 ks (18 to 21 h) on 4 threads of the M5 Pro that solved 110 and 125
  (35,100 s and 6.8 GB; 42,200 s and 8.4 GB). That is over both limits, and the estimate for 137 (15 to 16 h) also.
  Solution 150 went to the Mac mini. I started neither.
- The angle of 𝒦 (tangent −0.229 to −0.209 turns, direct source rows −0.251 to −0.258) waits for a wide range of l.
- Which of the tangent and the stored solves is right at 8, 12 and 16. Both miss by what the method can.
- The square root of S/S₀, the power of ω in 𝒦 and the angle of 𝒦 are not derived by me (others' work).
- The quoted fits are closed-form least squares in `arms_apart.line`, not `la.lstsq` (the tangent's venv has no
  multidouble). `check_la_sites.py` still passes. Error bars are estimator ranges over two or three readings or two
  solutions (about 0.02 on a value taken to S/S₀ = 0), not enclosures.

## Anything wrong in the notes

- notes/LADDER_LAW.md: my paragraph on the tangent against the stored solves now carries the A-law numbers (stored
  −3.72, −4.00, −4.13, −4.15, −4.15; tangent −3.69, −3.95, −4.08, −4.14, −4.14) and says the difference is undecided.
  Fixed in 0566c7b21.
- A relation |𝒦| = 0.0296 (ω/S₀)² was refuted by another agent (𝒦 is a function of ω alone). I searched my worktree's
  notes and found it nowhere, so nothing to correct there.
- The expert scripts that the first brief pointed to hard-code paths that do not exist here. I did not use them.
- The α² scan I was first given was reassigned to another machine after a pilot; no number of it is in my note.
- `relations.csv` is not edited (below).

## Proposed findings row (one line, 400 characters or fewer)

2027-01-02 arms: one tangent of the recursion reads tail τ and source 𝒦 apart at solutions 8 to 100 at D = ∞ (eleven,
two readings agree at each). τ has a flat minimum at 20 to 28 and rises; 𝒦 is a function of ω alone. Tangent and stored
solves differ by +0.04 to +0.055 in ln at 8, 12, 16 (undecided). *Numerical evidence.*

## Proposed issue comment

> arms (#1326), branch `wip/i1326-arms` (notes/ARMS_APART.md, data/ladder_arms_zero.csv, data/ladder_arms_apart.svg).
> One tangent of the recursion at a stored solution reads the tail factor τ and the source 𝒦 apart. Eleven solutions, 8
> to 100 at D = ∞, each with two or more readings that agree within 0.03 in ln and 0.01 in turns. *Numerical evidence.*
>
> | quantity | result |
> |---|---|
> | ln\|τ\| at S/S₀ = 0 | −3.69 (8), −4.14 (20 to 28), −3.86 (45), −3.51 (60), −2.39 (100): flat minimum, then rising |
> | ln\|𝒦\| at S/S₀ = 0 | 3.34 (8) to 5.81 (100), no bend; 1.5 ln ω + 2.3229 − 9.485/ω, rms 0.0064 |
> | angle of τ | one turn per 23.6 in ω over 8 to 100; the local rate falls from −0.0644 to −0.0202 per unit ω |
> | angle of 𝒦 | −0.2295 (8) drifting to −0.2091 (100): not −1/4 |
> | tangent less stored solves | +0.038, +0.055, +0.049 at 8, 12, 16 (limit 0.03, exit 1); +0.001 and +0.011 at 20, 28; undecided |
>
> The ± is an estimator range over two or three readings (about 0.02 after taking to S/S₀ = 0), not an enclosure.
> Solution 150 is not solved on this machine.

## relations.csv

I did not edit it.

- **Sharpened, R169** (wave the center sends to the light cone, open): size and phase of the two parts are now known at
  eleven solutions, 8 to 100, at D = ∞. New wording: "... known only at its ends. At D = ∞ the source's size is ln|𝒦| =
  1.5 ln ω + 2.3229 − 9.485/ω (rms 0.0064, solutions 8 to 100) and the tail factor's angle turns one turn per 23.6 in ω
  (F-number of this task)."
- **Sharpened, R258** (size of the source at the zigzag, *numerical evidence*): the inner problem does not fix the
  size, but the source's size read at the solutions is now a number: ln|𝒦| 3.345 at 8 to 5.809 at 100, and a function
  of ω alone. Append to how_well: "read by tangent at eleven solutions, 8 to 100".
- **Not contradicted, R256** (misfit: a resting part, a part that turns once, a smaller part that turns back): my
  backward part is 0.30 of the forward part at 75. It is not the same ratio as the row's, and I did not compare them.
- **Not affected, R014.**
- **Refuted** (no id that I could find): |𝒦| = 0.0296 (ω/S₀)². It was refuted by another agent's correction (K = K(ω)).
- **New rows, no id:**
  1. Tail factor τ against solution number at D = ∞: ln|τ| at S/S₀ = 0 has a flat minimum −4.14 at solutions 20 to 28
     and rises to −2.39 at 100. kind law, *numerical evidence*, solutions 8 to 100, ± about 0.02 (estimator range).
  2. Angle of the source 𝒦 at D = ∞: −0.2295 turns at 8 drifting to −0.2091 at 100, flattening from 75; the ideal
     −1/4 is not reached. kind order, *numerical evidence*; open: direct source rows give −0.251 to −0.258 at other l.
  3. Angle of τ against ω: −0.0423 turns per unit ω over 8 to 100, local rate from −0.0644 to −0.0202; a single term at
     the first-order rate −0.0459 does not give it. kind order, *conjecture* (a sum of terms).
  4. Tangent against stored solves: +0.038, +0.055, +0.049 at 8, 12, 16. kind order, status open.
