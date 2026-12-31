# #1335: the l = 2 mode of solution 1 from infinite D to its onset

## Verdict

**Not derived.** The series in 1/(D - 2) follows the pair from infinite D to D 12 within 3e-3 and to D 8 within 1.5e-2,
has no zero, and gives a mean of -0.48 +- 0.08 at D 4 (+- is the middle half over ways of summing, not a bound) where
the solved mean is -0.02. Its nearest singular points are at |e| = 0.027; the onset is at e = 0.51.
The line itself is solved and joined from D 34 to 3.45, and is the series' above that. Numerical evidence.

## Bars

| bar | result |
|---|---|
| where the pair meets, and the second rate at D = infinity | D 32.382; rate -1, first slope 0, then +368.6 e^2 |
| table from D 10,000 to 3.4 | met to 3.45; D 3.4 is no result (settings differ by 0.3) |
| two programs agree to 1e-6 at D 8, 12, 20, 40 | met at 12 and 20; not at 8 (3.1e-5) and 40 (1.7e-3, grid unconverged) |
| every join above 0.99 | met: 55 of 55 steps, five of them by the two partners' span |
| planted pair before the series | met; its moved coefficient is seen |
| onset within 0.01 of 3.9733 | not met: the sum has no zero |
| summed pair within its estimate at D 10, 6, 5 | not met at D 10 and 5 (mean and square); D 6 mean only compared |

Controls: another solution's a1 misses (exit 1); a metric coupling term dropped breaks the series (exit 1); a moved
coefficient of the planted pair is seen (exit 1).

## Commits (wip/i1335-l2line)

- `537628cc3` newmath: shoot the l = 2 pair of solution 1 state by state
- `012080f58` newmath: find the l = 2 rate as a zero of det M
- `3477e12a0` newmath: divide det M's exponential factor out of the l = 2 root search
- `86d9ab07f` newmath: solve the l = 2 rates as a series in 1/(D - 2)
- `da566461a` newmath: sum the l = 2 pair and tabulate its line
- `778d258d9` newmath: add the l = 2 line's figure, slope control and spectrum
- `7cc1b052a` newmath: predict the split inside the l = 2 pair's lock at D 6
- `465cfed67` newmath: join the l = 2 line's points by their eigenvectors
- `4a4f146eb` newmath: make the eigenvector join's control able to fail
- `2d50e25c4` newmath: swap the fields on the whole side in the join's control
- `03aaa460f` newmath: plant a known pair in the l = 2 series and sums
- `b401a1977` newmath: tighten the translation bar so its control fails
- `7054a48a9` newmath: tabulate and plot the l = 2 line from D 10,000 to 3.45
- `5c29a6a3d` newmath: extend the lock check to D 33 and 34
- `9957c3f02` newmath: print where the pair meets from the summed square
- `26e504648` newmath: draw the mean's legend line dashed
- `76a529b94` newmath: write up the l = 2 line and why the onset is not derived
- `15f34fd81` newmath: all steps of the l = 2 line are joined
- `9a6d1d004` newmath: index the l = 2 line's note
- `513e70b4c` newmath: take D 8 at 14 harmonics into the l = 2 line's table
- `58cf3259c` newmath: refresh the folder list
- `c190e4440` newmath: cite the slope used by the l = 2 line's control
- `9bc7387b0` newmath: fix the link to solution 2's slope

Raw: choptuik-large-d-raw2, I1335-l2line-mm5/.

## Commands, exit codes, decisive lines

Run in `solver/newmath` with venv-1326k; the arguments are in notes/L2_LINE.md section 5.

| command | exit | decisive line |
|---|---|---|
| l2_line.py planted | 0 | coefficients 3.8e-14 (bar 1e-10), sums 1.0e-09 (bar 1e-3) |
| planted --mutate=order2 | 1 | the planted pair is missed |
| series --l=1 (translation) | 0 | largest error, order k over 30^k: 1.2e-09 |
| series --l=1 --mutate=order2 | 1 | 1.6e-07; the translation is missed |
| series J32 M13 K8 --mutate=coupling | 1 | no physical real rate near 0.0 |
| series K30, J40 M15 and J56 M21 | 0 | agree to 1.5e-4 |
| sum | 0 | they meet at D 32.38207 +- 4.4e-06 |
| overlap | 0 | 55 steps from D 34.0521 to 3.45; not joined: none |
| overlap --mutate=fields | 1 | 55 step(s) not joined |
| lock | 0 | D 6: 0.04973 against 0.04943 (-0.6%) |
| lock --mutate=multiple | 1 | the fit misses the split inside the lock |
| table | 1 | 2 grid point(s) miss; 8 summed point(s) off the shooting row by more than the estimate |
| table --a1=-0.47 | 1 | slope -3.03250; -a1 = 0.47000 MISS |
| plot --check | 0 | l2_line.svg is current |
| shoot --mutate=coupling, D 12 | 1 | -1.315+0.123i, VOID (dip 1.4, change 8.1e-3) |

From the root: wrap_prose.py --since origin/main 0; proof_status_lint.py 0; check_links.py 0 (3661 links);
make_doc_index.py check 0 (after write); check_csv_makers.py 0; solver/proof/check_la_sites.py 0.

## On the lock suggestion

The mean and square do pass smoothly through a lock edge: the split inside is predicted at D 6 to -0.6 % with six
points, +17 % with four. They do not give one series without singular points. The series' pair is a rate and its
conjugate, so its square is about multiple 0; near D 6 the rate meets its conjugate shifted by 2i omega, and that
square has a branch point at each edge (e near 0.246 and 0.256). Mean and square join the line across a lock, but no
single multiple serves both D 32 and D 6. Far outside the radius that limits the series now.

## Found on the way

- A second l = 2 pair, at the multiple i omega, is less damped than the followed line at D 19 to 60 (at D 40: -0.096
  against -0.222). It also starts at 0 and -1 at D = infinity. So "the mode that crosses at 3.973 is the slowest one
  from infinite D" is false there.
- Stored, unreviewed inputs: gap1060's D 60 file at N 26 is not converged; cone_match.py as stored (h 4e-3) is about
  5e-3 off at D 12.
- Nothing wrong found in the notes of main.
- `make_doc_index.py` gives another folder line under macOS's python3 (3.9) than under 3.14: it cannot parse
  `solver/proof/review_354/compare.py` there and takes the next script's docstring.
- origin/main has moved: SOFTWARE.md's folder list conflicts on merge. Run `make_doc_index.py write` after resolving.

## Not done

- D 8 and D 40 miss the two-program bar; D 6 has no second program; D 3.4 has no result.
- The lock test uses shooting points only.
- The series beyond order 30, or another summing (a map built on the singular pair), was not tried.

## Incident

Peak memory reached about 18.7 GB, over the 10 GB limit, when a planted series run and a queue of shooting runs of mine
overlapped. Both were stopped. No other process was touched.

## Recommended tasks

1. Sum the series with a map that removes the pair of singular points at e = 0.0076 +- 0.026 i, after saying what they
   are (planted test with a known pair of that kind first).
2. Follow the less damped i omega pair down to the D where it meets or passes this line.

## Proposed findings row

Numerical evidence (#1335): solution 1's l=2 pair runs from infinite D (rates 0, -1; first slope -3.032) down to its onset at D 3.973, but its series in 1/(D-2) does not give the onset: singular points at |e| 0.027 stop it, the sum holds to 3e-3 at D 12 and 1.5e-2 at D 8 and has no zero. At D 19 to 60 another l=2 pair is less damped.

## Proposed issue comment

The onset of l = 2 growth at D 3.973 is **not** derived from infinite D.

![The l = 2 mode of solution 1 against D](https://github.com/nmoinvaz/choptuik-large-d/blob/9bc7387b0/solver/newmath/l2_line.svg?raw=true)

- The pair starts at rates 0 and -1 at D = infinity, meets at D 32.382, and is one joined line down to D 3.45.
- Its series in 1/(D - 2) holds to 3e-3 at D 12 and 1.5e-2 at D 8, and has no zero. Singular points at |e| = 0.027
  stop it; the onset is at e = 0.51.
- At D 19 to 60 another l = 2 pair is less damped than this one.

Details: notes/L2_LINE.md. Numerical evidence.
