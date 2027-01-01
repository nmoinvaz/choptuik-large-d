# lrev: an independent review of the enclosure of L in the existence proof of solution 2 at D = 4 (#1326)

Started 2027-01-01 19:38 UTC, finished 2027-01-01 20:53 UTC (cap 8 h). Machine dh370-fedora. Branch `wip/i1326-lrev`
from `wip/i1326-lcert` at 61ead14ca. Raw folder `I1326-lrev-dh370` (raw2, b1316d5a). Note:
`notes/SECOND_EXISTENCE_L_review.md`.

## 1. Verdict

1. **No gap with an inequality was found.** The enclosure of L holds as far as two groups go: my program, in ball
   arithmetic and with none of their code, gives L = 7.901×10³ at group 261 (N = 8000 nodes, 80 steps per part; theirs
   7.970×10³) and 3.650×10² at group 135 (N = 4000; theirs 3.659×10²). Every finite value is an upper bound.
   Extrapolated to the continuum (geometric tail of the last two differences, an extrapolation and not an enclosure)
   mine and theirs agree within +0.06% (group 261) and −0.12% (group 135).
2. The power-iteration lower bound is 2.43 (group 261) and 3.39 (group 135), at or below both values, and L is above it
   by 3.3×10³ and 1.1×10². That is the price of a majorant with plus signs. There is no test from below that L is near
   the truth.
3. Steps: larger ellipse *correct, needs a sentence*; Volterra links *correct, needs a sentence*; carried grid
   *correct*; ball *correct by the tube argument, my numerical test is weak*; chain of links *correct*; gluing *needs a
   sentence*; rounding *needs a sentence and an inequality* (*numerical evidence* beyond chain u2). Not recomputed: S,
   ε, c_D, c_conv, b, X₂, δ, and the other 278 groups. The profile of 1/χ is taken as given.
4. The smaller ellipse and one sign are caught by my program (exit 1 each). Their `smallell` control compares the
   claimed ellipse with the needed one; it does not change the flow, so it would not catch a flow that ignores the
   ellipse's growth.

## 2. Commits

| repository | hash | title |
|---|---|---|
| code, `wip/i1326-lrev` | cfad972be | solver/rt: add l_review, an independent arb program for L |
| | 0f5c3f7d5 | solver/rt: l_review adds the exact ellipse step, lower bound and chain test |
| | 4358ceb40 | solver/rt: l_review adds sets and ball checks |
| | f10e0e58e | solver/rt: l_review chain compares each link with the true derivative |
| | 3f213dc78 | solver/rt: l_review adds conv, the extrapolated L of both programs |
| | 83ac36007 | notes: add SECOND_EXISTENCE_L_review, a second enclosure of L |
| | (last) | notes: add REPORT_lrev.md (this report, in a commit of its own) |
| raw2 | 400291d4 | I1326-delay-dh370: add the last delay_core check run (a leftover of my earlier task) |
| raw2 | b1316d5a | I1326-lrev-dh370: logs, controls and forecast of the review of L |

## 3. Commands and exit codes (`ev/controls.txt` in the raw folder, run on 3f213dc78)

| command | exit | decisive line |
|---|---|---|
| `run` group 261, N 500, 10 steps, `--floor 2.43` | 0 | PASS, L 9.0231×10³, r₂/2rec 0.5227 |
| `run --floor 2e4` | 1 | L 9.0231×10³ is below the lower bound 2.0000×10⁴ |
| `run --mutate=smallell` | 1 | the transported ellipse is not inside the set read: 603 points outside, largest excess 1.249×10⁻⁵ |
| `run --mutate=sign`; `--mutate=sign2` | 1; 1 | a Volterra link has a negative source or coefficient |
| `chain`, groups 261 and 135 | 0; 0 | PASS |
| `chain --mutate=sign`; `--mutate=sign2` | 1; 1 | negative Volterra coefficient; the chain lies below the true profile |
| `chain --mutate=drop`, group 261; group 135 | 1; 0 | dĉh below the true derivative (min 0.9867); not caught (min 1.0367) |
| `sets`; `sets --mutate=prof99` | 0; 1 | min stored / float 1.0009; a stored profile is below the float orbit's |
| `ball --amp 1`, `--amp 1e4`; `ball --mutate=coefscale` | 0, 0; 1 | min ratio 2.386, 2.386; 0.0050 |
| `conv`, groups 261 and 135 | 0; 0 | continuum values differ by +0.06% and −0.12% |
| `run` N 1000, 2000, 4000, 8000 at 80 steps, group 261 | 0 | L 8365.7, 8101.0, 7967.8, 7900.8 |
| `run` N 1000, 2000, 4000 at 80 steps, group 135 | 0 | L 373.3, 367.8, 365.0 |
| `lower`, groups 261 and 135 | — | 2.429 and 3.386 (a float value, no pass or fail) |

Lints from the worktree root: `wrap_prose.py --since origin/main` (0 lines over 120 in my files; REPORT_lcert.md of the
lcert branch has 18), `proof_status_lint.py` 0, `check_links.py` 0, `make_doc_index.py write` then `check` 0,
`check_la_sites.py` 0, `check_csv_makers.py` 0. Run times: N = 8000 at group 261, 608 s on one thread.

## 4. Forecast scored

| forecast | outcome |
|---|---|
| a gap in the sets, 0.35 | none found; room 12% of the allowed growth |
| a read at the wrong end, 0.3 | none; the prefactor at the right end is valid (F monotone) |
| rounding a named assumption 0.8 | yes, with an inequality that closes it (worst case 4.9×10⁻¹² against UP − 1 = 10⁻⁹) |
| gluing 0.25 | no gap; a sentence |
| at least one gap with an inequality, 0.55 | none found (wrong) |
| my L at 261 within 20% of 7.970×10³, 0.45 | yes (−0.9% at N = 8000; too low a probability) |
| a lower bound below theirs, 0.97 | yes, by 3.3×10³ (not forecast) |
| N = 500 at 10 steps under 15 min | 10 s |

## 5. What is not done

- S, ε, c_D, c_conv, b, X₂, δ and the D²N and δT parts are not recomputed.
- The other 278 groups are not recomputed; the claim is checked at the largest and at a quiet group.
- The profile of 1/χ (taken as given). The sets test is necessary, not sufficient, and does not record the profile's
  ellipse.
- The `ball` test cannot fail on the tube; the raise rule rests on the argument. The `drop` mutant is missed at group
  135.
- The op count of each link for the rounding inequality (section 6 of the note assumes at most 3 passes).
- My `lower` and `chain` share `cone_core.py`'s equations with the proof's code.
- The effect on L of the smaller ellipse in the flow was not measured (the check stops the run).

## 6. Wrong in the notes

- `SECOND_EXISTENCE_L.md` section 3, A4 calls the ellipse reading *conditional*. The gauge inequality μ(w(ξz′)) ≤ a + (φ
  − a)ξ proves it (note section 3.1 of the review); the only condition is φ ≤ 1, with room 12% of the allowed growth.
- Section 5 of that note: the `smallell` control compares the claimed ellipse with the needed one and leaves the flow
  unchanged.
- The note does not say why the prefactor at the right end of a cell is legal (F monotone), nor that no group contains a
  window boundary (windows end at parts 292, 416, 472, 516, 560).
- The note lists 1 uncaught planted error (dropping 1/χ); mine adds the `drop` at group 135 (dĉh link), which is not
  caught by `chain`.

## 7. Proposed findings row

lrev (L of solution 2 at D 4, #1326): an independent ball-arithmetic program gives L 7.901e3 (group 261, N 8000) and
3.650e2 (group 135, N 4000) against 7.970e3 and 3.659e2; continuum values agree within 0.12%; no gap found. Numerical
evidence: rounding (worst case 4.9e-12 vs 1e-9), ellipse room 12%. L is 3e3 times a lower bound. S, 1/chi, other groups
not recomputed.

## 8. Proposed issue comment

lrev on #1326 (branch wip/i1326-lrev, raw I1326-lrev-dh370). An independent ball-arithmetic program (no code of l_cert)
gives L = 7.901×10³ for group 261 (N 8000, 80 steps; the note: 7.970×10³) and 3.650×10² for group 135 (note: 3.659×10²);
each finite value is an upper bound, and the continuum values agree within 0.06% and 0.12%. Larger ellipse, Volterra
links, carried grid, ball and gluing are correct, with three sentences missing from the note (the read-point inequality,
monotonicity of the Volterra prefactor, no group across a window boundary). Rounding is a named assumption; a worst-case
inequality closes it (4.9×10⁻¹² against 10⁻⁹) but is not in the note. Planted errors (smaller ellipse, one sign) exit 1.
Not recomputed: S, ε, the constants, the other 278 groups and the 1/χ profile. L is 3.3×10³ times a power-iteration
lower bound.

## 9. relations.csv

- Proposed row: Structure of the problem, "L of the derivative of the flow map on the ball, solution 2 at D 4", "output
  ellipse E_η_m", "Reproduced by an independent ball-arithmetic program at groups 261 and 135 (7.901e3 at N 8000,
  3.650e2 at N 4000; continuum values agree within 0.12%); no gap found; 1/chi and S not recomputed.", condition,
  certified (two groups, conditional), "solution 2, D 4", "lower bound 2.43 (261) and 3.39 (135)",
  notes/SECOND_EXISTENCE_L_review.md.
- No existing row edited.

## 10. Follow-up (2027-01-01, after the note and l_cert.py reached main)

Branch rebased on origin/main 06cbb8c95; hashes in section 2 are those before the rebase.

- The three sentences (read point, monotone Volterra prefactor, windows end at even parts) and the rounding inequality
  are in `SECOND_EXISTENCE_L.md` (8009603dd), each with one line of reason. The rounding bullet has 8 passes, not 3: UP
  is applied once to the output of B̄, so 8 n u = 1.3×10⁻¹¹ ≤ 10⁻⁹. It omits the Volterra gain, so it is not a proof.
  `l_review.py round` measures their B̄ and `chain` against longdouble: 1.27×10⁻¹³ (261), 1.31×10⁻¹³ (260), 1.32×10⁻¹³
  (146); float32 inputs give 4.9×10⁻⁵ and exit 1. *Numerical evidence*.
- Two more groups recomputed, forecast first: **260** (second largest) and **146** (smallest L of the window that starts
  at part 292).

| group | mine (N, 80 steps) | theirs (80) | continuum, mine over theirs − 1 | lower bound | chain, seeds 1 and 2 |
|---|---|---|---|---|---|
| 260 | 7870.6 (8000) | 7940.0 | +0.05% | 2.393 | PASS, PASS |
| 146 | 403.1 (4000) | 404.0 | −0.13% | 3.012 | PASS, PASS |

- `run --mutate=smallell`, `sign`, `sign2` exit 1 at both groups. Forecast 2 is scored in the note (section 8).
- The claim now stands on four groups; the other 276 are not recomputed.
