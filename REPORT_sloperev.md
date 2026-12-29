# sloperev: independent review of proof/FRONT_SLOPE.md

## Verdict

The formula a1 = -psi.R0/psi.b, the values for solutions 1 to 3, Theorem 1 and the point symmetries stand. Solution 1
needs no unproved hypothesis. No finding changes a1, Theorem 1 for solution 1, or gamma = 1/2 - a1/(4n) + O(1/n^2).

To change before the note is relied on:
- "the zeros of 1 - K are the physical modes" is proved for solution 1 only; the note says "same" for 2 and 3.
- The enclosure is rounded inward: it is [2.5432, 3.5217], not [2.5433, 3.5216].
- Lemma 5 has a sign slip, and "not a relabeling" does not give a physical mode.
- The inputs of the note's commands are in neither raw-data repository.

17 findings with replacement text: `proof/FRONT_SLOPE_review.md`. The note was not edited.

## Commits (branch wip/i1326-sloperev)

| commit | title |
|---|---|
| 523824062 | front_slope review: an independent time-domain residual and a1 check (earlier agent) |
| a013bc257 | front_slope review: symmetry check, scaled-r1 certificate wrapper, a1 fit (earlier agent) |
| 8bb380bd5 | front_slope review: table the independent a1 of solutions 1 to 3 |
| 70668abe2 | front_slope review: check the weight bounds of Lemma 3 |
| 455eec8fa | front_slope review: check the sizes quoted in section 1.4 |
| 8894b82a8 | proof: review FRONT_SLOPE.md, the first slope of the growth rate |
| a7f7a8646 | notes: regenerate the software index |
| 550cb18c7 | proof: name the raw-data folder of the front slope review |

Raw output: choptuik-large-d-raw2, folder `I1326-sloperev-mm5/`, commit 78da623.

## Commands

In `solver/newmath/review/front_slope/`. STATE and CENTER are in the raw folder's `in/`.

| command | exit | decisive line |
|---|---|---|
| `indep_a1.py n1.txt OUT --e=1e-4`, `--e=5e-5` | 0 | a1 adjoint 3.03245217 |
| `indep_a1.py n2.txt OUT --e=1e-4,5e-5` | 0 | a1 -0.47266312 |
| `indep_a1.py n3.txt OUT --e=` | 0 | a1 -3.66311590 |
| `indep_a1.py n1.txt OUT --e= --mutate=noX1` | 0 | a1 -21.22, as a control should differ |
| `indep_fit.py indep_fit.csv --target=... --sol=...` | 0; `--mutate=shift` 1 | the three values meet their targets |
| `lemma3_norms.py` | 0; `--mutate=noI` 1 | PASS; FAIL |
| `note_numbers.py n1.txt` | 0; `--mutate=nok` 1 | ratio 6.90e-10, \|psi v\|/\|v\| 1.63e-11 |
| `sym_check.py` | 0; `--mutate=weight`, `eq`, `extra` 1 | PASS (0 failed) |
| `front_slope_cert.py` stored run | 0 | a1 3.032452167583 +- 0.4892, theta 0.622 |
| `cert_scaled.py 1 run CENTER --J=48 --M=41 --x=4/5 --k=2` | 0 | +- 0.8275 |
| the same, factor 40 | 1 | 5.9888 +- 21.16, a1 > 0 not certified |
| the same, factor -40 | 1 | -0.0755 +- 20.73, a1 > 0 not certified |
| `front_slope.py symbolic` (cited by the note) | 1 | no such command |

The +- of the certificate rows are its enclosure half-widths.

From the root, on 550cb18c7: `wrap_prose.py --since origin/main` 0, `proof_status_lint.py` 0, `check_links.py` 0,
`check_csv_makers.py` 0, `make_doc_index.py write` 0 and `check` 0, `solver/proof/check_la_sites.py` 0.

## Not done

- Solutions 4 to 7: no states, so section 1.6's statements about them are unchecked.
- The certificate of the center was not rerun (its log closes within 2.1e-15, inside the 2.2e-15 used).
- `fixedpoint.py` was not reviewed line by line. Kato and Olver stay unverified.
- The two omissions of finding 12 were estimated by hand, not computed.
- The earlier agent's two 400 MB scratch matrices were not uploaded.

## Wrong in the notes

See findings 1 to 6: an overclaim for solutions 2 and 3, a command that does not exist, a ratio quoted as |psi v|/|v|,
inward rounding, a sign, and a sentence on physical modes with a counterexample (d/dphi).

## Proposed findings row

Reviewed: FRONT_SLOPE's a1 formula, a1 of solutions 1-3 (independent discretization) and Theorem 1 stand; solution 1
needs no unproved hypothesis. Enclosure rounded outward is [2.5432, 3.5217]. For solutions 2, 3 "zeros of 1-K are the
physical modes" is proved only for modes analytic on a disc. Review: proof/FRONT_SLOPE_review.md (numerical check;
proof read).

## Proposed issue comment

Independent review of proof/FRONT_SLOPE.md is on `wip/i1326-sloperev` (`proof/FRONT_SLOPE_review.md`).

The formula for a1, its values for solutions 1 to 3 (checked with a separate discretization) and Theorem 1 stand, so
gamma = 1/2 - a1/(4n) + O(1/n^2) for solution 1 is unchanged. The enclosure should read [2.5432, 3.5217]. For
solutions 2 and 3 the physical-mode statement covers only modes analytic on a disc. The raw folders the note cites
still need to be pushed.
