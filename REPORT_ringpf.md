# #1335 ringpf: report

Started 2026-12-30 04:01 UTC by the task's clock; this report was written at 07:20 UTC (`date -u`).
Branch `wip/i1335-ringpf`. Note: `proof/RING_END_PROOF.md`. Raw folder: `I1335-ringpf-dh610/` of choptuik-large-d-raw2.

## Verdict

Claims 1, 2, 4 and 5 are done for the **stored field**, as sums in ball arithmetic. Claim 3 is **not** proved: one box
of r = 3·10⁻⁵ is excluded and no cover was attempted. Every statement about "solution 1" is *conditional* on the stored
field being the true one, and the other samplings differ from it by far more than the 4·10⁻¹¹ that claim 4 tolerates.

| claim | status | what is proved |
|---|---|---|
| 1 | *certified* (stored field) | two fixed points of the half-echo map at D 3.45986328125, each unique in its box (r = 2·10⁻¹⁰); stable trace [0.86431807, 0.86433651], unstable [3.2666001, 3.2666476]; both agree with `ring_end_rings.csv` |
| 2 | *certified* (family field: cubic in D through four samples, Newton form), neighborhood *conditional* on the saddle-node theorem | unique solution of (P − z, tr DP − 2) in a box of radius 10⁻⁹; D* in [3.4626556083460, 3.4626556083464]; a in [−19.8301, −19.8282], b in [−40.7461, −40.6300], so a/b > 0: two rings below D*, none above. The explicit neighborhood was not made explicit |
| 3 | **not proved** | no fixed point in the box z = (0.37, −0.9), r = 3·10⁻⁵ at D 3.46689453125. The test does not close at r = 10⁻⁴ (the a-priori box leaves the domain) |
| 4 | *certified* for the stored field's neighbors, *with the derivation unreviewed* | both rings persist and keep their kind for any field within δ = 4·10⁻¹¹ (stable alone: 10⁻¹⁰) in the norm max(\|δa\|, \|δa_x\|, \|δa_xx\|, \|δa_xxx\|, \|δν\|). Sample differences are 10⁻¹⁰ in a alone and 10⁻² in a_xxx: *numerical evidence* that the stored field is not within δ of the other samplings |
| 5 | *certified* (stored field), assumptions named | rotation number [0.17887441, 0.17887587] away from k⁻¹ℤ, k ≤ 4; twist Im d in [−262.744, −261.446]; Re d in [−0.655, 0.655] contains 0. Moser's theorem is *(unverified: not read)* and the conjugacy to an area-preserving map is argued, not coded |

## Commits (origin/main..HEAD)

d9887e176 docs: refresh the folder list of SOFTWARE.md
61e352478 proof: add the float64 orbit result for the twist coefficient
2210818ef proof: write the results of claims 1 to 5 into the note
eaf69afb7 proof: add a float64 orbit check of the twist coefficient
00d9a804a proof: add the T mutation and the area check to the twist test
e5c846b5b proof: add the third-derivative echo and the twist coefficient
81d028e88 proof: fix the a_xxx term of field_derivs and add a_xxxx and a check
3dc455407 proof: use divided differences in the family field of ring_end_cert
f33a2b4cd proof: add the exclusion test and the perturbed echo to ring_end_cert
e8f1f0268 proof: add the family command to ring_end_cert
6b1abf611 proof: add the family field and a three-unknown Newton to ring_end_cert
a697cd2fd proof: add the ring command, planted fields and controls to ring_end_cert
83ffe1453 proof: add jets and the Lohner echo to the ring-end certificate
4bec93f7f proof: state the ring-end claims and their tests

## Commands, exit codes, decisive lines

All from `solver/proof/` with venv-1326n; the full list with arguments is `COMMANDS.md` of the raw folder.

| command | exit | decisive line |
|---|---|---|
| `ring` stable, D 3.45986 (r2, 430 s) | 0 | closes, ρ 1.4·10⁻⁴, trace [0.86431807, 0.86433651] |
| `ring` unstable (r2) | 0 | closes, ρ 4.9·10⁻⁴, trace [3.2666001, 3.2666476] |
| `ring` planted m = −6, m = 3 (r3) | 0 | close and contain the exact ring |
| `ring --mutate=field` (r2) | 1 | K/r 3.2·10⁴, 2.2·10⁵ |
| `ring --mutate=sign` (r2) | 1 | crash: "no enclosure: a priori enclosure left the field's domain". Fires, but as a crash and not as a failed Krawczyk test |
| `dropcheck --lo=12 --hi=36` (r5) | 1 | with remainder overlaps: True; dropped: False |
| `family` order 32 (r7, 472 s) | 0 | closes, ρ 1.1·10⁻³, a/b > 0 |
| `family --mutate=field` (r7) | 1 | K/r 970, 5900, 216 |
| `family` with D off by 2·10⁻⁴ (r7) | 1 | K/r 16, 220, 2·10⁵ |
| `ring --delta` stable 1e-10 / 2e-10 (r7) | 0 / 1 | closes ρ 0.144 / K/r 1.04 |
| `ring --delta` unstable 3e-11, 4e-11 / 5e-11 (r7) | 0, 0 / 1 | closes ρ 0.367, 0.490 / K/r 1.15 |
| `exclude` r = 3·10⁻⁵ at D 3.46689 (r7, 90 s) | 0 | excluded, |K| lower bounds 0.141, 0.983 |
| `exclude` r = 10⁻⁴, 64 and 128 steps (r5, r7) | 1 | no enclosure |
| `exclude` at the stable ring (r6) | 1 | not excluded, ρ = 8.0: the control behaves |
| `twist` stable ring (r7, 137 s) | 0 | Im d [−262.744, −261.446], Re d contains 0 |
| `twist --mutate=T` (r7) | 1 | Re d [44.3, 45.6] excludes 0 |
| `twist --henon=0.9` (r8) | 0 | Im d −0.987119609750, Re d 0 ± 1.3·10⁻⁴⁶; orbit twist −0.98172, −0.97637, −0.96645 |
| `twist --henon=0.9 --mutate=T` (r8) | 0 | Re d 0.0286 (the area test would fire). The exit code is 0 because the Hénon branch does not gate on it |
| `derivs` / `derivs --mutate=derivs` (r8) | 0 / 1 | disagreement 5·10⁻²⁸ / 59 and 12 |
| `ring_end_twist_float.py` (r7), two starts | 0 | Richardson −259.6 and −266.4; certified −262.7 to −261.4: agreement to about 2% |
| `fielddiff` nq240, h24, nq40 (r7) | 0 | norm 1.3·10⁻², 2.6·10⁻³, 2.6·10⁻³ |
| `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check` (after `write`), `check_csv_makers.py`, `check_la_sites.py` | 0 | all pass |

## Forecasts scored (`forecast.md`)

Claim 4: the forecast for δ was 1·10⁻⁷ and the proved joint value is 4·10⁻¹¹, a miss of three orders. The time per pass
(about 100 s) was right. The float twist run had no forecast before launch and its 1 h estimate, written after launch,
was wrong by 2.6 (it took 23 min). The claim 5 plan-note estimate was never scored.

## Not done

- **Claim 3 cover.** One box of area 3.6·10⁻⁹ is excluded. The plan's reduction to N(t, x) ≤ 0 on x'' was not coded or
  checked. The region to cover was not delimited.
- **Claim 2 explicit neighborhood** (the by-hand reduction of the plan's section 3a). The conclusion uses the
  saddle-node theorem (Meyer, Trans. AMS 149 (1970); Kuznetsov), neither read. No δ run for the family.
- **Claim 4:** no independent review of the Grönwall bounds in `lohner_echo` / `pert_consts`; no control against a
  planted perturbation. r was not scanned, so the δ values are lower bounds on what the method can do.
- **Claim 5:** the Birkhoff formula is written from memory (checked only on Hénon); Moser's theorem and the Siegel–Moser
  reference are unread; the size of the invariant discs is not enclosed; no δ run for Im d.
- The 4-process budget was not used for more boxes of claim 3: there was no cover to spend it on.

## Wrong in the notes or the task

- **a_xxx sign bug in `field_derivs`** (found by me, fixed in 81d028e88). The field check had covered a, a_x, a_xx only.
  Claim 1 and the exclusions use K = 1 and were unaffected. The first claim 2 result (b in [−19.96, −19.89]) became
  [−40.75, −40.63]; claim 4 and 5 numbers are from the fixed code.
- The plan said the variational equations came from sympy and that the N(t, x) reduction "is checked symbolically by the
  code". Neither is so; the note now says what the code does.
- Issue #1335 on GitHub is titled "Non-spherical perturbations of solution 1: scalar and vector type, D = 4 up", not the
  ring proof. The task's number may be wrong (F1300 in FINDINGS.md is the ring-end finding).
- `twist --henon --mutate=T` exits 0 although its control fires in the printed Re d. I did not change it.
- A first draft of the note's results sections written from memory contained numbers no file backed (Hénon orbit values,
  a box count, an amplification factor, a book section number). I checked every number against the JSON and logs and
  removed or replaced those I could not trace before committing. The final note has none of the removed ones.

## Proposed findings row

`F13xx | 2026-12-30 | The two closed light rays of solution 1 at D 3.45986 are enclosed in boxes of radius 2·10⁻¹⁰ (traces [0.8643, 0.8643] and [3.2666, 3.2667]) for the stored field, and for the cubic-in-D family field the saddle-node is enclosed at D 3.46265560835 with a/b > 0; the lower ring's twist is Im d in [−262.7, −261.4]. A field within 4·10⁻¹¹ keeps both rings. Other samplings differ by 10⁻¹⁰ in a, so this is conditional on the stored field. | certified (stored field), conditional | low D | #1335`

## Proposed issue comment

Branch wip/i1335-ringpf, tip d9887e176. For the stored field: two rings at D 3.45986 enclosed (stable trace in [0.8643,
0.8643], unstable in [3.2666, 3.2666]); the saddle-node of the cubic-in-D family enclosed at D* in [3.4626556083460,
3.4626556083464] with a and b nonzero and a/b > 0; the stable ring has rotation number in [0.17887441, 0.17887587] and
twist Im d in [−262.7, −261.4], with a float64 orbit check agreeing to 2%. Claim 3 is not proved (one box excluded).
Both rings persist for any field within 4·10⁻¹¹ in the sup norm of a to a_xxx, but the other samplings differ by 10⁻¹⁰
in a and 10⁻² in a_xxx, so nothing here covers the true solution. The explicit saddle-node neighborhood, the claim 4
review and the claim 5 theorem citations are open. A sign error in the a_xxx term was found and fixed along the way; the
note lists it. Controls and commands are in `I1335-ringpf-dh610/`.
