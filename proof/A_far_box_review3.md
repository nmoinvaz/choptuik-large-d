# Third independent review: the code of the proof on D 100 to 175, before its long run (#89)

Reviewed: commit 1510c3c2f, [A_far_box.md](A_far_box.md) sections 4 and 5, [A_far_box_review.md](A_far_box_review.md),
[A_far_box_ends.md](A_far_box_ends.md) and its review, and the programs of `git diff 7eff4a963..HEAD -- solver/inner_conv/`.
Checks: [far_box_review3.py](../solver/inner_conv/far_box_review3.py) (`margins`, `sens` and `tau` import no far_box file;
`check` plants faults in the author's programs; 25 `--mutate=` controls, each exits 1). Nothing of the author's was changed.

## Verdict

**The run may start after the changes of section 7, and only if the gate below passes.** As the code stands it must not.

1. The closing's R is too small. BoxR takes the centre's tail from a fitted model (tau 3e-21), but the polynomial that
   `bar_vectors` and `mkcheb` build misses the refined nodes by 1.3e-14 (50 times R_NODE), because its coefficients are
   float64 sums. With exact coefficients it still misses by the nodes' own rounding, 2.4e-16. The author's margins 3.596
   and 1.885 become 0.039 and 0.020, or 1.39 and 0.73 with exact coefficients. Counterexample: `check`, FINDING T.
2. The nodes' constants are not what the closing uses; the closing recomputes a, b_N, c, d_N in float64 and adds the
   D 100 loss terms of node 8, which lack the FFT rounding bound the nodes add (FINDING L). bQ is not compared at all,
   and its default `--M2q=160` is 32% below the node's own certified bQ (FINDING B).
3. The merge and the record let 19 of 28 planted faults through (section 4).
4. Gate before launch, minutes of work: run `far_box_review3.py tau --dir=DIR` on the 41 refined centre files. If the
   margin with the measured tau (printed) is below about 2, the centres must be stored in double-double before the nodes
   and defects are run, because both read those files. If it is above, the changes of section 7 suffice.

## 1. The statement, and the chain

*Statement* (from Lemma 2 of A_all.md, written before reading 5.1). For every e in [1/173, 1/98], with x̄(e) (Kc terms)
and X′(e) (K terms) fixed polynomials, one λ and one r: R ≥ \|X′(e)F(x̄(e); e)\|\_*, Z ≥ \|1 − X′F′(x̄)\|\_* and
C ≥ \|X′F″(x)(h, k)\|\_*/(\|h\|\_*\|k\|\_*) on \|x − x̄\|\_* ≤ r, with \|x\|\_* = max(\|x_B\|, λ‖x_F‖_w). Then Z < 1 and
2CR < (1 − Z)² give one zero of F(·; e) in the ball of r = 2R/(1 − Z). *Right* (`check_lemma2`: 20000 cases; G² against
brute force 8e-13). Z = max(a + b/λ, λc + d) and C = max(a†, λ) K Z̃₂ G² follow from the column groups (checked by hand).

| quantity | where it is computed | centre, e, inverse | rounding | nodes to every e | verdict |
|---|---|---|---|---|---|
| a, b_N | node job (certified), closing (float) | job: x_i, X_i own; closing: x̄(e_i), X′_K(e_i), section M+8 | job: balls; closing: float + 4.06e-10 a† | sup step, H_g | closing **wrong**: loss short 1.25 to 1.47 x |
| a† | closing, float 2-norm | X′_K(e_i) | float | 1/cos(π(K−1)/2N), no tail | right |
| c, d_N | node job; closing float + carried | x_i; x̄(e_i) | job: balls; closing: float + 4e-10, 0.010252 | sup step | c short 3 x (1e-9, harmless); d_N right |
| b_Q | closing: a†√2 min Op e^(−σk), `--M2q` | x̄(e_i) | float | sup step | **wrong default**, not compared |
| D2 | `--d2=` on the command line | corner of section 3 | none | none | **not shown** |
| d_H, K Z̃₂ | closing, float formulas | x̄(e_i) | float | sup step | not shown (d_H: elasticity −11.5) |
| G² | closing | none | arb | none | right |
| R_NODE, R_REST | `far_box_defect.py`, 200-bit balls | x_i, X″ own, any X′ with a ≤ 0.02 | balls | R0 + (1 + Z + Cτ)τ, sup step | defect right, **τ wrong** |
| H_g (B = Bg M on ρ) | hypothesis | none | none | none | not shown; false for kc ≥ 15 (FINDING H) |
| Z, C, R, margin | `test_at`, `BoxR`, arb 200 bits | all above | inputs rounded up, float inputs | none | arithmetic right |

The certified node constants reach the proof only through the guard of `far_box_record.make` (closing ≥ nodes' largest).
That guard cannot see the loss shortfall: the sup factor 1.15 on the float values hides it. It does not look at b_Q, d_H,
d2 or K Z̃₂ at all.

## 2. The defect (far_box_defect.py, far_weighted_defect.bound, 5.15)

Derivation. X′ = (1 − E)A⁻¹ with \|E\| ≤ a₁ gives \|X′v\| ≤ (1 + a₁)\|A⁻¹v\|; the program's own X″ has \|E″\| ≤ a_s, so
\|A⁻¹v\| ≤ \|X″v\|/(1 − a_s). `block` = (1 + a₁)/(1 − a_s) (value + rounding + remainder). *Right*: 300 random cases
(largest ratio 0.995); on the real logs block/value is 1.02320 (node 40) and 1.02999 (node 20) against 1.02318 and 1.02999.

- The node's own inverse does not meet a ≤ 0.02 (certified a is 0.0523 at node 0), and nor does the closing's X′ at the D 100
  end. This does not matter: BoxR forms (1 + a)·R_NODE with the closing's own a, which is at least the needed
  (1 + a)/(1 − a_s). It matters only if (1 + a) is ever removed. *Right, for a different reason than the text gives.*
- The two parts are combined by the maximum, as the star norm requires (`R0 = max((1+a) R_NODE, λ R_REST)`). Right.
- Between nodes the defect is covered by the sup step on g(e) = X′(e)F(x̄(e); e) with R0 + (1 + Z + Cτ_i)τ_i at the nodes
  (Lemma R, re-derived by hand). The defect is made at x_i, not at x̄(e_i), so everything rests on τ_i. See section 3.
- `far_weighted_defect.rows_in_balls` calls `far_weighted_cert.solve_fields` at each node's e. Its `lipschitz` has d0 =
  97/99 = sup\|H\| at e = 1/98; at e = 1/173 sup\|H\| is 0.98851, 0.89% more. The enclosure survives while q ≤ 0.53 (its
  eps has a factor 1.01); q is not in the output (FINDING 97/99). The file is hashed in certificates: patch as efix does.
- d0.json was made by an older far_box_defect.py (sha 9c507bd3); node20 and node40 carry 4ba75709, the blob at HEAD.

## 3. The centres, the polynomial, the constants of the chain

R_NODE is 2.3e-16 to 2.7e-16 on the three real centres. The block norm of the rounding of a float64 centre file is
2.46e-16 (rms, `star_parts`, files r0, r20, r40): R_NODE *is* the storage floor. x̄(e_i) − x_i then has three parts.

| polynomial coefficients (planted nodes: smooth centre of the author's ck, noise 2.6e-16) | max \|x̄_i − x_i\| kc 12 | kc 16 |
|---|---|---|
| float64 sums, as `bar_vectors` and `mkcheb` (**the code**) | 1.34e-14 | 1.51e-14 |
| exact sums rounded once to float64 | 2.41e-16 | 2.29e-16 |
| BoxR's tau (the model: terms above 5 × floor measured, then geometric) | 2.9e-21 | 3.1e-28 |

The nodes are planted because the 41 refined files are not here (`tau_files`, in longdouble, agrees with an mpmath
evaluation to 1%; the noise level is the measured one). Margins at the author's inputs (`margins`, `check_tail`): see section 5. `box()` prints the measured \|bar_i − x_i\|
(`tm`) but R uses the model; the printed `tm` would show 1e-14 beside R of 3e-16 and nothing refuses.

- H_g (|g| ≤ 1e4·M on ρ = 3): the rounding noise of the kept terms alone needs B ≥ 3.9e-11 at kc 16, H_g gives 7.2e-12. It holds
  up to kc 14. `--Ks` sets Kc = max(Ks) and is not constrained; with `--Bg` omitted BG is None and the sup step takes B
  from the interpolant (the flaw of the first round) with no refusal, and the record holds no Bg, ρ_g or Nsim.
- Constants: every site of 1/98, 1/97, 97/99 and D = 100 in the node, defect, refine and job modules is classified
  (`check_constants`, 21 sites). Patched: efix (5), defect (3), CenterE. Guarded only if the run is started with the guard:
  bounds_main, check_main, quadratic. Unpatched and reached: the 97/99 above. M2q = 160, d2 = 0.08, cap 0.19 are defaults
  of `far_box_close.box` for a run at M2 158, none checked. No node has e = 1/98 exactly, so the 1/98 branch of the job
  never runs.
- `mkcheb` and `bar_vectors` give the same coefficients to the bit from the same files in the same order. `mkcheb` does not read
  the files' e or their order (reversed files make a mirrored polynomial, no message). The record holds neither K nor Kc.
- The node job with `fields` in the spec loads the pickles without tying them to the centre or to e (the defect job does,
  `tied`). *Read, not run.* A reused enclosure of a neighbour node would give a neighbour's constants without a word.
- One file of the 41 from another set: refused between nodes and plan, between DEFECTS and the closing's files. *Not refused*
  between the plan's centres and DEFECTS' centres, and `far_box_centre.py plan` skips a missing file silently.

## 4. The merge: planted faults (`merge_faults`; author's / with the changes of section 7)

| fault | author | with changes |
|---|---|---|
| node missing, twice, at another e, another FLINT, NaN, +inf, null, absent key | refused | refused |
| another enclosure N, L or lean; stale code in all nodes (same in each) | **passes** | refused |
| one number changed after the run (dN to 1e-4, a† ÷ 10) | **passes** | refused (content hash) |
| −inf, negative, zero bound (also with a valid hash) | **passes** | refused |
| plan of 4 nodes for a box of 5; all nodes at e = 1/98 in plan and files | **passes** | refused |
| record: R from the forecast | refused | refused |
| record: defects of another centre set; planted defects with `--plain=1`; bQ 0.001; Kc ≠ POLY; no `--Bg` | **pass** | refused |
| record: dH 0.01 and d2 0.001 | **passes** | no file holds them (not covered) |

## 5. The two real nodes (`margins`, `sens`; no far_box code)

Reproduced: 3.5962 at dH × 1 (author 3.5962), 1.8882 at dH × 1.05 (author 1.8855; A_far_box.md 5.15 says 1.890).

| input (stand-ins of closeC2.py as is) | dH × 1: d ln m / d ln x | growth to margin 1 | dH × 1.05: | growth |
|---|---|---|---|---|
| d_H | −11.5 | 1.086 | −16.5 | 1.035 |
| d_N | −3.45 | 1.26 | −4.37 | 1.12 |
| c | −1.29 | 1.81 | −1.69 | 1.34 |
| b_N | −0.78 | 1.84 | −0.59 | 1.39 |
| d2 | −0.80 | 1.89 | −1.04 | 1.45 |
| a† and K Z̃₂ (each) | −1.0 | 3.6 | −1.0 | 1.89 |
| R_NODE or R_REST | −1 | 3.6 | −1 | 1.9 |
| a, b_Q | −0.1, −0.05 | 7.6, 8.6 | −0.06, 0 | 5.0, 5.4 |

Margin 3.596 / 1.885 changes to 2.56 / 1.23 with the node's own bQ (0.4922 for the stand-in 0.1077; the stand-in is for
M2 167, M 33), to 1.39 / 0.73 with tau = 2.41e-16 added, to 1.12 / 0.53 with both, and to 0.039 with the float64
polynomial (tau 1.34e-14). A tau added to the author's inputs may reach 3.95e-16 (dH × 1) or 1.33e-16 (dH × 1.05). Nodes 1 to 39 have smaller
a†, b_N, c, d_N by 5.8 of A_far_box.md (float, five D) and by the two nodes (a† 8.9e7 to 1.1e7), not measured at the
other 39; so n0 sets those maxima and dH is the input to watch.

## 6. Lemma S and the lean bound

Lemma S: proved (the maximum of Re Σ p_j y_j\*P_j x_j over unit vectors is a scalar polynomial; Lemma B applies to each).
Linear programmes over all scalar polynomials (d 11, N 41) reach 1.09153 against the factor 1.09589 (0.996), none above.
The closing does not use it (a and b_N take separate sup steps). `op_upper_lean`: same bits as `op_upper` on 4 planted
matrices (cond 1e12; rank one plus 1e-9; a double singular value; entries 1e−30 to 1e30); against mpmath the bound exceeds
the norm by 1.5e-9 (the ladder's first rung), never below. Right. The first round's list (7 points): 1 (centre) done for
the constants, wrong for R; 2 (R) done by `far_box_defect.py`, τ missing; 3 (B) not done, H_g; 4 (field constants) not done,
H_g; 5 (enclosure at x̄) replaced by constants at x̄(e_i) from a float section; 6 joins: reviewed apart; 7 (K Z̃₂ at S > K G r)
not done, harmless at r 1e-14. **The second round's list is in no file of the branch or of the inbox: not scored.**

## 7. Changes before the run (each a diff; reference code in `far_box_review3.py`)

```
-    c = [2.0 / N * sum(Tk[i, k] * vals[i] for i in range(N)) for k in ...]              # far_box_plan.cheb_coeffs, far_box_ends.mkcheb
+    c = exact_cheb(vals, N)   # arb 200 bits, T_k(s_i) = cos(k pi (2i+1)/2N), rounded once; POLY and bar_vectors share it
-        tau = float(nk[Kc:N].sum())                                                       # far_box_close.BoxR.__call__ (and tau_a)
+        tau = max(float(nk[Kc:N].sum()), max(max(tb, lf * tf) for tb, tf in s.tau_nodes))  # tau_nodes: \|x̄(e_i) − x_i\| in balls
-        most = {k: max(p[k] for p in per) for k in per[0]}                                # far_box_close.box
+        for p, E in zip(per, node_errs): p["a"] += p["a_dag"] * E["e_bb"]; p["bN"] += p["a_dag"] * E["e_N"]  # errs_used of the node files
+        # likewise cN += e_c, dNn += e_d before cd_info; delete adag * 4.06e-10, 3.93e-10 and LOSS c_add, d_add
-    M2q, cap, d2 = int(KW.get("M2q", 160)), float(KW.get("cap", 0.19)), float(KW.get("d2", 0.08))
+    M2q = int(KW["M2q"]); assert M2q == plan["fixed"]["M2"]; d2 = read_d2(KW["d2file"])   # far_box_once.py's output, hashed
-CLOSE_OF = (("a", "a"), ("a_dag", "adag"), ("bN", "bN"), ("c", "c"), ("dN", "dN"))        # far_box_record.py, and the node's cert
+CLOSE_OF = ... + (("bQ", "bQ"),)                                                           # cert["bQ"] = bQ_cert[0] in far_box_node
```

Also: `strict_nodes` and `strict_record` of the check file as `merge_nodes` and `make` (content hash of each node file, finite
positive bounds, enclosure N, L, lean in FIXED, sources pinned to a commit, plan = n0..n40 at the box's Chebyshev e, DEFECTS'
centres = plan's, `--plain` refused, K, Kc, Bg, ρ_g, Nsim in the record, `Kc` = POLY's terms); `mkcheb` reading e from the
files; `far_box_job.run` calling `far_box_defect.tied` when `fields` is in the spec; `solve_fields` q printed and asserted
≤ 0.5 in the defect run; the closing's `--Bg` required. After the first change the margins are those of section 5; the
gate in the verdict decides whether they are enough.

## Wrong in the notes

5.15 quotes the margins 3.596 and 1.890 without saying that bQ, dH, kz2, d2 and the centre's tail are stand-ins (closeC2.py);
5.3 says the dropped terms bound \|x̄(e_i) − x_i\| (true with exact coefficients; R does not use it); 4.2 (iii) carries the loss
terms of D 100 node 8 (FFT rounding not in them); 5.1 conditions on the nodes' certified constants; the closing uses none of them, only the guard. The 1/98 enclosure code "valid at 1/98 only" (5.10) is still called at every node's e by the
defect. 5.10 says H_g is a hypothesis; it is contradicted at kc ≥ 15 by the node noise.
