# Second reader of route 3 on an interval of ω (#361)

Notes [P6_route3.md](../notes/P6_route3.md) 10.16 to 10.20; author's claim [route3_interval.md](route3_interval.md);
program `solver/proof/route3_interval_check.py` (imports none of `route3_super*`, `route3_cut_group`; shares
python-flint, the recursion as the notes define it, and `lemmau_second.py`'s `MyCrude` for Crude's U_m, the Lemma U
reviewer's). Started 2026-12-24 00:45 UTC. ω = ω₀(1 + s), ω₀ = 2π/1.64389375. Two lines of `route3_interval.md` (105,
76) reached me by grep before step 2 was committed; both concern steps 5 and 4.

## Verdict

**May be quoted** (*certified* by the author's arb run, which I did not rerun; *conditional* on the model of 10.10.4 at
each ω and on L1 to L5 of 10.17.2 with Lemma U's closing): for every ω with \|s\| ≤ 3×10⁻⁵, and separately for \|s\| ≤
7.8×10⁻⁴, X_ν ≤ T_ν for every odd ν ≥ 101, with the fixed template T (q = 0.035, μ = 0.9, c = 1.81, ũ = 1.02, κ₀ =
μω_hi²/4, C from the upper end of X₉₉(0) over the piece); so \|f_ν\| ≤ ½T_ν(0), rate q^{1/2} = 0.187 for each ω. **Not
to be quoted:** that the rate is below r_max(ω) (a reading at ω₀); that the gate "needs 9.65" or is "thin".

- My independent point values at both ends and the middle of both pieces lie inside every bound of the author's run
  (§2), and a second program reproduces his point rows at s = −10⁻³, 3×10⁻⁴, 10⁻³ to every printed digit.
- **The gate is not thin.** The cut-group proof uses G only as 10^{−G} per cut tail; (F) closes for every G ≥ 0.0324
  (smallest 0.03232), not 9.65 (§4). His 0.038 is the upper bracket of a 9-step bisection. H1 needs G ≥ 0. His 9.6537 is
  a ball artefact (Crude's level at ν = 101 is over-estimated ×1.4, true ×1.12): the gate at ω_hi of r₂ is 9.758.
- **Slip:** 0.0112 in 10.19.1 and `level_closed` exceeds κ₀ − c² = 0.01086; corrected to 0.0108 (§5). **My step 1 was
  wrong on C** (I took Crude's ω^{2m}, in the unit t_l): X₉₉(0) falls like ω^{−102.5}, so C is the lower end's.
- Not checked: the model at ω ≠ ω₀; Lemma Z and the kernel bound for ν ≥ 555 (ν = 553 as a point only); Lemma E; the arb
  enclosures; at a small G the hand regime y > ½, T ≥ 101 of the cut group (y ≤ ½ has no G).

## 1. By hand (before reading the author's note or code; the row for C corrected after step 2)

c' = ω²/4 = 3.652181 at ω₀; r_l = \|a¹_l\|; \|a^ν_l\|² = ((l+½)² + ν²c')((l+1)² + ν²c')/(l+1)². T is fixed numbers.

| hypothesis | ω enters through | monotone? | bad end |
|---|---|---|---|
| margin \|a^ν_l\|T(l) − T(l+1) ≥ T(l)[ν²(c' − κ₀) + (l+½)²]/(l+1) (= D') | c' − κ₀ | rises | ω_lo; μ_eff = κ₀/c'(ω_lo) |
| numerators of B0, B1, B2 (c_j, slot 2l+1+νω, r_l, X_m) | all | rise | ω_hi |
| γ = 2/(νω+1) in K = κ₀e^γ | falls | falls | ω_lo for γ, ω_hi for νω+1 |
| r_l ≤ l+1 (l ≥ 8), r_l rising (12 + ¾c' − c'² ≥ 0) | c' | worse as c' rises | ω_hi (r₈ = 8.907; 1.36) |
| c² < κ₀, (l+1)r_l ≤ κ₀ν², gate (T ∝ κ₀^l) | κ₀ only | better with κ₀ | the lower κ₀ |
| x₉₉ = X₉₉(0), hence C (**corrected**) | x_{m,0} ∝ ω^{−102.5} | falls | ω_lo: C is the lower end's |
| gate U_mt_{L0} ≤ 10^{−G}T_m(L0) | U_101 ∝ ω^{+144}, t_L0 | G falls | ω_hi |

**κ₀.** A fixed number must exceed c² and stay below c'(ω_lo). With κ₀ = μω_lo²/4: κ₀ − c² = 0.00574 at r₂, negative
from r = 1.66×10⁻³. With κ₀ = μω_hi²/4: 0.01106 (r₁), 0.01599 (r₂); the margin at ω_lo is 0.9989 and 0.9704 of its value
at ω₀ (μ_eff = 0.9001, 0.9028 < 1). **Yes, κ₀ = μω_hi²/4 is allowed at ω_lo.**

## 2. My program: point values (longdouble, ω from 300 bits, `--stage template` then `run`, ν = 101..551 and 553)

Recursion of 10.14.3 with the template and cut of 10.19; tables m ≤ 99, l ≤ 2910. Logs: `~/out361y/runs` (a separate
agent files them). At ω₀: x₉₉ = 1.9680585×10⁻¹⁰⁰ (notes 1.96806), worst X/T 0.474825 at ν = 137 (0.47483), X₁₀₁(0)/T
0.26912, gate 9.650259 at 101 (9.65026).

| piece (C from lo) | point | x₉₉ (10⁻¹⁰⁰) | worst X/T, ν = 137 | his bound | gate, m = 101 | his bound | β/margin, ν = 553 | his B/D' |
|---|---|---|---|---|---|---|---|---|
| r₁ = 3×10⁻⁵ | lo, mid, hi | 1.97412, 1.96806, 1.96201 | 0.474869, .474854, .474839 | 0.47487 | 9.6583, 9.6564, 9.6544 | 9.65040 | 0.00409 | 0.5655 |
| r₂ = 7.8×10⁻⁴ | lo, mid, hi | 2.13198, 1.96806, 1.81687 | 0.475958, .475566, .475175 | 0.47596 | 9.8596, 9.8089, 9.7583 | 9.6537 | 0.00420, .00414, .00408 | 0.5878 |

Every X/T is under and every gate over his number. His x₉₉ is the ball's upper end, 1.98127 and 2.34307: 0.4% and 9.9%
above the true maximum, which only helps. Self-consistent points: s = −10⁻³: x₉₉ 2.18066, X/T 0.47438, gate 9.60071;
3×10⁻⁴: 1.90846, 0.47496, 9.6651; 10⁻³: 1.77639, 0.47527, 9.69969: his `fd` rows, equal. Self-test (`--stage selftest`,
exit 0): longdouble against arb literal sums at 300 bits 1.95×10⁻¹⁸ (gate 10⁻¹⁵); X_ν(0) ≥ 1.0766 times the stored true
\|x_{ν,0}\|, Crude's sup ≥ 18.08 times the true peak.

**Controls, each exit 1** (r₂ template unless said): κ₀ at the lower end, hi point: gate 9.5103; X compared with
0.47516·T: only ν = 137 fails (0.475175; ν = 111 has 0.475134); ω = ω₀(1 + 3×10⁻³): gate 9.6141; selftest
`--mutate=dropk2` (X below the true values) and `scale` (10¹⁴ off); `--stage gateF --G 0.03` and `--mutate=T0 --G 0.1`.

## 3. The author's code, read line by line

- **No ω₀ left on the path.** A call graph from `crude_cache`, `exact_fast`, `level_run`, `family`, `tk_build`, `tk_all`
  reaches `2π/1.64389375` only in `FM.__init__` (replaced), `tk_facts` (`literal_omega`) and `level_closed` (redone as
  step h). `Model`, `exact_table`, `fm_check`, `MajA.__init__` (overridden in `load_table_B`) are not reached. The fixed
  x_h = 0.27018 of `u_bound` is covered by step u (0.2493 at r₂). His point runs equal mine at three more ω (§2):
  nothing is stale.
- **The three changed checks.** Envelope: Y_r = Crude's number is exact (X_r(L_max) = Y_rt_L_max by construction): the
  same statement. Kernel gate: midpoints to 10⁻⁴⁰, radii to 10⁻⁶: two routes agree, as before; blind to an error in
  both. r_j: the cubic's coefficients > 0 on the ball for all j ≥ 8, sharper than the quotient t_{j+1}/t_j.
- **Hazards, not defects.** Step files and tables are keyed by tag, not (lo, hi): a rerun with other bounds reuses a
  stale table. `step_d` hard-codes 9.65.

## 4. The gate G

Yes: in `lemmaZ_cut_group.md` and `route3_cut_group.py` G enters only as 10^{−Gk} for the k cut tails of a subset ((L1),
(L2)), so as gk, g = G ln 10, in place of 22.21k in (F). Lemma E, Vandermonde, Stirling and the weights do not read it;
H1 needs G ≥ 0. **Statement(G):** for every odd ν ≥ 203 and G ≥ G*, the group bound holds. *Proof* as written, except:
(i) T = ν − m_S ≥ 1 (for T = 0, Λ ≥ cν > L: no l). (ii) At fixed (k, T) every term of (F) improves with m_S (saving:
ln(1 + T/m) − T/(m+T) + T²/(2(m+T)²) > 0; the costs and Φ(Λ) too), so m_S = 101k is worst. (iii) The regime y ≤ ½ has no
G. (iv) There, need(k, T) = −margin₀/(k ln 10) is 0.03232 at k = 14, T = 1, ν = 1415; 0.0021 at T = 3; negative from T =
5; 0.0151, 0.0058, 0.0024 at k = 10², 6×10², ∞ (T = 1); a lattice over every (ν ≤ 3001, k, m_S) agrees. **G\* =
0.03232** (0.03235 at r₂'s κ₀; 0.1610 if T = 0 were counted, k = 3, ν = 303). `--stage gateF --G 0.03` exits 1; 0.0324
and 9.65 exit 0, margin 45.4017 at (203, 2, 202) as in the proof. *Proved* by hand: (i), (ii). *Numerical evidence*
(float64): (iv); his arb `--gate_room` closes (F) at 0.038. Not done: arb for (iv); the hand regime y > ½, T ≥ 101 at
small G.

## 5. The slip

The step needs κ₀n² ≥ (l+1)r_l for l < L0(n) = ⌈cn⌉, n = ν + 2 ≥ 803. Since (l+1)r_l ≤ (l+1)² + c' and l + 1 < cn + 1,
it is enough that (κ₀ − c²)n² ≥ 2cn + 1 + c'. The note's weaker form (l + 1 < cn + 2) needs (κ₀ − c²)n² > 4cn + 4 + c' =
7.24n + 7.65, which follows from 0.0108n² > 7.24n + 7.7 for n ≥ 803 (the difference rises from n = 336) once 0.0108 ≤ κ₀
− c² = 0.010863. **0.0112 is no premise:** it exceeds κ₀ − c² at ω₀ and (0.01067) at r₁ with κ₀ at ω_lo. Fixed in
`route3_super.level_closed` (it now checks 0.0108 ≤ κ₀ − c², the slope, and 4 + c' ≤ 7.7 in arb) and in 10.19.1 (the
task says 10.19.3). `--level_closed 9/10 35/1000 181/100 551`: exit 0; `--mutate=lc_q`: 1; new `--mutate=lc_c`: 1.
