# (H-J) below ln n₀ = 73.89: scope (#366)

Theorem B(1)'s chain ([B_chain.md](B_chain.md) §15) uses Lemma J (§14), whose hypothesis (H-J) needs the
light-cone-gauge solution on the Stokes segment (1, x*], x* = (n u*)^{1/2}, u* = 0.0081. Lemma J is certified only from
the full-mode record of Lemma LC at ln n₀ = 73.89. Below that, Lemma LC runs in arc mode, which stops at |x| = n^0.3
([B8_arc_review.md](B8_arc_review.md) §10). This note says what Lemma J reads on the segment, lists the routes to (H-J)
for ln n₀ from 45 to 73.89, and gives the numbers of a probe. It is a scoping note, not a proof. Written by Claude
(Anthropic) under Nathan Moinvaziri's direction and not checked by a mathematician. Status words as in
[AGENTS.md](../AGENTS.md). Scripts: `solver/proof/hj_probe.py` (new) and the unchanged `b8m_lc.py`, `b8m_lcj.py`.

## Verdict

- **Lemma J needs Lemma LC's class 𝒦_h on every band of (1, x*], and the far band F is the only one that reaches past
  |x| = 20.** In arc mode F ends at n^0.3, where ρ = (1 + x)²/n is n^{−0.4} (e^{−18} at ln n₀ = 45). x* has ρ = 0.0081.
  *Proved* (by reading `b8m_lcj.py`, §1).
- **Route 2 (full-mode Lemma LC with the outer radius held at Z_B = 0.0085, Lemma D′ of B_chain.md §1) gives (H-J) at
  every ln n₀ tried from 14 to 50, with the unchanged certificate code and one changed parameter.** Lemma J's
  contraction constant is θ = 0.17593 at ln n₀ = 45 and 50, equal to its value at 73.89 to 7 digits. Lemma LC closes
  there with ratios at most 0.990, d₀ = 3.586×10⁶ and Lipschitz θ = 0.7355 (45 and 50). *Numerical evidence*: the
  parameter reaches `GeoLC` through a patch in `hj_probe.py`, because `b8m_lc.py` and `b8m_lcj.py` have no option for
  it. It becomes *certified* with that option, a written Lemma D′ for `b8m_lc.py` and `b8m_lcj.py`, and a review (§2,
  §4).
- **The route stops at u* near 0.01, not at n₀.** At ln n₀ = 45 full-mode Lemma LC closes at ρ_max = Z_B =
  0.0085, 0.0090 and 0.0095 and fails on "c lower bound" at 0.0101 and above (§3.3). The levers of P7_scope.md 4.4
  (u* = 0.04) need a route that does not use the F band of B8: Route 1.
- **Nothing in (H-J) binds the chain between 45 and 73.89. Two other links do.** The command `b5_bounds.py` certifies
  B5(1)'s super-solution only for `--n0exp` at least 54, because of an a priori radius ρ_W = 10¹² that the script pads
  by max(ε₀, τ₀). With ρ_W = 10⁶ it is certified at 50 and 45 with the same Perron norm (0.9664) (§3.4). B7's margin
  sets 89.75 with the present constants (B_chain.md §8.3, not rerun). Both are *numerical evidence* and not in the
  notes.
- **Decision:** try Route 2 first. Its smallest remaining run is the plumbed command `b8m_lc.py 4 45 --kappa1=… --lip`
  followed by `b8m_lcj.py --L0=45`, with a control at 73.89 that must reproduce `b8m_lc_K4.log` (§4).

## 1. What Lemma J uses on (1, x*]

All line numbers are `solver/proof/b8m_lcj.py`.

**The class.** `rec["hyp"]` holds Lemma LC's constants h per band and component (V, S, b = R̂_β, c) for the bands N0,
Na, L, Nb, F. Line 47: `SEG = ("L", "Na", "Nb", "F")`, the bands that contain (1, x*]. `build_dq` (line 111) rebuilds
the nodes G (= G₁ + G₂, with the L form of B_chain.md §13.3 on L), ĝ, F_c and [xc′P] of the remainder equations, with
each remainder R_j replaced by its class bound h_{j,r}w (`LC.wB`), and forward-differentiates them. A node `DQ.g[j]` is
the coefficient ℓ_j of |v_j| in the secant bound |δnode| ≤ Σ_j ℓ_j|v_j|, v = Ψ_out = R⁺ − R⁻. The inverses' lower bounds
are held fixed. So the class enters only as the size at which the secant coefficients are bounded.

**What is read from it**, quantity by quantity:

| quantity | where | value at 73.89 (`b8m_lcj.log`) | bands | depends on h |
|---|---|---|---|---|
| ℓ_{G,j}, ℓ_{F_c,j}, ℓ_{ĝ,j}, j ∈ {V, S, b, c}, times the shape s_j | `supseg` (248), rows of Γ (296–304) | Γ_{S,S} 0.046, Γ_{S,c} 0.024, Γ_{S,V} 1.4×10⁻³, Γ_{c,S} 0.109, Γ_{b,c} 34.3 | sup over L, Na, Nb, F | yes |
| the pseudo-component sup_{[1,x]}\|v_c′\| (cp) | `cpL` (276) | enters Γ_{S,j} and Γ_{c,j} on L | L | yes |
| hH = sup‖H′‖ ≤ ‖η‖/((n − 1)(1 − ‖Γ‖)), and kb = (1 + hH)/(1/2 − hH) | 269–271 | 0.1080, 2.827 | sup over SEG | no (series data) |
| ‖Λ⁻¹(x*)‖ = ‖(A^K)⁻¹D^K‖ | 282 | 9.533×10⁻³ | F | no |
| \|Φ⁻(x*)\|, with \|xR_S′\| from the derivative bound D0["S"] of `LC.evaluate` | 283–284 | 2.000 | F | yes (through D0, S, c, β) |
| endpoint coefficients e_j at x* | 290–294 | enter Γ_{S,j} | F | yes |
| Γ₀ (the a priori norm on (1, 1 + δ/2]) | 316–325 | θ₀ = 5.8×10⁻⁵ | L | yes |
| u* ≤ Z_B = R_out(n₀)²/n₀ | 222 | 0.0081 ≤ 0.0085 | geometry | no |

The Perron root of Γ is θ = 0.1759 (weights b 1, V 0.0215, c 1.3×10⁻³, S 6.4×10⁻⁴). The largest loops are S → V → S
(5.94 × 1.4×10⁻³) and the self-coupling of S (0.046). As far as I read, n₀ enters Lemma J through nf = n₀/(n₀ − 1),
through `GeoLC` (the bands' boxes) and through h.

**Not used.** No constant of B5(1) or B5(2) is read by `b8m_lcj.py`. B5's variables enter only through the definition of
the label (Φ = C⁻¹(xY′ − [xc′P]), line 284). Lemma J is therefore a statement about Lemma LC's class on (1, x*].

**Why an arc record cannot serve** (*proved*). In arc mode the band F is {20 ≤ |x| ≤ n^γ₀}, γ₀ = 0.3, with ρ_max = (1 +
n^γ₀)²/n. The segment leaves it at |x| = n^0.3, where x*/n^0.3 = u*^{1/2}n^{0.2} (table below). The endpoint terms
(Linv, Φ⁻, e_j) are read at x*, which is outside. `b8m_lcj.py` refuses an arc record (line 216) for this reason.

| ln n₀ | n^0.3 | x* | x*/n^0.3 | ρ at n^0.3 | ρ at x* |
|---|---|---|---|---|---|
| 45 | 7.29×10⁵ | 5.32×10⁸ | 7.29×10² | 1.5×10⁻⁸ | 0.0081 |
| 50 | 3.27×10⁶ | 6.48×10⁹ | 1.98×10³ | 2.1×10⁻⁹ | 0.0081 |
| 73.89 | 4.24×10⁹ | 9.98×10¹⁴ | 2.36×10⁵ | 1.5×10⁻¹³ | 0.0081 |

(`hj_probe.py segment`; the ρ column is (1 + n^0.3)²/n, about n^{−0.4}.) The F-band constants differ by a lot between
the two modes: at ln n₀ = 50 in arc mode h_{S,F} = 1.89×10⁵ and h_{β,F} = 2.22×10⁵, against 4.12×10⁷ and 4.12×10⁶ in the
full-mode record (raw `I366-mac/followups/F3_lc_arc_L50.log`, `b8m_lc_K4.log`). The arc record therefore says nothing
about the part of F between n^0.3 and x*.

## 2. Routes to (H-J) on (n^0.3, x*]

Statuses are of the statement "this route gives (H-J) for ln n₀ in [45, 73.89]".

### Route 1. B5(1)'s state bound, with a new flat estimate for the jump on the real segment

*Idea.* B5(1) gives |W_j| ≤ x_j m_j/n for W = Y_out − Z_in on 𝒲⁺_n, which contains the real segment z ∈ [n^{−0.4}, Z cos
κ = 0.00812], that is x ∈ [n^0.3, 0.0901 n^{1/2}], which contains (n^0.3, x*]. So both Y⁺ and Y⁻ lie within O(1/n) of
the inner lateral sums there, and the secant coefficients of Ψ_out are those of the inner variational equation (B5's
Jacobian blocks) plus O(1/n). The contraction of T₀ then has to be proved in B5's variables on the real segment, with
the fast kernel e^{−(1/(2z) − 1/(2u))} integrated backward from u*, and glued at |x| = n^0.3 to the arc-mode certificate
on (1, n^0.3].

- **Certified:** B5(1) for ln n ≥ 73.89 (B5_inner.md §5.2); lemma L for the inner jump (B_chain.md §2); Lemma J's
  structure on (1, n^0.3] only after `b8m_lcj.py` is changed to accept an arc record for that part.
- **Missing:** (a) the outer analogue of lemma 6a's flat estimate (B_chain.md §7, "Route") in (P, Φ, C, ϑ): Γ matrix of
  the secant blocks of `b5_formulas.jac_blocks` on cells of [r_n, u*], with the real-axis kernel; (b) the interface at
  |x| = n^0.3, the change of variables (V, S, β, c) ↔ (P, Φ, C, ϑ) (B8_constants.md §8.2) with the weights of Lemma J's
  norm on one side and B5's m_j on the other; (c) B5(1) itself below 73.89: the a priori radius of `b5_bounds.py`
  lowered from 10¹² to 10⁶ (§3.4); (d) an `--outer=arc` mode of `b8m_lcj.py` for (1, n^0.3]; (e) review and, ideally, a
  second implementation of (a) and (b).
- **Cost:** about 400 new lines (a new script of the `b5_jump.py` family and the interface), a rerun of `b5_bounds.py`
  (about 1 s per row) with the lower radius (§3.4), and a review of the glued norm. Weeks of agent work. Runs
  are minutes.
- **Why it could be worth it:** it does not use the F band of B8. B5's kernel on the real axis decays at rate 1/2 per
  unit of 1/z, against sin κ/2 = 0.148 on the sector where its Perron norm is 0.966 (B5_inner.md §5.2), so the loops
  through the fast row should have about 3 times more room on the real segment (*conjecture*, by hand, not computed). It
  would serve u* above 0.01 (the levers of P7_scope.md 4.4, u* = 0.04).
- **Status:** *conjecture*.

### Route 2. Full-mode Lemma LC at lower ln n₀ with the outer radius held fixed

*Idea.* `GeoLC` takes the full-mode outer radius R_out = (κ₁ n₀/(cos κ ln n₀))^{1/2}, so that ρ_max = (1 + R_out)²/n₀
grows as ln n₀ falls (κ₁ = 0.6 fixed). Lemma D′ (B_chain.md §1) fixes R_out(n₀)² = Z_B n₀ with Z_B = 0.0085 instead:
κ₁ = 0.6 ln n₀/73.89. Then ρ_max(n) = (1 + (Z_B n)^{1/2})²/n decreases in n and every constant proved at n₀ holds for
n ≥ n₀. Lemma LC and Lemma J are rerun unchanged at the lower ln n₀.

- **Certified:** Lemma LC (θ = 0.7355) and Lemma J (θ = 0.1759) at ln n₀ = 73.89, where κ₁ = 0.6 is this choice.
- **Run here (§3):** the unchanged closure, Lipschitz matrix and Lemma J, with `GeoLC`'s `kappa1` set by a patch of the
  module attribute. Closure at 14, 16, 20, 30, 40, 45, 50; Lipschitz θ at 45 and 50; Lemma J at 14, 16, 20, 30, 40, 45,
  50. The patched runner at 73.89 reproduces `b8m_lc_K4.log`'s record and `b8m_lcj.json` bit for bit apart from `time`.
- **Missing:** (a) an option for κ₁ (or Z_B) in `b8m_lc.py`, `b8m_lcj.py`, `b8m_lc_numcheck.py` (about 3 lines each; I
  may not edit them here); (b) Lemma D′ stated for Lemma LC and Lemma J. B_chain.md §1 proves it for `b8m_bounds.py`
  from the fact that the outer radius enters only through ρ_max. In `b8m_lc.py` R_out is read at lines 91, 95 and 99
  (ρ_max, and the F box at line 121 and the kernel constants at 202 and 205 through ρ_max). In `b8m_lcj.py` it is read
  once, in the check u* ≤ Z_B (line 222). That is the same shape, so the proof should carry over, but it is not written;
  (c) the Lipschitz matrix for each ln n₀ the chain uses (run here at 45 and 50 only); (d) the review of P2 and P2b
  re-read for the new parameter; (e) `b8m_lc_numcheck.py` at the new parameter.
- **Cost:** about an hour of code and text. Runs per ln n₀, one process: closure with `--lip` 185 s, Lemma J 60 s.
- **Limit:** u* ≤ Z_B, and Z_B itself is limited by Lemma LC's closure (§3.3).
- **Status:** *numerical evidence* now (the unchanged certified code, one patched parameter, all of its own checks
  passing); *certified* after (a) to (e).

### Route 3. A separate continuation from n^0.3 to x*

Two readings; neither is worth doing before Route 2.

- **3a. A new band F₂ = {n^0.3 ≤ |x| ≤ x*} bootstrapped from the arc record's data on |x| = n^0.3.** The fast components
  cannot be continued forward along the real axis (they grow), so B8's paths from 0 along the ray arg x = α and then
  along the arc of radius |x| are needed, and those paths cross every smaller radius. A bootstrap on F₂ alone is
  therefore Route 2's F band with the other bands copied from the arc record. It saves a minute of closure and costs a
  splice of two records. *Not recommended.*
- **3b. Transport the jump along (n^0.3, x*] by its own linear equation** and show its fast part at x* cannot vanish
  unless Ψ_out(n^0.3) = 0. This is queue item 5, the transport of the jump with error control (B_chain.md §7, last
  paragraph), which Theorem B(1) was restated to avoid. Missing: everything. *Conjecture* that it is possible.

## 3. The probe

`solver/proof/hj_probe.py`. Numerical evidence, not a certificate. Forecast first
(`~/out366j/forecast.md`, written before the runs and scored there), results after.

```
python3 hj_probe.py segment            # §1's table
python3 hj_probe.py report             # §3.1, §3.2
python3 hj_probe.py route2 L0 [--lip|--nolip] [--noj] [--jonly] [--zb=Z] [--jmut=NAME] [--dir=DIR]   # §3.3
python3 hj_probe.py check [--mutate=ustar|scale|coef|member]                                      # §3.5
```

### 3.1 The quantity Lemma J needs, from the series alone (independent of the bound algebra)

At x*, with Z^K = Z⁴ (b8m_formal's series at the centre of the parameter box), evaluated in mpmath at 80 digits. Norms
are the induced ℓ¹ norms of the harmonic vectors. The bound algebra's values are those of `b8m_lcj.json`, which are
bounds over the parameter box and over the band.

| quantity | series state at x* (ln n₀ = 45, 50, 73.89 alike) | certified bound (73.89) | ratio |
|---|---|---|---|
| ‖Λ⁻¹(x*)‖ | 7.955×10⁻³ | 9.533×10⁻³ | 0.83 |
| \|Φ⁻(x*)\| | 0.694 | 2.000 | 0.35 |
| sup‖H′‖ at x* | 0.0905 | 0.1080 | 0.84 |

The three numbers agree at ln n = 45 and 73.89 to 10⁻⁹ relative (check C1b): at fixed u = x²/n the series state depends
on n only through ε = 1/n, which is 10⁻²⁰ at ln n = 45. So nothing in the series data of Lemma J changes with n₀ in this
range. The certified bounds exceed the values by factors of 1.2 to 2.9.

### 3.2 What each route gives on the segment

Points: 8 geometric points on (n^0.3, x*], ending at x*. R is the remainder proxy Z⁸ − Z⁴ (series orders 5 to 8), which
is the first four omitted orders of the formal solution. It is not the true remainder: it leaves out the exponentially
small fast content. Ratios are |R_j|₁/(h_{j,F}w), w = θρ⁵ (V and c: ρ⁵), against the F-band constants of the record.

| ln n₀ | route | what it supplies | numbers |
|---|---|---|---|
| 45, 50, 73.89 | 𝒦_h of the full-mode record (73.89 certified; Route 2 at 45, 50) | membership of the true solution in the class Lemma J reads | max over the segment: V 1.54×10⁻³, S 4.29×10⁻³, b 4.04×10⁻², c 5.09×10⁻³ (h identical to 7 digits in the three records) |
| 45, 50 | arc record | nothing on (n^0.3, x*] | h_{S,F}, h_{b,F} smaller by 218 and 19 than the full record, valid only up to n^0.3 |
| 45, 50, 73.89 | B5(1), `b5_bounds_k0.3_Z0.0085.log`, leading data of B5_inner.md §5.2 (x = 169.9, 3.98×10⁴, 8.24, 15.5) | W = Y_out − Z_in, B5's variables | max over the segment of \|W_j\|/(x_j m_j/n): P 1.9×10⁻³, Φ 2.1×10⁻³, C 0.413, ϑ 0.417 |

The first row is the evidence that Lemma J's hypothesis, R^± ∈ 𝒦_h on F up to x*, is not tight: the first omitted orders
use at most 4% of h (b, the tightest) at every point of the segment, and the ratio varies by under 4% along the segment
because R and w both scale like ρ⁵. The third row shows B5(1)'s bound is 500 times above the actual W_Φ (W_Φ ≈ 76.56 εz,
the leading datum φ₁ of B8_constants.md §8.2) and only 2.4 times above W_C and W_ϑ (3.2313 ε and 6.4625 ε).

### 3.3 Route 2: the run

All with `--rA=2e-6 --rW=2e-6`, K = 4, the unchanged `b8m_lc.py` and `b8m_lcj.py`. Raw files in `~/out366j/` (t5 moves
them to the raw-data repository).

| ln n₀ | Z_B | closure | Lemma LC: d₀, Lipschitz θ | Lemma J θ (θ₀) | time (closure, with `--lip`) |
|---|---|---|---|---|---|
| 73.89 | 0.0085 (κ₁ 0.6) | closes, ratios ≤ 0.990 | 3.586×10⁶, 0.7355 | 0.17593 (5.8×10⁻⁵) | 221 s |
| 50 | 0.0085 | closes | 3.586×10⁶, 0.7355 | 0.17593 (5.8×10⁻⁵) | 184 s |
| 45 | 0.0085 | closes | 3.586×10⁶, 0.7355 | 0.17593 (5.8×10⁻⁵) | 185 s |
| 40 | 0.0085 | closes | 3.586×10⁶, not run | 0.17593 | 85 s (closure only) |
| 30 | 0.0085 | closes | 3.586×10⁶, not run | 0.17593 | 85 s |
| 20 | 0.0085 | closes | 3.587×10⁶, not run | 0.17617 | 85 s |
| 16 | 0.0085 | closes | 3.600×10⁶, not run | 0.17774 | |
| 14 | 0.0085 | closes | 3.727×10⁶, not run | 0.18093 | |

Controls:
- The patched runner at 73.89 reproduces the certified record (`hyp`, `ratio`, `lip`, kernel) and `b8m_lcj.json` exactly
  apart from `time` (θ = 0.17592968265407846 in both).
- At ln n₀ = 45 the pushed radius fails, as it must: Z_B = 0.04 fails in `kernel_lc` ("ray decay margin s_* not
  positive"), and Z_B = 0.011, 0.0105 and 0.0101 each fail on "c lower bound on F" in the closure. Z_B = 0.0090 and
  0.0095 close at 45, so the limit of Lemma LC's closure lies in (0.0095, 0.0101).
- `b8m_lcj.py --mutate=kernel`, `--mutate=Om` and `--mutate=ustar` at 45 on the Route 2 record: θ = 3.5×10¹⁷ and 283
  (caught, exit 0 as the script defines it) and exit 1 (u* = 0.009 above Z_B = 0.0084998).

What this does not show: the Lipschitz matrix below 45 (Lemma LC's own contraction there), the numeric check of the form
of the bounds (`b8m_lc_numcheck.py`) at the new parameter, and any n₀ above 73.89.

### 3.4 B5(1) below 73.89 (a side result; the route is not B5(1))

`b5_bounds.py --kappa=0.3 --Z=0.0085 --n0exp=E` (`--n0exp` is the exponent the run assumes: ε₀ = e^{−E}, τ₀ =
e^{−0.6E}). One run per row, about 1 s each.

| E | a priori radius ρ_W | Perron norm Λ | super-solution |
|---|---|---|---|
| 73.89 (stored log) | 10¹² | 0.9664 | certified |
| 55 | 10¹² | 0.9855 | certified |
| 54 | 10¹² | 1.0017 | certified |
| 53 | 10¹² | 1.0322 | not certified |
| 50 | 10¹² | 1.4838 | not certified (R_Φ 1398, largest L entry 1.09×10³) |
| 45 | 10¹² | | crashes: `ZeroDivisionError: singular matrix in solve()` in `jac_blocks` |
| 50 | 10⁶ | 0.96636 | certified |
| 45 | 10⁶ | 0.96637 | certified |

The loss is the padding. `run` (line 461) widens every state cell by ρ_W·max(ε₀, τ₀), the a priori size of W, and τ₀ =
n^{−0.6} > ε₀. With ρ_W = 10¹² the pad is 5×10⁻⁸ at E = 73.89 and 8.5×10⁻³ at E = 54. The script checks that every
component of the super-solution is at most ρ_W (line 523), and the largest, x_Φ, is about 10⁵, so ρ_W = 10⁶ is
admissible. The last two rows call `b5_bounds.run(..., rhoW=arb("1e6"))` in-process, since the command line has no
option for ρ_W (`~/out366j/b5_rhoW_test.py`). The ε-part ℓ_j stays at most 5×10⁻⁷ in all rows. *Numerical evidence* (one
run per row, not reviewed; the other conditions of B5_inner.md §5.3 and the data of B8's (H8)(ii) at 45 were not
rechecked).

### 3.5 The checks and their controls

`python3 hj_probe.py check` (exit 0) runs, at 80 digits:

| check | what it tests | known answer |
|---|---|---|
| C0 | u* ≤ Z_B = 0.6/(cos 0.3 · 73.89) | 0.0081 ≤ 0.0085 |
| C1 | series data at x* below the certified Linv, Φ⁻, hH of `b8m_lcj.json`, and within a factor 2 for Linv, hH | the certificate |
| C1b | the same data at 45 and 73.89 equal to 10⁻⁹ | n-independence at fixed u |
| C2 | `b8m_formal.check_model_residual` at K = 8: residual exponents 9 and 8 | the model |
| C3 | W_Φ/(εz) = 76.560, W_C/ε = 3.2313, W_ϑ/ε = 6.4625 at the smallest segment point, to 10⁻⁴ | B8_constants.md §8.2 (T), computed by `b5_data.py` |
| C4, C4b | the proxy R sits inside 𝒦_h (max ratio 0.0404); scaled by 1/max it reaches ratio 1 | the planted scale |

Mutations (each must exit non-zero):

| command | result |
|---|---|
| `check --mutate=ustar` (u* = 0.009) | exit 1, C0 fails |
| `check --mutate=scale` (‖Λ⁻¹‖ × 100) | exit 1, C1 and C1b fail |
| `check --mutate=coef` (b8m_formal's Ω Δ term × 1.001) | exit 1, C2 and C3 fail (Φ 76.618 against 76.560) |
| `check --mutate=member` (R × 10⁶) | exit 1, C4 and C4b fail (max ratio 4.04×10⁴) |

## 4. Decision

**Try Route 2 first.** It is the only route whose pieces are all in place: the same certified code, one parameter. Its
total cost to a certificate is under a day, against weeks for Route 1.

The smallest run that would show it fails is the plumbed certificate command itself, at the lowest ln n₀ the chain will
use (45, where B8's (H8)(ii) first holds):

```
b8m_lc.py 4 45 --kappa1=0.36541 ... --lip          (about 3 min, one process)
b8m_lcj.py --L0=45 --kappa1=…                      (about 1 min)
```

with κ₁ = 0.6·45/73.89. It would fail if Lemma D′ fails for Lemma LC (it has not shown that: the patched run closes), or
if a reviewer finds a use of the outer radius other than through ρ_max. The control at 73.89 (κ₁ = 0.6) must reproduce
`b8m_lc_K4.log` and `b8m_lcj.json` bit for bit; the patched runner does.

What the probe already ruled out: that Route 2 fails at 45 or 50, at any n₀ down to 14 through closure and Lemma J.
What it did not rule out: a failure of Lemma LC's contraction below 45, or an error in the reading of Lemma D′.

**Do not spend Route 1 effort for (H-J) alone.** It is needed only if u* has to exceed Z_B (§3.3: Lemma LC's closure
fails at 0.0101), that is, with the levers of P7_scope.md 4.4. Its first step, B5(1) at the lower ln n, is the
lower radius ρ_W of §3.4.

**Order for the chain between 45 and 73.89:** (H-J) by Route 2, B8 and (H8)(ii) in arc mode from 45, B5(1) from 45 once
its radius ρ_W is lowered (§3.4). With the present constants B5(2) and B7 set ln n₀ = 89.75 (B_chain.md §8.3), so no ln
n₀ below 89.75 holds for the whole chain until their constants (the lever of u*) change. That is the premise of this
task, and it was not checked here.

## 5. Discrepancies (reported, not fixed)

1. [B8_constants.md](B8_constants.md) §7.1 and §7.3 give "B8(1)'s own threshold lies between 58 and 62", and
   [P7_scope.md](../notes/P7_scope.md) 4.2 says B8's γ_F binds once B5(1)'s threshold falls below e^{62}. Both are for
   κ₁ = 0.6, where ρ_max grows as ln n₀ falls. At the fixed radius of Lemma D′ Lemma LC closes at ln n₀ = 14 (§3.3). The
   58 to 62 threshold is a property of that parametrization. (This is for Lemma LC's closure; B8's own scan at the fixed
   radius was not rerun here below 90.)
2. [B8_arc_review.md](B8_arc_review.md) §10 and P7_scope.md §7 item 6 say (H-J) below 73.89 "needs another proof, for
   example on (n^0.3, x*] from B5(1)'s bounds". Route 2 is shorter and was not named.
3. B_chain.md §14 states Lemma J for n ≥ e^{73.89}, and §15 states Theorem B(1) for n ≥ e^{89.75}. The first is a lemma
   about the class, the second adds B7. Not an error; a reader of "(H-J) holds from 73.89" should know the chain starts
   at 89.75.
4. [B5_inner.md](B5_inner.md) §5.3 condition 2 calls the ε-conditions "monotone in n". The constants are computed at the
   assumed ε₀, τ₀, and the command `b5_bounds.py` loses its super-solution below `--n0exp` 54 (§3.4) because of ρ_W =
   10¹². B5(1) as certified is therefore not available to ln n₀ = 45 without a new run with a lower radius.
5. `b5_bounds.py` at `--n0exp=45` ends in a Python exception rather than a verdict.

## 6. Reproduce

From `solver/proof`, with `~/venv/bin/python` (python-flint 0.9.0, FLINT 3.6.0, mpmath 1.3.0):

```
python3 hj_probe.py segment
python3 hj_probe.py check                                   # exit 0
python3 hj_probe.py check --mutate=ustar                    # exit 1 (also scale, coef, member)
python3 hj_probe.py report
python3 hj_probe.py route2 45 --dir=OUT                     # closure, --lip, Lemma J; about 4 min
python3 hj_probe.py route2 73.89 --dir=OUT                  # reproduces b8m_lc_K4.log and b8m_lcj.json
python3 hj_probe.py route2 45 --nolip --noj --zb=0.011      # fails on "c lower bound on F"
python3 b5_bounds.py --kappa=0.3 --Z=0.0085 --n0exp=54     # certified; 53 not
```

Raw output: `~/out366j/` of the run that wrote this note (t5 copies it into a folder `I366-hj/` of the raw-data
repository).
