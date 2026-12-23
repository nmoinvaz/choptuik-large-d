# Independent review of `jump.py`, the script that judges lemma 6a(7)'s flow (#360)

**Verdict.** `jump.py` is sound as far as read: no defect in its nine functions (table in 5). A second script that
shares no code with it, `solver/proof/capd_flow/jump_second.py`, gives ρ₆ₐ(7) ≤ 0.148046206504446 from CAPD's log,
against jump.py's 0.148046206504445 (stored: 0.148046206732758). The start set contains the image of the hull in all 51
coordinates (proof in 3). The weights and Λ of the flat estimate are recomputed from their formulas: at the centre of
the parameter box L equals the stored matrix to the last digit (Λ = 0.5001194350939784); over the box Λ is 3.0×10⁻⁸
larger (0.50011999170 against 0.50011996138, ball arithmetic) and ρ₆ₐ(7) = 0.148046219932. Still shared with the stored
proof: B₁ (the hull), lemma S's ball radius, weights and truncation N, and the normalization P₀ = 2F. At M = 5 the stop
and box match the stored proof's and ρ₆ₐ(5) ≤ 0.078947991742 (stored 0.079002193740, −6.9×10⁻⁴ relative). Corrections to
the notes are in 6. Status: *certified* for the inequalities checked here; the flow is CAPD's and is not re-proved.

## 1. Derivation, written before jump.py was opened

Committed at 15:50 UTC (`derivation.md`, sha256 b5fed8df…). capd_flow's state is (P, V, c, w), c = C − δ_ν0; the proof's
is (D, S, C, w), with D = ξP, S = ξ²(V + (1 + iμw)P). Lemma 6a uses ψ(ξ₁) = (0, u_S, u_C, 0) (ψ_D = 0 is the hypothesis,
ψ_w = 0 since y⁺ and y⁻ share ω), and the inverse change gives dP = 0, dV = u_S/ξ₁², dc = u_C. So G = DΦ_cap on the
columns Re S_μ (the 1/ξ₁² is already in c1.txt's D rows) and Re C_ν: G_slow = rows P (8) and c (9), G_fast = rows V (8),
17 columns. One real direction per complex column is enough: the field has no conjugate, so Φ is holomorphic in the
complex unknowns at fixed real w and ∂Φ/∂Im y = i ∂Φ/∂Re y. ρ₆ₐ = Λ/(1 − Λ) max_μ w_v,μ Σⱼ |H_μj| Z^(kⱼ−k)/wⱼ, H =
G_fast G_slow⁻¹, kⱼ − k = 0 for P rows and 1 for c rows. The start set must contain T(hull of B₁ and σ(B₁), ω range).
`jump_second.py cross` confirms the derivation: through these formulas the stored B and CAPD's G overlap in 850 of 850
real entries (842 inside the stored ones); with (1 − iμw) instead, 578 of 850 (exit 1).

## 2. The second implementation

| step | result |
|---|---|
| ρ₆ₐ(7) from CAPD's log (`rho`, Neumann enclosure of G_slow⁻¹ in balls) | 0.148046206504446 (δ = 1.1373×10⁻¹⁰, max \|G_slow⁻¹\| 1.0661765, max \|H\| 10.329008); jump.py 0.148046206504445 |
| control: S rows of B × 5 (`--mutate=S5`) | ρ₆ₐ = 5.4356, exit 1 (the stored `Bscale` gives 5.44) |
| control: shift δ_ν0 dropped (`start --mutate=noshift`) | exit 1, one coordinate (x₄₀, off by 1) |
| control: μ → −μ without conjugation (`start --b1 --mutate=noconj`) | exit 1, 24 of 50 intervals of B₁ ∪ σ(B₁) outside the hull |
| planted truth for the inverse (`invtest`; `--mutate=drop`) | exact inverse inside, exit 0; dropped series loses it, exit 1 |
| flat estimate from its formulas (`flat`, ODE residual 1.6×10⁻⁹³ at z = 0.002) | Λ equal to 16 digits at the centre; `--mutate=sign` and `dropcep` break the residual, exit 1 |
| ρ₆ₐ(7) with my Λ and weights | 0.148046219932 (+9×10⁻⁸ relative to jump.py's; both < 1) |

The shift and the reflection do not enter G (a constant cancels in a difference; σ acts on the hull), so those two
controls live in `start` , where they do enter. My Perron weights differ from the stored ones by up to 31% (weakly
coupled components have ill-determined weights); any positive weights give a valid norm and Λ agrees. Every ρ here is a
rigorous upper bound, not a spread. **Still shared with the stored proof:** B₁ (the hull's source), lemma S's ρ_S, its
weights and N (the stored lemma S run, via `jump_second.py stored` ), and the series' normalization P₀ = 2F
(series_arb.py); lemma S is not redone (Λ moves by 4×10⁻¹³ if ρ_S is set to 0).

## 3. The start set contains the image of the hull

Let H = {y = (D, S, C, ω): |Re yⱼ − Re ŷⱼ| ≤ ρⱼ, |Im yⱼ − Im ŷⱼ| ≤ ρⱼ′, |ω − ω̂| ≤ ρ_w} (hull.json: centre ŷ, radii ρ),
and X₀ = {x′ + C r : x′ ∈ [x], C ∈ [C] entrywise, |rⱼ| ≤ r0ⱼ} (c1.txt; `balance` rescales C's column j by 2⁻ᵉ and r0ⱼ by
2ᵉ, the same set). T(D, S, C, ω) = (D/ξ, S/ξ² − (1 + iμω)D/ξ, C − δ_ν0, ω). **Claim:** T(H) ⊂ X₀.
1. Let y ∈ H and r = y − ŷ (51 reals). Check 1: ρⱼ ≤ r0ⱼ, so |rⱼ| ≤ r0ⱼ.
2. T is affine in (D, S, C) for fixed ω and its only product is ωD. With ε = ω − ω̂ and d = D − D̂:
   T(y) = T(ŷ) + J r + R, J = DT(ŷ), R = 0 in the P, c, ω rows and R_μ = −iμ ε d_μ/ξ in the V rows (exact).
3. Check 2: each of the 99 non-zero entries of J (exact rationals from ŷ) lies in the interval [C_ij], and C lists
   nothing else.
4. Check 3: |Re R_μ| ≤ |μ|ρ_w ρ′_D/ξ and |Im R_μ| ≤ |μ|ρ_w ρ_D/ξ =: eᵢ, and [Tᵢ(ŷ) − eᵢ, Tᵢ(ŷ) + eᵢ] ⊂ [xᵢ].
5. So x′ = T(ŷ) + R ∈ [x] and T(y) = x′ + J r with J ∈ [C], r in the box: a point of X₀ (the parallelepiped, not only
   its coordinate hull). ∎ The 17 columns D of c1.txt are the exact derivative columns (check 4). Check 5 (`--b1`): H ⊇
   B₁ ∪ σ(B₁) and the ω range (2π/1.64389375)(p₁ ± h), with σ(y)_μ = conj(y_−μ).

`jump_second.py start` does checks 1–5 in exact fractions on `m7/hull.json`, `m7/c1.txt`: exit 0, 99 of 99 Jacobian
entries, 16 V coordinates with a remainder (largest 5.17×10⁻²⁸), smallest margin of x over T(ŷ) ± e is 0 (x₄₁ = 0
exactly). With the remainder removed from x (`--mutate=rem0`) 12 of the 16 fail (exit 1); the other four have slack
above e. At M = 5 the same: exit 0 with 75 entries and remainder 5.14×10⁻²⁹; controls exit 1. jump.py's `inside` tests
400 points against the coordinate hull of X₀, a necessary condition only.

## 4. M = 5 (the known case)

The run: M = 5, ξ 0.3 → 0.067 (Z = 0.004489), 102 steps, exit 0, start `m5/` from #103's `A_M2_6a_M5_sub1e-18.json` (A ±
10⁻¹⁸, ω ± 10⁻¹⁸ω∞). The stored value is ρ₆ₐ(5) = 0.0790021937 (`lemmas_M_runs/lemma6a_M5_cert.json`, #413; §4.3, §6.1):
ξ₁ = 0.3 → 0.067, R₊ = 0.08², k = 20, flat estimate over p̂ ± 10⁻⁶. Stop, box, ξ_a, r₊, k and centre match. The weights
are M = 5's (`jump.py weights`, rp 0.08, ξ_a 0.067: Λ = 0.4233267068, as stored).

| | ρ₆ₐ(5) | δ | max \|H\| |
|---|---|---|---|
| jump.py (`rho 5 … --tol=1e-3`; at its default 10⁻⁶ it exits 3) | 0.078947991741935 | 2.405×10⁻⁵ | 10.2596 |
| jump_second.py, same weights | 0.078947991745033 | 2.405×10⁻⁵ | 10.2596 |
| jump_second.py, own Λ 0.42332675306 and weights | 0.078948002704771 | | |
| stored (`lemma6_jump_M.py`, B of #413) | 0.079002193740170 | 5.23×10⁻⁴ | 10.2609 |

CAPD's B is tighter (largest radius 4.36×10⁻⁶ against 5.26×10⁻⁶), so its bound is lower; both are valid. `S5` control:
ρ₆ₐ(5) = 3.39, exit 1. The start check passes with its controls (3).

## 5. jump.py, function by function

| function | verdict | rounding |
|---|---|---|
| `read_box` | sound: ω = (2π/1.64389375)(p₁ ± h) as exact interval product; B₁ read as [m − r, m + r] (arb's printed ball contains the ball) | π enters as [π₅₀, π₅₀ + 10⁻⁵⁰], the first 50 decimals and one unit up: outward |
| `start_set` | sound: T(ŷ), J(ŷ), remainder \|μ\|ρ_w max(ρ_D)/ξ for both parts of a V entry, added to x. My own `start` finds all 99 entries of J inside C | none inside (Fractions); the file writer rounds outward at 70 digits: lower `dec_down` (floor), upper `dec_up` (ceil), C entries (v, v) widened, r0 as ±r widened |
| `columns` | sound: V rows 1/ξ², c rows 1, real direction of each of S (8) and C (9) | none (written outward as above) |
| `to_stored` | sound (used by `compare` and `Bscale` only): S = ξ²(V + (1 + iμw)P), +1 at ν = 0 for a state only; w column zero in B's columns | none: exact interval arithmetic |
| `from_stored` | sound, the inverse of `to_stored` (V = S/ξ² − (1 + iμw)P) | none |
| `inv_enclosure` | sound: R from float64 `inv` (any R is valid), E = I − RG outward, δ ≥ ‖E‖∞ by `abs_up`, ε = δ/(1 − δ) exact, three iterations X ← I + EX each outward, result X R. Planted-truth control `invtest` with `dropE` exists. My own Neumann enclosure gives the same ρ to 3×10⁻¹⁶ (M = 7) | every complex product-sum by `crd`: lower endpoints floor, upper ceil, to 200 bits; δ up |
| `rho` | sound: uses H = G_fast G_slow⁻¹, \|H\| by `abs_up`, wⱼ and Z exact, Λ = mid + rad. Its exit code also demands agreement with the stored ρ within `--tol` (default 10⁻⁶): at M = 5 that fails (exit 3) though ρ < 1 | `abs_up` up; the rest exact Fractions (no division rounding) |
| `abs_up` | sound: max\|re\|² + max\|im\|², ⌈m 4¹⁰⁰⌉, isqrt, +1 unless exact: ≥ √m, step 2⁻¹⁰⁰ | up |
| `rd` | sound: x·2^(200−e) with e from the bit lengths, floor or ceil by the flag, negative x included | by the flag |

Also read, no defect: `hull_of`/`sigma_index` (reflection of the D, S, C blocks with conjugation), `read_log` (the later
line of a repeated tag wins; it does not check that the log's start set is c1.txt: BOX start lies within 2×10⁻³⁸ of x ±
C r0). Three of the author's `rho` controls (`controls_full.txt`) do not fire: `Vscale` (×5 on G_fast) gives ρ = 0.74,
`dropE` 0.148, `slowcol:3` 0.1481 (exit 3). A wrong scale of the V rows up to 6.7 would pass `rho` alone; the overlap
with the stored B pins it (`cross`: 850 of 850, 578 with a wrong sign).

## 6. To correct in the notes

1. §6.2: "400 of 400 points of the stored hull lie in it" is a necessary test (coordinate hulls); cite the proof in 3.
2. F919 says Λ, the weights and the hull are shared. Now Λ and L are recomputed (centre: identical; box: +3.0×10⁻⁸);
   shared are B₁, ρ_S, its weights, N and P₀ = 2F. §6.2's M = 5 row gives no ρ₆ₐ(5): 0.078947991742 (`--tol=1e-3`).
3. §6.2 (H1) quotes lemma S(7) at rp 0.07, but lemma 6a needs R₊ ≥ √2 Z = 0.00552, so rp 0.075 (contraction 0.8521, as
   in the weights record); only the table's row is out of line.

Reproduce: `~/out360j/run_all.sh` (raw `I360-sprite-j/`); every command and its exit code is in `logs/`.
