# LOW_D_FORM_S: is there a low-D analogue of form S? (#1153)

Form S writes each field at large D as e^{nS} A, with S from the leading large-n balance, so that A needs a series
order that stops growing with D ([FACTORED_FORM_S.md](FACTORED_FORM_S.md) 1–2). This note asks the same of the low-D
end. It uses ε = D − 3 = n − 1 throughout. The data are the nine converged M 320 tilted states of the #1153 walk,
from D 3.043 to 3.01090625. Three M 320/M 384 pairs come from the raw-data repository (section 1). The scripts are in
`solver/lowd_form/`, with commands in section 11. The status words are AGENTS.md's.

## Verdicts

- **No exact analogue of form S.** What grows as D → 3 is a complex singularity of the centre field that approaches
  the real τ axis. It is not a mode with a large exponent.
  - The centre slope p₁ carries a simple pole pair at θ_r ± iβ. θ_r = 1.933–1.939 rad does not move.
  - β = 0.1588 √ε, with a largest residual of 1.1×10⁻⁴. The prefactor exponent γ lies between −0.037 and −0.027
    over the nine states, where a simple pole has 0. Numerical evidence, section 2.1.
  - At the light cone the exponents stay O(1) as ε → 0 (checked symbolically, section 3, check 6). So nothing
    there plays form S's u^N.
- **The leading-order balance gives two limit problems.** Both are checked symbolically against solver/dss.py.
  - The metric in B = (n − 1)a² is an exact rewriting, and its right-hand sides are polynomials in ε. On the states
    B is O(1) outside x_in ≈ 0.004. At the light cone B_h = 0.2326 + 0.5697 √ε. So the outer region has a regular
    limit with gravity still coupled, c_x = cB/x. Numerical evidence for the limit.
  - Where B ≪ 1 (x ≲ 0.004), the scalar obeys exactly the flat 2+1 radial wave equation in (T, r). T is the
    central optical time, dT = c₀ dt.
  - Its regular solution with a complex centre singularity, φ = ln(u + √(u² − r²)) with u = T* − T, has a simple
    pole at r = 0 and inverse square roots at u = ±r.
  - The states show both: γ ≈ 0 at the centre, and γ = −0.34 to −0.59 on the three inner nodes x = 0.00125–0.005
    over the nine states (−0.56 to −1.20 at the crossover node 6.25×10⁻⁴). β there is the centre's within 10%.
- **The pulse narrows in x like ε^{0.72–0.77}.** Its x-width is w_x = c₀(θ_r)β/ω, the optical-time width that the
  2+1 point source keeps in r. It falls from 8.3×10⁻⁴ (D 3.043) to 2.9×10⁻⁴ (D 3.0109).
  - Its height max |p₁| grows like ε^{−0.76}.
  - The pole's coefficient grows only like ε^{−0.29} to ε^{−0.20}, and |F₁| like ε^{−0.32} to ε^{−0.26}.
- **The form that follows** (section 5) is a constant factor, not a change of scaling. None of the three parts
  changes the law that the centre needs M ∝ ε^{−1/2} for a fixed accuracy.
  - (a) B in place of a.
  - (b) The τ-map fixed by the inner balance, dσ/dθ = c₀(θ)/⟨c₀⟩. β on k 21–121 rises 2.18× at D 3.043
    (0.0326 → 0.0712) and 2.44× at D 3.011 (0.0164 → 0.0400). That is the stretch c₀(θ_r)/⟨c₀⟩ at the pulse,
    2.14 and 2.35, within 4%. This is one member of #1033's τ-map family, with no fitted parameter.
  - (c) A zonal band limit. Only p at x ≤ 0.01 and m at x ≤ 0.0025 carry a band of high harmonics that is
    converged in M.
  - (d) Subtracting the leading pole pair (Boyd's imbricate form) gains only 1–2 decades at the same β
    (section 5.3).
- **Beyond x 0.02 the top band of every field is not the solution's** (`bands.py`, section 2.4).
  - At fixed harmonic k = 21–319, M 320 and M 384 differ by 4.2, 5.3 and 8.3 times the M 384 value in m_h (median
    over k), at D 3.016, 3.022 and 3.043.
  - M 320's band is 4.0, 5.1 and 8.3 times M 384's. That is close to e^{64β} = 3.6, 4.5 and 8.1, the fall of the
    centre's spectrum between the two grids' top harmonics.
  - p₁ and p at x ≤ 0.01 agree to 0–3% (median). The planted copy reads converged, and its ×5 control reads not
    converged.
- **The horizon series' radius at finite M is set by the highest harmonic present.** It is not the solution's
  radius (section 4).
  - Low-passing m_h and a_h to k ≤ K gives R·K = 8.2–8.5 for each K tested from 121 to 319 (121, 161, 241, 319) at
    D 3.011, with R 0.0257 → 0.0872 as K falls 319 → 81. It reads the same for windows ending at orders 90–250.
  - A same-norm change in the low band leaves R unchanged (the control).
  - **R falls with M** (0.0341 → 0.0320 at D 3.022). My registered prediction P1 said the opposite, and it failed.
  - So the stored states do not measure the true radius. The reading "true radius ∝ √(D − 3)" is not supported,
    and it is not excluded either.
- **For hp** (section 4.3):
  - The node at u₀/2 and a low-pass to K = M/2 both bring u₀/R from 0.97 to about 0.49 at D 3.011, M 320.
  - The node changes no equation. The low-pass changes the horizon rows.
  - Neither one's cost to Δ was measured. That needs solves (section 8, T4).

## 1. Data and conventions

- **The nine states.** `spec/D<D>.npz`, the M 320 rows of hp/data/delta_tilted_lowD.csv, extracted from the
  raw-data repository (section 11 gives the command; each file's hash matches its raw file):
  - 3.043 `I1153-dh610/pilot/pilot_D3.0430_M320.npz`, 3.035 `I1153-dh610/pilot/p5x_D3.0350_M320.npz`,
    3.03 `I1153-dh610/pilot/p5y_D3.0300_M320.npz`, 3.02 `I1153-macm3/nh/nh_D3.0200_M320.npz`.
  - 3.016 `I1153-dh610/nh/nh_D3.0160_M320.npz`, 3.013 `I1153-dh610/nh/D3.0130/nh3130_D3.0130_M320.npz`,
    3.0115 `I1153-mm5/seeds/nh3115f/nh3115f_D3.0115_M320.npz`, 3.011 `I1153-dh610/nh/D3.0110f/nh3110f_D3.0110_M320.npz`.
  - 3.01090625 `I1153-mm5/frontier/D3.01090625cg/nh31090625cgr_D3.010906_M320.npz`.
  - The state is zh + zl. Layout: centre p₁, c₀ (M each); 4M per node (p, m, a, c on the half grid); m_h, a_h; Δ.
  - θ ∈ [0, π) is the half grid, θ = ωτ with ω = 2π/Δ.
  - Odd harmonics come from `rfft([f, −f])/M`, even ones from `rfft([f, f])/M`.
  - Nodes: 7.85×10⁻⁵, 1.57×10⁻⁴, …, 0.005, 0.02, …, 0.975. The 3.043 state has 0.01 in place of 7.85×10⁻⁵.
- **The M 320/384 pairs.** These come from the raw-data repository too, extracted the same way:
  - D 3.043: `I1153-dh610/pilot/pilot_D3.0430_M{320,384}.npz`.
  - D 3.022: `I1153-dh610/march/mq_D3.0220_M320.npz` and `I1153-dh610/rn384/rn384_D3.0220_M384.npz`.
  - D 3.016: `I1153-dh610/nh/cont384j/D3.0160/cj30160_D3.0160_M384.npz`, against
    `spec/D3.016.npz`.
  - Δ(320) − Δ(384) is 1.04×10⁻¹⁰, 2.73×10⁻⁸ and 2.79×10⁻⁷ at D 3.043, 3.022 and 3.016.

## 2. Measurements

`scaling.py measure` (its rows are solver/data/lowd_form_scaling.csv). Its planted spectra are pole pairs at β 0.0173
and 0.033 and an inverse square root at β 0.02, with relative noise 10⁻⁶ and a flat floor of 10⁻⁴ above k 241. They read
β to 0.1%, γ to 0.001 and θ_r to 10⁻⁴. `--mutate=gamma` plants γ −1/2 where 0 is expected, and the check fails (exit 1).
With a (1 ± 3/k) correction on the pole the fit is biased by γ ±0.07 and β ∓3% (information). That bias is the size of
the spread between this fit and F662's.

### 2.1 The centre pulse

Fit window k 41–161, with ln|F_k| = c + γ ln k − βk. cpole is |F_k| e^{βk} over the window. "top" is the largest
|F_k| at k > 0.9M against |F₁|. w_x = c₀(θ_r)β/ω.

| D | Δ | β | γ | θ_r | max \|p₁\| | cpole | \|F₁\| | top | c₀(θ_r) | stretch c₀(θ_r)/⟨c₀⟩ | w_x |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 3.043 | 2.4304 | 0.03273 | −0.037 | 1.933 | 692 | 73.9 | 166.1 | 2.4×10⁻⁵ | 0.0657 | 2.14 | 8.3×10⁻⁴ |
| 3.035 | 2.3611 | 0.02963 | −0.034 | 1.935 | 828 | 80.6 | 181.3 | 5.6×10⁻⁵ | 0.0627 | 2.16 | 7.0×10⁻⁴ |
| 3.03 | 2.3133 | 0.02748 | −0.032 | 1.936 | 942 | 85.5 | 192.6 | 1.0×10⁻⁴ | 0.0608 | 2.19 | 6.2×10⁻⁴ |
| 3.02 | 2.2033 | 0.02247 | −0.029 | 1.938 | 1283 | 97.2 | 221.5 | 3.7×10⁻⁴ | 0.0568 | 2.25 | 4.5×10⁻⁴ |
| 3.016 | 2.1522 | 0.02007 | −0.029 | 1.938 | 1488 | 103.0 | 236.8 | 7.1×10⁻⁴ | 0.0552 | 2.29 | 3.8×10⁻⁴ |
| 3.013 | 2.1103 | 0.01806 | −0.027 | 1.939 | 1753 | 108.0 | 250.5 | 1.2×10⁻³ | 0.0539 | 2.32 | 3.3×10⁻⁴ |
| 3.0115 | 2.0880 | 0.01688 | −0.032 | 1.939 | 1928 | 109.9 | 258.3 | 1.7×10⁻³ | 0.0532 | 2.34 | 3.0×10⁻⁴ |
| 3.011 | 2.0803 | 0.01650 | −0.032 | 1.939 | 1995 | 110.9 | 261.1 | 1.7×10⁻³ | 0.0530 | 2.35 | 2.9×10⁻⁴ |
| 3.01090625 | 2.0789 | 0.01643 | −0.032 | 1.939 | 2008 | 111.1 | 261.6 | 1.6×10⁻³ | 0.0529 | 2.35 | 2.9×10⁻⁴ |

- **The pulse is a simple pole pair at a fixed θ_r.** γ stays within 0.04 of 0 and θ_r moves by 0.006 rad.
- **The grid cannot hold it near D 3.011.** At D 3.011, β = 1.7 grid spacings (π/320 = 0.0098). Its top harmonic
  is 1.7×10⁻³ of the first, so M 320 does not resolve it.
- **The band is still converged.** At D 3.016 M 320 and M 384 agree in p₁'s band k 21–319 to 3% (median, section
  2.4).

### 2.2 The inner zone

p at each inner node, same fit. In the 2+1 point source two branch points split off the centre's pole once r exceeds
the optical width, γ goes from 0 to −1/2, and the distance to the real axis is unchanged.

| x | γ (D 3.043) | β (D 3.043) | γ (D 3.011) | β (D 3.011) |
|---|---|---|---|---|
| 0 (p₁) | −0.04 | 0.0327 | −0.03 | 0.0165 |
| 7.85×10⁻⁵ | — | — | 0.023 | 0.0175 |
| 1.57×10⁻⁴ | 0.03 | 0.0342 | 0.14 | 0.0202 |
| 3.13×10⁻⁴ | 0.18 | 0.0380 | 0.185 | 0.0249 |
| 6.25×10⁻⁴ | −0.56 | 0.0333 | −1.12 | 0.0099 |
| 1.25×10⁻³ | −0.59 | 0.0309 | −0.40 | 0.0167 |
| 2.5×10⁻³ | −0.56 | 0.0313 | −0.49 | 0.0160 |
| 5×10⁻³ | −0.50 | 0.0337 | −0.51 | 0.0181 |

- **The crossover lies between x 3.1×10⁻⁴ and 6.3×10⁻⁴ at both D.** It is the same order as w_x, 2.9–8.3×10⁻⁴.
  The node spacing (a factor 2) cannot resolve its ε dependence.
- **The fits near the crossover are poor.** At 6.25×10⁻⁴ the two branch points are about a pulse width apart, and
  the fit's model of one singularity is wrong there. Read those rows as information only.

### 2.3 Lapse and metric

B = εa², ⟨·⟩ the τ-mean. x_in is where ⟨B⟩ first reaches 0.1, log-interpolated between nodes. The floor is the rms of
m's odd harmonics k > 61 at x 0.5 against |F₁| there.

| D | c₀ min | c₀ max | max B (at node 0.02) | ⟨B⟩ at 0.975 | εa_h² | x_in | floor |
|---|---|---|---|---|---|---|---|
| 3.043 | 0.0115 | 0.0713 | 3.96 | 0.353 | 0.352 | 0.00482 | 3.7×10⁻⁷ |
| 3.035 | 0.0105 | 0.0684 | 3.75 | 0.340 | 0.339 | 0.00479 | 1.2×10⁻⁶ |
| 3.03 | 0.0098 | 0.0665 | 3.42 | 0.332 | 0.331 | 0.00472 | 2.7×10⁻⁶ |
| 3.02 | 0.0082 | 0.0625 | 2.65 | 0.313 | 0.312 | 0.00445 | 1.8×10⁻⁵ |
| 3.016 | 0.0075 | 0.0609 | 2.35 | 0.305 | 0.304 | 0.00430 | 4.2×10⁻⁵ |
| 3.013 | 0.0069 | 0.0596 | 2.14 | 0.299 | 0.298 | 0.00417 | 8.8×10⁻⁵ |
| 3.0115 | 0.0066 | 0.0589 | 2.04 | 0.295 | 0.294 | 0.00410 | 1.3×10⁻⁴ |
| 3.011 | 0.0065 | 0.0586 | 2.00 | 0.294 | 0.293 | 0.00408 | 1.5×10⁻⁴ |
| 3.01090625 | 0.0064 | 0.0586 | 2.00 | 0.294 | 0.293 | 0.00407 | 1.6×10⁻⁴ |

- **The heuristic "(D − 3)a² of order one" holds** in the sense that B is O(1) over 0.005 ≲ x ≤ 1.
  - B goes from ε at the centre to 2–4 at x 0.02, and to 0.29–0.35 at the light cone.
  - B's largest node value falls like 19.1 √ε. The τ-mean of εa_h² at the light cone fits 0.2326 + 0.5697 √ε over
    0.104 ≤ √ε ≤ 0.207, so it tends to a limit near 0.23. Numerical evidence.
- **The lapse at the centre is small** and varies six- to ninefold over a period (c₀ max/min 6.2 at D 3.043, 9.1 at
  D 3.011). That is what makes the optical time T, not τ, the inner problem's clock (check 4).

### 2.4 Is the high band the solution's?

`bands.py`: median over k 21–319 of |F_k(M 320) − F_k(M 384)| / |F_k(M 384)|, at the same harmonic k. It reads
converged below 0.2 and not converged above 1. Its planted copy (one state against itself with 10⁻³ changes) reads
1.1×10⁻³, and the control (the copy's window ×5) reads 4.0, not converged (exit 1).

| field | D 3.016 | D 3.022 | D 3.043 |
|---|---|---|---|
| p₁ | 0.03 | 0.01 | 0.00 |
| p at 0.0025 | 0.02 | 0.01 | 0.00 |
| p at 0.005 | 0.01 | — | 0.00 |
| p at 0.01 | 0.01 | — | 0.00 |
| m at 0.0025 | 0.27 | — | 0.03 |
| m at 0.005 | 1.66 | — | 0.46 |
| m at 0.01 | 1.66 | — | 0.93 |
| p, m at 0.02 | 3.92, 3.80 | — | 6.92, 6.78 |
| p at 0.05 | 4.10 | — | 7.94 |
| p at 0.5 | 4.22 | — | 8.30 |
| m at 0.5 | 4.22 | 5.30 | 8.29 |
| m at 0.975 | 4.20 | 5.30 | 8.28 |
| m_h | 4.20 | 5.30 | 8.28 |
| \|F(320)\| / \|F(384)\| in m_h | 4.02 | 5.09 | 8.29 |
| e^{64β} | 3.62 | 4.53 | 8.13 |

- **Converged:** p up to x 0.01 and m up to x 0.0025. The pulse is real there.
- **Not converged:** every field from x 0.02 to the light cone, and m from 0.005. There, M 320's band exceeds
  M 384's by about e^{64β}.
- **Reading.** The band beyond 0.02 is an error proportional to the centre spectrum at the grid's top harmonic. That
  is the image of the unresolved centre pulse. The mechanism, aliasing in the pointwise products, is *inferred*.
- **How the check could have failed.** It fails for a band that is the solution's: the inner rows show that it can
  read converged.
- **What it cannot give.** The outer solution's true band lies below M 384's error and is not measured. In m_h,
  k 1 and k 11 agree between M 320 and M 384 to 2% or better at all three D, with |F₁₁| = 2.1–2.4×10⁻⁴. From k 21 on,
  the two differ by about their own size: 10^−4.46 against 10^−5.15 at D 3.016, 10^−6.59 against 10^−6.79 at D 3.043.
  So the true outer band past k 11 is not measured.

### 2.5 Power laws

y ∼ ε^q by least squares in logs. The fit over all nine states comes first, then over the five closest to D 3, on
ε 0.0109–0.043 (a factor 3.9). The ± between the two is a spread over fit choices, not an error bar.

| y | q (nine) | q (five) |
|---|---|---|
| β | +0.504 | +0.525 |
| max \|p₁\| | −0.764 | −0.782 |
| cpole | −0.288 | −0.195 |
| \|F₁\| | −0.324 | −0.260 |
| c₀ min | +0.419 | +0.402 |
| c₀ max | +0.138 | +0.100 |
| c₀(θ_r) | +0.152 | +0.109 |
| w_x | +0.768 | +0.724 |
| max B | +0.525 | +0.425 |
| εa_h² | +0.131 | +0.101 |
| x_in | +0.133 | +0.141 |

- **The exponents drift** for cpole, |F₁| and both of B's, so those quantities do not follow a power law.
  - εa_h² fits B₀ + b√ε with a largest residual of 1.1×10⁻³ (a finite limit).
  - |F₁| was read as logarithmic in [LOW_D.md](LOW_D.md) §21.
- **β fits b√ε** with an intercept of −1×10⁻⁴.

## 3. Derivations (`derive.py`, checked symbolically)

Each check exits non-zero when it fails. Each has a mutation that makes it fail: all six were run, and each fired
(exit 1).

| # | Check | Against | Mutation (fires) |
|---|---|---|---|
| 1 | x B_x = B(p² + m² − B + ε), x c_x = c(B − ε), for B = εa² | dss.py's docstring equations (sympy, difference 0) and `DSS.rhs` at random states (largest relative difference 3.1×10⁻¹⁶) | + ε dropped |
| 2 | x W_x = ε − (p² + m² + ε)W for W = 1/a², linear in W | the same equations | εW dropped |
| 3 | B form's right-hand sides polynomial in ε; at ε = 0: x B_x = B(p² + m² − B), x c_x = cB | — | B = a² (leaves 1/ε) |
| 4 | at n = 1, c = c₀(τ): p = r(φ_r + φ_T), m = r(φ_r − φ_T) of any solution of φ_TT = φ_rr + φ_r/r, r = xe^{−τ}, t = −e^{−τ}, dT/dt = c₀, satisfy the p and m equations exactly | dss.py's p, m equations | the 3+1 wave equation |
| 5 | φ = ln(u + √(u² − r²)), u = T* − T, solves the 2+1 equation; it is the mean over directions of its centre value ln 2u (mpmath, 1.97×10⁻³¹ at 30 digits); φ_T = −1/√(u² − r²): a simple pole at r = 0, inverse square roots at u = ±r | — | the 3+1 equation |
| 6 | p ∼ u^s e^{ikθ} at u = 1 − x: s = −1 + (n/2 − iωk)/(1 − G₁), G₁ = εa_h² − ε | form S's exponent (N − 1 + g − iλ)/(1 − g) (equal); [LOW_D.md](LOW_D.md) §6's −1/2 − iωk at n = 1, B_h = 0 (equal) | n in place of n/2 |

What they say:

- **Two limits, two answers.** ε → 0 at fixed a decouples the matter (c_x = 0): that is [LOW_D.md](LOW_D.md) §6's
  n = 1 statement, and Ecker et al.'s leading order (section 7). The states are not near that limit outside x_in,
  where B = εa² = O(1). At fixed B the limit system keeps gravity, with no small parameter: x B_x = B(p² + m² − B),
  x c_x = cB, and the p, m equations with G = cB and n/2 = 1/2.
- **The inner zone is free 2+1 wave propagation.** With B ≪ 1 the metric drops out of the p and m equations, and c
  is x-independent to O(B). The scalar then propagates freely in (T, r), with T the central optical time. τ enters
  only through T, which is why the optical-time map of section 5.2 is the inner problem's own clock.
- **The pulse's local form is known.** It is the regular 2+1 solution with a complex centre singularity, the time
  form of a complex source point (Deschamps 1971; section 7). It accounts for the measured γ = 0 at the centre and
  γ = −1/2 off it.
  - Why its singularity approaches the real axis like √ε is not derived here. The data put it at a fixed θ_r, where c₀
    is 0.90–0.92 of its maximum.
- **The light cone has nothing like form S's u^N.** At ε → 0 its exponent is s → −1 + (1/2 − iωk)/(1 − B_h). With
  B_h → 0.23 that has Re s = −0.35, a fixed number. At large D the same formula grows linearly in n (it is form S's
  exponent, check 6): that is the fast mode form S factors. So a light-cone factor e^{nS} has no low-D counterpart.
  The p row's j = 0 coefficient 1 − G₁ − n/2 → 1/2 − B_h ≈ 0.27 also stays away from zero.

## 4. The light cone and the horizon series

### 4.1 What a separate agent's data and mine show

The radius is from `horizon_floor.py`: the root test E2 of hp/horizon_radius.py on orders 210–250, ks 250, u₀ 0.025.
Its t_k is the largest term over the τ points, per field and over all fields. The stored values reproduce that
agent's (0.0257 against 0.0256 at D 3.011, 0.0330 at 3.02, 0.0481 at 3.043).

| state | R stored | R, m_h and a_h low-passed to k ≤ 161 | ratio | R × 319 or 383 |
|---|---|---|---|---|
| D 3.043, M 320 | 0.0481 | 0.0900 | 1.87 | 15.3 |
| D 3.022, M 320 | 0.0341 | 0.0668 | 1.96 | 10.9 |
| D 3.022, M 384 | 0.0320 | 0.0747 | 2.34 | 12.3 |
| D 3.02, M 320 | 0.0330 | 0.0643 | 1.95 | 10.5 |
| D 3.011, M 320 | 0.0257 | 0.0519 | 2.02 | 8.2 |

**R is set by the top harmonic present.** At D 3.011 the cut K sets R as follows:

| K | 81 | 121 | 161 | 241 | 319 (stored) |
|---|---|---|---|---|---|
| R | 0.0872 | 0.0701 | 0.0519 | 0.0342 | 0.0257 |
| R·K | 7.1 | 8.5 | 8.4 | 8.2 | 8.2 |

- **The rate is geometric, not an entire function's hump.** Windows ending at orders 90, 130, 170, 210 and 250 read
  0.0254–0.0262 on the stored data.
- **The control holds.** `--mutate=lowband` puts the removed band's norm into harmonics 3–11, and R stays at 0.0257.
- **The removed band is small.** It is 1.3×10⁻³ of m_h's 2-norm and 1.4×10⁻⁵ of a_h's.

**Registered before these runs (01:45 UTC), with their outcomes:**

| # | Prediction | Outcome |
|---|---|---|
| P1 | R(M 384) − R(M 320) at D 3.022 between +0.003 and +0.010 (a pole law R = R₀ + b ln(1/floor), fitted on a separate agent's nine R) | **failed**: −0.0021 |
| P2 | at D 3.011, R(K 121) ≥ R(K 161) | passed: 0.0701 against 0.0519 |
| P3 | R(K 161) ≥ 1.5 R(stored) at D 3.02 and 3.043 | passed: 1.95 and 1.87 |

A separate agent found the same direction as P1's failure at D 3.016: 0.0302 at M 320, 0.0280 at M 384, from its
message (not a file here). P1 assumed that the band's size sets R. The R·K law replaces it: with more harmonics
present R falls, even though M 384's band is smaller at every k.

### 4.2 Two readings, and the check between them

- **(i) The separate agent's reading.** The pulse's complex τ singularities carry into complex u near the light cone,
  so the true radius narrows like √(D − 3) and finite M overestimates it.
- **(ii) This note's reading.** The band that sets R at finite M is not the solution's, by the fixed-k check of
  section 2.4. That check can fail: it reads converged for the inner fields.

(ii) is supported over (i)'s premise, that the band in m_h is the solution's content. Neither reading measures the
true radius, which needs the true band. That agent's R/√(D − 3) ≈ 0.23–0.25 at M 320 (its message) is the law
R·K_top = C(D) with C/√ε = 74–78: C is 8.2 at D 3.011 and 15.3 at 3.043 (arithmetic on the table of 4.1). Why C
scales like √ε is open.

The two checks share the kernel's series routine (`Solver.series`) and the E2 estimator, which hp/horizon_radius.py
tests on planted series (its selftest). They differ in the data: the M 384 states come from dh610.

### 4.3 What this implies for hp

At finite M, the horizon series summed at u₀ converges only while K_top < C/u₀. Here K_top is the highest harmonic
in the horizon data, and C ≈ 8 at D 3.011 (M 320) and about 12 at D 3.022 (M 384). Raising M at fixed u₀ makes it
worse. At D 3.011, M 320 sits at u₀/R = 0.97, and the last term at order 250 is 2×10⁻³. The separate agent saw the
residual's top-band share sit in the horizon block at D 3.010890625.

| fix | effective u₀/R at D 3.011, M 320 | changes the equations? | cost | Δ's accuracy |
|---|---|---|---|---|
| node at u₀/2 = 0.0125 (a separate agent's `node_half.py --side horizon`) | 0.49 | no: same discrete problem, one more segment | one node (4M unknowns) and the Taylor steps over 0.975–0.9875 | unchanged, to the series' summation error (to be confirmed by T4) |
| low-pass of m_h, a_h to k ≤ M/2 | 0.48 (R 0.0519) | yes: the horizon rows' top band must be dropped or pinned, as the freeze does for p | rows/unknowns projection | not measured. The band removed is error, not solution (section 2.4), so the change should be of the size of the M-error (2.7×10⁻⁸ in Δ at D 3.022), *inferred* |
| raise ks | none: R does not grow with the order | no | — | — |

- **Prefer the node.** It changes no equation, and the R·K law says it holds until K_top reaches C/(u₀/2), about
  650 harmonics at D 3.011.
- **The low-pass treats the cause where it shows.** It is the cheaper option only if the horizon rows are
  projected, and it needs its own check (section 8, T4).
- **Neither fixes the band itself.** That band is the M-error of the outer solution, and the outer floor grows 420×
  from D 3.043 to 3.0109 at M 320 (table 2.3). It also costs Taylor steps. The segments from x 0.02 outward hold 604
  of 2543 steps at D 3.02 and 2027 of 4584 at D 3.011 (the plans in the states' meta). The planner sizes steps by
  coefficients that include that band (*inferred*).

**Δ's M-error at the frontier, a rough estimate** (`pulse_forms.py dmerr`, three pairs; an extrapolation, not an
error bar):

| pair | outer floor at M 320 | \|Δ(320) − Δ(384)\| |
|---|---|---|
| D 3.043 | 3.73×10⁻⁷ | 1.04×10⁻¹⁰ |
| D 3.022 | 1.17×10⁻⁵ | 2.74×10⁻⁸ |
| D 3.016 | 4.21×10⁻⁵ | 2.79×10⁻⁷ |

- |ΔΔ| goes like the floor to the power 1.66. Extrapolated to the M 320 floors, it gives 8.7×10⁻⁷ at D 3.013,
  2.1×10⁻⁶ at 3.011 and 2.2×10⁻⁶ at 3.01090625.
- hp/data/delta_tilted_lowD.csv marks these rows resolved = 0, and they should be read that way.

## 5. The proposed low-D form and what it gains

### 5.1 B (or W) for the metric

Replace a by B = (n − 1)a² as the node unknown, a_h by B_h, and the centre value a = 1 by B = ε (checks 1 and 3).
- Exact, with every unknown O(1). a_h = √(B_h/ε) grows like ε^{−1/2}; B_h has a limit.
- The x B_x recursion has one product fewer than 2xa_x's a³.
- W = 1/a² makes the a equation linear for given p, m (check 2). Form S already carries 1/a² as a slaved field at
  large D (hp/src/form_s.rs).
- Gain: unknowns and rows of size O(1) in place of a's ε^{−1/2}. The change of unknowns is nonlinear, so Newton's
  iterates change too; whether they converge faster was not measured. No gain in modes.

### 5.2 The optical-time map

dσ/dθ = c₀(θ)/⟨c₀⟩. Check 4 says the inner problem depends on τ only through T = ∫c₀ dt. `pulse_forms.py tmap`
resamples p₁ at uniform σ by the stored state's trigonometric interpolant and fits its spectrum on k 21–121. Its
planted pulse (β 0.06 in σ, under dσ/dθ = 1 + 0.5 cos 2θ) reads 0.06000, and the control (the map skipped) reads
0.041 and fails.

| state | β uniform | β optical time | ratio | stretch c₀(θ_r)/⟨c₀⟩ |
|---|---|---|---|---|
| D 3.043, M 384 | 0.0326 | 0.0712 | 2.18 | 2.14 |
| D 3.043, M 320 | 0.0326 | 0.0711 | 2.18 | 2.14 |
| D 3.03 | 0.0274 | 0.0607 | 2.21 | 2.18 |
| D 3.02 | 0.0224 | 0.0507 | 2.27 | 2.25 |
| D 3.016 | 0.0200 | 0.0461 | 2.31 | 2.28 |
| D 3.011 | 0.0164 | 0.0400 | 2.44 | 2.35 |

- **The gain in β is the stretch at the pulse**, within 4%. The mapped fits have |γ| ≤ 0.03, so the pulse stays a
  simple pole pair in σ.
- **Past k ≈ 140 the mapped spectrum steepens or flattens.** That is the resampling's limit: the uniform state holds
  nothing past its own grid. So the mapped β is read only on k 21–121.
- **The gain is #1033's.** [LOW_D_SPEEDUP.md](LOW_D_SPEEDUP.md) Step 5's results measured 2.0–2.4× fewer modes at
  D 3.04–3.05, with an arctan map of L 0.3–0.4. This map is one member of that τ-map family, with its shape fixed by
  the inner balance instead of fitted.
- **It does not change β ∝ √ε**, so M ∝ ε^{−1/2} stays.
- **On the 22-node walk states W2–W66** (D 3.0108–3.0088, #1302),
  `pulse_forms.py tmap ... --csv=hp/data/tmap_walk_lowD.csv` reads a ratio of 2.45–2.69 against a stretch of 2.35–2.39.
  The mapped γ rises from 0.02 to 0.15, so below D 3.011 the mapped pulse is no longer a simple pole pair and the gain
  exceeds the stretch by up to 13%.
- **This reads the centre pulse only.** The grid is shared by every node, and the outer nodes carry the pulse at
  other θ (`tau_map_study.py`, W56: phase 1.65–3.07 and 0.20–1.89 from node 7 to 22). The uniform M 320 state needs
  319–320 modes at every eps from 10⁻⁴ to 10⁻¹², so the stored states cannot show what a mapped grid saves for the
  whole state. #1302's mapped solves at W56 measure that.

### 5.3 Factoring the pulse (Boyd's imbricate form)

The periodized pole pair, Σ_j (−1)^j/(θ − θ* − jπ) = 1/sin(θ − θ*), has Fourier coefficients exactly geometric in k.
`pulse_forms.py prony` fits one and two geometric terms to p₁'s odd harmonics on k 41–161 by Prony's method and reads
the remainder. Its planted pole pair leaves 1.3×10⁻⁶ of |F_k| (bound 10⁻⁵). The control, an inverse square root in
its place, leaves 0.38 and fails. log₁₀ |F_k| and the remainder:

| state | k | 41 | 81 | 121 | 201 | 281 |
|---|---|---|---|---|---|---|
| D 3.043, M 384 | \|F_k\| | 1.30 | 0.72 | 0.14 | −1.00 | −2.14 |
| | one pair | −3.39 | −1.60 | −1.45 | −2.11 | −2.96 |
| | two terms | −3.97 | −3.04 | −2.85 | −2.92 | −3.47 |
| D 3.02, M 320 | \|F_k\| | 1.60 | 1.20 | 0.81 | 0.01 | −0.94 |
| | one pair | −2.36 | −1.03 | −0.77 | −1.49 | −1.34 |
| D 3.011, M 320 | \|F_k\| | 1.76 | 1.48 | 1.18 | 0.57 | −0.17 |
| | one pair | −0.63 | −0.12 | −0.02 | −0.47 | −0.43 |

- **The remainder is 1–2 decades below |F_k| and falls more slowly.** At D 3.043 it sits 2.3 decades below |F_k| at
  k 81 and 0.8 at k 281, and at D 3.011 1.6–1.0 decades on k 81–161. A correction k^q e^{−βk} with the same β and
  q > 0 would do that (*inferred*). The second term's β is 0.08 at D 3.043, and at D 3.011
  it is 0.41 with a remainder of 10^7.4 at k 1, so it is not a solution feature there.
- **The singularity carries corrections at the same place.** They come from the O(x/c₀), O(B) and O(ε) terms of the
  inner problem (*inferred*).
- **The gain is small.** At D 3.043 one and a half decades save about ln(10^1.5)/β ≈ 100 of the ln(10^14)/β ≈ 1000
  harmonics that 10⁻¹⁴ needs (arithmetic). Factoring further would need the inner solution's singular expansion term
  by term, in (θ, x).
- **Not recommended.**

### 5.4 Zonal band limit

Only the inner zone holds a converged slow band (section 2.4).
- **The proposal.** Pin the harmonics k > K_out of every field at every node x ≥ x_split ≈ 0.02 and of m_h, a_h, and
  drop the matching rows of those harmonics. That keeps the dropped and pinned counts equal.
  - At the interface the incoming p band is set to zero and the outgoing m band is absorbed: a band-transparent
    interface.
  - This counts out: per outer node and segment 4 n_top rows and unknowns; at the horizon 4 n_top rows against
    2 n_top (m_h, a_h) unknowns. The interface's p rows are kept, and n_top more rows are freed by the absorbed m.
  - The bookkeeping must be checked in code (T0).
- **Estimated gain** (*estimate*, arithmetic on the step counts of 4.3). The segments from x 0.02 outward hold 24%
  (D 3.02) to 44% (D 3.011) of the Taylor steps. With K_out = M/4 their products shrink 16–64×, for about 1.3–1.7× per
  residual; the horizon's LUs are not counted. The horizon wall goes, and so may the outer step growth.
  - The true outer band is measured only up to k 11 (section 2.4), so K_out ≈ 64 is a first guess, not a result.

## 6. What hp would need

- **B form.** A model option: node field a → B (Taylor recursion of x B_x = B(p² + m² − B + ε)), centre series with
  B(0) = ε, horizon data B_h, and the horizon recursion's a rows in B.
  - hp/src/form_s.rs has the 1/a² recursion at large D. It names 1/a² B: that is this note's W, not its B.
  - multishoot is unchanged.
- **Optical-time map.** #1033's τ-map path (D_τ = diag(1/g′)D_θ, the phase weights), with g′ = c₀/⟨c₀⟩ from the last
  converged state, fixed during a point's Newton solve.
- **Zonal band limit.** Multishoot's projected rows (the freeze's `project_rows`), applied per node from x_split
  outward to all four fields, and to m_h, a_h, with the interface condition of 5.4.
  - The freeze as it stands pins p₁'s top band to zero. At low D that would remove the real pulse: section 2.4 shows
    p₁'s band converged. So the freeze must not be used at the centre here.

## 7. Literature read (this session)

| Work | What was read | What it contains, for this note |
|---|---|---|
| Ecker, Ecker, Grumiller & Jechtl, *Critical spacetime crystals in continuous dimensions*, arXiv:2602.10185 (SciPost Phys. 20, 176, 2026) | HTML v1 §5.1 and §6.2, through a fetch tool's extract (the quotes are its wording and may differ from the paper's) | §6.2.1: D = 3 + ε, at leading order the matter decouples and is solved mode by mode; a Fuchsian ODE with regular singular points x = 0, ±1; the centre-regular solution diverges at the SSH like (1 − x)^{−1/2−ik̂} times 1/cosh(k̂π); no quantization of Δ removes it. §6.2.2: y = x/ε^δ, τ̃ = τ/Δ, e^ω = a/ε, f ∼ ε^β, Δ ∼ ε^{δ−β}; fit δ ≈ 0.6, β ≈ 0.3 on D 3.05–3.056; "D = 3.05 is apparently not small enough". §5.1: narrow, tall peaks; "such a limit may produce a δ-like distribution". |
| Boyd, J. Comput. Phys. 98 (1992), the arctan/tan maps | not reached: two searches found no record or text | [LOW_D_SPEEDUP.md](LOW_D_SPEEDUP.md) Appendix B's methods table has its DOI and title verified, pages unverified |
| Boyd, imbricate series | search-result excerpts only, of a Boyd paper in East Asian J. Appl. Math. 9(3) (2019; title not seen) and a SIAM appendix "Imbricate-Fourier Series and the Poisson Summation Theorem"; both texts returned 403/404 *(unverified)* | "Every periodic function can be represented as an infinite series of uniformly spaced copies of a 'pattern function' or 'imbrex', which is the Fourier Transform." *(unverified beyond the excerpt)* |
| Deschamps, *Gaussian beam as a bundle of complex rays*, Electron. Lett. 7, 684–685 (1971), DOI 10.1049/el:19710467 | the record and abstract from search results; the text was not read *(record unverified at the publisher)* | e^{ikr}/r with r the distance to a point of complex location is a Gaussian beam: the complex source point. The time-domain 2+1 form used here is its analogue (*inferred*; the pulsed-beam literature was not read). |
| Matched asymptotics for pulse solutions | not read | — |

- **Ecker et al.'s leading order and ours.** Their leading-order decoupling is the ε → 0 limit at fixed a; check 3
  takes it at fixed B. Their scaling ansatz e^ω = a/ε fits B = O(1) if their e^ω plays our a²'s role (*inferred*,
  not checked against their equations).
- **Their δ and ours.** Their δ ≈ 0.6 compares with w_x ∝ ε^{0.72–0.77} here. Their fit is on D 3.05–3.056; ours on
  D 3.011–3.043.
- **No novelty claims.** None is made. The matched-asymptotics literature for pulse limits was not read.

## 8. Planted-truth design for the form (written before any run of it)

Fixed here, before any code of the form exists:
- **T0, identities.** Bit-identical to main's residual: the B form with B ≡ εa² read back, the map with c₀ ≡ const,
  and the zonal limit with K_out = M. A count check: rows equal unknowns after projection, or the run stops.
- **T1, planted pulse.** An antiperiodic field 30/sin(θ − θ_r − iβ) + c.c. plus a smooth part, β 0.0165, on the
  uniform and the optical-time grids, differentiated by each grid's matrix.
  - Pass: the mapped grid reaches 10⁻¹² in the derivative with at most 1/2 the modes of the uniform grid when the
    stretch is 2.35.
  - Control: the map centred π/2 away from θ_r must need more modes than the uniform grid.
- **T2, real pairs.** A zonal-limited solve at M 320 (K_out 64, x_split 0.02) from each stored state, at D 3.043 and
  3.022.
  - Pass: |Δ_zonal − Δ_384| ≤ |Δ_320 − Δ_384|, that is 1.0×10⁻¹⁰ and 2.7×10⁻⁸.
  - Control: K_out = 5 must fail the same test. It drops k 11, which is converged and 4×10⁻⁴ of m_h's first harmonic.
  - Stop the route if T2 fails at D 3.043.
- **T3, the horizon.** On the T2 solves, horizon_floor.py's R ≥ 2u₀.
- **T4, the separate agent's comparison.** At D 3.011 from the stored state, three solves at M 320: today's layout,
  the node at u₀/2, and the horizon low-pass to M/2 (horizon rows projected).
  - Read: the horizon block's max |F| and Δ against the M 384 Δ once one exists, and Newton's quadratic constant.
  - Pass for a fix: it converges below 10⁻²⁰ with Δ within the M-error estimate (2×10⁻⁶, section 4.3) of the other
    fix.

## 9. Open

- **The true outer band and the true horizon radius.** Neither is measured. Both need an M above 384 at one D ≤ 3.022,
  or the zonal solve of T2.
- **Why β, and C in R·K = C, scale like √ε.** The inner balance gives the singularity's form, not its distance.
  Nothing here derives the √ε.
- **Whether M ∝ ε^{−1/2} can be beaten.** A map that follows θ_r with a width ∝ β (Boyd's tan map) could, if p₁ has
  no other singularity nearby. The other singularities' distances were not measured.

## 10. Discrepancies (reported, not fixed)

- **The brief's |F₁| ∼ (D − 3)^{−1.09}** is LOW_D.md §2's and §6's law (between D 3.7 and 3.046), which §21
  already replaced. Here the fitted exponent is −0.32 (nine states) and −0.26 (five), still drifting.
- **F662's β/√ε = 0.1664 − 0.0179 √ε** (LOW_D.md §21, findings.csv; F578's 0.1680 − 0.0256 √ε before the
  walk) reads β on k 21–63; its fit form was not checked here. With the window k 41–161 and a k^γ term,
  β = 0.1588 √ε − 0.0001, 4% lower at D 3.011. The planted
  (1 ± 3/k) case shows a bias of this size, so this is a spread over fit choices.
- **"max |f0| ∼ (D − 3)^{−0.78}"** (the brief): −0.76 over all nine, −0.78 over the five closest. Agrees.
- **The horizon radius ∝ √(D − 3)** (the separate agent's reading of its nine R) is the finite-M law R·K_top ≈ 76 √ε,
  not a measured true radius (section 4.2).
- **My own pole-law prediction P1 failed** (section 4.1).
- **Ecker et al.'s leading-order decoupling** describes the limit at fixed a. The stored states' outer region is near
  the limit at fixed B instead (section 7).

## 11. Commands

From the repository root, with the raw-data repository cloned beside it (`git clone
https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw`). The states are extracted first, the nine
into `spec/D<D>.npz` and the pairs under their own names (section 1 lists the paths):

```
mkdir -p spec
git -C ../choptuik-large-d-raw show origin/main:I1153-dh610/pilot/pilot_D3.0430_M320.npz > spec/D3.043.npz
# ... the same for the other eight, and for each pair file:
git -C ../choptuik-large-d-raw show origin/main:I1153-dh610/pilot/pilot_D3.0430_M384.npz > pilot_D3.0430_M384.npz
```

`horizon_floor.py` needs hp's kernel (`hp/build.sh`); the others need only requirements.txt's packages.

```
python3 solver/lowd_form/derive.py                       # 6/6 PASS, exit 0
python3 solver/lowd_form/derive.py --mutate=B_form       # and W_form, limit, inner, source, cone: exit 1
python3 solver/lowd_form/scaling.py selftest             # PASS; --mutate=gamma: exit 1
python3 solver/lowd_form/scaling.py measure spec/D3.043.npz ... spec/D3.01090625.npz --csv=solver/data/lowd_form_scaling.csv
python3 solver/lowd_form/bands.py selftest spec/D3.016.npz   # converged; --mutate=scale: exit 1
python3 solver/lowd_form/pulse_forms.py selftest           # PASS; --mutate=prony, tmap, dmerr: exit 1
python3 solver/lowd_form/pulse_forms.py prony pilot_D3.0430_M384.npz spec/D3.02.npz spec/D3.011.npz
python3 solver/lowd_form/pulse_forms.py tmap pilot_D3.0430_M384.npz spec/D3.043.npz ... spec/D3.011.npz
python3 solver/lowd_form/pulse_forms.py dmerr pilot_D3.0430_M320.npz pilot_D3.0430_M384.npz \
    mq_D3.0220_M320.npz rn384_D3.0220_M384.npz spec/D3.016.npz cj30160_D3.0160_M384.npz --at spec/D3.013.npz spec/D3.011.npz
python3 solver/lowd_form/bands.py LO.npz HI.npz --field=m_h  # or p1, p:0.0025, m:0.5, ...
python3 solver/lowd_form/horizon_floor.py spec/D3.011.npz [--K 161] [--mutate=lowband]
```
