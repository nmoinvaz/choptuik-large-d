# Band 1's amplitude and Prop. 4's light-cone coefficient (#1131)

#1131 asked for a formula for band 1's amplitude b₀ = Q_N/(1+a)^N that does not need the horizon series to order N − 1
(option (b); #1129 runs option (a), the series). The premise was that b₀ is a Stokes multiplier, so that Dingle's late
terms give it as a 1/N expansion. The notation is [FACTORED_FORM_S.md](FACTORED_FORM_S.md)'s: n = D − 2, N = n/2,
z = x², t = (1 − z)/(1 + az), E_N = ((1 − z)/z)^N = e^{−nΦ}. The code is in `solver/factored_s/connection/` (commands
in section 6). Raw output is in the raw-data repository's folder `I1131-mac/`, whose README holds each criterion with
the time it was written, before its run. The status words are AGENTS.md's.

## Answer

- **In the leading-order model, b₀ is the light-cone coefficient C(n,s) times an explicit Gamma ratio.** Its 1/N
  expansion needs 8–9 terms for 25 digits at D 10³, 6 at 10⁴, 5 at 10⁵ and 4 at 10⁶ (G1–G4 pass, each control fails
  its own check only).
- **On #1129's real series, b₀ is not that.** At D 10³ the part of b₀ that moves with Δ is at least 18.9 decades
  below a part W that does not, at every a ≤ 1, and W's dependence on a is not the model's. So option (b) cannot give
  #1129's b₀ (numerical evidence).
- **b₀'s own term in the band at x_J = 0.7 is below 10⁻⁶⁴ for a ≤ 4 at D 10³ and a ≤ 8 at D 2000.**

## 1. What carries over from Prop. 4 and what is new

Prop. 4 (math paper, §"The light-cone coefficient as a Stokes multiplier") concerns the late orders y_k of the 1/n
series of y = x ₂F₁(α, β; κ; x²), α = (1+s)/2, β = (2+s)/2, κ = (n+1)/2. Their constant K carries 1/(Γ(α)Γ(β)), the
same factor as the light-cone coefficient C(n,s) = Γ(κ)Γ(1+s−N)/(Γ(α)Γ(β)), which multiplies the light-cone-singular
solution t₀^σ, with t₀ = 1 − x² and σ = N − 1 − s (Gauss's connection formula, DLMF 15.8.4). The physics paper reads
C as the Stokes multiplier of the fast mode e^{−nΦ}.

Carried over:
- The model, its parameters and the light-cone coefficient C(n,s), with the physics paper's Stokes reading of it.
- The Gamma-ratio prefactor's expansion. Prop. 4's step (iv) uses Binet's; here the same kind of expansion is used for
  ln Γ(N+h), with Bernoulli polynomials (DLMF 5.11.8).
- The product lemma is not used in the checks. It is the tool for the reading of W in section 4.
- Not needed: the Euler integral, Watson's lemma and Darboux's step, since the model's order-N coefficient is exact.

New:
- **The quantity is a Taylor coefficient at finite n, not a late order of the 1/n series.** The light-cone-regular
  solution F(α, β; c; t₀), c = 2 + s − N, has coefficients h_k = (α)_k(β)_k/((c)_k k!). At the near-resonant order N,
  h_N = C(n,s) R(N,s), R = −(N−1−s) Γ(N+α)Γ(N+β)/(Γ(N+1)Γ(N+½)Γ(2+s)). This is proved by Γ(2+s−N) = −(N−1−s)Γ(1+s−N)
  in (c)_N, and G1 checks it to 10⁻⁷⁶.
- **The Möbius map to the factored form.** t₀ = (1+a)t/(1+at), and b₀(a) = [t^N]F/(1+a)^N =
  Σ_j C(N−1, j) h_{N−j} (−v)^j, v = a/(1+a), exactly. From h_{N−j}/h_N, the sum gives
  b₀(a) = h_N (1+a)^{σ−N} [1 + (½+s)(1+s)a/N + O(1/N²)]. The leading factor is (1 − v)^{1+s}, derived by hand. G3
  measures the residual's slope as −2.00 in N, and its control (s(1+s) in place of (½+s)(1+s)) fails.
- **R's 1/N expansion.** ln R = ln[−(N−1−s)N^s/Γ(2+s)] + Σ_k c_k N^{−k}, with
  c_k = (−1)^{k+1}[B_{k+1}(α) − B_{k+1}(1) + B_{k+1}(β) − B_{k+1}(½)]/(k(k+1)) (DLMF 5.11.8). G4 counts the terms.
- **The exact transform from #1129's a = 1 series to any a:** b₀(a) = 2^{−N} Σ_{k=1}^N C(N−1, k−1)((1−a)/(1+a))^{N−k}
  y1_k. G2 checks it against a Cauchy integral of mpmath's hyp2f1, which shares no recurrence with it.
- The test of the premise on the real series (section 3).

## 2. The model (steps 1 and 2)

| Check | Result | Verdict |
|---|---|---|
| G1, h_N = C R | log10 rel −76.85 to −78.55 at (N, s) = (124, 3.44i), (499, 3.44i), (499, 0.3+1.7i), (4999, 0.3+1.7i); bar −50 | PASS |
| G2, transform against Cauchy, N 40 | log10 rel −75.80 to −90.75 at a 0, 0.5, 2, 8; bar −30 | PASS |
| G3, the Möbius law's residual | slope −1.994 to −1.999 from N 499 to 4999, a 0.5, 1, 2; window [−2.2, −1.8] | PASS |
| G4, R's 1/N expansion | error after J terms equals the next term to ≤ 0.001 decades | PASS |

Terms of R's 1/N expansion for 25 digits (G4):

| s | D 10³ | D 10⁴ | D 10⁵ | D 10⁶ |
|---|---|---|---|---|
| 3.44i | 9 | 6 | 5 | 4 |
| 0.3 + 1.7i | 8 | 6 | 5 | 4 |

The controls `--mutate=C`, `binom`, `law` and `bern` fail G1, G2, G3 and G4 respectively, and nothing else.

## 3. The real series (step 3)

The inputs are #1129's stored a = 1 series (raw `I1129-mac/planted/`). At D 10³ they are the ladder state
(`ampl_D1000_ladder_b641`) and the same data with Δ + 10⁻¹⁰ (`ampl_D1000_b641`, "fm0"). At D 2000 there is the ladder
state only (`ampl_D2000_b326`). The split tested is b₀(a; Δ) = W(a) + (Δ − Δ*)∂_Δb₀(a) + Z_a. Here W is b₀ on the
ladder state. The Stokes part S of the ladder is the fm0 − ladder difference scaled by #1129's band-1 ratio 10^{−22.81}
(B₁ is linear in Δ). Each number is a maximum over the 48 θ and is one measurement; no ± applies.

| Check | D 10³ (N 499) | Verdict |
|---|---|---|
| R1, the transform on planted Gauss series | log10 rel −98.12 (bar −30); `--mutate=binom` gives +2.74 | PASS |
| X1, the transform against #1129's direct a = 4 and 8 series (written before its run) | log10 rel ≤ −69.71 (D 10³), ≤ −31.03 (D 2000, a 8); bar −10; `--mutate=order` +0.81 | PASS |
| R2, W's slope d log10 b₀/d log10(1+a) on [0, 1] | −25.1 to −10.8 per θ, against the model's Re(σ−N) ∈ [−1.00, 5.64] | BAD for option (b) |
| R3, W against S at a ≤ 1 | min log10 W/S = 18.94 (bar 2) | W dominates: BAD for option (b) |
| R4, z = ∞ part, a 8 → 16 | deviation from N log10(v₁₆/v₈) = 12.39 is −0.05 to +0.08 (bar 0.2) | OK |

Max over fields of log10 |b₀((1+a)t_J)^N|, b₀'s own term in the band at x_J = 0.7 (R5, reported):

| a | 0 | ¼ | ½ | 1 | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|---|---|---|
| D 10³ | −164.78 | −142.88 | −127.20 | −106.45 | −84.64 | −67.46 | −43.71 | −20.41 |
| D 2000 | −313.18 | −267.10 | −233.53 | −188.00 | −138.00 | −95.44 | −67.39 | −38.08 |

What the rows show:
- **W carries no Stokes content at this level.** From fm0 to the ladder, #1129's B₁ falls 22.81 decades; b₀ falls
  2.2 to 3.9 decades at a ≤ 1 and stops at W.
- **W falls with a where the model's b₀ rises or stays flat.** The slope is −18.2 to −16.3 over fields at D 10³ and
  −8.4 to −6.6 at D 2000 (max over θ).
- **At large a, b₀ is the z = ∞ part C_Z v^N** from the singularity at t = −1/a. log10 C_Z per field (U, V, X, c, G)
  is −4.05, −4.19, −6.31, −3.55, −3.06 at D 10³ and −4.51, −4.64, −6.91, −3.85, −3.36 at D 2000. At D 2000,
  N log10(8/9) = −51.1 puts that part far below W at a = 8, so R4's pair is not in its regime there.

## 4. Disagreements, limits and readings

Disagreements, reported:
- The issue's premise holds in the model and fails on the real series: b₀ on a solution is W, and the Stokes part
  is 19–21 decades below it at D 10³.
- The issue asked for the check at D 10³ and 2·10⁴. No stored series reaches order 9999, so D 2000 stands in, without
  an fm0 pair (R3 is measured at D 10³ only).

Limits: S assumes b₀ linear in Δ over 10⁻¹⁰ and #1129's ratio. The model's Re(σ−N) range comes from G₀ on the horizon,
σ − N = (G₀(N+1) − 1)/(1 − G₀).

Readings, not checked:
- A₁ is the unique regular solution of L_E A₁ = R(A₀)/E (#1129's `le_exponents.py`: no exponent of L_E is a
  nonnegative integer). So b₀ = A₁(0) is the order-N term of the forcing over L_E's indicial factor. That term is a
  convolution of A₀'s orders below N, the nonlinearity the linear model lacks. By the product lemma it would follow
  A₀'s late coefficients, so a law for W needs A₀'s late-order law at its nearest singularity in t, not C(n,s).
  Late terms of nonlinear equations are the subject of Chapman, King and Adams (1998).
- #1126 found the band at D 250's join linear in Δ and cancelled to 1.2·10⁻⁹ by one shift
  ([FACTORED_FORM_S.md](FACTORED_FORM_S.md), "The band itself, at D 250"). With R5, this fits the Stokes content
  sitting in the band's part p at the join, not in b₀.

## 5. Recommended tasks

- Measure the join's change at D 10³, x_J 0.7, a 2 and 4 when A₁'s start is moved by b₀'s own size, against R5's
  10⁻⁶⁷·⁴ (decides whether #1129's join needs b₀ there at all).
- Compute b₀ from L_E's indicial equation and the forcing's order-N term, and compare with Q_N/(1+a)^N (tests the W
  reading).
- Store a D 2000 fm0 series (Δ + 10⁻¹⁰) to measure R3 at a second N and see whether W/S grows with D.

## 6. Commands

From `solver/factored_s/connection/`, with the raw-data repository cloned beside this checkout as
`../choptuik-large-d-raw` (folder `I1129-mac/planted/` checked out):

```bash
python3 gauss_b0.py                     # G1-G4; exit 0
python3 gauss_b0.py --controls          # each mutation fails its own check only; exit 0
python3 b0_real.py --planted            # R1; --mutate=binom must fail (exit 1)
P=../../../../choptuik-large-d-raw/I1129-mac/planted
python3 b0_real.py $P/ampl_D1000_ladder_b641.npz --fm0 $P/ampl_D1000_b641.npz --b1ratio 22.81 --out D1000.json
python3 b0_real.py $P/ampl_D2000_b326.npz --out D2000.json
python3 b0_direct_cmp.py $P/ampl_D1000_ladder_b641.npz $P/ampl_D1000_ladder_a4_b326_K700.npz \
    $P/ampl_D1000_ladder_a8_b326_K700.npz        # X1; --mutate=order must fail
python3 b0_table.py D1000.json D2000.json        # the R5, C_Z and slope rows
```

References: R. B. Dingle, *Asymptotic Expansions: Their Derivation and Interpretation*, Academic Press (1973);
S. J. Chapman, J. R. King and K. L. Adams, Proc. R. Soc. Lond. A 454 (1998) 2733 (as in the math paper's
bibliography); NIST DLMF 5.11.8 and 15.8.4; G. Darboux, J. Math. Pures Appl. (3) 4 (1878) *(unverified)*.
