# Review of Lemma D′ for Lemma LC and Lemma J (#366)

This note reviews [HJ_scope.md](HJ_scope.md) §3.6, "Lemma D′ for Lemma LC and Lemma J", and the option `--kappa1=A/B`
(`--zb=Z`) of `b8m_lc.py` and `b8m_lcj.py`. The reviewer did not write §3.6 and made a list of the places where n₀, ln
n₀, R_out or a constant derived from them enters before reading it. Status words as in [AGENTS.md](../AGENTS.md).
The second part of the task, B5(1) below ln n₀ = 54, is in [HJ_scope.md](HJ_scope.md) §3.8. Scripts and the logs of the
checks are in `solver/proof/`. The records of the runs at ln n₀ = 45 and the edited records
of §4 and §5 are in the review's raw folder (copied by t5 from the run's output folder).

## Verdict

**The lemma stands.** For ln n₀ = 45 and the radius `--kappa1=0.6/73.89` (Z_B = 0.00849981), I found no n₀-dependence in
`b8m_lc.py`, `b8m_lcj.py`, `b8_alg.py`, `b8m_bounds.py` or `b8m_atoms.py` that fails for some n ≥ n₀. Every place is
either a term c·X^a·θ^b·n^e with e ≤ 0 and c ≥ 0 that the algebra bounds at n₀ (and on F by ρ ≤ ρ_max), or a number that
I checked by hand to move the safe way with n (§2). A second computation (§3), which shares no bound algebra with the
certificate, evaluates the quantities that ρ_max and the kernel constants bound at 15 values of n from e⁴⁵ to e¹²⁰ and
about 530 points per n. Each stays below the record's constant (largest ratio 1.0000 for η_L, which is tight; the others
at most 0.92), and six mutations of the record's constants are each caught.

I found two process gaps and five remarks (R1 to R7, §4), none of which makes a claimed number wrong. The gaps are in
the code that reads a record: `b8m_lcj.py` accepts a record without a Lipschitz contraction (R1) and does not check Z_B
against the working domain of B5(1) (R2).

**What is certified, if this review is accepted.** For every n ≥ e^{45} (HJ_scope.md §3.7 reports the same closure at
73.89, 50, 40, 30 and 20; this review reran 45 only):
- Lemma LC (B_chain.md §13.1, parts 1 to 3, the double sector included) on the sector |x|² ≤ Z_B·n, with the constants
  of the record (`b8m_lc.py 4 45 --kappa1=0.6/73.89 --lip`: h_Sp = 1.12, d₀ = 3.5863×10⁶, Lipschitz θ = 0.73547);
- Lemma J (B_chain.md §14) at u* = 0.0081 with θ = 0.1759297 and θ₀ = 5.84×10⁻⁵.

*Certified* here means computer-assisted, with the trusted code named in B_chain.md §10 and the reading of §2 below.
It adds Lemma D′ (B_chain.md §1) for these two lemmas. It does not add B8, (H8), B5(1), B5(2) or B7 at that n₀.

**Proposed status change (not made).** In HJ_scope.md §3.6, replace "Review. Nobody has read (c) against the code but
this note's author; an independent reading of each row is open." by a pointer to this note, and add rows for
`b8m_bounds.known` and for the record handling of `b8m_lcj.py` (R1, R2). I leave §3.6 as it is.

## 1. The two lists

My list was made from the five files and B_chain.md §1, §13, §14 (`my_list.md` in the raw folder).
Compared with §3.6 (a) and the table in (c):

| in both | only in mine | only in §3.6 |
|---|---|---|
| n₀ = e^{L₀}; R_out (full and arc); ρ_max and its boxes; `configure` and `term_sup`; nf, N_F, g_F, the cells of N, N_p, N_L, η_L, the radial factor nf/n₀, the ρ₄ sum of d₀; the Lipschitz entries; Lemma J's Γ, Γ₀, h_H; u* ≤ Z_B | (i) `b8m_bounds.known`: nf, ε₁ = nf/n, n − 1 ≤ n and A^K's lower bound n(1 − rel) with rel ∝ 1/n (§3.6 names `known` in its first line but has no row) (ii) Lemma J reads a record by L₀ within 10⁻⁹, mode, radius, and takes K, rA, rW, x_a and h from it, but not `lip` (R1) (iii) the window of Z_B that B5(1)'s working domain needs (R2) (iv) `closure` raises where it should return (R3) (v) the record stores h as `float` of the ball (R4) (vi) the structural zeros that make j ≥ 0 and j ≥ K + 1 (R5) | `hj_probe.py monotone` (306 and 26 terms); `mono_check.py` (raw folder, not in the repository); the row for `b8m_lc_numcheck.py` |

I checked the line numbers of (a) and (c) against the files: all agree (153, 157, 158, 161, 255, 264, 267, 280, 294,
318, 336, 523, 539 of `b8m_lc.py`; 236, 240, 253 of `b8m_lcj.py`).

## 2. Each entry, proved or refuted

The invariant. `b8_alg.term_sup` bounds c·X^a·θ^b·n^e only for e ≤ 0, as n^e ≤ n₀^e. On F it also needs a + 2e ≤ 0:
X^a n^e = X^{a+2e}ρ^{−e} ≤ X_lo^{a+2e}ρ_max^{−e}, with X ≥ X_lo = 21 and a + 2e ≤ 0. I checked the algebra of
both options (and of `_merge`, whose exponent merge multiplies by X_lo^{a′−a} ≤ 1 and only ever raises a, so it can
turn an allowed term into a refused one but not the reverse). Any other term gives `None` and a `ValueError`; the
iteration phase of `closure` does not catch it (R3), the later phases do. So every refusal fails closed.

| entry | claim for n ≥ n₀ | argument |
|---|---|---|
| ρ ≤ ρ_max on F, κ₁ ∝ L₀ | ρ = (1 + \|x\|)²/n ≤ (n^{−1/2} + Z_B^{1/2})², falling in n | holds on \|x\|² ≤ Z_B n. At n₀ the value is ρ_max = (1 + R_out)²/n₀ with R_out² = Z_B n₀, which κ₁ = A L₀/B gives for every L₀. Numerically: max ρ/ρ_max = 1.0000 (at \|x\| = R_out; 1 − 2×10⁻¹⁰ at ln n = 120) |
| other boxes' ρ = X_hi²/n₀ | ρ ≤ X_hi²/n₀ | the box has X ≤ X_hi |
| terms with e ≤ 0 on F | a + 2e ≤ 0 and X_lo are right | shown above; X_lo = 1 + x_F = 21 is a lower bound of X on F; ρ_max enters as ρ_max^{−e} with −e ≥ 0 |
| `term_sup` returning `None` | refuses | `ValueError`; closure ends with no record (R3 for the exit) |
| N_F = (1 − 1/n₀)/(ρ_max q_F) | lower bound of (n − 1)r²/Q_r for r ≥ x_F in the domain | Q_r ≤ q_F r⁴ and r² ≤ (1 + r)² ≤ nρ_max, so (n − 1)r²/Q_r ≥ (1 − 1/n)/(q_Fρ_max) ≥ N_F. Numerically min ratio 1.0015 (at \|x\| = R_out) |
| g_F, K_F | fall with n | H_F, ρ_max fixed or falling, N_F fixed; the direct γ_F from my values is 0.83 of g_F |
| s_* | rises with n | hp = sup‖η‖ nf/((n − 1)(1 − ‖Γ‖)): the coefficients of η, Γ have c ≥ 0 and j ≥ 0 (below). Direct ‖H′‖ ≤ 0.918 of sin κ − s_* |
| cells of N (K_r, g, N_p) | K_r, g fall | Ueta, Ug are sums of c n₀^{−j} r^m with c ≥ 0, j ≥ 0 (306 terms: 226 + 44 + 36; `hj_probe.py monotone`, exit 0, and I reran it), so H_p falls; N_p = (n₀ − 1)r²/Q rises; K_r = e^{min(H_pα, H_p²/(4N_ps_α²))} and the arc term fall with H_p and with N_p |
| N_L, η_L, h_Sp | N_L rises, η_L falls, h_Sp is a hypothesis of the form h_Sp·n·w | N_L = (n₀ − 1)(1 − c₁δ/2)/2 − η_L at n₀. η_L at L is tight: direct sup 6.165736 against the record's 6.165770 (5.5×10⁻⁶ below), at x = 1 + δ/2. h_Sp is the number in `candSp` at n₀ with ‖Λ‖ ≤ n·λ_t, J(n) ≤ J(n₀), N_L(n) ≥ N_L(n₀), and the factor n is part of the hypothesis form, so the class for n ≥ n₀ has the larger n·h_Sp·w |
| ρ₄ in d₀ | n^{K+1}ρ₄ falls | j ≥ K + 1 = 5 in all 26 terms (`monotone`; the mutation `jneg` fails) |
| radial b-mode factor | 1/(n − 1) ≤ nf/n₀ | n ≥ n₀ |
| `lipschitz` | each entry no larger at n | secants of terms with c ≥ 0 and e ≤ 0 whose inverses use lower bounds that rise with n (the sup of R_c at n₀ is at least its value at n) |
| Lemma J's Γ, Γ₀, Perron weights | every entry no larger at n, so θ at the fixed weights no larger | nf, kb = (1 + h_H)/(1/2 − h_H) and the endpoint terms are nonincreasing; Γ_{V,S} = 2\|ω\|nf ≥ 2\|ω\|n/(n − 1). The weights are floats of the matrix at n₀ and θ is recomputed in arb at those weights, so only the entries matter |
| endpoint band | x* ∈ F and ρ(x*) ≤ ρ_max for every n | x*² = nu* ≥ n₀u* > x_F² (the check `ustar * g.n0 > g.xF ** 2`) and ρ(x*) = (1 + x*)²/n ≤ (n^{−1/2} + u*^{1/2})² ≤ ρ_max since u* ≤ Z_B (the check `ustar <= ZB`, on the ball) |
| u* ≤ Z_B | segment (1, x*] stays in the sector | x*(n) = (nu*)^{1/2} ≤ (Z_B n)^{1/2} |

The remaining n₀-free inputs are the atoms (`b8m_atoms.atoms`, no n), the formal series, B5's box (rA = rW = 2×10⁻⁶) and
the weights; I did not re-derive them.

## 3. The second computation

`solver/proof/hj_review_check.py`, with the record of `b8m_lc.py 4 45 --kappa1=0.6/73.89 --lip` and the output of
`b8m_lcj.py` on it. For n = e^L with L = 45, 45.01, 45.1, 45.5, 46, 47, 48, 50, 53, 57, 65, 74, 85, 100, 120 it
evaluates by mpmath (160 digits) at 40 radii (log-spaced from x_F = 20 to R_out(n) = (Z_B n)^{1/2}) × 9 arguments in
[0, α] on F, 60 radii on the ray, and 78 points of L, for the series Z^K (K = 4) at the box centre:

| quantity | record's constant | largest (smallest) ratio of mine to the record's |
|---|---|---|
| ρ = (1 + \|x\|)²/n on F | ρ_max (from N_F) | 1.0000 |
| (n − 1)r²/Q_r on F | N_F = 117.5 | 1.0015 (smallest; must be ≥ 1) |
| ‖η‖/((n − 1)(1 − ‖Γ‖)) on the ray | sin κ − s_* = 0.1080 | 0.918 |
| ‖η‖/((1 − ‖Γ‖)\|x² − 1\|) on F | H_F = 14.04 | 0.831 |
| ‖η‖/((1 − ‖Γ‖)(1 − δ/2)(2 − δ/2)) on L | η_L = 6.1658 | 1.0000 (5.5×10⁻⁶ below) |
| (n − 1)(1 − c₁δ/2)/2 − η_L | N_L | 1 at n₀, rising |
| γ_F from my H_F, N_F, s_* | g_F = 0.415 | 0.831 |
| ‖(A^K)⁻¹D^K‖ on real F | Linv of Lemma J = 9.53×10⁻³ | 0.835 |
| h_H on (1 + δ/2, x*] | h_H of Lemma J = 0.1080 | 0.838 |

It shares with the certificate the coefficient tables of Z^K (`b8m_formal.formal`; that file has its own residual
check against the original equations) and the record's constants. It does not share `b8_alg.py`, the descriptors,
`term_sup`, `kernel_lc`, `la.py` or the harmonic algebra: its products, matrices and norms are written separately, and
η = A − (n − 1)(I − Γ) is formed from the definition. The output is `hj_review_check.log`. Control: six
mutations each move one of the record's constants the wrong way (ρ_max × ½, s_*'s margin × ½, H_F × ½, N_F × 2, η_L ×
½, Linv × 0.1) and the check exits 1 each time. It also reads the record of the certified 73.89 run: all checks pass.

`solver/proof/hj_review_mono.py` is the weaker check that shares the algebra: it re-evaluates the closure and the kernel
constants of the record at ln n₀′ = 45, 50, 60, 73.89, 100, 200 with the same Z_B and the same h. Max P/h = 0.9901 at
all of them and no kernel constant is worse than at 45. Its control (`--mutate=below`, ln n₀′ = 40 and 30) exits 1: h_Sp
at 40 is 12.1 times too small and the kernel constants g_Na, g_Nb, N_L are worse.

## 4. Findings

| # | severity | finding |
|---|---|---|
| R1 | low (process) | `b8m_lcj.py` takes a record's `hyp`, K, rA, rW and x_a and re-checks only the closure. It does not read `lip`, so it prints "PROVED" for a record made without `--lip` (no contraction), and for a box of 10⁻⁷ instead of 2×10⁻⁶ |
| R2 | low (process) | the only radius check is u* ≤ Z_B. The B5(1) working domain needs Z_B ≥ 0.0085 (rounded; 0.00849981, B5_inner.md §5.3); `--zb=0.0082` passes J |
| R3 | info | an exception where a verdict is wanted: `b8m_lc.py 4 45 --kappa1=0.6/50` (Z_B = 0.01256) ends in a `ValueError: c lower bound on F` traceback from `improve_lc` in `closure`. No record is written, so it fails closed |
| R4 | info | the record stores `hyp` as `float(ball)`, the nearest double, which can be below the ball by 10⁻¹⁶ relative. `b8m_lcj.py` rechecks the closure with `arb(repr(v))`, so J is sound. The Lipschitz θ = 0.7355 was computed on the balls, with a margin of 26% |
| R5 | info | the monotonicity in (c) rests on j ≥ 0 (Neta, det − 1, Γ) and j ≥ K + 1 (ρ₄) that `struct_vec` imposes by Lemma F. They are checked at the box centre only (`centre_zeros`, below 10⁻⁵⁰), and over the box the removed entries are balls around 0. `hj_probe.py monotone` checks the kept terms, not the removed ones. This is n-independent and part of the trust in Lemma F |
| R6 | info | rounding in the statement. B_chain.md §1 takes Z_B = 0.0085 and the M⁺ edge Z cos κ = 0.0081204, but the certified Z_B is 0.00849981 and Z_B cos κ = 0.6/73.89 = 0.0081202. The M⁺ edge has to be at most Z_B cos κ for 𝒲⁺ ⊂ 𝒟′_n (it was κ₁/ln n₀ in the original setup). With that edge u* = 0.0081 is still below it, and B5(1)'s certified Z = 0.0085 is larger than needed |
| R7 | info | the git branch is not "from origin/main": `origin/main..HEAD` holds 8 commits of #366 before this review |

Evidence for R1 and R2 (all `b8m_lcj.py --L0=45`, from `solver/proof`; records in the raw folder):
- record from `b8m_lc.py 4 45 --zb=0.008100001` without `--lip` (`zb_0.008100001.log`, no `lip` key): J exits 0,
  "PROVED for these data";
- the same with `--zb=0.0082`: PROVED;
- the record of `lc45.log` with `rA = rW = 1e-7` written by hand: PROVED; with 2×10⁻⁵: "the LC hypothesis does not
  close", exit 1.

## 5. Breaking the option

All with ln n₀ = 45, `--rA=2e-6 --rW=2e-6`, records in the raw folder.

| attempt | result |
|---|---|
| `--kappa1=0.6/73.89` record, J run with `--kappa1=0.6/50` | "record refused" (κ₁ 0.3654 vs 0.54), exit 1 |
| same record, J without the option (default κ₁ = 0.6, Z_B 0.01396) | "record refused", exit 1 |
| `b8m_lc.py --kappa1=0.6/50` (Z_B 0.01256) | closure fails (R3), no record |
| `--zb=0.008100001` (u* + 10⁻⁹), J with the same `--zb` | PROVED |
| `--zb=0.008099999` (u* − 10⁻⁹), J with the same `--zb` | "u* = 0.0081 is not below Z_B", exit 1 |
| record 0.008100001 read with `--zb=0.008099999`, and the reverse | "record refused", exit 1 |
| record edited: Z_B only; spec only | "the record's Z_B is not the one its spec gives", exit 1 |
| record edited: Z_B, spec and κ₁ together, then J with the edited value | PROVED (J recomputes the closure at its own radius; only the missing `lip`, R1, is not recomputed) |
| record made on another L₀ (L₀ field edited to 50, J with `--L0=45`; or J with `--L0=50` on the 45 record) | "no closing LC record", exit 2 |
| `--mutate=ustar` at 45 | exit 1 |

## 6. What the review and the code share

The review and the code share Python, python-flint 0.9.0 (FLINT 3.6.0), the formal series of `b8m_formal.py` (as data;
`hj_review_check.py`) and, in `hj_review_mono.py`, the bound algebra. §2 is a reading of the code and shares nothing but
the files. I did not recompute the Lipschitz matrix independently: its n₀-dependence is argued in §2 and checked in
`hj_review_mono.py` only through the closure.

## 7. Reproduce

From `solver/proof`, with `RAD=--kappa1=0.6/73.89` (about 5 minutes):

```
python3 b8m_lc.py 4 45 --rA=2e-6 --rW=2e-6 --lip --log=L45.log --lipout=L45_lip.json $RAD
python3 b8m_lcj.py --log=L45.log --L0=45 --json=L45_lcj.json $RAD
python3 hj_review_check.py --rec=L45.log --L0=45 --lcj=L45_lcj.json          # exit 0, every line ok
python3 hj_review_check.py --rec=L45.log --L0=45 --lcj=L45_lcj.json --nL=1 --mutate=rho   # exit 1 (also hp, HF, NF, etaL, Linv)
python3 hj_review_mono.py --rec=L45.log --L0=45                              # exit 0
python3 hj_review_mono.py --rec=L45.log --L0=45 --mutate=below               # exit 1
python3 hj_probe.py monotone                                                 # exit 0
```

The logs `hj_review_check.log` and `hj_review_mono.log` hold the runs above (the record `L45.log` of the raw folder is
the input). The runs of §4 and §5 are `b8m_lc.py` with `--zb=Z` or `--kappa1=A/B` and no `--lip`, then `b8m_lcj.py` on
the record, and records edited with a script (Z_B, spec, κ₁, L₀, rA, rW).
