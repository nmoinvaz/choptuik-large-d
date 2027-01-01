# Independent review of B8's arc mode

Task: an independent review, by reading the code and testing it, of Lemma B8(1) in arc mode, the claim of
[notes/P7_scope.md](../notes/P7_scope.md) 4.4.7 (#366): `b8m_scan.py 4 L0,... --outer=arc --rA=2e-6 --rW=2e-6`, with
`b8m_bounds.py`'s arc hypotheses (B8 only out to |x| = n^0.3). Code at main 6a85d7fc: `solver/proof/b8m_scan.py`,
`b8m_bounds.py`, `b8_alg.py`, `b8m_atoms.py`, with [B8_constants.md](B8_constants.md) §§1–7 for the lemmas. Test
scripts: `solver/proof/review_366/`. Raw output: raw-data repository, folder `I366-mac/arc_review/`.

The code and the lemmas were read, and the runs below made, before the stored verdicts (`I366-mac/arc_scan/`, the last
comment on #366) were opened. Section 7 compares them.

## Contents

- [Verdict](#verdict)
- [Summary of the checks](#summary-of-the-checks)
- [1. What arc mode changes](#1-what-arc-mode-changes)
- [2. Rigor points](#2-rigor-points)
- [3. Findings](#3-findings)
- [4. Mutation controls](#4-mutation-controls)
- [5. Second computations](#5-second-computations)
- [6. What B8 in arc mode delivers to B5(1)](#6-what-b8-in-arc-mode-delivers-to-b51)
- [7. Comparison with the stored scan](#7-comparison-with-the-stored-scan)
- [8. Proposed text](#8-proposed-text)
- [9. Reproduce](#9-reproduce)
- [10. Follow-ups F3 to F7](#10-follow-ups-f3-to-f7)

## Verdict

**The arc-mode certificate is sound for what it computes.** No enclosure that enters the closure test is wrong, and
the arc mode uses no inequality beyond those of B8_constants.md §§1–6 and one line of monotonicity (F8). Two second
implementations confirm the closure (§5). P2's mpmath-interval code, at the scan's h, gives the kernel constants within
2×10⁻⁶ and P(h) within 7×10⁻⁶ of `b8m_scan.py`'s at ln n₀ = 14. #1061's bootstrap, written from the statements and cut
at n^0.3 here, closes with its own h at 14 and down to 12 (not at 11). What the code proves is:

> For K = 4, κ = 0.3, δ = 0.05, x_F = 20, r₁ = 0.05, γ = 0.3, every (A, ω/ω∞) in the rectangle of half-width
> 2×10⁻⁶ in real and imaginary part around (2.5421480475, 0.7769940136), and every n ≥ e¹⁴: the centre-regular solution
> normalized by c(0) = c^K(0) continues analytically, and analytically in the parameters, to
> 𝒟ₙᵃʳᶜ = {|x| ≤ n^γ, 0 ≤ arg x ≤ π/4 + κ/2} minus the disc |x − 1| < δ/2, and there
> |R_V| ≤ h_V ρ⁵, |R_S| ≤ h_S θρ⁵, |R_β − qR_S| ≤ h_β θρ⁵, |R_c| ≤ h_c ρ⁵ with
> h = (3.681×10⁷, 9.381×10⁷, 4.875×10⁶, 9.699×10⁵).

This holds under these named assumptions: Lemmas F, W, R, K, B8.a and B8.b of B8_constants.md, read with 𝒟_n replaced
by 𝒟ₙᵃʳᶜ. They carry over word for word, since every path P_x, Q_x stays in |s| ≤ |x|. Also Lemma D for the radius n^γ
(F8, proved there), and the enclosures of python-flint 0.9.0 with FLINT 3.6.0 and of `detla`'s exp, log, sin, cos and
pow. The box contains B5(1)'s 𝒦 (`box_check.out`).

**The claim of 4.4.7 needs three corrections** (all *gaps*, none a defect of the code):

- **F1.** 4.4.7 does not state the lemma it certifies: no domain, normalization or constants. The statement above
  should be written into the note (§8).
- **F2.** "B8's own threshold, about 14, … does not bind" (4.4.7, and the best estimate of 4.4.4 and 4.3) does not
  follow. What B5(1) takes from B8 is (H8)(ii) on the inner arc. With the arc-mode constants, `b8m_h8.py --outer=arc`
  proves it at ln n₀ = 50 and fails at 40, where δ_Φ = 340 exceeds δ_ref = 200, and at every lower row (§6). With
  γ = 0.3 and K = 4, the B8 side of the chain needs ln n₀ between 40 and 50, above the estimate 26.5–32.7. That is
  for the certificate's h. #1061's sharper bootstrap would lower it, but that run is not done.
- **F3.** The scan is in the gauge c(0) = c^K(0). The chain uses the light-cone normalization with
  |c(0) − c^K(0)|₁ ≤ d₀n⁻⁵, and d₀ = 10⁷ is certified only at ln n₀ = 73.89 (Lemma LC). Arc mode also closes with
  `--d0=1e7` at ln n₀ = 14, 16 and 20, but d₀ at those n₀ is not certified.

One control is not caught (F4, *gap*): a series with a wrong first order passes the scan, because Lemma F's structural
zeros are imposed and not checked in the run. Lemma F is proved, and checked exactly by the P2b review, so the
certificate stands, but the scan cannot fail on a wrong series. F5–F12 are *minor*.

**Per hypothesis** (the four bounds of (B_h) on 𝒟ₙᵃʳᶜ):

| hypothesis | improvement (B8.a) | verdict |
|---|---|---|
| h_V (slow) | P_V = \|ω\|(1/10 + φ_δ) h_S, along Q_x | proved; second computation agrees to 1.3×10⁻⁹ |
| h_S (fast) | local term plus Lemma K's gains γ_N0, γ_N1, γ_F along P_x | proved; the arc-dependent inputs (ρ_max, N_F, γ_F's ray term) recomputed independently; P_S agrees to 4.5×10⁻⁶ |
| h_β (b-mode) | ĝ/(n − 1) plus (1/(n₀ − 1) + φ_δ) times the integrand, along Q_x | proved; agrees to 7×10⁻⁶ at 14, 3.2×10⁻⁴ at 16 |
| h_c (slow) | (1/10 + φ_δ) times the c-integrand, with the c lower bound | proved; agrees to 1.6×10⁻⁶ |

#1061's bootstrap closes all four at ln n₀ = 14 with its own, smaller h (§5(b)).

**The claim as a whole.** The code proves exactly the quoted statement: B8(1) on 𝒟ₙᵃʳᶜ for every n ≥ e¹⁴, in the gauge
c(0) = c^K(0). It does not prove (H8)(ii) at that n₀ (F2), nor B8 for the light-cone-normalized solution there (F3).
"*Certified*" is the right status for the quoted statement once F1's text is in the note.

## Summary of the checks

| check | verdict | finding |
|---|---|---|
| every inequality proved or named | OK: arc mode adds only Lemma D for n^γ | F8 (minor) |
| enclosures rounded outward | OK: every bound ends in `up()`/`lo()` of an arb | — |
| no float in a bound | OK apart from a float-keyed `max` (≤ 1 ulp) | F5 (minor) |
| python-flint `arb(0, r)**k` pitfall | OK: every base positive; 570 360 `up()`/`lo()` calls, no non-finite ball | F6 (minor) |
| parameters rA, rW, K, γ, n range | OK: box ⊇ 𝒦; one row at ln n₀ = 14 covers n ≥ e¹⁴ by Lemma D | F7 (minor) |
| path and radius geometry | OK: P_x, Q_x ⊂ 𝒟ₙᵃʳᶜ; regions and light-cone arcs as in full mode | — |
| statement written down | missing | F1 (gap) |
| what B5(1) receives | (H8)(ii) proved at ln n₀ = 50, fails at 40 and below | F2 (gap) |
| normalization of the chain | d = 0 only | F3 (gap) |
| Lemma F's zeros checked in the run | no: a wrong series passes | F4 (gap) |
| mutation controls | the scan refuses 3 of 4 (not the series control); both controls of the review's tools fire | F4, F6 |
| second computations | P2's code closes at 14 and 16 at the scan's h; #1061's closes at 14 to 12 with its own h | F9 |
| reproduction of the stored rows | every row reproduced; h identical except warm-start digits | F10 (minor) |

## 1. What arc mode changes

`Geo(outer="arc")` sets R_out = n₀^γ in place of R′_n = (κ₁n/(cos κ ln n))^{1/2}, and so
ρ_max = (1 + n₀^γ)²/n₀ (`b8m_bounds.py`, lines 52–58). Nothing else in `known`, `kernel_consts`, `improve` or
`b8m_scan.py` depends on the mode. The P2 review's Lemma D′ (P2_review.md §2.5) found that the outer radius enters only
through ρ_max. That is confirmed here for arc mode. ρ_max enters in three places:

- the far region's box, X ≥ 21 and ρ ≤ ρ_max, which the algebra uses as X^{a+2e}ρ^{−e} ≤ 21^{a+2e}ρ_max^{−e}
  (`b8_alg.term_sup`);
- N_F = (1 − 1/n₀)/(ρ_max q_F), from r² ≤ (1 + r)² = nρ ≤ nρ_max (Lemma K.2 on F);
- the ray term of γ_F, from |D_r| ≤ r²√q_F ≤ nρ_max√q_F (Lemma K.3).

All three need only ρ(x) ≤ ρ_max(n₀) for x ∈ 𝒟ₙᵃʳᶜ and n ≥ n₀. That holds because (1 + n^γ)²/n is decreasing (F8).
The regions N0, N1 and R, the cells of the near-region kernel, the paths P_x and Q_x and the improvement map are those
of full mode. On 𝒟ₙᵃʳᶜ the paths stay in |s| ≤ |x| ≤ n^γ, so Lemma B8.a applies at every point, and the continuation
argument of B8.b runs with R′_n replaced by n^γ.

What does change is which region binds. At ln n₀ = 14 the S-bound comes from targets in N1: 9.23×10⁷ of
P_S = 9.23×10⁷, against 1.43×10⁷ from F (`arc_numbers.out`). γ_N1 is 0.0396 there, against 3.72×10⁻¹⁵ in full mode
at 73.89. The near-region gains and boxes (ρ = 21²/n₀ on N1) grow as n₀ falls. F9 uses this.

## 2. Rigor points

**Inequalities.** Every step of the arc path is one of Lemmas W, R, K, B8.a, B8.b of B8_constants.md. They were re-read
against the code:
- the slow integrals, ∫₀^r θρ^{K+1}dt/t ≤ ρ(r)^{K+1}/(2K + 2) on the radial part and φ_δ on the final arc;
- the b-mode, ∫₀^r (t/r)^{n−1}dt/t = 1/(n − 1) ≤ (n₀/(n₀ − 1))/n₀;
- the ray decay, (1 + t² sin κ)/|D_t| ≥ sin κ;
- the arc Gaussian, max_u (Hu − Ns_α²u²) = H²/(4Ns_α²), with ℓ_F = X_F/(x_F − 1) ≥ X²/|x² − 1| on F;
- the light-cone distance |x² − 1| ≥ (δ/2)(2r² + 2 − δ²/4)^{1/2} on the band, and the bounds ℓ_r of `Geo.ell`;
- the operator inverses ‖(I + E)⁻¹‖ ≤ 1/(1 − sup‖E‖), guarded by `lower_one_minus`. That guard also keeps
  1 − ‖Γ‖ > 0 in `kernel_consts`, where it is not checked again.

The only inequality arc mode adds is Lemma D for n^γ (F8).

**Outward rounding.** Every constant that reaches a comparison is `up()` or `lo()` of an arb, which take the exact
upper or lower end. The comparisons are then between exact points. The closure test compares the exact `P(h)` with the
exact `h` (`b8m_scan.py`, lines 61–63).

**Floats.** L₀ enters as `arb(repr(float(L0)))`: exact for 14 and 13.75, a ball for 73.89. κ, δ, γ, x_F and r₁ enter
as decimal strings. The float comparisons in the near-region cells (`float(b) <= float(1 - d2) + 1e-12` and the like)
only choose which lower bound of |s² − 1| a cell uses. Each choice was checked against the cell's interval: the
narrowest cells are δ/500 wide, far above the tolerance 10⁻¹², so no cell is misfiled. The float-keyed `max` is F5.

**The python-flint 0.9.0 pitfall.** In this version `arb(0, r)**k` is NaN for k = 2, 3 and also 4 (checked). Every
power in `b8m_bounds.py` and `b8_alg.py` has a positive base: X_lo, θ bounds, ρ boxes, n₀ and the cell interval `rr`.
The first cell's `rr` touches 0, but `union` gives it the midpoint 5×10⁻⁵, and its powers are finite
(`pitfall_check.out`). A probe that wraps `up()` and `lo()` (`review_366/nan_probe.py`) saw 570 360 calls in one
closure test at ln n₀ = 14 and no non-finite ball. Its control is F6.

**Parameters.** The command of 4.4.7 and of `arc_scan/PLAN.md` passes K = 4, `--outer=arc`, rA = rW = 2×10⁻⁶. κ, δ,
x_F, r₁ and γ are the defaults of `Geo`: 0.3, 0.05, 20, 0.05 and 0.3. `b8m_formal.params` builds the rectangle
A* ± rA ± i rA and w* ± rW ± i rW. Its half-widths are 2.00000002×10⁻⁶, so it contains 𝒦 = x̂ + [−2×10⁻⁶, 2×10⁻⁶]² +
i[−10⁻⁶, 10⁻⁶]² of B5_inner.md §5.1 (`box_check.out`). The n range: a closing row at L₀ certifies every n ≥ e^{L₀},
so the row at 14 alone carries the claim. n₀^0.3 = 66.69 > x_F at ln n₀ = 14, and 27.11 at 11 (`arc_numbers.out`).

**Geometry.** 𝒟ₙᵃʳᶜ is a closed sector minus the light-cone disc, which is simply connected, and n^γ > 1 + δ/2. P_x runs
along the ray arg = α and then on the arc |s| = |x|. Q_x runs radially at angle max(arg x, φ_δ) and then on an arc of
angle at most φ_δ. The light-cone disc lies in 0 ≤ arg < φ_δ, and |s − 1| increases with arg s at fixed |s|, so the
arcs from a larger argument down to a target outside the disc stay outside it. Both paths lie in |s| ≤ |x|.
`PATH_P` and `PATH_Q` name the regions each path meets: for F targets, P meets R and F and Q meets N0, N1 and F. Targets
on the ray beyond x_F are in F. N_r ≥ N_F and |D_r| ≤ r²√q_F need r ≥ x_F, which holds for every F target.

## 3. Findings

1. **F1 (gap): the certified statement is not written down.** 4.4.7 says "B8 in arc mode at ln n₀ ≥ 14 is *certified*
   … under `b8m_bounds.py`'s arc hypotheses (B8 only out to |x| = n^0.3)". It gives neither the domain, nor the
   normalization, nor the box, nor the constants h. B8_constants.md states Lemma B8 only on 𝒟_n with R′_n. The note
   should carry the statement of the Verdict, with the row's h. Text in §8.
2. **F2 (gap): B8's closure at ln n₀ = 14 does not give B5(1) its hypothesis there.** B5(1) uses (H8)(ii) on the inner
   arc |x| = n^γ (B5_inner.md §7; P7_scope.md 4.4.2(a): "B8 needed only up to the inner arc"). `b8m_h8.py` accepts
   `--outer=arc`. Run on this review's arc-mode rows, it gives the table of §6. (H8)(ii) is proved at ln n₀ = 73.89,
   60 and 50, and fails at 40, 30, 20, 16 and 14. The cause is the remainder part of δ_Φ. It scales as
   h_S n₀^{−(1−2γ)K+2−2γ} = h_S n₀^{−0.2}, and h_S grows as n₀ falls (6.08×10⁵ at 50, 9.38×10⁷ at 14). So the B8
   threshold that matters for the chain, with γ = 0.3 and K = 4, lies between 40 and 50. That is above 4.4.4's best
   estimate 26.5–32.7 (*numerical evidence*), which assumed B8 does not bind there. The levers are a larger K (each
   order gains n^{−(1−2γ)} = n^{−0.4} in this term) or a smaller γ, and both need new runs. A B5(1) built with a larger
   δ_ref would also absorb part of it, at the cost of a larger x_Φ. The table uses the certificate's own h. #1061's
   bootstrap closes with h_S = 1.891×10⁵ at 40, 2.029×10⁵ at 30 and 3.153×10⁵ at 20, against the certificate's
   6.080×10⁵, 6.113×10⁵ and 1.106×10⁶ (§5(b)). δ_Φ's remainder part is linear in h to first order, so a sharper
   bootstrap would move this threshold down. (H8)(ii) was not computed from those h, since `b8m_h8.py` re-verifies the
   closure in the certificate's algebra. 4.3's summary and 4.4.4's last paragraph carry the same claim. This is a
   discrepancy to report in P7_scope.md §7.
3. **F3 (gap): normalization.** `b8m_scan.py` without `--d0` proves B8 for c(0) = c^K(0). The chain's solution is
   light-cone normalized, with |d|₁ ≤ d₀n⁻⁵ and d₀ = 10⁷ (P2_review.md §2.1, from Lemma LC at ln n₀ = 73.89). Arc mode
   with `--d0=1e7` closes at ln n₀ = 14, 16 and 20 (`d0_1e7_rows.jsonl`; at 14, h = (1.520×10⁹, 3.761×10⁹,
   1.902×10⁸, 4.736×10⁷), ratios at most 0.9852). The bound d₀ at those n₀ would need `b8m_lc.py` in arc mode, which
   does not exist. Until then, B8 in arc mode at ln n₀ = 14 is a statement about the c^K(0) gauge only.
4. **F4 (gap): Lemma F's structural zeros are not checked by the scan.** `b8m_atoms.struct_vec` drops the residual
   entries that Lemma F says vanish (τ_D, τ_b below ε^K, τ_v, ρ₄ below ε^{K+1}, parities, orders at x = 0). It records
   the largest dropped entry, but `atoms()` discards that record, and only `b8m_atoms.py`'s printout at the centre
   shows it. Over the box the dropped entries are balls containing 0 of radius up to 2.1×10⁵ (τ_v; `atoms_box.out`),
   so no run-time check is possible there. At the centre they are 5.9×10⁻⁷¹ (τ_D) to 1.8×10⁻⁶⁶ (τ_v;
   `atoms_centre.out`). The control `b8m_atoms.py --mutate=series` (S₁ scaled by 1.01) gives 15.08 for τ_D at the
   centre (`atoms_centre_mut_series.out`). Yet `b8m_scan.py --mutate=series` closes at ln n₀ = 14 with ratios
   (0.9466, 0.9840, 0.9659, 0.9779): the scan certifies bounds for a wrong series. Lemma F is proved, and
   `p2b_series.py` verified its orders exactly as polynomials in (A, ω) (P2b_review.md). `p2c_b8_series.py`'s check of
   the structure passes in this review's runs too (§5(b)). So the stored certificate is not affected, but the scan
   should still refuse a wrong series. Fix (not applied in this branch):

   ```diff
   --- a/solver/proof/b8m_atoms.py
   +++ b/solver/proof/b8m_atoms.py
   -def atoms(K, rA="0", rW="0", prec=256, verbose=False):
   +def atoms(K, rA="0", rW="0", prec=256, verbose=False, rems_out=None):
   @@ (end of atoms)
   +    if rems_out is not None:
   +        rems_out.update(rems)
        return D, consts
   --- a/solver/proof/b8m_scan.py
   +++ b/solver/proof/b8m_scan.py
    at = AT.atoms(K, OPTS.get("rA", "0"), OPTS.get("rW", "0"))
   +rc = {}
   +AT.atoms(K, "0", "0", rems_out=rc)                 # Lemma F's zeros at the box centre
   +if max(rc.values()) > arb("1e-50"):
   +    sys.exit("structural zeros of Lemma F fail at the centre: " + str({k: float(v) for k, v in rc.items()}))
   ```
5. **F5 (minor): a float-keyed `max`.** `b8_alg.bsup` and `improve`'s `bS` and `bbn` take
   `max(..., key=float)`. Two exact points with the same double pick the first, which can be smaller by less than one
   ulp, a relative 1.1×10⁻¹⁶. The smallest closure margin at ln n₀ = 14 is 0.0161 (`arc_numbers.out`), so no verdict
   can change. The values are exact points, so the arb comparison is exact:

   ```diff
   --- a/solver/proof/b8_alg.py
   +++ b/solver/proof/b8_alg.py
    def bsup(b, regions):
   -    return max((bsup_r(b, r) for r in regions), key=lambda v: float(v))
   +    return max(bsup_r(b, r) for r in regions)
   --- a/solver/proof/b8m_bounds.py
   +++ b/solver/proof/b8m_bounds.py
   -    bS = max((up(E.bsup_r(loc, r) + gam[r] * E.bsup(integ, PATH_P[r])) for r in XREG), key=float)
   +    bS = max(up(E.bsup_r(loc, r) + gam[r] * E.bsup(integ, PATH_P[r])) for r in XREG)
   -    bbn = max((up(E.bsup_r(gl, r) + fac * E.bsup(gi, PATH_Q[r])) for r in XREG), key=float)
   +    bbn = max(up(E.bsup_r(gl, r) + fac * E.bsup(gi, PATH_Q[r])) for r in XREG)
   ```
6. **F6 (minor): a NaN in a near-region cell would be dropped without notice.** `kernel_consts` keeps the largest
   cell gain by `g if g > gN[reg] else gN[reg]`, and a NaN compares false. No NaN arises today (§2). The control
   `nan_probe.py --mutate=nan` feeds one NaN into a cell. The probe reports it, but `kernel_consts` returns the same
   gains and the closure still passes (`nan_probe_L14_mut_nan.out`). A NaN elsewhere fails safe: in `bsup` it makes
   `P(h) < h` false. Fix:

   ```diff
   --- a/solver/proof/b8m_bounds.py
   +++ b/solver/proof/b8m_bounds.py
                g = up(Kr * Qa.sqrt() / ((n0 - 1) * sstar) + arcp)
   +            if not g.is_finite():
   +                raise ValueError("kernel cell not finite")
   ```
7. **F7 (minor): `outer` is not validated, and arc mode has no x_F guard.** Every value of `--outer` other than `full`
   gives arc mode, and the record stores the typo. The guard n₀^γ > x_F exists only for `arc=True` (`b8m_h8.py`'s
   region A). Without it an empty far region gives bounds that are still valid, only wasteful, and every row run has
   n₀^0.3 > 20 (§2). Fix:

   ```diff
   --- a/solver/proof/b8m_bounds.py
   +++ b/solver/proof/b8m_bounds.py
   +        if outer not in ("full", "arc"):
   +            raise ValueError(f"outer must be full or arc, not {outer!r}")
            if outer == "full":
                self.Rout = (self.kappa1 * n / (la.cos(self.kappa) * la.log(n))).sqrt()
            else:
                self.Rout = la.pow_arb(n, self.gamma0)
   +            if not self.Rout > self.xF:
   +                raise ValueError("n_0^gamma0 below x_F")
   ```
8. **F8 (minor): Lemma D for the arc radius is not stated.** The code's comment "ρ_max(n) = (1 + R_out(n))²/n is
   decreasing in n for n ≥ n₀ (Lemma D of the notes)" cites a lemma proved for R′_n only (B8_constants.md §1.3). For
   R_out = n^γ it is one line: d/dn [(1 + n^γ)²/n] = (1 + n^γ)n⁻²((2γ − 1)n^γ − 1) < 0 for γ < 1/2. *Proved* here. It
   belongs with F1's statement.
9. **F9 (minor): the explanation of the threshold.** 4.4.7 says the c lower bound "in arc mode … fires below
   ρ_max = 0.0042", as if arc mode had a closing radius. With γ = 0.2 (`--gamma0=0.2`) ρ_max is ten times smaller,
   yet ln n₀ = 13.75 closes (ρ_max 2.96×10⁻⁴) and 13 still fails (4.73×10⁻⁴; `gamma02_L13.75_L13.jsonl`). The
   threshold near 13–14 is mostly a condition on n₀ itself, through the near regions (§1: N1 carries P_S at 14), with a
   small part from F. It is also a limit of the certificate's design, not of B8: #1061's bootstrap, with radial cells
   on N1, closes in arc mode at 13.75, 13 and 12 and fails at 11 (§5(b)). The verdict HIGHER and the numbers of 4.4.7
   are right for `b8m_scan.py`. Only the "Why" needs this.
10. **F10 (minor): records.** `arc_scan/run.log` says the scan ran on "main 4bc8d4db + the b8m_scan.py record fix
    (uncommitted at run time)". The fix is 0f91c731, and this review's rerun at 6a85d7fc reproduces the stored rows
    (§7). `arc_scan/` has no README.md, and `I366-mac/README.md` does not list it.
11. **F11 (minor): documentation.** `b8m_bounds.py`'s usage line shows `--xF=5` (the default is 20) and `--kappa1`,
    which arc mode ignores. `Geo`'s two switches are easily confused: `outer="arc"` cuts the domain at n^γ, while
    `arc=True` only adds the region A of `b8m_h8.py`.
12. **F12 (minor): the registered controls do not test arc mode.** `PLAN.md`'s controls are full-mode reruns (73.89
    reproduces, 58 fails). The failing rows below 14 show that the arc test can refuse, but no registered control broke
    an arc-mode input. §4 adds such controls.

## 4. Mutation controls

Each control breaks one input and must make the arc-mode scan refuse at a row where it closes (ln n₀ = 14). The new
options are a separate commit (`b8m_bounds.py --mutate=gain2|ray_sign`, `b8m_atoms.py --mutate=series`). After it, the
unmutated arc row at 14 and the full row at 73.89 are identical to before, apart from the time field (`unmut_L14.jsonl`
against `base_L14.jsonl`; `unmut_full_L73.89.jsonl` against the stored `b8m_scan_K4_box.log`).

| control | what is broken | ln n₀ = 14 | context |
|---|---|---|---|
| `--gamma0=0.33` | the far box at the radius n^0.33, past the arc's bound: ρ_max 8.74×10⁻³ | refuses (c lower bound) | at 20, ρ_max is 1.12×10⁻³ and it closes: there the radius is no longer past the bound |
| `--mutate=gain2` | Lemma K's gains γ_N0, γ_N1, γ_F doubled | refuses (c lower bound) | at 20 it closes (largest ratio 0.9901): the margin there absorbs a factor 2 |
| `--mutate=ray_sign` | the sign of Re(λ dx) on the ray, growth for decay | refuses (s_* not positive) | |
| `--mutate=series` | S^K's first order scaled by 1.01 | **closes: not caught** | F4 |
| `arc_p2b8.py --gamma=33/100` | the second computation's far box past the bound | caught: P(h) < h fails, agreement fails | §5 |
| `nan_probe.py --mutate=nan` | one NaN in a near-region cell | the probe reports it | `kernel_consts` does not (F6) |

## 5. Second computations

**(a) P2's interval code at the scan's h.** `review_366/arc_p2b8.py` recomputes the arc-mode closure at the h of
`b8m_scan.py`'s rows with the P2 review's code in mpmath interval arithmetic (`review_p2/p2_b8.py`, `p2_alg.py`,
`p2_atoms.py`, `p2_lc.py`; left unfinished when that agent was stopped, commit 456f7f5b, and run here as is). It
replaces the far box with ρ_max = (1 + n₀^{3/10})²/n₀, where γ = 3/10 is an exact rational and ln n₀ is exact. It checks
P(h) < h and the agreement of P(h) and of the kernel constants with the `b8m_scan.py` record (`p2b8_arc_L14_L16.out`):

| ln n₀ | closure | kernel constants, largest relative difference | P(h), relative differences (V, S, β, c) |
|---|---|---|---|
| 14 | P(h) < h | 1.9×10⁻⁶ (H_F) | −1.3×10⁻⁹, −4.5×10⁻⁶, −6.7×10⁻⁶, +1.6×10⁻⁶ |
| 16 | P(h) < h | 1.9×10⁻⁶ (H_F) | −1.3×10⁻⁹, −2.8×10⁻⁵, −3.2×10⁻⁴, −5.5×10⁻⁵ |

Its control, the far box at γ = 33/100, fails both checks (`p2b8_arc_L14_gamma033.out`).

**What it shares with `b8m_scan.py`.**
- The statements: B8_constants.md §§1–6 (model, Lemmas W, R, K, B8.a), and the settings κ, δ, x_F, r₁, K, the box
  centre and its half-widths.
- The structure of the improvement map. `p2_b8.improve` follows `b8m_bounds.improve` term by term, because P2 wrote it
  after reading the certificate code (P2b_review.md, "Order of work"). A term missing from both is not caught.
- The h, read from `b8m_scan.py`'s record and widened by 10⁻¹² (relative).

**What it does not share.** The arithmetic (mpmath intervals, not arb), the formal series and atoms (P2's own
recursion from the original equations), the bound algebra, the region boxes, ρ_max and the kernel constants. One bound
differs on purpose: `p2_b8` bounds |xc′| by |xc^K′| + |xR_c′| (P2's F3), not by |[cβ]|. Both are valid for the
solution, and the disagreements stay below 3.2×10⁻⁴.

**(b) #1061's bootstrap with its own h.** `review_p2c/p2c_b8_boot.py` (notes/P2_remaining.md §7) is a second
implementation of B8.a's map, written from B8_constants.md §§3–7 before the certificate code was opened. Its design
differs: radial cells on N0, N1 and the ray, each with its own Lemma K gain; bounds affine in h; closure tested at
h* + tu. `review_366/arc_p2c.py` replaces its outer radius R′_n by n₀^{3/10} (γ an exact rational) and runs its
`run_L0` unchanged. It first checks Lemma F's structural zeros itself (PASS). It takes no constant from `b8m_scan.py`
(`p2c_arc_L40_L20.out`, `p2c_arc_L14_L13.75.out`, `p2c_arc_L13_L11.out`):

| ln n₀ | ρ_max | closes | its h (V, S, β, c) |
|---|---|---|---|
| 40 | 1.13×10⁻⁷ | yes | 7.019×10⁴, 1.891×10⁵, 2.200×10⁵, 4.943×10⁴ |
| 30 | 6.15×10⁻⁶ | yes | 7.532×10⁴, 2.029×10⁵, 2.200×10⁵, 4.944×10⁴ |
| 20 | 3.37×10⁻⁴ | yes | 1.170×10⁵, 3.153×10⁵, 2.226×10⁵, 4.996×10⁴ |
| 14 | 3.81×10⁻³ | yes | 3.570×10⁵, 9.615×10⁵, 2.605×10⁵, 5.875×10⁴ |
| 13.75 | 4.22×10⁻³ | yes | 3.963×10⁵, 1.067×10⁶, 2.669×10⁵, 6.040×10⁴ |
| 13 | 5.74×10⁻³ | yes | 5.953×10⁵, 1.603×10⁶, 2.978×10⁵, 6.883×10⁴ |
| 12 | 8.69×10⁻³ | yes | 1.791×10⁶, 4.823×10⁶, 4.592×10⁵, 1.194×10⁵ |
| 11 | 1.32×10⁻² | no: the iterate passes 10¹¹ | — |

At 14 its far-region constants agree with the certificate's: s_* 0.25023, K_F 1.2492, H_F 13.141, N_F 262.11 and
γ_F 0.17798, against 0.25023, 1.2491, 13.140, 262.11 and 0.17797. Its h is much smaller than the certificate's
(h_S 9.615×10⁵ against 9.381×10⁷), because its cells resolve N1, where the certificate's one box binds (§1). It shares
with `b8m_scan.py` the statements, the settings and python-flint 0.9.0 with FLINT 3.6.0. It shares no code: its series
(`p2c_b8_series.py`), arithmetic (`p2c_b8_alg.py`), cells and kernel gains are its own. Its own review is still open
(notes/P2_remaining.md §7.5, "Not done").

## 6. What B8 in arc mode delivers to B5(1)

`b8m_h8.py 4 L0 --log=... --outer=arc --rA=2e-6 --rW=2e-6` re-verifies P(h) < h at the row's h and bounds W on the
inner arc |x| = n^0.3 (`h8_arc_rows.out`, `h8_arc_L14.out`). δ_ref = (1, 200, 10, 20).

| ln n₀ | ρ_max | δ_P | δ_Φ (its remainder part) | δ_C | δ_ϑ | (H8)(ii) |
|---|---|---|---|---|---|---|
| 73.89 | 1.46×10⁻¹³ | 8.23×10⁻⁵ | 76.87 (0.300) | 3.231 | 6.463 | proved |
| 60 | 3.78×10⁻¹¹ | 8.23×10⁻⁵ | 81.39 (4.82) | 3.231 | 6.463 | proved |
| 50 | 2.06×10⁻⁹ | 8.23×10⁻⁵ | 112.2 (35.6) | 3.231 | 6.463 | proved |
| 40 | 1.13×10⁻⁷ | 8.66×10⁻⁵ | 339.9 (263.3) | 3.231 | 6.463 | fails (δ_Φ) |
| 30 | 6.15×10⁻⁶ | 3.18×10⁻⁴ | 2034 (1957) | 3.231 | 6.475 | fails |
| 20 | 3.37×10⁻⁴ | 0.0183 | 2.451×10⁴ | 3.239 | 10.67 | fails |
| 16 | 1.69×10⁻³ | 1.026 | 2.365×10⁵ | 3.290 | 67.75 | fails |
| 14 | 3.81×10⁻³ | 134.7 | 7.281×10⁶ | 4.258 | 2519 | fails |

At 73.89 arc mode gives δ_Φ = 76.87, a little below full mode's certified 79.04 (B8_constants.md §8.3), since the
smaller ρ_max lowers h_S. Below ln n₀ = 50 the remainder part takes over (F2).

## 7. Comparison with the stored scan

Opened after §§1–6 were drafted. `I366-mac/arc_scan/arc_K4.log` and `arc_K4_fine.log`: arc mode closes at 73.89 and
every row down to 14, and fails with "c lower bound" at 13.75 and below. This review's reruns agree. The rows at 73.89,
50, 40 and 30 are identical (closure, h, P(h), kernel, ρ_max). At 20, 16 and 14 the kernel and the verdict are
identical, and h differs in the trailing digits only, because the iterations start from different warm starts
(h_S at 14: 9.3811410×10⁷ stored, 9.3811441×10⁷ here, from 0). The stored verdict HIGHER (threshold in (13.75, 14]) and
the controls of `PLAN.md` are confirmed. The last comment on #366 repeats 4.4.7, so F1–F3 and F9 apply to it too.

## 8. Proposed text

For P7_scope.md 4.4.7, replacing the "Status" and "What it changes" bullets (the README and the papers are not touched
here):

> - **Status.** *Certified* (`b8m_scan.py`, `b8m_bounds.py`; reviewed in proof/B8_arc_review.md): for every n ≥ e¹⁴
>   and every parameter in the box of 7.1, the centre-regular solution with c(0) = c^K(0) continues to
>   𝒟ₙᵃʳᶜ = {|x| ≤ n^0.3, 0 ≤ arg x ≤ π/4 + κ/2} minus |x − 1| < δ/2, with B8's four bounds and
>   h = (3.681×10⁷, 9.381×10⁷, 4.875×10⁶, 9.699×10⁵). Lemmas W, R, K and B8.a–b hold on 𝒟ₙᵃʳᶜ as on 𝒟_n, and
>   (1 + n^γ)²/n decreases for γ < 1/2.
> - **What it changes.** B8's closure is not what binds. (H8)(ii) from these constants (`b8m_h8.py --outer=arc`)
>   holds at ln n₀ = 50 and fails at 40 (δ_Φ = 340 > 200), so with γ = 0.3 and K = 4 the B8 side needs ln n₀ between
>   40 and 50, above the best estimate of 4.4.4. That is for the certificate's h: #1061's bootstrap closes with
>   h_S = 1.891×10⁵ at 40, against 6.080×10⁵, which would lower it. Both rows are for c(0) = c^K(0). The light-cone
>   normalization also closes with d₀ = 10⁷, but d₀ is certified only at ln n₀ = 73.89.

For the "Why" bullet: "with γ = 0.2, ln n₀ = 13.75 closes and 13 fails, so the threshold is mostly a condition on n₀
through the near regions, not a closing radius; #1061's bootstrap, with finer cells there, closes down to 12" (F9).
For P7_scope.md §7, the discrepancy of F2.

## 9. Reproduce

From `solver/proof`, with the raw-data folder as OUT (two processes at a time):

    OUT=<raw-data clone>/I366-mac/arc_review PY=python3 ./review_366/run_review.sh

`run_review.sh` lists every run of §§4–7, and its outputs are in `I366-mac/arc_review/` (raw-data commit 29528aaa) with
python-flint 0.9.0, FLINT 3.6.0 and mpmath 1.3.0. `review_366/arc_numbers.py` prints the derived numbers quoted above.

## 10. Follow-ups F3 to F7

Branch `fix/i366-followups`, one commit per finding. Raw output: folder `I366-mac/followups/` of the raw-data
repository (commit e6f23da59), whose README.md lists every command.

**Invariance.** After each of the five commits the stored rows were rerun: the arc row at ln n₀ = 14, the arc rows
73.89 to 16 and the full row at 73.89. Every record is identical to the one in `arc_review/` once the field `time` is
dropped (`inv_F4/` to `inv_F7/`, `inv_F3/`). The comparison catches a change of h_S by one ulp
(`invariance_control.out`).

| finding | change | control | result |
|---|---|---|---|
| F4 | `b8m_scan.py` recomputes the atoms at the box centre and exits with no record if an entry removed as a structural zero of Lemma F exceeds 10⁻⁵⁰ | `--mutate=series` at 14 | exits 1, on τ_D 15.08, τ_b 11.66 and τ_v 0.0797 |
| F5 | `b8_alg.bsup` and the two maxima of `improve` compare exact points, with no key | `review_366/max_check.py --mutate=float_key` | the check passes; the control fails both parts: a planted pair 1 and 1 + 2⁻⁸⁰, and a keyed max in the scanned source |
| F6 | `kernel_consts` refuses a cell gain that is not finite | `--mutate=nan` at 14: ‖H′‖ of the first cell of N1 is NaN | fails with "kernel cell not finite". Before the check, the same mutation gave the record of `base_L14` |
| F7 | `Geo` refuses an `outer` other than full and arc, and in arc mode n₀^γ ≤ x_F | `--outer=Arc` at 14; `--gamma0=0.2` at 13.75 | both exit 1 |
| F3 | `b8m_lc.py --outer=arc [--gamma0=0.3]`: the outer radius n^γ, with the guards n₀^γ > x_F and γ < 1/2 | `--outer=Arc`, `--gamma0=0.5`, arc mode at ln n₀ = 9 | each exits 1 |

The review's NaN probe confirms F6: unmutated it sees no non-finite ball, and with its own NaN (`--mutate=nan`)
`kernel_consts` now raises (`F6_nan_probe_L14.out`).

**F7 refuses F9's γ = 0.2 run.** Its first row, ln n₀ = 13.75 at γ = 0.2, is the second control of F7: there n₀^γ is
below x_F, and the far region is empty. So `gamma02_L13.75_L13.jsonl` cannot be rerun as stored. Its reading in F9
stands for the code that made it. A rerun would need an x_F below n₀^γ, which changes the regions.

**F3: Lemma LC in arc mode at ln n₀ = 50.** `b8m_lc.py 4 50 --outer=arc --rA=2e-6 --rW=2e-6 --lip`
(`F3_lc_arc_L50.log`, 85 s on one process, so no Linux runner was needed):
- the closure P̂(h) < h holds in every component and band, with ratios at most 0.990, after 4 iterations from 0;
- the gauge offset is d₀ = 3.586×10⁶ ≤ 10⁷;
- the Lipschitz matrix has Perron root 1.8×10⁻⁴ and certified θ = 0.0479 < 1.

d₀ is the same to all printed digits as in full mode at 73.89. It is bounded from the bands N0, Na and L, whose
paths do not reach the far region, and those constants agree between the two records to 2.2×10⁻⁶ or better
(`F3_lc_bands_compare.out`). The far region does change: h_S on F is 1.89×10⁵ in arc mode at 50, against 4.12×10⁷ in
full mode at 73.89.

Two checks of the new mode:
- its far-region kernel (s_*, H_F, N_F, K_F, γ_F) is identical to that of the B8 arc row at 50, and differs from the
  row at 40 (`F3_kernel_compare.out`), so the two arc modes use the same hypotheses;
- full mode is unchanged: `b8m_lc.py 4 73.89 --rA=2e-6 --rW=2e-6 --lip` reproduces `b8m_lc_K4.log` and
  `b8m_lc_lip.json` exactly, apart from the time fields (`F3_lc_full_compare.out`).

So Lemma LC holds on the arc sector {0 ≤ arg x ≤ α, |x| ≤ n^0.3}, which contains L, for every n ≥ e⁵⁰, with
|d|₁ ≤ 10⁷n⁻⁵. This is *certified* by `b8m_lc.py` in arc mode, with the assumptions of the full-mode lemma and Lemma D
for n^γ (F8). The arc mode of `b8m_lc.py` has had no independent review. With it, the light-cone-gauge solution at
ln n₀ ≥ 50 is B8's solution for a normalization with |d|₁ ≤ 10⁷n⁻⁵. What the chain needs next was not run: B8 in arc
mode with `--d0=1e7` at 50 (the review's d₀ = 10⁷ rows are at 14, 16 and 20) and (H8)(ii) from those constants.

**Left.**
- `b8m_scan.py 4 50 --outer=arc --rA=2e-6 --rW=2e-6 --d0=1e7 --log=FILE`, then `b8m_h8.py 4 50 --log=FILE
  --outer=arc --rA=2e-6 --rW=2e-6 --d0=1e7`: whether (H8)(ii) still holds at 50 with the light-cone offset.
- `b8m_lcj.py` and `b8m_lc_numcheck.py` pick a record by L0 and build `GeoLC` in full mode, so an arc record must not
  share a log with full-mode records until they read `outer`.
- `b8m_h8.py` and `b8m_lc.py` compute their own atoms and do not repeat F4's check.
- `b8m_bounds.Geo` has no γ < 1/2 guard in arc mode. (The float-keyed maxima of F5's pattern are gone: §11.)
- Lemma LC is stated in [B_chain.md](B_chain.md) §13, not in B8_constants.md, so its arc-mode text is proposed for
  B_chain.md below.

**Proposed text** (a separate agent applies it).

For [P7_scope.md](../notes/P7_scope.md) 4.4.7:
- "Controls" bullet, append: "In arc mode at 14, `--mutate=gain2`, `ray_sign`, `series` and `nan` and
  `--gamma0=0.33` refuse (proof/B8_arc_review.md §§4 and 10)."
- "Status" bullet, append: "The scan checks Lemma F's structural zeros at the box centre before it runs."
- "What it changes" bullet, replace the last sentence ("The light-cone normalization … only at ln n₀ = 73.89.") by:
  "Lemma LC in arc mode (`b8m_lc.py --outer=arc`) holds at ln n₀ = 50 with d₀ = 3.59×10⁶ and θ = 0.048
  (proof/B8_arc_review.md §10), so at ln n₀ ≥ 50 the light-cone-gauge solution is B8's for a normalization with
  |d|₁ ≤ 10⁷n⁻⁵. B8 and (H8)(ii) with that offset have not been run at 50."

For [B8_constants.md](B8_constants.md):
- §1.3, after Lemma D: "In arc mode (`Geo(outer="arc")`: R_out = n^γ, which needs n₀^γ > x_F), ρ_max(n) =
  (1 + n^γ)²/n is decreasing for γ < 1/2, since its derivative is (1 + n^γ)n⁻²((2γ − 1)n^γ − 1) < 0."
- §2, last paragraph, after "(≤ 1.8×10⁻⁶⁶; `b8m_atoms_K4.log`)": "`b8m_scan.py` repeats this check before every run
  and exits with no record if a removed entry exceeds 10⁻⁵⁰. With S's first order scaled by 1.01 (`--mutate=series`)
  it exits on τ_D = 15.08."
- §9, the row "structural zeros of the atoms at the centre", mutation column: "S's first order × 1.01
  (`b8m_scan.py --mutate=series`): τ_D 15.08, the scan exits". A new row: "near-region cells of Lemma K finite |
  `b8m_bounds.kernel_consts` | refuses a cell that is not finite | ‖H′‖ of one cell NaN (`--mutate=nan`): refuses".

For [B_chain.md](B_chain.md) §13.4, a closing paragraph: "*Arc mode.* `b8m_lc.py --outer=arc` cuts Σ_n at
|x| = n^0.3, as B8's arc mode does. At ln n₀ = 50 it closes with ratios at most 0.990, d₀ = 3.59×10⁶ and θ = 0.0479
(raw `I366-mac/followups/F3_lc_arc_L50.log`), so the lemma holds on that sector for every n ≥ e⁵⁰ with the same bound
|d|₁ ≤ 10⁷n⁻⁵. d₀ is unchanged, since it comes from the bands N0, Na and L, which the far region does not enter."

**A separate agent's check of the follow-ups** (main, raw `I366-mac/lc_chain/` 37c90a8bc). The code of F3 to F7 was
read: the maxima of F5 compare exact points (every value is an `up()` point), and `b8m_lc.py`'s arc mode changes only
R_out and ρ_max, as `b8m_bounds.py`'s does. Rerun on the Mac at 67d32049: the three invariance sets are identical apart
from `time`, `--mutate=series` and `--outer=Arc` exit 1, and `b8m_lc.py 4 50 --outer=arc` reproduces `F3_lc_arc_L50.log`
apart from the times. The link left open above was then run:

| ln n₀ | Lemma LC, arc: d₀, θ | B8 arc, `--d0=1e7` | (H8)(ii): δ_Φ (δ_ref 200) |
|---|---|---|---|
| 50 | 3.586×10⁶, 0.0479 | closes, re-verified | 114.664, proved |
| 45 | 3.586×10⁶, 0.0483 | closes, re-verified | 180.125, proved |
| 40 | not run | closes, re-verified | 358.117, not proved |

So in the light-cone gauge the B8 side of the chain holds from ln n₀ = 45 (certified by `b8m_scan.py`, `b8m_bounds.py`,
`b8m_lc.py` and `b8m_h8.py` in arc mode; `b8m_lc.py`'s arc mode has no second implementation).

**The gaps left above, and ln n₀ from 40 to 45** (branch `wip/i366-lc4045`, one commit per gap; raw
`I366-mac/lc_40_45/`, raw-data commit 93f5891ef, whose README.md lists every command). All four "Left" items above are
closed.

| gap | change | control | result |
|---|---|---|---|
| 1 | `b8m_lcj.py` and `b8m_lc_numcheck.py` take `--outer=full\|arc` and refuse a record of the other mode. `b8m_lcj.py` refuses an arc record, and in full mode checks u* ≤ Z_B = R′²_{n₀}/n₀ = 0.0085 (Lemma D′) | `--mutate=ustar` (u* = 0.009), `--outer=arc` on `lc_chain/lc50.log`, `--mutate=outer` on a log with the full and then an arc record at 73.89 | each exits 1. On that log the old `b8m_lcj.py` took the arc record and failed its recheck, and the old `b8m_lc_numcheck.py` used it with no notice |
| 2 | `b8m_atoms.centre_zeros` (Lemma F's structural zeros at the box centre, bound 10⁻⁵⁰), called by `b8m_scan.py`, `b8m_h8.py` and `b8m_lc.py` before any bound | `--mutate=series`: the scan at 14, `b8m_h8.py` at 45, `b8m_lc.py` at 50 | each exits 1 with no record, on τ_D 15.08. Before, `b8m_h8.py` proved (H8)(ii) at 45 and `b8m_lc.py` closed at 50 with the wrong series |
| 3 | `b8m_lc.py`'s maxima (the candidates, s_*, J_arc, the printed matrix entries) compare exact points; `review_366/max_check.py` scans `b8m_lc.py` too | `max_check.py --mutate=float_key_lc` | the check passes and the control fails; on the old `b8m_lc.py` the check finds its five keyed maxima |
| 4 | `b8m_bounds.Geo` refuses γ ≥ 1/2 in arc mode and with the arc region A of `b8m_h8.py` | `--gamma0=0.5` (scan and `b8m_bounds.py` at 14), `--gamma=0.5` (`b8m_h8.py` at 45) | each exits 1. The old code wrote a failed scan record at 14 |

*Why gap 1 refuses arc records.* Lemma J (B_chain.md §14) needs Y^± in 𝒦_h on the whole Stokes segment (1, x*],
x* = (nu*)^{1/2}. The arc sector ends at n^0.3, and x*/n^0.3 = u*^{1/2}n^{0.2} grows without bound, so the arc-mode
certificate does not contain the segment. `b8m_lc_numcheck.py` samples only N0, Na and L (|x| ≤ 1.02), inside either
domain; on the arc record at 45 its three checks pass.

*Invariance.* After gap 1, `b8m_lcj.py` and `b8m_lc_numcheck.py 1000` reproduce `b8m_lcj.log`, `b8m_lcj.json` and
`b8m_lc_numcheck_n1e3.log` exactly, also from the mixed log, and `--mutate=kernel` and `Om` give the stored verdicts.
After each of gaps 2 to 4, the sets that touch the changed code were rerun: the B8 rows (arc 14, arc 73.89 to 16, full
73.89) against `arc_review/`, `b8m_h8.py` at 40, 45 and 50 with d₀ = 10⁷ against `lc_chain/`, Lemma LC full at 73.89
and arc at 50 with their matrices against `b8m_lc_K4.log`, `b8m_lc_lip.json` and `followups/F3_lc_arc_L50*`, and
Lemma J. Every record is identical apart from the time fields.

*The scan.* The forecast was pushed before any run (raw 4fde44817, `forecast.py`): verdicts as at 40 and 45, and
δ_Φ = remainder + series + η with the series part linear in ln n₀ and the remainder log-linear between 40 and 45. Its
stored rate is d ln R/d ln n₀ = −0.200, so the remainder goes like n₀^(−1/5). At the code of gap 4 (a1da6cfd):

| ln n₀ | Lemma LC, arc: d₀, θ | B8 arc, `--d0=1e7` | δ_Φ (δ_ref 200) | forecast δ_Φ | (H8)(ii) |
|---|---|---|---|---|---|
| 40 | 3.586×10⁶, 0.0494 | closes (stored) | 358.117 (stored) | | not proved |
| 41 | 3.586×10⁶, 0.0491 | closes, re-verified | 307.065 | 307.072 | not proved |
| 42 | 3.586×10⁶, 0.0489 | closes, re-verified | 265.274 | 265.282 | not proved |
| 43 | 3.586×10⁶, 0.0486 | closes, re-verified | 231.063 | 231.068 | not proved |
| 44 | 3.586×10⁶, 0.0485 | closes, re-verified | 203.055 | 203.058 | not proved |

Every Lemma LC row closes after 4 iterations, with ratios at most 0.990. The forecast scores 25 of 27 (`score.out`):
every verdict and every δ_Φ is a hit, and θ at 40 and 41 is a miss (forecast 0.0487 and 0.0486, from a linear
extrapolation of 45 and 50). So in the light-cone gauge the B8 side of the chain holds at ln n₀ = 45 and not at any
integer from 40 to 44: 45 is the smallest integer at which it holds. At 44 δ_Φ = 203.055 is just above 200. By the
forecast's form δ_Φ crosses 200 at ln n₀ = 44.12 (an interpolation, not a run). This is *certified* by `b8m_scan.py`,
`b8m_bounds.py`, `b8m_lc.py` and `b8m_h8.py` in arc mode for the rows that hold; `b8m_lc.py`'s arc mode still has no
second implementation.

*Found.* The arc-mode chain has no (H-J). 4.4.7 of P7_scope.md, B_chain.md §13.4 and #366 say that the B8 side
holds from 45, which is right for Lemma LC, B8 and (H8)(ii). Lemma J is certified only from the full-mode record at
73.89, and by the paragraph above an arc record cannot serve it. Theorem B(1)'s chain below 73.89 needs another proof
of (H-J), for example on (n^0.3, x*] from B5(1)'s bounds.

**Proposed text** (a separate agent applies it).

For [P7_scope.md](../notes/P7_scope.md) 4.4.7, "What it changes" bullet, replace from "Lemma LC in arc mode
(`b8m_lc.py --outer=arc`) holds at ln n₀ = 50" to the end by: "Lemma LC in arc mode (`b8m_lc.py --outer=arc`) holds
at ln n₀ = 50 and at every integer from 40 to 45, with d₀ = 3.59×10⁶ and θ at most 0.0494 (proof/B8_arc_review.md
§10). In that gauge (`--d0=1e7`) B8 in arc mode closes there, and (H8)(ii) is proved at ln n₀ = 50 and 45 (δ_Φ = 114.7
and 180.1) and fails at every integer from 40 to 44 (δ_Φ = 358.1 down to 203.1; raw `I366-mac/lc_chain/`,
`I366-mac/lc_40_45/`). So in the chain's light-cone gauge the B8 side holds from ln n₀ = 45, the smallest integer at
which it does. Lemma J is not part of this: the arc sector does not contain its segment (1, x*], so (H-J) below 73.89
needs another proof." For §7, a new item: "6. 4.4.7 and B_chain.md §13.4 say the B8 side of the chain holds from
ln n₀ = 45 in the light-cone gauge. That covers Lemma LC, B8 and (H8)(ii), not (H-J): Lemma J needs 𝒦_h on (1, x*],
x* = (nu*)^{1/2}, beyond the arc sector |x| ≤ n^0.3 ([proof/B8_arc_review.md](../proof/B8_arc_review.md) §10, #366)."

For [B8_constants.md](B8_constants.md):
- §1.3, the arc-mode paragraph after Lemma D, append: "`Geo` refuses γ ≥ 1/2, in arc mode and for the arc region A
  of `b8m_h8.py`."
- §2, replace the sentences from "`b8m_scan.py` repeats the check" by: "`b8m_scan.py`, `b8m_h8.py` and `b8m_lc.py`
  repeat the check (`b8m_atoms.centre_zeros`) before every run and exit with no record if a removed entry exceeds
  10⁻⁵⁰. With S's first order scaled by 1.01 (`--mutate=series`) each exits on τ_D = 15.08; before the check,
  `b8m_h8.py` proved (H8)(ii) at ln n₀ = 45 and `b8m_lc.py` closed at 50 with that series."
- §9, the row "structural zeros of the atoms at the centre", mutation column: "S's first order × 1.01
  (`--mutate=series` in `b8m_scan.py`, `b8m_h8.py`, `b8m_lc.py`): τ_D 15.08, each exits".

For [B_chain.md](B_chain.md) §13.4, the *Arc mode* paragraph, replace from "At ln n₀ = 45 it closes" to the end by: "It
closes at every integer ln n₀ from 40 to 45 with d₀ = 3.59×10⁶ and θ at most 0.0494 (raw `I366-mac/lc_40_45/`). With
that offset (`--d0=1e7`) B8 in arc mode closes there, and (H8)(ii) is proved at 45 and 50 and fails from 40 to 44 (raw
`I366-mac/lc_chain/`, `I366-mac/lc_40_45/`), so the B8 side holds from ln n₀ = 45. The arc sector does not contain the
segment (1, x*] of §14, since x*/n^0.3 = u*^{1/2}n^{0.2} grows, so Lemma J does not apply to the arc-mode certificate
and `b8m_lcj.py` refuses an arc record. `b8m_lc.py` checks Lemma F's structural zeros at the centre before it runs.
The arc mode was reviewed by reading it against `b8m_bounds.py`'s arc mode (#366); it has no second implementation."
For §13.5, append: "`b8m_lc_numcheck.py 1000 --outer=arc` on the arc record at ln n₀ = 45 passes all three checks
(raw `I366-mac/lc_40_45/gap1/numcheck_arc_L45.out`)."

*Commands* (from `solver/proof`, with the raw-data folder `I366-mac/lc_40_45/` as `OUT`): `$OUT/scan.sh` runs the scan
(`b8m_lc.py 4 L --outer=arc --rA=2e-6 --rW=2e-6 --lip` for L = 40 to 44, then `b8m_scan.py 4 L --outer=arc --rA=2e-6
--rW=2e-6 --d0=1e7 --log=...` and `b8m_h8.py 4 L --log=... --outer=arc --rA=2e-6 --rW=2e-6 --d0=1e7` for 41 to 44),
`python3 $OUT/score.py $OUT $OUT/../lc_chain` scores it; `$OUT/gap1.sh`, `gap2.sh`, `gap4.sh` run the controls, and
`$OUT/inv.sh TAG scan h8 lc lcj` the invariance sets.

## 11. Follow-up F5, remaining sites: `b8m_h8.py` and `b8m_lcj.py` (#366)

§10 left float-keyed maxima in `b8m_h8.py` and `b8m_lcj.py`. Each site was read first. Every value compared there is an
exact point (radius 0): `up(...)` or `E.bsup_r`, which rounds each partial sum up. So a plain `max` or `min` of arb
points compares them exactly, and the float key could only change the result when two distinct values share a double.
Then it returned the first of them.

| Site (main ea3ca738) | Values ordered | Feeds | Effect of the float key |
|---|---|---|---|
| `b8m_h8.py:242` `out[f] = max(per.values())` | the bounds of one field's harmonics | δ_f, compared with δ_ref in (H8)(ii) | could return a bound that is smaller than another by under one double: too small |
| `b8m_lcj.py:249` `supseg` | a coefficient's bound over the segment regions | the entries Γ_ij | too small |
| `b8m_lcj.py:269` `hH` | ‖H′‖ over the segment regions | hH, the backward factor kb, Γ | too small |
| `b8m_lcj.py:311` `min(opts)` | the two b-row bounds of a band (1/ρ and 1/(nρ²)) | the b-row | a larger option: too loose but sound |
| `b8m_lcj.py:312` `max(best)` | the b-row bounds over the bands | Γ_bj | too small |
| `b8m_lcj.py:334` θ | the row sums of Γ under the Perron weights | θ < 1 | too small |

Line numbers are those of ea3ca738; the task's list (226, 246, 288, 289, 311) had moved. Five of the six sites feed a
bound that must not be too small. No double was off in the runs below (the invariance), so no stored number is wrong.
The Perron weights of `perron` come from float64 power iteration, and any positive weights give a valid θ, so they are
not a site. `min(ws)` in `b8m_h8.py:83` takes exact Fractions.

*Fixes* (one commit per script, as 9b5e1d2c did for `b8m_lc.py`): b1db7ecb `b8m_h8.py`, ca18778e `b8m_lcj.py`. Each
`key=float` is removed.

*Control.* `review_366/max_check.py` (6dd17d5f) scans `b8_alg.py`, `b8m_bounds.py`, `b8m_lc.py`, `b8m_h8.py` and
`b8m_lcj.py`, and now flags a keyed `min` as well as a keyed `max`.

| Command, from `solver/proof/review_366` | Exit | Decisive line |
|---|---|---|
| `max_check.py` | 0 | `keyed max/min calls: none`, `PASS` |
| `max_check.py --mutate=float_key_h8` | 1 | `keyed max/min calls: b8m_h8.py:349`, `FAIL` |
| `max_check.py --mutate=float_key_lcj` | 1 | `keyed max/min calls: b8m_lcj.py:362`, `FAIL` |
| `max_check.py --mutate=float_key_lc` and `--mutate=float_key` | 1 and 1 | `FAIL` (unchanged) |

*Invariance.* The old code is `git archive` of origin/main (ea3ca738) in a temporary directory, with `key=float` still
at `b8m_h8.py:242` and five times in `b8m_lcj.py`. The new code is 6dd17d5f. Both ran on the same inputs:
`b8m_h8.py 4 L --log=I366-mac/lc_chain/arcL_d0.jsonl --outer=arc --rA=2e-6 --rW=2e-6 --d0=1e7` for L = 40, 45 and 50,
and `b8m_lcj.py --log=b8m_lc_K4.log --json=...` (ln n₀ = 73.89, as B_chain.md §14). The forecast was identical records.

| Run | Exit, old and new | stdout, stderr, json old vs new | Decisive line |
|---|---|---|---|
| `b8m_h8.py` at 40 | 1 and 1 | `cmp` identical | δ_Φ 358.117, NOT PROVED |
| `b8m_h8.py` at 45 | 0 and 0 | identical | δ_Φ 180.125, PROVED |
| `b8m_h8.py` at 50 | 0 and 0 | identical | δ_Φ 114.664, PROVED |
| `b8m_lcj.py` | 0 and 0 | identical, and `lcj.json` equals the stored `b8m_lcj.json` | θ = 0.17593, θ₀ = 5.8367×10⁻⁵, PROVED |

The three `b8m_h8.py` outputs also equal `I366-mac/lc_chain/h8_{40,45,50}_d0.out`. There are no time fields in these
outputs. No record changed, so the fixes close the pattern without changing a quoted number.
