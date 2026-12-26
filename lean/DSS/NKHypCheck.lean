import DSS.NKBindNums

/-!
# `BoxNumbers.CheckP`: `BoxNumbers.Check` without `hXA1` (#1329, leancurv, row 101)

`BoxNumbers.Check` (`NKBindNums`) has the field `hXA1 : 1 + ef ≤ XA`. The program's `XA` is the norm of `X′ A` on the odd harmonics, `Af = 1/√(1 + wlow²) + ef`
at most (`NKHypGrow.norm_a_le_odd`), which is below `1 + ef`: the even harmonic `(0, 0)` has `|a| = 1 + e`. So `hXA1` fails for the stored numbers. `CheckP` is
`Check` with that field left out and every other field the same; `Check.toCheckP` gives it from `Check`. The odd-harmonic condition replacing `hXA1` is an argument of
`NKHypParity.box_certificate2`: `Af ≤ XA`.
-/

set_option linter.unusedSectionVars false
set_option maxHeartbeats 800000

namespace DSS.NKBindNums

open Metric Set DSS.NKAlgebra DSS.NKFieldWF DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKBoxArith DSS.NKNodes DSS.NKNumbers DSS.NKCenterData DSS.NKWideContr DSS.NKWideB DSS.NKWideOm DSS.NKWideTau5 DSS.NKBindCol DSS.NKBindRes DSS.NKContrNumbers DSS.NKReal DSS.NKWideColumn

structure BoxNumbers.CheckP (ρ : ℝ) (n : BoxNumbers) : Prop where
  ha : 0 ≤ n.a
  hab : n.a < n.b
  hb : n.b < 1
  hN2 : 2 ≤ n.N
  hN1000 : n.N ≤ 1000
  hd1 : 1 ≤ n.d
  hK' : 0 < n.K'
  hη : 0 < n.eta
  hRR : n.r < n.R'
  hclose : (⟨n.R, n.Z, n.C, n.r⟩ : Nums).check
  hr1 : n.r < 1
  hfloor : 1 ≤ floor n.om
  hlen : n.om.length = n.K
  hρ : (n.rho : ℝ) = ρ
  hc0 : 0 < n.c₀
  hc0R : 0 < n.c₀R
  hcos : CosCheck n.N n.d n.cosK n.c₀
  hcosR : CosCheck n.N n.dR n.cosKR n.c₀R
  hd1R : 1 ≤ n.dR
  hvr : 1 < n.vr
  hrows : ∀ i < n.N, NodeArith n i
  hM₂ : Odd n.M₂
  hwlow : (n.fld.wlow : ℝ) ≤ floor n.om
  hef : (n.b : ℝ) ≤ n.ef
  hZn : (n.near.m + n.near.τ + n.near.ε) / n.c₀ + n.near.ε + n.near.τ ≤ n.near.Z
  hZw : (n.omc.m + n.omc.τ + n.omc.ε) / n.c₀ + n.omc.ε + n.omc.τ ≤ n.omc.Z
  hRr : (n.resc.m + n.resc.τ + n.resc.ε) / n.c₀R + n.resc.ε + n.resc.τ ≤ n.R
  hZ : max (max (n.near.Z : ℝ) n.Zwide) (max (zHigh ρ n.J n.ef n.fld.cn n.fld.Wn n.fld.Gn n.fld.y1 n.fld.z1 n.qq) n.omc.Z) ≤ n.Z
  hεn : 2 * (1 + (n.ell.XO : ℝ) * (2 + n.ell.A * opEll ρ n.ell.gH n.ell.kB n.ell.y1b n.ell.z1b n.ell.cb n.ell.Wb n.ell.Gb n.ell.r1b)) *
    ((n.vr : ℝ)⁻¹) ^ n.d / (n.vr - 1) ≤ n.near.ε
  hεw : 2 * (1 + (n.ell.XO : ℝ) * (n.ell.A * (n.ell.bW * opzEll ρ n.ell.gH n.ell.kB n.ell.z1b n.ell.cb n.ell.Wb n.ell.Gb n.ell.r1b) +
    n.ell.Ad * n.ell.Gb)) * ((n.vr : ℝ)⁻¹) ^ n.d / (n.vr - 1) ≤ n.omc.ε
  hεr : 2 * ((n.ell.XO : ℝ) * (n.ell.Yb + n.ell.A * n.ell.Gb)) * ((n.vr : ℝ)⁻¹) ^ n.dR / (n.vr - 1) ≤ n.resc.ε
  hq : qEll (n.ell.gH : ℝ) n.ell.kB n.ell.z1b n.ell.Wb n.ell.r1b < 1
  hqt : n.fld.qt < 1
  hx' : 1 < n.fld.x'
  hqq : n.qq < 1
  hXO : max 1 (∑ k ∈ Finset.range n.K', ((n.vr : ℝ) ^ k + ((n.vr : ℝ) ^ k)⁻¹) / 2 * (n.nX.getD k 0 : ℚ)) ≤ n.ell.XO
  hXO0 : 0 ≤ n.ell.XO
  hXA0 : 0 ≤ n.ell.XA
  hwlow0 : 0 < n.fld.wlow
  hXAdw : (n.ell.XA : ℝ) / n.fld.wlow ≤ n.ell.XAd
  hXAd0 : 0 ≤ n.ell.XAd
  hτn : ∀ x : ℝ, |x| ≤ 1 → ∀ j : ℕ, j ≤ n.J + 1 →
    (n.ell.XA : ℝ) * tauY (ρ := ρ) n.N₀ ((n.a + n.b) / 2 + (n.b - n.a) / 2 * x) n.fld.x' n.fld.qt n.fld.Px n.fld.Ex n.fld.nY n.fld.nZ n.fld.nE
      n.fld.cn n.fld.Wn n.fld.Gn n.fld.y1 n.fld.z1 n.fld.r1 n.fld.cx n.fld.Wx n.fld.y1x n.fld.z1x n.fld.r1x j ≤ n.near.τ * ρ ^ j
  hτw : ∀ x : ℝ, |x| ≤ 1 → ∀ ω : ℝ, (n.fld.wlow : ℝ) ≤ |ω| →
    (n.ell.XA : ℝ) * (tauW (ρ := ρ) n.N₀ ((n.a + n.b) / 2 + (n.b - n.a) / 2 * x) ω n.fld.x' n.fld.qt n.fld.Px n.fld.Ex n.fld.nY n.fld.nE
      n.fld.cn n.fld.Wn n.fld.Gn n.fld.z1 n.fld.r1 n.fld.Wx n.fld.z1x n.fld.r1x n.fld.Zn n.fld.Zx).1 +
    n.ell.XAd * (tauW (ρ := ρ) n.N₀ ((n.a + n.b) / 2 + (n.b - n.a) / 2 * x) ω n.fld.x' n.fld.qt n.fld.Px n.fld.Ex n.fld.nY n.fld.nE
      n.fld.cn n.fld.Wn n.fld.Gn n.fld.z1 n.fld.r1 n.fld.Wx n.fld.z1x n.fld.r1x n.fld.Zn n.fld.Zx).2 ≤ n.omc.τ
  hτr : ∀ x : ℝ, |x| ≤ 1 →
    (n.ell.XA : ℝ) * dGF ρ n.fld.x' (DSS.NKAlgebra.e1 ((n.a + n.b) / 2 + (n.b - n.a) / 2 * x)) n.fld.qt n.fld.Px n.fld.Ex n.fld.nY n.fld.cn n.fld.nZ n.N₀ ≤ n.resc.τ

theorem BoxNumbers.Check.toCheckP {ρ : ℝ} {n : BoxNumbers} (h : n.Check ρ) : n.CheckP ρ :=
  ⟨h.ha, h.hab, h.hb, h.hN2, h.hN1000, h.hd1, h.hK', h.hη, h.hRR, h.hclose, h.hr1, h.hfloor, h.hlen, h.hρ, h.hc0, h.hc0R, h.hcos, h.hcosR, h.hd1R, h.hvr, h.hrows, h.hM₂, h.hwlow, h.hef, h.hZn, h.hZw, h.hRr, h.hZ, h.hεn, h.hεw, h.hεr, h.hq, h.hqt, h.hx', h.hqq, h.hXO, h.hXO0, h.hXA0, h.hwlow0, h.hXAdw, h.hXAd0, h.hτn, h.hτw, h.hτr⟩

end DSS.NKBindNums
