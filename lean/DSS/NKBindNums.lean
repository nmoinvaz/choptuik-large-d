import DSS.NKBindContr
import DSS.NKBindRes
import DSS.NKBoxArith
import DSS.NKBindCol
import DSS.NKBindForm


/-!
# The finite list of numbers of one box and its inequalities (proof/A_all.md §7; nk_box.py; #1329, leanbind)

`BoxNumbers`: rationals and lists of rationals (the box `[a, b]`, `N` nodes, `d`, `ϱ`, `c₀`; `R, Z, C, r`; the columns' numbers `ColNums`; the
numbers of the ellipse `EllNums` and of the real field `FldNums`; the lists `y1, w1` of the node neighborhoods, `yk, wk` of the center's
norms and `om` of its `ω` coefficients). `BoxNumbers.Check ρ n` is every inequality between them. Nothing in a `BoxNumbers` mentions a field.
-/

set_option linter.unusedSectionVars false
set_option maxHeartbeats 800000

namespace DSS.NKBindNums

open DSS.NKBoxArith DSS.NKNodes DSS.NKNumbers DSS.NKCenterData DSS.NKWideContr DSS.NKWideB DSS.NKWideOm DSS.NKWideTau5 DSS.NKBindCol DSS.NKBindRes DSS.NKContrNumbers DSS.NKReal DSS.NKWideColumn

/-- The lower bound of `cos(πd/(2N))` of the program's join, in rationals: `θ = 3.1416 d / (2N) / 2^k`, `cosLow θ k`. -/
def thetaOf (N d k : ℕ) : ℚ := (31416 / 10000 : ℚ) * d / (2 * N) / 2 ^ k

/-- The checks of `cos(πd/(2N)) − dN 2⁻³⁰ ≥ c₀`, decidable. -/
def CosCheck (N d k : ℕ) (c₀ : ℚ) : Prop :=
  0 < N ∧ d < N ∧ thetaOf N d k ≤ 1 ∧ (2 : ℚ) ^ k * thetaOf N d k ≤ 3 ∧ (∀ j ≤ k, 0 ≤ cosLow (thetaOf N d k) j) ∧
    c₀ + d * N * (2 : ℚ) ^ (-30 : ℤ) ≤ cosLow (thetaOf N d k) k

theorem cos_of_check {N d k : ℕ} {c₀ : ℚ} (h : CosCheck N d k c₀) :
    (c₀ : ℝ) + d * N * (2 : ℝ) ^ (-30 : ℤ) ≤ ezFactor N d := by
  obtain ⟨hN, hdN, h1, h3, hpos, hc⟩ := h
  have hθ0 : 0 ≤ thetaOf N d k := by unfold thetaOf; positivity
  have hpi : (31416 / 10000 : ℚ) * d / (2 * N) ≤ 2 ^ k * thetaOf N d k := by
    unfold thetaOf
    have : (0 : ℚ) < 2 ^ k := by positivity
    rw [mul_div_cancel₀ _ this.ne']
  have h2 := ezFactor_ge hN hθ0 h1 hpi h3 hpos
  have h4 : ((c₀ + d * N * (2 : ℚ) ^ (-30 : ℤ) : ℚ) : ℝ) ≤ (cosLow (thetaOf N d k) k : ℝ) := by exact_mod_cast hc
  push_cast at h4
  linarith

/-- A family of columns: the maximum at the nodes `m`, the difference `τ` of the real column and the column of `F̃`, the tail `ε` of the
Chebyshev series, and the bound `Z` they give on the box. -/
structure ColNums where
  m : ℚ
  τ : ℚ
  ε : ℚ
  Z : ℚ

/-- The numbers of the ellipse (nk_box.py:117-125 `ellipse`, `change`). -/
structure EllNums where
  cb : ℚ
  Wb : ℚ
  Gb : ℚ
  y1b : ℚ
  z1b : ℚ
  r1b : ℚ
  kB : ℚ
  gH : ℚ
  A : ℚ
  Ad : ℚ
  bW : ℚ
  Yb : ℚ
  XO : ℚ
  XA : ℚ
  XAd : ℚ

/-- The norms of the real field in the weights `1` and `ρx′` (nk_box.py:102-109, nk_point.py:206-216). -/
structure FldNums where
  x' : ℚ
  qt : ℚ
  Px : ℚ
  Ex : ℚ
  nY : ℚ
  nZ : ℚ
  nE : ℚ
  cn : ℚ
  Wn : ℚ
  Gn : ℚ
  y1 : ℚ
  z1 : ℚ
  r1 : ℚ
  cx : ℚ
  Wx : ℚ
  Gx : ℚ
  y1x : ℚ
  z1x : ℚ
  r1x : ℚ
  Zn : ℚ
  Zx : ℚ
  wlow : ℚ

/-- **The finite list of numbers of one box.** -/
structure BoxNumbers where
  rho : ℚ
  a : ℚ
  b : ℚ
  vr : ℚ
  c₀ : ℚ
  c₀R : ℚ
  N : ℕ
  d : ℕ
  dR : ℕ
  cosK : ℕ
  cosKR : ℕ
  K : ℕ
  K' : ℕ
  J : ℕ
  M : ℕ
  M₂ : ℕ
  N₀ : ℕ
  R : ℚ
  Z : ℚ
  C : ℚ
  r : ℚ
  R' : ℚ
  eta : ℚ
  eps1 : ℚ
  Zwide : ℚ
  ef : ℚ
  qq : ℚ
  near : ColNums
  omc : ColNums
  resc : ColNums
  ell : EllNums
  fld : FldNums
  y1 : List ℚ
  w1 : List ℚ
  yk : List ℚ
  wk : List ℚ
  om : List ℚ
  nX : List ℚ


/-- **The inequalities between the numbers of a box** (everything that is arithmetic: no field and no operator appears).
`ρ` is the radius `41/1024` of the algebra. The last three are statements about all `x ∈ [−1, 1]` (and all `j ≤ J + 1`, all `ω` with
`|ω| ≥ wlow`) of the program's `τ` formulas; they are monotone in `x`, `j` and `1/|ω|`, and the check script `check_leanbind.py` evaluates them
at the end points. -/
structure BoxNumbers.Check (ρ : ℝ) (n : BoxNumbers) : Prop where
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

/-- `c = (a + b)/2` and `h = (b − a)/2` of the box `[a, b]`. -/
noncomputable def BoxNumbers.c (n : BoxNumbers) : ℝ := ((n.a : ℝ) + n.b) / 2

noncomputable def BoxNumbers.h (n : BoxNumbers) : ℝ := ((n.b : ℝ) - n.a) / 2

end DSS.NKBindNums
