import Mathlib

/-!
# EEG's equations (3a)–(3d) are the repository's E1–E4 (notes/SECOND_ORDER.md §1; proof/FORMAL.md row 28; #1308)

EEG's self-similar equations (arXiv:2601.14358 Eqs. (3a)–(3d), the supplement's (S36)–(S39) of arXiv:2611.07007), with
ε_E = 1/(n + 1) and (3b) read with 1/x, in Π, Ω, Ψ, f, and the repository's E1, E2, (A), (B) in y, σ, u, c (README
"Large D"; `hp/src/model.rs`), with n = D − 2 and u = (n − 1)(b − 1):

    Π = y/(√2 x),  Ψ = σ/(√2 x²),  Ω = u/x²,  f = c.

For fields y, σ, u, c of (τ, x), differentiable at a point with x ≠ 0 (c ≠ 0 for (3b)), and n + 1 ≠ 0:

* `map_3a`: (3a) = E2/x².  `map_3b`: (3b) = E1/(x² c), with ∂_x ln f the derivative of `Real.log` of c.
* `map_3c`: (3c) = A/(√2 x²).  `map_3d`: (3d) = B/(√2 x³).
* `map_AB`, `map_BB`: A = E3 − E4 and B = E3 + E4 of model.rs under p = (σ + y)/2, m = (σ − y)/2, b = 1 + u/(n − 1)
  (n ≠ 1), and `map_b`: (n − 1) times model.rs's b equation is E2.

The `core_*` lemmas are the same identities in jet variables (the value and the partial derivatives at the point), and
the `hasDerivAt_*` lemmas prove the hand-written derivatives of the mapped fields. The residuals are written from the
note's text. Each core lemma has a control: a mutated statement proved false at a rational point.
-/

namespace DSS.EEGMap

noncomputable section

/-- ε_E = 1/(n + 1). -/
def epsE (n : ℝ) : ℝ := 1 / (n + 1)

/-- (3a) − RHS. -/
def eeg3a (x ε Ω Ωx Pv Ψ : ℝ) : ℝ :=
  x * Ωx + x ^ 2 * Ω ^ 2 - ((1 / ε) * ((1 - 2 * ε) * Pv ^ 2 - Ω) + Ω * (Pv ^ 2 * x ^ 2 + x ^ 4 * Ψ ^ 2)
    + (1 / ε - 2) * x ^ 2 * Ψ ^ 2)

/-- (3b) − RHS, with lx = ∂_x ln f. -/
def eeg3b (x lx Ω : ℝ) : ℝ := lx / x - Ω

/-- (3c) − RHS. -/
def eeg3c (x ε f Ω Pv Ψ Pt Px Ψx : ℝ) : ℝ :=
  (Pt + x * Px) - (f * x * Ψx + f * (1 / ε + x ^ 2 * Ω) * Ψ - Pv)

/-- (3d) − RHS. -/
def eeg3d (x f Ω Pv Ψ Ψt Ψx Px : ℝ) : ℝ := (Ψt + x * Ψx) - (f * Px / x + f * Ω * Pv - 2 * Ψ)

/-- E1: x c_x − c u. -/
def E1r (x c cx u : ℝ) : ℝ := x * cx - c * u

/-- E2: x u_x − (n − 1 + u)(P − u), P = (y² + σ²)/2. -/
def E2r (x n u ux y σ : ℝ) : ℝ := x * ux - (n - 1 + u) * ((y ^ 2 + σ ^ 2) / 2 - u)

/-- (A) = E3 − E4. -/
def Ar (x n c u _y yx yt σ σx : ℝ) : ℝ :=
  x ^ 2 * yx + x * yt - x * c * σx - c * (n - 1 + u) * σ

/-- (B) = E3 + E4. -/
def Br (x c u y yx _σ σx σt : ℝ) : ℝ := x ^ 2 * σx + x * σt - x * c * yx - c * (u - 1) * y

/-- model.rs's E3, in p, m, b with G = (n − 1) c (b − 1). -/
def E3r (x n c p px pt m b : ℝ) : ℝ :=
  x * (x - c) * px + x * pt - ((n - 1) * c * (b - 1) * p - c * p + n / 2 * c * (p + m))

/-- model.rs's E4. -/
def E4r (x n c m mx mt p b : ℝ) : ℝ :=
  x * (x + c) * mx + x * mt - (-((n - 1) * c * (b - 1)) * m + c * m - n / 2 * c * (p + m))

/-- model.rs's b equation: x b_x − (b (p² + m²) − (n − 1) b (b − 1)). -/
def Ebr (x n b bx p m : ℝ) : ℝ := x * bx - (b * (p ^ 2 + m ^ 2) - (n - 1) * b * (b - 1))

theorem sqrt2_sq : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)

theorem sqrt2_ne : Real.sqrt 2 ≠ 0 := by positivity

/-! ## The identities in jet variables -/

theorem core_3a (x n y σ u ux : ℝ) (hx : x ≠ 0) (hn : n + 1 ≠ 0) :
    eeg3a x (epsE n) (u / x ^ 2) ((ux * x - 2 * u) / x ^ 3) (y / (Real.sqrt 2 * x)) (σ / (Real.sqrt 2 * x ^ 2))
      = E2r x n u ux y σ / x ^ 2 := by
  have hs := sqrt2_ne
  simp only [eeg3a, E2r, epsE, one_div_one_div, div_pow, mul_pow, sqrt2_sq]
  field_simp
  ring

theorem core_3b (x c cx u : ℝ) (hx : x ≠ 0) (hc : c ≠ 0) :
    eeg3b x (cx / c) (u / x ^ 2) = E1r x c cx u / (x ^ 2 * c) := by
  simp only [eeg3b, E1r]
  field_simp

theorem core_3c (x n c u y yx yt σ σx : ℝ) (hx : x ≠ 0) :
    eeg3c x (epsE n) c (u / x ^ 2) (y / (Real.sqrt 2 * x)) (σ / (Real.sqrt 2 * x ^ 2))
        (yt / (Real.sqrt 2 * x)) ((yx * x - y) / (Real.sqrt 2 * x ^ 2)) ((σx * x - 2 * σ) / (Real.sqrt 2 * x ^ 3))
      = Ar x n c u y yx yt σ σx / (Real.sqrt 2 * x ^ 2) := by
  have hs := sqrt2_ne
  simp only [eeg3c, Ar, epsE, one_div_one_div]
  field_simp
  ring

theorem core_3d (x c u y yx σ σx σt : ℝ) (hx : x ≠ 0) :
    eeg3d x c (u / x ^ 2) (y / (Real.sqrt 2 * x)) (σ / (Real.sqrt 2 * x ^ 2)) (σt / (Real.sqrt 2 * x ^ 2))
        ((σx * x - 2 * σ) / (Real.sqrt 2 * x ^ 3)) ((yx * x - y) / (Real.sqrt 2 * x ^ 2))
      = Br x c u y yx σ σx σt / (Real.sqrt 2 * x ^ 3) := by
  have hs := sqrt2_ne
  simp only [eeg3d, Br]
  field_simp
  ring

/-- A = E3 − E4 under p = (σ + y)/2, m = (σ − y)/2, b = 1 + u/(n − 1). -/
theorem core_AB (x n c u y yx yt σ σx σt : ℝ) (hn : n ≠ 1) :
    E3r x n c ((σ + y) / 2) ((σx + yx) / 2) ((σt + yt) / 2) ((σ - y) / 2) (1 + u / (n - 1))
      - E4r x n c ((σ - y) / 2) ((σx - yx) / 2) ((σt - yt) / 2) ((σ + y) / 2) (1 + u / (n - 1))
      = Ar x n c u y yx yt σ σx := by
  have h : n - 1 ≠ 0 := sub_ne_zero.mpr hn
  simp only [E3r, E4r, Ar]
  field_simp
  ring

/-- B = E3 + E4. -/
theorem core_BB (x n c u y yx yt σ σx σt : ℝ) (hn : n ≠ 1) :
    E3r x n c ((σ + y) / 2) ((σx + yx) / 2) ((σt + yt) / 2) ((σ - y) / 2) (1 + u / (n - 1))
      + E4r x n c ((σ - y) / 2) ((σx - yx) / 2) ((σt - yt) / 2) ((σ + y) / 2) (1 + u / (n - 1))
      = Br x c u y yx σ σx σt := by
  have h : n - 1 ≠ 0 := sub_ne_zero.mpr hn
  simp only [E3r, E4r, Br]
  field_simp
  ring

/-- (n − 1) times model.rs's b equation is E2. -/
theorem core_b (x n u ux y σ : ℝ) (hn : n ≠ 1) :
    (n - 1) * Ebr x n (1 + u / (n - 1)) (ux / (n - 1)) ((σ + y) / 2) ((σ - y) / 2) = E2r x n u ux y σ := by
  have h : n - 1 ≠ 0 := sub_ne_zero.mpr hn
  simp only [Ebr, E2r]
  field_simp
  ring

/-! ## The mapped fields and their derivatives -/

/-- Π = y/(√2 x). -/
def PiF (y : ℝ → ℝ → ℝ) (τ x : ℝ) : ℝ := y τ x / (Real.sqrt 2 * x)

/-- Ψ = σ/(√2 x²). -/
def PsiF (σ : ℝ → ℝ → ℝ) (τ x : ℝ) : ℝ := σ τ x / (Real.sqrt 2 * x ^ 2)

/-- Ω = u/x². -/
def OmF (u : ℝ → ℝ → ℝ) (τ x : ℝ) : ℝ := u τ x / x ^ 2

/-- p = (σ + y)/2. -/
def pF (y σ : ℝ → ℝ → ℝ) (τ x : ℝ) : ℝ := (σ τ x + y τ x) / 2

/-- m = (σ − y)/2. -/
def mF (y σ : ℝ → ℝ → ℝ) (τ x : ℝ) : ℝ := (σ τ x - y τ x) / 2

/-- b = 1 + u/(n − 1). -/
def bF (u : ℝ → ℝ → ℝ) (n τ x : ℝ) : ℝ := 1 + u τ x / (n - 1)

variable {y σ u c : ℝ → ℝ → ℝ} {τ x yx yt σx σt ux cx : ℝ}

theorem hasDerivAt_PiF_x (hyx : HasDerivAt (fun x' => y τ x') yx x) (hx : x ≠ 0) :
    HasDerivAt (fun x' => PiF y τ x') ((yx * x - y τ x) / (Real.sqrt 2 * x ^ 2)) x := by
  have hs := sqrt2_ne
  have h := hyx.div ((hasDerivAt_id' x).const_mul (Real.sqrt 2)) (mul_ne_zero hs hx)
  exact h.congr_deriv (by field_simp)

theorem hasDerivAt_PiF_t (hyt : HasDerivAt (fun τ' => y τ' x) yt τ) :
    HasDerivAt (fun τ' => PiF y τ' x) (yt / (Real.sqrt 2 * x)) τ :=
  hyt.div_const (Real.sqrt 2 * x)

theorem hasDerivAt_PsiF_x (hσx : HasDerivAt (fun x' => σ τ x') σx x) (hx : x ≠ 0) :
    HasDerivAt (fun x' => PsiF σ τ x') ((σx * x - 2 * σ τ x) / (Real.sqrt 2 * x ^ 3)) x := by
  have hs := sqrt2_ne
  have h := hσx.div ((hasDerivAt_pow 2 x).const_mul (Real.sqrt 2)) (mul_ne_zero hs (pow_ne_zero 2 hx))
  exact h.congr_deriv (by norm_num; field_simp)

theorem hasDerivAt_PsiF_t (hσt : HasDerivAt (fun τ' => σ τ' x) σt τ) :
    HasDerivAt (fun τ' => PsiF σ τ' x) (σt / (Real.sqrt 2 * x ^ 2)) τ :=
  hσt.div_const (Real.sqrt 2 * x ^ 2)

theorem hasDerivAt_OmF_x (hux : HasDerivAt (fun x' => u τ x') ux x) (hx : x ≠ 0) :
    HasDerivAt (fun x' => OmF u τ x') ((ux * x - 2 * u τ x) / x ^ 3) x := by
  have h := hux.div (hasDerivAt_pow 2 x) (pow_ne_zero 2 hx)
  exact h.congr_deriv (by norm_num; field_simp)

theorem hasDerivAt_pF_x (hyx : HasDerivAt (fun x' => y τ x') yx x) (hσx : HasDerivAt (fun x' => σ τ x') σx x) :
    HasDerivAt (fun x' => pF y σ τ x') ((σx + yx) / 2) x := (hσx.add hyx).div_const 2

theorem hasDerivAt_pF_t (hyt : HasDerivAt (fun τ' => y τ' x) yt τ) (hσt : HasDerivAt (fun τ' => σ τ' x) σt τ) :
    HasDerivAt (fun τ' => pF y σ τ' x) ((σt + yt) / 2) τ := (hσt.add hyt).div_const 2

theorem hasDerivAt_mF_x (hyx : HasDerivAt (fun x' => y τ x') yx x) (hσx : HasDerivAt (fun x' => σ τ x') σx x) :
    HasDerivAt (fun x' => mF y σ τ x') ((σx - yx) / 2) x := (hσx.sub hyx).div_const 2

theorem hasDerivAt_mF_t (hyt : HasDerivAt (fun τ' => y τ' x) yt τ) (hσt : HasDerivAt (fun τ' => σ τ' x) σt τ) :
    HasDerivAt (fun τ' => mF y σ τ' x) ((σt - yt) / 2) τ := (hσt.sub hyt).div_const 2

theorem hasDerivAt_bF_x (n : ℝ) (hux : HasDerivAt (fun x' => u τ x') ux x) :
    HasDerivAt (fun x' => bF u n τ x') (ux / (n - 1)) x := (hux.div_const (n - 1)).const_add 1

/-! ## The theorems for fields -/

/-- (3a) = E2/x². -/
theorem map_3a (n : ℝ) (hux : HasDerivAt (fun x' => u τ x') ux x) (hx : x ≠ 0) (hn : n + 1 ≠ 0) :
    eeg3a x (epsE n) (OmF u τ x) (deriv (fun x' => OmF u τ x') x) (PiF y τ x) (PsiF σ τ x)
      = E2r x n (u τ x) ux (y τ x) (σ τ x) / x ^ 2 := by
  rw [(hasDerivAt_OmF_x hux hx).deriv]
  exact core_3a x n (y τ x) (σ τ x) (u τ x) ux hx hn

/-- (3b) = E1/(x² c), with ∂_x ln f the derivative of log c. -/
theorem map_3b (hcx : HasDerivAt (fun x' => c τ x') cx x) (hx : x ≠ 0) (hc : c τ x ≠ 0) :
    eeg3b x (deriv (fun x' => Real.log (c τ x')) x) (OmF u τ x)
      = E1r x (c τ x) cx (u τ x) / (x ^ 2 * c τ x) := by
  rw [(hcx.log hc).deriv]
  exact core_3b x (c τ x) cx (u τ x) hx hc

/-- (3c) = A/(√2 x²). -/
theorem map_3c (n : ℝ) (hyx : HasDerivAt (fun x' => y τ x') yx x) (hyt : HasDerivAt (fun τ' => y τ' x) yt τ)
    (hσx : HasDerivAt (fun x' => σ τ x') σx x) (hx : x ≠ 0) :
    eeg3c x (epsE n) (c τ x) (OmF u τ x) (PiF y τ x) (PsiF σ τ x) (deriv (fun τ' => PiF y τ' x) τ)
        (deriv (fun x' => PiF y τ x') x) (deriv (fun x' => PsiF σ τ x') x)
      = Ar x n (c τ x) (u τ x) (y τ x) yx yt (σ τ x) σx / (Real.sqrt 2 * x ^ 2) := by
  rw [(hasDerivAt_PiF_t hyt).deriv, (hasDerivAt_PiF_x hyx hx).deriv, (hasDerivAt_PsiF_x hσx hx).deriv]
  exact core_3c x n (c τ x) (u τ x) (y τ x) yx yt (σ τ x) σx hx

/-- (3d) = B/(√2 x³). -/
theorem map_3d (hyx : HasDerivAt (fun x' => y τ x') yx x) (hσx : HasDerivAt (fun x' => σ τ x') σx x)
    (hσt : HasDerivAt (fun τ' => σ τ' x) σt τ) (hx : x ≠ 0) :
    eeg3d x (c τ x) (OmF u τ x) (PiF y τ x) (PsiF σ τ x) (deriv (fun τ' => PsiF σ τ' x) τ)
        (deriv (fun x' => PsiF σ τ x') x) (deriv (fun x' => PiF y τ x') x)
      = Br x (c τ x) (u τ x) (y τ x) yx (σ τ x) σx σt / (Real.sqrt 2 * x ^ 3) := by
  rw [(hasDerivAt_PsiF_t hσt).deriv, (hasDerivAt_PsiF_x hσx hx).deriv, (hasDerivAt_PiF_x hyx hx).deriv]
  exact core_3d x (c τ x) (u τ x) (y τ x) yx (σ τ x) σx σt hx

/-- A = E3 − E4 of model.rs. -/
theorem map_AB (n : ℝ) (hyx : HasDerivAt (fun x' => y τ x') yx x) (hyt : HasDerivAt (fun τ' => y τ' x) yt τ)
    (hσx : HasDerivAt (fun x' => σ τ x') σx x) (hσt : HasDerivAt (fun τ' => σ τ' x) σt τ) (hn : n ≠ 1) :
    E3r x n (c τ x) (pF y σ τ x) (deriv (fun x' => pF y σ τ x') x) (deriv (fun τ' => pF y σ τ' x) τ)
        (mF y σ τ x) (bF u n τ x)
      - E4r x n (c τ x) (mF y σ τ x) (deriv (fun x' => mF y σ τ x') x) (deriv (fun τ' => mF y σ τ' x) τ)
        (pF y σ τ x) (bF u n τ x)
      = Ar x n (c τ x) (u τ x) (y τ x) yx yt (σ τ x) σx := by
  rw [(hasDerivAt_pF_x hyx hσx).deriv, (hasDerivAt_pF_t hyt hσt).deriv, (hasDerivAt_mF_x hyx hσx).deriv,
    (hasDerivAt_mF_t hyt hσt).deriv]
  exact core_AB x n (c τ x) (u τ x) (y τ x) yx yt (σ τ x) σx σt hn

/-- B = E3 + E4 of model.rs. -/
theorem map_BB (n : ℝ) (hyx : HasDerivAt (fun x' => y τ x') yx x) (hyt : HasDerivAt (fun τ' => y τ' x) yt τ)
    (hσx : HasDerivAt (fun x' => σ τ x') σx x) (hσt : HasDerivAt (fun τ' => σ τ' x) σt τ) (hn : n ≠ 1) :
    E3r x n (c τ x) (pF y σ τ x) (deriv (fun x' => pF y σ τ x') x) (deriv (fun τ' => pF y σ τ' x) τ)
        (mF y σ τ x) (bF u n τ x)
      + E4r x n (c τ x) (mF y σ τ x) (deriv (fun x' => mF y σ τ x') x) (deriv (fun τ' => mF y σ τ' x) τ)
        (pF y σ τ x) (bF u n τ x)
      = Br x (c τ x) (u τ x) (y τ x) yx (σ τ x) σx σt := by
  rw [(hasDerivAt_pF_x hyx hσx).deriv, (hasDerivAt_pF_t hyt hσt).deriv, (hasDerivAt_mF_x hyx hσx).deriv,
    (hasDerivAt_mF_t hyt hσt).deriv]
  exact core_BB x n (c τ x) (u τ x) (y τ x) yx yt (σ τ x) σx σt hn

/-- (n − 1) times model.rs's b equation is E2. -/
theorem map_b (n : ℝ)
    (hux : HasDerivAt (fun x' => u τ x') ux x) (hn : n ≠ 1) :
    (n - 1) * Ebr x n (bF u n τ x) (deriv (fun x' => bF u n τ x') x) (pF y σ τ x) (mF y σ τ x)
      = E2r x n (u τ x) ux (y τ x) (σ τ x) := by
  rw [(hasDerivAt_bF_x n hux).deriv]
  exact core_b x n (u τ x) ux (y τ x) (σ τ x) hn

/-! ## Controls: each identity with one thing changed, proved false at a rational point -/

/-- Control of `core_3a`: with ε_E = 1/n in place of 1/(n + 1), at x = 1, n = 2, y = 1, σ = u = u_x = 0. -/
theorem control_eps :
    ¬ ∀ x n y σ u ux : ℝ, x ≠ 0 → n + 1 ≠ 0 → n ≠ 0 →
      eeg3a x (1 / n) (u / x ^ 2) ((ux * x - 2 * u) / x ^ 3) (y / (Real.sqrt 2 * x)) (σ / (Real.sqrt 2 * x ^ 2))
        = E2r x n u ux y σ / x ^ 2 := by
  intro h
  have := h 1 2 1 0 0 0 (by norm_num) (by norm_num) (by norm_num)
  norm_num [eeg3a, E2r, div_pow, mul_pow, sqrt2_sq] at this

/-- Control of `core_3a`: Ψ with √2 x for √2 x², at x = 2, n = 2, σ = 1, y = u = u_x = 0. -/
theorem control_psi :
    ¬ ∀ x n y σ u ux : ℝ, x ≠ 0 → n + 1 ≠ 0 →
      eeg3a x (epsE n) (u / x ^ 2) ((ux * x - 2 * u) / x ^ 3) (y / (Real.sqrt 2 * x)) (σ / (Real.sqrt 2 * x))
        = E2r x n u ux y σ / x ^ 2 := by
  intro h
  have := h 2 2 0 1 0 0 (by norm_num) (by norm_num)
  norm_num [eeg3a, E2r, epsE, div_pow, mul_pow, sqrt2_sq] at this

/-- Control of `core_3b`: (3b) without the 1/x, at x = 2, c = c_x = 1, u = 0. -/
theorem control_3b :
    ¬ ∀ x c cx u : ℝ, x ≠ 0 → c ≠ 0 → cx / c - u / x ^ 2 = E1r x c cx u / (x ^ 2 * c) := by
  intro h
  have := h 2 1 1 0 (by norm_num) (by norm_num)
  norm_num [E1r] at this

/-- Control of `core_AB`: with E3 + E4 for E3 − E4, at x = 1, n = 2, c = 1, y_x = 1, the rest 0. -/
theorem control_AB :
    ¬ ∀ x n c u y yx yt σ σx σt : ℝ, n ≠ 1 →
      E3r x n c ((σ + y) / 2) ((σx + yx) / 2) ((σt + yt) / 2) ((σ - y) / 2) (1 + u / (n - 1))
        + E4r x n c ((σ - y) / 2) ((σx - yx) / 2) ((σt - yt) / 2) ((σ + y) / 2) (1 + u / (n - 1))
        = Ar x n c u y yx yt σ σx := by
  intro h
  have := h 1 2 1 0 0 1 0 0 0 0 (by norm_num)
  norm_num [E3r, E4r, Ar] at this

/-- Control of `core_BB`: with E3 − E4 for E3 + E4, at the same point. -/
theorem control_BB :
    ¬ ∀ x n c u y yx yt σ σx σt : ℝ, n ≠ 1 →
      E3r x n c ((σ + y) / 2) ((σx + yx) / 2) ((σt + yt) / 2) ((σ - y) / 2) (1 + u / (n - 1))
        - E4r x n c ((σ - y) / 2) ((σx - yx) / 2) ((σt - yt) / 2) ((σ + y) / 2) (1 + u / (n - 1))
        = Br x c u y yx σ σx σt := by
  intro h
  have := h 1 2 1 0 0 1 0 0 0 0 (by norm_num)
  norm_num [E3r, E4r, Br] at this

/-- Control of `core_b`: with (b − 2) for (b − 1), at x = 1, n = 2, u = 1, the rest 0. -/
theorem control_b :
    ¬ ∀ x n u ux y σ : ℝ, n ≠ 1 →
      (n - 1) * (x * (ux / (n - 1)) - ((1 + u / (n - 1)) * ((((σ + y) / 2) ^ 2 + ((σ - y) / 2) ^ 2))
        - (n - 1) * (1 + u / (n - 1)) * ((1 + u / (n - 1)) - 2))) = E2r x n u ux y σ := by
  intro h
  have := h 1 2 1 0 0 0 (by norm_num)
  norm_num [E2r] at this

end

end DSS.EEGMap
