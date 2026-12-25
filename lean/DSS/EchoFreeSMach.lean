import DSS.EchoFreeSRec

/-!
# An executable form of the recursion (proof/FORMAL.md row 58; #1329, part 3)

`run n m` computes b_1, …, b_(m+1) with lists, in O(m²) integer operations, so that `decide +kernel` can evaluate
it. The invariants `run_inv` say that the lists hold exactly the values of the sequence `b` defined by the sum
recursion of `EchoFreeSRec.lean`: τ_i, the same reversed, i b_i, and [τ²]_k for k = m + 1, …, 2.
-/

set_option autoImplicit false

namespace DSS.EchoFreeS

open Finset

/-- Σ x_i y_i over two lists (the shorter one decides). -/
def dot : List ℤ → List ℤ → ℤ
  | x :: xs, y :: ys => x * y + dot xs ys
  | _, _ => 0

structure St where
  n : ℤ
  k : ℕ
  tA : List ℤ
  tD : List ℤ
  iB : List ℤ
  CD : List ℤ
  last : ℤ

/-- One step: from the state with b_1, …, b_k to the one with b_1, …, b_(k+1). -/
def step (s : St) : St :=
  let c := dot s.tA s.tD
  let cd := c :: s.CD
  let bn := -s.n * s.last + dot s.iB cd
  { n := s.n, k := s.k + 1, tA := s.tA ++ [bn], tD := bn :: s.tD, iB := s.iB ++ [((s.k + 1 : ℕ) : ℤ) * bn],
    CD := cd, last := bn }

def init (n : ℤ) : St := ⟨n, 1, [2], [2], [1], [], 1⟩

/-- The state after m steps: b_1, …, b_(m+1). -/
def run (n : ℤ) : ℕ → St
  | 0 => init n
  | m + 1 => step (run n m)

theorem dot_append_single (xs ys : List ℤ) (x y : ℤ) (h : xs.length = ys.length) :
    dot (xs ++ [x]) (ys ++ [y]) = dot xs ys + x * y := by
  induction xs generalizing ys with
  | nil =>
    cases ys with
    | nil => simp [dot]
    | cons _ _ => simp at h
  | cons a as ih =>
    cases ys with
    | nil => simp at h
    | cons c cs =>
      simp only [List.cons_append, dot]
      rw [ih cs (by simpa using h)]
      ring

theorem dot_map_range (f g : ℕ → ℤ) (k : ℕ) :
    dot ((List.range k).map f) ((List.range k).map g) = ∑ i ∈ range k, f i * g i := by
  induction k with
  | zero => simp [dot]
  | succ k ih =>
    rw [List.range_succ, List.map_append, List.map_append, List.map_singleton, List.map_singleton,
      dot_append_single _ _ _ _ (by simp), ih, Finset.sum_range_succ]

/-- The invariants of the run. -/
theorem run_inv (n : ℤ) (m : ℕ) :
    (run n m).n = n ∧ (run n m).k = m + 1 ∧
    (run n m).tA = (List.range (m + 1)).map (fun i => tau (b n) (i + 1)) ∧
    (run n m).tD = (List.range (m + 1)).map (fun i => tau (b n) (m + 1 - i)) ∧
    (run n m).iB = (List.range (m + 1)).map (fun i => ((i + 1 : ℕ) : ℤ) * b n (i + 1)) ∧
    (run n m).CD = (List.range m).map (fun i => sq (b n) (m + 1 - i)) ∧
    (run n m).last = b n (m + 1) := by
  induction m with
  | zero =>
    refine ⟨rfl, rfl, ?_, ?_, ?_, ?_, ?_⟩
    · simp [run, init, tau_one]
    · simp [run, init, tau_one]
    · simp [run, init, b_one]
    · simp [run, init]
    · simp [run, init, b_one]
  | succ m ih =>
    obtain ⟨h1, h2, h3, h4, h5, h6, h7⟩ := ih
    have hc : dot (run n m).tA (run n m).tD = sq (b n) (m + 2) := by
      rw [h3, h4, dot_map_range]
      unfold sq
      rw [Finset.sum_Ico_eq_sum_range]
      have : m + 2 - 1 = m + 1 := by omega
      rw [this]
      refine Finset.sum_congr rfl fun i hi => ?_
      rw [mem_range] at hi
      have e1 : m + 2 - (1 + i) = m + 1 - i := by omega
      rw [e1, add_comm 1 i]
    have hcd : dot (run n m).tA (run n m).tD :: (run n m).CD =
        (List.range (m + 1)).map (fun i => sq (b n) (m + 2 - i)) := by
      rw [hc, h6, List.range_succ_eq_map, List.map_cons, List.map_map]
      congr 1
      refine List.map_congr_left fun i hi => ?_
      simp only [Function.comp]
      congr 1
      omega
    have hbn : -(run n m).n * (run n m).last + dot (run n m).iB
        (dot (run n m).tA (run n m).tD :: (run n m).CD) = b n (m + 2) := by
      rw [hcd, h5, dot_map_range, h1, h7, b_succ n (m + 1) (by omega)]
      congr 1
      rw [Finset.sum_Ico_eq_sum_range]
      have : m + 1 + 1 - 1 = m + 1 := by omega
      rw [this]
      refine Finset.sum_congr rfl fun i hi => ?_
      rw [mem_range] at hi
      have e1 : m + 1 + 1 + 1 - (1 + i) = m + 2 - i := by omega
      rw [e1, add_comm 1 i]
    have hs : run n (m + 1) = step (run n m) := rfl
    have hbn' : (step (run n m)).last = b n (m + 2) := by
      show -(run n m).n * (run n m).last + dot (run n m).iB (dot (run n m).tA (run n m).tD :: (run n m).CD) = _
      exact hbn
    rw [hs]
    refine ⟨h1, by simp [step, h2], ?_, ?_, ?_, ?_, hbn'⟩
    · show (run n m).tA ++ [(step (run n m)).last] = _
      rw [hbn', h3, List.range_succ (n := m + 1), List.map_append, List.map_singleton]
      congr 1
    · show (step (run n m)).last :: (run n m).tD = _
      rw [hbn', h4, List.range_succ_eq_map (n := m + 1), List.map_cons, List.map_map]
      congr 1
      refine List.map_congr_left fun i hi => ?_
      simp only [Function.comp]
      congr 1
      omega
    · show (run n m).iB ++ [(((run n m).k + 1 : ℕ) : ℤ) * (step (run n m)).last] = _
      rw [hbn', h5, h2, List.range_succ (n := m + 1), List.map_append, List.map_singleton]
    · show dot (run n m).tA (run n m).tD :: (run n m).CD = _
      rw [hcd]

end DSS.EchoFreeS
