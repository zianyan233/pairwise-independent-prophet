import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic

/-! Algebra used in *Sharper Bounds for Pairwise-Independent Prophet Inequalities*. -/

namespace PairwiseProphet

/-- The loss from a suboptimal choice of the limiting empty-set probability is a square.
Here x is the probability of a nonempty middle set. -/
theorem mixture_loss (x : ℝ) (hx : 0 < x) :
    (11 / 3 - Real.sqrt 21 / 3) - (11 / 3 - x - 7 / (12 * x)) =
      (x - Real.sqrt 21 / 6) ^ 2 / x := by
  have hs := Real.sq_sqrt (show (0 : ℝ) ≤ 21 by norm_num)
  field_simp
  nlinarith

theorem mixture_peak :
    (3 : ℝ) / 4 < Real.sqrt 21 / 6 ∧ Real.sqrt 21 / 6 < 4 / 5 := by
  have hs := Real.sq_sqrt (show (0 : ℝ) ≤ 21 by norm_num)
  have hn := Real.sqrt_nonneg 21
  constructor <;> nlinarith

/-- The ratio solves 100 R² - 66 R + 9 = 0. -/
theorem upper_polynomial :
    let R : ℝ := 3 / (11 - Real.sqrt 21)
    100 * R ^ 2 - 66 * R + 9 = 0 := by
  dsimp
  have hs := Real.sq_sqrt (show (0 : ℝ) ≤ 21 by norm_num)
  have hd : 0 < 11 - Real.sqrt 21 := by nlinarith
  field_simp
  nlinarith

theorem upper_enclosure :
    (467477 : ℝ) / 1000000 < 3 / (11 - Real.sqrt 21) ∧
      3 / (11 - Real.sqrt 21) < 467478 / 1000000 := by
  have hs := Real.sq_sqrt (show (0 : ℝ) ≤ 21 by norm_num)
  have hn := Real.sqrt_nonneg 21
  have hd : 0 < 11 - Real.sqrt 21 := by nlinarith
  constructor
  · apply (lt_div_iff₀ hd).2
    nlinarith
  · apply (div_lt_iff₀ hd).2
    nlinarith

theorem seven_arrivals :
    (1 + 1 / 5 + (5 / 4) * (11 / 15 - 1 / 975) : ℚ) = 55 / 26 ∧
    (1 : ℚ) / (55 / 26) = 26 / 55 ∧
    (26 : ℚ) / 55 < 473 / 1000 ∧ (473 : ℚ) / 1000 < 525 / 1109 := by
  norm_num

/-- Pathwise majorant, using only nonnegativity and the two positive parts. -/
theorem three_path (x y z m : ℝ) (hz : 0 ≤ z) (hm : 0 ≤ m) :
    max (max x y) z ≤ z + m + max (x - m) 0 + max (y - m) 0 := by
  have hx := le_max_left (x - m) 0
  have hy := le_max_left (y - m) 0
  have h₁ := le_max_right (x - m) 0
  have h₂ := le_max_right (y - m) 0
  exact max_le (max_le (by linarith) (by linarith)) (by linarith)

/-- Integration of the pathwise bound and uniform choice of the early item. -/
theorem three_half (P m e₁ e₂ : ℝ) (h : P ≤ 2 * m + e₁ + e₂) :
    P / 2 ≤ ((m + e₁) + (m + e₂)) / 2 := by linarith

/-- The independent three-arrival witnesses approach the matching upper bound. -/
theorem three_upper (ε : ℝ) (he : 0 < ε) :
    ∃ p : ℝ, 0 < p ∧ p < 1 ∧ 1 / (2 - p) < 1 / 2 + ε := by
  let p := min ε (1 / 2)
  have hp : 0 < p := lt_min he (by norm_num)
  have hb : p ≤ 1 / 2 := min_le_right ..
  have hε : p ≤ ε := min_le_left ..
  refine ⟨p, hp, by linarith, (div_lt_iff₀ (by linarith : 0 < 2 - p)).2 ?_⟩
  nlinarith [mul_nonneg he.le (show 0 ≤ 1 - p by linarith)]

theorem four_arrivals :
    ((7 : ℚ) / 6) / (19 / 8 - (25 / 18) / 100) = 42 / 85 ∧
    ((7 : ℚ) / 6) / (19 / 8) = 28 / 57 ∧ (28 : ℚ) / 57 < 1 / 2 := by
  norm_num

theorem sparse_excess : (1 : ℝ) / 160 ≤ Real.log (8 / 7) / 21 := by
  have h := Real.sum_range_le_log_div (x := 1 / 15) (by norm_num) (by norm_num) 1
  norm_num [Finset.sum_range_succ] at h
  linarith

/-- Taylor bounds for the actual logarithms, including a rigorous upper remainder. -/
theorem dense_cost : (530917 : ℝ) / 1000000 < 1 / (7 / 4 + Real.log (8 / 7)) := by
  have h := Real.log_div_le_sum_range_add (x := 1 / 15) (by norm_num) (by norm_num) 3
  norm_num [Finset.sum_range_succ] at h
  have hn := Real.log_nonneg (show (1 : ℝ) ≤ 8 / 7 by norm_num)
  apply (lt_div_iff₀ (by linarith)).2
  linarith

theorem sparse_cost : (530799 : ℝ) / 1000000 < 1 / (159 / 100 + Real.log (640 / 477)) := by
  have h := Real.log_div_le_sum_range_add (x := 163 / 1117) (by norm_num) (by norm_num) 5
  norm_num [Finset.sum_range_succ] at h
  have hn := Real.log_nonneg (show (1 : ℝ) ≤ 640 / 477 by norm_num)
  apply (lt_div_iff₀ (by linarith)).2
  linarith

theorem secretary_comparison :
    (529855 : ℚ) / 1000000 < 530799 / 1000000 ∧
    (530799 : ℚ) / 1000000 < 530917 / 1000000 ∧
    (530799 : ℚ) / 1000000 < 5 / 8 := by norm_num

#print axioms mixture_loss
#print axioms mixture_peak
#print axioms upper_polynomial
#print axioms upper_enclosure
#print axioms seven_arrivals
#print axioms three_path
#print axioms three_half
#print axioms three_upper
#print axioms four_arrivals
#print axioms sparse_excess
#print axioms dense_cost
#print axioms sparse_cost
#print axioms secretary_comparison

end PairwiseProphet
