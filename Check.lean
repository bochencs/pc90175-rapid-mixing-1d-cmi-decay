import Mathlib.Analysis.Real.Sqrt
import Mathlib.Dynamics.Ergodic.MeasurePreserving
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Ring.GeomSum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/-!
Exact steps of the PC-90175 argument. The assumptions on the stochastic
construction and limits are not formalized. The sequence H can be any real
sequence, in particular the stationary length-n block entropies.
-/

namespace PC90175
open Finset

def endpoint (H : ℕ → ℝ) (n : ℕ) : ℝ :=
  H (n + 1) + H (n + 1) - H n - H (n + 2)

def block (H : ℕ → ℝ) (l a c : ℕ) : ℝ :=
  H (l + a) + H (l + c) - H l - H (l + a + c)

lemma telescopeRow (H : ℕ → ℝ) (n c : ℕ) :
    ∑ j ∈ range c, endpoint H (n + j) =
      (H (n + 1) - H n) - (H (n + c + 1) - H (n + c)) := by
  let F (j : ℕ) := H (n + j + 1) - H (n + j)
  calc
    _ = ∑ j ∈ range c, (F j - F (j + 1)) := by
      apply sum_congr rfl
      intro j _
      dsimp [F, endpoint]
      rw [← Nat.add_assoc]
      ring
    _ = _ := sum_range_sub' F c

theorem telescope (H : ℕ → ℝ) (l a c : ℕ) :
    block H l a c = ∑ i ∈ range a, ∑ j ∈ range c, endpoint H (l + i + j) := by
  simp_rw [telescopeRow]
  let F (i : ℕ) := H (l + i) - H (l + i + c)
  symm
  calc
    _ = ∑ i ∈ range a, (F (i + 1) - F i) := by
      apply sum_congr rfl
      intro i _
      dsimp [F]
      rw [← Nat.add_assoc, Nat.add_right_comm (l + i) 1 c]
      ring
    _ = F a - F 0 := sum_range_sub F a
    _ = _ := by dsimp [F, block]; ring

lemma geometric (q : ℝ) (hq : 0 ≤ q) (hq' : q < 1) (n : ℕ) :
    ∑ i ∈ range n, q ^ i ≤ 1 / (1 - q) := by
  apply (le_div_iff₀ (sub_pos.mpr hq')).mpr
  rw [geom_sum_mul_of_le_one hq'.le]
  exact sub_le_self _ (pow_nonneg hq n)

theorem uniformBound (H : ℕ → ℝ) (K q : ℝ) (hK : 0 ≤ K)
    (hq : 0 ≤ q) (hq' : q < 1)
    (h : ∀ n : ℕ, 1 ≤ n → endpoint H n ≤ K * q ^ n)
    (l a c : ℕ) (hl : 1 ≤ l) :
    block H l a c ≤ K * q ^ l / (1 - q) ^ 2 := by
  rw [telescope]
  calc
    _ ≤ ∑ i ∈ range a, ∑ j ∈ range c, K * q ^ (l + i + j) := by
      apply sum_le_sum
      intro i _
      apply sum_le_sum
      intro j _
      exact h _ (Nat.le_trans (Nat.le_trans hl (Nat.le_add_right _ i)) (Nat.le_add_right _ j))
    _ = K * q ^ l * ((∑ i ∈ range a, q ^ i) * (∑ j ∈ range c, q ^ j)) := by
      rw [sum_mul, mul_sum]
      apply sum_congr rfl
      intro i _
      rw [mul_sum, mul_sum]
      apply sum_congr rfl
      intro j _
      rw [pow_add, pow_add]
      ring
    _ ≤ K * q ^ l * ((1 / (1 - q)) * (1 / (1 - q))) := by
      apply mul_le_mul_of_nonneg_left _ (mul_nonneg hK (pow_nonneg hq l))
      exact mul_le_mul (geometric q hq hq' a) (geometric q hq hq' c)
        (sum_nonneg (fun j _ => pow_nonneg hq j))
        (div_nonneg zero_le_one (sub_nonneg.mpr hq'.le))
    _ = _ := by rw [div_mul_div_comm, one_mul, ← pow_two, mul_one_div]


/-- A weighted finite swap. For indicator tests, applying this in both
directions gives the TV bound at the abstract finite-measure level. -/
theorem swapBound {Ω : Type} [Fintype Ω] (S : Ω ≃ Ω)
    (w f g : Ω → ℝ) (bad : Ω → Prop) [DecidablePred bad]
    (hw : ∀ x, 0 ≤ w x) (hs : ∀ x, w (S x) = w x)
    (hf : ∀ x, f x ≤ 1) (hg : ∀ x, 0 ≤ g x)
    (agree : ∀ x, ¬bad x → f (S x) = g x) :
    (∑ x, w x * f x) - (∑ x, w x * g x) ≤
      ∑ x, if bad x then w x else 0 := by
  have transport : (∑ x, w x * f (S x)) = ∑ x, w x * f x := by
    calc
      _ = ∑ x, w (S x) * f (S x) := by simp_rw [hs]
      _ = _ := Equiv.sum_comp S (fun x => w x * f x)
  rw [← transport, ← sum_sub_distrib]
  apply sum_le_sum
  intro x _
  by_cases hx : bad x
  · rw [ite_eq_left hx, ← mul_sub]
    exact mul_le_of_le_one_right (hw x) ((sub_le_self _ (hg x)).trans (hf (S x)))
  · rw [ite_eq_right hx, agree x hx, sub_self]

/-- Contraction in (2) with V=t*N, V'=t'*N' and t'/t ≤ d. -/
theorem stage (U V U' V' A C ρ d : ℝ) (hU : 0 ≤ U) (hV : 0 ≤ V)
    (ha : 0 ≤ A) (hc : C ≤ A / 4) (hr : ρ ≤ 1)
    (hd : A*d ≤ ρ / 2) (hd' : d ≤ 1 / 4)
    (h₁ : U' ≤ (1 - ρ) * U + C * V) (h₂ : V' ≤ d * (V + U)) :
    U' + A * V' ≤ (1 - ρ / 2) * (U + A * V) := by
  have h₃ : C + A*d ≤ (1 - ρ/2)*A := by
    linarith [mul_le_mul_of_nonneg_left hd' ha, mul_le_mul_of_nonneg_right hr ha]
  linarith [mul_le_mul_of_nonneg_left h₂ ha, mul_le_mul_of_nonneg_right hd hU,
    mul_le_mul_of_nonneg_right h₃ hV]

/-- Common mass over ordinary symbols. m is the coordinatewise minimum
and p is the reference measure. The bounds use positive deficits. -/
theorem commonMass {X Y : Type} [Fintype X] [Fintype Y]
    (p m : Y → ℝ) (μ : X → Y → ℝ) (ε : ℝ)
    (attain : ∀ y, ∃ x, m y = μ x y)
    (tv : ∀ x, ∑ y, max (p y - μ x y) 0 ≤ ε) :
    (∑ y, p y) - (∑ y, m y) ≤ (Fintype.card X : ℝ) * ε ∧
    (∑ y, p y) - (∑ y, m y) ≤ (Fintype.card Y : ℝ) * ε := by
  rw [← sum_sub_distrib]
  constructor
  · calc
      _ ≤ ∑ y, ∑ x, max (p y - μ x y) 0 := by
        apply sum_le_sum
        intro y _
        obtain ⟨x, hx⟩ := attain y
        rw [hx]
        exact le_trans (le_max_left _ (0:ℝ))
          (single_le_sum (f := fun i => max (p y - μ i y) 0)
            (fun i _ => le_max_right _ _) (mem_univ x))
      _ ≤ _ := by
        rw [sum_comm]
        simpa using (sum_le_sum (s := (univ : Finset X)) (fun x _ => tv x))
  · calc
      _ ≤ ∑ _y : Y, ε := by
        apply sum_le_sum
        intro y _
        obtain ⟨x, hx⟩ := attain y
        rw [hx]
        exact le_trans (le_max_left _ (0:ℝ))
          ((single_le_sum (f := fun j => max (p j - μ x j) 0)
            (fun j _ => le_max_right _ _) (mem_univ y)).trans (tv x))
      _ = _ := by simp

lemma negMulLog (p : ℝ) (hp : 0 ≤ p) : -p * Real.log p ≤ 1 - p := by
  rcases hp.eq_or_lt with h | h
  · rw [← h]
    simp
  have a := Real.log_le_sub_one_of_pos (inv_pos.mpr h)
  rw [Real.log_inv] at a
  have b := mul_le_mul_of_nonneg_left a hp
  rwa [mul_neg, mul_sub, mul_inv_cancel₀ h.ne', mul_one, ← neg_mul] at b

/-- A slightly stronger bound than the entropy-continuity estimate used in §9. -/
theorem binaryEntropy (p : ℝ) (hp : 0 ≤ p) (h1 : p ≤ 1) :
    -p * Real.log p - (1-p) * Real.log (1-p) ≤ 2 * Real.sqrt p := by
  have a := negMulLog (Real.sqrt p) (Real.sqrt_nonneg p)
  rw [Real.log_sqrt hp] at a
  have b := mul_le_mul_of_nonneg_left a (Real.sqrt_nonneg p)
  rw [← mul_assoc, mul_neg, Real.mul_self_sqrt hp,
      mul_sub, mul_one, Real.mul_self_sqrt hp] at b
  linarith [negMulLog (1-p) (sub_nonneg.mpr h1)]

open MeasureTheory
open scoped ENNReal

/-- Section 7, on an arbitrary measurable space. Slice indices encode
the selected cut (including the identity choice) and common buffer word.
The geometric argument in PROOF.md supplies the slice invariance. -/
theorem exchangeMeasure {Ω I : Type} [MeasurableSpace Ω] [Fintype I]
    (μ ν : Measure Ω) (slice : I → Set Ω) (w : I → ℝ≥0∞)
    (S : I → Ω → Ω) (R : Ω → Ω)
    (law : ∀ A : Set Ω, MeasurableSet A → ν A = ∑ i, w i * μ (A ∩ slice i))
    (hs : ∀ i, MeasurableSet (slice i))
    (hp : ∀ i, MeasurePreserving (S i) μ μ)
    (hinv : ∀ i, S i ⁻¹' (slice i) = slice i)
    (piece : ∀ i x, x ∈ slice i → R x = S i x)
    (hm : Measurable R) (A : Set Ω) (ha : MeasurableSet A) :
    ν (R ⁻¹' A) = ν A := by
  rw [law _ (ha.preimage hm), law _ ha]
  apply sum_congr rfl
  intro i _
  have eq : (R ⁻¹' A) ∩ slice i = S i ⁻¹' (A ∩ slice i) := by
    rw [Set.preimage_inter, hinv i]
    ext x
    change (R x ∈ A ∧ x ∈ slice i) ↔ (S i x ∈ A ∧ x ∈ slice i)
    by_cases hx : x ∈ slice i
    · rw [piece i x hx]
    · simp [hx]
  rw [eq, (hp i).measure_preimage (ha.inter (hs i)).nullMeasurableSet]

/-- The eventwise coupling estimate for the two output words, after
a law-preserving exchange and outside its exceptional event. -/
theorem eventBound {Ω Y : Type} [MeasurableSpace Ω] (ν : Measure Ω)
    (R : Ω → Ω) (X Z : Ω → Y) (bad : Set Ω)
    (inv : ∀ A : Set Ω, MeasurableSet A → ν (R ⁻¹' A) = ν A)
    (agree : ∀ x, x ∉ bad → X (R x) = Z x)
    (D : Set Y) (hd : MeasurableSet (X ⁻¹' D)) :
    ν (X ⁻¹' D) ≤ ν (Z ⁻¹' D) + ν bad ∧
    ν (Z ⁻¹' D) ≤ ν (X ⁻¹' D) + ν bad := by
  rw [← inv _ hd]
  constructor
  · refine le_trans (measure_mono ?_) (measure_union_le _ _)
    intro x hx
    by_cases h : x ∈ bad
    · exact Or.inr h
    · exact Or.inl (show Z x ∈ D by rw [← agree x h]; exact hx)
  · refine le_trans (measure_mono ?_) (measure_union_le _ _)
    intro x hx
    by_cases h : x ∈ bad
    · exact Or.inr h
    · exact Or.inl (show X (R x) ∈ D by rw [agree x h]; exact hx)

end PC90175
