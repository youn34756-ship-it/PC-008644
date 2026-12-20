import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Convert

/- PC-8644. Finite algebra and decision lemmas used in Proof.md. -/
namespace Contrast

/-- Averaging both signs removes the odd powers exactly. -/
theorem even_part (g s t : ℝ) :
    ((g+t*s)^4 + (g-t*s)^4)/2 = g^4 + 6*g^2*t^2*s^2 + t^4*s^4 := by
  ring

/-- Fourth cumulant under an independent Gaussian convolution, stated
using the central moment formulas. -/
theorem cumulant (v w m t : ℝ) :
    (3*w^2 + 6*w*t^2*v + t^4*m) - 3*(w+t^2*v)^2 =
    (t^2)^2 * (m - 3*v^2) := by
  ring

/-- A shot contribution to one contrast. -/
theorem response (x y z : ℝ) :
    0 ≤ (2*y - x - z)^2 := sq_nonneg _

/-- A variance witness at nonzero binary fraction. -/
theorem witness (b v s : ℝ) (hb : 0 < b) (hs : 0 < s) :
    v < v + b^2*s := by
  exact lt_add_of_pos_right v (by positivity)

/-- Pointwise upper-quantile test rule, including randomized ties. -/
theorem threshold (s c p q : ℝ) (hp : 0 ≤ p) (hp' : p ≤ 1)
    (lo : s < c → q = 0) (hi : c < s → q = 1) :
    (p-q)*(s-c) ≤ 0 := by
  rcases lt_trichotomy s c with h|h|h
  · rw [lo h, sub_zero]
    exact mul_nonpos_of_nonneg_of_nonpos hp (sub_nonpos.mpr h.le)
  · simp [h]
  · rw [hi h]
    exact mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr hp') (sub_nonneg.mpr h.le)

/-- For a finite null law, the weighted integrals preserve the test ordering. -/
theorem optimal {ι : Type} (I : Finset ι) (w s p q : ι → ℝ) (c : ℝ)
    (hw : ∀ i ∈ I, 0 ≤ w i)
    (hp : ∀ i ∈ I, 0 ≤ p i) (hp' : ∀ i ∈ I, p i ≤ 1)
    (lo : ∀ i ∈ I, s i < c → q i = 0)
    (hi : ∀ i ∈ I, c < s i → q i = 1)
    (size : ∑ i ∈ I, w i * p i = ∑ i ∈ I, w i * q i) :
    ∑ i ∈ I, w i * p i * s i ≤ ∑ i ∈ I, w i * q i * s i := by
  have h : ∑ i ∈ I, (w i * p i * s i - w i * q i * s i -
      (w i * p i - w i * q i) * c) ≤ 0 := by
    apply Finset.sum_nonpos
    intro i hi'
    convert mul_nonpos_of_nonneg_of_nonpos (hw i hi')
      (threshold (s i) c (p i) (q i) (hp i hi') (hp' i hi') (lo i hi') (hi i hi')) using 1
    ring
  rw [Finset.sum_sub_distrib, Finset.sum_sub_distrib, ← Finset.sum_mul,
    Finset.sum_sub_distrib, size, sub_self, zero_mul, sub_zero] at h
  exact sub_nonpos.mp h

/-- Uniform expansion plus score ordering transfers to an upper power bound. -/
theorem envelope (α b r power score best : ℝ)
    (err : |power - (α + b^2*score)| ≤ r) (h : score ≤ best) :
    power ≤ α + b^2*best + r := by
  have e := (abs_le.mp err).2
  linarith [mul_le_mul_of_nonneg_left h (sq_nonneg b)]

#print axioms even_part
#print axioms cumulant
#print axioms response
#print axioms witness
#print axioms threshold
#print axioms optimal
#print axioms envelope
end Contrast
