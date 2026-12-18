import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Algebra for thermal prediction with dimers and isolated sites

The weights on a binary fiber are unnormalized.  The kernel estimate concerns
a single entry before time integration.  The last identity is coordinatewise
over any field of characteristic zero and includes both choices of the well.
-/

namespace ThermalPrediction

theorem conditionalRisk (u v y : ℝ) (h : u + v ≠ 0) :
    u * (1 - y)^2 + v * (-1 - y)^2 =
      4*u*v / (u+v) + (u+v) * (y - (u-v)/(u+v))^2 := by
  field_simp
  ring

theorem bayesRisk (u v : ℝ) (h : 0 < u + v) :
    (∀ y : ℝ, 4*u*v / (u+v) ≤ u * (1 - y)^2 + v * (-1 - y)^2) ∧
    (∃ y : ℝ, u * (1 - y)^2 + v * (-1 - y)^2 = 4*u*v / (u+v)) := by
  constructor
  · intro y
    rw [conditionalRisk u v y h.ne']
    exact le_add_of_nonneg_right (mul_nonneg h.le (sq_nonneg _))
  · refine ⟨(u-v)/(u+v), ?_⟩
    rw [conditionalRisk u v _ h.ne', sub_self]
    ring

noncomputable def numerator (N s d l w W : ℝ) : ℝ :=
  N - 2*s - d - 2*l + s*(4*w/(w+1)) + d*w + l*(4*W/(W+1))

theorem residual (N s d l w W : ℝ) (hw : 1 ≤ w) (hW : 1 ≤ W) :
    numerator N s d l w W - (N + d*w) =
      s * (2*(w-1)/(w+1)) - d + l * (2*(W-1)/(W+1)) := by
  have hw' : 0 < w+1 := by linarith
  have hW' : 0 < W+1 := by linarith
  unfold numerator
  field_simp
  ring

theorem ratioBounds (w : ℝ) (hw : 1 ≤ w) :
    0 ≤ 2*(w-1)/(w+1) ∧ 2*(w-1)/(w+1) ≤ 2 := by
  have h : 0 < w+1 := by linarith
  exact ⟨div_nonneg (by linarith) h.le, (div_le_iff₀ h).mpr (by linarith)⟩

theorem riskBound (N s d l w W : ℝ) (hs : 0 ≤ s) (hd : 0 ≤ d)
    (hl : 0 ≤ l) (hl' : l ≤ 1) (hw : 1 ≤ w) (hW : 1 ≤ W) :
    |numerator N s d l w W - (N + d*w)| ≤ 2*(s+d) + 2 := by
  rw [residual _ _ _ _ _ _ hw hW]
  obtain ⟨p, q⟩ := ratioBounds w hw
  obtain ⟨r, t⟩ := ratioBounds W hW
  exact abs_le.mpr ⟨by linarith [mul_nonneg hs p, mul_nonneg hl r],
    by linarith [mul_le_mul_of_nonneg_left q hs, mul_le_mul_of_nonneg_left t hl]⟩

/-- Sharp maximum in the Hamming-distance estimate. -/
theorem kernelBound (q : ℝ) : q*(1-q)^3 ≤ 27/256 := by
  have id : 27/256 - q*(1-q)^3 =
      (q-1/4)^2 * ((q-5/4)^2 + 1/8) := by ring
  exact sub_nonneg.mp (id.symm ▸ (by positivity :
    0 ≤ (q-1/4)^2 * ((q-5/4)^2 + 1/8)))

/-- Elimination in the approximate two-state system after applying H.
The inputs are individual coordinates of the displayed vectors in (6). -/
theorem cancellation {K : Type*} [Field K] [CharZero K]
    (a b c l ρ U S D F eD eF : K) (hl : l = 0 ∨ l = 1) (hρ : ρ ≠ 0) :
    (-a*S - b*D - 8*l*c*F) - b/ρ*(-b*U - ρ*D + eD)
      - (8*l*c/7)*(-c*U + (1-8*l)*F + eF) =
    -a*S + (b^2/ρ + 8*l*c^2/7)*U - b/ρ*eD - (8*l*c/7)*eF := by
  rcases hl with rfl | rfl <;> field_simp <;> ring

#print axioms conditionalRisk
#print axioms bayesRisk
#print axioms residual
#print axioms ratioBounds
#print axioms riskBound
#print axioms kernelBound
#print axioms cancellation

end ThermalPrediction
