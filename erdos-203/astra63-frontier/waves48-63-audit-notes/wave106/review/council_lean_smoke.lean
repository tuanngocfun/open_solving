import W106CRTAndH3Extensions_repaired
open W106Extensions

def odd4 : DensityBound Nat := ⟨fun n => n % 2 == 1, 1, 2, by decide⟩

-- A list containing duplicate points is admitted: only count mass is asserted.
example : ∃ x ∈ ([0, 0, 1, 2] : List Nat), ∀ b ∈ [odd4], b.pred x = false := by
  apply strict_density_avoids
  · intro b hb
    simp only [List.mem_singleton] at hb
    subst b
    decide
  · intro b hb
    simp only [List.mem_singleton] at hb
    subst b
    decide
  · decide

-- Nonempty base : y=1. Both fibers are allowed to be completely unrelated.
example : ∃ y : Bool, ∃ x ∈ (if y then [0,1] else [] : List Nat),
    (!y) = false ∧ ∀ f ∈ ([fun n : Nat => n == 0] : List (Nat → Bool)), f x = false := by
  apply primary_peel_step_on_unhit
  · exact ⟨true, rfl⟩
  · intro y hy
    cases y
    · contradiction
    · decide
