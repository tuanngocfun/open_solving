import W106CRTAndH3Extensions_repaired
open W106Extensions

example : ∃ x ∈ [0,1,2,3], ∀ b ∈
    ([⟨fun y : Nat => y == 0, 1, 4, by decide⟩,
      ⟨fun y : Nat => y == 1, 1, 4, by decide⟩] : List (DensityBound Nat)),
    b.pred x = false := by
  apply strict_density_avoids <;> simp [hitCount] <;> decide

-- Empty unaffected fiber is allowed at y=true; the proof must only
-- require a strict bound on y=false.
example : ∃ y : Bool, ∃ x ∈ (if y then [] else [0,1]),
      y = false ∧ ∀ f ∈ [fun t : Nat => t == 0], f x = false := by
  apply primary_peel_step_on_unhit (fun y : Bool => if y then [] else [0,1]) (fun y => y) (fun _ => [fun t : Nat => t == 0])
  · exact ⟨false, rfl⟩
  · intro y hy
    change y = false at hy
    subst y
    decide
