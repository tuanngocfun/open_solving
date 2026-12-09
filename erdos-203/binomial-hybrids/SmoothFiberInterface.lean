import WeightedFiberBridge
import ReversePeeling

/-!
The finite interface between the Section 6 hypotheses and a core escape.
This file does not assert that those hypotheses hold for any prime pool.
-/
namespace SmoothFiberInterface

open WeightedFiberBridge

def oldEscape (old : List σ) (oldHit : σ → α → Bool) (x : α) : Bool :=
  !(old.any (fun r => oldHit r x))

theorem strict_on_scaled_caps {S L B num den : Nat}
    (hL : 0 < L) (hnum : num < den * B) (hsum : S * den ≤ L * num) :
    S < L * B := by
  apply Nat.lt_of_mul_lt_mul_right (a := den)
  calc
    S * den ≤ L * num := hsum
    _ < L * (den * B) := Nat.mul_lt_mul_of_pos_left hnum hL
    _ = L * B * den := by rw [Nat.mul_comm den B, ← Nat.mul_assoc]

/--
An escaping pair in a finite-coordinate pure-cover model. `oldHit` depends
only on the base coordinates; `newHit` is the full predicate on a fiber.
The required geometric statement is about the full local cover by the
actual new rows, but counts only rows whose base predicates are active.
-/
theorem escape_core_of_capped_certificate
    (xs : List α) (old : List σ) (fresh : List ρ)
    (mass : α → Nat) (oldHit : σ → α → Bool)
    (active : ρ → α → Bool) (newHit : ρ → α → β → Prop) (cap : ρ → Nat)
    (L B num den : Nat) (hL : 0 < L)
    (hfloor : L ≤ total xs (mask (oldEscape old oldHit) mass))
    (hcaps : ∀ r ∈ fresh, eventMass xs mass (active r) ≤ cap r)
    (hnum : num < den * B)
    (hsum : total fresh (fun r => min L (cap r)) * den ≤ L * num)
    (hgeom : ∀ x ∈ xs, oldEscape old oldHit x = true →
      (∀ y, ∃ r ∈ fresh, newHit r x y) → B ≤ activeCount fresh active x) :
    ∃ x ∈ xs, 0 < mass x ∧ ∃ y,
      (∀ r ∈ old, oldHit r x = false) ∧ (∀ r ∈ fresh, ¬ newHit r x y) := by
  obtain ⟨x, hx, he, hw, y, hy⟩ :=
    exists_uncovered xs fresh mass (oldEscape old oldHit) active cap L B hL hfloor hcaps
      (strict_on_scaled_caps hL hnum hsum) (fun x y => ∃ r ∈ fresh, newHit r x y) hgeom
  refine ⟨x, hx, hw, y, ?_, ?_⟩
  · have hall : old.any (fun r => oldHit r x) = false := by
      simpa [oldEscape, Bool.not_eq_true] using he
    intro r hr
    cases h : oldHit r x with
    | false => rfl
    | true => exact False.elim (List.any_eq_false.mp hall r hr h)
  · intro r hr h
    exact hy ⟨r, hr, h⟩

/-- Composition of the finite weighted argument with the checked reverse
peel ledger. The supplied `encodeCore` and `coreHit` relate the geometric
fiber model to the ledger's initial state. An actual prime pool must prove
this compatibility and instantiate every round, not just its row counts. -/
theorem escape_full_of_capped_certificate
    (xs : List α) (old : List σ) (fresh : List ρ)
    (mass : α → Nat) (oldHit : σ → α → Bool)
    (active : ρ → α → Bool) (newHit : ρ → α → β → Prop) (cap : ρ → Nat)
    (L B num den : Nat) (hL : 0 < L)
    (hfloor : L ≤ total xs (mask (oldEscape old oldHit) mass))
    (hcaps : ∀ r ∈ fresh, eventMass xs mass (active r) ≤ cap r)
    (hnum : num < den * B)
    (hsum : total fresh (fun r => min L (cap r)) * den ≤ L * num)
    (hgeom : ∀ x ∈ xs, oldEscape old oldHit x = true →
      (∀ y, ∃ r ∈ fresh, newHit r x y) → B ≤ activeCount fresh active x)
    {Row : Type u} {State : Nat → Type v}
    (rows : Nat → Row → Prop) (hit : (i : Nat) → Row → State i → Prop)
    (encodeCore : α → β → State 0)
    (coreHit : ∀ x y p, rows 0 p → hit 0 p (encodeCore x y) →
      (∃ r ∈ old, oldHit r x = true) ∨ (∃ r ∈ fresh, newHit r x y))
    (n : Nat)
    (step : ∀ i, i < n →
      Erdos203.ReversePeeling.Round (State i) (State (i+1)) Row
        (rows i) (rows (i+1)) (hit i) (hit (i+1))) :
    ∃ x : State n, Erdos203.ReversePeeling.Avoids (rows n) (hit n) x := by
  obtain ⟨x, _, _, y, hOld, hNew⟩ :=
    escape_core_of_capped_certificate xs old fresh mass oldHit active newHit cap
      L B num den hL hfloor hcaps hnum hsum hgeom
  apply Erdos203.ReversePeeling.restoreStages rows hit (encodeCore x y) ?_ n step
  intro p hp hh
  rcases coreHit x y p hp hh with ⟨r, hr, h⟩ | ⟨r, hr, h⟩
  · simp [hOld r hr] at h
  · exact hNew r hr h

/-- Only the constant comparison, not the provenance of the arithmetic. -/
theorem smooth43_budget_comparison :
    78759170127806510076987 < 1530065992539070604047 * (65 : Nat) := by decide

/-- Only the constant comparison, not the provenance of the arithmetic. -/
theorem smooth47_budget_comparison :
    892160744931224037349539750405097 <
      14022278371315184780020918752247 * (71 : Nat) := by decide

#print axioms strict_on_scaled_caps
#print axioms escape_core_of_capped_certificate
#print axioms escape_full_of_capped_certificate
#print axioms smooth43_budget_comparison
#print axioms smooth47_budget_comparison

end SmoothFiberInterface
