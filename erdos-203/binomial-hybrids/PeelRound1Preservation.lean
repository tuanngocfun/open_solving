import PeelRound1Rows
import PeelHigherBatch

/-! The concrete survivor-preservation bridge for Round 1 of the pinned
43-smooth pool, with the same lifted pair witnessing both conclusions. -/
namespace Erdos203.PeelRound1Preservation

open SurvivorPeriods PeelRound1Rows PeelHigherBatch PeelSquareBatch

def lowerModuli : List Nat := firstRoundBlocks.map LocalBlock.lower

theorem first_round_lower_period : listPeriod lowerModuli = certifiedPeriod := by decide

theorem first_round_preserves {A B x y : Nat}
    (hx : ∀ d ∈ firstRoundBlocks, A % d.lower = x % d.lower)
    (hy : ∀ d ∈ firstRoundBlocks, B % d.lower = y % d.lower)
    {r : PeriodRow} (hr : r ∈ firstRoundSurvivors) :
    (2^A * 3^B)%r.p = (2^x * 3^y)%r.p := by
  have hA := mod_listPeriod lowerModuli (fun m hm => by
    obtain ⟨d, hd, rfl⟩ := List.mem_map.mp hm
    exact hx d hd)
  have hB := mod_listPeriod lowerModuli (fun m hm => by
    obtain ⟨d, hd, rfl⟩ := List.mem_map.mp hm
    exact hy d hd)
  rw [first_round_lower_period] at hA hB
  exact rowCheck_preserves (List.all_eq_true.mp first_round_survivor_checks r hr) hA hB

/-- A single lift avoids the 89 charged prime targets and leaves all
2,067 survivor residues unchanged, for all input exponents and targets. -/
theorem actual_first_round_preserves_and_avoids (x y : Nat) (target : Nat → Nat) :
    ∃ A B : Nat,
      (∀ r ∈ firstRoundSurvivors, (2^A * 3^B)%r.p = (2^x * 3^y)%r.p) ∧
      (∀ d ∈ firstRoundBlocks, ∀ r ∈ d.rows, (2^A * 3^B)%r.p ≠ target r.p%r.p) := by
  obtain ⟨A, B, h⟩ := actual_first_round_avoids x y target
  exact ⟨A, B, fun _ hr => first_round_preserves
    (fun d hd => (h d hd).1) (fun d hd => (h d hd).2.1) hr,
    fun d hd => (h d hd).2.2⟩

/-- The changed period 2 divides the global period but fails the local
modular-power check for prime 5 (whose original period is 4). -/
theorem rejects_dividing_nonperiod :
    certifiedPeriod % 2 = 0 ∧ rowCheck certifiedPeriod ⟨5, 2⟩ = false := by decide

#print axioms first_round_lower_period
#print axioms first_round_preserves
#print axioms actual_first_round_preserves_and_avoids
#print axioms rejects_dividing_nonperiod
end Erdos203.PeelRound1Preservation
