import PeelRound1Preservation

/-! The two concrete reverse lifts for the pinned 43-smooth table.
The final theorem consumes a core-escaping point; existence of that
point and completeness of the table are separate obligations. -/
namespace Erdos203.Peel43Restore

open PeelRound1Rows PeelRound1Preservation PeelRound2Blocks
open PeelHigherBatch PeelSquareBatch SurvivorPeriods

theorem actual_second_round_preserves_and_avoids (x y : Nat) (target : Nat → Nat) :
    ∃ A B : Nat,
      (∀ r ∈ round2Core, (2^A * 3^B)%r.p = (2^x * 3^y)%r.p) ∧
      (∀ p ∈ round2Removed, (2^A * 3^B)%p ≠ target p%p) := by
  obtain ⟨A, B, hExtra, hBlock⟩ :=
    assemble_local_blocks secondRoundBlocks untouchedModuli round2_grid x y target
      (fun _ => x) (fun _ => y)
  have keep (m : Nat) (hm : m ∈ round2LowerModuli) :
      A%m = x%m ∧ B%m = y%m := by
    rcases List.mem_append.mp hm with h | h
    · obtain ⟨d, hd, rfl⟩ := List.mem_map.mp h
      exact ⟨(hBlock d hd).1, (hBlock d hd).2.1⟩
    · exact hExtra m h
  have hA := mod_listPeriod round2LowerModuli (fun m hm => (keep m hm).1)
  have hB := mod_listPeriod round2LowerModuli (fun m hm => (keep m hm).2)
  rw [round2_period] at hA hB
  refine ⟨A, B, fun r hr => rowCheck_preserves
    (List.all_eq_true.mp round2_core_checks r hr) hA hB, ?_⟩
  intro p hp
  rw [round2_removed_from_blocks] at hp
  obtain ⟨d, hd, hrow⟩ := List.mem_flatMap.mp hp
  obtain ⟨r, hr, rfl⟩ := List.mem_map.mp hrow
  exact (hBlock d hd).2.2 r hr

def roundOnePrimes : List Nat := firstRoundSurvivors.map PeriodRow.p

def corePrimes : List Nat := round2Core.map PeriodRow.p

def listedPrimePool : List Nat :=
  roundOnePrimes ++ (firstRoundBlocks.flatMap (fun d => d.rows)).map PrimeSquarePeeling.Row.p

def hit (target : Nat → Nat) (p : Nat) (xy : Nat × Nat) : Prop :=
  (2^xy.1 * 3^xy.2)%p = target p%p

theorem listed_pool_count : listedPrimePool.length = 2156 := by
  simp only [listedPrimePool, roundOnePrimes, List.length_append, List.length_map,
    first_round_survivor_count, first_round_row_count]

theorem restore_second_round (target : Nat → Nat) (xy : Nat × Nat)
    (esc : ReversePeeling.Avoids (· ∈ corePrimes) (hit target) xy) :
    ∃ ab : Nat × Nat, ReversePeeling.Avoids (· ∈ roundOnePrimes) (hit target) ab := by
  obtain ⟨A, B, stay, avoid⟩ := actual_second_round_preserves_and_avoids xy.1 xy.2 target
  refine ⟨(A,B), ?_⟩
  intro p hp
  obtain ⟨r, hr, rfl⟩ := List.mem_map.mp hp
  by_cases h : r.p ∈ round2Removed
  · exact avoid r.p h
  · have hc : r ∈ round2Core := by
      apply List.mem_filter.mpr
      exact ⟨hr, by simp [List.contains_iff_mem, h]⟩
    intro hh
    exact esc r.p (List.mem_map.mpr ⟨r, hc, rfl⟩) ((stay r hc).symm.trans hh)

/-- One core escape lifts through 2040 → 2067 → 2156 listed rows,
for every assignment of original prime-hit targets. -/
theorem restore_full_pool (target : Nat → Nat) (xy : Nat × Nat)
    (esc : ReversePeeling.Avoids (· ∈ corePrimes) (hit target) xy) :
    ∃ ab : Nat × Nat, ReversePeeling.Avoids (· ∈ listedPrimePool) (hit target) ab := by
  obtain ⟨uv, huv⟩ := restore_second_round target xy esc
  obtain ⟨A, B, stay, avoid⟩ := actual_first_round_preserves_and_avoids uv.1 uv.2 target
  refine ⟨(A,B), ?_⟩
  intro p hp
  rcases List.mem_append.mp hp with hp | hp
  · obtain ⟨r, hr, rfl⟩ := List.mem_map.mp hp
    intro hh
    exact huv r.p (List.mem_map.mpr ⟨r, hr, rfl⟩) ((stay r hr).symm.trans hh)
  · obtain ⟨r, hr, rfl⟩ := List.mem_map.mp hp
    obtain ⟨d, hd, hm⟩ := List.mem_flatMap.mp hr
    exact avoid d hd r hm

#print axioms actual_second_round_preserves_and_avoids
#print axioms listed_pool_count
#print axioms restore_second_round
#print axioms restore_full_pool
end Erdos203.Peel43Restore
