import Smooth43FiberCaps
import SmoothFiberInterface
import Peel43Restore

/-! Specialization of the weighted argument to the actual bounded
43-smooth core and the proved reverse lifts. The three semantic
hypotheses remain explicit: escape floor, activation caps, geometry. -/
namespace Erdos203.Smooth43CoreBridge

open SurvivorPeriods PeelRound1Rows PeelRound2Blocks
open Smooth43FiberCaps Peel43Restore WeightedFiberBridge SmoothFiberInterface

def basePeriod : Nat := round2Period / 43
abbrev Base := Fin basePeriod × Fin basePeriod
abbrev Fiber := Fin 43 × Fin 43

private theorem period_factor : round2Period = 43 * basePeriod := by decide
private theorem base_coprime : basePeriod.gcd 43 = 1 := by decide

def oldRows : List PeriodRow := round2Core.filter (fun r => r.e % 43 != 0)

private noncomputable def glue (x : Fin basePeriod) (u : Fin 43) : Nat :=
  Classical.choose (PeelRoundCRT.crt_pair basePeriod 43 x.val u.val base_coprime)

private theorem glue_coordinates (x : Fin basePeriod) (u : Fin 43) :
    glue x u % basePeriod = x.val ∧ glue x u % 43 = u.val := by
  have h := Classical.choose_spec (PeelRoundCRT.crt_pair basePeriod 43 x.val u.val base_coprime)
  simpa only [glue, Nat.mod_eq_of_lt x.isLt, Nat.mod_eq_of_lt u.isLt] using h

noncomputable def combine (x : Base) (u : Fiber) : Nat × Nat :=
  (glue x.1 u.1, glue x.2 u.2)

theorem combine_coordinates (x : Base) (u : Fiber) :
    (combine x u).1 % basePeriod = x.1.val ∧ (combine x u).2 % basePeriod = x.2.val ∧
    (combine x u).1 % 43 = u.1.val ∧ (combine x u).2 % 43 = u.2.val :=
  ⟨(glue_coordinates x.1 u.1).1, (glue_coordinates x.2 u.2).1,
   (glue_coordinates x.1 u.1).2, (glue_coordinates x.2 u.2).2⟩

def oldHit (target : Nat → Nat) (r : PeriodRow) (x : Base) : Bool :=
  (2^x.1.val * 3^x.2.val)%r.p == target r.p%r.p

def newHit (target : Nat → Nat) (r : FiberCap) (x : Base) (u : Fiber) : Prop :=
  hit target r.row.p (combine x u)

/-- Project the original equation by raising both sides to the 43rd
power. Its value is independent of the chosen mod-43 coordinates. -/
def active (target : Nat → Nat) (r : FiberCap) (x : Base) : Bool :=
  (2^(43*x.1.val) * 3^(43*x.2.val))%r.row.p == (target r.row.p)^43%r.row.p

private theorem only_43_divisors : ∀ i : Fin 44, 43 % i.val = 0 → i.val = 1 ∨ i.val = 43 :=
  by decide

private theorem old_check {r : PeriodRow} (hr : r ∈ oldRows) :
    rowCheck basePeriod r = true := by
  obtain ⟨hcore, hnot⟩ := List.mem_filter.mp hr
  have hnot' : r.e % 43 ≠ 0 := by simpa using hnot
  have good := List.all_eq_true.mp round2_core_checks r hcore
  simp only [rowCheck, Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq] at good ⊢
  rcases good with ⟨⟨⟨⟨hpos, hbits⟩, hdiv⟩, h2⟩, h3⟩
  have hg : (43 : Nat).gcd r.e = 1 := by
    have h43 := Nat.gcd_dvd_left 43 r.e
    have hb := Nat.le_of_dvd (by decide : 0 < (43 : Nat)) h43
    rcases only_43_divisors ⟨_, Nat.lt_succ_of_le hb⟩ (Nat.mod_eq_zero_of_dvd h43) with h | h
    · exact h
    · exact False.elim (hnot' (Nat.mod_eq_zero_of_dvd (h ▸ Nat.gcd_dvd_right 43 r.e)))
  have hd := Nat.gcd_eq_left (Nat.dvd_of_mod_eq_zero hdiv)
  rw [period_factor, Nat.gcd_mul_right_right_of_gcd_eq_one (Nat.gcd_comm 43 r.e ▸ hg)] at hd
  exact ⟨⟨⟨⟨hpos, hbits⟩, Nat.mod_eq_zero_of_dvd (Nat.gcd_eq_left_iff_dvd.mp hd)⟩, h2⟩, h3⟩

theorem old_hit_independent (target : Nat → Nat) {r : PeriodRow} (hr : r ∈ oldRows)
    (x : Base) (u : Fiber) :
    hit target r.p (combine x u) ↔ oldHit target r x = true := by
  have h := combine_coordinates x u
  have hx : (combine x u).1 % basePeriod = x.1.val % basePeriod :=
    h.1.trans (Nat.mod_eq_of_lt x.1.isLt).symm
  have hy : (combine x u).2 % basePeriod = x.2.val % basePeriod :=
    h.2.1.trans (Nat.mod_eq_of_lt x.2.isLt).symm
  have same := rowCheck_preserves (old_check hr) hx hy
  simp only [oldHit, beq_iff_eq, hit, same]

private theorem scaled_congruence {a b : Nat} (h : a % basePeriod = b % basePeriod) :
    (43*a) % round2Period = (43*b) % round2Period := by
  rw [period_factor, Nat.mul_mod_mul_left, Nat.mul_mod_mul_left, h]

private theorem power_mod_eq (v p k : Nat) : (v%p)^k%p = v^k%p := by
  induction k with
  | zero => rfl
  | succ k ih =>
    simp only [Nat.pow_succ]
    rw [Nat.mul_mod _ _ p, ih, Nat.mod_mod, ← Nat.mul_mod]

theorem projected_value_independent {r : FiberCap} (hr : r ∈ fiberCaps) (x : Base) (u : Fiber) :
    ((2^(combine x u).1 * 3^(combine x u).2)%r.row.p)^43%r.row.p =
      (2^(43*x.1.val) * 3^(43*x.2.val))%r.row.p := by
  have hc : r.row ∈ round2Core := by
    have hf : r.row ∈ fiberCaps.map FiberCap.row := List.mem_map.mpr ⟨r,hr,rfl⟩
    rw [fiber_rows_match] at hf
    exact (List.mem_filter.mp hf).1
  have cert := List.all_eq_true.mp round2_core_checks r.row hc
  have h := combine_coordinates x u
  have scx := scaled_congruence (h.1.trans (Nat.mod_eq_of_lt x.1.isLt).symm)
  have scy := scaled_congruence (h.2.1.trans (Nat.mod_eq_of_lt x.2.isLt).symm)
  rw [power_mod_eq, Nat.mul_pow, ← Nat.pow_mul, ← Nat.pow_mul,
    Nat.mul_comm (combine x u).1 43, Nat.mul_comm (combine x u).2 43]
  exact rowCheck_preserves cert scx scy

theorem new_hit_implies_active (target : Nat → Nat) {r : FiberCap} (hr : r ∈ fiberCaps)
    (x : Base) (u : Fiber) (hh : newHit target r x u) : active target r x = true := by
  have projected := congrArg (fun z : Nat => z^43 % r.row.p) hh
  change ((2^(combine x u).1 * 3^(combine x u).2)%r.row.p)^43%r.row.p =
    ((target r.row.p)%r.row.p)^43%r.row.p at projected
  rw [projected_value_independent hr x u, power_mod_eq] at projected
  exact beq_iff_eq.mpr projected

private theorem scale_total (xs : List α) (c : Nat) (f : α → Nat) :
    total xs (fun x => c * f x) = c * total xs f := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih => simp [total, ih, Nat.mul_add]

/--
Conditional exclusion for the concrete, pinned 2,156-prime pool. Masses
may be cleared at any positive multiple of the certificate denominator.
No independent activation predicate or abstract hit-compatibility
assumption is used. The target is arbitrary, including zero residues.
-/
theorem escape_listed43_of_bounds (target : Nat → Nat) (xs : List Base)
    (mass : Base → Nat) (scale : Nat) (hscale : 0 < scale)
    (hfloor : scale * escapeFloor ≤ total xs (mask (oldEscape oldRows (oldHit target)) mass))
    (hcaps : ∀ r ∈ fiberCaps, eventMass xs mass (active target r) ≤ scale * r.bound)
    (hgeom : ∀ x ∈ xs, oldEscape oldRows (oldHit target) x = true →
      (∀ u : Fiber, ∃ r ∈ fiberCaps, newHit target r x u) →
        65 ≤ activeCount fiberCaps (active target) x) :
    ∃ ab : Nat × Nat, ReversePeeling.Avoids (· ∈ listedPrimePool) (hit target) ab := by
  have scaledExact :
      total fiberCaps (fun r => min (scale * escapeFloor) (scale * r.bound)) =
        scale * cappedSum := by
    simp only [Nat.mul_min_mul_left, scale_total, exact_scaled_budget.1]
  obtain ⟨x, _, _, u, hOld, hNew⟩ :=
    escape_core_of_capped_certificate xs oldRows fiberCaps mass (oldHit target)
      (active target) (newHit target) (fun r => scale * r.bound)
      (scale * escapeFloor) 65 78759170127806510076987 1530065992539070604047
      (Nat.mul_pos hscale floor_pos) hfloor hcaps smooth43_budget_comparison
      (by
        rw [scaledExact, Nat.mul_assoc, exact_scaled_budget.2.1, ← Nat.mul_assoc]
        exact Nat.le_refl _) hgeom
  apply restore_full_pool target (combine x u)
  intro p hp hh
  obtain ⟨r, hr, rfl⟩ := List.mem_map.mp hp
  by_cases h : r.e % 43 = 0
  · have hf : r ∈ fiberCaps.map FiberCap.row := by
      rw [fiber_rows_match]
      exact List.mem_filter.mpr ⟨hr, beq_iff_eq.mpr h⟩
    obtain ⟨c, hc, rfl⟩ := List.mem_map.mp hf
    exact hNew c hc hh
  · have ho : r ∈ oldRows := List.mem_filter.mpr ⟨hr, by simp [h]⟩
    have ht := (old_hit_independent target ho x u).mp hh
    exact Bool.noConfusion ((hOld r ho).symm.trans ht)

#print axioms combine_coordinates
#print axioms old_hit_independent
#print axioms projected_value_independent
#print axioms new_hit_implies_active
#print axioms escape_listed43_of_bounds
end Erdos203.Smooth43CoreBridge
