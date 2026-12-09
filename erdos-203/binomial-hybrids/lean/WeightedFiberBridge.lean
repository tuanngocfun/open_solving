import Std

/-!
# Finite weighted escape-to-uncovered-fiber bridge

Natural-number masses represent exact finite rational weights after clearing
one common denominator (including the lower bound and all row caps).
`base` and `rows` are lists, so multiplicities are explicit.  The theorem
requires a fiber-cover lower bound for those same row occurrences, not for
an unrelated direction histogram. No independence of the rows is assumed.
-/

namespace WeightedFiberBridge

def total (xs : List α) (f : α → Nat) : Nat :=
  match xs with
  | [] => 0
  | x :: ys => f x + total ys f

private theorem total_zero (xs : List α) : total xs (fun _ => 0) = 0 := by
  induction xs with
  | nil => rfl
  | cons _ _ ih => simp [total, ih]

private theorem total_add (xs : List α) (f g : α → Nat) :
    total xs (fun x => f x + g x) = total xs f + total xs g := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp only [total, ih]; omega

private theorem total_mul_left (xs : List α) (c : Nat) (f : α → Nat) :
    total xs (fun x => c * f x) = c * total xs f := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih => simp [total, ih, Nat.mul_add]

private theorem total_mono (xs : List α) {f g : α → Nat}
    (h : ∀ x ∈ xs, f x ≤ g x) : total xs f ≤ total xs g := by
  induction xs with
  | nil => exact Nat.le_refl _
  | cons x xs ih =>
    exact Nat.add_le_add (h x (by simp))
      (ih (fun y hy => h y (List.mem_cons_of_mem _ hy)))

private theorem total_swap (xs : List α) (ys : List β) (f : α → β → Nat) :
    total xs (fun x => total ys (f x)) =
      total ys (fun y => total xs (fun x => f x y)) := by
  induction xs with
  | nil => simp [total, total_zero]
  | cons x xs ih =>
    simp only [total, ih, total_add]

def mask (esc : α → Bool) (w : α → Nat) (x : α) : Nat :=
  if esc x then w x else 0

def eventMass (xs : List α) (w : α → Nat) (event : α → Bool) : Nat :=
  total xs (fun x => if event x then w x else 0)

def activeCount (rows : List ρ) (hit : ρ → α → Bool) (x : α) : Nat :=
  total rows (fun r => if hit r x then 1 else 0)

/-- Exact double counting of weighted point/row incidences. -/
theorem weighted_incidence_identity (xs : List α) (rows : List ρ)
    (w : α → Nat) (hit : ρ → α → Bool) :
    total xs (fun x => w x * activeCount rows hit x) =
      total rows (fun r => eventMass xs w (hit r)) := by
  unfold activeCount eventMass
  calc
    _ = total xs (fun x => total rows (fun r => if hit r x then w x else 0)) := by
      congr 1
      funext x
      rw [← total_mul_left]
      congr 1
      funext r
      cases hit r x <;> simp
    _ = _ := total_swap xs rows _

/-- Division-free capped conditional bound:
    L * mass(U ∩ C) ≤ mass(U) * min(L, cap).
    For positive L and U this is P(C | U) ≤ min(1, cap/L). -/
theorem capped_conditional_mass (xs : List α) (w : α → Nat)
    (esc event : α → Bool) (L cap : Nat)
    (hfloor : L ≤ total xs (mask esc w))
    (hcap : eventMass xs w event ≤ cap) :
    L * eventMass xs (mask esc w) event ≤ total xs (mask esc w) * min L cap := by
  have hU : eventMass xs (mask esc w) event ≤ total xs (mask esc w) :=
    total_mono xs (by intro x _; cases event x <;> simp)
  have hC : eventMass xs (mask esc w) event ≤ cap := Nat.le_trans
    (total_mono xs (f := fun x => if event x then mask esc w x else 0)
      (g := fun x => if event x then w x else 0)
      (by intro x _; cases event x <;> cases he : esc x <;> simp [mask, he])) hcap
  by_cases h : L ≤ cap
  · rw [Nat.min_eq_left h, Nat.mul_comm (total xs _) L]
    exact Nat.mul_le_mul_left L hU
  · rw [Nat.min_eq_right (by omega : cap ≤ L)]
    exact Nat.mul_le_mul hfloor hC

/-- If the capped average is strictly below the required row count, a
    positive-weight escaping base point has fewer than B active rows. -/
theorem exists_light_escape (xs : List α) (rows : List ρ)
    (w : α → Nat) (esc : α → Bool) (hit : ρ → α → Bool) (cap : ρ → Nat)
    (L B : Nat) (hpos : 0 < L) (hfloor : L ≤ total xs (mask esc w))
    (hcaps : ∀ r ∈ rows, eventMass xs w (hit r) ≤ cap r)
    (hstrict : total rows (fun r => min L (cap r)) < L * B) :
    ∃ x ∈ xs, esc x = true ∧ 0 < w x ∧ activeCount rows hit x < B := by
  classical
  apply Classical.byContradiction
  intro hn
  let U := total xs (mask esc w)
  have hUp : 0 < U := Nat.lt_of_lt_of_le hpos hfloor
  have hlower : B * U ≤ total xs (fun x => mask esc w x * activeCount rows hit x) := by
    change B * total xs (mask esc w) ≤ _
    rw [← total_mul_left]
    apply total_mono
    intro x hx
    cases he : esc x with
    | false => simp [mask, he]
    | true =>
      by_cases hw : 0 < w x
      · have hcnt : B ≤ activeCount rows hit x := by
          apply Nat.le_of_not_gt
          intro hlt
          exact hn ⟨x, hx, he, hw, hlt⟩
        simpa [mask, he, Nat.mul_comm B] using Nat.mul_le_mul_left (w x) hcnt
      · have hz : w x = 0 := by omega
        simp [mask, he, hz]
  have hbound : L * total rows (fun r => eventMass xs (mask esc w) (hit r))
      ≤ U * total rows (fun r => min L (cap r)) := by
    rw [← total_mul_left, ← total_mul_left]
    exact total_mono rows (fun r hr => capped_conditional_mass xs w esc (hit r) L (cap r)
      hfloor (hcaps r hr))
  rw [weighted_incidence_identity] at hlower
  have hd := Nat.le_trans (Nat.mul_le_mul_left L hlower) hbound
  have hs := Nat.mul_lt_mul_of_pos_left hstrict hUp
  have halg : L * (B * U) = U * (L * B) := by
    rw [← Nat.mul_assoc, Nat.mul_comm (L * B)]
  rw [halg] at hd
  exact (Nat.not_lt_of_ge hd) hs

/-- The covering-geometric input remains an explicit hypothesis. A
    light escaping base point yields an uncovered point in that fiber. -/
theorem exists_uncovered (xs : List α) (rows : List ρ)
    (w : α → Nat) (esc : α → Bool) (hit : ρ → α → Bool) (cap : ρ → Nat)
    (L B : Nat) (hpos : 0 < L) (hfloor : L ≤ total xs (mask esc w))
    (hcaps : ∀ r ∈ rows, eventMass xs w (hit r) ≤ cap r)
    (hstrict : total rows (fun r => min L (cap r)) < L * B)
    (Covered : α → β → Prop)
    (hgeom : ∀ x ∈ xs, esc x = true → (∀ y, Covered x y) → B ≤ activeCount rows hit x) :
    ∃ x ∈ xs, esc x = true ∧ 0 < w x ∧ ∃ y, ¬ Covered x y := by
  classical
  obtain ⟨x, hx, he, hw, hlt⟩ := exists_light_escape xs rows w esc hit cap L B
    hpos hfloor hcaps hstrict
  refine ⟨x, hx, he, hw, ?_⟩
  apply Classical.byContradiction
  intro hall
  have hcov : ∀ y, Covered x y := fun y => Classical.byContradiction
    (fun hy => hall ⟨y, hy⟩)
  exact (Nat.not_lt_of_ge (hgeom x hx he hcov)) hlt

-- On this finite model, total mass is eight and escape mass is four.
-- The first row has whole-space mass eight; capping it at four is essential.
-- The raw bound 8+1 is not strictly below 4*2, whereas 4+1 is.
private def toyWeight (x : Nat) := if x = 0 then 1 else if x = 1 then 3 else 4
private def toyEsc (x : Nat) : Bool := x < 2
private def toyHit (r : Bool) (x : Nat) : Bool := !r || x == 0
private def toyCap (r : Bool) := if r then 1 else 8

example : ∃ x ∈ [0, 1, 2], toyEsc x = true ∧ 0 < toyWeight x ∧
    ∃ y : Bool, ¬ (toyHit y x = true) := by
  apply exists_uncovered [0, 1, 2] [false, true] toyWeight toyEsc toyHit toyCap 4 2
  · decide
  · decide
  · intro r _
    cases r <;> decide
  · decide
  · intro x _ _ hcov
    have hx : x = 0 := by simpa [toyHit] using hcov true
    subst x
    decide

-- Equality is not sufficient: one point and one universally active row.
example : total [()] (fun _ => min 1 1) = 1 * 1 ∧
    ¬ ∃ x ∈ [()], activeCount [()] (fun _ _ : Unit => true) x < 1 := by
  decide

#print axioms capped_conditional_mass
#print axioms weighted_incidence_identity
#print axioms exists_light_escape
#print axioms exists_uncovered

end WeightedFiberBridge
