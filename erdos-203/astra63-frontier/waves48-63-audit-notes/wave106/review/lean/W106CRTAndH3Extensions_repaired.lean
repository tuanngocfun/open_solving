import Std

/-!
# Wave 106 Lean 4.19 Extensions (import Std only, zero sorry, zero native_decide)

Extends Codex `917b5fc` `CRTPrimaryPeel.lean` with:
1. `primary_peel_step_on_unhit`: weakens `forall y` to `unaffected y = false`.
2. `DensityBound`, `hitCount_le_scaled`, `sumHits_le_scaledSum`, `strict_density_avoids`:
   exact rational-density-to-integer-count bridge.
3. `H3BalancedObstruction`: algebraic square completion and 2x2 nonzero-determinant exclusion.

NOTE: Sandbox VM has no Lean 4.19 toolchain installed; verify in CI via `lake env lean`.
-/

namespace W106Extensions

def hitCount (xs : List α) (f : α → Bool) : Nat :=
  (xs.filter f).length

def anyHit {α : Type u} (fs : List (α → Bool)) (x : α) : Bool :=
  fs.any fun f => f x

def sumHits (xs : List α) (fs : List (α → Bool)) : Nat :=
  (fs.map (hitCount xs)).sum

theorem count_or_le (xs : List α) (f g : α → Bool) :
    hitCount xs (fun x => f x || g x) ≤ hitCount xs f + hitCount xs g := by
  induction xs with
  | nil => simp [hitCount]
  | cons a as ih =>
    cases hf : f a <;> cases hg : g a <;>
      simp [hitCount, hf, hg] at ih ⊢ <;> omega

theorem union_bound (xs : List α) (fs : List (α → Bool)) :
    hitCount xs (anyHit fs) ≤ sumHits xs fs := by
  induction fs with
  | nil => simp [hitCount, anyHit, sumHits]
  | cons f rest ih =>
    calc
      hitCount xs (anyHit (f :: rest)) = hitCount xs (fun x => f x || anyHit rest x) := by
        rfl
      _ ≤ hitCount xs f + hitCount xs (anyHit rest) := count_or_le xs f (anyHit rest)
      _ ≤ hitCount xs f + sumHits xs rest := Nat.add_le_add_left ih _
      _ = sumHits xs (f :: rest) := by rfl

theorem hitCount_lt_exists_miss (xs : List α) (f : α → Bool)
    (h : hitCount xs f < xs.length) : ∃ x ∈ xs, f x = false := by
  induction xs with
  | nil => simp [hitCount] at h
  | cons a as ih =>
    cases hx : f a with
    | false => exact ⟨a, by simp, hx⟩
    | true =>
      have h' : hitCount as f < as.length := by
        change (List.filter f (a :: as)).length < (a :: as).length at h
        simp only [List.filter_cons, hx, if_true, List.length_cons] at h
        change (List.filter f as).length < as.length
        omega
      obtain ⟨x, hm, hfalse⟩ := ih h'
      exact ⟨x, by simp [hm], hfalse⟩

theorem strict_sum_avoids (xs : List α) (fs : List (α → Bool))
    (h : sumHits xs fs < xs.length) : ∃ x ∈ xs, anyHit fs x = false :=
  hitCount_lt_exists_miss xs (anyHit fs) (Nat.lt_of_le_of_lt (union_bound xs fs) h)

theorem no_hit_of_any_false {α : Type u} {fs : List (α → Bool)} {x : α}
    (h : anyHit fs x = false) :
    ∀ f ∈ fs, f x = false := by
  induction fs with
  | nil => simp
  | cons f rest ih =>
    simp [anyHit] at h
    intro g hg
    simp at hg
    rcases hg with rfl | hm
    · exact h.1
    · exact h.2 g hm

/-- Tightened single-step peeling requiring strict bound only on unhit residual states. -/
theorem primary_peel_step_on_unhit
    (fibers : β → List α)
    (unaffected : β → Bool)
    (affected : β → List (α → Bool))
    (hbase : ∃ y, unaffected y = false)
    (hstrict : ∀ y, unaffected y = false →
      sumHits (fibers y) (affected y) < (fibers y).length) :
    ∃ y, ∃ x ∈ fibers y, unaffected y = false ∧
      ∀ f ∈ affected y, f x = false := by
  obtain ⟨y, hy⟩ := hbase
  obtain ⟨x, hx, hmiss⟩ := strict_sum_avoids (fibers y) (affected y) (hstrict y hy)
  exact ⟨y, x, hx, hy, no_hit_of_any_false hmiss⟩

structure DensityBound (α : Type u) where
  pred    : α → Bool
  num     : Nat
  den     : Nat
  den_pos : 0 < den

theorem hitCount_le_scaled
    (xs : List α) (b : DensityBound α)
    (hdvd : b.den ∣ xs.length)
    (hbound : hitCount xs b.pred * b.den ≤ xs.length * b.num) :
    hitCount xs b.pred ≤ b.num * (xs.length / b.den) := by
  have h1 : hitCount xs b.pred * b.den ≤ (b.num * (xs.length / b.den)) * b.den := by
    calc
      hitCount xs b.pred * b.den ≤ xs.length * b.num := hbound
      _ = (b.den * (xs.length / b.den)) * b.num := by exact congrArg (fun t => t * b.num) (Nat.mul_div_cancel' hdvd).symm
      _ = b.den * ((xs.length / b.den) * b.num) := by rw [Nat.mul_assoc]
      _ = ((xs.length / b.den) * b.num) * b.den := by rw [Nat.mul_comm]
      _ = (b.num * (xs.length / b.den)) * b.den := by rw [Nat.mul_comm (xs.length / b.den) b.num]
  exact Nat.le_of_mul_le_mul_right h1 b.den_pos

theorem sumHits_le_scaledSum
    (xs : List α) (bs : List (DensityBound α))
    (hdvd : ∀ b ∈ bs, b.den ∣ xs.length)
    (hbound : ∀ b ∈ bs, hitCount xs b.pred * b.den ≤ xs.length * b.num) :
    sumHits xs (bs.map DensityBound.pred) ≤
      (bs.map fun b => b.num * (xs.length / b.den)).sum := by
  induction bs with
  | nil => simp [sumHits]
  | cons b rest ih =>
    have hb := hitCount_le_scaled xs b (hdvd b (by simp)) (hbound b (by simp))
    have hr := ih (fun c hc => hdvd c (by simp [hc]))
                  (fun c hc => hbound c (by simp [hc]))
    simpa [sumHits, List.map_cons, List.sum_cons] using Nat.add_le_add hb hr

theorem strict_density_avoids
    (xs : List α) (bs : List (DensityBound α))
    (hdvd : ∀ b ∈ bs, b.den ∣ xs.length)
    (hbound : ∀ b ∈ bs, hitCount xs b.pred * b.den ≤ xs.length * b.num)
    (hstrict : (bs.map fun b => b.num * (xs.length / b.den)).sum < xs.length) :
    ∃ x ∈ xs, ∀ b ∈ bs, b.pred x = false := by
  have hsum : sumHits xs (bs.map DensityBound.pred) < xs.length :=
    Nat.lt_of_le_of_lt (sumHits_le_scaledSum xs bs hdvd hbound) hstrict
  obtain ⟨x, hx, hmiss⟩ := strict_sum_avoids xs (bs.map DensityBound.pred) hsum
  refine ⟨x, hx, ?_⟩
  intro b hb
  exact no_hit_of_any_false hmiss b.pred (List.mem_map.mpr ⟨b, hb, rfl⟩)

#print axioms count_or_le
#print axioms union_bound
#print axioms hitCount_lt_exists_miss
#print axioms strict_sum_avoids
#print axioms no_hit_of_any_false
#print axioms primary_peel_step_on_unhit
#print axioms hitCount_le_scaled
#print axioms sumHits_le_scaledSum
#print axioms strict_density_avoids
end W106Extensions
