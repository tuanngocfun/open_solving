import Std
namespace CRTPrimaryPeel

def hitCount (xs : List α) (f : α → Bool) : Nat :=
  (xs.filter f).length

theorem count_or_le (xs : List α) (f g : α → Bool) :
    hitCount xs (fun x => f x || g x) ≤ hitCount xs f + hitCount xs g := by
  induction xs with
  | nil => simp [hitCount]
  | cons a as ih =>
    cases hf : f a <;> cases hg : g a <;>
      simp [hitCount, hf, hg] at ih ⊢ <;> omega

def anyHit {α : Type u} (fs : List (α → Bool)) (x : α) : Bool :=
  fs.any fun f => f x

def sumHits (xs : List α) (fs : List (α → Bool)) : Nat :=
  (fs.map (hitCount xs)).sum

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
    (h : sumHits xs fs < xs.length) :
    ∃ x ∈ xs, anyHit fs x = false :=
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

/-- All points have finite fibers of primary-coordinate choices. A point
    already avoiding unaffected predicates has an extension avoiding affected
    events when their integer fiber hit-count sum is strictly smaller than
    that fiber's size. This abstracts CRT-primary peeling; it does not
    formalize the number-theoretic mapping or its density formula. -/
theorem primary_peel_step
    (fibers : β → List α)
    (unaffected : β → Bool)
    (affected : β → List (α → Bool))
    (hbase : ∃ y, unaffected y = false)
    (hstrict : ∀ y, sumHits (fibers y) (affected y) < (fibers y).length) :
    ∃ y, ∃ x ∈ fibers y, unaffected y = false ∧
      ∀ f ∈ affected y, f x = false := by
  obtain ⟨y, hy⟩ := hbase
  obtain ⟨x, hx, hmiss⟩ := strict_sum_avoids (fibers y) (affected y) (hstrict y)
  exact ⟨y, x, hx, hy, no_hit_of_any_false hmiss⟩

end CRTPrimaryPeel
-- Council witness test: actual concrete finite avoidance.
namespace CRTPrimaryPeel
def testPredicates : List (Nat → Bool) :=
  [fun n => n == 0, fun n => n == 1]
example : ∃ x ∈ [0,1,2], anyHit testPredicates x = false := by
  apply strict_sum_avoids
  decide
example : ∃ y : Bool, ∃ x ∈ ([0,1,2] : List Nat),
    y = false ∧ ∀ f ∈ testPredicates, f x = false := by
  apply primary_peel_step (fun _ : Bool => [0,1,2]) id (fun _ => testPredicates)
  · exact ⟨false, rfl⟩
  · intro y
    decide
#print axioms CRTPrimaryPeel.primary_peel_step
end CRTPrimaryPeel
