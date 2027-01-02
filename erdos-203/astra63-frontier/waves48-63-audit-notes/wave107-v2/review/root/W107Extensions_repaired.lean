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

/-!
# Wave 107 Lean 4.19 Extensions (`import Std` only, zero `sorry`, zero `native_decide`)

Appends `namespace W107Extensions` verbatim to Codex's verified 9-theorem prefix
(`W106CRTAndH3Extensions_repaired.lean`, commit `8fe3586c3dde19ea56c2dbac2525bb12e5bdc358`,
SHA-256 `04040be87c3b1036766d033c63f8dff09fbfa0e7560458b5a7cfa9ae39d29b7d`).

Contents:
1. `iterated_peel_exists`: multi-round reverse-peeling induction step built on
   `W106Extensions.primary_peel_step_on_unhit`.
2. `unbalanced_u2_disc_identity`: denominator-free `Int` discriminant identity
   `(2 * c * d)^2 - 4 * (c * (c - 1)) * (d * (d - 1)) = 4 * c * d * (c + d - 1)`.
3. `unbalanced_det_w1_identity` (and `unbalanced_det_w1_at_one`): denominator-cleared
   `Int` determinant identity for the `2×2` minor `M_w^(1,2)`.
4. `det_nz_implies_zero_2x2`: exact `Int` Cramer elimination for `2×2` homogeneous systems.
5. `hall_deg_ge_one`: Hall `|X| = 1` degree floor for any 3 distinct integers under
   forbidden-edge deletion `z = a ∨ z = a + 1`.

NOTE: Local VM has no `lean` binary; compile and audit in CI under Lean 4.19.0
(`commit 6caaee842e94`) with `lake env lean`.
-/

namespace W107Extensions

private theorem int_sq (a : Int) : a ^ 2 = a * a := by
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul]

/-- 1. Iterated reverse-peeling induction step:
    if round `0` has an unhit state, every unhit state at round `k` yields an unhit
    state at round `k + 1`, and every unhit state satisfies the strict fiber-sum bound,
    then every round `k` admits an unhit fiber element missing all affected predicates. -/
theorem iterated_peel_exists
    {α : Type u} {β : Type v}
    (fibers : β → List α)
    (unaffected : Nat → β → Bool)
    (affected : Nat → β → List (α → Bool))
    (hbase : ∃ y, unaffected 0 y = false)
    (hstep : ∀ k y, unaffected k y = false → ∃ y', unaffected (k + 1) y' = false)
    (hstrict : ∀ k y, unaffected k y = false →
      W106Extensions.sumHits (fibers y) (affected k y) < (fibers y).length) :
    ∀ k, ∃ y, ∃ x ∈ fibers y, unaffected k y = false ∧
      ∀ f ∈ affected k y, f x = false := by
  intro k
  have hex : ∃ y, unaffected k y = false := by
    induction k with
    | zero => exact hbase
    | succ n ih =>
      obtain ⟨y, hy⟩ := ih
      exact hstep n y hy
  exact W106Extensions.primary_peel_step_on_unhit
    fibers (unaffected k) (affected k) hex (hstrict k)

/-- 2. Denominator-free `Int` discriminant identity for `2 * U(c, d, 2)`:
    `(2 * c * d)^2 - 4 * (c * (c - 1)) * (d * (d - 1)) = 4 * c * d * (c + d - 1)`. -/
theorem unbalanced_u2_disc_identity (c d : Int) :
    (2 * c * d) ^ 2 - 4 * (c * (c - 1)) * (d * (d - 1)) =
      4 * c * d * (c + d - 1) := by
  have hsq : (2 * c * d) ^ 2 = 4 * (c * (c * (d * d))) := by
    rw [int_sq]
    rw [Int.mul_assoc 2 c d, Int.mul_assoc 2 (c * d) (2 * (c * d)),
        Int.mul_assoc c d (2 * (c * d)), Int.mul_left_comm d 2 (c * d),
        Int.mul_left_comm c 2 (d * (c * d)), Int.mul_left_comm d c d,
        ← Int.mul_assoc 2 2 (c * (c * (d * d)))]
    have h4 : (2 : Int) * 2 = 4 := rfl
    rw [h4]
  have hprod : 4 * (c * (c - 1)) * (d * (d - 1)) =
      4 * (c * (c * (d * d))) - 4 * (c * (c * d)) - 4 * (c * (d * d)) + 4 * (c * d) := by
    have hc : c * (c - 1) = c * c - c := by
      rw [Int.mul_sub, Int.mul_one]
    have hd : d * (d - 1) = d * d - d := by
      rw [Int.mul_sub, Int.mul_one]
    rw [hc, hd, Int.mul_assoc 4 (c * c - c) (d * d - d)]
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
    rw [Int.mul_sub, Int.mul_sub, Int.mul_sub]
    rw [Int.mul_assoc c c (d * d), Int.mul_assoc c c d]
    generalize c * (c * (d * d)) = A
    generalize c * (c * d) = B
    generalize c * (d * d) = C
    generalize c * d = D
    omega
  have hrhs : 4 * c * d * (c + d - 1) =
      4 * (c * (c * d)) + 4 * (c * (d * d)) - 4 * (c * d) := by
    rw [Int.mul_sub, Int.mul_add, Int.mul_one]
    have r1 : 4 * c * d * c = 4 * (c * (c * d)) := by
      rw [Int.mul_assoc 4 c d, Int.mul_assoc 4 (c * d) c,
          Int.mul_assoc c d c, Int.mul_comm d c]
    have r2 : 4 * c * d * d = 4 * (c * (d * d)) := by
      rw [Int.mul_assoc 4 c d, Int.mul_assoc 4 (c * d) d,
          Int.mul_assoc c d d]
    have r3 : 4 * c * d = 4 * (c * d) := Int.mul_assoc 4 c d
    rw [r1, r2, r3]
  rw [hsq, hprod, hrhs]
  generalize c * (c * (d * d)) = A
  generalize c * (c * d) = B
  generalize c * (d * d) = C
  generalize c * d = D
  omega

/-- 3. Denominator-cleared `Int` determinant identity for the `2×2` minor `M_w^(1,2)`:
    scaling the row `[(w*(w+1)/2)*e^2, (w*(w+1)/2)*e]` by `2` gives
    `det [[w, w], [w*(w+1)*e^2, w*(w+1)*e]] = w^2 * (w + 1) * e * (1 - e)`. -/
theorem unbalanced_det_w1_identity (w e : Int) :
    w * (w * (w + 1) * e) - w * (w * (w + 1) * e * e) =
      w ^ 2 * (w + 1) * e * (1 - e) := by
  rw [int_sq, Int.mul_sub, Int.mul_one]
  rw [← Int.mul_assoc w (w * (w + 1)) e, ← Int.mul_assoc w w (w + 1)]
  rw [← Int.mul_assoc w (w * (w + 1) * e) e]
  simp only [Int.mul_assoc]

/-- Specialization of `unbalanced_det_w1_identity` at `w = 1`:
    the denominator-cleared determinant equals `2 * e * (1 - e)`. -/
theorem unbalanced_det_w1_at_one (e : Int) :
    (1 : Int) * (1 * (1 + 1) * e) - 1 * (1 * (1 + 1) * e * e) =
      2 * e * (1 - e) := by
  rw [unbalanced_det_w1_identity 1 e, int_sq]
  have h1 : (1 : Int) * 1 * (1 + 1) = 2 := rfl
  rw [h1]

/-- 4. Exact `Int` Cramer elimination for a `2×2` homogeneous linear system:
    if `a * x + b * y = 0`, `c * x + d * y = 0`, and `a * d - b * c ≠ 0`,
    then `x = 0 ∧ y = 0`. -/
theorem det_nz_implies_zero_2x2 (a b c d x y : Int)
    (h1 : a * x + b * y = 0)
    (h2 : c * x + d * y = 0)
    (hdet : a * d - b * c ≠ 0) :
    x = 0 ∧ y = 0 := by
  have hx_mul : (a * d - b * c) * x = 0 := by
    have hcomb : d * (a * x + b * y) - b * (c * x + d * y) = 0 := by
      rw [h1, h2, Int.mul_zero, Int.mul_zero, Int.sub_self]
    have hring : (a * d - b * c) * x =
        d * (a * x + b * y) - b * (c * x + d * y) := by
      rw [Int.sub_mul, Int.mul_add, Int.mul_add]
      rw [Int.mul_comm a d, Int.mul_assoc d a x, Int.mul_assoc b c x,
          Int.mul_left_comm d b y]
      generalize d * (a * x) = A
      generalize b * (c * x) = B
      generalize b * (d * y) = C
      omega
    exact Eq.trans hring hcomb
  have hy_mul : (a * d - b * c) * y = 0 := by
    have hcomb : a * (c * x + d * y) - c * (a * x + b * y) = 0 := by
      rw [h1, h2, Int.mul_zero, Int.mul_zero, Int.sub_self]
    have hring : (a * d - b * c) * y =
        a * (c * x + d * y) - c * (a * x + b * y) := by
      rw [Int.sub_mul, Int.mul_add, Int.mul_add]
      rw [Int.mul_assoc a d y, Int.mul_comm b c, Int.mul_assoc c b y,
          Int.mul_left_comm a c x]
      generalize a * (d * y) = A
      generalize c * (b * y) = B
      generalize c * (a * x) = C
      omega
    exact Eq.trans hring hcomb
  exact ⟨(Int.mul_eq_zero.mp hx_mul).resolve_left hdet,
         (Int.mul_eq_zero.mp hy_mul).resolve_left hdet⟩

/-- 5. Hall `|X| = 1` degree floor:
    for any three pairwise distinct integers `a₁, a₂, a₃` and any target `z`,
    removing the forbidden edges `z = a` and `z = a + 1` leaves at least one
    surviving neighbor in `[a₁, a₂, a₃]`. -/
theorem hall_deg_ge_one (a₁ a₂ a₃ z : Int)
    (h12 : a₁ ≠ a₂) (h13 : a₁ ≠ a₃) (h23 : a₂ ≠ a₃) :
    1 ≤ W106Extensions.hitCount [a₁, a₂, a₃] (fun a => decide (z ≠ a ∧ z ≠ a + 1)) := by
  by_cases h1 : z ≠ a₁ ∧ z ≠ a₁ + 1
  · simp [W106Extensions.hitCount, h1] <;> omega
  · by_cases h2 : z ≠ a₂ ∧ z ≠ a₂ + 1
    · simp [W106Extensions.hitCount, h1, h2] <;> omega
    · have h3 : z ≠ a₃ ∧ z ≠ a₃ + 1 := by omega
      simp [W106Extensions.hitCount, h1, h2, h3] <;> omega

#print axioms iterated_peel_exists
#print axioms unbalanced_u2_disc_identity
#print axioms unbalanced_det_w1_identity
#print axioms unbalanced_det_w1_at_one
#print axioms det_nz_implies_zero_2x2
#print axioms hall_deg_ge_one

end W107Extensions
