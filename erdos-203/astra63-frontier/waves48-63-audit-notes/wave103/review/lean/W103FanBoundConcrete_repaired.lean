import Std

/-!
# Wave 102 Track 9: Lean 4 Formalization Blueprint for the Fan Bound Certificate Theorem

Matches the toolchain (`leanprover/lean4:v4.19.0`) and zero-Mathlib `import Std`
style of `erdos-203/period-12252240/Period17.lean`.

## Main results
- `fan_upper_bound_sound`: For any finite witness list `S`, center prime list `C`,
  fan prime list `fans`, and decidable covering predicate `cover`, if for every
  assignment `r : Nat → Nat` the center coverage plus the sum of per-prime maximum
  incremental coverages over `U = S \ cover(C, r)` is strictly less than `S.length`,
  then no assignment `r` with `∀ p ∈ fans, r p < p` covers all of `S`.
- `fan_upper_bound_sound_pool`: Equivalent statement for a prime pool `P` and center
  subset `C` with `fans = P.filter (fun p => !C.contains p)` (representing `P \ C`).
- `erdos203_no_covering_m`: Specialization to the Erdős 203 covering predicate
  `p ∣ 2^a * 3^b * m + 1`, concluding `∃ x ∈ S, ∀ p ∈ P, ¬ (p ∣ 2^x.1 * 3^x.2 * m + 1)`.
-/

namespace W102FanBound

/-- Predicate saying `x = (a, b)` is covered by some prime in `C` under assignment `r`. -/
def isCoveredBy (cover : Nat → Nat → Nat × Nat → Bool)
    (C : List Nat) (r : Nat → Nat) (x : Nat × Nat) : Bool :=
  C.any (fun p => cover p (r p) x)

/-- Witnesses in `S` covered by the center primes `C` under `r`. -/
def centerCovered (cover : Nat → Nat → Nat × Nat → Bool)
    (S : List (Nat × Nat)) (C : List Nat) (r : Nat → Nat) : List (Nat × Nat) :=
  S.filter (isCoveredBy cover C r)

/-- Witnesses in `S` left uncovered by the center primes `C` under `r`. -/
def uncovered (cover : Nat → Nat → Nat × Nat → Bool)
    (S : List (Nat × Nat)) (C : List Nat) (r : Nat → Nat) : List (Nat × Nat) :=
  S.filter (fun x => !isCoveredBy cover C r x)

/-- Number of witnesses in `U` covered by prime `p` with residue `rp`. -/
def fanContribution (cover : Nat → Nat → Nat × Nat → Bool)
    (U : List (Nat × Nat)) (p rp : Nat) : Nat :=
  (U.filter (fun x => cover p rp x)).length

/-- Maximum over all residues `0 ≤ rp < p` of witnesses in `U` covered by prime `p`. -/
def fanMax (cover : Nat → Nat → Nat × Nat → Bool)
    (U : List (Nat × Nat)) (p : Nat) : Nat :=
  (List.range p).foldl (fun acc rp => Nat.max acc (fanContribution cover U p rp)) 0

/-- Fan upper bound for a given center assignment `r`:
    `|(⋃ p ∈ C, cover(p, r p)) ∩ S| + ∑ p ∈ fans, max_{rp < p} |(cover(p, rp) \ U_C) ∩ S|`. -/
def fanUpperBound (cover : Nat → Nat → Nat × Nat → Bool)
    (S : List (Nat × Nat)) (C fans : List Nat) (r : Nat → Nat) : Nat :=
  (centerCovered cover S C r).length +
    (fans.map (fanMax cover (uncovered cover S C r))).sum

/-! ### Elementary list lemmas (pure Lean 4 core) -/

theorem filter_length_add_not {α : Type} (xs : List α) (q : α → Bool) :
    (xs.filter q).length + (xs.filter (fun x => !q x)).length = xs.length := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    cases h : q x <;> simp [List.filter, h] <;> omega

theorem filter_length_mono {α : Type} (xs : List α) (q₁ q₂ : α → Bool) :
    ((xs.filter q₁).filter q₂).length ≤ (xs.filter q₂).length := by
  exact (List.filter_sublist (p := q₁) (l := xs) |>.filter q₂).length_le

theorem foldl_max_ge_init (f : Nat → Nat) (ls : List Nat) (init : Nat) :
    init ≤ ls.foldl (fun acc k => Nat.max acc (f k)) init := by
  induction ls generalizing init with
  | nil => exact Nat.le_refl init
  | cons k ks ih =>
    exact Nat.le_trans (Nat.le_max_left init (f k)) (ih (Nat.max init (f k)))

theorem foldl_max_ge_mem (f : Nat → Nat) (ls : List Nat) (init k : Nat)
    (hk : k ∈ ls) :
    f k ≤ ls.foldl (fun acc j => Nat.max acc (f j)) init := by
  induction ls generalizing init with
  | nil => cases hk
  | cons a as ih =>
    simp only [List.mem_cons] at hk
    cases hk with
    | inl h =>
      subst h
      exact Nat.le_trans (Nat.le_max_right init (f k))
        (foldl_max_ge_init f as (Nat.max init (f k)))
    | inr h =>
      exact ih (Nat.max init (f a)) h

theorem fanContribution_le_fanMax (cover : Nat → Nat → Nat × Nat → Bool)
    (U : List (Nat × Nat)) (p rp : Nat) (hr : rp < p) :
    fanContribution cover U p rp ≤ fanMax cover U p := by
  unfold fanMax
  exact foldl_max_ge_mem (fun k => fanContribution cover U p k)
    (List.range p) 0 rp (List.mem_range.mpr hr)

theorem list_sum_le_of_forall {α : Type} (ls : List α) (f g : α → Nat)
    (h : ∀ x ∈ ls, f x ≤ g x) :
    (ls.map f).sum ≤ (ls.map g).sum := by
  induction ls with
  | nil => exact Nat.le_refl 0
  | cons x xs ih =>
    simp only [List.map_cons, List.sum_cons]
    have hx := h x List.mem_cons_self
    have hxs := ih (fun y hy => h y (List.mem_cons_of_mem x hy))
    omega

/-- Union bound: if every `x ∈ U` is covered by some prime in `fans`, then
    `U.length ≤ ∑ p ∈ fans, fanContribution cover U p (r p)`. -/
theorem union_bound_on_list (cover : Nat → Nat → Nat × Nat → Bool)
    (U : List (Nat × Nat)) (fans : List Nat) (r : Nat → Nat)
    (hcov : ∀ x ∈ U, ∃ p ∈ fans, cover p (r p) x = true) :
    U.length ≤ (fans.map (fun p => fanContribution cover U p (r p))).sum := by
  induction fans generalizing U with
  | nil =>
    cases U with
    | nil => exact Nat.le_refl 0
    | cons x xs =>
      have ⟨p, hp, _⟩ := hcov x List.mem_cons_self
      cases hp
  | cons p ps ih =>
    simp only [List.map_cons, List.sum_cons]
    let q : Nat × Nat → Bool := fun x => cover p (r p) x
    let U' := U.filter (fun x => !q x)
    have hsplit : (U.filter q).length + U'.length = U.length :=
      filter_length_add_not U q
    have hcov' : ∀ x ∈ U', ∃ q' ∈ ps, cover q' (r q') x = true := by
      intro x hx
      have hx' := List.mem_filter.mp hx
      have hnotp : cover p (r p) x = false := by
        cases hc : cover p (r p) x with
        | false => rfl
        | true => simp [q, hc] at hx'
      have ⟨q', hq'mem, hq'cov⟩ := hcov x hx'.1
      simp only [List.mem_cons] at hq'mem
      cases hq'mem with
      | inl heq =>
        subst heq
        rw [hnotp] at hq'cov
        cases hq'cov
      | inr hps => exact ⟨q', hps, hq'cov⟩
    have hih : U'.length ≤ (ps.map (fun q' => fanContribution cover U' q' (r q'))).sum :=
      ih U' hcov'
    have hmono :
        (ps.map (fun q' => fanContribution cover U' q' (r q'))).sum ≤
        (ps.map (fun q' => fanContribution cover U q' (r q'))).sum :=
      list_sum_le_of_forall ps _ _ (fun q' _ =>
        filter_length_mono U (fun x => !q x) (fun x => cover q' (r q') x))
    change U.length ≤ (U.filter q).length +
      (ps.map (fun q' => fanContribution cover U q' (r q'))).sum
    omega

/-! ### Main Theorem: Fan Upper-Bound Soundness -/

/-- If `fanUpperBound cover S C fans r < S.length` for every residue assignment `r`,
    then no assignment `r` (with `r p < p` for `p ∈ fans`) covers every witness in `S`. -/
theorem fan_upper_bound_sound (cover : Nat → Nat → Nat × Nat → Bool)
    (S : List (Nat × Nat)) (C fans : List Nat)
    (hBound : ∀ r : Nat → Nat, fanUpperBound cover S C fans r < S.length)
    (r : Nat → Nat) (hr : ∀ p ∈ fans, r p < p) :
    ∃ x ∈ S, ∀ p ∈ C ++ fans, cover p (r p) x = false := by
  apply Classical.byContradiction
  intro hno
  have hall : ∀ x ∈ S, ∃ p ∈ C ++ fans, cover p (r p) x = true := by
    intro x hx
    exact Classical.byContradiction fun hnone => by
      apply hno
      refine ⟨x, hx, fun p hp => ?_⟩
      cases hc : cover p (r p) x with
      | false => rfl
      | true => exact False.elim (hnone ⟨p, hp, hc⟩)
  let U := uncovered cover S C r
  have hsplit : (centerCovered cover S C r).length + U.length = S.length :=
    filter_length_add_not S (isCoveredBy cover C r)
  have hUcov : ∀ x ∈ U, ∃ p ∈ fans, cover p (r p) x = true := by
    intro x hx
    have hx' := List.mem_filter.mp hx
    have hnotC : isCoveredBy cover C r x = false := by
      cases hc : isCoveredBy cover C r x with
      | false => rfl
      | true => simp [hc] at hx'
    have ⟨p, hp, hpcov⟩ := hall x hx'.1
    simp only [List.mem_append] at hp
    cases hp with
    | inl hC =>
      have : isCoveredBy cover C r x = true :=
        List.any_eq_true.mpr ⟨p, hC, hpcov⟩
      rw [hnotC] at this
      cases this
    | inr hF => exact ⟨p, hF, hpcov⟩
  have hUle1 : U.length ≤ (fans.map (fun p => fanContribution cover U p (r p))).sum :=
    union_bound_on_list cover U fans r hUcov
  have hUle2 :
      (fans.map (fun p => fanContribution cover U p (r p))).sum ≤
      (fans.map (fanMax cover U)).sum :=
    list_sum_le_of_forall fans _ _ (fun p hp =>
      fanContribution_le_fanMax cover U p (r p) (hr p hp))
  have hlt := hBound r
  unfold fanUpperBound at hlt
  change (centerCovered cover S C r).length + (fans.map (fanMax cover U)).sum < S.length at hlt
  omega

/-- Prime-pool formulation matching `C ⊆ P` and `fans = P \ C`. -/
theorem fan_upper_bound_sound_pool (cover : Nat → Nat → Nat × Nat → Bool)
    (S : List (Nat × Nat)) (P C : List Nat)
    (hBound : ∀ r : Nat → Nat,
      fanUpperBound cover S C (P.filter (fun p => !C.contains p)) r < S.length)
    (r : Nat → Nat) (hr : ∀ p ∈ P, r p < p) :
    ∃ x ∈ S, ∀ p ∈ P, cover p (r p) x = false := by
  let fans := P.filter (fun p => !C.contains p)
  have hrf : ∀ p ∈ fans, r p < p := fun p hp => hr p (List.mem_filter.mp hp).1
  have ⟨x, hxS, hxc⟩ := fan_upper_bound_sound cover S C fans hBound r hrf
  refine ⟨x, hxS, fun p hpP => ?_⟩
  cases hmem : C.contains p with
  | true =>
    exact hxc p (List.mem_append_left fans (List.contains_iff_mem.mp hmem))
  | false =>
    have hpF : p ∈ fans := List.mem_filter.mpr ⟨hpP, by rw [hmem]; rfl⟩
    exact hxc p (List.mem_append_right C hpF)

/-! ### Erdős 203 Specialization -/

/-- Concrete Erdős 203 covering predicate: `p ∣ 2^a * 3^b * rp + 1`. -/
def erdos203Cover (p rp : Nat) (x : Nat × Nat) : Bool :=
  (2 ^ x.1 * 3 ^ x.2 * rp + 1) % p == 0

theorem dvd_iff_erdos203Cover (p m a b : Nat) :
    p ∣ 2 ^ a * 3 ^ b * m + 1 ↔ erdos203Cover p (m % p) (a, b) = true := by
  unfold erdos203Cover
  have hmod : (2 ^ a * 3 ^ b * m + 1) % p = (2 ^ a * 3 ^ b * (m % p) + 1) % p := by
    rw [Nat.add_mod, Nat.mul_mod, Nat.add_mod (2 ^ a * 3 ^ b * (m % p)) 1 p,
        Nat.mul_mod (2 ^ a * 3 ^ b) (m % p) p, Nat.mod_mod]
  rw [Nat.dvd_iff_mod_eq_zero, hmod]
  simp [beq_iff_eq]

/-- Main Erdős 203 application: if the fan upper bound is strictly below `S.length`
    for every center assignment `r`, then NO integer `m : Nat` has `S` completely
    covered by the prime pool `P`. -/
theorem erdos203_no_covering_m (S : List (Nat × Nat)) (P C : List Nat)
    (hpos : ∀ p ∈ P, 0 < p)
    (hBound : ∀ r : Nat → Nat,
      fanUpperBound erdos203Cover S C (P.filter (fun p => !C.contains p)) r < S.length)
    (m : Nat) :
    ∃ x ∈ S, ∀ p ∈ P, ¬ (p ∣ 2 ^ x.1 * 3 ^ x.2 * m + 1) := by
  have hr : ∀ p ∈ P, m % p < p := fun p hp => Nat.mod_lt m (hpos p hp)
  have ⟨x, hxS, hxc⟩ :=
    fan_upper_bound_sound_pool erdos203Cover S P C hBound (fun p => m % p) hr
  refine ⟨x, hxS, fun p hpP hdvd => ?_⟩
  have htrue : erdos203Cover p (m % p) x = true :=
    (dvd_iff_erdos203Cover p m x.1 x.2).mp hdvd
  have hfalse : erdos203Cover p (m % p) x = false := hxc p hpP
  rw [hfalse] at htrue
  cases htrue

/-! ### Reference Mathlib `Finset` Statement Blueprint (not imported here)

When Mathlib is available in a lakefile, the same theorem can be stated directly as:
```lean
theorem fan_upper_bound_sound_finset
    (S : Finset (Nat × Nat)) (P C : Finset Nat) (hCP : C ⊆ P)
    (cover : Nat → Nat → Finset (Nat × Nat))
    (hBound : ∀ rC : C → Nat,
      let U := C.attach.biUnion (fun p => cover p.1 (rC p))
      (U ∩ S).card +
        ∑ p ∈ P \ C, (Finset.range p).sup (fun r => ((cover p r \ U) ∩ S).card) < S.card)
    (r : P → Nat) (hr : ∀ p : P, r p < p.1) :
    ∃ x ∈ S, ∀ p : P, x ∉ cover p.1 (r p)
```
-/

end W102FanBound

/-!
# Wave 103 Track 8: Concrete Verified Certificate Instantiations

Extends the repaired Wave 102 base (`W102FanBound_repaired.lean`, unchanged above)
with:
1. A bridge theorem `erdos203_no_covering_direct` reducing the unbounded center
   quantifier `∀ r : Nat → Nat` in `erdos203_no_covering_m` to the finite direct
   union bound `B_direct erdos203Cover S P < S.length` when `C = []`.
2. Concrete kernel-decidable (`by decide`, zero `native_decide`, zero `sorry`,
   zero custom `axiom`, zero Mathlib) instantiations on `grid4x4` (`n = 16`):
   - `erdos203_no_covering_L12`: `L = 12`, `P12 = [5, 7, 13]`, `B_direct = 9 < 16`
   - `erdos203_no_covering_L60`: `L = 60`, `P60 = [5, 7, 11, 13, 31, 41, 61]`, `B_direct = 14 < 16`
   - `erdos203_no_covering_L60_exact`: `L = 60`, `P60_exact = [5, 7, 11, 13, 31, 61]`, `B_direct = 13 < 16`
     (all primes in `P60_exact` satisfy `ord_p(2) ∣ 60` and `ord_p(3) ∣ 60`; note
      `ord_41(3) = 8` does not divide `60`, though `erdos203_no_covering_L60` still
      holds for `P60` as a finite modulus set).
-/

namespace W103FanBoundConcrete

set_option maxRecDepth 10000

open W102FanBound

/-! ### Empty-center (direct union-bound) bridge -/

theorem filter_const_true {α : Type} (xs : List α) :
    xs.filter (fun _ => true) = xs := by
  induction xs with
  | nil => rfl
  | cons x xs ih => exact congrArg (List.cons x) ih

theorem filter_const_false {α : Type} (xs : List α) :
    xs.filter (fun _ => false) = [] := by
  induction xs with
  | nil => rfl
  | cons x xs ih => exact ih

theorem centerCovered_nil (cover : Nat → Nat → Nat × Nat → Bool)
    (S : List (Nat × Nat)) (r : Nat → Nat) :
    centerCovered cover S [] r = [] := by
  unfold centerCovered
  have h : isCoveredBy cover [] r = (fun _ => false) := by
    funext x; rfl
  rw [h]
  exact filter_const_false S

theorem uncovered_nil (cover : Nat → Nat → Nat × Nat → Bool)
    (S : List (Nat × Nat)) (r : Nat → Nat) :
    uncovered cover S [] r = S := by
  unfold uncovered
  have h : (fun x => !isCoveredBy cover [] r x) = (fun _ => true) := by
    funext x; rfl
  rw [h]
  exact filter_const_true S

/-- Direct (empty-center) fan upper bound: `∑ p ∈ P, max_{rp < p} |cover(p, rp) ∩ S|`. -/
def B_direct (cover : Nat → Nat → Nat × Nat → Bool)
    (S : List (Nat × Nat)) (P : List Nat) : Nat :=
  (P.map (fanMax cover S)).sum

theorem fanUpperBound_nil (cover : Nat → Nat → Nat × Nat → Bool)
    (S : List (Nat × Nat)) (P : List Nat) (r : Nat → Nat) :
    fanUpperBound cover S [] (P.filter (fun p => !([] : List Nat).contains p)) r =
      B_direct cover S P := by
  unfold fanUpperBound B_direct
  rw [centerCovered_nil, uncovered_nil]
  have hfilt : P.filter (fun p => !([] : List Nat).contains p) = P := by
    have h : (fun p : Nat => !([] : List Nat).contains p) = (fun _ => true) := by
      funext p; rfl
    rw [h]
    exact filter_const_true P
  rw [hfilt]
  exact Nat.zero_add _

/-- Direct union-bound specialization of `erdos203_no_covering_m` (no unbounded `r` hypothesis). -/
theorem erdos203_no_covering_direct (S : List (Nat × Nat)) (P : List Nat)
    (hpos : ∀ p ∈ P, 0 < p)
    (hDirect : B_direct erdos203Cover S P < S.length)
    (m : Nat) :
    ∃ x ∈ S, ∀ p ∈ P, ¬ (p ∣ 2 ^ x.1 * 3 ^ x.2 * m + 1) := by
  apply erdos203_no_covering_m S P [] hpos
  intro r
  rw [fanUpperBound_nil]
  exact hDirect

/-! ### Concrete finite grid and prime pools -/

/-- Concrete 4×4 witness grid `[0, 3] × [0, 3]` with `n = 16` points. -/
def grid4x4 : List (Nat × Nat) :=
  [ (0, 0), (0, 1), (0, 2), (0, 3),
    (1, 0), (1, 1), (1, 2), (1, 3),
    (2, 0), (2, 1), (2, 2), (2, 3),
    (3, 0), (3, 1), (3, 2), (3, 3) ]

theorem grid4x4_length : grid4x4.length = 16 := rfl

def P12 : List Nat := [5, 7, 13]
def P60 : List Nat := [5, 7, 11, 13, 31, 41, 61]
def P60_exact : List Nat := [5, 7, 11, 13, 31, 61]

theorem P12_pos : ∀ p ∈ P12, 0 < p := by
  intro p hp; simp [P12] at hp; omega

theorem P60_pos : ∀ p ∈ P60, 0 < p := by
  intro p hp; simp [P60] at hp; omega

theorem P60_exact_pos : ∀ p ∈ P60_exact, 0 < p := by
  intro p hp; simp [P60_exact] at hp; omega

/-! ### Per-prime kernel-decidable `fanMax` certificates on `grid4x4` -/

theorem fanMax_grid4x4_5  : fanMax erdos203Cover grid4x4 5  = 4 := by decide
theorem fanMax_grid4x4_7  : fanMax erdos203Cover grid4x4 7  = 3 := by decide
theorem fanMax_grid4x4_11 : fanMax erdos203Cover grid4x4 11 = 2 := by decide
theorem fanMax_grid4x4_13 : fanMax erdos203Cover grid4x4 13 = 2 := by decide
theorem fanMax_grid4x4_31 : fanMax erdos203Cover grid4x4 31 = 1 := by decide
theorem fanMax_grid4x4_41 : fanMax erdos203Cover grid4x4 41 = 1 := by decide
theorem fanMax_grid4x4_61 : fanMax erdos203Cover grid4x4 61 = 1 := by decide

/-! ### Assembled `B_direct` bounds on `grid4x4` -/

theorem B_direct_L12_grid4x4 : B_direct erdos203Cover grid4x4 P12 = 9 := by
  unfold B_direct P12
  simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
  rw [fanMax_grid4x4_5, fanMax_grid4x4_7, fanMax_grid4x4_13]
  decide

theorem B_direct_L60_grid4x4 : B_direct erdos203Cover grid4x4 P60 = 14 := by
  unfold B_direct P60
  simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
  rw [fanMax_grid4x4_5, fanMax_grid4x4_7, fanMax_grid4x4_11,
      fanMax_grid4x4_13, fanMax_grid4x4_31, fanMax_grid4x4_41,
      fanMax_grid4x4_61]
  decide

theorem B_direct_L60_exact_grid4x4 : B_direct erdos203Cover grid4x4 P60_exact = 13 := by
  unfold B_direct P60_exact
  simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
  rw [fanMax_grid4x4_5, fanMax_grid4x4_7, fanMax_grid4x4_11,
      fanMax_grid4x4_13, fanMax_grid4x4_31, fanMax_grid4x4_61]
  decide

/-! ### Concrete Erdős 203 no-covering theorems -/

/-- Concrete verified instantiation for `L = 12`, `P12 = [5, 7, 13]` on `grid4x4` (`n = 16`):
    `B_direct = 4 + 3 + 2 = 9 < 16` (margin = 7). -/
theorem erdos203_no_covering_L12 (m : Nat) :
    ∃ x ∈ grid4x4, ∀ p ∈ P12, ¬ (p ∣ 2 ^ x.1 * 3 ^ x.2 * m + 1) :=
  erdos203_no_covering_direct grid4x4 P12 P12_pos
    (by rw [B_direct_L12_grid4x4, grid4x4_length]; decide) m

/-- Concrete verified instantiation for `L = 60`, `P60 = [5, 7, 11, 13, 31, 41, 61]`
    on `grid4x4` (`n = 16`): `B_direct = 4 + 3 + 2 + 2 + 1 + 1 + 1 = 14 < 16` (margin = 2).
    Note: `ord_41(2) = 20 ∣ 60`, while `ord_41(3) = 8 ∤ 60`; the theorem remains valid
    for `P60` as a finite modulus set. -/
theorem erdos203_no_covering_L60 (m : Nat) :
    ∃ x ∈ grid4x4, ∀ p ∈ P60, ¬ (p ∣ 2 ^ x.1 * 3 ^ x.2 * m + 1) :=
  erdos203_no_covering_direct grid4x4 P60 P60_pos
    (by rw [B_direct_L60_grid4x4, grid4x4_length]; decide) m

/-- Concrete verified instantiation for the exact `L = 60` sub-pool
    `P60_exact = [5, 7, 11, 13, 31, 61]` (every prime has `ord_p(2) ∣ 60` and `ord_p(3) ∣ 60`)
    on `grid4x4` (`n = 16`): `B_direct = 4 + 3 + 2 + 2 + 1 + 1 = 13 < 16` (margin = 3). -/
theorem erdos203_no_covering_L60_exact (m : Nat) :
    ∃ x ∈ grid4x4, ∀ p ∈ P60_exact, ¬ (p ∣ 2 ^ x.1 * 3 ^ x.2 * m + 1) :=
  erdos203_no_covering_direct grid4x4 P60_exact P60_exact_pos
    (by rw [B_direct_L60_exact_grid4x4, grid4x4_length]; decide) m

end W103FanBoundConcrete
