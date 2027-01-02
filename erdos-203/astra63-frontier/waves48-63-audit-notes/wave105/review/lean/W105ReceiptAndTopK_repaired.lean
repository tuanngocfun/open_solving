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

/-!
# Wave 104 Track 7: Per-Center Top-K Residual Bound Formalization

Appended cleanly to the byte-for-byte repaired Wave 103 base (`W103FanBoundConcrete_repaired.lean`,
SHA-256 `05331689d77e971527b5eabe4788e6d8f0a35a5bb617029e1191c3b5f3599c48`).
Pure Lean `v4.19.0` + `import Std` (zero Mathlib, zero `sorry`, zero custom `axiom`,
zero `native_decide`).

## Main results
- `sumTopK`: Sum of the `k` largest natural numbers in a list (via insertion sort `sortDesc`).
- `sum_sublist_le_sumTopK`: For any sublist `sub` of `ws` with `sub.length ≤ k`,
  `sub.sum ≤ sumTopK k ws`.
- `sum_map_le_sumTopK_of_nodup_subset`: For any duplicate-free list `qs` of elements
  from `pool` (in any order) with `qs.length ≤ k`, `(qs.map w).sum ≤ sumTopK k (pool.map w)`.
- `topk_residual_bound_sound`: Per-center top-K residual soundness combining
  `fan_upper_bound_sound` with `sumTopK`: for every `K`-subset `Q` of distinct external
  primes from `E`, if the per-center top-K residual bound is strictly below `S.length`
  for every residue assignment `r`, then no `r` covers all of `S` using `P ++ Q`.
- `erdos203_no_covering_topk_residual`: Erdős 203 specialization for `p ∣ 2^a * 3^b * m + 1`.
- `erdos203_no_covering_L12_plus_top2`: Concrete kernel-decidable instantiation on
  `grid4x4` with `P12 = [5, 7, 13]` (`B_direct = 9`), `E_small = [11, 31, 41, 61]`,
  `k = 2` (`sumTopK = 3`), total `12 < 16`.
-/

namespace W104TopKResidual

set_option maxRecDepth 10000

open W102FanBound
open W103FanBoundConcrete

/-! ### Descending insertion sort and `sumTopK` -/

/-- Insert `x` into a descending-sorted list of natural numbers. -/
def insertDesc (x : Nat) : List Nat → List Nat
  | [] => [x]
  | y :: ys => if y ≤ x then x :: y :: ys else y :: insertDesc x ys

/-- Insertion sort into descending order. -/
def sortDesc : List Nat → List Nat
  | [] => []
  | x :: xs => insertDesc x (sortDesc xs)

/-- Sum of the `k` largest elements of `ws`. -/
def sumTopK (k : Nat) (ws : List Nat) : Nat :=
  ((sortDesc ws).take k).sum

/-- Predicate asserting a list of natural numbers is sorted in non-increasing order. -/
def SortedDesc : List Nat → Prop
  | [] => True
  | [_] => True
  | a :: b :: rest => b ≤ a ∧ SortedDesc (b :: rest)

theorem sortedDesc_tail (y : Nat) (rest : List Nat) (h : SortedDesc (y :: rest)) :
    SortedDesc rest := by
  cases rest with
  | nil => trivial
  | cons _ _ => exact h.2

theorem sortedDesc_insertDesc (x : Nat) (ys : List Nat) (h : SortedDesc ys) :
    SortedDesc (insertDesc x ys) := by
  induction ys with
  | nil => trivial
  | cons y ys ih =>
    cases ys with
    | nil =>
      if hyx : y ≤ x then
        simp only [insertDesc, hyx, if_true, SortedDesc]
        exact ⟨trivial, trivial⟩
      else
        simp only [insertDesc, hyx, if_false, SortedDesc]
        exact ⟨by omega, trivial⟩
    | cons z zs =>
      have hyz : z ≤ y := h.1
      have htail : SortedDesc (z :: zs) := h.2
      if hyx : y ≤ x then
        simp only [insertDesc, hyx, if_true, SortedDesc]
        exact ⟨trivial, h⟩
      else
        have hins : SortedDesc (insertDesc x (z :: zs)) := ih htail
        simp only [insertDesc, hyx, if_false]
        if hzx : z ≤ x then
          simp only [insertDesc, hzx, if_true, SortedDesc] at hins ⊢
          exact ⟨by omega, trivial, htail⟩
        else
          simp only [insertDesc, hzx, if_false, SortedDesc] at hins ⊢
          exact ⟨hyz, hins⟩

theorem sortedDesc_sortDesc (xs : List Nat) : SortedDesc (sortDesc xs) := by
  induction xs with
  | nil => trivial
  | cons x xs ih => exact sortedDesc_insertDesc x (sortDesc xs) ih

theorem sum_take_le_sum_take_cons_of_sortedDesc (k : Nat) :
    ∀ (y : Nat) (rest : List Nat), SortedDesc (y :: rest) →
      (rest.take k).sum ≤ ((y :: rest).take k).sum := by
  induction k with
  | zero =>
    intro y rest _
    simp
  | succ k' ih =>
    intro y rest hsort
    cases rest with
    | nil => simp
    | cons z zs =>
      simp only [List.take_succ_cons, List.sum_cons]
      have htail : (zs.take k').sum ≤ ((z :: zs).take k').sum := ih z zs hsort.2
      have hyz : z ≤ y := hsort.1
      omega

theorem sum_take_le_sum_take_insertDesc (x : Nat) (ys : List Nat) (hsort : SortedDesc ys) :
    ∀ k : Nat, (ys.take k).sum ≤ ((insertDesc x ys).take k).sum := by
  induction ys with
  | nil =>
    intro k
    cases k <;> simp [insertDesc]
  | cons y rest ih =>
    intro k
    cases k with
    | zero => simp
    | succ k' =>
      if hyx : y ≤ x then
        simp only [insertDesc, hyx, if_true, List.take_succ_cons, List.sum_cons]
        have hcons : (rest.take k').sum ≤ ((y :: rest).take k').sum :=
          sum_take_le_sum_take_cons_of_sortedDesc k' y rest hsort
        omega
      else
        simp only [insertDesc, hyx, if_false, List.take_succ_cons, List.sum_cons]
        have hih : (rest.take k').sum ≤ ((insertDesc x rest).take k').sum :=
          ih (sortedDesc_tail y rest hsort) k'
        omega

theorem add_sum_take_le_sum_take_insertDesc (x : Nat) (ys : List Nat) :
    ∀ k : Nat, x + (ys.take k).sum ≤ ((insertDesc x ys).take (k + 1)).sum := by
  induction ys with
  | nil =>
    intro k
    simp [insertDesc]
  | cons y rest ih =>
    intro k
    if hyx : y ≤ x then
      simp only [insertDesc, hyx, if_true, List.take_succ_cons, List.sum_cons]
      exact Nat.le_refl _
    else
      cases k with
      | zero =>
        simp only [insertDesc, hyx, if_false, List.take_zero, List.take_succ_cons,
          List.sum_nil, List.sum_cons]
        omega
      | succ k' =>
        simp only [insertDesc, hyx, if_false, List.take_succ_cons, List.sum_cons]
        have hih : x + (rest.take k').sum ≤ ((insertDesc x rest).take (k' + 1)).sum := ih k'
        omega

/-- Core top-K bound for sublists: any sublist of `ws` of length `≤ k` has sum `≤ sumTopK k ws`. -/
theorem sum_sublist_le_sumTopK {ws sub : List Nat} (hsub : sub.Sublist ws) :
    ∀ k : Nat, sub.length ≤ k → sub.sum ≤ sumTopK k ws := by
  induction hsub with
  | slnil =>
    intro k _
    simp [sumTopK, sortDesc]
  | cons x _ ih =>
    intro k hlen
    unfold sumTopK sortDesc
    have h1 := ih k hlen
    unfold sumTopK at h1
    exact Nat.le_trans h1 (sum_take_le_sum_take_insertDesc x _ (sortedDesc_sortDesc _) k)
  | @cons₂ l₁ l₂ x _ ih =>
    intro k hlen
    cases k with
    | zero =>
      simp only [List.length_cons] at hlen
      omega
    | succ k' =>
      simp only [List.length_cons, List.sum_cons] at hlen ⊢
      unfold sumTopK sortDesc
      have h1 := ih k' (by omega)
      unfold sumTopK at h1
      have h2 := add_sum_take_le_sum_take_insertDesc x (sortDesc l₂) k'
      omega

/-! ### Arbitrary-order distinct-subset top-K bound -/

/-- Self-contained helper removing the first occurrence of `p` from a list. -/
def eraseFirst {α : Type} [DecidableEq α] (p : α) : List α → List α
  | [] => []
  | a :: as => if a = p then as else a :: eraseFirst p as

theorem mem_of_mem_eraseFirst {α : Type} [DecidableEq α] (p q : α) (qs : List α)
    (hq : q ∈ eraseFirst p qs) : q ∈ qs := by
  induction qs with
  | nil => cases hq
  | cons a as ih =>
    if hap : a = p then
      simp only [eraseFirst, hap, if_true] at hq
      exact List.mem_cons_of_mem a hq
    else
      simp only [eraseFirst, hap, if_false, List.mem_cons] at hq
      cases hq with
      | inl hqa => subst hqa; exact List.mem_cons_self
      | inr hq' => exact List.mem_cons_of_mem a (ih hq')

theorem ne_of_mem_eraseFirst {α : Type} [DecidableEq α] (p q : α) (qs : List α)
    (hnodup : qs.Nodup) (hq : q ∈ eraseFirst p qs) : q ≠ p := by
  induction qs with
  | nil => cases hq
  | cons a as ih =>
    have ⟨ha, has⟩ := List.nodup_cons.mp hnodup
    if hap : a = p then
      simp only [eraseFirst, hap, if_true] at hq
      intro hqp
      subst hap
      subst hqp
      exact ha hq
    else
      simp only [eraseFirst, hap, if_false, List.mem_cons] at hq
      cases hq with
      | inl hqa => subst hqa; exact hap
      | inr hq' => exact ih has hq'

theorem nodup_eraseFirst {α : Type} [DecidableEq α] (p : α) (qs : List α)
    (hnodup : qs.Nodup) : (eraseFirst p qs).Nodup := by
  induction qs with
  | nil => exact hnodup
  | cons a as ih =>
    have ⟨ha, has⟩ := List.nodup_cons.mp hnodup
    if hap : a = p then
      simp only [eraseFirst, hap, if_true]
      exact has
    else
      simp only [eraseFirst, hap, if_false]
      exact List.nodup_cons.mpr ⟨fun hmem => ha (mem_of_mem_eraseFirst p a as hmem), ih has⟩

theorem length_eraseFirst_add_one {α : Type} [DecidableEq α] (p : α) (qs : List α)
    (hp : p ∈ qs) : (eraseFirst p qs).length + 1 = qs.length := by
  induction qs with
  | nil => cases hp
  | cons a as ih =>
    if hap : a = p then
      simp [eraseFirst, hap]
    else
      simp only [List.mem_cons] at hp
      cases hp with
      | inl hpa => exact False.elim (hap hpa.symm)
      | inr hpas =>
        have hih := ih hpas
        simp [eraseFirst, hap]
        omega

theorem sum_map_eraseFirst {α : Type} [DecidableEq α] (p : α) (qs : List α)
    (w : α → Nat) (hp : p ∈ qs) :
    (qs.map w).sum = w p + ((eraseFirst p qs).map w).sum := by
  induction qs with
  | nil => cases hp
  | cons a as ih =>
    if hap : a = p then
      subst hap
      simp [eraseFirst]
    else
      simp only [List.mem_cons] at hp
      cases hp with
      | inl hpa => exact False.elim (hap hpa.symm)
      | inr hpas =>
        have hih := ih hpas
        simp only [eraseFirst, hap, if_false, List.map_cons, List.sum_cons]
        omega

/-- Core top-K bound for arbitrary-order distinct subsets: for any duplicate-free list `qs`
    whose elements belong to `pool` with `qs.length ≤ k`, `(qs.map w).sum ≤ sumTopK k (pool.map w)`. -/
theorem sum_map_le_sumTopK_of_nodup_subset {α : Type} [DecidableEq α]
    (pool : List α) (w : α → Nat) :
    ∀ (qs : List α) (k : Nat), qs.Nodup → (∀ q ∈ qs, q ∈ pool) → qs.length ≤ k →
      (qs.map w).sum ≤ sumTopK k (pool.map w) := by
  induction pool with
  | nil =>
    intro qs k _ hsub _
    cases qs with
    | nil => simp [sumTopK, sortDesc]
    | cons q _ => cases hsub q List.mem_cons_self
  | cons p ps ih =>
    intro qs k hnodup hsub hlen
    if hp : p ∈ qs then
      cases k with
      | zero =>
        have hlen' := length_eraseFirst_add_one p qs hp
        omega
      | succ k' =>
        let qs' := eraseFirst p qs
        have hnodup' : qs'.Nodup := nodup_eraseFirst p qs hnodup
        have hsub' : ∀ q ∈ qs', q ∈ ps := by
          intro q hq
          have hne : q ≠ p := ne_of_mem_eraseFirst p q qs hnodup hq
          have hqmem : q ∈ p :: ps := hsub q (mem_of_mem_eraseFirst p q qs hq)
          simp only [List.mem_cons] at hqmem
          cases hqmem with
          | inl heq => exact False.elim (hne heq)
          | inr hps => exact hps
        have hlen_eq : qs'.length + 1 = qs.length := length_eraseFirst_add_one p qs hp
        have hsum_eq : (qs.map w).sum = w p + (qs'.map w).sum := sum_map_eraseFirst p qs w hp
        have hih : (qs'.map w).sum ≤ sumTopK k' (ps.map w) :=
          ih qs' k' hnodup' hsub' (by omega)
        unfold sumTopK at hih ⊢
        simp only [List.map_cons, sortDesc]
        have hadd := add_sum_take_le_sum_take_insertDesc (w p) (sortDesc (ps.map w)) k'
        omega
    else
      have hsub' : ∀ q ∈ qs, q ∈ ps := by
        intro q hq
        have hqmem : q ∈ p :: ps := hsub q hq
        simp only [List.mem_cons] at hqmem
        cases hqmem with
        | inl heq => subst heq; exact False.elim (hp hq)
        | inr hps => exact hps
      have hih : (qs.map w).sum ≤ sumTopK k (ps.map w) :=
        ih qs k hnodup hsub' hlen
      unfold sumTopK at hih ⊢
      simp only [List.map_cons, sortDesc]
      exact Nat.le_trans hih
        (sum_take_le_sum_take_insertDesc (w p) (sortDesc (ps.map w)) (sortedDesc_sortDesc _) k)

/-! ### Per-Center Top-K Residual Bound Soundness -/

/-- Per-center top-K residual upper bound for a center assignment `r`:
    `|(⋃ p ∈ C, cover(p, r p)) ∩ S| + ∑ p ∈ fansBase, fanMax(U_C, p) + sumTopK k (E.map (fanMax U_C))`.
    Note: this upper-bounds `sum_{q ∈ Q} fanMax(U_C, q)` directly without requiring the
    singleton-base decomposition `K + top_K(max(0, w_q - 1))`, and is tighter when some
    primes in `E` have `fanMax(U_C, q) = 0`. -/
def topKResidualBound (cover : Nat → Nat → Nat × Nat → Bool)
    (S : List (Nat × Nat)) (C fansBase E : List Nat) (k : Nat) (r : Nat → Nat) : Nat :=
  (centerCovered cover S C r).length +
    (fansBase.map (fanMax cover (uncovered cover S C r))).sum +
    sumTopK k (E.map (fanMax cover (uncovered cover S C r)))

theorem sum_append_nat (a b : List Nat) : (a ++ b).sum = a.sum + b.sum := by
  induction a with
  | nil => simp
  | cons x xs ih =>
    simp only [List.cons_append, List.sum_cons, ih]
    omega

/-- For every external subset `Q` of at most `k` distinct primes from `E`, the fixed-list
    `fanUpperBound` on `fansBase ++ Q` is bounded by `topKResidualBound`. -/
theorem fanUpperBound_le_topKResidualBound (cover : Nat → Nat → Nat × Nat → Bool)
    (S : List (Nat × Nat)) (C fansBase E Q : List Nat) (k : Nat)
    (hQnodup : Q.Nodup) (hQsub : ∀ q ∈ Q, q ∈ E) (hQlen : Q.length ≤ k)
    (r : Nat → Nat) :
    fanUpperBound cover S C (fansBase ++ Q) r ≤
      topKResidualBound cover S C fansBase E k r := by
  unfold fanUpperBound topKResidualBound
  rw [List.map_append, sum_append_nat]
  have hQle :
      (Q.map (fanMax cover (uncovered cover S C r))).sum ≤
        sumTopK k (E.map (fanMax cover (uncovered cover S C r))) :=
    sum_map_le_sumTopK_of_nodup_subset E (fanMax cover (uncovered cover S C r))
      Q k hQnodup hQsub hQlen
  omega

/-- Main Wave 104 soundness theorem: if `topKResidualBound < S.length` for every center
    assignment `r`, then for EVERY subset `Q` of at most `k` distinct primes from `E`
    and every assignment `r` with `∀ p ∈ P ++ Q, r p < p`, some witness `x ∈ S` escapes
    every prime in `P ++ Q`. -/
theorem topk_residual_bound_sound (cover : Nat → Nat → Nat × Nat → Bool)
    (S : List (Nat × Nat)) (P C E : List Nat) (k : Nat)
    (hBound : ∀ r : Nat → Nat,
      topKResidualBound cover S C (P.filter (fun p => !C.contains p)) E k r < S.length)
    (Q : List Nat) (hQnodup : Q.Nodup) (hQsub : ∀ q ∈ Q, q ∈ E) (hQlen : Q.length ≤ k)
    (r : Nat → Nat) (hr : ∀ p ∈ P ++ Q, r p < p) :
    ∃ x ∈ S, ∀ p ∈ P ++ Q, cover p (r p) x = false := by
  let fansBase := P.filter (fun p => !C.contains p)
  have hFanBound : ∀ r' : Nat → Nat,
      fanUpperBound cover S C (fansBase ++ Q) r' < S.length := by
    intro r'
    exact Nat.lt_of_le_of_lt
      (fanUpperBound_le_topKResidualBound cover S C fansBase E Q k hQnodup hQsub hQlen r')
      (hBound r')
  have hrf : ∀ p ∈ fansBase ++ Q, r p < p := by
    intro p hp
    simp only [List.mem_append] at hp
    cases hp with
    | inl hfb => exact hr p (List.mem_append_left Q (List.mem_filter.mp hfb).1)
    | inr hq => exact hr p (List.mem_append_right P hq)
  have ⟨x, hxS, hxc⟩ := fan_upper_bound_sound cover S C (fansBase ++ Q) hFanBound r hrf
  refine ⟨x, hxS, fun p hpPQ => ?_⟩
  simp only [List.mem_append] at hpPQ
  cases hpPQ with
  | inl hpP =>
    cases hmem : C.contains p with
    | true =>
      exact hxc p (List.mem_append_left (fansBase ++ Q) (List.contains_iff_mem.mp hmem))
    | false =>
      have hpFB : p ∈ fansBase := List.mem_filter.mpr ⟨hpP, by rw [hmem]; rfl⟩
      exact hxc p (List.mem_append_right C (List.mem_append_left Q hpFB))
  | inr hpQ =>
    exact hxc p (List.mem_append_right C (List.mem_append_right fansBase hpQ))

/-- Erdős 203 specialization of `topk_residual_bound_sound`. -/
theorem erdos203_no_covering_topk_residual (S : List (Nat × Nat)) (P C E : List Nat) (k : Nat)
    (hBound : ∀ r : Nat → Nat,
      topKResidualBound erdos203Cover S C (P.filter (fun p => !C.contains p)) E k r < S.length)
    (Q : List Nat) (hQnodup : Q.Nodup) (hQsub : ∀ q ∈ Q, q ∈ E) (hQlen : Q.length ≤ k)
    (hpos : ∀ p ∈ P ++ Q, 0 < p) (m : Nat) :
    ∃ x ∈ S, ∀ p ∈ P ++ Q, ¬ (p ∣ 2 ^ x.1 * 3 ^ x.2 * m + 1) := by
  have hr : ∀ p ∈ P ++ Q, m % p < p := fun p hp => Nat.mod_lt m (hpos p hp)
  have ⟨x, hxS, hxc⟩ :=
    topk_residual_bound_sound erdos203Cover S P C E k hBound Q hQnodup hQsub hQlen
      (fun p => m % p) hr
  refine ⟨x, hxS, fun p hpPQ hdvd => ?_⟩
  have htrue : erdos203Cover p (m % p) x = true :=
    (dvd_iff_erdos203Cover p m x.1 x.2).mp hdvd
  have hfalse : erdos203Cover p (m % p) x = false := hxc p hpPQ
  rw [hfalse] at htrue
  cases htrue

/-! ### Concrete `by decide` instantiation on `grid4x4` -/

def E_small : List Nat := [11, 31, 41, 61]

theorem E_small_pos : ∀ q ∈ E_small, 0 < q := by
  intro q hq; simp [E_small] at hq; omega

theorem E_small_fanMax_grid4x4 :
    E_small.map (fanMax erdos203Cover grid4x4) = [2, 1, 1, 1] := by
  unfold E_small
  simp only [List.map_cons, List.map_nil]
  rw [fanMax_grid4x4_11, fanMax_grid4x4_31, fanMax_grid4x4_41, fanMax_grid4x4_61]

theorem sumTopK_E_small_2 :
    sumTopK 2 (E_small.map (fanMax erdos203Cover grid4x4)) = 3 := by
  rw [E_small_fanMax_grid4x4]
  decide

theorem topKResidualBound_L12_E_small_2 (r : Nat → Nat) :
    topKResidualBound erdos203Cover grid4x4 []
      (P12.filter (fun p => !([] : List Nat).contains p)) E_small 2 r = 12 := by
  unfold topKResidualBound
  rw [centerCovered_nil, uncovered_nil]
  have hfilt : P12.filter (fun p => !([] : List Nat).contains p) = P12 := by
    have h : (fun p : Nat => !([] : List Nat).contains p) = (fun _ => true) := by
      funext p; rfl
    rw [h]
    exact filter_const_true P12
  rw [hfilt]
  change 0 + B_direct erdos203Cover grid4x4 P12 +
    sumTopK 2 (E_small.map (fanMax erdos203Cover grid4x4)) = 12
  rw [B_direct_L12_grid4x4, sumTopK_E_small_2]

/-- Concrete Wave 104 instantiation: on `grid4x4` (`n = 16`), with base pool `P12 = [5, 7, 13]`
    (`B_direct = 9`) and external pool `E_small = [11, 31, 41, 61]`, `sumTopK 2 = 3`,
    so `topKResidualBound = 12 < 16`. Hence for EVERY subset `Q` of at most `2` distinct
    primes from `E_small` and EVERY `m : Nat`, `grid4x4` is not covered by `P12 ++ Q`. -/
theorem erdos203_no_covering_L12_plus_top2
    (Q : List Nat) (hQnodup : Q.Nodup) (hQsub : ∀ q ∈ Q, q ∈ E_small) (hQlen : Q.length ≤ 2)
    (m : Nat) :
    ∃ x ∈ grid4x4, ∀ p ∈ P12 ++ Q, ¬ (p ∣ 2 ^ x.1 * 3 ^ x.2 * m + 1) := by
  have hpos : ∀ p ∈ P12 ++ Q, 0 < p := by
    intro p hp
    simp only [List.mem_append] at hp
    cases hp with
    | inl hP => exact P12_pos p hP
    | inr hQ => exact E_small_pos p (hQsub p hQ)
  exact erdos203_no_covering_topk_residual grid4x4 P12 [] E_small 2
    (fun r => by rw [topKResidualBound_L12_E_small_2, grid4x4_length]; decide)
    Q hQnodup hQsub hQlen hpos m

end W104TopKResidual

/-!
# Wave 105 Track 8: Receipt Witness-vs-Bound Separation Formalization

Appended cleanly to the byte-for-byte repaired Wave 104 base (`W104TopKResidual_repaired.lean`,
SHA-256 `ebec61f211c9860243c404dc3e248fd47a5656264525a34315fe31c04fd54280`).
Pure Lean `v4.19.0` + `import Std` (zero Mathlib, zero `sorry`, zero custom `axiom`,
zero `native_decide`).

Formalizes the three core receipt-semantics separation facts from `council_next.md`:
1. `witness_gt_refutes_upper_bound`:
   If `∃ x ∈ xs, f x > B`, then `¬ (∀ y ∈ xs, f y ≤ B)`.
2. `witness_le_insufficient_for_upper_bound`:
   Explicit constructive counterexample (`xs = [1, 2]`, witness `1 ≤ 1`,
   yet `¬ (∀ y ∈ xs, y ≤ 1)`), modeling the `1×1` single-center witness fallacy.
3. `pointwise_inferior_prefix_preserves_global_max`:
   Explicit constructive counterexample (`p = [4, 7]`, `q = [5, 7]`) showing
   `p[0] < q[0]` at center index `0` while `listMax p = listMax q = 7`,
   modeling the `B = 7` countermodel where pointwise prefix inferiority does not
   change the global maximum.
-/

namespace W105ReceiptSoundness

/-- Maximum of a list of natural numbers (returning `0` on `[]`). -/
def listMax (xs : List Nat) : Nat :=
  xs.foldl Nat.max 0

theorem foldl_max_ge_init (xs : List Nat) (init : Nat) :
    init ≤ xs.foldl Nat.max init := by
  induction xs generalizing init with
  | nil => exact Nat.le_refl init
  | cons a as ih =>
    exact Nat.le_trans (Nat.le_max_left init a) (ih (Nat.max init a))

theorem mem_le_foldl_max (xs : List Nat) (init x : Nat) (hx : x ∈ xs) :
    x ≤ xs.foldl Nat.max init := by
  induction xs generalizing init with
  | nil => cases hx
  | cons a as ih =>
    cases hx with
    | head =>
      exact Nat.le_trans (Nat.le_max_right init x) (foldl_max_ge_init as (Nat.max init x))
    | tail _ htail =>
      exact ih (Nat.max init a) htail

theorem mem_le_listMax (xs : List Nat) (x : Nat) (hx : x ∈ xs) :
    x ≤ listMax xs :=
  mem_le_foldl_max xs 0 x hx

/-- General refutation rule: a single witness `x ∈ xs` with `f x > B` refutes
    the universal upper bound `∀ y ∈ xs, f y ≤ B`. -/
theorem witness_gt_refutes_upper_bound {α : Type} (xs : List α) (f : α → Nat) (B : Nat)
    (hw : ∃ x ∈ xs, f x > B) :
    ¬ (∀ y ∈ xs, f y ≤ B) := by
  intro hall
  cases hw with
  | intro x hx =>
    have hle : f x ≤ B := hall x hx.1
    have hgt : f x > B := hx.2
    omega

/-- Constructive insufficiency counterexample: for `xs = [1, 2]` and claimed bound `B = 1`,
    there exists a witness `x ∈ xs` with `x ≤ 1` (`x = 1`), yet `¬ (∀ y ∈ xs, y ≤ 1)`.
    Models the `1×1` center-scope / single-center witness fallacy. -/
theorem witness_le_insufficient_for_upper_bound :
    (∃ x ∈ ([1, 2] : List Nat), x ≤ 1) ∧ ¬ (∀ y ∈ ([1, 2] : List Nat), y ≤ 1) := by
  constructor
  · exact ⟨1, List.mem_cons_self, by omega⟩
  · exact witness_gt_refutes_upper_bound ([1, 2] : List Nat) (fun y => y) 1
      ⟨2, List.mem_cons_of_mem 1 List.mem_cons_self, by change 1 < 2; decide⟩

/-- Constructive prefix-inferiority counterexample: for `p = [4, 7]` and `q = [5, 7]`,
    center index `0` satisfies `p.getD 0 0 < q.getD 0 0` (`4 < 5`), yet
    `listMax p = 7`, `listMax q = 7`, and `listMax p = listMax q`.
    Models the `B = 7` countermodel showing pointwise prefix inferiority preserves global max. -/
theorem pointwise_inferior_prefix_preserves_global_max :
    ([4, 7] : List Nat).getD 0 0 < ([5, 7] : List Nat).getD 0 0 ∧
      listMax [4, 7] = 7 ∧
      listMax [5, 7] = 7 ∧
      listMax [4, 7] = listMax [5, 7] := by
  decide

/-- Soundness corollary: a witness `x ∈ xs` with `f x > B` refutes `listMax (xs.map f) ≤ B`. -/
theorem witness_gt_refutes_listMax_le {α : Type} (xs : List α) (f : α → Nat) (B : Nat)
    (hw : ∃ x ∈ xs, f x > B) :
    ¬ (listMax (xs.map f) ≤ B) := by
  intro hmax
  cases hw with
  | intro x hx =>
    have hmem : f x ∈ xs.map f := List.mem_map.mpr ⟨x, hx.1, rfl⟩
    have hle : f x ≤ listMax (xs.map f) := mem_le_listMax (xs.map f) (f x) hmem
    have hgt : f x > B := hx.2
    omega

end W105ReceiptSoundness
