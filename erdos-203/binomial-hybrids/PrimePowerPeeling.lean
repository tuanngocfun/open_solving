import PrimeSquarePeeling

/-! Local digit-layer peeling at an arbitrary upper modulus `lower*q`.
The finite arithmetic must certify exact projected order and one
coefficient equal to one; either exponent coordinate can serve. -/
namespace Erdos203.PrimePowerPeeling
open ReversePeeling PrimeSquarePeeling

/-- A finite divisor test can check both factors of each small factor
pair. At least one factor is at most B when upper < (B+1)². -/
theorem divisor_cases_of_small {upper lower B : Nat}
    (hupper : 0 < upper) (bound : upper < (B+1)*(B+1))
    (check : ∀ i : Fin (B+1), upper % i.val = 0 →
      (i.val = upper ∨ lower%i.val = 0) ∧
      (upper/i.val = upper ∨ lower%(upper/i.val) = 0))
    (d : Nat) (hd : upper % d = 0) : d = upper ∨ lower%d = 0 := by
  by_cases hs : d ≤ B
  · exact (check ⟨d, Nat.lt_succ_of_le hs⟩ hd).1
  · obtain ⟨j,hj⟩ := Nat.dvd_iff_mod_eq_zero.mpr hd
    have hsmall : j ≤ B := by
      by_cases h : j ≤ B
      · exact h
      · have hh := Nat.mul_le_mul (by omega : B+1 ≤ d) (by omega : B+1 ≤ j)
        omega
    have hdiv : j ∣ upper := ⟨d, hj.trans (Nat.mul_comm _ _)⟩
    have hz : 0 < j := by
      by_cases h : j = 0
      · simp [h] at hj
        omega
      · omega
    have hjq : upper/j = d := by rw [hj, Nat.mul_div_cancel _ hz]
    have ans := (check ⟨j, Nat.lt_succ_of_le hsmall⟩ (Nat.dvd_iff_mod_eq_zero.mp hdiv)).2
    change upper/j = upper ∨ lower%(upper/j) = 0 at ans
    rwa [hjq] at ans

/-- Use base 3 as the generator when `swap` is true. -/
structure PowerRow where
  p : Nat
  e : Nat
  slope : Nat
  swap : Bool
  deriving Repr, DecidableEq

def project (a upper : Nat) (r : PowerRow) : Nat := a^(r.e/upper)%r.p

def generator (upper : Nat) (r : PowerRow) : Nat :=
  if r.swap then project 3 upper r else project 2 upper r

def companion (upper : Nat) (r : PowerRow) : Nat :=
  if r.swap then project 2 upper r else project 3 upper r

def form (r : PowerRow) (x y : Nat) : Nat :=
  if r.swap then r.slope*x + y else x + r.slope*y

structure Certified (lower upper : Nat) (r : PowerRow) : Prop where
  modulus_pos : 1 < r.p
  full : (generator upper r)^upper % r.p = 1
  short : (generator upper r)^lower % r.p ≠ 1
  slope_eq : (generator upper r)^r.slope % r.p = companion upper r

def graphAt {q : Nat} (hq : 0 < q) (lower x y : Nat)
    (offset : PowerRow → Nat) (r : PowerRow) : Graph q :=
  let c := (offset r / lower + (q - (form r x y / lower)%q)) % q
  if r.swap then unitGraphY hq r.slope c else unitGraphX hq r.slope c

private theorem charge {q lower : Nat} (hq : 0 < q) (hl : 0 < lower)
    (x y : Nat) (offset : PowerRow → Nat) (r : PowerRow) (d : Digit q)
    (hh : form r (x+lower*d.1.val) (y+lower*d.2.val)%(lower*q) = offset r%(lower*q)) :
    (graphAt hq lower x y offset r).Hits d := by
  cases hs : r.swap with
  | false =>
    simp [graphAt, hs]
    apply hits_unitGraphX
    have h := digit_congruence_at hq hl 1 r.slope x y d.1.val d.2.val (offset r)
      (by simpa [form, hs] using hh)
    simpa [form, hs] using h
  | true =>
    simp [graphAt, hs]
    apply hits_unitGraphY
    have h := digit_congruence_at hq hl r.slope 1 x y d.1.val d.2.val (offset r)
      (by simpa [form, hs] using hh)
    simpa [form, hs, Nat.add_comm] using h

/-- A short list of rows cannot cover the new digit layer over any
lower cell, including for independently prescribed offsets. -/
theorem digit_lift {q lower : Nat} (hq : 0 < q) (hl : 0 < lower)
    (rows : List PowerRow) (few : rows.length < q) (x y : Nat)
    (offset : PowerRow → Nat) :
    ∃ X Y : Nat, X < lower*q ∧ Y < lower*q ∧ X%lower = x%lower ∧ Y%lower = y%lower ∧
      ∀ r ∈ rows, form r X Y % (lower*q) ≠ offset r % (lower*q) := by
  let gs := rows.map (graphAt hq lower (x%lower) (y%lower) offset)
  have hgs : gs.length < q := by simpa [gs] using few
  obtain ⟨d,hd⟩ := exists_avoiding_graphs gs hgs
  let X := x%lower + lower*d.1.val
  let Y := y%lower + lower*d.2.val
  have bound (z t : Nat) (ht : t < q) : z%lower + lower*t < lower*q := by
    calc
      _ < lower + lower*t := Nat.add_lt_add_right (Nat.mod_lt _ hl) _
      _ = lower*(t+1) := by rw [Nat.mul_add, Nat.mul_one, Nat.add_comm]
      _ ≤ lower*q := Nat.mul_le_mul_left lower ht
  refine ⟨X,Y,bound x _ d.1.isLt,bound y _ d.2.isLt,?_,?_,?_⟩
  · exact (appendDigit_mod (Nat.dvd_refl lower) _ _).trans (Nat.mod_mod x lower)
  · exact (appendDigit_mod (Nat.dvd_refl lower) _ _).trans (Nat.mod_mod y lower)
  · intro r hr hh
    exact hd (graphAt hq lower (x%lower) (y%lower) offset r)
      (List.mem_map.mpr ⟨r,hr,rfl⟩) (charge hq hl _ _ _ _ _ hh)

private theorem projected_form {lower upper : Nat} {r : PowerRow}
    (data : Certified lower upper r) (A B : Nat) :
    ((project 2 upper r)^A * (project 3 upper r)^B)%r.p =
      (generator upper r)^(form r A B)%r.p := by
  have slope := data.slope_eq
  cases hs : r.swap with
  | false =>
    simp only [generator, companion, form, hs, Bool.false_eq_true, ↓reduceIte] at slope ⊢
    rw [Nat.pow_add, Nat.pow_mul, ← slope, Nat.mul_mod, pow_of_reduced_base, ← Nat.mul_mod]
  | true =>
    simp only [generator, companion, form, hs, ↓reduceIte] at slope ⊢
    rw [Nat.pow_add, Nat.pow_mul, ← slope, Nat.mul_mod, pow_of_reduced_base, ← Nat.mul_mod]

private theorem power_projection (upper : Nat) (r : PowerRow) (A B : Nat) :
    (((2^A * 3^B) % r.p)^(r.e/upper)) % r.p =
      ((project 2 upper r)^A * (project 3 upper r)^B) % r.p := by
  rw [pow_of_reduced_base, Nat.mul_pow, ← Nat.pow_mul, ← Nat.pow_mul,
    Nat.mul_comm A (r.e/upper), Nat.mul_comm B (r.e/upper), Nat.pow_mul, Nat.pow_mul]
  unfold project
  rw [Nat.mul_mod _ _ r.p, ← pow_of_reduced_base (2^(r.e/upper)) r.p A,
    ← pow_of_reduced_base (3^(r.e/upper)) r.p B, ← Nat.mul_mod]

/-- Avoid the original prime targets at every completion of the
selected upper cell, for either orientation of each recorded row. -/
theorem original_targets_missed {q lower : Nat} (hq : 0 < q) (hl : 0 < lower)
    (dcase : ∀ d, (lower*q)%d = 0 → d = lower*q ∨ lower%d = 0)
    (rows : List PowerRow) (few : rows.length < q)
    (data : ∀ r ∈ rows, Certified lower (lower*q) r)
    (x y : Nat) (target : Nat → Nat) :
    ∃ X Y : Nat, X < lower*q ∧ Y < lower*q ∧ X%lower = x%lower ∧ Y%lower = y%lower ∧
      ∀ A B : Nat, A%(lower*q) = X → B%(lower*q) = Y →
        ∀ r ∈ rows, (2^A * 3^B)%r.p ≠ target r.p % r.p := by
  classical
  let upper := lower*q
  let tgt := fun r : PowerRow => (target r.p%r.p)^(r.e/upper)%r.p
  let offset := fun r : PowerRow =>
    if h : ∃ c : Nat, (generator upper r)^c % r.p = tgt r then Classical.choose h else 0
  obtain ⟨X,Y,hX,hY,hx,hy,avoid⟩ := digit_lift hq hl rows few x y offset
  refine ⟨X,Y,hX,hY,hx,hy,?_⟩
  intro A B hA hB r hr hh
  have d := data r hr
  have hb : (generator upper r)^(form r A B)%r.p = tgt r := by
    rw [← projected_form d, ← power_projection, hh]
  have hex : ∃ c : Nat, (generator upper r)^c%r.p = tgt r := ⟨_,hb⟩
  have hc : (generator upper r)^(offset r)%r.p = tgt r := by
    simpa only [offset, dif_pos hex] using Classical.choose_spec hex
  have eq := (periodic_power_eq_iff_exponents (Nat.mul_pos hl hq) dcase
    d.modulus_pos d.full d.short _ _).mp (hb.trans hc.symm)
  apply avoid r hr
  change form r X Y%upper = offset r%upper
  change form r A B%upper = offset r%upper at eq
  rw [← eq]
  have ha : A%upper = X%upper := hA.trans (Nat.mod_eq_of_lt hX).symm
  have hb' : B%upper = Y%upper := hB.trans (Nat.mod_eq_of_lt hY).symm
  cases hs : r.swap with
  | false =>
    simp only [form, hs, Bool.false_eq_true, ↓reduceIte]
    rw [Nat.add_mod A, Nat.add_mod X, Nat.mul_mod _ B, Nat.mul_mod _ Y, ha, hb']
  | true =>
    simp only [form, hs, ↓reduceIte]
    rw [Nat.add_mod _ B, Nat.add_mod _ Y, Nat.mul_mod _ A, Nat.mul_mod _ X, ha, hb']

#print axioms divisor_cases_of_small
#print axioms digit_lift
#print axioms original_targets_missed
end Erdos203.PrimePowerPeeling
