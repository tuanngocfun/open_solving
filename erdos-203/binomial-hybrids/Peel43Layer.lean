import ReversePeeling

/-!
The actual (43, 2) block of the first 43-smooth peeling round.
A lower cell is lifted by choosing two digits modulo 43. A row can rule
out at most one graph, for arbitrary offsets.
-/
namespace Erdos203.Peel43Layer
open ReversePeeling

set_option exponentiation.threshold 1849

/-- Equality mod q² forces a normalized equation for the two new digits.
When the lower cell is incompatible there is no hit, and this one-way
implication is still sufficient for peeling. -/
theorem digit_congruence {q : Nat} (hq : 0 < q)
    (a b x y dx dy c : Nat)
    (hh : (a * (x + q * dx) + b * (y + q * dy)) % (q*q) = c % (q*q)) :
    (a*dx + b*dy) % q =
      (c/q + (q - ((a*x + b*y)/q)%q)) % q := by
  have regroup :
      a * (x + q*dx) + b * (y + q*dy) = (a*x + b*y) + q * (a*dx + b*dy) := by
    simp only [Nat.mul_add, ← Nat.mul_assoc, Nat.mul_comm a q, Nat.mul_comm b q]
    omega
  rw [regroup] at hh
  have hd := congrArg (fun t : Nat => t / q) hh
  simp only [Nat.mod_mul_right_div_self, Nat.add_mul_div_left _ _ hq] at hd
  let s := (a*x + b*y)/q
  change (s + (a*dx+b*dy)) % q = c/q % q at hd
  have cancel : s%q + (q-s%q) = q := by have := Nat.mod_lt s hq; omega
  have hsum := congrArg (fun t : Nat => (t + (q - s%q)) % q) hd
  simp only [Nat.mod_add_mod] at hsum
  have hl : (s + (a*dx+b*dy) + (q - s%q)) % q = (a*dx+b*dy)%q := by
    rw [Nat.add_comm s, Nat.add_assoc]
    have hs : (s + (q - s%q)) % q = 0 := by
      rw [← Nat.mod_add_mod, cancel, Nat.mod_self]
    rw [← Nat.add_mod_mod (a*dx+b*dy) (s + (q - s%q)) q, hs, Nat.add_zero]
  exact hl.symm.trans hsum

/-- Multiplying a primitive digit equation by an explicitly checked
inverse solves for x. The offset is normalized modulo q automatically. -/
theorem hits_invertibleX {q : Nat} (hq : 0 < q) (a b k c : Nat)
    (inv : (k*a)%q = 1%q) (d : Digit q)
    (hh : (a*d.1.val + b*d.2.val) % q = c) :
    (unitGraphX hq (k*b) ((k*c)%q)).Hits d := by
  apply hits_unitGraphX
  have h := congrArg (fun t : Nat => (k*t)%q) hh
  simp only [Nat.mul_mod_mod, Nat.mul_add, ← Nat.mul_assoc] at h
  have hm : (k*a*d.1.val)%q = d.1.val%q := by
    rw [← Nat.mod_mul_mod, inv, Nat.mod_mul_mod, Nat.one_mul]
  rw [Nat.add_mod, hm, ← Nat.add_mod] at h
  exact h

/-- The second-coefficient version, for rows vertical in the first
normalization. -/
theorem hits_invertibleY {q : Nat} (hq : 0 < q) (a b k c : Nat)
    (inv : (k*b)%q = 1%q) (d : Digit q)
    (hh : (a*d.1.val + b*d.2.val) % q = c) :
    (unitGraphY hq (k*a) ((k*c)%q)).Hits d := by
  apply hits_unitGraphY
  have h := congrArg (fun t : Nat => (k*t)%q) hh
  simp only [Nat.mul_mod_mod, Nat.mul_add, ← Nat.mul_assoc] at h
  have hm : (k*b*d.2.val)%q = d.2.val%q := by
    rw [← Nat.mod_mul_mod, inv, Nat.mod_mul_mod, Nat.one_mul]
  rw [Nat.add_mod, hm, ← Nat.add_mod, Nat.add_comm] at h
  exact h


structure Row where
  p : Nat
  e : Nat
  slope : Nat
  deriving Repr, DecidableEq

/-- Order and normalized mod-43² slopes independently extracted from the
certified six rows. The first coefficient is one for every row. -/
def rows : List Row :=
  [⟨22189, 22188, 328⟩, ⟨73961, 73960, 1158⟩, ⟨77659, 77658, 1103⟩,
   ⟨96149, 96148, 294⟩, ⟨355009, 88752, 1603⟩, ⟨576889, 96148, 776⟩]

theorem row_count : rows.length = 6 := by decide

def base2 (r : Row) : Nat := (2 : Nat)^(r.e/1849) % r.p
def base3 (r : Row) : Nat := (3 : Nat)^(r.e/1849) % r.p

/-- Finite checks on the represented rows. The two power tests certify
the period-1849 certificate for the projected 2; the final test checks
the actual projected 3 coefficient, not just its slope modulo 43. -/
theorem row_arithmetic :
    ∀ r ∈ rows, 1849 ∣ r.e ∧ ¬ (1849*43 ∣ r.e) ∧ r.slope < 1849 ∧
      (base2 r)^1849 % r.p = 1 ∧ (base2 r)^43 % r.p ≠ 1 ∧
      (base2 r)^r.slope % r.p = base3 r := by
  intro r hr
  simp only [rows, List.mem_cons, List.not_mem_nil, or_false] at hr
  rcases hr with h | h | h | h | h | h <;> subst r <;> decide

def rowGraph (x y : Nat) (offset : Row → Nat) (r : Row) : Graph 43 :=
  unitGraphX (by decide) r.slope
    ((offset r / 43 + (43 - ((x+r.slope*y)/43)%43)) % 43)

/-- Quantifies over every lower exponent cell and every choice of
offsets, not merely over one example or the origin. -/
theorem six_row_digit_lift (x y : Nat) (offset : Row → Nat) :
    ∃ X Y : Nat,
      X < 1849 ∧ Y < 1849 ∧ X % 43 = x % 43 ∧ Y % 43 = y % 43 ∧
      ∀ r ∈ rows, (X + r.slope * Y) % 1849 ≠ offset r % 1849 := by
  let graphs := rows.map (rowGraph (x%43) (y%43) offset)
  have few : graphs.length < 43 := by
    simp only [graphs, List.length_map, row_count]
    decide
  obtain ⟨d, hd⟩ := exists_avoiding_graphs graphs few
  let X := x%43 + 43*d.1.val
  let Y := y%43 + 43*d.2.val
  refine ⟨X, Y, ?_, ?_, ?_, ?_, ?_⟩
  · have := Nat.mod_lt x (by decide : 0 < 43)
    have := d.1.isLt
    change x%43 + 43*d.1.val < 1849
    omega
  · have := Nat.mod_lt y (by decide : 0 < 43)
    have := d.2.isLt
    change y%43 + 43*d.2.val < 1849
    omega
  · exact appendDigit_mod (Nat.dvd_refl 43) _ _ |>.trans (Nat.mod_mod x 43)
  · exact appendDigit_mod (Nat.dvd_refl 43) _ _ |>.trans (Nat.mod_mod y 43)
  · intro r hr hh
    apply hd (rowGraph (x%43) (y%43) offset r) (List.mem_map.mpr ⟨r, hr, rfl⟩)
    apply hits_unitGraphX
    have h := digit_congruence (by decide : 0 < 43) 1 r.slope
      (x%43) (y%43) d.1.val d.2.val (offset r) (by simpa [X, Y] using hh)
    simpa using h

private theorem pow_multiple {g p d : Nat} (hd : g^d % p = 1) (k : Nat) :
    g^(d*k) % p = 1%p := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Nat.mul_succ, Nat.pow_add, Nat.mul_mod, ih, hd, Nat.mod_mul_mod, Nat.one_mul]

private theorem pow_reduce {g p d : Nat} (hd : g^d % p = 1) (n : Nat) :
    g^n % p = g^(n%d) % p := by
  calc
    g^n % p = g^(d*(n/d)+n%d) % p := by rw [Nat.div_add_mod]
    _ = _ := by
      rw [Nat.pow_add, Nat.mul_mod, pow_multiple hd, Nat.mod_mul_mod, Nat.one_mul, Nat.mod_mod]

private theorem pow_gcd {g p : Nat} (a b : Nat)
    (ha : g^a % p = 1) (hb : g^b % p = 1) : g^(a.gcd b) % p = 1 := by
  induction a using Nat.strongRecOn generalizing b with
  | ind a ih =>
    by_cases h : a = 0
    · simpa [h] using hb
    rw [Nat.gcd_rec]
    exact ih (b%a) (Nat.mod_lt _ (by omega)) a ((pow_reduce ha b).symm.trans hb) ha

private theorem small_divisors_1849 :
    ∀ i : Fin 44, 1849 % i.val = 0 → i.val = 1 ∨ i.val = 43 := by decide

private theorem divisors_1849 (d : Nat) (hd : 1849 % d = 0) :
    d = 1849 ∨ 43 % d = 0 := by
  by_cases hs : d < 44
  · rcases small_divisors_1849 ⟨d, hs⟩ hd with h | h
    · change d = 1 at h
      right; simp [h]
    · change d = 43 at h
      right; simp [h]
  · obtain ⟨j, hj⟩ := Nat.dvd_iff_mod_eq_zero.mpr hd
    have hj' : j < 44 := by
      by_cases hn : j < 44
      · exact hn
      · have hmul := Nat.mul_le_mul (by omega : 44 ≤ d) (by omega : 44 ≤ j)
        omega
    have hjd : j ∣ 1849 := ⟨d, hj.trans (Nat.mul_comm d j)⟩
    rcases small_divisors_1849 ⟨j, hj'⟩ (Nat.dvd_iff_mod_eq_zero.mp hjd) with h | h
    · change j = 1 at h
      left; simp [h] at hj; exact hj.symm
    · change j = 43 at h
      rw [h] at hj
      omega

private theorem nontrivial_power {g p k : Nat} (hp : 1 < p)
    (hfull : g^1849 % p = 1) (hshort : g^43 % p ≠ 1)
    (hk : 0 < k) (hk' : k < 1849) : g^k % p ≠ 1 := by
  intro h
  let d := Nat.gcd 1849 k
  have hdk : d ∣ k := Nat.gcd_dvd_right _ _
  have hd' : d < 1849 := Nat.lt_of_le_of_lt (Nat.le_of_dvd hk hdk) hk'
  have hdiv : 1849 % d = 0 := Nat.dvd_iff_mod_eq_zero.mp (Nat.gcd_dvd_left _ _)
  rcases divisors_1849 d hdiv with he | he
  · omega
  · obtain ⟨j, hj⟩ := Nat.dvd_iff_mod_eq_zero.mpr he
    have hg : g^d % p = 1 := pow_gcd 1849 k hfull h
    apply hshort
    rw [hj, pow_multiple hg, Nat.mod_eq_of_lt hp]

private theorem strict_powers_distinct {g p a b : Nat} (hp : 1 < p)
    (hfull : g^1849 % p = 1) (hshort : g^43 % p ≠ 1)
    (hab : a < b) (hb : b < 1849) : g^a % p ≠ g^b % p := by
  intro h
  have ha' : a + (1849-a) = 1849 := by omega
  have hb' : b + (1849-a) = 1849 + (b-a) := by omega
  have h' := congrArg (fun t : Nat => (t*g^(1849-a))%p) h
  simp only [Nat.mod_mul_mod, ← Nat.pow_add, ha', hb'] at h'
  have hred := pow_reduce hfull (1849 + (b-a))
  rw [Nat.add_mod_left, Nat.mod_eq_of_lt (by omega : b-a < 1849)] at hred
  exact nontrivial_power hp hfull hshort (by omega : 0 < b-a)
    (by omega : b-a < 1849) (hred.symm.trans (h'.symm.trans hfull))

/-- The projected base 2 has exact period 1849: two powers are
equal iff their exponents agree modulo 1849. -/
theorem power_eq_iff_exponents {g p : Nat} (hp : 1 < p)
    (hfull : g^1849 % p = 1) (hshort : g^43 % p ≠ 1) (a b : Nat) :
    g^a % p = g^b % p ↔ a%1849 = b%1849 := by
  rw [pow_reduce hfull a, pow_reduce hfull b]
  constructor
  · intro h
    rcases Nat.lt_trichotomy (a%1849) (b%1849) with hl | he | hg
    · exact False.elim (strict_powers_distinct hp hfull hshort hl (Nat.mod_lt _ (by decide)) h)
    · exact he
    · exact False.elim (strict_powers_distinct hp hfull hshort hg (Nat.mod_lt _ (by decide)) h.symm)
  · intro h
    rw [h]

private theorem pow_of_reduced_base (g p n : Nat) :
    (g % p)^n % p = g^n % p := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [Nat.pow_succ, Nat.mul_mod, ih, Nat.mod_mod]

private theorem prime_bound (r : Row) (hr : r ∈ rows) : 1 < r.p := by
  simp only [rows, List.mem_cons, List.not_mem_nil, or_false] at hr
  rcases hr with h | h | h | h | h | h <;> subst r <;> decide

private theorem projected_product_as_power (r : Row) (hr : r ∈ rows) (X Y : Nat) :
    ((base2 r)^X * (base3 r)^Y) % r.p = (base2 r)^(X+r.slope*Y)%r.p := by
  obtain ⟨_, _, _, _, _, hslope⟩ := row_arithmetic r hr
  rw [Nat.pow_add, Nat.pow_mul]
  rw [← hslope, Nat.mul_mod, pow_of_reduced_base, ← Nat.mul_mod]

/-- The actual projected powers of 2 and 3 avoid all six target
residues. Targets outside the projected cyclic subgroup impose no
constraint. Targets inside it are converted to a unique offset class. -/
theorem six_projected_prime_targets_missed (x y : Nat) (target : Row → Nat) :
    ∃ X Y : Nat,
      X < 1849 ∧ Y < 1849 ∧ X % 43 = x % 43 ∧ Y % 43 = y % 43 ∧
      ∀ r ∈ rows, ((base2 r)^X * (base3 r)^Y) % r.p ≠ target r := by
  classical
  let offset := fun r : Row =>
    if h : ∃ c : Nat, (base2 r)^c % r.p = target r then Classical.choose h else 0
  obtain ⟨X, Y, hX, hY, hx, hy, avoid⟩ := six_row_digit_lift x y offset
  refine ⟨X, Y, hX, hY, hx, hy, ?_⟩
  intro r hr hh
  obtain ⟨_, _, _, hfull, hshort, _⟩ := row_arithmetic r hr
  have hpw := projected_product_as_power r hr X Y
  have hex : ∃ c : Nat, (base2 r)^c % r.p = target r := ⟨_, hpw.symm.trans hh⟩
  have hc : (base2 r)^(offset r) % r.p = target r := by
    simpa only [offset, dif_pos hex] using Classical.choose_spec hex
  exact avoid r hr ((power_eq_iff_exponents (prime_bound r hr) hfull hshort _ _).mp (hpw.symm.trans (hh.trans hc.symm)))

private theorem power_projection (r : Row) (A B : Nat) :
    (((2^A * 3^B) % r.p)^(r.e/1849)) % r.p =
      ((base2 r)^A * (base3 r)^B) % r.p := by
  rw [pow_of_reduced_base, Nat.mul_pow, ← Nat.pow_mul, ← Nat.pow_mul,
    Nat.mul_comm A (r.e/1849), Nat.mul_comm B (r.e/1849), Nat.pow_mul, Nat.pow_mul]
  unfold base2 base3
  rw [Nat.mul_mod _ _ r.p, ← pow_of_reduced_base (2^(r.e/1849)) r.p A,
    ← pow_of_reduced_base (3^(r.e/1849)) r.p B, ← Nat.mul_mod]

/-- A local certificate for the original six hit predicates. Every
completion of the chosen mod-43² cell avoids all six prime targets.
No claim that a CRT completion with the prescribed other coordinates
exists is needed here; that is a separate assembly obligation. -/
theorem six_original_prime_targets_missed (x y : Nat) (target : Row → Nat) :
    ∃ X Y : Nat, X < 1849 ∧ Y < 1849 ∧ X % 43 = x % 43 ∧ Y % 43 = y % 43 ∧
      ∀ A B : Nat, A % 1849 = X → B % 1849 = Y →
        ∀ r ∈ rows, (2^A * 3^B) % r.p ≠ target r % r.p := by
  obtain ⟨X, Y, hX, hY, hx, hy, hav⟩ := six_projected_prime_targets_missed x y
    (fun r => (target r % r.p)^(r.e/1849)%r.p)
  refine ⟨X, Y, hX, hY, hx, hy, ?_⟩
  intro A B hA hB r hr hh
  have he : (A+r.slope*B)%1849 = (X+r.slope*Y)%1849 := by
    rw [Nat.add_mod A, Nat.add_mod X, Nat.mul_mod _ B, Nat.mul_mod _ Y,
      hA, hB, Nat.mod_eq_of_lt hX, Nat.mod_eq_of_lt hY]
  obtain ⟨_, _, _, hfull, hshort, _⟩ := row_arithmetic r hr
  have hpow : ((base2 r)^A * (base3 r)^B)%r.p =
      ((base2 r)^X * (base3 r)^Y)%r.p := by
    rw [projected_product_as_power r hr, projected_product_as_power r hr]
    exact (power_eq_iff_exponents (prime_bound r hr) hfull hshort _ _).mpr he
  apply hav r hr
  rw [← hpow, ← power_projection, hh]

#print axioms digit_congruence
#print axioms hits_invertibleX
#print axioms hits_invertibleY
#print axioms row_count
#print axioms row_arithmetic
#print axioms six_row_digit_lift
#print axioms power_eq_iff_exponents
#print axioms six_projected_prime_targets_missed
#print axioms six_original_prime_targets_missed
end Erdos203.Peel43Layer
