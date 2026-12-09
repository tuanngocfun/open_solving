import ReversePeeling

/-!
Shared digit-layer argument for normalized rows modulo a prime square.
A lower cell is lifted by choosing two digits modulo the layer prime. A row can rule
out at most one graph, for arbitrary offsets.
-/
namespace Erdos203.PrimeSquarePeeling
open ReversePeeling

/-- Equality mod lower*q forces a normalized equation for the two new digits.
When the lower cell is incompatible there is no hit, and this one-way
implication is still sufficient for peeling. -/
theorem digit_congruence_at {q lower : Nat} (hq : 0 < q) (hlower : 0 < lower)
    (a b x y dx dy c : Nat)
    (hh : (a * (x + lower * dx) + b * (y + lower * dy)) % (lower*q) = c % (lower*q)) :
    (a*dx + b*dy) % q =
      (c/lower + (q - ((a*x + b*y)/lower)%q)) % q := by
  have regroup :
      a * (x + lower*dx) + b * (y + lower*dy) = (a*x + b*y) + lower * (a*dx + b*dy) := by
    simp only [Nat.mul_add, ← Nat.mul_assoc, Nat.mul_comm a lower, Nat.mul_comm b lower]
    omega
  rw [regroup] at hh
  have hd := congrArg (fun t : Nat => t / lower) hh
  simp only [Nat.mod_mul_right_div_self, Nat.add_mul_div_left _ _ hlower] at hd
  let s := (a*x + b*y)/lower
  change (s + (a*dx+b*dy)) % q = c/lower % q at hd
  have cancel : s%q + (q-s%q) = q := by have := Nat.mod_lt s hq; omega
  have hsum := congrArg (fun t : Nat => (t + (q - s%q)) % q) hd
  simp only [Nat.mod_add_mod] at hsum
  have hl : (s + (a*dx+b*dy) + (q - s%q)) % q = (a*dx+b*dy)%q := by
    rw [Nat.add_comm s, Nat.add_assoc]
    have hs : (s + (q - s%q)) % q = 0 := by
      rw [← Nat.mod_add_mod, cancel, Nat.mod_self]
    rw [← Nat.add_mod_mod (a*dx+b*dy) (s + (q - s%q)) q, hs, Nat.add_zero]
  exact hl.symm.trans hsum

/-- Prime-square specialization of the digit carry formula. -/
theorem digit_congruence {q : Nat} (hq : 0 < q)
    (a b x y dx dy c : Nat)
    (hh : (a * (x + q * dx) + b * (y + q * dy)) % (q*q) = c % (q*q)) :
    (a*dx + b*dy) % q =
      (c/q + (q - ((a*x + b*y)/q)%q)) % q :=
  digit_congruence_at hq hq a b x y dx dy c hh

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

private theorem pow_multiple {g p d : Nat} (hd : g^d % p = 1) (k : Nat) :
    g^(d*k) % p = 1%p := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Nat.mul_succ, Nat.pow_add, Nat.mul_mod, ih, hd, Nat.mod_mul_mod, Nat.one_mul]

theorem pow_reduce {g p d : Nat} (hd : g^d % p = 1) (n : Nat) :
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

/-- A factor pair of q² has a factor at most q. Checking small
divisors therefore suffices to certify the only possible periods. -/
theorem square_divisor_cases {q : Nat} (hq : 0 < q)
    (small : ∀ i : Fin (q+1), (q*q) % i.val = 0 → i.val = 1 ∨ i.val = q)
    (d : Nat) (hd : (q*q)%d = 0) : d = q*q ∨ q%d = 0 := by
  by_cases hs : d ≤ q
  · rcases small ⟨d, Nat.lt_succ_of_le hs⟩ hd with h | h
    · change d = 1 at h
      right; rw [h, Nat.mod_one]
    · change d = q at h
      right; simp [h]
  · obtain ⟨j, hj⟩ := Nat.dvd_iff_mod_eq_zero.mpr hd
    have hj' : j ≤ q := by
      by_cases h : j ≤ q
      · exact h
      · have h₁ : q*q < d*q := Nat.mul_lt_mul_of_pos_right (by omega) hq
        have h₂ : d*q ≤ d*j := Nat.mul_le_mul_left d (by omega)
        omega
    have hjd : j ∣ q*q := ⟨d, hj.trans (Nat.mul_comm d j)⟩
    rcases small ⟨j, Nat.lt_succ_of_le hj'⟩ (Nat.dvd_iff_mod_eq_zero.mp hjd) with h | h
    · change j = 1 at h
      left; simpa [h] using hj.symm
    · change j = q at h
      rw [h] at hj
      have hq' := Nat.eq_of_mul_eq_mul_right hq hj
      omega

private theorem nontrivial_power {period lower g p k : Nat}
    (dcase : ∀ d, period % d = 0 → d = period ∨ lower % d = 0) (hp : 1 < p)
    (hfull : g^period % p = 1) (hshort : g^lower % p ≠ 1)
    (hk : 0 < k) (hk' : k < period) : g^k % p ≠ 1 := by
  intro h
  let d := Nat.gcd period k
  have hdk : d ∣ k := Nat.gcd_dvd_right _ _
  have hd' : d < period := Nat.lt_of_le_of_lt (Nat.le_of_dvd hk hdk) hk'
  have hdiv : period % d = 0 := Nat.dvd_iff_mod_eq_zero.mp (Nat.gcd_dvd_left _ _)
  rcases dcase d hdiv with he | he
  · omega
  · obtain ⟨j, hj⟩ := Nat.dvd_iff_mod_eq_zero.mpr he
    have hg : g^d % p = 1 := pow_gcd period k hfull h
    apply hshort
    rw [hj, pow_multiple hg, Nat.mod_eq_of_lt hp]

private theorem strict_powers_distinct {period lower g p a b : Nat}
    (dcase : ∀ d, period % d = 0 → d = period ∨ lower % d = 0) (hp : 1 < p)
    (hfull : g^period % p = 1) (hshort : g^lower % p ≠ 1)
    (hab : a < b) (hb : b < period) : g^a % p ≠ g^b % p := by
  intro h
  have ha' : a + (period-a) = period := by omega
  have hb' : b + (period-a) = period + (b-a) := by omega
  have h' := congrArg (fun t : Nat => (t*g^(period-a))%p) h
  simp only [Nat.mod_mul_mod, ← Nat.pow_add, ha', hb'] at h'
  have hred := pow_reduce hfull (period + (b-a))
  rw [Nat.add_mod_left, Nat.mod_eq_of_lt (by omega : b-a < period)] at hred
  exact nontrivial_power dcase hp hfull hshort (by omega : 0 < b-a)
    (by omega : b-a < period) (hred.symm.trans (h'.symm.trans hfull))

/-- The projected base 2 has exact period given by the finite divisor check: two powers are
equal iff their exponents agree modulo that period. -/
theorem periodic_power_eq_iff_exponents {period lower g p : Nat} (hperiod : 0 < period)
    (dcase : ∀ d, period % d = 0 → d = period ∨ lower % d = 0) (hp : 1 < p)
    (hfull : g^period % p = 1) (hshort : g^lower % p ≠ 1) (a b : Nat) :
    g^a % p = g^b % p ↔ a%period = b%period := by
  rw [pow_reduce hfull a, pow_reduce hfull b]
  constructor
  · intro h
    rcases Nat.lt_trichotomy (a%period) (b%period) with hl | he | hg
    · exact False.elim (strict_powers_distinct dcase hp hfull hshort hl (Nat.mod_lt _ hperiod) h)
    · exact he
    · exact False.elim (strict_powers_distinct dcase hp hfull hshort hg (Nat.mod_lt _ hperiod) h.symm)
  · intro h
    rw [h]

/-- Prime-square specialization retained for the earlier blocks. -/
theorem power_eq_iff_exponents {q g p : Nat} (hq : 0 < q)
    (dcase : ∀ d, (q*q) % d = 0 → d = q*q ∨ q % d = 0) (hp : 1 < p)
    (hfull : g^(q*q) % p = 1) (hshort : g^q % p ≠ 1) (a b : Nat) :
    g^a % p = g^b % p ↔ a%(q*q) = b%(q*q) :=
  periodic_power_eq_iff_exponents (Nat.mul_pos hq hq) dcase hp hfull hshort a b

theorem pow_of_reduced_base (g p n : Nat) :
    (g % p)^n % p = g^n % p := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [Nat.pow_succ, Nat.mul_mod, ih, Nat.mod_mod]


def rowGraph {q : Nat} (hq : 0 < q) (x y : Nat) (offset : Row → Nat) (r : Row) : Graph q :=
  unitGraphX hq r.slope
    ((offset r / q + (q - ((x+r.slope*y)/q)%q)) % q)

/-- Quantifies over every lower exponent cell and every choice of
offsets, not merely over one example or the origin. -/
theorem row_digit_lift {q : Nat} (hq : 0 < q) (rows : List Row) (fewRows : rows.length < q) (x y : Nat) (offset : Row → Nat) :
    ∃ X Y : Nat,
      X < (q*q) ∧ Y < (q*q) ∧ X % q = x % q ∧ Y % q = y % q ∧
      ∀ r ∈ rows, (X + r.slope * Y) % (q*q) ≠ offset r % (q*q) := by
  let graphs := rows.map (rowGraph hq (x%q) (y%q) offset)
  have few : graphs.length < q := by
    simpa only [graphs, List.length_map] using fewRows
  obtain ⟨d, hd⟩ := exists_avoiding_graphs graphs few
  let X := x%q + q*d.1.val
  let Y := y%q + q*d.2.val
  refine ⟨X, Y, ?_, ?_, ?_, ?_, ?_⟩
  · change x%q + q*d.1.val < q*q
    calc
      _ < q + q*d.1.val := Nat.add_lt_add_right (Nat.mod_lt _ hq) _
      _ = q*(d.1.val+1) := by rw [Nat.mul_add, Nat.mul_one, Nat.add_comm]
      _ ≤ q*q := Nat.mul_le_mul_left q d.1.isLt
  · change y%q + q*d.2.val < q*q
    calc
      _ < q + q*d.2.val := Nat.add_lt_add_right (Nat.mod_lt _ hq) _
      _ = q*(d.2.val+1) := by rw [Nat.mul_add, Nat.mul_one, Nat.add_comm]
      _ ≤ q*q := Nat.mul_le_mul_left q d.2.isLt
  · exact appendDigit_mod (Nat.dvd_refl q) _ _ |>.trans (Nat.mod_mod x q)
  · exact appendDigit_mod (Nat.dvd_refl q) _ _ |>.trans (Nat.mod_mod y q)
  · intro r hr hh
    apply hd (rowGraph hq (x%q) (y%q) offset r) (List.mem_map.mpr ⟨r, hr, rfl⟩)
    apply hits_unitGraphX
    have h := digit_congruence hq 1 r.slope
      (x%q) (y%q) d.1.val d.2.val (offset r) (by simpa [X, Y] using hh)
    simpa using h


def base2 (q : Nat) (r : Row) : Nat := (2 : Nat)^(r.e/(q*q)) % r.p
def base3 (q : Nat) (r : Row) : Nat := (3 : Nat)^(r.e/(q*q)) % r.p

structure Certified (q : Nat) (r : Row) : Prop where
  modulus_pos : 1 < r.p
  full : (base2 q r)^(q*q) % r.p = 1
  short : (base2 q r)^q % r.p ≠ 1
  slope_eq : (base2 q r)^r.slope % r.p = base3 q r

private theorem projected_product_as_power {q : Nat} {r : Row} (data : Certified q r) (X Y : Nat) :
    ((base2 q r)^X * (base3 q r)^Y) % r.p = (base2 q r)^(X+r.slope*Y)%r.p := by
  have hslope := data.slope_eq
  rw [Nat.pow_add, Nat.pow_mul]
  rw [← hslope, Nat.mul_mod, pow_of_reduced_base, ← Nat.mul_mod]

/-- The actual projected powers of 2 and 3 avoid all target
residues. Targets outside the projected cyclic subgroup impose no
constraint. Targets inside it are converted to a unique offset class. -/
theorem projected_prime_targets_missed {q : Nat} (hq : 0 < q)
    (dcase : ∀ d, (q*q) % d = 0 → d = q*q ∨ q % d = 0)
    (rows : List Row) (few : rows.length < q) (data : ∀ r ∈ rows, Certified q r)
    (x y : Nat) (target : Row → Nat) :
    ∃ X Y : Nat,
      X < (q*q) ∧ Y < (q*q) ∧ X % q = x % q ∧ Y % q = y % q ∧
      ∀ r ∈ rows, ((base2 q r)^X * (base3 q r)^Y) % r.p ≠ target r := by
  classical
  let offset := fun r : Row =>
    if h : ∃ c : Nat, (base2 q r)^c % r.p = target r then Classical.choose h else 0
  obtain ⟨X, Y, hX, hY, hx, hy, avoid⟩ := row_digit_lift hq rows few x y offset
  refine ⟨X, Y, hX, hY, hx, hy, ?_⟩
  intro r hr hh
  have d := data r hr
  have hpw := projected_product_as_power d X Y
  have hex : ∃ c : Nat, (base2 q r)^c % r.p = target r := ⟨_, hpw.symm.trans hh⟩
  have hc : (base2 q r)^(offset r) % r.p = target r := by
    simpa only [offset, dif_pos hex] using Classical.choose_spec hex
  exact avoid r hr ((power_eq_iff_exponents hq dcase d.modulus_pos d.full d.short _ _).mp (hpw.symm.trans (hh.trans hc.symm)))

private theorem power_projection (q : Nat) (r : Row) (A B : Nat) :
    (((2^A * 3^B) % r.p)^(r.e/(q*q))) % r.p =
      ((base2 q r)^A * (base3 q r)^B) % r.p := by
  rw [pow_of_reduced_base, Nat.mul_pow, ← Nat.pow_mul, ← Nat.pow_mul,
    Nat.mul_comm A (r.e/(q*q)), Nat.mul_comm B (r.e/(q*q)), Nat.pow_mul, Nat.pow_mul]
  unfold base2 base3
  rw [Nat.mul_mod _ _ r.p, ← pow_of_reduced_base (2^(r.e/(q*q))) r.p A,
    ← pow_of_reduced_base (3^(r.e/(q*q))) r.p B, ← Nat.mul_mod]

/-- A local certificate for the original hit predicates. Every
completion of the chosen mod-q² cell avoids all supplied prime targets.
No claim that a CRT completion with the prescribed other coordinates
exists is needed here; that is a separate assembly obligation. -/
theorem original_prime_targets_missed {q : Nat} (hq : 0 < q)
    (dcase : ∀ d, (q*q) % d = 0 → d = q*q ∨ q % d = 0)
    (rows : List Row) (few : rows.length < q) (data : ∀ r ∈ rows, Certified q r)
    (x y : Nat) (target : Row → Nat) :
    ∃ X Y : Nat, X < (q*q) ∧ Y < (q*q) ∧ X % q = x % q ∧ Y % q = y % q ∧
      ∀ A B : Nat, A % (q*q) = X → B % (q*q) = Y →
        ∀ r ∈ rows, (2^A * 3^B) % r.p ≠ target r % r.p := by
  obtain ⟨X, Y, hX, hY, hx, hy, hav⟩ := projected_prime_targets_missed hq dcase rows few data x y
    (fun r => (target r % r.p)^(r.e/(q*q))%r.p)
  refine ⟨X, Y, hX, hY, hx, hy, ?_⟩
  intro A B hA hB r hr hh
  have he : (A+r.slope*B)%(q*q) = (X+r.slope*Y)%(q*q) := by
    rw [Nat.add_mod A, Nat.add_mod X, Nat.mul_mod _ B, Nat.mul_mod _ Y,
      hA, hB, Nat.mod_eq_of_lt hX, Nat.mod_eq_of_lt hY]
  have d := data r hr
  have hpow : ((base2 q r)^A * (base3 q r)^B)%r.p =
      ((base2 q r)^X * (base3 q r)^Y)%r.p := by
    rw [projected_product_as_power d, projected_product_as_power d]
    exact (power_eq_iff_exponents hq dcase d.modulus_pos d.full d.short _ _).mpr he
  apply hav r hr
  rw [← hpow, ← power_projection q, hh]


#print axioms digit_congruence_at
#print axioms digit_congruence
#print axioms hits_invertibleX
#print axioms hits_invertibleY
#print axioms row_digit_lift
#print axioms square_divisor_cases
#print axioms pow_reduce
#print axioms periodic_power_eq_iff_exponents
#print axioms power_eq_iff_exponents
#print axioms projected_prime_targets_missed
#print axioms original_prime_targets_missed

end Erdos203.PrimeSquarePeeling
