import PrimeSquarePeeling

/-! The recorded (23, 2) block of the first 43-smooth peeling round. -/
namespace Erdos203.Peel23Layer

set_option exponentiation.threshold 529

abbrev Row := PrimeSquarePeeling.Row

/-- Exact start-of-round rows whose joint orders are divisible by 23². -/
def rows : List Row :=
  [⟨12697, 3174, 374⟩, ⟨14813, 14812, 207⟩, ⟨17987, 17986, 184⟩,
   ⟨27509, 27508, 422⟩, ⟨31741, 31740, 115⟩, ⟨33857, 33856, 109⟩,
   ⟨41263, 13754, 158⟩, ⟨52901, 52900, 311⟩, ⟨53959, 53958, 174⟩,
   ⟨68771, 68770, 220⟩, ⟨69829, 23276, 47⟩, ⟨88873, 22218, 296⟩,
   ⟨90989, 90988, 110⟩, ⟨100511, 50255, 199⟩, ⟨126961, 63480, 127⟩,
   ⟨163991, 81995, 284⟩, ⟨165049, 82524, 375⟩, ⟨393577, 49197, 24⟩,
   ⟨457057, 76176, 378⟩, ⟨571321, 95220, 330⟩, ⟨2945473, 46023, 372⟩]

theorem row_count : rows.length = 21 := by decide

abbrev base2 := PrimeSquarePeeling.base2 23
abbrev base3 := PrimeSquarePeeling.base3 23

/-- Finite checks on the represented rows. The two power tests certify
the period-529 certificate for the projected 2; the final test checks
the actual projected 3 coefficient, not just its slope modulo 23. -/
theorem row_arithmetic :
    ∀ r ∈ rows, 529 ∣ r.e ∧ ¬ (529*23 ∣ r.e) ∧ r.slope < 529 ∧
      (base2 r)^529 % r.p = 1 ∧ (base2 r)^23 % r.p ≠ 1 ∧
      (base2 r)^r.slope % r.p = base3 r := by
  intro r hr
  simp only [rows, List.mem_cons, List.not_mem_nil, or_false] at hr
  rcases hr with h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h <;> subst r <;> decide


private theorem few : rows.length < 23 := by rw [row_count]; decide

private theorem small_divisors :
    ∀ i : Fin (23+1), (23*23) % i.val = 0 → i.val = 1 ∨ i.val = 23 := by decide

private def divisor_cases := PrimeSquarePeeling.square_divisor_cases (by decide : 0 < 23) small_divisors

private theorem certified (r : Row) (hr : r ∈ rows) : PrimeSquarePeeling.Certified 23 r := by
  have hp : 1 < r.p := by
    simp only [rows, List.mem_cons, List.not_mem_nil, or_false] at hr
    rcases hr with h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h <;> subst r <;> decide
  obtain ⟨_, _, _, hfull, hshort, hslope⟩ := row_arithmetic r hr
  exact ⟨hp, hfull, hshort, hslope⟩

def twenty_one_row_digit_lift :=
  PrimeSquarePeeling.row_digit_lift (by decide : 0 < 23) rows few

def power_eq_iff_exponents {g p : Nat} :=
  @PrimeSquarePeeling.power_eq_iff_exponents 23 g p (by decide) divisor_cases

def twenty_one_projected_prime_targets_missed :=
  PrimeSquarePeeling.projected_prime_targets_missed (by decide : 0 < 23) divisor_cases rows few certified

/-- For arbitrary lower cells and prime targets, choose a mod-23² cell
that excludes all the listed prime hits for every completion. -/
theorem twenty_one_original_prime_targets_missed (x y : Nat) (target : Row → Nat) :
    ∃ X Y : Nat, X < 529 ∧ Y < 529 ∧ X % 23 = x % 23 ∧ Y % 23 = y % 23 ∧
      ∀ A B : Nat, A % 529 = X → B % 529 = Y →
        ∀ r ∈ rows, (2^A * 3^B) % r.p ≠ target r % r.p :=
  PrimeSquarePeeling.original_prime_targets_missed (by decide : 0 < 23) divisor_cases rows few certified x y target

#print axioms row_count
#print axioms row_arithmetic
#print axioms twenty_one_row_digit_lift
#print axioms power_eq_iff_exponents
#print axioms twenty_one_projected_prime_targets_missed
#print axioms twenty_one_original_prime_targets_missed
end Erdos203.Peel23Layer
