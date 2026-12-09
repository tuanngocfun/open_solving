import PrimeSquarePeeling

/-! The recorded (43, 2) block of the first 43-smooth peeling round. -/
namespace Erdos203.Peel43Layer

set_option exponentiation.threshold 1849

abbrev Row := PrimeSquarePeeling.Row

def digit_congruence := @PrimeSquarePeeling.digit_congruence
def hits_invertibleX := @PrimeSquarePeeling.hits_invertibleX
def hits_invertibleY := @PrimeSquarePeeling.hits_invertibleY

/-- Order and normalized mod-43² slopes independently extracted from the
certified six rows. The first coefficient is one for every row. -/
def rows : List Row :=
  [⟨22189, 22188, 328⟩, ⟨73961, 73960, 1158⟩, ⟨77659, 77658, 1103⟩,
   ⟨96149, 96148, 294⟩, ⟨355009, 88752, 1603⟩, ⟨576889, 96148, 776⟩]

theorem row_count : rows.length = 6 := by decide

abbrev base2 := PrimeSquarePeeling.base2 43
abbrev base3 := PrimeSquarePeeling.base3 43
abbrev rowGraph := PrimeSquarePeeling.rowGraph (by decide : 0 < 43)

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


private theorem few : rows.length < 43 := by rw [row_count]; decide

private theorem small_divisors :
    ∀ i : Fin (43+1), (43*43) % i.val = 0 → i.val = 1 ∨ i.val = 43 := by decide

private def divisor_cases := PrimeSquarePeeling.square_divisor_cases (by decide : 0 < 43) small_divisors

private theorem certified (r : Row) (hr : r ∈ rows) : PrimeSquarePeeling.Certified 43 r := by
  have hp : 1 < r.p := by
    simp only [rows, List.mem_cons, List.not_mem_nil, or_false] at hr
    rcases hr with h | h | h | h | h | h <;> subst r <;> decide
  obtain ⟨_, _, _, hfull, hshort, hslope⟩ := row_arithmetic r hr
  exact ⟨hp, hfull, hshort, hslope⟩

def six_row_digit_lift :=
  PrimeSquarePeeling.row_digit_lift (by decide : 0 < 43) rows few

def power_eq_iff_exponents {g p : Nat} :=
  @PrimeSquarePeeling.power_eq_iff_exponents 43 g p (by decide) divisor_cases

def six_projected_prime_targets_missed :=
  PrimeSquarePeeling.projected_prime_targets_missed (by decide : 0 < 43) divisor_cases rows few certified

/-- For arbitrary lower cells and prime targets, choose a mod-43² cell
that excludes all the listed prime hits for every completion. -/
theorem six_original_prime_targets_missed (x y : Nat) (target : Row → Nat) :
    ∃ X Y : Nat, X < 1849 ∧ Y < 1849 ∧ X % 43 = x % 43 ∧ Y % 43 = y % 43 ∧
      ∀ A B : Nat, A % 1849 = X → B % 1849 = Y →
        ∀ r ∈ rows, (2^A * 3^B) % r.p ≠ target r % r.p :=
  PrimeSquarePeeling.original_prime_targets_missed (by decide : 0 < 43) divisor_cases rows few certified x y target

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
