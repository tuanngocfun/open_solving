import Std

namespace Erdos203Square

def value (m k l : Nat) := 2^k * 3^l * m + 1

/-- A divisor at least two whose complementary factor is at least as large. -/
def Composite (n : Nat) := ∃ q, 2 ≤ q ∧ q * q ≤ n ∧ q ∣ n

theorem composite_iff_factors (n : Nat) :
    Composite n ↔ ∃ a b, 2 ≤ a ∧ 2 ≤ b ∧ a*b = n := by
  constructor
  · rintro ⟨q, hq, hs, b, rfl⟩
    exact ⟨q, b, hq, Nat.le_trans hq (Nat.le_of_mul_le_mul_left hs (by omega)), rfl⟩
  · rintro ⟨a, b, ha, hb, rfl⟩
    by_cases h : a ≤ b
    · exact ⟨a, ha, Nat.mul_le_mul_left a h, ⟨b, rfl⟩⟩
    · exact ⟨b, hb, Nat.mul_le_mul_right b (by omega), ⟨a, Nat.mul_comm ..⟩⟩

def fits (d m : Nat) := 0 < m ∧ Nat.gcd m 6 = 1 ∧
  ∀ k ≤ d, ∀ l ≤ d, Composite (value m k l)

def least (d m : Nat) := fits d m ∧ ∀ t < m, ¬ fits d t

private def scan (n d : Nat) : Nat → Bool
  | 0 => false
  | f+1 => if d*d > n then false else
      decide (d ∣ n) || scan n (d+1) f

private theorem scan_spec (n d f : Nat) :
    scan n d f = true ↔ ∃ q, d ≤ q ∧ q < d+f ∧ q*q ≤ n ∧ q ∣ n := by
  induction f generalizing d with
  | zero => simp [scan]; omega
  | succ f ih =>
    simp only [scan]
    split
    · simp only [Bool.false_eq_true, false_iff]
      rintro ⟨q, h, _, hq, _⟩
      have := Nat.mul_le_mul h h
      omega
    · rename_i h
      simp only [Bool.or_eq_true, decide_eq_true_eq, ih]
      constructor
      · rintro (hd | ⟨q, h₁, h₂, h₃, h₄⟩)
        · exact ⟨d, by omega, by omega, by omega, hd⟩
        · exact ⟨q, by omega, by omega, h₃, h₄⟩
      · rintro ⟨q, h₁, h₂, h₃, h₄⟩
        by_cases e : q = d
        · exact Or.inl (e ▸ h₄)
        · exact Or.inr ⟨q, by omega, by omega, h₃, h₄⟩

private theorem check_spec (n : Nat) : scan n 2 n = true ↔ Composite n := by
  rw [scan_spec]
  constructor
  · rintro ⟨q, h, _, s, v⟩
    exact ⟨q, h, s, v⟩
  · rintro ⟨q, h, s, v⟩
    have z := Nat.mul_le_mul_left q (show 1 ≤ q by omega)
    simp only [Nat.mul_one] at z
    exact ⟨q, h, by omega, s, v⟩

private def squareTest (d m : Nat) : Bool :=
  decide (0 < m ∧ Nat.gcd m 6 = 1) &&
    (List.range (d+1)).all fun k => (List.range (d+1)).all fun l =>
      scan (value m k l) 2 (value m k l)

private theorem squareTest_spec (d m : Nat) : squareTest d m = true ↔ fits d m := by
  simp [squareTest, fits, List.mem_range, Nat.lt_succ_iff, check_spec, and_assoc]

private theorem restrict_box {c d m : Nat} (le : c ≤ d) (h : fits d m) : fits c m :=
  ⟨h.1, h.2.1, fun k hk l hl => h.2.2 k (Nat.le_trans hk le) l (Nat.le_trans hl le)⟩

-- Reject small prime values before testing the large powers in the full square.
def box (d m : Nat) :=
  squareTest (min 2 d) m && squareTest (min 4 d) m && squareTest d m

theorem box_spec (d m : Nat) : box d m = true ↔ fits d m := by
  simp only [box, Bool.and_eq_true, squareTest_spec]
  exact ⟨fun h => h.2, fun h =>
    ⟨⟨restrict_box (Nat.min_le_right ..) h, restrict_box (Nat.min_le_right ..) h⟩, h⟩⟩

def verify (d m : Nat) : Bool :=
  box d m && (List.range m).all fun t => !box d t

theorem verify_spec (d m : Nat) : verify d m = true ↔ least d m := by
  unfold verify least
  rw [Bool.and_eq_true, box_spec, List.all_eq_true]
  apply and_congr_right
  intro _
  simp only [List.mem_range, Bool.not_eq_true', ← box_spec]
  exact forall_congr' fun t => imp_congr_right fun _ => by cases box d t <;> decide

/-- Bounded witnesses on every square give a single global witness. -/
theorem bounded_iff_global :
    (∃ B, ∀ d, ∃ m ≤ B, fits d m) ↔ (∃ m, ∀ d, fits d m) := by
  constructor
  · rintro ⟨B, hB⟩
    apply Classical.byContradiction
    intro h
    have cutoff (b : Nat) : ∃ d, ∀ m ≤ b, ¬ fits d m := by
      induction b with
      | zero =>
        exact ⟨0, fun m hm hf => by have := hf.1; omega⟩
      | succ b ih =>
        obtain ⟨d, hd⟩ := ih
        have fails : ¬ ∀ t, fits t (b+1) := fun ht => h ⟨b+1, ht⟩
        obtain ⟨t, ht⟩ := Classical.not_forall.mp fails
        refine ⟨max d t, fun m hm hf => ?_⟩
        by_cases small : m ≤ b
        · exact hd m small (restrict_box (Nat.le_max_left ..) hf)
        · have eq : m = b+1 := by omega
          exact ht (eq ▸ restrict_box (Nat.le_max_right ..) hf)
    obtain ⟨d, hd⟩ := cutoff B
    obtain ⟨m, hm, hf⟩ := hB d
    exact hd m hm hf
  · rintro ⟨m, hm⟩
    exact ⟨m, fun d => ⟨m, Nat.le_refl _, hm d⟩⟩

end Erdos203Square
