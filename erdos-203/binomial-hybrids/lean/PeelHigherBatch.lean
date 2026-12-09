import PrimePowerPeeling
import PeelSquareBatch

/-! Checked higher-power blocks on the first-round CRT grid. -/
namespace Erdos203.PeelHigherBatch
open PrimePowerPeeling
open PeelSquareBatch (LocalBlock assemble_local_blocks squareBlocks)

set_option exponentiation.threshold 65536

def SmallPairData (lower upper i : Nat) : Prop :=
  upper%i = 0 → (i = upper ∨ lower%i = 0) ∧
    (upper/i = upper ∨ lower%(upper/i) = 0)

private instance smallPairDecidable (lower upper i : Nat) :
    Decidable (SmallPairData lower upper i) := by
  unfold SmallPairData
  infer_instance

def smallPairCheck (lower upper B : Nat) : Bool :=
  (List.range (B+1)).all (fun i => decide (SmallPairData lower upper i))

private theorem checked_divisors {q lower B : Nat} (hq : 0 < q) (hl : 0 < lower)
    (bound : lower*q < (B+1)*(B+1)) (checked : smallPairCheck lower (lower*q) B = true) :
    ∀ d, (lower*q)%d = 0 → d = lower*q ∨ lower%d = 0 := by
  apply divisor_cases_of_small (Nat.mul_pos hl hq) bound
  intro i
  exact of_decide_eq_true
    (List.all_eq_true.mp checked i.val (List.mem_range.mpr i.isLt))

def rowData (q lower : Nat) (r : PowerRow) : Prop :=
  1 < r.p ∧ (lower*q) ∣ r.e ∧ ¬(lower*q*q ∣ r.e) ∧ r.slope < lower*q ∧
    (generator (lower*q) r)^(lower*q) % r.p = 1 ∧
    (generator (lower*q) r)^lower % r.p ≠ 1 ∧
    (generator (lower*q) r)^r.slope % r.p = companion (lower*q) r

private instance rowDataDecidable (q lower : Nat) (r : PowerRow) :
    Decidable (rowData q lower r) := by
  unfold rowData
  infer_instance

def rowCheck (q lower : Nat) (rows : List PowerRow) : Bool :=
  rows.all (fun r => decide (rowData q lower r))

private theorem checked_rows {q lower : Nat} {rows : List PowerRow}
    (checked : rowCheck q lower rows = true) :
    ∀ r ∈ rows, Certified lower (lower*q) r := by
  intro r hr
  obtain ⟨hp, _, _, _, hfull, hshort, hslope⟩ :=
    of_decide_eq_true (List.all_eq_true.mp checked r hr)
  exact ⟨hp, hfull, hshort, hslope⟩

private def plain (r : PowerRow) : PrimeSquarePeeling.Row := ⟨r.p, r.e, r.slope⟩

def checkedPowerBlock (q lower B : Nat) (hq : 0 < q) (hl : 0 < lower)
    (bound : lower*q < (B+1)*(B+1)) (divisors : smallPairCheck lower (lower*q) B = true)
    (rows : List PowerRow) (few : rows.length < q)
    (checked : rowCheck q lower rows = true) : LocalBlock where
  lower := lower
  upper := lower*q
  lower_dvd_upper := Nat.dvd_mul_right lower q
  rows := rows.map plain
  lift := fun x y target => by
    obtain ⟨X,Y,hX,hY,hx,hy,avoid⟩ :=
      original_targets_missed hq hl (checked_divisors hq hl bound divisors) rows few
        (checked_rows checked) x y target
    refine ⟨X,Y,hX,hY,hx,hy,?_⟩
    intro A C hA hC r hr
    obtain ⟨r',hr',rfl⟩ := List.mem_map.mp hr
    exact avoid A C hA hC r' hr'

def rows29 : List PowerRow := [⟨48779, 48778, 17444, false⟩]

theorem block29_count : rows29.length = 1 := by decide
theorem block29_arithmetic : rowCheck 29 841 rows29 = true := by decide
theorem block29_divisors : smallPairCheck 841 24389 156 = true := by decide

def block29 : LocalBlock :=
  checkedPowerBlock 29 841 156 (by decide) (by decide) (by decide) block29_divisors
    rows29 (by rw [block29_count]; decide) block29_arithmetic

/-- Concrete pilot: the exponent pair misses the actual target at 48779
at every completion, without assuming that target is nonzero. -/
theorem avoid_48779 (x y target : Nat) :
    ∃ X Y : Nat, X < 24389 ∧ Y < 24389 ∧ X%841 = x%841 ∧ Y%841 = y%841 ∧
      ∀ A B : Nat, A%24389 = X → B%24389 = Y →
        (2^A * 3^B)%48779 ≠ target%48779 := by
  obtain ⟨X,Y,hX,hY,hx,hy,avoid⟩ := block29.lift x y (fun _ => target)
  refine ⟨X,Y,hX,hY,hx,hy,?_⟩
  intro A B hA hB
  exact avoid A B hA hB ⟨48779,48778,17444⟩ (by decide)

def rows2 : List PowerRow :=
  [⟨65537, 65536, 55296, true⟩]

theorem block2_count : rows2.length = 1 := by decide
theorem block2_arithmetic : rowCheck 2 32768 rows2 = true := by decide
set_option maxRecDepth 5000 in
theorem block2_divisors : smallPairCheck 32768 65536 256 = true := by decide

def block2 : LocalBlock :=
  checkedPowerBlock 2 32768 256 (by decide) (by decide) (by decide) block2_divisors
    rows2 (by rw [block2_count]; decide) block2_arithmetic

def rows3 : List PowerRow :=
  [⟨39367, 39366, 19674, true⟩, ⟨629857, 78732, 11808, true⟩]

theorem block3_count : rows3.length = 2 := by decide
theorem block3_arithmetic : rowCheck 3 6561 rows3 = true := by decide
theorem block3_divisors : smallPairCheck 6561 19683 140 = true := by decide

def block3 : LocalBlock :=
  checkedPowerBlock 3 6561 140 (by decide) (by decide) (by decide) block3_divisors
    rows3 (by rw [block3_count]; decide) block3_arithmetic

def rows5 : List PowerRow :=
  [⟨62501, 62500, 6984, false⟩, ⟨281251, 93750, 13233, false⟩, ⟨1125001, 93750, 6107, false⟩]

theorem block5_count : rows5.length = 3 := by decide
theorem block5_arithmetic : rowCheck 5 3125 rows5 = true := by decide
theorem block5_divisors : smallPairCheck 3125 15625 125 = true := by decide

def block5 : LocalBlock :=
  checkedPowerBlock 5 3125 125 (by decide) (by decide) (by decide) block5_divisors
    rows5 (by rw [block5_count]; decide) block5_arithmetic

def rows7 : List PowerRow :=
  [⟨168071, 84035, 16114, true⟩]

theorem block7_count : rows7.length = 1 := by decide
theorem block7_arithmetic : rowCheck 7 2401 rows7 = true := by decide
theorem block7_divisors : smallPairCheck 2401 16807 129 = true := by decide

def block7 : LocalBlock :=
  checkedPowerBlock 7 2401 129 (by decide) (by decide) (by decide) block7_divisors
    rows7 (by rw [block7_count]; decide) block7_arithmetic

def rows11 : List PowerRow :=
  [⟨2663, 1331, 59, false⟩, ⟨15973, 5324, 599, false⟩, ⟨34607, 17303, 1285, false⟩,
   ⟨47917, 15972, 257, false⟩, ⟨55903, 55902, 569, false⟩, ⟨79861, 79860, 837, false⟩,
   ⟨130439, 65219, 787, false⟩, ⟨159721, 79860, 946, false⟩, ⟨279511, 93170, 115, false⟩]

theorem block11_count : rows11.length = 9 := by decide
theorem block11_arithmetic : rowCheck 11 121 rows11 = true := by decide
theorem block11_divisors : smallPairCheck 121 1331 36 = true := by decide

def block11 : LocalBlock :=
  checkedPowerBlock 11 121 36 (by decide) (by decide) (by decide) block11_divisors
    rows11 (by rw [block11_count]; decide) block11_arithmetic

def rows13 : List PowerRow :=
  [⟨13183, 13182, 400, false⟩, ⟨35153, 35152, 553, false⟩, ⟨74699, 74698, 42, false⟩,
   ⟨87881, 87880, 1260, false⟩, ⟨101063, 50531, 2188, false⟩, ⟨210913, 17576, 949, true⟩,
   ⟨891983, 63713, 1145, false⟩, ⟨3638233, 79092, 351, false⟩]

theorem block13_count : rows13.length = 8 := by decide
theorem block13_arithmetic : rowCheck 13 169 rows13 = true := by decide
theorem block13_divisors : smallPairCheck 169 2197 46 = true := by decide

def block13 : LocalBlock :=
  checkedPowerBlock 13 169 46 (by decide) (by decide) (by decide) block13_divisors
    rows13 (by rw [block13_count]; decide) block13_arithmetic

def rows17 : List PowerRow :=
  [⟨353737, 58956, 4874, false⟩]

theorem block17_count : rows17.length = 1 := by decide
theorem block17_arithmetic : rowCheck 17 289 rows17 = true := by decide
theorem block17_divisors : smallPairCheck 289 4913 70 = true := by decide

def block17 : LocalBlock :=
  checkedPowerBlock 17 289 70 (by decide) (by decide) (by decide) block17_divisors
    rows17 (by rw [block17_count]; decide) block17_arithmetic

def rows19 : List PowerRow :=
  [⟨27437, 27436, 6089, false⟩, ⟨164617, 13718, 6833, false⟩]

theorem block19_count : rows19.length = 2 := by decide
theorem block19_arithmetic : rowCheck 19 361 rows19 = true := by decide
theorem block19_divisors : smallPairCheck 361 6859 82 = true := by decide

def block19 : LocalBlock :=
  checkedPowerBlock 19 361 82 (by decide) (by decide) (by decide) block19_divisors
    rows19 (by rw [block19_count]; decide) block19_arithmetic

/-- All fourteen first-round blocks now supply local avoidance proofs. -/
def firstRoundBlocks : List LocalBlock :=
  [block2, block3, block5, block7, block11, block13, block17, block19,
   block29] ++ squareBlocks

theorem first_round_grid_coprime :
    (firstRoundBlocks.map LocalBlock.upper).Pairwise (fun a b => a.gcd b = 1) := by decide

theorem first_round_distinct_rows :
    ((firstRoundBlocks.flatMap (fun d => d.rows)).map PrimeSquarePeeling.Row.p).Nodup := by decide

theorem first_round_row_count :
    (firstRoundBlocks.flatMap (fun d => d.rows)).length = 89 := by decide

/-- No external cell choices remain: one exponent pair preserves
all fourteen lower residues and avoids every prime charged to the
recorded first round, for arbitrary targets. -/
theorem actual_first_round_avoids (x y : Nat) (target : Nat → Nat) :
    ∃ A B : Nat, ∀ d ∈ firstRoundBlocks,
      A%d.lower = x%d.lower ∧ B%d.lower = y%d.lower ∧
      ∀ r ∈ d.rows, (2^A * 3^B)%r.p ≠ target r.p%r.p := by
  have h : (firstRoundBlocks.map LocalBlock.upper ++ []).Pairwise
      (fun (a b : Nat) => a.gcd b = 1) := by simpa using first_round_grid_coprime
  obtain ⟨A,B,_,avoid⟩ := assemble_local_blocks firstRoundBlocks [] h x y target (fun _ => 0) (fun _ => 0)
  exact ⟨A,B,avoid⟩

#print axioms block29_count
#print axioms block29_arithmetic
#print axioms block29_divisors
#print axioms avoid_48779
#print axioms block2_count
#print axioms block2_arithmetic
#print axioms block2_divisors
#print axioms block3_count
#print axioms block3_arithmetic
#print axioms block3_divisors
#print axioms block5_count
#print axioms block5_arithmetic
#print axioms block5_divisors
#print axioms block7_count
#print axioms block7_arithmetic
#print axioms block7_divisors
#print axioms block11_count
#print axioms block11_arithmetic
#print axioms block11_divisors
#print axioms block13_count
#print axioms block13_arithmetic
#print axioms block13_divisors
#print axioms block17_count
#print axioms block17_arithmetic
#print axioms block17_divisors
#print axioms block19_count
#print axioms block19_arithmetic
#print axioms block19_divisors
#print axioms first_round_grid_coprime
#print axioms first_round_distinct_rows
#print axioms first_round_row_count
#print axioms actual_first_round_avoids
end Erdos203.PeelHigherBatch
