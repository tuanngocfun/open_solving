import PeelRoundCRT

/-! The remaining prime-square blocks and their assembly with the two
previously verified blocks on the recorded first-round CRT grid. -/
namespace Erdos203.PeelSquareBatch
open PrimeSquarePeeling

set_option exponentiation.threshold 1849

def rows31 : List Row :=
  [⟨15377, 15376, 219⟩, ⟨17299, 17298, 422⟩, ⟨21143, 10571, 257⟩,
   ⟨44207, 22103, 909⟩, ⟨67271, 33635, 411⟩, ⟨69193, 17298, 50⟩,
   ⟨73037, 73036, 122⟩, ⟨74959, 74958, 429⟩, ⟨78803, 78802, 143⟩,
   ⟨86491, 86490, 186⟩, ⟨115321, 57660, 386⟩, ⟨172981, 57660, 72⟩,
   ⟨380557, 11532, 521⟩, ⟨968689, 60543, 159⟩, ⟨3228961, 80724, 608⟩]

def rows37 : List Row :=
  [⟨5477, 5476, 760⟩, ⟨13691, 13690, 730⟩, ⟨30119, 15059, 257⟩,
   ⟨38333, 38332, 510⟩, ⟨65713, 32856, 713⟩, ⟨82141, 82140, 1226⟩,
   ⟨106783, 8214, 24⟩, ⟨197137, 98568, 245⟩, ⟨238207, 79402, 427⟩,
   ⟨566767, 62974, 685⟩, ⟨1182817, 49284, 158⟩]

def rows41 : List Row :=
  [⟨16811, 3362, 426⟩, ⟨20173, 20172, 187⟩, ⟨30259, 30258, 1245⟩,
   ⟨97499, 97498, 114⟩, ⟨117671, 58835, 493⟩, ⟨161377, 40344, 37⟩,
   ⟨218531, 43706, 41⟩, ⟨262237, 87412, 420⟩]

theorem block_counts : rows31.length = 15 ∧ rows37.length = 11 ∧ rows41.length = 8 := by decide

/-- Arithmetic checked per row before invoking the common proof. -/
def rowData (q : Nat) (r : Row) : Prop :=
  1 < r.p ∧ (q*q) ∣ r.e ∧ ¬ ((q*q*q) ∣ r.e) ∧ r.slope < q*q ∧
    (base2 q r)^(q*q) % r.p = 1 ∧ (base2 q r)^q % r.p ≠ 1 ∧
    (base2 q r)^r.slope % r.p = base3 q r

private instance rowDataDecidable (q : Nat) (r : Row) : Decidable (rowData q r) := by
  unfold rowData
  infer_instance

theorem block_arithmetic :
    rows31.all (fun r => decide (rowData 31 r)) = true ∧
    rows37.all (fun r => decide (rowData 37 r)) = true ∧
    rows41.all (fun r => decide (rowData 41 r)) = true := by decide

private theorem certifiedData {q : Nat} {rows : List Row}
    (checked : rows.all (fun r => decide (rowData q r)) = true) :
    ∀ r ∈ rows, Certified q r := by
  intro r hr
  obtain ⟨hp, _, _, _, hfull, hshort, hslope⟩ :=
    of_decide_eq_true (List.all_eq_true.mp checked r hr)
  exact ⟨hp, hfull, hshort, hslope⟩

/-- A local avoidance proof ready to plug into CRT. This interface also
permits other upper powers, provided the local proof is supplied. -/
structure LocalBlock where
  lower : Nat
  upper : Nat
  lower_dvd_upper : lower ∣ upper
  rows : List Row
  lift : ∀ x y : Nat, ∀ target : Nat → Nat,
    ∃ X Y : Nat, X < upper ∧ Y < upper ∧
      X%lower = x%lower ∧ Y%lower = y%lower ∧
      ∀ A B : Nat, A%upper = X → B%upper = Y →
        ∀ r ∈ rows, (2^A * 3^B)%r.p ≠ target r.p % r.p

private def checkedSquare (q : Nat) (hq : 0 < q)
    (small : ∀ i : Fin (q+1), (q*q) % i.val = 0 → i.val = 1 ∨ i.val = q)
    (rows : List Row) (few : rows.length < q)
    (checked : rows.all (fun r => decide (rowData q r)) = true) : LocalBlock where
  lower := q
  upper := q*q
  lower_dvd_upper := Nat.dvd_mul_right q q
  rows := rows
  lift := fun x y target =>
    original_prime_targets_missed hq (square_divisor_cases hq small) rows few
      (certifiedData checked) x y (fun r => target r.p)

def block23 : LocalBlock where
  lower := 23
  upper := 529
  lower_dvd_upper := by decide
  rows := Peel23Layer.rows
  lift := fun x y target =>
    Peel23Layer.twenty_one_original_prime_targets_missed x y (fun r => target r.p)

def block31 : LocalBlock :=
  checkedSquare 31 (by decide) (by decide) rows31
    (by rw [block_counts.1]; decide) block_arithmetic.1

def block37 : LocalBlock :=
  checkedSquare 37 (by decide) (by decide) rows37
    (by rw [block_counts.2.1]; decide) block_arithmetic.2.1

def block41 : LocalBlock :=
  checkedSquare 41 (by decide) (by decide) rows41
    (by rw [block_counts.2.2]; decide) block_arithmetic.2.2

def block43 : LocalBlock where
  lower := 43
  upper := 1849
  lower_dvd_upper := by decide
  rows := Peel43Layer.rows
  lift := fun x y target =>
    Peel43Layer.six_original_prime_targets_missed x y (fun r => target r.p)

/-- Given locally verified lifts, merge them with any additional
pairwise-coprime cells. Preserve the lower residues of every proved
block, and leave the values of all additional cells as requested. -/
theorem assemble_local_blocks
    (blocks : List LocalBlock) (extra : List Nat)
    (coprime : (blocks.map LocalBlock.upper ++ extra).Pairwise (fun a b => a.gcd b = 1))
    (x y : Nat) (target otherX otherY : Nat → Nat) :
    ∃ A B : Nat,
      (∀ n ∈ extra, A%n = otherX n%n ∧ B%n = otherY n%n) ∧
      ∀ d ∈ blocks, A%d.lower = x%d.lower ∧ B%d.lower = y%d.lower ∧
        ∀ r ∈ d.rows, (2^A * 3^B)%r.p ≠ target r.p%r.p := by
  classical
  let X (d : LocalBlock) := Classical.choose (d.lift x y target)
  let Y (d : LocalBlock) := Classical.choose (Classical.choose_spec (d.lift x y target))
  have ok (d : LocalBlock) := Classical.choose_spec (Classical.choose_spec (d.lift x y target))
  let cells := blocks.map (fun d => (d.upper, X d, Y d)) ++
    extra.map (fun n => (n, otherX n, otherY n))
  have moduli : cells.map Prod.fst = blocks.map LocalBlock.upper ++ extra := by
    simp [cells, List.map_map, Function.comp_def]
  have hpair : cells.Pairwise (fun (a b : Nat × Nat × Nat) => a.1.gcd b.1 = 1) := by
    have h : (cells.map Prod.fst).Pairwise (fun a b => a.gcd b = 1) := by
      rwa [moduli]
    exact List.pairwise_map.mp h
  obtain ⟨A,hA⟩ := PeelRoundCRT.crt_many (cells.map (fun c => (c.1,c.2.1)))
    (List.pairwise_map.mpr hpair)
  obtain ⟨B,hB⟩ := PeelRoundCRT.crt_many (cells.map (fun c => (c.1,c.2.2)))
    (List.pairwise_map.mpr hpair)
  have atCell (c : Nat × Nat × Nat) (hc : c ∈ cells) :
      A%c.1 = c.2.1%c.1 ∧ B%c.1 = c.2.2%c.1 :=
    ⟨hA _ (List.mem_map.mpr ⟨c,hc,rfl⟩), hB _ (List.mem_map.mpr ⟨c,hc,rfl⟩)⟩
  refine ⟨A,B,?_,?_⟩
  · intro n hn
    exact atCell (n,otherX n,otherY n) (List.mem_append.mpr
      (Or.inr (List.mem_map.mpr ⟨n,hn,rfl⟩)))
  · intro d hd
    obtain ⟨hX,hY,hx,hy,avoid⟩ := ok d
    change X d < d.upper at hX
    change Y d < d.upper at hY
    obtain ⟨a,b⟩ := atCell (d.upper, X d, Y d) (List.mem_append.mpr
      (Or.inl (List.mem_map.mpr ⟨d,hd,rfl⟩)))
    change A%d.upper = X d%d.upper at a
    change B%d.upper = Y d%d.upper at b
    rw [Nat.mod_eq_of_lt hX] at a
    rw [Nat.mod_eq_of_lt hY] at b
    refine ⟨?_,?_,avoid A B a b⟩
    · rw [← Nat.mod_mod_of_dvd A d.lower_dvd_upper, a]
      exact hx
    · rw [← Nat.mod_mod_of_dvd B d.lower_dvd_upper, b]
      exact hy

def squareBlocks : List LocalBlock := [block23, block31, block37, block41, block43]

/-- Upper moduli of the other nine first-round blocks, in ledger order. -/
def remainingModuli : List Nat :=
  [2^16, 3^9, 5^6, 7^5, 11^3, 13^3, 17^3, 19^3, 29^3]

theorem square_batch_grid_coprime :
    (squareBlocks.map LocalBlock.upper ++ remainingModuli).Pairwise (fun a b => a.gcd b = 1) := by
  decide

theorem square_batch_distinct_rows :
    ((squareBlocks.flatMap (fun d => d.rows)).map Row.p).Nodup := by decide

theorem square_batch_row_count :
    (squareBlocks.flatMap (fun d => d.rows)).length = 61 := by decide

/-- One round-one exponent pair for all five square blocks; no
avoidance claim is made for the other nine blocks whose cells are inputs. -/
theorem actual_round_one_square_batch (x y : Nat) (target otherX otherY : Nat → Nat) :
    ∃ A B : Nat,
      (∀ n ∈ remainingModuli, A%n = otherX n%n ∧ B%n = otherY n%n) ∧
      ∀ d ∈ squareBlocks, A%d.lower = x%d.lower ∧ B%d.lower = y%d.lower ∧
        ∀ r ∈ d.rows, (2^A * 3^B)%r.p ≠ target r.p%r.p :=
  assemble_local_blocks squareBlocks remainingModuli square_batch_grid_coprime x y target otherX otherY

#print axioms block_counts
#print axioms block_arithmetic
#print axioms assemble_local_blocks
#print axioms square_batch_grid_coprime
#print axioms square_batch_distinct_rows
#print axioms square_batch_row_count
#print axioms actual_round_one_square_batch

end Erdos203.PeelSquareBatch
