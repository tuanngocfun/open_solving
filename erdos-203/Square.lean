import Arithmetic

namespace Erdos203Square

theorem square_minima :
    least 0 5 ∧ least 1 19 ∧ least 2 109 ∧ least 3 439 ∧
    least 4 1301 ∧ least 5 9403 ∧ least 6 23731 ∧ least 7 191629 ∧ least 8 427771 ∧ least 9 645529 := by
  simp only [← verify_spec]
  native_decide

private theorem empty_tenth :
    (List.range 1000001).all (fun m => !box 10 m) = true := by native_decide

theorem beyond_million (m : Nat) (h : fits 10 m) : 1000000 < m := by
  apply Classical.byContradiction
  intro hn
  have hmem : m ∈ List.range 1000001 := List.mem_range.mpr (by omega)
  have neg := List.all_eq_true.mp empty_tenth m hmem
  simp [((box_spec 10 m).mpr h)] at neg

theorem global_lower_bound (m : Nat) (pos : 0 < m) (cop : m.gcd 6 = 1)
    (h : ∀ k l, Composite (value m k l)) : 1000000 < m :=
  beyond_million m ⟨pos, cop, fun k _ l _ => h k l⟩

#print axioms global_lower_bound
#print axioms square_minima
end Erdos203Square
