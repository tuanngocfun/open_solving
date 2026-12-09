import WeightedFiberBridge

/-! Weighted local offset tables and a product bound. The arithmetic uses
integer mass units; the denominator is the total local mass. -/
namespace Erdos203.LocalOffsetCaps

open WeightedFiberBridge

abbrev Point := Nat × Nat

def grid (m : Nat) : List Point :=
  (List.range m).flatMap (fun x => (List.range m).map (fun y => (x,y)))

def form (u v m : Nat) (z : Point) : Nat := (u*z.1 + v*z.2)%m

def localMass (m : Nat) (w : Point → Nat) (u v n c : Nat) : Nat :=
  eventMass (grid m) w (fun z => form u v n z == c)

def offsetsOK (m : Nat) (w : Point → Nat) (u v n bound : Nat) : Bool :=
  (List.range n).all (fun c => decide (localMass m w u v n c ≤ bound))

theorem offsetsOK_bounds {m : Nat} {w : Point → Nat} {u v n bound : Nat}
    (h : offsetsOK m w u v n bound = true) {c : Nat} (hc : c < n) :
    localMass m w u v n c ≤ bound :=
  of_decide_eq_true (List.all_eq_true.mp h c (List.mem_range.mpr hc))

private def nu4 (x : Nat) : Nat := if x%4 == 0 then 0 else if x%4 == 2 then 2 else 1
private def nu16 (x : Nat) : Nat := if x%16 == 0 then 0 else if x%16 == 8 then 2 else 1

def w2 (z : Point) : Nat := nu4 (z.1 + 3*z.2) * nu16 (14*z.1 + z.2)

def w3 (z : Point) : Nat :=
  if (z.1 + 2*z.2)%3 == 0 then 0 else
    if (z.1 + 4*z.2)%9 == 0 then 0 else
      if (z.1 + 4*z.2)%3 == 0 then 3 else 2

def oddWeight (q : Nat) (anchors : List Point) (z : Point) : Nat :=
  if anchors.all (fun a => form a.1 a.2 q z != 0) then 1 else 0

/-- A representative of the solution to a+t=c (mod m). -/
def solve (m c t : Nat) : Nat := (c + (m - t%m))%m

theorem solve_spec {m c : Nat} (hm : 0 < m) (hc : c < m) (t : Nat) :
    solve m c t < m ∧ (solve m c t + t)%m = c := by
  refine ⟨Nat.mod_lt _ hm, ?_⟩
  have hsum : (m - t%m) + t%m = m := Nat.sub_add_cancel (Nat.le_of_lt (Nat.mod_lt _ hm))
  have hz : ((m - t%m) + t)%m = 0 := by
    rw [← Nat.add_mod_mod, hsum, Nat.mod_self]
  rw [solve, Nat.mod_add_mod, Nat.add_assoc, ← Nat.add_mod_mod, hz, Nat.add_zero, Nat.mod_eq_of_lt hc]

theorem solve_unique {m c a t : Nat} (hm : 0 < m) (ha : a < m) (h : (a+t)%m = c) :
    a = solve m c t := by
  have hsum : t%m + (m - t%m) = m := Nat.add_sub_of_le (Nat.le_of_lt (Nat.mod_lt _ hm))
  have hz : (t + (m - t%m))%m = 0 := by
    rw [← Nat.mod_add_mod, hsum, Nat.mod_self]
  have he := congrArg (fun x : Nat => (x + (m - t%m))%m) h
  change ((a+t)%m + (m - t%m))%m = solve m c t at he
  rw [Nat.mod_add_mod, Nat.add_assoc, ← Nat.add_mod_mod, hz, Nat.add_zero, Nat.mod_eq_of_lt ha] at he
  exact he

/-- Exact low layer line sum using the free coordinate, in either
normalization. The data checker separately requires one coefficient 1. -/
def normalizedSum (q : Nat) (w : Point → Nat) (u v c : Nat) : Nat :=
  total (List.range q)
    (fun z => if u == 1 then w (solve q c (v*z), z) else w (z, solve q c (u*z)))

/-- Every grid solution to a normalized equation is uniquely indexed
by its free coordinate. This justifies enumerating one point per index. -/
theorem normalized_point_spec {q c : Nat} (hq : 0 < q) (hc : c < q) (s z : Nat) (hz : z < q) :
    let x := solve q c (s*z)
    x < q ∧ z < q ∧ form 1 s q (x,z) = c ∧ form s 1 q (z,x) = c := by
  obtain ⟨hx, he⟩ := solve_spec hq hc (s*z)
  exact ⟨hx, hz, by simpa [form] using he, by simpa [form, Nat.add_comm] using he⟩

theorem normalized_point_complete {q c s : Nat} (hq : 0 < q) {x y : Nat}
    (hx : x < q) (hy : y < q) :
    (form 1 s q (x,y) = c → x = solve q c (s*y)) ∧
    (form s 1 q (x,y) = c → y = solve q c (s*x)) := by
  constructor
  · intro h
    exact solve_unique hq hx (by simpa [form] using h)
  · intro h
    exact solve_unique hq hy (by simpa [form, Nat.add_comm] using h)

def oddOffsetsOK (q : Nat) (anchors : List Point) (u v bound : Nat) : Bool :=
  (u == 1 || v == 1) &&
    (List.range q).all (fun c => decide (normalizedSum q (oddWeight q anchors) u v c ≤ bound))

theorem oddOffsetsOK_bounds {q : Nat} {anchors : List Point} {u v bound : Nat}
    (h : oddOffsetsOK q anchors u v bound = true) {c : Nat} (hc : c < q) :
    normalizedSum q (oddWeight q anchors) u v c ≤ bound := by
  have hall := (Bool.and_eq_true_iff.mp h).2
  exact of_decide_eq_true (List.all_eq_true.mp hall c (List.mem_range.mpr hc))

def product (xs : List α) (f : α → Nat) : Nat :=
  match xs with
  | [] => 1
  | x :: ys => f x * product ys f

/-- Integer scaling for the product of local event masses. Once an event
is expressed as a Cartesian product, offset-uniform bounds multiply. -/
theorem scaled_product_bound (factors : List (Nat × Nat × Nat × Nat))
    (h : ∀ f ∈ factors, f.1 * f.2.1 ≤ f.2.2.1 * f.2.2.2) :
    product factors (fun f => f.1) * product factors (fun f => f.2.1) ≤
    product factors (fun f => f.2.2.1) * product factors (fun f => f.2.2.2) := by
  induction factors with
  | nil => simp [product]
  | cons f fs ih =>
    simp only [product]
    rw [Nat.mul_mul_mul_comm f.1, Nat.mul_mul_mul_comm f.2.2.1]
    exact Nat.mul_le_mul (h f List.mem_cons_self)
      (ih (fun g hg => h g (List.mem_cons_of_mem f hg)))

/-- Uniform digit lifting: above a fixed low cell, choosing either
free digit gives precisely one dependent digit at the next modulus.
The quotient size can be any positive integer. -/
theorem digit_lift_unique {m k c x y : Nat} (hm : 0 < m) (hk : 0 < k)
    (s : Nat) (h : (x + s*y)%m = c%m) (dy : Nat) :
    ∃ dx < k, (x + m*dx + s*(y+m*dy))%(m*k) = c%(m*k) ∧
      ∀ d < k, (x + m*d + s*(y+m*dy))%(m*k) = c%(m*k) → d = dx := by
  let t := (x+s*y)/m + s*dy
  let z := c/m%k
  have hz : z < k := Nat.mod_lt _ hk
  have simp_eq (d : Nat) :
      (x+m*d+s*(y+m*dy))%(m*k) = c%(m*k) ↔ (d+t)%k = z := by
    rw [Nat.mod_mul, Nat.mod_mul (x := c)]
    have r : x+m*d+s*(y+m*dy) = (x+s*y)+m*(d+s*dy) := by
      simp only [Nat.mul_add, ← Nat.mul_assoc, Nat.mul_comm s m]; ac_rfl
    rw [r, Nat.add_mul_mod_self_left, h, Nat.add_mul_div_left _ _ hm]
    constructor
    · intro he
      have hm' := Nat.add_left_cancel he
      have hh := Nat.eq_of_mul_eq_mul_left hm hm'
      simpa [t, z, Nat.add_comm, Nat.add_left_comm, Nat.add_assoc] using hh
    · intro he
      have hh : ((x+s*y)/m+(d+s*dy))%k = c/m%k := by
        simpa [t, z, Nat.add_comm, Nat.add_left_comm, Nat.add_assoc] using he
      rw [hh]
  obtain ⟨hb, hs⟩ := solve_spec hk hz t
  exact ⟨solve k z t, hb, (simp_eq _).mpr hs,
    fun d hd he => solve_unique hk hd ((simp_eq _).mp he)⟩

/-- Translating a line permutes its offsets, rather than changing its
normal. Used to align the deletion anchors before taking all offsets. -/
theorem form_translate (u v n : Nat) (z shift : Point) :
    form u v n (z.1 + shift.1, z.2 + shift.2) =
      (form u v n z + form u v n shift)%n := by
  unfold form
  rw [← Nat.add_mod]
  simp only [Nat.mul_add]
  congr 1
  ac_rfl

private theorem total_append (xs ys : List α) (w : α → Nat) :
    total (xs ++ ys) w = total xs w + total ys w := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih => simp [total, ih, Nat.add_assoc]

private theorem total_times_left (xs : List α) (w : α → Nat) (a : Nat) :
    total xs (fun x => a*w x) = a*total xs w := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih => simp [total, ih, Nat.mul_add]

private theorem total_map (xs : List α) (f : α → β) (w : β → Nat) :
    total (xs.map f) w = total xs (fun x => w (f x)) := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [total, ih]

/-- Exact integer event mass on a Cartesian product, without any
assumption about the local mass distribution or event offsets. -/
theorem cartesian_event_mass (xs : List α) (ys : List β)
    (wx : α → Nat) (wy : β → Nat) (ex : α → Bool) (ey : β → Bool) :
    eventMass (xs.flatMap (fun x => ys.map (fun y => (x,y))))
      (fun z => wx z.1 * wy z.2) (fun z => ex z.1 && ey z.2) =
        eventMass xs wx ex * eventMass ys wy ey := by
  induction xs with
  | nil => simp [eventMass, total]
  | cons x xs ih =>
    unfold eventMass at ih ⊢
    rw [List.flatMap_cons, total_append, total_map, ih]
    simp only [total, Nat.add_mul]
    congr 1
    rw [← total_times_left]
    apply congrArg (total ys)
    funext y
    cases ex x <;> cases ey y <;> simp

#print axioms offsetsOK_bounds
#print axioms solve_spec
#print axioms solve_unique
#print axioms oddOffsetsOK_bounds
#print axioms scaled_product_bound
#print axioms normalized_point_spec
#print axioms normalized_point_complete
#print axioms digit_lift_unique
#print axioms form_translate
#print axioms cartesian_event_mass
end Erdos203.LocalOffsetCaps
