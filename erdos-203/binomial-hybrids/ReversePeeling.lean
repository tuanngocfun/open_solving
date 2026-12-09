import Std

/-!
# Reverse peeling on finite digit planes

A counting lemma for graphs on a q-by-q layer, the coefficient-one modular
equations that supply such graphs, and a multi-block, multi-round lift.
This is a reusable conditional theorem, not an instantiation for either
the 43- or 47-smooth prime table. No dependency on Mathlib.
-/

namespace Erdos203.ReversePeeling

abbrev Digit (q : Nat) := Fin q × Fin q

/-- A graph in either orientation. A forbidden subset of a graph also fits. -/
inductive Graph (q : Nat) where
  | yOfX (f : Fin q → Fin q)
  | xOfY (f : Fin q → Fin q)

def Graph.Hits (g : Graph q) (d : Digit q) : Prop :=
  match g with
  | .yOfX f => d.2 = f d.1
  | .xOfY f => d.1 = f d.2

private def code (d : Digit q) : Nat := q * d.1.val + d.2.val

private def Graph.codes (g : Graph q) : List Nat :=
  match g with
  | .yOfX f => List.ofFn (fun x => code (x, f x))
  | .xOfY f => List.ofFn (fun y => code (f y, y))

private theorem codes_length (g : Graph q) : g.codes.length = q := by
  cases g <;> simp [Graph.codes]

private theorem code_mem {g : Graph q} {d : Digit q} (h : g.Hits d) :
    code d ∈ g.codes := by
  rcases d with ⟨x,y⟩
  cases g with
  | yOfX f =>
    change y = f x at h
    exact List.mem_ofFn.mpr ⟨x, by rw [h]⟩
  | xOfY f =>
    change x = f y at h
    exact List.mem_ofFn.mpr ⟨y, by rw [h]⟩

private theorem nodup_length_le {xs ys : List Nat} (nd : xs.Nodup)
    (sub : ∀ x ∈ xs, x ∈ ys) : xs.length ≤ ys.length := by
  induction xs generalizing ys with
  | nil => simp
  | cons a xs ih =>
    obtain ⟨fresh, nodup⟩ := List.nodup_cons.mp nd
    have mem := sub a (by simp)
    have le := ih (ys := ys.erase a) nodup (by
      intro x hx
      have ne : x ≠ a := fun e => fresh (e ▸ hx)
      exact (List.mem_erase_of_ne ne).mpr (sub x (by simp [hx])))
    have len := List.length_erase_of_mem mem
    have pos : 0 < ys.length := by
      cases ys <;> simp_all
    simp only [List.length_cons]
    omega

private theorem flat_length (gs : List (Graph q)) :
    (gs.flatMap Graph.codes).length = gs.length * q := by
  induction gs with
  | nil => simp
  | cons g gs ih => simp only [List.flatMap_cons, List.length_append, codes_length, ih, List.length_cons,
      Nat.succ_mul]; omega

/-- Any fewer than q graphs leave a digit pair. The estimate uses q grid
    points per graph, counts duplicates safely, and needs no primality. -/
theorem exists_avoiding_graphs {q : Nat} (gs : List (Graph q)) (few : gs.length < q) :
    ∃ d : Digit q, ∀ g ∈ gs, ¬ g.Hits d := by
  have hq : 0 < q := by omega
  have hlen := Nat.mul_lt_mul_of_pos_right few hq
  rw [← flat_length gs] at hlen
  have gap : ∃ n ∈ List.range (q*q), n ∉ gs.flatMap Graph.codes := by
    apply Classical.byContradiction
    intro h
    have le := nodup_length_le (xs := List.range (q*q)) (ys := gs.flatMap Graph.codes)
      List.nodup_range (fun n hn => Classical.byContradiction fun miss => h ⟨n, hn, miss⟩)
    simp only [List.length_range] at le
    omega
  obtain ⟨n, hn, miss⟩ := gap
  let x : Fin q := ⟨n/q, (Nat.div_lt_iff_lt_mul hq).mpr (List.mem_range.mp hn)⟩
  let y : Fin q := ⟨n%q, Nat.mod_lt n hq⟩
  refine ⟨(x,y), fun g hg hit => miss ?_⟩
  have hcode : code (x,y) = n := Nat.div_add_mod n q
  rw [← hcode]
  exact List.mem_flatMap.mpr ⟨g,hg,code_mem hit⟩

/-- In normalized coordinates a coefficient-one congruence is a single
    graph: solving x + t*y = c (mod q) gives the displayed x-coordinate. -/
private theorem solveUnit {q : Nat} (x : Fin q) (t c : Nat)
    (h : (x.val + t) % q = c) :
    x.val = (c + (q - t%q)) % q := by
  have pos : 0 < q := Nat.lt_of_le_of_lt (Nat.zero_le _) x.isLt
  have h' : (x.val + t%q) % q = c := by rwa [Nat.add_mod_mod]
  have eq := congrArg (fun a => (a + (q - t%q)) % q) h'
  have cancel : t%q + (q - t%q) = q := by have := Nat.mod_lt t pos; omega
  simpa only [Nat.mod_add_mod, Nat.add_assoc, cancel, Nat.add_mod_right,
    Nat.mod_eq_of_lt x.isLt] using eq

def unitGraphX {q : Nat} (hq : 0 < q) (t c : Nat) : Graph q :=
  .xOfY fun y => ⟨(c + (q - (t*y.val)%q)) % q, Nat.mod_lt _ hq⟩

def unitGraphY {q : Nat} (hq : 0 < q) (t c : Nat) : Graph q :=
  .yOfX fun x => ⟨(c + (q - (t*x.val)%q)) % q, Nat.mod_lt _ hq⟩

theorem hits_unitGraphX {q : Nat} (hq : 0 < q) (t c : Nat) (d : Digit q)
    (hit : (d.1.val + t*d.2.val) % q = c) : (unitGraphX hq t c).Hits d :=
  Fin.ext (solveUnit d.1 _ _ hit)

theorem hits_unitGraphY {q : Nat} (hq : 0 < q) (t c : Nat) (d : Digit q)
    (hit : (d.2.val + t*d.1.val) % q = c) : (unitGraphY hq t c).Hits d :=
  Fin.ext (solveUnit d.2 _ _ hit)

/-- Strictness is necessary: all q horizontal graphs cover the grid. -/
theorem parallel_boundary (q : Nat) :
    ∃ gs : List (Graph q), gs.length = q ∧ ∀ d : Digit q, ∃ g ∈ gs, g.Hits d := by
  refine ⟨List.ofFn (fun y : Fin q => Graph.yOfX fun _ => y), List.length_ofFn, ?_⟩
  intro d
  exact ⟨.yOfX (fun _ => d.2), List.mem_ofFn.mpr ⟨d.2, rfl⟩, rfl⟩

/-- Appending any digit at step M preserves every lower modulus m | M.
    For an r-adic layer, take M = r^(j-1). Applied coordinatewise. -/
theorem appendDigit_mod {m M : Nat} (lower : m ∣ M) (base digit : Nat) :
    (base + M*digit) % m = base % m := by
  obtain ⟨t,rfl⟩ := lower
  rw [Nat.mul_assoc, Nat.add_mul_mod_self_left]

/-- An exponent point escapes a family when no listed row hits it. -/
def Avoids (rows : Row → Prop) (hit : Row → X → Prop) (x : X) : Prop :=
  ∀ p, rows p → ¬hit p x

/-- One reverse round: every old row is retained, and any reactivated new
    hit must occur inside one of a short list of graphs on a single block.
    The coordinate lift and its row-level implications are inputs, not
    conclusions: real CRT data must establish them for their specific rows.
    No selection of good digits or assumption that a new escape exists is
    supplied. Different blocks may use different moduli. -/
structure Round (X : Type u) (Y : Type v) (Row : Type w)
    (oldRows newRows : Row → Prop) (oldHit : Row → X → Prop) (newHit : Row → Y → Prop) where
  blocks : Nat
  side : Fin blocks → Nat
  lift : X → ((i : Fin blocks) → Digit (side i)) → Y
  graphs : X → (i : Fin blocks) → List (Graph (side i))
  few : ∀ x i, (graphs x i).length < side i
  retains : ∀ p, oldRows p → newRows p
  stable : ∀ x ds p, oldRows p → newHit p (lift x ds) → oldHit p x
  charged : ∀ x ds p, newRows p → ¬oldRows p → newHit p (lift x ds) →
    ∃ i, ∃ g ∈ graphs x i, g.Hits (ds i)

/-- Pointwise reverse peeling, not just preservation of nonemptiness.
    Any given escaping core point admits a lift escaping the enlarged set. -/
theorem restoreRound {X : Type u} {Y : Type v} {Row : Type w}
    {oldRows newRows : Row → Prop} {oldHit : Row → X → Prop} {newHit : Row → Y → Prop}
    (r : Round X Y Row oldRows newRows oldHit newHit) (x : X)
    (avoid : Avoids oldRows oldHit x) :
    ∃ ds, Avoids newRows newHit (r.lift x ds) := by
  have gap := fun i => exists_avoiding_graphs (r.graphs x i) (r.few x i)
  let ds := fun i => Classical.choose (gap i)
  refine ⟨ds, fun p hp hit => ?_⟩
  by_cases was : oldRows p
  · exact avoid p was (r.stable x ds p was hit)
  · obtain ⟨i,g,hg,hits⟩ := r.charged x ds p hp was hit
    exact Classical.choose_spec (gap i) g hg hits

/-- Run a finite ledger backwards (stage 0 = peeled core). Inputs specify
    only row relations and local witnesses; the escaped point is constructed
    by the previous theorem at each step. The states may vary with the stage. -/
theorem restoreStages {Row : Type u} {State : Nat → Type v}
    (rows : Nat → Row → Prop) (hit : (i : Nat) → Row → State i → Prop)
    (x₀ : State 0) (h₀ : Avoids (rows 0) (hit 0) x₀) (n : Nat)
    (step : ∀ i, i < n → Round (State i) (State (i+1)) Row
        (rows i) (rows (i+1)) (hit i) (hit (i+1))) :
    ∃ x : State n, Avoids (rows n) (hit n) x := by
  induction n with
  | zero => exact ⟨x₀, h₀⟩
  | succ n ih =>
    obtain ⟨x,hx⟩ := ih (fun i hi => step i (Nat.lt_succ_of_lt hi))
    let r := step n (Nat.lt_succ_self n)
    obtain ⟨ds,hs⟩ := restoreRound r x hx
    exact ⟨r.lift x ds, hs⟩

#print axioms exists_avoiding_graphs
#print axioms hits_unitGraphX
#print axioms hits_unitGraphY
#print axioms parallel_boundary
#print axioms appendDigit_mod
#print axioms restoreRound
#print axioms restoreStages

end Erdos203.ReversePeeling
