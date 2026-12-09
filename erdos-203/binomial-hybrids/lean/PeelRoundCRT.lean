import Peel23Layer
import Peel43Layer

/-! CRT assembly for the two recorded digit-layer blocks. -/
namespace Erdos203.PeelRoundCRT

private theorem bezout (m n : Nat) :
    ∃ u v : Int, u*(m : Int) + v*(n : Int) = (Nat.gcd m n : Int) := by
  induction m using Nat.strongRecOn generalizing n with
  | ind m ih =>
    by_cases hm : m = 0
    · subst m
      exact ⟨0, 1, by simp⟩
    · obtain ⟨a,b,hab⟩ := ih (n%m) (Nat.mod_lt _ (by omega)) m
      refine ⟨b - a*(n/m : Nat), a, ?_⟩
      rw [Nat.gcd_rec, ← hab, Int.ofNat_emod, Int.emod_def, Int.ofNat_ediv]
      rw [Int.sub_mul, Int.mul_sub]
      have ht : a * (↑m * (↑n / ↑m)) = a * (↑n / ↑m) * ↑m := by ac_rfl
      rw [ht]
      omega

/-- Two arbitrary natural residue classes at coprime moduli have a
common nonnegative representative. This uses proved Bézout, not an
assumed inverse or a finite exhaustive search. -/
theorem crt_pair (m n a b : Nat) (coprime : m.gcd n = 1) :
    ∃ t : Nat, t%m = a%m ∧ t%n = b%n := by
  by_cases hm : m = 0
  · subst m
    simp at coprime
    subst n
    exact ⟨a, rfl, by simp [Nat.mod_one]⟩
  by_cases hn : n = 0
  · subst n
    simp at coprime
    subst m
    exact ⟨b, by simp [Nat.mod_one], rfl⟩
  obtain ⟨u,v,huv⟩ := bezout m n
  rw [coprime] at huv
  let z : Int := ↑a*(v*↑n) + ↑b*(u*↑m)
  have zl : z = ↑a + ↑m*(↑b*u - ↑a*u) := by
    have hv : v*↑n = 1 - u*↑m := by omega
    simp only [z, hv, Int.mul_sub, Int.mul_one]
    have ha : (↑m : Int)*(↑a*u) = ↑a*(u*↑m) := by ac_rfl
    have hb : (↑m : Int)*(↑b*u) = ↑b*(u*↑m) := by ac_rfl
    rw [ha, hb]
    omega
  have zr : z = ↑b + ↑n*(↑a*v - ↑b*v) := by
    have hu : u*↑m = 1 - v*↑n := by omega
    simp only [z, hu, Int.mul_sub, Int.mul_one]
    have ha : (↑n : Int)*(↑a*v) = ↑a*(v*↑n) := by ac_rfl
    have hb : (↑n : Int)*(↑b*v) = ↑b*(v*↑n) := by ac_rfl
    rw [ha, hb]
    omega
  let t := (z % ((m : Int)*(n : Int))).toNat
  have ht : (t : Int) = z % ((m : Int)*(n : Int)) := by
    apply Int.toNat_of_nonneg
    exact Int.emod_nonneg z (Int.ne_of_gt (Int.mul_pos (by omega) (by omega)))
  refine ⟨t, ?_, ?_⟩
  · apply Int.ofNat_inj.mp
    rw [Int.ofNat_emod, Int.ofNat_emod, ht,
      Int.emod_emod_of_dvd z (show (m : Int) ∣ (m : Int)*(n : Int) from ⟨n,rfl⟩),
      zl, Int.add_mul_emod_self_left]
  · apply Int.ofNat_inj.mp
    rw [Int.ofNat_emod, Int.ofNat_emod, ht,
      Int.emod_emod_of_dvd z (show (n : Int) ∣ (m : Int)*(n : Int) from
        ⟨m, Int.mul_comm _ _⟩), zr, Int.add_mul_emod_self_left]

/-- The product of the modulus coordinates of (modulus, residue) pairs. -/
def modulusProduct : List (Nat × Nat) → Nat
  | [] => 1
  | c :: cs => c.1 * modulusProduct cs

private theorem gcd_product (m : Nat) (cs : List (Nat × Nat))
    (h : ∀ c ∈ cs, m.gcd c.1 = 1) : m.gcd (modulusProduct cs) = 1 := by
  induction cs with
  | nil => simp [modulusProduct]
  | cons c cs ih =>
    change m.gcd (c.1 * modulusProduct cs) = 1
    rw [Nat.gcd_mul_right_right_of_gcd_eq_one (h c List.mem_cons_self)]
    exact ih (fun r hr => h r (List.mem_cons_of_mem c hr))

private theorem member_dvd_product (cs : List (Nat × Nat)) (c : Nat × Nat)
    (hc : c ∈ cs) : c.1 ∣ modulusProduct cs := by
  induction cs with
  | nil => simp at hc
  | cons a cs ih =>
    rcases List.mem_cons.mp hc with h | h
    · subst a
      exact Nat.dvd_mul_right _ _
    · exact Nat.dvd_trans (ih h) (Nat.dvd_mul_left _ _)

/-- A finite list of pairwise-coprime moduli can all be prescribed.
Residues may be unnormalized. -/
theorem crt_many (cs : List (Nat × Nat))
    (hc : cs.Pairwise (fun a b => a.1.gcd b.1 = 1)) :
    ∃ t : Nat, ∀ c ∈ cs, t%c.1 = c.2%c.1 := by
  induction cs with
  | nil => exact ⟨0, by simp⟩
  | cons c cs ih =>
    obtain ⟨heads, tail⟩ := List.pairwise_cons.mp hc
    obtain ⟨s, hs⟩ := ih tail
    obtain ⟨t, ht, hs'⟩ := crt_pair c.1 (modulusProduct cs) c.2 s (gcd_product c.1 cs heads)
    refine ⟨t, fun r hr => ?_⟩
    rcases List.mem_cons.mp hr with h | h
    · simpa [h] using ht
    · have hd := member_dvd_product cs r h
      calc
        t%r.1 = t%(modulusProduct cs)%r.1 := (Nat.mod_mod_of_dvd t hd).symm
        _ = s%(modulusProduct cs)%r.1 := congrArg (fun a => a%r.1) hs'
        _ = r.2%r.1 := (Nat.mod_mod_of_dvd s hd).trans (hs r h)

/-- Preserve an arbitrary remainder modulo the combined modulus of all
untouched coordinates while prescribing both new digit cells. -/
theorem assemble23and43 (M old a23 a43 : Nat) (other : M.gcd (529*1849) = 1) :
    ∃ t : Nat, t%M = old%M ∧ t%529 = a23%529 ∧ t%1849 = a43%1849 := by
  obtain ⟨b,h23,h43⟩ := crt_pair 529 1849 a23 a43 (by decide)
  obtain ⟨t,hM,hb⟩ := crt_pair M (529*1849) old b other
  refine ⟨t,hM,?_,?_⟩
  · have h := congrArg (fun x => x%529) hb
    simpa only [Nat.mod_mul_right_mod, h23] using h
  · have h := congrArg (fun x => x%1849) hb
    rw [Nat.mul_comm 529 1849] at h
    simpa only [Nat.mod_mul_right_mod, h43] using h

/--
Assemble both digit layers into one exponent pair. Both original hit
predicates are avoided for arbitrary, independently specified targets.
The resulting exponents preserve the two lower residues and everything
prescribed independently modulo the coprime aggregate modulus M.
-/
theorem avoid23and43_with_remainder (M x y otherX otherY : Nat) (other : M.gcd (529*1849) = 1)
    (target23 : Peel23Layer.Row → Nat) (target43 : Peel43Layer.Row → Nat) :
    ∃ A B : Nat,
      A%M = otherX%M ∧ B%M = otherY%M ∧
      A%23 = x%23 ∧ B%23 = y%23 ∧ A%43 = x%43 ∧ B%43 = y%43 ∧
      (∀ r ∈ Peel23Layer.rows, (2^A*3^B)%r.p ≠ target23 r%r.p) ∧
      (∀ r ∈ Peel43Layer.rows, (2^A*3^B)%r.p ≠ target43 r%r.p) := by
  obtain ⟨X23,Y23,hX23,hY23,x23,y23,avoid23⟩ :=
    Peel23Layer.twenty_one_original_prime_targets_missed x y target23
  obtain ⟨X43,Y43,hX43,hY43,x43,y43,avoid43⟩ :=
    Peel43Layer.six_original_prime_targets_missed x y target43
  obtain ⟨A,aM,a23,a43⟩ := assemble23and43 M otherX X23 X43 other
  obtain ⟨B,bM,b23,b43⟩ := assemble23and43 M otherY Y23 Y43 other
  rw [Nat.mod_eq_of_lt hX23] at a23
  rw [Nat.mod_eq_of_lt hY23] at b23
  rw [Nat.mod_eq_of_lt hX43] at a43
  rw [Nat.mod_eq_of_lt hY43] at b43
  refine ⟨A,B,aM,bM,?_,?_,?_,?_,avoid23 A B a23 b23,avoid43 A B a43 b43⟩
  · rw [← x23, ← a23]; exact (Nat.mod_mul_right_mod A 23 23).symm
  · rw [← y23, ← b23]; exact (Nat.mod_mul_right_mod B 23 23).symm
  · rw [← x43, ← a43]; exact (Nat.mod_mul_right_mod A 43 43).symm
  · rw [← y43, ← b43]; exact (Nat.mod_mul_right_mod B 43 43).symm

/-- Specialization leaving the other coordinates unchanged. -/
theorem avoid23and43 (M x y : Nat) (other : M.gcd (529*1849) = 1)
    (target23 : Peel23Layer.Row → Nat) (target43 : Peel43Layer.Row → Nat) :
    ∃ A B : Nat,
      A%M = x%M ∧ B%M = y%M ∧
      A%23 = x%23 ∧ B%23 = y%23 ∧ A%43 = x%43 ∧ B%43 = y%43 ∧
      (∀ r ∈ Peel23Layer.rows, (2^A*3^B)%r.p ≠ target23 r%r.p) ∧
      (∀ r ∈ Peel43Layer.rows, (2^A*3^B)%r.p ≠ target43 r%r.p) :=
  avoid23and43_with_remainder M x y x y other target23 target43

/-- Combine the two actual prime blocks with any list of independently
chosen other cells. Each triple is (modulus, first residue, second residue).
This is an assembly theorem; it does not say that other cells avoid their
own prime targets. -/
theorem avoid23and43_with_other_cells (x y : Nat) (cells : List (Nat × Nat × Nat))
    (disjoint : cells.Pairwise (fun a b => a.1.gcd b.1 = 1))
    (other : ∀ c ∈ cells, (529*1849).gcd c.1 = 1)
    (target23 : Peel23Layer.Row → Nat) (target43 : Peel43Layer.Row → Nat) :
    ∃ A B : Nat,
      (∀ c ∈ cells, A%c.1 = c.2.1%c.1 ∧ B%c.1 = c.2.2%c.1) ∧
      A%23 = x%23 ∧ B%23 = y%23 ∧ A%43 = x%43 ∧ B%43 = y%43 ∧
      (∀ r ∈ Peel23Layer.rows, (2^A*3^B)%r.p ≠ target23 r%r.p) ∧
      (∀ r ∈ Peel43Layer.rows, (2^A*3^B)%r.p ≠ target43 r%r.p) := by
  let xs := cells.map (fun c => (c.1,c.2.1))
  let ys := cells.map (fun c => (c.1,c.2.2))
  have hx : xs.Pairwise (fun a b => a.1.gcd b.1 = 1) := List.pairwise_map.mpr disjoint
  have hy : ys.Pairwise (fun a b => a.1.gcd b.1 = 1) := List.pairwise_map.mpr disjoint
  obtain ⟨X,hX⟩ := crt_many xs hx
  obtain ⟨Y,hY⟩ := crt_many ys hy
  have hg : (modulusProduct xs).gcd (529*1849) = 1 := by
    rw [Nat.gcd_comm]
    apply gcd_product
    intro c h
    obtain ⟨raw, hr, rfl⟩ := List.mem_map.mp h
    exact other raw hr
  obtain ⟨A,B,ha,hb,h23x,h23y,h43x,h43y,ha23,ha43⟩ :=
    avoid23and43_with_remainder (modulusProduct xs) x y X Y hg target23 target43
  refine ⟨A,B,?_,h23x,h23y,h43x,h43y,ha23,ha43⟩
  intro c hc
  have mx : (c.1,c.2.1) ∈ xs := List.mem_map.mpr ⟨c,hc,rfl⟩
  have my : (c.1,c.2.2) ∈ ys := List.mem_map.mpr ⟨c,hc,rfl⟩
  have hd : c.1 ∣ modulusProduct xs := member_dvd_product xs _ mx
  have same (a b : Nat) (h : a%(modulusProduct xs) = b%(modulusProduct xs)) :
      a%c.1 = b%c.1 := by
    have eq := congrArg (fun k => k%c.1) h
    simpa only [Nat.mod_mod_of_dvd _ hd] using eq
  exact ⟨(same A X ha).trans (hX _ mx), (same B Y hb).trans (hY _ my)⟩

/-- Upper modulus of each other block in the first recorded round.
The two local blocks instantiated above (23² and 43²) are excluded. -/
def otherRoundOneModuli : List Nat :=
  [2^16, 3^9, 5^6, 7^5, 11^3, 13^3, 17^3, 19^3, 29^3, 31^2, 37^2, 41^2]

theorem other_round_one_coprime : otherRoundOneModuli.Pairwise (fun a b => a.gcd b = 1) := by
  decide

theorem other_round_one_coprime_to_23_and_43 (m : Nat) (hm : m ∈ otherRoundOneModuli) :
    (529*1849).gcd m = 1 := by
  have h : otherRoundOneModuli.all (fun n => (529*1849).gcd n == 1) = true := by decide
  exact beq_iff_eq.mp (List.all_eq_true.mp h m hm)

/-- Insert the two proved blocks into the actual round-one CRT grid;
the other twelve upper cells remain arbitrary inputs. -/
theorem actual_round_one_grid (x y : Nat) (otherX otherY : Nat → Nat)
    (target23 : Peel23Layer.Row → Nat) (target43 : Peel43Layer.Row → Nat) :
    ∃ A B : Nat,
      (∀ m ∈ otherRoundOneModuli, A%m = otherX m%m ∧ B%m = otherY m%m) ∧
      A%23 = x%23 ∧ B%23 = y%23 ∧ A%43 = x%43 ∧ B%43 = y%43 ∧
      (∀ r ∈ Peel23Layer.rows, (2^A*3^B)%r.p ≠ target23 r%r.p) ∧
      (∀ r ∈ Peel43Layer.rows, (2^A*3^B)%r.p ≠ target43 r%r.p) := by
  let cells := otherRoundOneModuli.map (fun n => (n,otherX n,otherY n))
  have hpair : cells.Pairwise (fun a b => a.1.gcd b.1 = 1) :=
    List.pairwise_map.mpr other_round_one_coprime
  have hco : ∀ c ∈ cells, (529*1849).gcd c.1 = 1 := by
    intro c hc
    obtain ⟨n,hn,rfl⟩ := List.mem_map.mp hc
    exact other_round_one_coprime_to_23_and_43 n hn
  obtain ⟨A,B,hor,hx23,hy23,hx43,hy43,hav23,hav43⟩ :=
    avoid23and43_with_other_cells x y cells hpair hco target23 target43
  refine ⟨A,B,?_,hx23,hy23,hx43,hy43,hav23,hav43⟩
  intro m hm
  exact hor (m,otherX m,otherY m) (List.mem_map.mpr ⟨m,hm,rfl⟩)

#print axioms crt_pair
#print axioms crt_many
#print axioms assemble23and43
#print axioms avoid23and43_with_remainder
#print axioms avoid23and43
#print axioms avoid23and43_with_other_cells
#print axioms other_round_one_coprime
#print axioms other_round_one_coprime_to_23_and_43
#print axioms actual_round_one_grid
end Erdos203.PeelRoundCRT
