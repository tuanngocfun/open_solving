import LocalOffsetCaps
import Smooth43FiberCaps

/-! The common complementary strategy, with checked low-layer line caps
and exact scaling for each primary factor. -/
namespace Erdos203.Smooth43PrimaryCaps

open LocalOffsetCaps Smooth43FiberCaps SurvivorPeriods WeightedFiberBridge

def anchors (q : Nat) : List Point :=
  match q with
  | 5 => [(1,3)]
  | 7 => [(1,5)]
  | 11 => [(1,8), (1,6)]
  | 13 => [(1,4), (1,10)]
  | 17 => [(1,11), (1,8)]
  | 19 => [(1,13), (1,9)]
  | 23 => [(1,19), (1,18)]
  | 29 => [(1,21), (1,26)]
  | 31 => [(1,30), (1,21)]
  | 37 => [(1,13), (1,22)]
  | 41 => [(1,31), (1,1)]
  | _ => []

def lowSide (q : Nat) : Nat := if q == 2 then 16 else if q == 3 then 9 else q

def lowWeight (q : Nat) : Point → Nat :=
  if q == 2 then w2 else if q == 3 then w3 else oddWeight q (anchors q)

def lowTotal (q : Nat) : Nat :=
  if q == 2 then 256 else if q == 3 then 108 else
    if q == 5 || q == 7 then q*(q-1) else (q-1)*(q-1)

structure Profile where
  q : Nat
  m : Nat
  u : Nat
  v : Nat
  maxMass : Nat

def localTable (a : Profile) (c : Nat) : Nat :=
  if a.q < 5 then localMass (lowSide a.q) (lowWeight a.q) a.u a.v a.m c
  else normalizedSum a.m (lowWeight a.q) a.u a.v c

def Profile.check (a : Profile) : Bool :=
  (0 < a.m) && (a.u == 1 || a.v == 1) &&
    (List.range a.m).all (fun c => decide (localTable a c ≤ a.maxMass))

structure CertifiedProfile where
  data : Profile
  checked : data.check = true

theorem local_offset_bound (s : CertifiedProfile) (c : Nat) (hc : c < s.data.m) :
    localTable s.data c ≤ s.data.maxMass := by
  have h := s.checked
  simp only [Profile.check, Bool.and_eq_true, decide_eq_true_eq] at h
  exact of_decide_eq_true (List.all_eq_true.mp h.2 c (List.mem_range.mpr hc))

structure Factor where
  low : CertifiedProfile
  exponent : Nat
  u : Nat
  v : Nat

def Factor.q (f : Factor) : Nat := f.low.data.q
def Factor.modulus (f : Factor) : Nat := f.q^f.exponent
def Factor.num (f : Factor) : Nat := f.low.data.maxMass
def Factor.den (f : Factor) : Nat := lowTotal f.q * (f.modulus/f.low.data.m)

def modPow (a e p : Nat) : Nat := powModBits a p 17 e

def Factor.check (f : Factor) (r : PeriodRow) : Bool :=
  let q := f.q
  let d := f.modulus
  let m := f.low.data.m
  let a := modPow 2 (r.e/d) r.p
  let b := modPow 3 (r.e/d) r.p
  let (g,h,l) := if f.u == 1 then (a,b,f.v) else (b,a,f.u)
  (q > 1) && (0 < f.exponent) && (r.e % d == 0) && (0 < d) && (0 < f.den) &&
    (m == min (lowSide q) d) && (d % m == 0) &&
    (f.u == 1 || f.v == 1) && (f.u < d) && (f.v < d) &&
    (f.u % m == f.low.data.u) && (f.v % m == f.low.data.v) &&
    (modPow g d r.p == 1) && (modPow g (d/q) r.p != 1) &&
    (modPow g l r.p == h)

structure RowProfile where
  cap : FiberCap
  factors : List Factor

def RowProfile.check (r : RowProfile) : Bool :=
  r.factors.all (fun f => f.check r.cap.row) &&
    (r.factors.map Factor.q).Pairwise (· ≠ ·) &&
    (43 * product r.factors Factor.modulus == r.cap.row.e) &&
    (0 < product r.factors Factor.den) &&
    (product r.factors Factor.num * denominator ≤ r.cap.bound * product r.factors Factor.den)

private theorem product_mono (fs : List Factor) {a b : Factor → Nat}
    (h : ∀ f ∈ fs, a f ≤ b f) : product fs a ≤ product fs b := by
  induction fs with
  | nil => exact Nat.le_refl _
  | cons f fs ih =>
    exact Nat.mul_le_mul (h f List.mem_cons_self)
      (ih (fun g hg => h g (List.mem_cons_of_mem f hg)))

/-- Product-bound composition in cleared-denominator mass units. If the
actual r-primary masses have the certified low masses with the uniform
digit-lift denominator, the assembled row respects its exported cap. -/
theorem product_of_offset_caps (r : RowProfile) (hc : r.check = true) (offset : Factor → Nat)
    (hoff : ∀ f ∈ r.factors, offset f < f.low.data.m) :
    product r.factors (fun f => localTable f.low.data (offset f)) * denominator ≤
      r.cap.bound * product r.factors Factor.den := by
  have h := hc
  simp only [RowProfile.check, Bool.and_eq_true, decide_eq_true_eq] at h
  apply Nat.le_trans _ h.2
  apply Nat.mul_le_mul_right
  apply product_mono
  intro f hf
  exact local_offset_bound f.low (offset f) (hoff f hf)

theorem product_den_pos (r : RowProfile) (hc : r.check = true) :
    0 < product r.factors Factor.den := by
  simp only [RowProfile.check, Bool.and_eq_true, decide_eq_true_eq] at hc
  exact hc.1.2

#print axioms local_offset_bound
#print axioms product_of_offset_caps
#print axioms product_den_pos
end Erdos203.Smooth43PrimaryCaps
