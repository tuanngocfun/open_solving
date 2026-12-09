import Smooth43CoreBridge
import Smooth43PrimaryData

/-! The concrete cap arithmetic discharges the weighted bridge's
activation bounds from a primary-coordinate factorization of the
actual target events. That concrete factorization remains a premise. -/
namespace Erdos203.Smooth43CapApplication

open Smooth43FiberCaps Smooth43CoreBridge Smooth43PrimaryCaps Smooth43PrimaryData
open WeightedFiberBridge SmoothFiberInterface LocalOffsetCaps Peel43Restore

/-- The product of low-layer line masses divided by the product of the
lift denominators bounds the normalized activation mass. An empty event
is allowed, so this is an inequality rather than an equality. -/
def PrimaryFactorization (target : Nat → Nat) (xs : List Base)
    (mass : Base → Nat) (scale : Nat) : Prop :=
  ∀ r ∈ primaryRows, ∃ offset : Factor → Nat,
    (∀ f ∈ r.factors, offset f < f.low.data.m) ∧
    eventMass xs mass (active target r.cap) * product r.factors Factor.den ≤
      scale * (denominator * product r.factors (fun f => localTable f.low.data (offset f)))

theorem activation_bounds_of_factorization (target : Nat → Nat) (xs : List Base)
    (mass : Base → Nat) (scale : Nat) (hfactor : PrimaryFactorization target xs mass scale)
    (cap : FiberCap) (hc : cap ∈ fiberCaps) :
    eventMass xs mass (active target cap) ≤ scale * cap.bound := by
  obtain ⟨r, hr, rfl, hk, bounds⟩ := every_fiber_row_has_offset_caps cap hc
  obtain ⟨offset, hoff, h⟩ := hfactor r hr
  have hm := Nat.mul_le_mul_left scale (bounds offset hoff)
  rw [Nat.mul_comm (product r.factors (fun f => localTable f.low.data (offset f))) denominator,
      ← Nat.mul_assoc scale r.cap.bound] at hm
  exact Nat.le_of_mul_le_mul_right (Nat.le_trans h hm) (product_den_pos r hk)

theorem escape_listed43_of_primary_factorization (target : Nat → Nat) (xs : List Base)
    (mass : Base → Nat) (scale : Nat) (hscale : 0 < scale)
    (hfloor : scale * escapeFloor ≤ total xs (mask (oldEscape oldRows (oldHit target)) mass))
    (hfactor : PrimaryFactorization target xs mass scale)
    (hgeom : ∀ x ∈ xs, oldEscape oldRows (oldHit target) x = true →
      (∀ u : Fiber, ∃ r ∈ fiberCaps, newHit target r x u) →
        65 ≤ activeCount fiberCaps (active target) x) :
    ∃ ab : Nat × Nat, ReversePeeling.Avoids (· ∈ listedPrimePool) (hit target) ab :=
  escape_listed43_of_bounds target xs mass scale hscale hfloor
    (activation_bounds_of_factorization target xs mass scale hfactor) hgeom

#print axioms activation_bounds_of_factorization
#print axioms escape_listed43_of_primary_factorization
end Erdos203.Smooth43CapApplication
