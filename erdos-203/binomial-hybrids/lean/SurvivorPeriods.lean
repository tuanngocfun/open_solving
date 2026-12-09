import PrimeSquarePeeling

/-! A small kernel-computable certificate for preserving original hit values. -/
namespace Erdos203.SurvivorPeriods

/-- Repeated squaring with at most `bits` binary digits; invokes the
recursive computation only once per digit. -/
def powModBits (b m : Nat) : Nat → Nat → Nat
  | 0, _ => 1 % m
  | bits + 1, e =>
    let t := powModBits b m bits (e / 2)
    (t * t * (b ^ (e % 2) % m)) % m

theorem powModBits_eq (b m bits e : Nat) (he : e < 2^bits) :
    powModBits b m bits e = b^e % m := by
  induction bits generalizing e with
  | zero =>
    have he0 : e = 0 := by simpa using he
    simp [powModBits, he0]
  | succ bits ih =>
    rw [Nat.pow_succ] at he
    have hhalf : e / 2 < 2^bits := by omega
    have hsplit : e / 2 + e / 2 + e % 2 = e := by
      have := Nat.div_add_mod e 2
      omega
    simp only [powModBits, ih _ hhalf]
    have mul3 (u v : Nat) : ((u%m * (u%m)) * (v%m))%m = (u*u*v)%m := by
      calc
        _ = (((u%m * (u%m))%m) * (v%m))%m := (Nat.mod_mul_mod _ _ _).symm
        _ = (((u*u)%m) * (v%m))%m := by rw [← Nat.mul_mod u u m]
        _ = _ := (Nat.mul_mod _ _ _).symm
    rw [mul3, ← Nat.pow_add, ← Nat.pow_add, hsplit]

/-- The common period of a finite list of residue coordinates. -/
def listPeriod : List Nat → Nat
  | [] => 1
  | m :: ms => m.lcm (listPeriod ms)

private theorem period_dvd (ms : List Nat) (d : Nat) (h : ∀ m ∈ ms, m ∣ d) :
    listPeriod ms ∣ d := by
  induction ms with
  | nil => exact Nat.one_dvd d
  | cons m ms ih =>
    exact Nat.lcm_dvd (h m List.mem_cons_self)
      (ih (fun n hn => h n (List.mem_cons_of_mem m hn)))

private theorem dvd_diff {x y m : Nat} (hxy : x ≤ y) (h : y%m = x%m) :
    m ∣ y - x := by
  have hx := Nat.div_add_mod x m
  have hy := Nat.div_add_mod y m
  rw [h] at hy
  have hd : y - x = m*(y/m) - m*(x/m) := by omega
  exact hd ▸ Nat.dvd_sub (Nat.dvd_mul_right _ _) (Nat.dvd_mul_right _ _)

private theorem mod_eq_of_dvd_diff {x y m : Nat} (hxy : x ≤ y) (h : m ∣ y - x) :
    y%m = x%m := by
  conv => lhs; rw [← Nat.sub_add_cancel hxy]
  rw [Nat.add_mod, Nat.mod_eq_zero_of_dvd h, Nat.zero_add, Nat.mod_mod]

theorem mod_listPeriod {x y : Nat} (ms : List Nat) (h : ∀ m ∈ ms, x%m = y%m) :
    x % listPeriod ms = y % listPeriod ms := by
  rcases Nat.le_total x y with hxy | hyx
  · exact (mod_eq_of_dvd_diff hxy
      (period_dvd ms (y-x) (fun m hm => dvd_diff hxy (h m hm).symm))).symm
  · exact mod_eq_of_dvd_diff hyx (period_dvd ms (x-y) (fun m hm => dvd_diff hyx (h m hm)))

/-- The certificate needs only a common period of bases 2 and 3, not
primality of the modulus or minimality of the period. -/
structure PeriodRow where
  p : Nat
  e : Nat
  deriving DecidableEq

def rowCheck (period : Nat) (r : PeriodRow) : Bool :=
  (0 < r.e) && (r.e < 131072) && (period % r.e == 0) &&
    (powModBits 2 r.p 17 r.e == 1) && (powModBits 3 r.p 17 r.e == 1)

theorem rowCheck_preserves {period : Nat} {r : PeriodRow} (hr : rowCheck period r = true)
    {A B x y : Nat} (hA : A % period = x % period) (hB : B % period = y % period) :
    (2^A * 3^B)%r.p = (2^x * 3^y)%r.p := by
  simp only [rowCheck, Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq] at hr
  rcases hr with ⟨⟨⟨⟨_, hbits⟩, hd⟩, h2⟩, h3⟩
  have he := Nat.dvd_of_mod_eq_zero hd
  have hAx : A % r.e = x % r.e := by
    simpa only [Nat.mod_mod_of_dvd _ he] using congrArg (fun n : Nat => n % r.e) hA
  have hBy : B % r.e = y % r.e := by
    simpa only [Nat.mod_mod_of_dvd _ he] using congrArg (fun n : Nat => n % r.e) hB
  rw [powModBits_eq _ _ _ _ hbits] at h2 h3
  rw [Nat.mul_mod _ _ r.p, Nat.mul_mod (2^x) (3^y) r.p,
    PrimeSquarePeeling.pow_reduce h2 A, PrimeSquarePeeling.pow_reduce h2 x,
    PrimeSquarePeeling.pow_reduce h3 B, PrimeSquarePeeling.pow_reduce h3 y, hAx, hBy]

#print axioms powModBits_eq
#print axioms mod_listPeriod
#print axioms rowCheck_preserves
end Erdos203.SurvivorPeriods
