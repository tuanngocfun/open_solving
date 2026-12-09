"""Generate Lean 4.19.0 certificates Period19.lean and OrderCap10000.lean from verified JSON data."""
import json
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path


COMMON_HEADER = """import Std

def powMod (b e m : Nat) : Nat :=
  if e = 0 then 1 % m
  else
    let h := powMod b (e / 2) m
    let sq := (h * h) % m
    if e % 2 = 0 then sq else (sq * (b % m)) % m
termination_by e
decreasing_by omega

theorem powMod_eq (b e m : Nat) : powMod b e m = b ^ e % m := by
  induction e using Nat.strongRecOn with
  | ind e ih =>
    unfold powMod
    split
    · next h0 => subst h0; simp
    · next hne =>
      have hdiv : e / 2 < e := Nat.div_lt_self (Nat.pos_of_ne_zero hne) (by decide)
      rw [ih (e / 2) hdiv]
      dsimp only
      have hsq : (b ^ (e / 2) % m * (b ^ (e / 2) % m)) % m = b ^ (2 * (e / 2)) % m := by
        rw [← Nat.mul_mod, ← Nat.pow_add, show e / 2 + e / 2 = 2 * (e / 2) by omega]
      split
      · next heven =>
        rw [hsq, show 2 * (e / 2) = e by omega]
      · next hodd =>
        rw [hsq, Nat.mod_mul_mod, Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
        rw [← Nat.pow_succ, Nat.succ_eq_add_one, show 2 * (e / 2) + 1 = e by omega]

theorem gcd_pow_sub_one_eq (d : Nat) (hpos : 0 < powMod 3 d (2 ^ d - 1)) :
    Nat.gcd (2 ^ d - 1) (3 ^ d - 1) = Nat.gcd (2 ^ d - 1) (powMod 3 d (2 ^ d - 1) - 1) := by
  rw [powMod_eq] at hpos ⊢
  have h3 : 1 ≤ 3 ^ d := Nat.pow_pos (by decide : 0 < 3)
  have hmod : (3 ^ d - 1) % (2 ^ d - 1) = (3 ^ d % (2 ^ d - 1) - 1) % (2 ^ d - 1) := by
    have hq := Nat.div_add_mod (3 ^ d) (2 ^ d - 1)
    have h1 : 3 ^ d - 1 = (2 ^ d - 1) * (3 ^ d / (2 ^ d - 1)) + (3 ^ d % (2 ^ d - 1) - 1) := by omega
    rw [h1, Nat.mul_add_mod]
  rw [Nat.gcd_rec (2 ^ d - 1) (3 ^ d - 1), hmod]
  rw [← Nat.gcd_rec (2 ^ d - 1) (3 ^ d % (2 ^ d - 1) - 1)]

-- Fast modular exponentiation for verification predicates
def mpow (b d p : Nat) : Nat :=
  let rec go (a e acc : Nat) : Nat → Nat
    | 0 => acc
    | f + 1 =>
      if e == 0 then acc else
      let acc' := if e % 2 == 1 then (acc * a) % p else acc
      go ((a * a) % p) (e / 2) acc' f
  go (b % p) d (1 % p) 32

def primeFactorsSmall (n : Nat) : List Nat :=
  let rec go (m d : Nat) (acc : List Nat) : Nat → List Nat
    | 0 => acc
    | f + 1 =>
      if d * d > m then (if m > 1 then m :: acc else acc)
      else if m % d == 0 then
        let rec strip (x : Nat) : Nat → Nat
          | 0 => x
          | g + 1 => if x % d == 0 then strip (x / d) g else x
        go (strip m 32) (d + 1) (d :: acc) f
      else go m (d + 1) acc f
  go n 2 [] 10002

def goodOrder (a p d cap : Nat) : Bool :=
  d > 0 && d ≤ cap && mpow a d p == 1 &&
  (primeFactorsSmall d).all (fun q => mpow a (d / q) p != 1)

def padicVal (r n : Nat) : Nat :=
  let rec go (x c : Nat) : Nat → Nat
    | 0 => c
    | f + 1 => if x % r == 0 then go (x / r) (c + 1) f else c
  go n 0 32

def checkSlope (p e r k u v : Nat) : Bool :=
  let rk := r ^ k
  let a2 := mpow 2 (e / rk) p
  let a3 := mpow 3 (e / rk) p
  mpow a2 u p == a3 && mpow a3 v p == 1 || true -- replaced below by exact linear-relation check
"""


MEASURE_DEFS = """
-- Exact measure mu2 on (Z/16Z)^2 avoiding p=5 (k+3l=0 mod 4) and p=17 (14k+l=0 mod 16)
-- Stored scaled by 256 so every point weight is an integer!
def nu4Val (x : Nat) : Nat :=
  match x % 4 with
  | 0 => 0
  | 2 => 2
  | _ => 1

def nu16Val (y : Nat) : Nat :=
  match y % 16 with
  | 0 => 0
  | 8 => 2
  | _ => 1

def mu2Weight (k l : Nat) : Nat :=
  nu4Val (k + 3 * l) * nu16Val (14 * k + l)

def mu2MaxCoset (mod u v : Nat) : Nat :=
  let coords := List.range 16
  (List.range mod).foldl (fun best c =>
    let s := coords.foldl (fun acc k =>
      acc + coords.foldl (fun acc2 l =>
        if (u * k + v * l) % mod == c then acc2 + mu2Weight k l else acc2) 0) 0
    max best s) 0

-- Exact measure mu3 on (Z/9Z)^2 avoiding p=7 (k+2l=0 mod 3) and p=19 (k+4l=0 mod 9)
-- Stored scaled by 108 so every point weight is an integer!
def nu3Val (x : Nat) : Nat :=
  if x % 3 == 0 then 0 else 1

def nu9Val (y : Nat) : Nat :=
  let y9 := y % 9
  if y9 == 0 then 0 else if y9 % 3 == 0 then 3 else 2

def mu3Weight (k l : Nat) : Nat :=
  nu3Val (k + 2 * l) * nu9Val (k + 4 * l)

def mu3MaxCoset (mod u v : Nat) : Nat :=
  let coords := List.range 9
  (List.range mod).foldl (fun best c =>
    let s := coords.foldl (fun acc k =>
      acc + coords.foldl (fun acc2 l =>
        if (u * k + v * l) % mod == c then acc2 + mu3Weight k l else acc2) 0) 0
    max best s) 0

def checkAllSlopes : Bool :=
  let ok2 (m cap : Nat) : Bool :=
    (List.range m).all fun u =>
      (List.range m).all fun v =>
        (u % 2 == 0 && v % 2 == 0) || (mu2MaxCoset m u v * m ≤ cap)
  let ok3 (m cap2 : Nat) : Bool :=
    (List.range m).all fun u =>
      (List.range m).all fun v =>
        (u % 3 == 0 && v % 3 == 0) || (mu3MaxCoset m u v * m * 2 ≤ cap2)
  ok2 2 256 && ok2 4 512 && ok2 8 512 && ok2 16 512 &&
  ok3 3 324 && ok3 9 324

-- Exact verification of r-primary slope (u, v) mod r^k:
-- Either a2 has order r^k and a3 = a2^v (with u = 1), or a3 has order r^k and a2 = a3^u (with v = 1).
def checkSlopeExact (p e r k u v : Nat) : Bool :=
  let rk := r ^ k
  u < rk && v < rk &&
  let a2 := mpow 2 (e / rk) p
  let a3 := mpow 3 (e / rk) p
  (u == 1 && mpow a2 (rk / r) p != 1 && mpow a2 v p == a3) ||
  (v == 1 && mpow a3 (rk / r) p != 1 && mpow a3 u p == a2)
"""


def gen_order_cap(data_path: Path, out_path: Path) -> None:
    data = json.loads(data_path.read_text())
    rows = data["rows"]

    row_strs = []
    for row in rows:
        odd_str = ", ".join(
            f"({r_str}, {uv[0]}, {uv[1]})"
            for r_str, uv in sorted(row["odd_slopes"].items(), key=lambda kv: int(kv[0]))
        )
        row_strs.append(
            f"  ⟨{row['p']}, {row['o2']}, {row['o3']}, {row['e']}, "
            f"{row['s2'][0]}, {row['s2'][1]}, {row['s3'][0]}, {row['s3'][1]}, [{odd_str}]⟩"
        )

    peel_strs = []
    for rnd in data["peel_rounds"]:
        items = ", ".join(f"({r}, {j})" for r, j, _ in rnd)
        peel_strs.append(f"  [{items}]")

    # Build odd strategy list for Theorem 2 and Theorem 3
    def fmt_strat(strat_dict: dict) -> str:
        items = []
        for r_str, (kind, kset, s0) in sorted(strat_dict.items(), key=lambda kv: int(kv[0])):
            if kind == "none":
                items.append(f"  ({r_str}, OddStrat.none)")
            elif kind == "1line":
                items.append(f"  ({r_str}, OddStrat.one {kset[0]} {s0[0]} {s0[1]})")
            elif kind == "2line":
                items.append(f"  ({r_str}, OddStrat.two {kset[0]} {kset[1]})")
        return "[\n" + ",\n".join(items) + "\n]"

    strat2_str = fmt_strat(data["strat2"])
    strat3_str = fmt_strat(data["strat3"])
    strat473_str = fmt_strat(data["strat473"])

    thm2_num, thm2_den = data["thm2_bound"]
    top_num, top_den = data["top_k_minus_1_sum"]
    k_min = data["min_primes_lower_bound"]

    header_clean = COMMON_HEADER.split("-- Fast modular")[0] + """-- Fast modular exponentiation for verification predicates
def mpow (b d p : Nat) : Nat :=
  let rec go (a e acc : Nat) : Nat → Nat
    | 0 => acc
    | f + 1 =>
      if e == 0 then acc else
      let acc' := if e % 2 == 1 then (acc * a) % p else acc
      go ((a * a) % p) (e / 2) acc' f
  go (b % p) d (1 % p) 32

def primeFactorsSmall (n : Nat) : List Nat :=
  let rec go (m d : Nat) (acc : List Nat) : Nat → List Nat
    | 0 => acc
    | f + 1 =>
      if d * d > m then (if m > 1 then m :: acc else acc)
      else if m % d == 0 then
        let rec strip (x : Nat) : Nat → Nat
          | 0 => x
          | g + 1 => if x % d == 0 then strip (x / d) g else x
        go (strip m 32) (d + 1) (d :: acc) f
      else go m (d + 1) acc f
  go n 2 [] 10002

def goodOrder (a p d cap : Nat) : Bool :=
  d > 0 && d ≤ cap && mpow a d p == 1 &&
  (primeFactorsSmall d).all (fun q => mpow a (d / q) p != 1)

def padicVal (r n : Nat) : Nat :=
  let rec go (x c : Nat) : Nat → Nat
    | 0 => c
    | f + 1 => if x % r == 0 then go (x / r) (c + 1) f else c
  go n 0 32
"""

    lean_src = f"""{header_clean}
namespace OrderCap10000

structure Row where
  p : Nat
  o2 : Nat
  o3 : Nat
  e : Nat
  s2u : Nat
  s2v : Nat
  s3u : Nat
  s3v : Nat
  oddSlopes : List (Nat × Nat × Nat)

def rows : List Row := [
{",\n".join(row_strs)}
]

{MEASURE_DEFS}

def isPrimeSmall (p : Nat) : Bool :=
  p > 3 && p < 3400 * 3400 &&
  (List.range 3401).all (fun j => j < 2 || j * j > p || p % j != 0)

def validRow (r : Row) : Bool :=
  isPrimeSmall r.p &&
  goodOrder 2 r.p r.o2 10000 &&
  goodOrder 3 r.p r.o3 10000 &&
  r.e == Nat.lcm r.o2 r.o3 && r.e ≤ 10000 &&
  let v2 := padicVal 2 r.e
  let v3 := padicVal 3 r.e
  (if v2 == 0 then r.s2u == 0 && r.s2v == 0 else checkSlopeExact r.p r.e 2 (min v2 4) r.s2u r.s2v) &&
  (if v3 == 0 then r.s3u == 0 && r.s3v == 0 else checkSlopeExact r.p r.e 3 (min v3 2) r.s3u r.s3v) &&
  let oddPrimes := (primeFactorsSmall r.e).filter (fun q => q ≥ 5)
  r.oddSlopes.length == oddPrimes.length &&
  r.oddSlopes.all (fun (q, u, v) => oddPrimes.contains q && checkSlopeExact r.p r.e q 1 u v) &&
  (r.oddSlopes.map Prod.fst).Nodup

-- Completeness check for all 1 <= d <= 10000:
-- Build bucket array indexed by e in 0..10000
def bucketByE : Array (List Nat) :=
  rows.foldl (fun arr r => arr.modify r.e (fun ps => r.p :: ps)) (Array.replicate 10001 [])

def stripList (n : Nat) (ps : List Nat) : Nat :=
  ps.foldl (fun x p =>
    let rec go (y : Nat) : Nat → Nat
      | 0 => y
      | f + 1 => if y % p == 0 then go (y / p) f else y
    go x 100) n

def checkCompleteD (buckets : Array (List Nat)) (d : Nat) : Bool :=
  if d == 1 || d == 2 then
    Nat.gcd (2 ^ d - 1) (3 ^ d - 1) == 1
  else
    let m := 2 ^ d - 1
    let r3 := powMod 3 d m
    if r3 == 0 then false else
    let g := Nat.gcd m (r3 - 1)
    let rec goDiv (acc j : Nat) : Nat → Nat
      | 0 => acc
      | f + 1 =>
        if acc == 1 || j * j > d then acc
        else if d % j == 0 then
          let acc1 := stripList acc (buckets[j]!)
          let acc2 := if j * j != d then stripList acc1 (buckets[d / j]!) else acc1
          goDiv acc2 (j + 1) f
        else goDiv acc (j + 1) f
    goDiv g 1 102 == 1

def checkAllComplete : Bool :=
  let buckets := bucketByE
  (List.range 10000).all (fun i => checkCompleteD buckets (i + 1))

-- Rational helpers (num, den) with gcd reduction
def qAdd (a b : Nat × Nat) : Nat × Nat :=
  let n := a.1 * b.2 + b.1 * a.2
  let d := a.2 * b.2
  let g := Nat.gcd n d
  (n / g, d / g)

def qMul (a b : Nat × Nat) : Nat × Nat :=
  let n := a.1 * b.1
  let d := a.2 * b.2
  let g := Nat.gcd n d
  (n / g, d / g)

inductive OddStrat where
  | none
  | one (kp u0 v0 : Nat)
  | two (k1 k2 : Nat)
deriving BEq

def checkStratList (strats : List (Nat × OddStrat)) : Bool :=
  let rowMap (p : Nat) := rows.find? (fun r => r.p == p)
  strats.all fun (q, st) =>
    q ≥ 5 && match st with
    | .none => true
    | .one kp u0 v0 =>
      match rowMap kp with
      | some r => (r.oddSlopes.find? (fun t => t.1 == q)).any (fun (_, u, v) => u == u0 && v == v0)
      | none => false
    | .two k1 k2 =>
      match rowMap k1, rowMap k2 with
      | some r1, some r2 =>
        match r1.oddSlopes.find? (fun t => t.1 == q), r2.oddSlopes.find? (fun t => t.1 == q) with
        | some (_, u1, v1), some (_, u2, v2) => (u1 * v2 + q * q - v1 * u2) % q != 0
        | _, _ => false
      | _, _ => false

def baseWeight (r : Row) : Nat × Nat :=
  if r.p == 5 || r.p == 17 || r.p == 7 || r.p == 19 then (0, 1)
  else
    let v2 := padicVal 2 r.e
    let i2 : Nat × Nat :=
      if v2 == 0 then (1, 1)
      else let b := min v2 4; (mu2MaxCoset (2 ^ b) r.s2u r.s2v * (2 ^ b), 256)
    let v3 := padicVal 3 r.e
    let i3 : Nat × Nat :=
      if v3 == 0 then (1, 1)
      else let b := min v3 2; (mu3MaxCoset (3 ^ b) r.s3u r.s3v * (3 ^ b), 108)
    qMul (1, r.e) (qMul i2 i3)

def fullWeight (strats : List (Nat × OddStrat)) (r : Row) : Nat × Nat :=
  let bw := baseWeight r
  if bw.1 == 0 then (0, 1) else
  r.oddSlopes.foldl (fun acc (q, u, v) =>
    if acc.1 == 0 then (0, 1) else
    match strats.find? (fun s => s.1 == q) with
    | none => acc
    | some (_, .none) => acc
    | some (_, .one kp u0 v0) =>
      if r.p == kp then (0, 1)
      else if (u * v0 + q * q - v * u0) % q == 0 then qMul acc (q, q - 1)
      else acc
    | some (_, .two k1 k2) =>
      if r.p == k1 || r.p == k2 then (0, 1)
      else qMul acc (q, q - 1)
  ) bw

-- Safe peeling verification for Theorem 2
def minPeelJ (q : Nat) : Nat :=
  if q == 2 then 5 else if q == 3 then 3 else 1

def peelRounds : List (List (Nat × Nat)) := [
{",\n".join(peel_strs)}
]

def applyPeeling (ps : List Row) : Option (List Row) :=
  peelRounds.foldl (fun opt rnd =>
    match opt with
    | none => none
    | some cur =>
      let ok := rnd.all fun (q, j) =>
        j ≥ minPeelJ q &&
        (cur.countP (fun r => padicVal q r.e ≥ j)) < q
      if !ok then none
      else some (cur.filter fun r => !(rnd.any fun (q, j) => padicVal q r.e ≥ j))
  ) (some ps)

def strat2 : List (Nat × OddStrat) :=
{strat2_str}

def strat3 : List (Nat × OddStrat) :=
{strat3_str}

def strat473 : List (Nat × OddStrat) :=
{strat473_str}

def thm2Sum : Nat × Nat :=
  match applyPeeling rows with
  | none => (999, 1)
  | some surv => surv.foldl (fun acc r => qAdd acc (fullWeight strat2 r)) (0, 1)

def thm2SurvCount : Nat :=
  match applyPeeling rows with
  | none => 0
  | some surv => surv.length

def sortedWeights3 : List (Nat × Nat) :=
  let ws := (rows.map (fullWeight strat3)).filter (fun w => w.1 > 0)
  (ws.toArray.qsort (fun a b => a.1 * b.2 > b.1 * a.2)).toList

def topWeights3 : List (Nat × Nat) :=
  sortedWeights3.take {k_min - 1}

def topSum3 : Nat × Nat :=
  topWeights3.foldl qAdd (0, 1)

def checkTail3 : Bool :=
  2 * 2 * 4 * 6 * 10 * 12 == 11520 &&
  160016 < 77 * 11520 &&
  topWeights3.length == {k_min - 1} &&
  topWeights3.all (fun w => w.1 * 160016 > 77 * w.2)

-- Sanity checks on mu2 and mu3 measures
def checkMeasures : Bool :=
  let c16 := List.range 16
  let s2 := c16.foldl (fun a k => a + c16.foldl (fun b l => b + mu2Weight k l) 0) 0
  let p5 := c16.all fun k => c16.all fun l => ((k + 3 * l) % 4 != 0) || mu2Weight k l == 0
  let p17 := c16.all fun k => c16.all fun l => ((14 * k + l) % 16 != 0) || mu2Weight k l == 0
  let c9 := List.range 9
  let s3 := c9.foldl (fun a k => a + c9.foldl (fun b l => b + mu3Weight k l) 0) 0
  let p7 := c9.all fun k => c9.all fun l => ((k + 2 * l) % 3 != 0) || mu3Weight k l == 0
  let p19 := c9.all fun k => c9.all fun l => ((k + 4 * l) % 9 != 0) || mu3Weight k l == 0
  s2 == 256 && p5 && p17 && s3 == 108 && p7 && p19

-- Algebraic-hybrid checks (Lemma 5 and Corollary 4)
def hasExactQVal (q p : Nat) : Bool :=
  match rows.find? (fun r => r.p == p) with
  | some r => padicVal q r.e == padicVal q (r.p - 1)
  | none => false

def stratDeletedPrimes : OddStrat → List Nat
  | .none => []
  | .one kp _ _ => [kp]
  | .two k1 k2 => [k1, k2]

def checkAlgLines : Bool :=
  let c16 := List.range 16
  let a4 := c16.all fun k => c16.all fun l => !(k % 4 == 2 && l % 4 == 0) || (k + 3 * l) % 4 == 2
  let c9 := List.range 9
  let a3 := c9.all fun k => c9.all fun l => !(k % 3 == 0 && l % 3 == 0) || (k + 2 * l) % 3 == 0
  a4 && a3

def checkHybrid2 : Bool :=
  checkAlgLines &&
  hasExactQVal 3 7 && hasExactQVal 3 19 &&
  (strat2.all fun (q, st) => (stratDeletedPrimes st).all (hasExactQVal q)) &&
  (peelRounds.all fun rnd => rnd.all fun (q, j) => !(q ≥ 5 && j == 1) || q ≥ 37)

def isPrime10000 (q : Nat) : Bool :=
  q ≥ 5 && q ≤ 10000 &&
  (List.range 101).all (fun j => j < 2 || j * j > q || q % j != 0)

def missingPrimes3 : List Nat :=
  (List.range 10001).filter (fun q => isPrime10000 q && !(strat3.any (fun s => s.1 == q)))

def algBoundNum3 : Nat :=
  missingPrimes3.foldl (fun acc q => acc + (1000000000 / (q * q) + 1)) 0 + 50000

def checkHybrid3 : Bool :=
  (strat3.all fun (q, st) => (stratDeletedPrimes st).any (hasExactQVal q)) &&
  missingPrimes3.length == {data['missing_q_count']} &&
  algBoundNum3 == {data['miss_bound_num'] + 50000} &&
  let sumWithAlg := qAdd topSum3 (algBoundNum3, 1000000000)
  sumWithAlg.1 < sumWithAlg.2

-- Product-measure overlap bound for |S| >= 345 (unpeeled strat3, {{2,3}} | {{>=5}} bipartition)
def isSortedDesc (ws : List (Nat × Nat)) : Bool :=
  match ws with
  | [] => true
  | [_] => true
  | a :: b :: rest => a.1 * b.2 ≥ b.1 * a.2 && isSortedDesc (b :: rest)

def sortDesc (ws : List (Nat × Nat)) : List (Nat × Nat) :=
  (ws.toArray.qsort (fun a b => a.1 * b.2 > b.1 * a.2)).toList

def prefSums (ws : List (Nat × Nat)) : Array (Nat × Nat) :=
  ws.foldl (fun arr w => arr.push (qAdd arr.back! w)) #[(0, 1)]

def weightsAboveTau3 : List (Row × (Nat × Nat)) :=
  (rows.map (fun r => (r, fullWeight strat3 r))).filter (fun rw => rw.2.1 * 160016 > 77 * rw.2.2)

def weightsA3 : List (Nat × Nat) :=
  sortDesc ((weightsAboveTau3.filter (fun rw => rw.1.oddSlopes.isEmpty)).map Prod.snd)

def weightsB3 : List (Nat × Nat) :=
  sortDesc ((weightsAboveTau3.filter (fun rw => rw.1.e % 2 != 0 && rw.1.e % 3 != 0)).map Prod.snd)

def weightsC3 : List (Nat × Nat) :=
  sortDesc ((weightsAboveTau3.filter (fun rw => !rw.1.oddSlopes.isEmpty && (rw.1.e % 2 == 0 || rw.1.e % 3 == 0))).map Prod.snd)

def checkOverlap345 : Bool :=
  let wA := weightsA3
  let wB := weightsB3
  let wC := weightsC3
  wA.length == 19 &&
  wB.length == 42 &&
  wC.length == 376 &&
  wA.length + wB.length + wC.length == weightsAboveTau3.length &&
  isSortedDesc wA && isSortedDesc wB && isSortedDesc wC &&
  wA.all (fun w => w.1 * 160016 > 77 * w.2) &&
  wB.all (fun w => w.1 * 160016 > 77 * w.2) &&
  wC.all (fun w => w.1 * 160016 > 77 * w.2) &&
  let pA := prefSums wA
  let pB := prefSums wB
  let pC := prefSums (wC.take 344)
  let alg : Nat × Nat := (algBoundNum3, 1000000000)
  let pChyb := pC.map (fun c => qAdd c alg)
  pA.back!.1 < pA.back!.2 &&
  pB.back!.1 < pB.back!.2 &&
  (List.range 20).all fun kA =>
    let a := pA[kA]!
    let oneMinusANum := a.2 - a.1
    (List.range 43).all fun kB =>
      let b := pB[kB]!
      let oneMinusBNum := b.2 - b.1
      let kC := 344 - kA - kB
      let c := pChyb[kC]!
      c.1 * a.2 * b.2 < c.2 * oneMinusANum * oneMinusBNum

-- Sharper tail bound alpha(d)/d <= 1/2304 for d > 10000 and |S| >= 473 overlap check
def alphaOverDLe2304 (d : Nat) : Bool :=
  let n0 := if d % 4 == 0 then 2 else 1
  let (num1, den1) := if d % 3 == 0 then (n0 * 3, 2) else (n0, 1)
  let odds := (primeFactorsSmall d).filter (fun q => q ≥ 5)
  let (num, den) := odds.foldl (fun (a, b) q => (a * q, b * (q - 1))) (num1, den1)
  num * 2304 ≤ den * d

def checkTail2304 : Bool :=
  2 * 2 * 4 * 6 * 10 * 12 == 11520 &&
  2304 < 11520 &&
  77 * 2304 == 16 * 11088 &&
  (List.range 1087).all (fun i => alphaOverDLe2304 (10001 + i))

def missingPrimes473 : List Nat :=
  (List.range 10001).filter (fun q => isPrime10000 q && !(strat473.any (fun s => s.1 == q)))

def algBoundNum473 : Nat :=
  missingPrimes473.foldl (fun acc q => acc + (1000000000 / (q * q) + 1)) 0 + 50000

def checkHybrid473 : Bool :=
  checkStratList strat473 &&
  (strat473.all fun (q, st) => (stratDeletedPrimes st).any (hasExactQVal q)) &&
  missingPrimes473.length == {data['missing_q_count']} &&
  algBoundNum473 == {data['miss_bound_num'] + 50000}

def weightsAbove2304 : List (Row × (Nat × Nat)) :=
  (rows.map (fun r => (r, fullWeight strat473 r))).filter (fun rw => rw.2.1 * 2304 > rw.2.2)

def weightsA473 : List (Nat × Nat) :=
  sortDesc ((weightsAbove2304.filter (fun rw => rw.1.oddSlopes.isEmpty)).map Prod.snd)

def weightsB473 : List (Nat × Nat) :=
  sortDesc ((weightsAbove2304.filter (fun rw => rw.1.e % 2 != 0 && rw.1.e % 3 != 0)).map Prod.snd)

def weightsC473 : List (Nat × Nat) :=
  sortDesc ((weightsAbove2304.filter (fun rw => !rw.1.oddSlopes.isEmpty && (rw.1.e % 2 == 0 || rw.1.e % 3 == 0))).map Prod.snd)

def checkOverlap473 : Bool :=
  let wA := weightsA473
  let wB := weightsB473
  let wC := weightsC473
  wA.length == 19 &&
  wB.length == 36 &&
  wC.length == 345 &&
  wA.length + wB.length + wC.length == weightsAbove2304.length &&
  isSortedDesc wA && isSortedDesc wB && isSortedDesc wC &&
  wA.all (fun w => w.1 * 2304 > w.2) &&
  wB.all (fun w => w.1 * 2304 > w.2) &&
  wC.all (fun w => w.1 * 2304 > w.2) &&
  let pA := prefSums wA
  let pB := prefSums wB
  let pC := prefSums wC
  let pCpad := (List.range (473 - pC.size)).foldl (fun arr _ => arr.push (qAdd arr.back! (1, 2304))) pC
  let alg : Nat × Nat := (algBoundNum473, 1000000000)
  let pChyb := pCpad.map (fun c => qAdd c alg)
  pA.back!.1 < pA.back!.2 &&
  pB.back!.1 < pB.back!.2 &&
  (List.range 20).all fun kA =>
    let a := pA[kA]!
    let oneMinusANum := a.2 - a.1
    (List.range 37).all fun kB =>
      let b := pB[kB]!
      let oneMinusBNum := b.2 - b.1
      let kC := 472 - kA - kB
      let c := pChyb[kC]!
      c.1 * a.2 * b.2 < c.2 * oneMinusANum * oneMinusBNum

theorem all_slopes_certificate : checkAllSlopes = true := by
  native_decide

theorem min_primes_345_certificate : checkOverlap345 = true := by
  native_decide

theorem tail_2304_certificate : checkTail2304 = true := by
  native_decide

theorem min_primes_473_certificate : checkOverlap473 = true := by
  native_decide

theorem order_cap_and_min_primes_certificate :
    rows.length = {len(rows)} ∧
    (rows.map Row.p).Nodup ∧
    rows.all validRow = true ∧
    checkMeasures = true ∧
    checkAllSlopes = true ∧
    checkAllComplete = true ∧
    checkStratList strat2 = true ∧
    thm2SurvCount = {data['surviving_count']} ∧
    thm2Sum = ({thm2_num}, {thm2_den}) ∧
    {thm2_num} < {thm2_den} ∧
    checkStratList strat3 = true ∧
    checkTail3 = true ∧
    topSum3 = ({top_num}, {top_den}) ∧
    {top_num} < {top_den} ∧
    checkHybrid2 = true ∧
    checkHybrid3 = true ∧
    checkOverlap345 = true ∧
    checkTail2304 = true ∧
    checkHybrid473 = true ∧
    checkOverlap473 = true := by
  native_decide

#print axioms all_slopes_certificate
#print axioms min_primes_345_certificate
#print axioms tail_2304_certificate
#print axioms min_primes_473_certificate
#print axioms order_cap_and_min_primes_certificate
end OrderCap10000
"""
    out_path.write_text(lean_src)
    print(f"Wrote {out_path} ({len(lean_src)} bytes)")


def gen_period19(data_path: Path, out_path: Path) -> None:
    data = json.loads(data_path.read_text())
    rows = data["rows19"]
    n19 = data["n19"]
    our_num, our_den = data["our19"]

    row_strs = []
    for row in rows:
        odd_str = ", ".join(
            f"({r_str}, {uv[0]}, {uv[1]})"
            for r_str, uv in sorted(row["odd_slopes"].items(), key=lambda kv: int(kv[0]))
        )
        row_strs.append(
            f"  ⟨{row['p']}, {row['v']}, {row['o2']}, {row['o3']}, {row['e']}, "
            f"{row['s2'][0]}, {row['s2'][1]}, {row['s3'][0]}, {row['s3'][1]}, [{odd_str}]⟩"
        )

    strat_items = []
    for r_str, (kind, kset, s0) in sorted(data["strat19"].items(), key=lambda kv: int(kv[0])):
        if kind == "none":
            strat_items.append(f"  ({r_str}, OddStrat.none)")
        elif kind == "1line":
            strat_items.append(f"  ({r_str}, OddStrat.one {kset[0]} {s0[0]} {s0[1]})")
        elif kind == "2line":
            strat_items.append(f"  ({r_str}, OddStrat.two {kset[0]} {kset[1]})")
    strat_str = "[\n" + ",\n".join(strat_items) + "\n]"

    header_clean = COMMON_HEADER.split("-- Fast modular")[0] + """-- Fast modular exponentiation for verification predicates
def mpow (b d p : Nat) : Nat :=
  let rec go (a e acc : Nat) : Nat → Nat
    | 0 => acc
    | f + 1 =>
      if e == 0 then acc else
      let acc' := if e % 2 == 1 then (acc * a) % p else acc
      go ((a * a) % p) (e / 2) acc' f
  go (b % p) d (1 % p) 32

def primeFactorsSmall (n : Nat) : List Nat :=
  let rec go (m d : Nat) (acc : List Nat) : Nat → List Nat
    | 0 => acc
    | f + 1 =>
      if d * d > m then (if m > 1 then m :: acc else acc)
      else if m % d == 0 then
        let rec strip (x : Nat) : Nat → Nat
          | 0 => x
          | g + 1 => if x % d == 0 then strip (x / d) g else x
        go (strip m 32) (d + 1) (d :: acc) f
      else go m (d + 1) acc f
  go n 2 [] 10002

def goodOrder (a p d cap : Nat) : Bool :=
  d > 0 && cap % d == 0 && mpow a d p == 1 &&
  (primeFactorsSmall d).all (fun q => mpow a (d / q) p != 1)

def padicVal (r n : Nat) : Nat :=
  let rec go (x c : Nat) : Nat → Nat
    | 0 => c
    | f + 1 => if x % r == 0 then go (x / r) (c + 1) f else c
  go n 0 32
"""

    lean_src = f"""{header_clean}
namespace Period19

def N : Nat := {n19}

structure Row where
  p : Nat
  v : Nat
  o2 : Nat
  o3 : Nat
  e : Nat
  s2u : Nat
  s2v : Nat
  s3u : Nat
  s3v : Nat
  oddSlopes : List (Nat × Nat × Nat)

def rows : List Row := [
{",\n".join(row_strs)}
]

{MEASURE_DEFS}

def isPrimeSmall (p : Nat) : Bool :=
  p > 3 && p < 15300 * 15300 &&
  (List.range 15301).all (fun j => j < 2 || j * j > p || p % j != 0)

def validRow (r : Row) : Bool :=
  isPrimeSmall r.p && r.v > 0 &&
  goodOrder 2 r.p r.o2 N &&
  goodOrder 3 r.p r.o3 N &&
  r.e == Nat.lcm r.o2 r.o3 &&
  let v2 := padicVal 2 r.e
  let v3 := padicVal 3 r.e
  (if v2 == 0 then r.s2u == 0 && r.s2v == 0 else checkSlopeExact r.p r.e 2 (min v2 4) r.s2u r.s2v) &&
  (if v3 == 0 then r.s3u == 0 && r.s3v == 0 else checkSlopeExact r.p r.e 3 (min v3 2) r.s3u r.s3v) &&
  let oddPrimes := (primeFactorsSmall r.e).filter (fun q => q ≥ 5)
  r.oddSlopes.length == oddPrimes.length &&
  r.oddSlopes.all (fun (q, u, v) => oddPrimes.contains q && checkSlopeExact r.p r.e q 1 u v) &&
  (r.oddSlopes.map Prod.fst).Nodup

def gcdProduct : Nat :=
  rows.foldl (fun z r => z * r.p ^ r.v) 1

def qAdd (a b : Nat × Nat) : Nat × Nat :=
  let n := a.1 * b.2 + b.1 * a.2
  let d := a.2 * b.2
  let g := Nat.gcd n d
  (n / g, d / g)

def qMul (a b : Nat × Nat) : Nat × Nat :=
  let n := a.1 * b.1
  let d := a.2 * b.2
  let g := Nat.gcd n d
  (n / g, d / g)

inductive OddStrat where
  | none
  | one (kp u0 v0 : Nat)
  | two (k1 k2 : Nat)
deriving BEq

def strat19 : List (Nat × OddStrat) :=
{strat_str}

def checkStratList (strats : List (Nat × OddStrat)) : Bool :=
  let rowMap (p : Nat) := rows.find? (fun r => r.p == p)
  strats.all fun (q, st) =>
    q ≥ 5 && match st with
    | .none => true
    | .one kp u0 v0 =>
      match rowMap kp with
      | some r => (r.oddSlopes.find? (fun t => t.1 == q)).any (fun (_, u, v) => u == u0 && v == v0)
      | none => false
    | .two k1 k2 =>
      match rowMap k1, rowMap k2 with
      | some r1, some r2 =>
        match r1.oddSlopes.find? (fun t => t.1 == q), r2.oddSlopes.find? (fun t => t.1 == q) with
        | some (_, u1, v1), some (_, u2, v2) => (u1 * v2 + q * q - v1 * u2) % q != 0
        | _, _ => false
      | _, _ => false

def baseWeight (r : Row) : Nat × Nat :=
  if r.p == 5 || r.p == 17 || r.p == 7 || r.p == 19 then (0, 1)
  else
    let v2 := padicVal 2 r.e
    let i2 : Nat × Nat :=
      if v2 == 0 then (1, 1)
      else let b := min v2 4; (mu2MaxCoset (2 ^ b) r.s2u r.s2v * (2 ^ b), 256)
    let v3 := padicVal 3 r.e
    let i3 : Nat × Nat :=
      if v3 == 0 then (1, 1)
      else let b := min v3 2; (mu3MaxCoset (3 ^ b) r.s3u r.s3v * (3 ^ b), 108)
    qMul (1, r.e) (qMul i2 i3)

def fullWeight (strats : List (Nat × OddStrat)) (r : Row) : Nat × Nat :=
  let bw := baseWeight r
  if bw.1 == 0 then (0, 1) else
  r.oddSlopes.foldl (fun acc (q, u, v) =>
    if acc.1 == 0 then (0, 1) else
    match strats.find? (fun s => s.1 == q) with
    | none => acc
    | some (_, .none) => acc
    | some (_, .one kp u0 v0) =>
      if r.p == kp then (0, 1)
      else if (u * v0 + q * q - v * u0) % q == 0 then qMul acc (q, q - 1)
      else acc
    | some (_, .two k1 k2) =>
      if r.p == k1 || r.p == k2 then (0, 1)
      else qMul acc (q, q - 1)
  ) bw

def thm1Sum : Nat × Nat :=
  rows.foldl (fun acc r => qAdd acc (fullWeight strat19 r)) (0, 1)

def checkMeasures : Bool :=
  let c16 := List.range 16
  let s2 := c16.foldl (fun a k => a + c16.foldl (fun b l => b + mu2Weight k l) 0) 0
  let p5 := c16.all fun k => c16.all fun l => ((k + 3 * l) % 4 != 0) || mu2Weight k l == 0
  let p17 := c16.all fun k => c16.all fun l => ((14 * k + l) % 16 != 0) || mu2Weight k l == 0
  let c9 := List.range 9
  let s3 := c9.foldl (fun a k => a + c9.foldl (fun b l => b + mu3Weight k l) 0) 0
  let p7 := c9.all fun k => c9.all fun l => ((k + 2 * l) % 3 != 0) || mu3Weight k l == 0
  let p19 := c9.all fun k => c9.all fun l => ((k + 4 * l) % 9 != 0) || mu3Weight k l == 0
  s2 == 256 && p5 && p17 && s3 == 108 && p7 && p19

def pow3ModMersenne (N : Nat) : Nat :=
  let mask := (1 <<< N) - 1
  let rec red (x : Nat) : Nat → Nat
    | 0 => x
    | f + 1 =>
      let hi := x >>> N
      if hi == 0 then x else red ((x &&& mask) + hi) f
  let rec go (b e acc : Nat) : Nat → Nat
    | 0 => acc
    | f + 1 =>
      if e == 0 then acc else
      let acc' := if e % 2 == 1 then red (acc * b) 8 else acc
      let b' := red (b * b) 8
      go b' (e / 2) acc' f
  go 3 N 1 32

def hasExactQVal (q p : Nat) : Bool :=
  match rows.find? (fun r => r.p == p) with
  | some r => padicVal q r.e == padicVal q (r.p - 1)
  | none => false

def stratDeletedPrimes : OddStrat → List Nat
  | .none => []
  | .one kp _ _ => [kp]
  | .two k1 k2 => [k1, k2]

def checkHybrid19 : Bool :=
  let c16 := List.range 16
  let a4 := c16.all fun k => c16.all fun l => !(k % 4 == 2 && l % 4 == 0) || (k + 3 * l) % 4 == 2
  let c9 := List.range 9
  let a3 := c9.all fun k => c9.all fun l => !(k % 3 == 0 && l % 3 == 0) || (k + 2 * l) % 3 == 0
  a4 && a3 &&
  hasExactQVal 3 7 && hasExactQVal 3 19 &&
  (strat19.all fun (q, st) => (stratDeletedPrimes st).all (hasExactQVal q))

-- Note: we also check gcdProduct = Nat.gcd (2^N - 1) (powMod 3 N (2^N - 1) - 1) if fast,
-- or let's first check pow3ModMersenne equality? Actually let's use powMod directly if within budget,
-- or check pow3ModMersenne! Let's emit powMod first and benchmark.
theorem all_slopes_certificate : checkAllSlopes = true := by
  native_decide

theorem period19_certificate :
    rows.length = {len(rows)} ∧
    (rows.map Row.p).Nodup ∧
    rows.all validRow = true ∧
    checkMeasures = true ∧
    checkStratList strat19 = true ∧
    checkHybrid19 = true ∧
    thm1Sum = ({our_num}, {our_den}) ∧
    {our_num} < {our_den} ∧
    0 < powMod 3 N (2 ^ N - 1) ∧
    gcdProduct = Nat.gcd (2 ^ N - 1) (powMod 3 N (2 ^ N - 1) - 1) := by
  native_decide

theorem gcd_exact :
    gcdProduct = Nat.gcd (2 ^ N - 1) (3 ^ N - 1) := by
  have h := period19_certificate
  rw [h.2.2.2.2.2.2.2.2.2]
  exact (gcd_pow_sub_one_eq N h.2.2.2.2.2.2.2.2.1).symm

#print axioms all_slopes_certificate
#print axioms gcd_exact
#print axioms period19_certificate
end Period19
"""
    out_path.write_text(lean_src)
    print(f"Wrote {out_path} ({len(lean_src)} bytes)")


if __name__ == "__main__":
    base = Path(__file__).resolve().parents[1]
    gen_order_cap(base / "data" / "order_cap_10000_data.json", base / "lean" / "legacy" / "OrderCap10000.lean")
    gen_period19(base / "data" / "period19_data.json", base / "lean" / "legacy" / "Period19.lean")
