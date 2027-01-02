# Deterministic global order extension and stronger CRT-primary exclusion

**Scoped RELEASE** candidate: all-prime joint-order bounded family e_p ≤ 1300, where e_p = lcm(ord_p(2),ord_p(3)). This extends strict e≤1100 without a prime cutoff or external-cardinality K hypothesis. **Not** Erdős #203 in full, not a new canonical period ID, and not a proof that 1300 is optimal. No statement for e>1300.

## Exact input evidence
- The independent census and ledger verifier inherited from k_order were run with cap5000: 5,000/5,000 complete exact GCD products, 1,006/1,006 deterministic trial prime/direct modular order checks, p_max=11,321,831. The same scripts completed cap10000: 10,000/10,000 and 1,859/1,859. Every prime of joint order ≤M occurs in at least one G(k)=gcd(2^k−1,3^k−1), 1≤k≤M. All factors are deterministic trial primes and the product equals the integer G(k). Each joint order is independently found by direct modular multiplication.
- Cap5000 census is in `exact_joint_order_5000.json` and directly feeds all below strict bounds. Cap10000 ledger is split into four ASCII byte chunks to ease transport; concatenation and SHA provide the exact original bytes. This is only extra census evidence; no strict claim at cap10000.
- `project.py` is an independently written integer bitmask implementation of greedy CRT-primary peeling and quotient-density fan projection. All order caps and quotient m=60 are exact integers; no float comparisons.

## Mathematical scope
Let P be a common multiple of all joint orders and m. For an arbitrary choice of a residue per prime, evaluate 2^a3^b in the torus (Z/PZ)^2. The following conditions suffice to show some exponent pair escapes every chosen prime fibre.

**Peel:** for a prime factor q of P, remove every p whose joint order e is divisible by q if Σ_{p:q|e} 1/q^{v_q(e)} < 1. Hold coordinates other than the q-primary coordinate fixed. The image of the varying pair of q-primary exponent coordinates is the q-primary subgroup of <2,3> mod p, of size q^{v_q(e)}, uniformly attained. Thus the covered proportion for p in that conditional fibre is ≤ reciprocal q-primary size. There exists a pair of q-primary coordinates avoiding the union of all affected primes. Unaffected primes are constant on q-primary coordinates. By induction, an uncovered cell for the smaller pool extends to an uncovered cell of the original. The greedy procedure recomputes strict mass at every peel step; the removal order is recorded in projection.json/narrow.json. strengthen.py re-runs those same exact peel steps from the authenticated ledger before projection.

**Quotient:** for a fixed cell (a,b) mod m, varying the lifts gives a uniform coset of a subgroup of <2,3> mod p of order e/d where d=gcd(e,m). The conditional covered density is ≤d/e in one projected fibre and zero elsewhere. The projected fibres can be produced by 2^(e/d),3^(e/d), because raising to e/d identifies the quotient by the image of m(Z/PZ)^2. When e|m, each prime fibre is exact on quotient cells. Sum integer weights d(P/e) times the largest intersection of each projected fibre with the residual cells, add P times exact covered centre-union cells, and divide by m²P. This overcounts overlaps, giving an upper bound on the true covered density. If the bound is <1, there exists an uncovered exponent pair. Empty choices permitted; non-subgroup residue choices trivially cover no cell. All residue assignments, including a shared multiplier, are covered by this relaxation.

**Strengthening:** exact p31 (joint order 30) can become a fifth centre because 30|60. For every one of the 5,005 combinations of four base centre fibres (5,7,11,13, including empty), compute the ordinary four-centre upper bound, now keeping the p31 leaf separate. If already <1, retain that safe upper bound without branching; otherwise enumerate all 31 choices for the p31 centre and recompute remaining-fibre maximum density. Every parent has either a valid strict upper bound or complete child enumeration. The global reported bound is the maximum of retained parent bounds and recomputed child bounds; not asserted to equal the exact width5 maximum since pruned parents are bounded, not expanded. Small independent exhaustive checks compare branch upper to direct five-fibre-style all-centre traversal and ensure zero false strict exclusions.

## Computed results
At m=60, width4 confirms cap1100 exact bound 576621879109/577152576000 and cap1170 bound 1731098869327/1731457728000. Cap1190 gives >1; this is a failure of the width4 relaxation, not a cover.

| e cap | residual prime count | fifth centre p31 strict upper bound | parent states | pruned | expanded children |
|---:|---:|---:|---:|---:|---:|
|1200|103|2053233915833/2077749273600|5005|4285|22320|
|1250|104|2054450229113/2077749273600|5005|4285|22320|
|1300|106|2056792665209/2077749273600|5005|4285|22320|

All three bounds are strictly below one. The final cap1300 certificate has positive gap 20956608391/2077749273600. Cap1400 strengthening was interrupted after completing the three stated checkpoints; do not interpret that as a negative result. Width4 alone also evaluated cap1500,2000,3000,5000 (all inconclusive).

## Replay
Run in this directory:
```bash
python3 -BO verify_ledger.py exact_joint_order_5000.json
python3 -BO strengthen.py --ledger exact_joint_order_5000.json --caps 1200 1250 1300 --extra 31 --out /tmp/replay_strength31.json
cmp /tmp/replay_strength31.json strength31.json
python3 -B check_small.py
python3 -BO check_small.py
cat ledger_10000_parts/exact_joint_order_10000.part* > /tmp/exact_joint_order_10000.json
sha256sum /tmp/exact_joint_order_10000.json
python3 -BO verify_ledger.py /tmp/exact_joint_order_10000.json
```
Census producer can regenerate both ledgers from scratch. No claim is made about arbitrary receipt parsing or production verifier readiness. PR2 and issues remain HOLD/OPEN; new theorem is bounded-order only.
