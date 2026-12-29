# Wave 81 T06 independent review

**PASS as a bound in the stated abstract mass/capped-slot relaxation. HOLD globally.**
Pinned input `d8b90c1ecadac036fc0fdc9e2e0626ac85fd5b8e`. Live source replay with `ERDOS_REPO_DIR=<pinned checkout> python3 -B -O w81_t06_m6_w64_1412_and_audit.py` exited 0, 11,042 ms, 6,144 capacity rows, all checks true. It reconfirms W32 1035/1046, W64 1372/1412. The proposed extended unfiltered atom set (25 and 121) is not superadditive, so no unfiltered gain is claimed.

## Exact independent lower bound and formula ceiling

For each low-slot configuration, let d=p^a denote the maximum power of p dividing any low slot. The global maximal power must be at least d and divide at least p slots, hence at least max(0,p - number of low slots divisible by d) tail slots are divisible by d. If every subset J of a set of these different-prime atoms satisfies h(lcm(J)) >= sum_{d in J} h(d), where h(d)=1/123 - 1/(least multiple of d >=123), the sum of their required penalties is a valid lower bound on tail penalty. This avoids double debit even if demands overlap.

The self-contained independent checker `independent_ceiling.py` factors small low slots directly, enumerates all 8192 low selections and verifies all subsets with exact rational arithmetic. It confirms the source's maximal safe offset 8855759/16789500 and deficit at 1411 of 16741/16789500 > 0. Summing all atom debit regardless of overlap (an optimistic strengthening of that specific formula, not an independently valid bound) gives maximum offset 6637838/12592125 and deficit 16537/12592125 < 1/123. This is a ceiling for the debit-formula method, **not on its own a proof of exact optimum in the entire cofactor-law relaxation**.

## New sharpness witness for the abstract relaxation

A valid exact 1412-slot multiset can in fact be exhibited:
- one each of 2, 42, 60, 72, 78, 82, 100 and 104;
- 1382 copies of 123; 5 copies of 125; 6 copies of 126; 11 copies of 130.

All selected low slots satisfy the inherited caps. For each prime p dividing any slot, the largest p-power d and count of multiplicity-bearing slots are (p,d,count): (2,8,2), (3,9,7), (5,125,5), (7,7,7), (13,13,13), (41,41,1383). These counts meet the required >=p cofactor law. The mass is exactly 8063663/671580 = 12 + 4703/671580. Thus K=1412 is feasible in the specified low-capped, unrestricted-tail mass/cofactor model, and the preceding certified lower bound makes it its **actual abstract optimum**. This proof is stronger than the no-superadditivity formula ceiling alone.

Reproduce: `ERDOS_REPO_DIR=<pinned checkout> python3 -B -O independent_ceiling.py`. Exact output in independent.json, exit 0. No claim of compatibility with genuine prime orders, further caps, projection constraints or CRT. No implication of actual-cover feasibility, global optimum or closure of B1–B5/Issue #4. Keep PR #2 HOLD.
