# W85 T05/T07 independent targeted review

**PASS (targeted independent checks; inherited classification, not a new theorem).** Baseline 3c8d5de9b4fe4302ebfb6fded8e3049ca567d705. The direct peer (peer.py/json) checks six manifest inventories, each payload digest, exact membership and central pin binding. Counts: W82 source/review 14/71; W83 14/86; W84 14/89. The W79 shipped certificate is not directly listed in the central pin cache, but is independently byte-identical to the directly pinned regenerated certificate and the hardcoded W83 digest. The generator and 48-row residual log pins match.

Independent factor product/ledger identity checks for all 45 nontrivial residuals and independent recursive Lucas/Pocklington verification give 90 distinct residual prime factors (79 below 2^64, checked with SymPy's deterministic range, and 11 large roots), 100 nodes including leaves. The two finite ledgers have disjoint 86 unique keys: 78 specialization roots (74 eliminated, 4 local covers, zero undecided), eight separate exceptions (4 eliminated, 4 local covers, zero undecided). Independently enumerated each of the eight explicit A×B covers, 495 total pairs, zero uncovered; the integer m=-1 witness covers all 88 pairs. These direct checks confirm witnesses and counts, not all elimination derivations. Separately reran the existing direct finite-field matrix rank checker from W81: 75 rank-two M2 keys, 112 distinct legal M3 rank-drop roots, exact agreement with prior ledger. T05 source runs W83 T04/T06 again; the 116 Bezout identities and classification are inherited, not a new W85 derivation.

## Gate qualifications

- T05 only permits a prior W83 T06 HEAD mismatch when its errors are empty and its sole failing check is that HEAD comparison; the mathematical checks are required.
- T07 calls W83 T09 and permits its historical HEAD mismatch. However, old T09 sets the governance flag false when the head differs and suppresses governance_assertion_failed unless that old HEAD matches. W85 T07's waiver tests only the old errors list; it should explicitly require all nested verdict_checks/integrity_checks and AST checks true. T07's W83/W84 manifest check is only file existence; separate central pins, T06, and the independent peer verify bytes and memberships. The source's fixed governance labels are not proof of live GitHub state. On the actual pinned inputs this does not overturn the numerical certificate result. Require independent live PR/issue status before merge decisions.
- T05's finite ledgers are not general classifications: canonical v2=0,v3≠0 only for beta=11 proper primes; char0 62/63 only nonzero-v2 branch with normalization over algebraic closure, four generic rank-two shapes separate. The two singular h4 subbranches are finite local coefficient arguments, not arbitrary actual-prime lifts. Higher reciprocal B tails cannot be omitted past W11. No closure of original all-k or 48-row general H3 obligations follows.

**Recommendation: retain Issue #4 OPEN and PR #2 HOLD.**

## Replay

```sh
python3 -B -O peer.py --repo CHECKOUT --source W85_SOURCE --out peer.json
B=CHECKOUT/erdos-203/astra63-frontier/waves48-63-audit-notes
ERDOS_REPO_DIR=CHECKOUT python3 -B "$B/wave81/review/m3m2/direct_rank.py" >direct_rank.json
```
The peer uses exact integer arithmetic (including deterministic SymPy primality on leaves below 2^64); the separate existing rank command uses finite-field elimination.
