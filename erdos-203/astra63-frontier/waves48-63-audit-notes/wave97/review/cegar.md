# W97 M2 CEGAR independent live audit

## Mathematical scope and implementation

- For each eligible prime p, the selected point (a,b) imposes the required residue r_p(a,b)=-(2^a3^b)^(-1) mod p. The represented residue variables are one per distinct (p,r); a positive clause requires at least one prime to cover each point, and the AMO condition permits at most one residue for each prime.
- Stock OR-Tools uses AddBoolOr and native AddAtMostOne (not the pairwise CNF clauses themselves), which has the same projected semantics. verify_sat_witness_crt decodes each solution into an integer multiplier matching chosen congruences and direct modular coverage for every selected point. Unchosen primes are assigned zero, which never covers a point and is allowed for an unconstrained physical multiplier. If a future narrower model insists on all multipliers being units modulo every pool prime, extend unused primes with arbitrary nonzero residues and revalidate uncovered points under that extension; the present finite UNSAT implication does not require such a restriction.
- Any new uncovered point is a necessary point constraint, not an exclusion. The finite CRT witness covers the accumulated subset only; random search failure to find an uncovered point is not a global cover proof. A solver UNSAT status alone is also not a proof: the stock harness deliberately leaves full_grid_excluded_certified: false. No new period is excluded here.
- Stock harness CLI exposes --max-steps, not a 120s global timer. Per-step native CP-SAT timeout is 10s; the CNF construction and counterexample checks are outside that timer. A max-step limit alone is therefore not the claimed 120s budget. The 12-file W97 ZIP contains no raw 328/371-step receipt or retained chosen residues/CRT integers for those claimed pilots. Do not label those exact counts independently reproduced.
- The stock returned trace lists only new uncovered point and counts, not the selected residue vector, integer multiplier, initial point set, search iteration count, or full proof-binding digest. It is not adequate as a standalone mathematical witness replay receipt. The independent audit wrapper retains all selected residues, CRT integer, initial point set, each newly verified necessity, exact CNF digest and count. Every step is checked against direct modular multiplication, separate from the stock inverse-residue counterexample search.

## Independently executed replay

The audit used the untouched W97 source with default seed_int=2026097, seed size 30, OR-Tools 9.15.6755, and both targets concurrently (2 worker threads each). The outer process deadline is 120 seconds per target; the wrapper stops scheduling new iterations once 118 seconds elapse, allowing limited completion time for the active iteration. If an active iteration crosses the outer deadline the verified partial receipt remains and the uncompleted iteration is not counted. This is not a machine-identical replay of the original summary's runtime.

```sh
PYTHONPATH=PATH_TO_DEPS timeout 120s python -BO cegar_replay.py /path/to/w97/source 55440 > cegar_55440.jsonl
PYTHONPATH=PATH_TO_DEPS timeout 120s python -BO cegar_replay.py /path/to/w97/source 65520 > cegar_65520.jsonl
python -BO cegar_receipt_verify.py cegar_55440.jsonl cegar_65520.jsonl
```

The independent receipt verifier rederives G=gcd(2^L-1,3^L-1) with exact integers, trial-divides every prime, proves the pool complete by stripping all prime powers, reconstructs the seed and each selected-point set, checks CRT and every modular cover/uncovered assertion, recalculates all canonical clause counts and checks canonical DIMACS SHA-256 independently on first/middle/final verified iterations.

## Scaling diagnosis

The actual CP-SAT solve already uses linear-size native AMO constraints in its model. Nevertheless build_canonical_cnf constructs a quadratic pairwise clause ledger *and* DIMACS text on every iteration, solely before the CP-SAT solver rebuilds a different compact native model. This materialization is redundant for exploration and consumes time/memory. It also breaches the proof checker cap of 200,000 clauses. Actual traces first crossed the cap at 113 points (L55440; 199,932 AMO + 113 positive clauses) and 114 points (L65520; 202,775 AMO + 114 positive clauses). These independent observations support the claimed bottleneck, not an exact universal threshold.

Recommendation: decouple canonical arithmetic/point/variable-map generation from proof-specific CNF materialization. Experiment with the existing native AMO model without allocating the quadratic ledger; retain input identity, required clauses and verified witnesses for every CEGAR step. For independent proof release, add a versioned and independently proved sequential AMO encoding (auxiliary variables constrained with existential projection), regenerate the exact proof CNF and check the proof against that deterministic mapping. Keep pairwise encoding as a small-instance oracle. Do not raise proof caps or accept unsupported inference formats merely to obtain a proof receipt.

## Terminal results

| Target L | Verified SAT steps | Point sets | Last verified CNF | Elapsed at terminal receipt | Process exit |
|---:|---:|---:|---|---:|---:|
| 55,440 | 114 | 30 to 144 | 143 points; 5,163 variables; 302,286 AMO clauses | 118.5037 s | 0 |
| 65,520 | 115 | 30 to 145 | 144 points; 5,223 variables; 299,663 AMO clauses | 118.8601 s | 124 |

Both runs emitted explicit terminal "budget_reached" receipts and no full-grid exclusion. L65520 produced its terminal JSON before its 120s process deadline but returned exit 124 from the outer timeout (likely interpreter cleanup, exact cause not determined). We report its 115 fully retained and independently replayed steps, not a successful clean process exit. No unsupported final status asserted.

The independent post-run verifier exited 0: all 229 SAT witnesses and uncovered-point constraints passed, all 229 clause-count ledgers matched, both complete prime factor pools proved, and 6 sampled first/middle/final CNF digests recomputed bit-for-bit. Receipts and scripts are included: cegar_replay.py, cegar_receipt_verify.py, cegar_55440.jsonl, cegar_65520.jsonl, cegar_exit.txt, cegar_verified.json.

- L55440 JSONL SHA-256: 160f59025e6ebcae119f58b2a81b1c1fba09449186a4d6c0e1a5f19de873f415
- L65520 JSONL SHA-256: e7ba27009cfe2383da1d46874222ff9c3eab43832a39388982c0f6e901abb5bf

**Scoped PASS** for the observed restricted SAT steps and bottleneck; **HOLD** for full-grid results or exact original 328/371-step reproducibility, either new period, Batch 1B, global proof, PR merge, or issue closures.
