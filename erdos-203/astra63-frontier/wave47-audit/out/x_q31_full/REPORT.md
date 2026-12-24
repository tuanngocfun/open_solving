# Bounded q31 continuation of local four-direction classification

## Finalized scope and arithmetic (updated after process completion)

From the prior q31 H-blind universe of 734 canonical profiles, 113 parity covers and 175 min-size 3/4 cases were settled (174 excluded, 1 cover). This run targets exactly the other 446. It uses a bounded elapsed-time budget of 92 s soft limit for the recursion sweep and 2.5 s/20,000 retained states per profile. Timeouts are not exclusions.

- 446/446 tested by full moment recursion.
- 325 exclusions, 114 explicit covers (each verified directly across all 961 points with exactly 60 distinct lines), 7 timeouts.
- No not-run profiles in the completed original run; snapshot_391_summary.json preserves the interim 55 unresolved cases.
- A separate fixed-seed 2-row cycle witness search independently found 52 direct covers; of these 45 already had moment witnesses, and all 7 timeout cases were recovered. Search failure is not an exclusion.
- Final exact disjoint accounting: 734 = 499 excluded + 235 covered + 0 unresolved.

The 55 initially outstanding profiles appear in snapshot_391_summary.json; their later separate repeat all agreed with the completed run. No global Erdős #203 claim.

## Mathematical and implementation changes

The moment recursion from ../d_m3/REPORT.md is generalized to allow first moment of C,D nonzero after A,B centered: expand the two first-order equations, enumerate all solutions, quotient by actual common field scaling, then at weight 2 and 3 apply the stabilizer of all previous coefficient vectors. The centered small-root prefix feasibility test is deliberately disabled for noncentered sets; full-polynomial root counts and direct grid tests remain exact. Per-case timeout raises a distinct status, never ELIM.

For the cycle search, choose an S4-equivalent representation with alpha=2, normalize A={0,1}. Use disjoint directed cycles with steps −1 and −1/m to assign one outgoing edge per B point. A step −1 assigns its start to C, and a step −1/m assigns m times its start to D. Any successful candidate is directly evaluated as an actual 60-line cover on the whole grid; randomized candidate generation supplies no negative evidence.

## Files

- full31.py: bounded exhaustive necessary moment recursion, explicit leaf coverage check.
- full31_results.json and replay.log: actual completed run (walltime cutoff can affect replay length).
- cycle31.py and cycle_witnesses.json: deterministic seed search and direct witness data.
- verify_witnesses.py and new_witnesses.json: independent direct verifier and extracted 114 moment witnesses.
- reconcile.py and summary.json: independent direct verification of all new witnesses, disjoint profile accounting, and unresolved register.
- census.json: pinned profile selection from prior census.

Run verification of saved evidence with python3 -B -O verify_witnesses.py and python3 -B -O reconcile.py. All use Python stdlib only. Independent council review is required before release of new exclusions.
