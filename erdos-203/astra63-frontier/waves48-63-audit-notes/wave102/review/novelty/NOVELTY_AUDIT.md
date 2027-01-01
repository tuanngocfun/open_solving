# Wave 102 novelty and scoped finite ledger

**Vote:** Ratify the 32 explicit period certificates if independent complete GCD factor verification and exhaustive fan replay pass. HOLD PR #2 and issues #3/#4. Keep canonical GE100 **557/557** unchanged. The 32 explicit Beyond-GE100 labels form a distinct ledger cohort; no claim of a new universal theorem or solving Erdős #203.

## Distinct period IDs and divisor overlap

Pinned parent checkout: `c66d7a22aaa848c04c52fe5e94de87047c4474e9`. Read W101 `review/finite_ge100_register.json`; inherited 160 and new 397 disjoint exactly union 557. All 32 W102 labels strictly exceed 11M, distinct from and neither divide nor are multiples of any of the 557 labels. There is no internal pair of distinct W102 labels with one dividing the other. None of these 32 labels divide the named prior periods 55,440, 65,520, 12,252,240, or 232,792,560. None coincides with or divides/is a multiple of a distinct 16-period W102 factorization-register label.

An exact divisor enumeration yields:

| Family | Distinct positive divisors |
|---|---:|
| W101 canonical 557 | 37,097 |
| W102 32 labeled certificates | 3,887 |
| W102 ∩ W101 | 3,390 |
| W102 ∩ N17 | 372 |
| W102 ∩ N19 | 588 |
| W102 ∩ W100 named 55,440/65,520 | 168 |
| W102 ∩ union of all listed above prior families | 3,391 |
| W102 minus that listed union only | 496 |

The raw sum of W102 divisor-family sizes is 12,218; overlaps prohibit counting this as new evidence. Likewise **496 is not a global discovery count**; only a difference relative to these specifically enumerated prior families, not every earlier exclusion theorem or historical period. The exact 32 IDs are the recommended ledger unit.

## Theoretical novelty and independent proof value

Every admissible pure covering prime lies in the distinct support of `G(L)=gcd(2^L−1,3^L−1)`, since the joint order divides L. Every W102 supplied factor list has 148–179 distinct primes. If complete and prime (separately audited) and the old v9 theorem is accepted, each pure cover is excluded because the v9 Theorem 1.4 requires at least 1,200 distinct fixed primes for a pure cover (no upper bound on period or order). Therefore these are valuable newly audited explicit finite certificates using separate fan counting, not new theorem-level obstructions beyond cardinality. Multiplicities do not increase the number of permitted distinct prime cosets. A pool having ≥1,200 primes merely passes a necessary screen; it does not refute the theorem or establish a cover. In particular the 1,424-prime truncated ultra_hp19 diagnostic is not a counterexample to v9.

Independent exact joint-order recomputation (p−1 factored by trial division, pow reductions and minimality rechecked for each prime) establishes that all listed joint orders divide their L. None of the 32 complete-pool labels qualifies by the prior 35,000 order cap or the 53-smooth plus 100,000 order-cap theorem. Thus the v9 cardinality observation is decisive among these broad inherited routes; the fan receipts offer an independent narrower finite mathematical method.

## N17/N19 correction

The phrase `FACTORED_OPEN_FRONTIER_PENDING_DEEPER_FAN` should mean open to this particular fan method, not a previously unexcluded pure periodic case. The repository already contains:

- `erdos-203/period-12252240/period.tex` and `Period17.lean`: exact finite arithmetic + three-prime line proof, strict bound 69743/70720 < 1.
- `erdos-203/r-primary/README.md`, `paper.typ` and `Period19.lean`: prior r-primary product measure obstruction at N19 = 232,792,560 with bound 71,495,179/119,439,360 < 1; N17 improves to 93,511/165,888.
- The prior N17 Lean certificate's 192 prime-power pairs and N19 JSON's 322 pairs match W102's register exactly. Four W102 register labels divide N19 (12252240, 232792560, 6846840, 116396280); earlier N19 exclusion extends to them. All 16 purported complete pools (≤322 primes) are also covered by the v9 cardinality criterion conditional on the prior theorem and exact completeness.

This audit does not independently replay the full older v9 or N19 proof; it establishes the exact scope and overlap with the earlier named claims and factor receipts. W102 pure-pool certification remains useful independently of the older theorem. No claim about arbitrary hybrids or actual prime existence follows from excluding fixed finite prime covers. Replay with `python3 -BO check_novelty.py W102_INPUT_DIR PRIOR_REPO novelty.json`.
