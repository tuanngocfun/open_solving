# Independent Council — Lean 4.19.0

**Vote: RELEASE the separately repaired proof, HOLD the stock Wave104 Lean file and any general/global claim.**

I independently invoked the official Lean 4.19.0 executable (commit 6caaee842e94) on `review/lean/W104TopKResidual_repaired.lean`, exit 0, no diagnostics (see `council_lean_compile.rc` and log). This is an independent compile, not the source team's static hygiene gate. Comparing textual theorem signatures up to the proof delimiter finds 56 existing declarations, zero changed, and one new helper `sum_append_nat`. The patch corrects proof elaboration only; theorem statements are untouched. Existing stock diagnostics remain eight failures per specialist's direct compile.

The soundness statement requires strict bound for **every** center assignment, distinct external primes (Nodup), membership of every external prime in the explicitly supplied finite list E, and length at most k. It proves existence of an uncovered grid point only under all those premises. It does not bind E to a complete prime census, establish an independent global upper bound k, or certify the four large top-K rows. The abstract theorem works with generic Boolean cover predicates and should not be described as formalizing Erdős #203 in full.

Independent arithmetic for the concrete example: gcd(2^12−1,3^12−1)=455=5·7·13; on the 4×4 grid, fibre maxima for base (5,7,13) are (4,3,2), and for E=(11,31,41,61) are (2,1,1,1). Thus sum of base maxima plus largest two external maxima is 9+3=12<16. Q is restricted to ≤2 distinct members of these four primes. The result covers arbitrary natural m under this finite scope; it does not exclude unlisted primes or prove a universal K premise. Issue #4 remains OPEN; no general frontier promotion.
