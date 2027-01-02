# Council adjudication: scaling census and cardinality

**SCOPED PASS, correction required.** Independent alternate direct sieve and
modular scan confirmed 78,498 primes up to one million and exactly 1,424 primes
p>3 in the reported ultra_hp19 pool at L=1,057,002,999,212,160,000, maximum
994,501. Every reported prime's least joint order is verified by prime-factor
minimality of the order and modular tests for 2 and 3. The entire ordered
prime list equals the directly screened prime list. Independent iterative
set generation yields 21,913 17-smooth periods <=50M, of which 10,082 are
multiples of 12. This corroborates the scaling specialist's census correction.

Preprint at `erdos-203/preprint/main.tex` lines 108–110 states that every
finite pure cover and specified polynomial-coset hybrid cover uses at
least 1,200 distinct fixed primes p>3. This is a **necessary lower bound on
cover cardinality**, not a cap on candidate support of G(L). The 1,424
small-prime pool passes this necessary screen, but does not break the
theorem or establish a cover. Conversely, if accepting the cardinality
theorem, every complete pool of size <1,200 is already obstructed by that
theorem: a direct fan proof is useful independent evidence, not a new
consequence of the old theorem. Truncated pool counts are not complete
factorizations; prime factors beyond the sieve ceiling are not covered.

Next steps, ranked for mathematical impact:

1. Seek an obstruction genuinely applicable to >=1,200-prime pools,
   respecting unknown tail factors, or an analytical reduction of eligible
   periods via order structure rather than increasing the census window.
2. Prioritize original H3 all-row, singular m=1 and finite-field/arithmetic
   transfer requirements, which are materially different from counting
   more small pools.
3. Preserve exact finite witness receipts and fix documentation: report
   21,913 total / 10,082 multiples of 12; replace "v9 threshold broken" with
   "cardinality screen passed"; retain distinct prime sieve scope and
   never use truncated pool fan margins as complete exclusions.

Independent test: `python3 -BO scaling_check.py` in this directory; see
`scaling_check.log`. No closure of issues, or general Erdős conclusion.
