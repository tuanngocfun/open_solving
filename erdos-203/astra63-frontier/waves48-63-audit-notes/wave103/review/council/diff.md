# Council: finite-difference tail — scoped PASS

Peer independent proof checker (diff_check.py, -BO, saved diff_check.json) verified **2,844** complete recursive Lucas proofs (prime 2 base), **1,837** factor products, and **5,511** exact integer log floors using repeated division versus direct powers. Direct pair enumeration and residue counts independently reproduce full-square 961 points, 1,860 sign-difference classes, 1,996 heavy primes, excess above 1M = 827; exact 900-point prefix instead has 1,769 classes, 1,884 heavy primes, excess 766. Full-square bound is conservative, not an exact prefix statistic.

The proof needs two *distinct sign classes* for a triple, not two distinct numeric stripped values. Example 9,16,72 all share residue 2 modulo 7 and every stripped pair difference is 7. Producer retains classes when counting even though numerical factorization cache deduplicates: no loophole. If two sign-distinct differences share a prime, this is only necessary for triple occupancy, not sufficient.

For q>Q>1, the product of distinct such primes dividing a stripped difference is at most its absolute value, giving exact floor(log_Q D*) bound. For K fixed external primes, weight sum at most K plus global heavy excess; no uniform finite bound over arbitrary K. Does not establish global hybrid exclusions or closure.
