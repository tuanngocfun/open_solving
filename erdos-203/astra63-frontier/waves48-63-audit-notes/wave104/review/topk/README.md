# Track 1 independent audit

**Arithmetic:** Direct GMP complete powers and integer GCD, without the supplied Mersenne-fold routine, independently confirm all three restored prime pools. Exact trial division finds no composite. Every listed prime occurs; removing all complete powers leaves residual 1. Results are in `gcd_receipt.txt`.

**Mathematical scope:** For each core assignment, any actual union is bounded by |U| + sum of max residual fibre sizes of base primes + external contribution. On a nonempty residual T, each admissible external prime has a maximum fibre size at least 1. Choosing K maximizes the sum at the top K residual weights; if omitted candidate primes are proved singleton on the whole grid, they contribute zero excess. Empty T contributes zero. Finite full sieve and disjointness are essential. Positive results certify impossibility only for the specified K admissible distinct external primes; an upper bound on this objective crossing n does not itself exhibit a feasible cover. In particular K_max is the largest K certified by this bound, not the true maximum number of extra primes compatible with an actual global covering. The actual cover can always extend empty core choices to nonempty fibres (without losing any already covered points), making the restricted nonempty core search sound for exclusion even if objective monotonicity itself is not established.

**General-purpose limitations:** The Python wrapper's PASS condition compares fixed-list constants and an upper ordering relation, but does not bind expected universal threshold values, the full base pool factor product, or the full candidate population to its fixture. Numbers in the canonical fixture must be verified externally. The engine uses GMP's primality predicate, but these concrete base and external primes are all covered by deterministic trial division/sieve. Independent verification of the stated pools removes that reliance. General scope must retain the cutoff and independent K condition.

**Independent replay PASS:** A separate C++17 implementation stores complete residue fibres as `std::bitset<2000>` and computes residual maxima and a max-rank heap with independent finite Eratosthenes sieve. It agrees exactly with all four stock reported thresholds (both truncated and restored pools), fixed-list bounds, and heavy candidate counts; 2880 core choices per case, 11520 across four. The finite candidate universe has 1776 heavy primes before base subtraction for q>500. Direct 50-prime counterexample replay matches 944 core covered points, 1722 base total, 281 external residual sum, B=2003.

| L | q min | Fixed trunc/full | Universal truncated K (B→next) | Universal full K (B→next) |
|---|---:|---|---|---|
| 10004400 | 1000 | 1949/1962 | 49 (1998→2003) | 46 (1996→2001) |
| 10208880 | 1000 | 1938/1943 | 76 (1999→2003) | 74 (1996→2000) |
| 10462320 | 500 | 1918/1924 | 63 (1997→2002) | 62 (1998→2003) |
| 10462320 | 1000 | 1938/1944 | 77 (1999→2003) | 75 (1997→2001) |

**Reproduction** (in this directory):
```sh
g++ -O3 -std=c++17 -Wall -Wextra -Werror exact_pool.cpp -lgmp -o /tmp/w104_exact_pool
/tmp/w104_exact_pool < gcd_inputs.txt > gcd_receipt.txt
g++ -O3 -march=native -std=c++17 -Wall -Wextra -Werror independent_finite.cpp -o /tmp/w104_finite
/tmp/w104_finite < finite_inputs.txt > finite_receipt.txt 2> finite.log
python -B counterexample.py
python -BO check_receipt.py
```

This is evidence of the actual finite rows; it does not establish a standalone verifier for arbitrary fixture/inputs. The cutoff-free extension is handled by a different specialist. No new canonical exclusions are promoted from these conditional hybrid bounds.
