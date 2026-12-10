# Period 65,520: independent replay of the relaxed line bound

The [October 14 entry](https://erdosproblemaday.com/day/203-the-quotient-lemma-lines-close-the-open-pools)
reports a value near 0.8322 for the slope-(1,1) perfect-power
relaxation at period 65,520, with an explicit caveat that the
perfect-power encoding had not had a second review. This replay
uses an independently written integer model and an exact rational
tail bound to recover its value **3635/4368**.

From the repository root:

```sh
uv run --with ortools==9.14.6206 python3 erdos-203/combined-screen/tools/replay_hybrid65520.py
```

## Verification boundary

- The 56 eligible primes are independently checked by trial division and
  division of the exact gcd of `2^65520−1` and `3^65520−1` down to one.
  The joint orders and orders of 6 are recomputed by modular powers.
  An omission test removes prime 5 and must fail the completeness check.
- In slope (1,1) a prime reaches one class of lines modulo
  `i = e_p / ord_p(6)`, where it has conditional density `i/e_p`.
  The least common multiple of these indices is 16,380. Every prime
  gets an arbitrary phase, even if a perfect-power residue requirement
  would disallow it. The model simultaneously credits all the algebraic
  classes from Corollary 4's model; a cover using a subset cannot do better.
- The algebraic class `qZ²` contributes `1/q` on line classes divisible by
  `q` if `q` divides 16,380, and uniform average `1/q²` otherwise.
  The fourth-power class contributes `1/4` on class 2 modulo 4.
  For any finite set of odd primes outside 16,380, the uniform mass is at
  most `4963121148251/200000000000000`, by rounding a prime sieve sum
  upward and using the integral bound for the remaining reciprocal squares.
  This fits within `1627/65520`, so adding it to the constant prime
  contribution is bounded by the published `61/140` used in the model.
- CP-SAT reports OPTIMAL for the integer model; the script recounts the
  selected offsets by exact fractions on all 16,380 line classes.
  The upper-bound assertion uses the integer solver, not a standalone
  UNSAT proof trace. The exact witness recount by itself checks only
  the attained value, not maximality.

Both 65,520 and [55,440](PERIOD_55440_HYBRID.md) divide the manuscript's
`lcm(1,…,19)`. Corollary 4 already gives the corresponding finite
hybrid exclusions. These replays independently check particular
periods and quantify slack, not a new obstruction beyond that scope
or a solution to #203.
