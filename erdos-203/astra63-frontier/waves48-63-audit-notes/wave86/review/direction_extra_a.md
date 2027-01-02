# Wave 86: independent directional promotions (ranks 2–4)

Three distinct known-only directional hits now have complete GCD and AP residual-bin certificates in the finite-period model. Each checked exact upper bound is strictly smaller than one.

| Period | Known distinct primes | Residual | Directional tail | Total upper bound |
|---:|---:|---:|---:|---:|
| 10824660 | 76 | 60618097 | 1/360822 | 2281591/2706165 |
| 10381140 | 85 | 1 | 0 | 1250927/1483020 |
| 10214820 | 85 | 40859281 | 1/3404940 | 2873483/3404940 |

Independent direct GMP computation of $G=\gcd(2^L-1,3^L-1)$ agrees exactly with modular GMP computation in all three cases. A separate direct Eratosthenes sieve strips every prime through 22 million from $G$, compares the resulting prime sets against the pinned census, and checks exact joint orders and valuations. The nontrivial residuals are partitioned by ascending exact order, using gcd and complete prime-power stripping; product reconstruction and a conservative arithmetic progression distinct-prime cap are checked. No residual probable-prime assumption is used. All direction witnesses use $q=3$, $k=2$, normalized direction $(1,2)$, and two selected primes 7 and 37.

For residual order $d$ and distinct-prime upper cap $c_d$, the worst-case contribution to the directional conditional mass bound is $c_d/d$ for $q\nmid d$ and $q c_d/((q-k)d)$ otherwise. The retained stripes contain at least $q-k$ of the $q$ projected translates because selected parallel lines occupy at most $k$. Other known directions contribute their uniform average; remaining lines in the selected direction are bounded pessimistically by the inflated mass. A strict upper bound below one contradicts coverage in at least one retained stripe.

## Reproduction

The files `direction_extra_a_gcd.cpp`, `direction_extra_a_direct.tsv`, `direction_extra_a_modular.tsv`, `direction_extra_a.py`, and `direction_extra_a.json` contain the producer, two route outputs and verification. Compile the new direct producer with `g++ -O3 direction_extra_a_gcd.cpp -lgmpxx -lgmp`; the separate modular GCD producer is pinned Wave 85's `review/council/promotion_modular_gcd.cpp`. Run each with the three periods listed above. The checker accepts `--direct`, `--modular`, `--census`, and `--out` paths; the census is the same W84 22-million-prime census input used by W86 T03 and its SHA-256 is verified. Actual run used Python's optimized mode (`python3 -B -O`) and returned PASS.

Scope: these are pure finite fixed-period exclusions, not recovery of missing historical artifacts, an unrestricted-lifting claim, or a proof of Erdős Problem 203.
