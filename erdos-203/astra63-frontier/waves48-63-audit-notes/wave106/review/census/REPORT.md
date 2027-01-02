# Track 7 independent census audit

PASS exact finite census, already present in prior mod-36 proof. Input supports at 10k/20k/35k have 1859/3469/5713 unique primes respectively and agree exactly under restriction with prior repository `order35000_pool.txt` (not a new order bound). Independent integer trial division and minimal order tests `pow(2,e,p)=pow(3,e,p)=1` plus every prime divisor q of e checked for minimality passed 5713/5713; maximum p=40627777. Native GMP direct gcd(2^d−1,3^d−1) all d=1..35000, dividing all listed powers for every divisor order, confirmed all residuals 1. See gcd.json (all executed, Werror compilation). No arbitrary prime size cutoff. Every listed prime is actually present at each appropriate order.

Density tail (sum gcd(e,36)/e weighted over prime/order pairs), computed exact Fraction before rounding: 71.880056% for 1350<e≤10000, 72.530496% for 10000<e≤35000. Stock output matches rounding. Python -B and -BO independent output byte-identical. No global extrapolation supported.

Stock track7 code only counts and uses floating-point density over supplied data; it does not prove completeness or validate primality, and should not be described as a stand-alone certificate. Independent replay here fills this gap for these exact files.

**Correction (W106-C5):** raw GCD maximum is 410 bits, not 50 as asserted by CLAIMS.json and WAVE106_VERDICT.md. Concrete example L=32760 independently computed with Python stdlib `math.gcd((1<<32760)-1,3**32760-1).bit_length()==410`. C++ exact full traversal also finds maximum 410. Unless 50 refers to a different, explicitly specified residual, amend the claim. This discrepancy does not invalidate complete support because all exact residuals are one.
