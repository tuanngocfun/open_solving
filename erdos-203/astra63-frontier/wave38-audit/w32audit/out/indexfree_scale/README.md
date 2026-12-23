# Extended index-free directional capacity scan (M=1)
Exact integer computations; no primality factorization, no restriction on prime value p or index (p−1)/e. Uses the proof and support extraction in ../indexfree/PROOF.md, replacing rowwise polynomial multiplication with grouped binomial convolution. The independent verifier uses the all-proper-divisor support stripping and direct modular-power bucket method from the indexfree council, not short relation vectors.

| q | Largest B certified (tested up to B=200/600) | Largest B by older count/direction/Jamison tests | N | D | surviving coefficient | first B not certified by tested methods |
|---:|---:|---:|---:|---:|---|---:|
|17|149|125|32|13|$[X^{16}Y^{16}]=3\pmod{17}$|150|
|19|179|179|36|19|$[X^{18}Y^{18}]=9\pmod{19}$|180|
|23|223|194|44|19|$[X^{22}Y^{22}]=1\pmod{23}$|224|
|29|293|293|55|28|$[X^{27}Y^{28}]=5\pmod{29}$|294|
|31|335|285|60|25|$[X^{30}Y^{30}]=15\pmod{31}$|336|

Interpretation: In an inclusion-minimal pure finite cover, if the maximal q-adic depth is **exactly one**, some maximal-layer row e=qs must have s>B for the certified B in the table. This is a necessary condition under the fixed cofactor bound, not a global contradiction. The first unproved B is not a positive cover witness. Polynomial-only improvements extend cofactor thresholds by +24, +29, +50 for q=17,23,31 respectively.

The scan uses the factorization-free upper capacity for each direction, obtained by taking gcd of the primitive order gcd with an integer relation whose annihilator direction is the given projective normal. Each capacity upper-bounds the number of distinct primes of that order/direction because p≥e+1. Cumulative histograms enlarge every possible actual layer. If their homogeneous polynomial has a nonzero central coefficient, every choice of offsets fails to cover F_q². A certificate for the enlarged histogram applies to all smaller subfamilies by monotonicity of existence of a cover, without requiring that the certificate formulas themselves be monotone. The independent audit reproduced the complete histogram and listed coefficient for every best threshold.

Replay:
```sh
python3 -B -O scan.py --B 200 > scan.jsonl
python3 -B -O scan.py --q 23 29 31 --B 600 > scan_extended.jsonl
python3 -B -O verify.py
```
