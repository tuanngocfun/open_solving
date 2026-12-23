# Independent council: exact repaired two-fibre obstruction

**PASS, finite all-index pure-cover scope.** Independent replay of all six periods, using a fresh odd-index Eratosthenes sieve, direct complete gcd factorization checked to cofactor 1, independent minimal joint order via gcd(L,p−1), and projective directions from characters at the actual CRT fibre step L/q. No prior producer imported. Every extracted prime is independently trial-division certified. The largest prime in these six universes is 1,153,153. Grouped binomial coefficient convolution independently replaces rowwise polynomial multiplication.

For distinct q,r with exactly one q and r factor in L, write L=qrB. A prime cell is empty or a coset of the character kernel on (Z/LZ)^2; by CRT it is a product of primary-coordinate cosets. The c00 union is strictly smaller than the base (Z/BZ)^2 since sum 1/e<1. Fix an uncovered base point. For any uncovered first-fibre P, every covering second-fibre row must be among the c01 catalogue or mixed rows active at P. Adding inactive/empty catalogue lines of their prescribed normals can only enlarge the set. Therefore the actual active mixed subset is eligible under every sound necessary histogram test. These tests are area; unoccupied parallel line; dual Jamison with D≤q and N≥q−1+D; and a surviving degree-N central coefficient of the homogeneous product. For Jamison, select a missing dual line through the point O dual to the primal line at infinity, make it the dual affine infinity, then add q−D points on the missing parallel O-direction lines. The affine blocking theorem implies N+q−D≥2q−1. A universal line-cover lower bound 2q−1 is false. The polynomial top coefficient test is sound since reduction by X^q−X,Y^q−Y cannot replace a lower-degree term with a degree-N term; degree-N monomials having both exponents<q survive unchanged.

Each nonnegative edge weight is on a different-first-normal pair. Each such pair contributes to at most one point P in the first plane, regardless of coincident parallel lines. Every eligible mixed subset has cumulative weight ≥1 by the exact rational dual check. Summing over uncovered points gives |U|≤floor(total edge weights), also ≤floor(edge count/minimum eligible edge count). Add U arbitrary parallel lines of one chosen direction to c10 (padding with arbitrary lines if fewer than U points remain). That enlarged family would cover the plane, contradicting the recorded obstruction. This avoids assumptions of distinct offsets or concurrency. Relaxed eligibility was observed upward closed on every tested row (no nonmonotone inclusion edges); correctness does not rely on this because every eligible subset was checked, not just minimal subsets.

| L | complete primes | all subsets | eligible | U upper | final obstruction |
|---:|---:|---:|---:|---:|---|
|120120|55|2048|1|1|Jamison N16,D9|
|180180|63|16384|6690|4|Jamison N18,D9|
|240240|67|8192|1195|2|Jamison N19,D10|
|288288|60|16384|549|1|Jamison N15,D11|
|432432|69|65536|15966|3|central X^10Y^10 coefficient 2 mod 11|
|576576|68|32768|10499|4|Jamison N20,D11|

Replay: `python3 -B -O check.py` from this directory. Exact all 141,312 subset checks, exact nonnegative weights and row identities. Original Wave35/36 universal-Jamison proof remains invalid, but all six named exclusions are independently recovered. No statement about the unenumerated claimed periods, hybrid covers, unrestricted periods or the original primality problem.
