# Counterexample: top homogeneous obstruction is not complete

For a prime q, take line multiplicities of normals X,Y,X+Y,X+8Y at q=11 to be 7,5,5,3 respectively. Thus N=20=2q−2. The only central degree-N coefficient with both exponents less than q is $[X^{10}Y^{10}]$. For $H=X^7Y^5(X+Y)^5(X+8Y)^3$ this coefficient is

```math
\sum_{j=0}^{3}\binom{5}{j}\binom{3}{3-j}8^j=7161=11\cdot651.
```

Hence H has **no** nonzero surviving top-degree coefficient.

However no offsets cover $\mathbb F_{11}^2$. Any arrangement with coincident lines within a direction can be augmented to distinct lines without increasing the direction multiplicity, so it suffices to test 7 distinct X-offsets, 5 distinct Y-offsets, 5 distinct (X+Y)-offsets and 3 distinct (X+8Y)-offsets. The first two leave an uncovered rectangle $A\times B$ with $|A|=4,\ |B|=6$. Independent translations of x,y preserve the directions and translate the remaining offset sets; thus suffice 30 translation orbit representatives of the size-four sets and 42 of the size-six sets. Since 11 is prime, every nonempty proper subset has orbit of size 11 (nonzero translation would generate the entire field), so the counts 330/11=30 and 462/11=42 are exact. The standalone verifier enumerates all 1,260 rectangles and every one of the 462 possible size-five offset sets C for X+Y; the required fourth offset set is exactly $`\{x+8y:x\in A,\ y\in B,\ x+y\notin C\}`$. For **all 582,120** events its size exceeds three. This is a finite exhaustive integer certificate, not an argument from a search timeout or heuristic. The independent discovery algorithm additionally quotients A by common scalar dilation and enumerates only possible omitted left vertices of the bipartite interaction graph, giving 168 rectangles and 71,820 iterations; it agrees.

The old homogeneous criterion remains a sound no-cover certificate; only converse completeness is disproved. This is an abstract affine-direction histogram, not a genuine prime universe or Erdős #203 resolution. It supplies a new local obstruction algorithm when H=0 but few directions remain. It is not attributed to a literature novelty claim.

## Complete special case

For at most three projective directions in $\mathbb F_q^2$, q prime, and N≤2q−2, the H criterion is complete. If a direction has at least q candidate lines, the q distinct lines in that direction cover. Otherwise invertibly normalize three normals to X,Y,X+Y (if fewer, add missing normals with count zero). Each count a,b,c is less than q. The leading polynomial is $X^aY^b(X+Y)^c$. There exists an integer j with 0≤j≤c, a+j≤q−1 and b+c−j≤q−1: the interval $[\max(0,b+c-q+1),\min(c,q-1-a)]$ is nonempty by the assumptions. The corresponding coefficient $\binom{c}{j}$ is nonzero modulo q. Thus no cover. This also follows from Cauchy–Davenport on the uncovered rectangle $A\times B$: $|A+B|\ge\min(q,2q-a-b-1)>c$.

Run exact independent check:
```sh
python3 -B -O verify_counterexample.py
```
Discovery:
```sh
python3 -B -O four_exact.py
```
