# Wave 68 Track A – independent symbolic audit

## Correction required: the S4 line-family normal form uses the wrong cross-ratio convention

The shipped `verify_w68_half_slope_lifting_and_symmetry.py` treats the directions of `x=const`, `y=const`, `x+y=const`, `x+m*y=const` as `(infinity,0,-1,-m)`. The fourth geometric slope is actually `-1/m`, and permuting the families must produce the coefficient in the normalized **equation**, not the geometric slope ratio. This changes the combinatorial census, not merely notation.

Use actual equation covectors `(1,0),(0,1),(1,1),(1,m)`. For each permutation call them `U,V,W,Z`. Write `W=alpha*U+beta*V`, `Z=gamma*U+delta*V`. Coordinates `X=alpha*U`, `Y=beta*V` give `W=X+Y` and normalize `Z` to `X+m'*Y`, where

$$m'=\frac{\alpha\delta}{\beta\gamma}=\frac{\det(W,V)\det(U,Z)}{\det(U,W)\det(Z,V)}\pmod q.$$

All denominators are nonzero when the four directions are distinct. Relabel the actual forbidden-line counts `(q-a,q-b,c,d)` alongside these covectors. In particular, exchanging `A^c` with `C` gives `X=x+y,Y=-y`, hence `m'=1-m`. The shipped function instead gives `m/(m-1)`. For `q=17,m=9`, the correct slope is still 9 while the shipped function returns 16. This directly contradicts the half-slope complement dual calculation.

`verify_correct_covectors_and_private_witnesses.py`, run under `python3 -B -O` against the unchanged Wave 68 source and pinned Wave 67 cache, reproduces the reported 440 classes with the old routine but obtains **431** with the corrected covector action. Only 415 partitions agree, with 25 old-only and 16 corrected-only partitions. One corrected class contains `(row,q,m)=(37,17,7),(37,17,11),(45,17,4),(45,17,13)`. Each of the two half-slope shape pairs at q=17 and q=19 has 12 rather than 24 distinct (permuted shape, normalized slope) tuples. O1(13) still has 24, and remains separated from the half-slope family by the repeated forbidden-count invariant. The corrected census concerns shape/direction normal forms, not full equivalence of individual set-valued covers.

Use the phrase **S4 relabeling action on shape plus normalized cross-ratio**. Do not call it the full fixed-arrangement group `F_q^* ⋊ S4`: projective permutations stabilizing a fixed harmonic four-direction arrangement have order 8 (for q>=5), while all 24 relabelings also change the normalized coefficient. Centered normalization also suppresses translations. In the actual forbidden sizes the repeated value is `2(s-t)`; in the complementary sizes it is `2t+1`.

## Exact stronger local obstruction with private witnesses

Let q=2s+1 be any odd integer >=5; write m=1/2 mod q, 1<=t<s. Wave 67 defines A=±{1,...,s-t+1}, B={-t,...,t}, C={1-t,...,t-1} union {±s}, D=±{floor(t/2)+1,...,s-ceil(t/2)}. The four line families are `x∉A`, `y∉B`, `x+y∈C`, `x+m*y∈D`. The origin belongs to exactly two lines, `x=0` and `x+y=0`.

* `(0,t)` has only `x=0`: t is in B but not C, and t/2 mod q is outside D. If t is even, its representative is t/2 below the lower endpoint; if t is odd, the absolute centered representative is s-floor(t/2), above the upper endpoint.
* `(1,-1)` has only `x+y=0`: 1∈A,-1∈B, 0∈C, and `1-m=-s` has absolute value s above D's upper endpoint.
* `(1,0)` has multiplicity one: only C for t>=2, only D for t=1. `(0,s)` has multiplicity four: s∉B, s∈C and s/2 mod q lies in D (if s even its representative is s/2, otherwise magnitude (s+1)/2). Therefore full-plane multiplicity min 1 and max 4 follows analytically from the previously proved coverage, without limiting q to 47.

The oracle verifies all five witness properties for all 1,225 odd-modulus parameter pairs through 101, including composite odd moduli. These congruence-set identities prove the following stronger but scoped statement: **any subset of the given projected full lines covering every non-origin grid point necessarily covers the origin**, because both origin lines are individually forced by private non-origin witnesses. The same holds under origin-preserving linear equivalences. This allows other CRT factors to deactivate projected lines independently for each fixed coprime-coordinate fiber, provided the fiber consists of a subset of exactly this arrangement. Mere `v_q(e_p)=1` does not by itself establish these fiber premises for a global arithmetic covering system. Additional projected lines, higher q-depth, or extra restrictions outside this model are not ruled out. Do not promote the local result to a global lifting theorem without proving the global reduction hypotheses.

## Conditional q-adic lift counting lemma for future work

Fix a coprime CRT fiber. Suppose all projected q-lines lie inside this half-slope arrangement, every lift of a non-origin point must be covered, and some origin lift must remain uncovered. An active depth-one primitive line in either of the two origin groups would cover every origin lift, so none can be active. At the private point `(0,t)` the only available prime lines project to `x=0`; at `(1,-1)` they project to `x+y=0`. Each active q-depth>=2 line with primitive q-adic normal covers at most q among the q² lifts of a private point modulo q² (further factors can only decrease this). Consequently at least q distinct such lines in each group, or **2q total in the two groups**, are necessary to cover all the corresponding private lifts. This is a conditional count lower bound, not a sum-of-reciprocals obstruction or proof of arithmetic unrealizability. The next useful test is to compare it against the actual joint-order e_p census and verify the fiber premise, instead of claiming blanket nonliftability.

**Disposition:** retain source and exact local tests, correct the S4 census and group language, keep #4 open. No claim of solving Erdős #203.

## New explicit sharp q² geometric lifting example (arithmetic realization open)

The 2q conditional high-depth count above is geometrically attainable for every prime q>=5. On `(Z/q²Z)²`, retain all the 2q−4 depth-one cylinder lines except `x=0` and `x+y=0`. Replace the two origin lines by the following 2q distinct primitive depth-two lines, where b ranges over Fq:

$$x+qb y\equiv0\pmod{q^2},\qquad x+y+qb y\equiv0\pmod{q^2}.$$

Any non-origin residue pair mod q lying on either replaced line has y nonzero mod q. The corresponding quotient `(x/q)` or `(x+y)/q` is an element of Fq, and choosing b uniquely annihilates it after adding b*y. Hence every lift of that point is covered. All other non-origin points were covered by retained lines. Above the origin write x=qX,y=qY: the replacement groups respectively become X=0 and X+Y=0, independently of b. No retained line covers that layer. Thus exactly `(q−1)^2` points remain uncovered, all above the origin, and the algebraic cell qZ² is essential. The construction uses 4q−4 lines in total, including 2q depth-two lines, proving that the conditional 2q lower bound is sharp at the geometric level.

`verify_q2_geometric_lift.py` directly enumerates lifted grid points, checking the uncovered pattern at every point and line inventory. This is only a local congruence construction. The unresolved global task is to realize these particular deeper directions by actual primes under joint-order, congruence-offset, and reciprocal-budget requirements. It refutes blanket *geometric* non-liftability; it does not solve Erdős #203.
