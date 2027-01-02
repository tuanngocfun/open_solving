# Wave 79 T01 — exact replay and general analytic centering theorem

## Status and scope

**PASS** for T01 on pinned public repository head `70c6167b38ffe2e745abfa824d304f129e0824e9`. **New** analytic proof removes the centering assumption for the proper-prime balanced model, for arbitrary shape sizes, rather than only the 61 canonical beta=11 shapes. This does not close H3 for nonzero higher moments or solve the unrestricted global Erdős problem.

Actual source invocation:
```sh
ERDOS_REPO_DIR=/path/to/pinned/repo python3 -B -O w79_t01_h3_61_subbranch_b_and_centering.py
```
Captured output: `t01-live.json` (exit 0, internal elapsed 3093 ms, no stderr). Reproduced the 572 non-minus-one and 572 minus-one factor/weight pairs; five large non-minus-one obstructions, one irreducible quadratic; three generic minus-one weight-eight obstructions, one q=67 weight-twelve obstruction; all 152 and 130 small-prime leading choices excluded. All 61 centering cases pass; 81 shape-prime pairs yield only the excluded slope m=1.

## Theorem (all balanced shapes)

Let A,B,C,D be subsets of the prime field F_q of respective sizes a,b,c,d with a,b≥2, c,d≥1, a+b=c+d+2, q>max(a,b,c,d), and m not 0 or 1. Suppose every (x,y) in A×B has either x+y ∈ C or x+my ∈ D. Then an explicit translation of the four sets preserves this covering property and makes all four sums zero.

This statement is existence of a centered representative; the original untranslated sums need not vanish. It applies only to the balanced local model with the stated proper-prime assumptions, not to arbitrary global prime-cover systems.

### Proof

Define
```
K(m) = [X^(a-1) Y^(b-1)] (X+Y)^c (X+mY)^d.
```
The monic polynomials with roots A,B,C,D have degrees a,b,c,d. The covering condition implies that the remainder of P_C(X+Y)P_D(X+mY) upon reduction modulo P_A(X), P_B(Y) vanishes, because its bidegrees are strictly below (a,b) and it vanishes on all of A×B. The top-degree coefficient of this remainder is K(m), so K(m)=0.

Let u,v be the two coefficients at monomials (a−1,b−2) and (a−2,b−1) in (X+Y)^(c−1)(X+mY)^d. Let s,t be the corresponding coefficients in (X+Y)^c(X+mY)^(d−1). Expansion and differentiation yield exact polynomial identities:

```
K = u+v = ms+t
(b−1)K = c u + m d s
K' = d s
```

The weight-one output coefficient matrix for the C,D first elementary coefficients is [[u,s],[v,t]], because the two input first elementary coefficients have already been zeroed by translating A,B. Its determinant is Delta = u t − s v. At a root of K, substitution gives

```
c d Delta = m(m−1) (K')^2.
```

Indeed the stronger integer-polynomial identity, without assuming K=0, is

```
c d Delta − m(m−1)(K')^2
 = K [c d(u−s) + d(b−1)(1−m)s].
```

**The essential observation:** K has only simple roots away from 0 and 1 in a proper prime field. Its coefficient k_j = binom(c,b−1−j) binom(d,j) obeys

```
(j+1)(c−b+2+j) k_(j+1) = (d−j)(b−1−j) k_j.
```

This recurrence holds with zero coefficients outside the binomial ranges, including endpoints. Equivalently K satisfies the integer-polynomial differential equation

```
m(1−m) K'' + [c−b+2 + (d+b−2)m] K' − d(b−1) K = 0.
```

Some coefficient k_j is nonzero modulo q: there is a j in the nonempty feasible range max(0,b−1−c) ≤ j ≤ min(d,b−1), and all constituent binomial coefficients there are nonzero since c,d<q. Also degree K≤d<q.

If a legal slope m0 ≠0,1 were a root of multiplicity h≥2, then h≤degree K<q. In the differential equation, the first term has a nonzero coefficient at degree h−2 in (m−m0), since m0(1−m0) h(h−1) ≠0 in F_q. The other terms have order at least h−1. Contradiction. Thus K'(m0)≠0.

Consequently Delta is nonzero at every admissible K-root. Translating input sets by alpha = −sum(A)/a and beta = −sum(B)/b, and output sets by alpha+beta and alpha+m beta respectively, preserves the cover and centers A,B. Since the weight-one output system is homogeneous in the remaining C,D first elementary coefficients and has invertible matrix, these two coefficients must vanish. This centers C,D as well. QED.

The proof does not require resultants, factorization, or scanning primes. It also applies to the minus-one slope, since it is distinct from 0 and 1 in the proper-prime setting. An explicit non-proper boundary example shows the determinant proof does not extend blindly: shape (3,3,3,1), q=3, m=2 makes K and Delta zero polynomials mod q and cannot use division by a,b,c.

## Independent computational evidence

`independent_centering_ode.py` is stdlib-only integer polynomial arithmetic, independent of the source verifier and SymPy/ordinary remainder oracles. It generates the 61 canonical shapes and 3375 broader balanced shapes (a,b from 2 through 16, all positive c,d with the required balance). It checks the six exact identities above, including the determinant factorization and ODE, and verifies all legal roots over a sample of proper primes through 47. Result: PASS, 586 canonical shape-prime pairs with 526 legal roots; 30,416 broad shape-prime pairs with 28,631 legal roots. The tests support the symbolic theorem; they are not its proof or a finite cutoff assumption.

```sh
python3 -B -O independent_centering_ode.py
```

## Remaining gates

The all-61 centered Subbranch B calculation is now unconditional with respect to the ability to center via translation in this precisely specified local model. It still excludes only covers whose *centered* coefficients at weights 2 and 3 are both zero. Cases with nonzero centered higher moments, non-proper primes, different balance hypotheses, and unrestricted local-to-global lifting remain beyond the theorem. Keep Issue #4 open and PR #2 HOLD.
