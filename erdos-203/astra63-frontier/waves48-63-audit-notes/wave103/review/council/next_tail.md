# Wave 104 candidate: uniform center-coupled top-K tail bound

## Definition and proof

Let S be a finite set of distinct integer exponent pairs, P a known complete base pool, C a subset of P (centers), and E an allowed pool of distinct external primes greater than 3, disjoint from P. For a subset T of S define w_p(T) as the largest cardinality of one residue fibre of (a,b) -> 2^a 3^b modulo p; set w_p(empty)=0. For each center assignment let U be the union of its chosen fibres and T=S minus U. For any external subset Q of E with |Q|<=K, every actual cover of S is bounded by

    |U| + sum_{p in P minus C} w_p(T) + sum_{q in Q} w_q(T).

Define H(S) as primes >3 dividing at least one nonzero normalized difference D*(d), where d ranges over exponent-difference sign classes. Unique factorization ensures nonzero differences. For distinct points u,v, the corresponding residue collision modulo q>3 is equivalent to q dividing D*(u-v); removing common powers of 2 and 3 is legitimate because they are invertible. Thus H(S) is exactly the finite set of primes with w_q(S)>1; if T nonempty, every other q has w_q(T)=1. As T is a subset of S, no q outside H can ever have positive residual excess w_q(T)-1.

When T nonempty and E contains at least K primes, the maximum external contribution over all |Q|<=K is exactly

    K + top_K_sum({max(0,w_q(T)-1): q in H(S) intersect E}),

where top-K is padded with zeros. For T empty, contribution is zero. If E has fewer than K elements, replace K by min(K, |E|). This yields an upper bound uniform over arbitrary external sets, including external primes with no arbitrary sieve cutoff, provided heavy-prime support is complete and the candidate count budget is fixed. Taking the maximum over center assignments gives

    F(K) = max_U ( |U| + sum_{p in P minus C} w_p(S minus U) + external_topK(U) ).

For fixed finite eligible E, F(K) is exactly max over |Q|<=K of the fixed-Q fan bound, since the two finite maxima commute. The statement concerns a union upper bound, not maximum actual covered cardinality. If F(K)<|S| then all these sets are excluded; if F(K)>=|S| no actual cover is inferred. Ranking by w_q(S) globally before optimizing U cannot guarantee the top residual sum. W103's reported ranking-prefix case L=10004400 gives a documented mathematical counterexample to such uniform extrapolation (prefix bound 1995, alternative subset at fixed union >=2003).

## Implementable next experiment

1. Choose a fixed witness grid and enumerate canonical sign differences without dividing exponent vectors by gcd. Construct integer D* values once, on sign classes (equal numerical D* values may be cached for factorization, not collapsed when proving distinct difference classes).
2. Factor every D* completely, with exact products and deterministic primality certificates; union the factors >3. If some residual remains, do not silently omit it: keep a certified conservative excess tail bound or mark incomplete. Filter out P and any explicitly prohibited primes.
3. Precompute fibre bitsets for each distinct heavy prime and base leaf. For each center U, evaluate residual maxima and select the K largest positive excesses (heap or counts by residual cardinality); add K singleton base if residual nonempty. For multiple K, a sorted prefix-sum table per U gives all F(K) in one pass. Record maximizing U and heavy-prime IDs and ensure all centers and exact prime pool metadata are bound.
4. Verify the heavy support stage independently via differences. Compare all subsets against the top-K expression on tiny grids; compare two independent bitset implementations on larger pinned cases; evaluate the full authentic W101 base pool, not truncated inputs. The previously demonstrated 4 coupled cases can remain fixed-list evidence even if no uniform-K improvement occurs.

## Scope caveat

This theorem is not a solution of Erdős #203. Without a finite external cardinality budget, even arbitrarily large primes with only singleton fibres can contribute one each; bounding the number or excess of heavy primes does not bound their singleton total. Also, the above model concerns prime-divisibility fibres only; polynomial factorization cosets need separate coverage bounds. A globally uniform proof must derive a legitimate total cardinality/remainder budget from arithmetic, not assume one. The giant ultra_hp19 pool fails the present fan bound despite its many light primes; the ROI is therefore a structural bound on the remaining light-prime contribution or a stronger geometry/cover reduction rather than enlarging a truncated sieve.

Independent tiny oracle: next_tail.py and next_tail.json. It compares every eligible K-subset for every center assignment family to the residual top-K formula, with direct fibre sets and no W103 code imports.
