# H3 follow-up: structural min-cover classification for a=3,b=q−2

**RELEASE analytic lemmas and exact finite graph census through q=67; HOLD universal classification conjecture, actual H3 reduced-system transfer, Issue #4 and PR #2.** All statements use actual local covers on F_q for prime q≥5, m∈F_q\{0,1}. No global Erdős claim.

## 1. Two new all-prime mathematical statements

Let A have three distinct elements and B=F_q\{0,1}; the normalization to these two holes is justified by independent translations on x,y and common nonzero scaling. Cover means each pair (a,b) has a+b∈C or a+mb∈D. For each fixed a, the multiset of y-roots
$$
T_a=(C-a)\sqcup m^{-1}(D-a)
$$
contains B. Therefore c+d≥q−2. Equality would imply that T_a equals B as multisets for all three a. Its first power sum is affine in a, with coefficient −(c+d/m). Its second power sum has leading coefficient c+d/m². Because three distinct a force both power-sum polynomials to be constant (degrees ≤2), we get c+d/m=c+d/m²=0 modulo q. As m≠0,1, this gives c=d=0 modulo q, impossible when c+d=q−2. Consequently **c+d≥q−1** for every q and slope in scope.

Now suppose c+d=q−1. Then T_a=B⊔{t_a} for exactly one extra root (possibly repeated). Its first sum shows t_a=T−(c+d/m)a, with T independent of a. Apply the second sum and compare the coefficient of a² in a degree≤2 polynomial taking value zero at three distinct a:
$$
c+d/m^2=(c+d/m)^2.
$$
This is a necessary condition for degree-balanced covers without any proxy truncation or reduced-system transfer. In the balanced case c=d=(q−1)/2≡−1/2 modulo q it simplifies to
$$
3m^2+2m+3=0.
$$
Its discriminant is −32, square iff −2 is square. By the ordinary quadratic reciprocity supplementary laws, −2 is a nonsquare when q≡5,7 modulo 8, so **NO balanced (3,q−2,(q−1)/2,(q−1)/2) cover at any slope for all primes q≡5 or 7 mod 8**. For q≡1,3 mod 8, at most two slopes survive this necessary condition; still not sufficiency. For q=11 the candidate slopes are 5,9, not 7,8.

This is a direct elementary power-sum proof in the actual cover model, not a numerical extrapolation. The same condition can be checked as the vanishing of the normalized leading x²y^(q−3) coefficient of the covering polynomial.

## 2. Infinite explicit extreme families

Set m=3/2 modulo q, A={0,m,2m}, B=F_q\{0,1}, C={2}, D=F_q\{m,2m}. The only pairs that could fail the D test have w=m or w=2m. For w=m, roots y=(w−a)/m are 1,0,−1 as a runs through A; only −1 is in B, giving z=2m−1=2. For w=2m, roots are 2,1,0; only 2 is in B, giving z=2. Thus each pair is covered and c+d=q−1, sharp.

Swapping the two affine forms and rescaling by m produces m'=2/3, A'={0,1,2}, C'=F_q\{1,2}, D'={2/m}, another valid cover. This explains the two extreme slope families in the finite census. It does not prove they are the only covers over arbitrary q. For q=5 these slopes coincide.

## 3. Independent matching and implication graph

Independent translations and common scaling preserve all cover sizes and m. Choose ordered holes h0,h1 of B and a0∈A, then map y→(y−h0)/(h1−h0), x→(x−a0)/(h1−h0). Every input is represented by A={0,a,b}, B=F_q\{0,1}, 1≤a<b≤q−1. This is a covering family, not an orbit bijection; counts below refer to normalized graphs.

Construct a bipartite graph with edge z=a+b,w=a+mb for pairs in A×B. Cover = vertex cover. Find a maximum matching by augmenting paths. If its size is q, nothing of size≤q−1 exists. If size is q−1, every minimum cover chooses exactly one endpoint of each matched edge and no unmatched vertex. Let l[u] mean choosing left u. For every edge u→v whose endpoints are matched, the edge gives implication l[mate(v)]⇒l[u]. Unmatched left forces l[mate(v)]=false; unmatched right forces l[u]=true. Propagate these constraints to closure. This is an exact characterization by a Boolean implication graph, unlike enumerating all C subsets. If unforced variables remain, branch on their true/false values, propagating closure; deterministic cap raises rather than silently passing. Kőnig's theorem ensures minimum size equals maximum matching; the analytic first lemma also guarantees no matching below q−1.

## 4. Computation

- First pass on primes 5≤q≤37: 55,347 normalized graphs, independent Python -B/-BO parity exact except elapsed times.
- Additional q=41,43,47,53,59,61,67 completed, then stopped before q=71 completed (exit130). Total 17 primes, 573,345 normalized graphs; **99** deficit graphs, all other graphs perfect. For q≥7 exactly six normalized deficit graphs at each prime, all forced by implication closure, yielding three each dimensions (1,q−2) and (q−2,1), no free matched variables. Exceptional slopes precisely m=3/2 and 2/3. At q=5 there are three deficit graphs, each with both extreme dimensions, at most two free variables. No balanced/interior size-q−1 cover on any scanned graph.
- Independent direct subset oracle compares maximum matching and full minimum cover width distributions for all 498 normalized graphs at q=5,7,11: 498/498 exact.
- Analytic checker compares true leading coefficient to quadratic formula for 8,150 slope/prime pairs (60 primes q≤293), checks reciprocal-law root counts, and verifies 120 explicit extreme covers; PASS.

Commands:
```
python3 -BO classify.py 5 7 11 13 17 19 23 29 31 37
python3 -BO classify.py 41 43 47 53 59 61 67
python3 -BO validate.py
python3 -BO analytic_check.py
```

**Next:** Prove that any deficit Hall subset X with 2≤|X|≤q−2 has |N(X)|≥|X|, using three circulant shifts with two missing diagonals. Current all-prime lemmas bound deficit by one; balanced residue-class theorem is rigorous. The unbounded uniqueness of the two extreme slope families is an experimentally strong conjecture but not yet proved. These results do not imply unqualified H3 algebraic transfer.
