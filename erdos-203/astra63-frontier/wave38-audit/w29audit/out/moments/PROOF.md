# Independent geometry / mixed-depth audit and one further local theorem

**Scope.** This is a local within-stage theorem, plus exact coefficient verification for all 16 Heavy-16 stages of Wave 30. It does not independently prove the inherited DFT, the global distortion law, or prime census completeness. It makes no claim that Erdős #203 is resolved. The new mixed-transverse coefficient has not yet been priced from the 100M MB ledger.

## Assumptions

On a fixed previous-coordinate fibre at prime q, the fresh q-primary coordinate is uniform on the full q-adic two-coordinate grid (a finite modulus q^V suffices). Each active row imposes one primitive linear congruence, of depth v_i >= 1, with x_i=q^(1-v_i) and individual mass x_i/q. Inactive rows have x_i=0. No independence of activations in previous fibres is assumed. The directions at level q are the nonzero projective normals. Let s count active shallow rows (v=1), T=sum of deep x_i, E2_D=sum of unordered distinct-row products among deep rows, X count unordered transverse shallow pairs. Let alpha be the fresh-fibre union mass. Assume 1/q <= delta < 1. Use the uncapped convex function H(y)=(y-delta)_+/(1-delta) to bound the actual stage charge. Every use in the global ledger requires a valid reference law with this fresh-fibre uniformity, and separately justified prior-coordinate intersection envelopes.

## 1. Closed-form geometry coefficient

Write g(a)=max over n>=2 integer of (n-a)_+/binom(n,2). For a>=1 its maximum is reached at k=max(2,floor(2a)); the adjacent difference in the positive branch has the sign of 2a-n-1. Below activation the ratio is zero. Set

    A = g(q delta)/(q(1-delta)),
    A' = (q-1) g((q^2 delta-1)/(q-1))/(q^2(1-delta)),
    D = A - A'.

The denominators are positive. A'>0 and D>0 since the shifted argument n/q-(n-1)/q^2 is strictly smaller than n/q for n>=2, and both maxima are attained. For delta<=1/2, the ordinary capped-A calculation over n<=q is identical to this uncapped A. In particular delta=3/20 is safe; do not reuse a capped coefficient for the uncapped function when delta>1/2 without proof.

For fixed integer n>=m>=2, put x=m-1, c=A binom(n,2)-H(n/q)>=0, b=1/(q^2(1-delta)). The ratio in the old direction-only D_q optimization is

    2[c+min(H(n/q), b*x)]/[x(x+1)].

It is decreasing in x>=1: each branch has a nonnegative affine numerator with nonnegative intercept, divided by x(x+1). Thus its minimum at fixed n is at m=n, and its all-n minimum exactly A-A'. This removes the old finite-grid horizon argument and fixes the unjustified general nonnegativity statement where a capped A was used with an uncapped H.

## 2. Unified direction + mixed-depth coefficients

The shallow transverse graph is complete multipartite; if X>0 it is connected. A spanning tree gives s-1 transverse edges, each with intersection exactly 1/q^2 by the invertible determinant modulo q. Hunter's union bound (or adding sets in rooted-tree order) gives

    alpha <= s/q + T/q - (s-1) 1[X>0]/q^2.

Let B0=g(q^2 delta)/(q^2(1-delta)), B=q^2 B0, and let C0=C_mix/q be the supplied W30S6 mixed coefficient. We prove the bound

    H(alpha) <= A binom(s,2) - D X + C_mix s T + B E2_D.

At fixed T, E2_D >= (binom(n,2)+n r)/q^2, where qT=n+r, integer n>=0 and 0<=r<1. Indeed maximizing sum of squares of weights <=1/q at fixed sum packs all but at most one to endpoints; this minimizes the unordered pair sum. After this substitution RHS is affine in r, while H is convex, so integer endpoints suffice.

For X=0 use mode 0 with a=A and sub=0; for X>0 use mode 1 with a=A'=A-D and sub=(s-1)/q^2, since X<=binom(s,2), D>=0. For an integer endpoint T=n/q, RHS is nonnegative; it suffices to bound the untruncated linear branch of H. Thus test

    a binom(s,2) + C0 s n + B0 binom(n,2)
      >= (s/q-sub-delta)/(1-delta) + b*n,

where b=1/(q^2(1-delta)). The pure cases s=0 or n=0 follow directly from the definitions above (including the singleton case delta>=1/q). For s>=ceil(b/C0), increment in the difference when n increases by 1 equals C0*s-b+B0*n >=0, so n=0 suffices. For smaller s>=1 (s>=2 in mode 1) the difference is quadratic convex in n and its minimum over integers n>=0 occurs at 0 or the nonnegative floor/ceil of 1/2+(b-C0*s)/B0. This is an exact finite certificate, not a sampled grid and not dependent on the producer's optimization horizon. verify_coefficients.py checks all such values for W30S6; 16/16 rows pass. D matches the closed-form geometry coefficient exactly for all rows. In particular the unified local inequality really is valid with the supplied constants.

## 3. Further theorem: penalize mixed transverse pairs

Define Y=sum x_j over unordered mixed shallow/deep pairs with transverse mod-q directions (j is the deep row). A shallow and a transverse deep row of depth v_j have exact intersection q^(-v_j-1)=x_j/q^2 by surjective restriction to the reduction of the deep line modulo q. Construct a forest of row intersections: the shallow connected-tree edges above, and attach each deep row with at least one transverse shallow neighbour to exactly one such neighbour. No cycles are created. The union bound with a forest follows by rooting each tree and adding rows parent-first. If that deep row has t_j<=s transverse shallow neighbours, its tree edge saves x_j/q^2>=t_j*x_j/(s*q^2). For s>0, therefore,

    alpha <= s/q + T/q - (s-1)1[X>0]/q^2 - Y/(s*q^2).

For s=0, Y=0 and the pure-deep inequality applies. For s>0, 0<=Y<=sT. By convexity of H in Y it suffices to prove the proposed bound at Y=0 and Y=sT. At Y=0 use Section 2; at Y=sT the fresh deep contribution changes from T/q to (q-1)T/q^2. Use the *same* Section 2 proof with b replaced by b'=b(q-1)/q and C0 replaced with C0'. Packing at fixed T and interpolation in the fractional endpoint r stay valid. Hence if those coefficients pass the same finite certificate, with C0'<=C0, then

    H(alpha) <= A binom(s,2) - D X + C_mix s T + B E2_D - E Y,
    E=q(C0-C0') >=0.

To find optimal C0' for these two endpoint inequalities, at fixed s let v_s=(s/q-sub-delta)/(1-delta)-a binom(s,2)<=0. The required coefficient for n>=1 is

    (v_s/n + b' - B0(n-1)/2)/s.

Its positive maximum is attained at n=1 or floor/ceil of sqrt(-2 v_s/B0), verified by derivative or exact successive difference. Also the ratio is <= b'/s. At either binding pure shallow count sa or sp, v_s=0, so n=1 provides a positive lower bound for the global maximum. Consequently checking s up to ceil(b'/best_lower) suffices. The code computes C0' and separately verifies the all-integer inequality by quadratic minimization. The result has positive E in all 16 Heavy-16 stages, between approximately 1% and 3.51% of the old mixed coefficient (project-relative, not a total budget saving).

## 4. Ledger application boundaries

W29-S5 explicitly reconstructs the chosen safe Heavy-16 baseline as ceil(C q^2*(tail_rem+off_mb_hi)/2). Its off_mb_hi is the actual positive replacement envelope, not just an upper bound attached to some different sum. S3/S4 sum comb_mb_hi on the subset of head-head vq=1 transverse rows and multiply by D*q^2/2. This is legal *conditional on the exact prior envelope and the reference law*: replace a coefficient on the same positive summands. S3/S4 use the union support test has57_1 OR has57_2, one pooled distortion factor, and distinct-prior-prime union counts; not the gcd57 defect or DP1. The 100M S3/S4 numerical producer is not independently rerun here. S5 tail-sieve corrections touch at least one new invalid row with e>100M, whereas S3/S4 affect genuine head-head pairs, so their intended pair universes are disjoint (the tail sieve itself needs its own audit).

Do NOT add old factorial savings from DP1-derived off-excess M2 data. For a valid mixed-depth or mixed-transverse saving, regenerate a partition of the same *MB off-diagonal head* envelope into shallow transverse, shallow parallel, mixed transverse, mixed parallel, and deep/deep. Apply the separate nonnegative coefficients A-D, A, C_mix-E, C_mix, B respectively after the common q^2/2 normalization. On unclassified head-tail and tail-tail pairs keep the old coefficient A. For overlapping aggregate envelope changes, build a single joint ledger, never deduct an upper bound on actual overlap. The fact that all 16 local coefficient checks pass does not validate the total previous-stage law nor the claimed partial/global bound.

### Reproduction

    python3 -B -O verify_coefficients.py PATH/TO/w30_s6_unified_results.json

Output coefficients.json contains exact fractions and 3,072 finite integer checks proving the inequalities by the tail argument, rather than sampled tests.
