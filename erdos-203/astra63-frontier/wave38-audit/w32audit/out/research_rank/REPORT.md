# Research ranking and all-index period-family obstruction

## Conditional aggregate versus Erdős #203

The latest W33 four-band variable-schedule correction, together with the independently rebuilt q11 core/residual, midrange, and analytic sieve debits, gives a **conditional** ledger 2.098076818698262178451362. With the new q23 debit approved by its independent council the corresponding value is 2.093402375505586386091600. The latter remains 1.093402375505586386091600 above the threshold 1 (about 52.23% further reduction relative to current upper envelope). A displayed charge above 1 diagnoses a limitation of the proof method, not a lower bound or a demonstration that covers exist. These are still bounded-index Model B/B0b assumptions. Even ruling out all finite pure/hybrid covering systems would not itself establish the primality statement in the original Erdős problem. There is no solution claim.

## Extension: finite L-divisor universe, no bound on prime/index

Let L be a fixed positive integer. Every row of a finite pure cover whose joint-order lcm divides L has order e|L. For every such e, compute G_e=gcd(2^e−1,3^e−1), then remove from G_e the full prime support of every G_{e/r} for primes r|e. P_e left is an exact joint-order support, though multiplicities can exceed one. For e=1, P_e=1. For maximal q-depth among remaining order types, partition support into projective normals using the pinned directional relation method, and take integer upper counts floor_log_{e+1} per bucket (valid since every p of joint order e satisfies p≥e+1). Sum upper counts over exactly the finite divisor layer, not all integers cofactor≤B. The resulting enlarged multiset of normals can only be harder to exclude, since if an actual subset covers, adding arbitrary extra lines keeps it a cover.

Fix all q-primary coordinates below maximal depth and all other coordinates. Lower-depth rows are constant, and each maximal-depth row is empty or one affine line on the last q fibre with given normal. A no-cover witness on enlarged histogram (count, direction, Jamison, or surviving homogeneous polynomial coefficient) therefore implies the lower-depth rows already cover every fibre. Delete *all* order types at that maximal depth. This preserves any hypothesized cover, and repeated deletion to an empty universe gives a contradiction. No factorization of P_e, bound on p, index, or number of rows is needed. This is a finite prescribed-L computation; larger L/smoothness families cannot be declared excluded unless a certificate covers them.

Fresh reproducible examples:

| L | Start genuine-order support types | Primitive count remaining | New geometry remaining |
|---:|---:|---:|---:|
| 30030 |21|0|0|
| 60060 |36|36|0|
| 90090 |31|31|0|
| 120120 |50|50|50|
| 180180 |54|54|54|
| 360360 |72|72|72|
| 720720 |88|88|88|

For L=60060, the first successful witness is q11 M1, coefficient [X⁸Y¹⁰]=9 mod11, followed by q13, q5, q7, q2, q3. For L=90090, first q11 Jamison N14,D8, followed by q13,q3,q5,q7,q2. Thus pure covers with lcm dividing 60060 or 90090 are excluded by exact order support rather than a prime cutoff (even though some earlier results may already exclude these periods; no novelty claim for the exclusions themselves). There is no general upper/lower lcm bound, and evidence for L≥120120 quickly shows the limitation.

Run: python3 -B -O lcm_peel.py 30030 60060 90090 120120 180180 360360 720720

## Next three tasks, ranked for genuine scientific progress

1. **Index-free sparse-divisor maximal-fibre transition.** Extend the exact L-divisor pruning with mandatory projection contractions and density bounds. Prioritize nested smooth periods L where the primitive count test stalls, and where a maximal fibre has only q rows or two possible direction classes. For every candidate use actual divisor universe, not all s≤B. GO: eliminate at least a nontrivial family of L values where old count and direction rules fail, or prove a parameter-uniform sparse-divisor inequality. NO-GO: merely increase L cutoffs while normalized capacity grows beyond 2q−2 at all blocking primes. Strategic significance highest because it does not restrict index; no extrapolation from finite scans.
2. **Certified local envelope refinement under fixed-law true joint activation.** Extend q11/q23 finite-state exact dual + residual Schur/Scarf to q13,17,19, then target the q5,7 block with joint states and all downstream marginal caps, not arbitrary stage-wise δ rescaling. Require positive decomposition of residual moments, verify all-offset orbit constraints and rational dual slack, and reprice any downstream law changed. GO: independently validated aggregate improvement >0.05 at q5,7 or 10% net in at least one remaining head stage. NO-GO: new LP remains an archive-only claim or marginal relaxation gives same dual/no savings. A cap near 2.1 is not close to a proof; tiny isolated gains are not strategically sufficient.
3. **Global covering architecture beyond fixed index.** Use maximal-depth constraints to relate actual cofactor supports across q (a constraint system on order types), prove cross-fibre activation incompatibility or a uniform tail bound without ∑1/e or unrestricted gcd-kernel divergence. Explicitly separate pure cover, algebraic hybrid, and the original primality question. GO: one genuinely index-free uniform structural obstruction (not a finite enumeration) or a conditional asymptotic theorem with explicit new lemma. NO-GO: dyadic radical grouping, naive Euler ratios, or more smooth cutoff experiments without new inequality. A direct primality result may require an independent arithmetic mechanism unrelated to finite covers; do not imply one follows from the other.
