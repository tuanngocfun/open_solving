# Exact all-depth fixed-singleton slope rigidity for the (8,11,13,4) integer local cover

**New scoped bridge theorem.** Let q be any prime ≥17, r≥1. Fix the projections modulo q of A={±1,±2,±3,±4}, B=[−5,5], C={0,±1,±2,±3,±4,±6,±8} and D={±1,±3}. Require each of these labels to have exactly one lift modulo q^r, with no extra labels, and require each input pair to satisfy A+B∈C or A+mB∈D for slope m≡−1 mod q. Such a lift exists iff m≡−1 mod q^r.

Proof: use the four input pairs from rectangle A labels −4,−3 and B labels −3,−2. The two diagonal pairs have sums −7,−5, absent in C, and difference −1, present in D. The off-diagonal pairs have sum −6 in C and differences −2,0 absent in D. All these membership statements are valid mod q ≥17 because the pertinent differences from output labels have absolute values below 17. The projected options are therefore mandatory and unique. Denote single lifts by a1,a2,b1,b2 and output lifts by c_−6,d_−1. The actual covering equations modulo q^r are

a1+m b1 = d_−1 = a2+m b2,

a1+b2 = c_−6 = a2+b1.

Subtracting gives a2−a1=b2−b1 and a2−a1=−m(b2−b1). Hence (m+1)(b2−b1)=0. Since b2−b1 projects to 1, it is a unit in Z/q^r Z, forcing m=−1. Conversely at that slope, the original integer sets cover every pair, so reduction produces the required lifts for every depth.

The four linear rows have exact coefficient cancellation with signs (−1,+1,−1,+1) in the corresponding q² slope-digit system, and right-hand side −1 for unit slope digit. The dependency is therefore not merely a numerical augmented rank test. Running python3 -B -O cover_bridge.py independently verified all four rows and 60 example prime-power integer covers, exit zero; see cover_bridge.json.

**Limit:** singleton projections are fixed, including output labels; this is not an obstruction if additional slots, changed projections, or alternate local families are permitted. Nor does it establish an incompatibility of m=−1 with genuine prime labels, additional CRT constraints or the original Erdős problem. It complements, but does not replace, the explicit all-depth cover construction at m=−1. Focus on arithmetic/CRT compatibility or minimal extra-slot rigidity at nontrivial slopes.
