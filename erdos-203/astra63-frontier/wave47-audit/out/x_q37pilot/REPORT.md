# q37 finite-grid pilot and a constructive infinite local family

**Scope:** exactly 72 lines, positive family multiplicities <37, four distinct affine directions, S4 equivalent canonical profiles. Not a full classification and not a global Erdős #203 claim.

Independent necessary H coefficient census as in q31 produces 1244 H-blind profiles. The 171 parity parameter cases verified directly on 1369 points reduce to 162 distinct profiles, leaving 1082. The min-size 3/4 slice has 278 profiles (145/133), versus 175 (93/82) at q31. Deterministic evenly spaced sample of 20: 19 exact exclusions and one direct 72-line cover (29,26,13,4,36), verified at all 1369 points. No timeout/HOLD. The other 1062 nonparity profiles are not tested. All scripts Python stdlib, code and census/results/log included.

## New uniform construction

The q37 witness and the q31 new witness (23,20,13,4,30) both normalize by common scaling to the same integer sets:

A = {±1,±2,±3,±4}; B=[−5,5]; C={−8,−6,−4,−3,−2,−1,0,1,2,3,4,6,8}; D={−3,−1,1,3}; m=−1.

This suggests the following elementary infinite local family, proved directly. Let r≥2 be **even** and q≥4r+3 be prime. Use A={±1,...,±r}, B=[−r−1,r+1], D={odd d : |d|≤r−1}, C=[−2r−1,2r+1] except odd s satisfying |s|≥r+1. Interpret these as residues in F_q. All are distinct within each set at this q. Take x-lines with offsets outside A, y-lines with offsets outside B, and x+y and x−y lines with offsets C,D.

For any (x,y)∈A×B, the sum s=x+y lies in the indicated interval. If s∈C the point is covered. Otherwise odd s has |s|≥r+1; symmetrically take s>0. Then x≥s−r−1 and x≤r. If s=r+1, x≥0 but x≠0, so 2x−s≥1−r. If s≥r+3, 2x−s≥s−2r−2≥1−r. In both cases 2x−s≤2r−s≤r−1. The difference x−y=2x−s is odd, hence belongs to D. Therefore every point is covered.

Sizes: |A|=2r, |B|=2r+3, |D|=r, |C|=4r+3−(r+2)=3r+1. Total lines = (q−2r)+(q−2r−3)+(3r+1)+r = 2q−2. For r=4 this is the observed q31/q37 witness; r=2 gives the q29 profile (25,22,7,2,28). No claim of new canonical profiles beyond checked examples or novelty against prior literature. even_r_family.py verifies a collection of finite spot checks, not a substitute for the symbolic proof.
