# W107 preflight: exact all48 domain and local grid checks

Anchor: 8fe3586c3dde19ea56c2dbac2525bb12e5bdc358, wave105/review/h3all/all48.json hash e6016e5f724cd3ed447c5386182fb8dc9942ed7a5bdf701c7155c54bde9bb8fb. Independently parse 48 rows, 511 tested roots, 218 live branches, 4 balanced and 44 unbalanced. All alpha=4..11, beta=11, sharp equality c+d=alpha+beta−2. Zero rows or live branches have alpha=3. Therefore W106/W107 a=3 exclusions cannot eliminate any formal all48 branch merely by that tuple condition.

Additional exact two-direction local cover checks: where q=13,b=11, normalize B's two holes to 0 and 1 by affine transformation of both coordinates, then translate A independently to contain zero. Offset sets transform affinely; existence preserved. Enumerate every A with zero and each excluded C subset E=F_q\C; for each compute D_req as union of right neighbors (x+my) of omitted left endpoints (x+y). Exact cover exists iff |D_req|≤d (can pad D). Counts:

- Row4 (4,11,7,6), q13,m2: 377520 normalized (A,C) candidates, 4 positive. Example A={0,1,3,4}, B={2,..,12}, C={2,3,7,8,9,10,11}, D={7,..,12}. This confirms local existence (not necessarily a novel witness) and rules out a strategy that attempts unconditional local exclusion of that branch.
- Row48 (11,11,10,10), q13,m3 and m9: 18876 candidates each, minimum |D_req|=11, thus 0 covers for either slope. These two W8-surviving local branches are absent under the ordinary grid model. Need validated all48-to-local correspondence for any ledger update.

Run audit.py in either Python mode; reports B and BO byte-identical. Source is not Wave107 (not uploaded yet); this is independent preflight anchored to previous public ledger, not W107 artifact replay. No change to PR or issues. Prioritize actual row-to-local transfer and Row48 over redundant a=3 extensions; if Row4 is used as a validation control it should be positive, not eliminated.
