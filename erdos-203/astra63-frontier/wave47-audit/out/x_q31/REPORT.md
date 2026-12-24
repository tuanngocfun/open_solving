# q=31 extension of exact four-direction moment method

**Scope:** finite affine grid F31², exactly 2q−2=60 lines in four distinct directions x,y,x+y,x+my, all positive multiplicities less than q (canonical S4 action). No global Erdős #203 claim.

## Independent census

The binomial coefficient H=[x^(q−1−a)y^(q−1−b)](x+y)^c(x+my)^d is necessary zero for any cover via the same Lagrange moment formula at w=0. For all sorted positive quadruples summing to 60 and m∈{2,...,30}, compute H modulo 31; enforce H=0 in every transformed direction basis and canonicalize the S4 orbit by first maximizing the count tuple lexicographically, then minimizing slope. The slope transform is derived from 2×2 determinants rather than copied from W46. Result: **734** H-blind orbits.

The direct parity construction for unordered r,s∈[1,15] sets A={0,...,2r−1}, B={0,...,2s−1}, C={2j+1:0≤j<r+s−1}, D={2j:−(s−1)≤j<r}, m=−1. Every 60-line cover independently checked on all 961 points. These 120 parameter choices reduce to **113 distinct canonical orbits**, leaving 621.

We evaluated a deterministic evenly spaced 40-orbit sample of the 175 remaining orbits with min(alpha,beta,c,d) in {3,4}; all 40 were excluded. Extended to the complete 175-orbit slice.

## New classifications

- **174 exact exclusions** by exhaustive necessary Lagrange-moment recursion through full polynomial coefficient depth, including exact splitting checks.
- **1 direct new cover**: canonical (23,20,13,4,30), independently verified on all 961 points with 60 distinct lines. See new_witnesses.json.
- No HOLD or timeout in the 175-orbit run.
- Remaining H-blind orbits outside this tested slice: 446; not classified by this experiment.

The recursive proof is in ../d_m3/REPORT.md. The new implementation also tests the full grid at each surviving coefficient branch before returning LIVE; if not covered, it explores subsequent branches rather than stopping with a necessary-condition witness. The script checks first-order centering exactly (C,D forced centered for all 175). Actual scalar orbits of e2 and stabilizer orbits of e3 are enumerated, with zero vectors retained. It never presumes higher-rank constraints are sufficient.

Reproduce: python3 -B -O moment31.py; python3 -B -O verify_new_witness.py. Standard library only. Census and results in census.json, moment31_results.json, replay.log; initial pilot in sample40_results.json, sample40.log. Council review remains appropriate before release.
