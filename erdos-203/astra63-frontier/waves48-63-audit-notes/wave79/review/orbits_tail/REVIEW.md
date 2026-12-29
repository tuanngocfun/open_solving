# Wave 79 T04/T05 independent audit: scoped PASS, global HOLD

Pinned branch head: `70c6167b38ffe2e745abfa824d304f129e0824e9`. Source commands executed with `ERDOS_REPO_DIR=/tmp/repo_w79 python3 -B -O`:
- `w79_t04_projection_containment_and_2orbits.py`: exit 0, 6/6 checks, exact 1400 containment checks, 42 orbits, 40 strict drops, 2 remaining sharp minima.
- `w79_t05_m6_k771_and_tail_audit.py`: exit 0, 11/11 checks, 387 ms. The 6144-row check covers universe and arithmetic aggregation, with **13** fresh boundary GCDs, not 6144 fresh GCDs.

## T04 geometry: independent elimination with arbitrary output multiplicities

The previous 40/42 constructive drops are reproducible, but only the other 2/42 minima are shown exact in T04: the 40 strictly dropping cases are not all individually optimized.

- Independent replay of the Wave78 q13 implementation `independent_q13.py` proves the 399 minimal cover histogram; 1400 containment cases (560 canonical + 840 seven D-supercovers), 88 arbitrary replacement failures at K=13,14, and 3654 retention failures at K=13..16. The preserved conclusion is containment, not equality. This code is originally W78's independent solver, not newly written W79 source.
- Independently recomputed orbit representatives from the pinned geometry log using `generate_orbit_inputs.py`.
- New C++17 D-first enumeration of every projection mask, forward dense field elimination using anchor differences (not source's C-first branch search, reverse sparse elimination, or all-pair differences):

| q | orbit | projection MVCs | padded extra support tests | survivors | exact minimum |
|---:|---:|---:|---:|---:|---:|
| 17 | 6 | 98 | 58,782 | 0 | 20 |
| 19 | 6 | 89 | 90,024 | 0 | 22 |

For every hypothetical mod-q² lift, choose one A/B representative per projected residue. Restricting to those pairs preserves coverage. Its output projection must cover the incidence graph and contains an inclusion-minimal vertex cover of size k. Every other output label is an extra; its residue either repeats a base slot or creates a new slot. If a base slot repeats, relax *all* equations involving that output. If a previously absent slot is added, relax all exclusive incidences that could be covered by it. Ignore initially doubly-covered incidences. This only weakens the lifted necessary equations. The number of distinct extra slots is at most the number of extra labels, so pad the extra-slot set to exactly K−1−k, still a weakening. All such support supersets are enumerated. Remaining strict incidences sharing any unchanged singleton slot must have matching lift-digits; subtracting one anchor equation eliminates that slot's unknown. Every resulting modular system is inconsistent. Therefore duplicate labels, arbitrary new output residues, and arbitrary slope digit cannot evade the lower bound. Pure-C witnesses checked independently with 66 and 88 direct pairs show sharpness. This does not resolve B1–B5 or any global lift requirement.

Reproduce:
```sh
python3 -B generate_orbit_inputs.py > orbit_inputs.txt
g++ -O3 -std=c++17 independent_orbit.cpp -o /tmp/w79_orbit_verify
/tmp/w79_orbit_verify < orbit_inputs.txt
python3 -B -O verify_orbit_witnesses.py
python3 -B -O independent_q13.py
```

## T05: independent closed-form DP and new width32 strengthening

`independent_m6.py` recomputes unfiltered parity caps from full GCDs, uses pinned primitive caps, then verifies the mass bounds via different arithmetic. In the retained atoms 7 and 11, joint upgrades can occur at 77, the cheapest 11-multiple. At cut 67 or 75, the exact relaxed penalty is req11*(1/cut−1/77) + max(0,req7−req11)*(1/cut−1/minimum 7-multiple). Enumerating low counts reproduces width8 771/772 and width16 860/863, with exact same margins.

The width16 source's separate drop proofs subtract an overlap credit of eight 77 upgrades without explicitly proving this upper count for arbitrary low choices. We supply a more conservative joint proof: if ANY of 47/68/69 is selected, at least one single-atom penalty occurs and is >= 2/85. Dropping all three removes a total gain <=32659/2756550 while satisfying 7,11 demands in the clean relaxation requires at most 16 upgrades at 77 (penalty <=32/5775). The exact comparison 32659/2756550 < 2/85−32/5775 suffices, independent of atom overlaps. Likewise the width8 and primitive cases. Zero full-cofactor defects of the unfiltered witness establish attainability at the failing K−1 in the abstract model; primitive witness defects mean only lower bounds, not exact full-model optima.

**New width32 bound.** For any low count choice, if a prime r divides one retained k below cut=91, then the maximal-power cofactor rule implies at least r entries divisible by r total. Thus at least max(0,r−lowcount_r) tail entries are multiples of r and each incurs penalty at least 1/91−1/(smallest multiple of r >=91). Actual tail penalty is at least the **maximum** of these single-prime lower bounds, not their sum; this remains sound even when demands are served by the same tail slots. Take atoms 11,17,19,23,41,43,47, ignore other requirements, enumerate all variable low choices, and retain all unconstrained low slots to maximize the relaxed offset. Exact arithmetic:

| width | cap regime | low choices | old necessary K | new necessary K | margin at new K−1 |
|---:|---|---:|---:|---:|---|
| 32 | unfiltered | 10,368 | 1032 | **1034** | 626260391/71899644960 |
| 32 | primitive | 8 | 1045 | **1046** | 139/32760 |

These are strengthened *necessary* bounds only, not exact full-model optima, actual prime realizations, or global cutoff-free obstruction. All primitive results use the pinned capacity table (source T05 independently checks only 13 boundary values).

Reproduce: `python3 -B -O independent_m6.py`.

## Peer AP check

`check_ap_peer.py` independently re-enumerates all 28 proper (q,k) cases for q<=41 over all m in Fq; only m=-1 covers. For q>41, both sums 10 and 9 are outside the fixed C projections, so pairs (5,5),(5,4) force D. Write u=5(m+1) in [-k,k], v=4(m+1) in [-k−1,k−1]. Then 5v−4u=0 mod q, but its absolute value <=41<q, so 5v=4u over integers, hence u=v=0 as |u|<=4. For q13/17, verify the four sparse incidence identities in the M2 peer artifacts by checking strict projected membership, exact coefficient cancellation and unit B-combinations. The q>=19 certificates remain valid uniformly because |a±b|<=10, radii<=8, so q>=19 prevents new wrapped membership. This proves uniqueness at every prime power with **exactly one** lift per fixed AP projection, all proper primes, not arbitrary larger fibres or replaced projections. The integer AP witness at m=-1 gives sufficiency for all powers.

**Council recommendation: HOLD PR #2; keep #3/#4 open.** T04/T05 are correct in the precise finite geometry and relaxed mass models; the new width32 improvements are defensible without extending the claims to all primes or global period lifting. No repository writes made.
