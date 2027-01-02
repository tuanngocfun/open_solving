# Independent Issue #3 provenance council — HOLD

Base: `44bd926ac607c66503de672eedaa36e86324b3a2`. This review reads only the public selected provenance files and published audit notes; no private queue was opened, reconstructed or copied.

## Independent public-list census

Read `wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs/s{17,18,19}_{ge100,in95_100}.txt` as integer IDs, independently checked sortedness, within-file uniqueness, and all 15 pairwise intersections. All lists sorted and strictly unique, no cross-list intersections:

| Shard | in95_100 | GE100 |
|---|---:|---:|
| S17 |191|183|
| S18 |187|182|
| S19 |191|192|
| Total |569|557|

1,126 unique public IDs. **182, 183, 192 in T07 are counts, not period IDs**; clarify the JSON field `ge100_unresolved_periods` to a shard-keyed count map. The GE100 target lists already exist publicly; checking them is not synonymous with accessing the excluded private delta queue. The list census establishes target membership only, not closure or GCD equality.

W80 T07 compares public W64 S19 list (191) with W62 public S19 list (106), yielding 85-gap periods. Independent W79 full factor-product/bit-length certificate and T07 rational replay support numerical closure of those 85 only. The original historical 85 shard artifacts remain missing, and regenerated arithmetic is not an original byte-identical provenance chain. W72 audit documents 187/187 public S18 in95 rows matched against four pinned replay slices, not a complete 875-row replay; 678 delta rows remain outside the verified provenance. W67 archive checkpoint explicitly records 33 original selected files, but 11 original S18 shards absent, and unvendored large CNT_E/CAP_AP/cumulative inputs. None of these are repaired merely by 375/375 W80 pins.

## Feasible next steps and closure contract

1. **Public first:** use the independently checked six target-list pins; archive an immutable manifest with each shard, ID, model/cutoff and exact input hash. The 557 GE100 IDs are public. Run a new producer using a portable exact joint-order census and exact full GMP GCD (or a mathematically complete independently certified product); report each exact rational result, including any non-closures. Do not infer that all 557 will close: GE100 describes the hard cases and a stronger bound may be necessary. The selected historical S17 producer has a hardcoded CNT_E path; resolve dependencies from manifest or independently regenerate from the mathematical definition, never assume availability.
2. **Finite semantic coverage:** require one and only one result for every claimed ID, with actual prime certification, minimum joint order, full GCD equality or certified residual factoring/stripping, correct weight 1/e_p (not 1/p), validated nonnegative qS/qR/nz/tcap, exact qS+qR=qTot and strict qTot<1. Require all domain counts and exclusions to reconcile to independently pinned parent ledger. Keep original data separate from regenerated outputs; replay without hidden local dependencies, and make explicit zero/missing/duplicate/incorrect-input negative tests.
3. **Historical provenance:** obtain the missing original S19/S18 files only from explicitly authorized archival sources if available, validate original archive manifest and exact bytes. If original files are unobtainable, narrow/retract the historical-original assertion explicitly and replace it with a new reproducible mathematical ledger for only authorized/public scope. Do not reconstruct or publish the private 688-period delta list to satisfy a numeric target.
4. **Governance:** issue #3 can close only when its agreed scope is backed by a complete duplicate-resistant, semantically validated, reproducible ledger and truthful provenance labels, not merely numerical agreement on public subsets. If the claim still includes unverified rows or historical originals, retain OPEN. If maintainers formally narrow the claim, document what remains unproved and open a separate follow-up for any residual claims. Never close merely because a research gate PASSes.

Reproduction of independent list census:
```python
from pathlib import Path
from itertools import combinations
import sys
base = Path(sys.argv[1])
groups = {}
for p in sorted(base.glob('s*_*.txt')):
    vals = list(map(int,p.read_text().splitlines()))
    if vals != sorted(set(vals)):
        raise ValueError(p.name)
    groups[p.name] = set(vals)
for (x,a),(y,b) in combinations(groups.items(),2):
    if a & b:
        raise ValueError((x,y))
print({k:len(v) for k,v in groups.items()},len(set.union(*groups.values())))
```

Recommendation: preserve scoped W80 progress on review branch, keep #3/#4 and Erdős #203 OPEN; no default merge.
