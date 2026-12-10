# Erdős #203: 53-smooth follow-up census

**Status: exact bounded census and geometry only; no 53-smooth exclusion.**
The cutoff is joint order `e_p <= 100,000`. Reproduce from the root with
Python 3.10+ and the standard library:

```sh
python3 erdos-203/combined-screen/tools/screen_smooth_53.py --full
python3 erdos-203/combined-screen/tools/check_ray_cap_frontier.py
python3 erdos-203/combined-screen/tools/pilot_smooth_53_anchors.py
```

The full run divides out known factors from the gcd at every one of
10,503 eligible indices, including 864 indices divisible by 53.
The index list is independently cross-checked by a sieve. The smallest
new prime is 107; deleting it from the table leaves residual 107 at
`d=106`. Compare the two direction routines (order-q projections vs.
full primary discrete logs). The script records hashes of the added and
combined prime tables for independent replay.

| Pool/geometry observation | Exact result |
|---|---|
| Raw enlarged pool | 2,506 primes (167 added) |
| Fresh peeling on all rows | 2,399 survivors, including 163 new, all with `v_53(e_p)=1` |
| Previously peeled 47-pool rows surviving here | 0 |
| Missing mod-53 normals, before and after peeling | `(1,18), (1,33), (1,37), (1,40)` |
| Maximum mod-53 multiplicity | 8, below 53 |
| Missing mod-43 normal after peeling | `(1,40)` |
| Missing mod-47 normals after peeling | none; `p=1,987,819` uniquely fills the old missing `(1,11)` |

The mod-53 line count on any covering fiber of an escaping base point
is therefore at least 80 by the same projective blocking-set argument
as for 47. **The census does not establish an escaping base point or
an average below 80.**

## First weighting pilot: a concrete failure

Freeze the 47 proof's measures at primes up to 43, and use the original
two-block escape bound on the 53-free core. Uniform mod-47 weighting
gives a lower bound about `-0.02152528`. Try all 14,918 nonparallel
pairs of mod-47 anchor rows, doubling the direction unused by all
53-free rows. The best pair, `(283, 941)`, improves the bound to
`-1104814361490879645064899855721/71785422341863138491054151680000`
(about `-0.01539051`), still nonpositive. The pilot checks the selected
pair again against the original sum row by row. There is no justified
conditional average from this attempt. This rules out this particular
sufficient test with these fixed choices; it does not rule out better
bounds or show that a cover exists.

## What changed, and what to try next

- The sole surviving witness to `(1,11)` mod 47 has
  `e_p=94,658=2*19*47*53`. Thus, treating that direction as empty for
  every row in the enlarged core would be incorrect. If using mod 47
  as the final fiber, try conditioning on that row's activity using
  the [rare-direction inequality](RAY_CAP_FRONTIER.md#a-conditional-geometry-bound-when-a-missing-direction-fills)
  rather than dropping back to the crude threshold of 48 everywhere.
  If using mod 53 as the final fiber, that row belongs to the new
  family and its activation cap must include the actual mod-47 weight.
- Next, keep the winning fixed measure and quantify the smallest
  **valid overlap correction** that could overcome the deficit. Use
  pair intersections from rows outside the two existing correction
  blocks to avoid double-counting. Start with disjoint primary
  supports; for overlaps, use a lower bound over *all* offsets under
  the actual measure. If escape remains nonpositive, stop and report
  the gap rather than searching higher smoothness.
- The [multiple-spare ray lemma](RAY_CAP_FRONTIER.md) explains exactly
  when the doubled-ray trick generalizes: if mod 53 is later used as
  a weighted base coordinate with two nonparallel deletions and all
  four spare directions remain unused, the best worst-case inflation
  under the ordinary caps is `5/4`, not 2. That is an option for a
  later lift, not a way to improve the current mod-53 fiber directly.
- For the next independent audit, pin the census revision and have
  the reviewer recover the four missing normals and the unique
  `(1,11)` witness from independently generated orders, then return
  their script, the clean-run command and the first failed inequality
  or exact positive slack. Keep this work separate from the 47-smooth
  submission candidate.

The [swapped-fiber pilot](SWAPPED_53_PILOT.md) tried putting 53 in the base and
using 47 as the final fiber. Optimizing the split for its winning anchor
pair improved the certified lower bound to about `-0.00396651`, still
nonpositive. The pilot did not certify a conditional mean or an exclusion.

**Later result:** A different [mod-36 + multi-line construction](SMOOTH_53_MOD36.md) gives an exact strict bound for the entire bounded pure pool. The census and the earlier negative pilots remain unchanged in scope.
