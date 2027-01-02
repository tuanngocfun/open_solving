# Wave 99 independent audit — scoped RELEASE, overall HOLD

Input ZIP: 44,526 bytes, 11 files, SHA-256 `edb4e8890df827cb18d5f1cf7a17e83b8008c422551b4b2ff859c3dd1a81dbe7`. Parent review commit `38021833ceb0e06531bf9191089b47d2d1738814`. Input bytes and archive CRC verified. The original archive remains unchanged.

## Reproduction

The reported master tests reproduce 12/12 in both modes with OR-Tools 9.15.6755 and gmpy2 2.3.2 (GMP 6.3.0), C++17 compiler parity 17/17. An initial run without OR-Tools was 11/12 due solely to the missing dependency; the playbook should mention setup. No dependency-free claim is made.

| Track | Independent outcome | Scope |
|---|---|---|
| M1 | 202 exact GCD comparisons, 382 prime rows, 89 empty pools, 8 input controls | Large joint masses 21493/18480 and 4519/4095 exceed 1 |
| Minimal cores | All 5 genuine cores and 27/27 deletion witnesses; 327,680 subsets of 4×4 windows classified | Minimum sizes 2,4,4,9,8 for L6,12,24,36,48; complete-pool UNSAT excludes these fixed periods, not the general conjecture |
| Binder | 858/858 oracle decisions, 336 SAT,522 UNSAT, six AMOs; stock dual 11/11 | Full typed metadata receipt still HOLD |
| AMO | 49,146 projection checks, 468 one-true and 1,716 two-true UP checks; larger 17/33/65 checks | Encoding sizes are not proof-size guarantees |
| RUP/CDCL | 7,070 CNFs; 3,070 SAT models, 4,000 UNSAT; 4,876 independently replayed proof additions | Strict RUP only, not general LRAT/RAT |
| Junction tree | 360,360 assignment comparisons; finite fan bounds reproduced | Both periods unresolved |
| CEGAR | 186 raw CRT witnesses, 10,813 accumulated coverage checks; terminal 100/110 points unsolved | Bounded SAT prefix only, soft deadline |
| QR | 17 odd primes through 61, 34 orientations, 40,946 cofactor identities, 10,648 principal codim-two zero checks | Local matrix theorem, not H3 |
| Archive | Four named archived pins, fresh 49,240-row census, 8/8 full and modular native GMP, 8/8 directional bounds | Inherited W92 evidence only, not general gate |

## New finite bound results

The exact arbitrary-width RIP theorem gives pointwise slack equal to the number of active bag-graph components minus one. Nested fan bounds are monotone as center sets grow. Conditioning on the first two center residues and choosing the smallest of several valid conditional upper bounds is sound: maximize only after taking the pointwise minimum. See `tree_generalization.md` and `council_tree.md`.

| Period | H−n | Historical width1 | Exact star {5} | Width2 {5,7} | Best tested fixed width3 | Adaptive third center | Gap |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 55,440 | 138 | 62 | 64 | 88 | 98 | 100 | 38 |
| 65,520 | 119 | 54 | 57 | 78 | 89 | 90 | 29 |

All bounds use the same 400-point window and complete eligible prime pools. Adaptive choices among {11,13,17,19} improve the best fixed width-three bound; neither reaches the strict exclusion threshold. Exact pairing gives 94/83 separately. No claim of globally optimal bags.

The local QR theorem extends to every codimension-one square minor nonzero for odd prime q≥5 over Q and F_q; q=3 is exceptional. Principal codimension-two minors vanish for q≡1 mod4 and are nonzero for q≡3 mod4, q≥7. See `council_qr.md` for identities and limitations. Neither result proves the original H3.

## Remaining blockers

1. Binder and junction-tree metadata still not compared completely to canonical typed recomputation, even though valid integer examples pass. Require exact types, dimensions and all derived fields.
2. CEGAR stock receipts do not carry complete raw mathematical witnesses or validate the terminal semantics. Independent captured prefixes are verified, but are not a proof of an entire period.
3. Manifest v3 does not actually read all referenced archive artifacts or authenticate semantic receipt roles; modern raw pins were recovered independently. Historical 748 remains unknown/unsubtracted; original raw CNT_E/S17/S18/S19 provenance and integration remain unresolved.
4. Original H3 all-48/all-k, exceptional projective and characteristic cases, rank/support and eligible-prime transfer remain open. Local QR identities cannot substitute for them.

## Governance

The canonical GE100 frontier stays **160/557** (397 unresolved; 53 old claims +344 other). 152 inherited +8 W92; no new canonical exclusion. Batch 1B NOT_EXECUTED. PR #2 should remain DRAFT/HOLD, Issues #3/#4 OPEN, default branch unchanged. Erdős #203 OPEN. See the council reports for detailed objections and next steps.
