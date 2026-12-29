# Wave 82 T06 canonical M3/M2 review

**Verdict: scoped PASS; not a global theorem or merge approval.** Executed from Git checkout `914d2112fdab9a8c60398037a4931aeabf639b46`:

```sh
python3 -B -O w82_t06_m3_m2_canonical_audit.py --repo /path/to/pinned/open_solving --out t06_live.json
```

The original T06 returned exit 0, all 11 checks true, elapsed 53,348 ms (14,701 ms canonical T03 and 35,945 ms canonical T04). Also called the certificate/witness helpers separately: 57 residuals, 92 prime roots, 117 recursive nodes, four large roots; integer cover 88/88 with no misses, cardinalities (8,11,13,4), centered sums zero, second moment of A equal to 60. T03 checks full n−1 Lucas factorization recursively for large primes and deterministic Miller–Rabin below 2^64; T04 reconstructs the canonical resultant calculation rather than relying on the legacy ledger alone.

## Crucial branch distinction

- T06's characteristic-zero rank-three calculation initializes its second moment to a fixed nonzero kernel vector. Normalization to t=1 is justified over the algebraic closure by scaling x by a square root of t^{-1}, and is sufficient for a necessary inconsistency result. It does **not** by itself eliminate the zero second-moment branch. In characteristic zero 56 W4-inconsistent rank-three strata plus six later eliminated strata make 62/63, with the surviving rank-three stratum (8,11,13,4), m=-1 giving an explicit actual local cover. Four generic rank-two strata are excluded from this denominator.
- The inherited independently replayed W81 T03 separately treats v2=0, v3≠0 for the 61 canonical beta=11 shapes, proper prime q>max(shape) and legal m≠0,1. All 112 finite exceptional roots and five generic M3 rank-drop loci are covered there. This result supplies the v3≠0 branch needed when reading T01, but not v2=v3=0. The earlier W78 all-K0 extension in `wave78/review/h3a/` and separate m=-1 proof concern v1=v2=v3=0; refer explicitly to the W78 provenance when joining these arguments rather than claiming T06 alone excludes all zero-moment cases.
- The T06 recurrence appends only A's reciprocal tail. For these canonical shapes B degree is 11 and the loop stops at W11, so B's reciprocal tail never activates. Extending past W11 would need both A and B tails, as T01 does.
- M2 rank-drop equivalence has the proper-prime scope q>max(a+1,b+1,c,d), not merely q>max(a,b,c,d) for general shapes. In the 61 canonical beta=11 shapes b=11, a≤11, so a prime q>max(shape) automatically exceeds 12 and satisfies the stronger scope. The edge counterexamples in the inherited M2 audit are still relevant when attempting arbitrary shapes.
- The factor-tree helper reads preflight-pinned files. It checks factor products and certificates, but standalone invocation does not hash them, and default JSON parsing is not itself a strict schema validator. Use the external preflight with all pinned inputs for a publication-grade replay, and do not conflate the 92 roots here with the 90-prime T09 certificate suite.

Scope remains local, not actual-prime labeling, CRT/global compatibility, or a proof of Erdős #203. No new global bound and no issue closure.
