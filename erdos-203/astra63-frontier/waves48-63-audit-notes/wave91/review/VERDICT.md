# Wave 91 | 22 finite exclusions reproduced; merge on hold

**152 of 557 fixed periods excluded, 405 unresolved.** This includes the 130 previously reviewed through Wave 90. The 22 additions verify earlier claims, not new targets outside the old set of 213. Of the remaining 405, 61 were previously claimed and 344 were not. This does not change the historical 748 ledger or settle Erdős #203.

[Replay](REPLAY.md) · [Exact bounds](direction.json) · [Projection argument](direction_peer.md) · [ID sets](join.json) · [Council](council_final.md) · [Audit findings](AUDIT.md)

## What was rerun

The incoming 12-file bundle is a toolkit and work plan, not a certificate archive. Starting at review commit `8a19f49880a7a8d42e379533a60703913bf44d51`, we recovered the 22 IDs from the public ledgers and regenerated the prime census through 22 million. We computed full integer GCDs, checked the supplied GMP helper with the actual opposite power as modulus, and separately used binary powering with Mersenne reduction. The algorithms share GMP. The public replay uses standalone full and folded computations, with no dependency on the incoming package.

We checked 1,693 known period–prime incidences, exact orders, valuations and complete products. Six periods have nontrivial residuals; independent trial division confirmed all seven residual factors. Every conditional union bound is strictly below one. The largest is **2632393/2664090** at **L = 10656360**, with margin **31697/2664090**. A separate implementation checked the stripe geometry via a tangent test. The argument assumes one translated kernel per distinct eligible prime on the fixed-period torus. It does not assume the excluded stripes are distinct.

## Decision

Release the finite certificates for inspection only. **Do not merge PR #2.** The input gate accepts missing evidence; the proposed H3 argument has an explicit counterexample. Leave #3 open for historical reproducibility and #4 for the original algebra and simultaneous assignment. The proposed separate Python/PARI all-divisor archive has not been produced. A new finite proof does not recover a historical artifact.
