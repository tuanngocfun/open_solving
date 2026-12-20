# Erdős #203: two finite-cover cardinality certificates

**Partial result.** In the finite periodic polynomial-coset covering model of [v9, Theorem 4](https://github.com/tuanngocfun/open_solving/blob/a199917f681b88b694f44e266bd4d7fb02974ae7/erdos-203/preprint/Erdos203_Preprint_v9_ORCID.pdf), the following covers require at least this many **distinct actual fixed prime divisors** (p>3):

| Scope | Excluded total budget | Lower bound |
|---|---:|---:|
| Pure covers and noncube hybrid covers | 2,284 | **2,285** |
| Cube hybrid covers | 6,717 | **6,718** |

The same frozen witnesses replay to **3,884** (square but noncube), **6,604** (fourth power but noncube), **9,728** (sixth power), and **13,217** (twelfth power). These are specialized subfamilies under the same model and fixed-prime count. The separate slice-only noncube bound of **2,258** also replays, with full-reference synthetic caps, but is weaker than 2,285.

Neither result limits the order or index of the prime rows. The scope is the pinned model, not arbitrary factorizations of the individual terms. These bounds do not show that every solution would come from a finite cover, do not exhibit a solution, and **do not settle Erdős #203**. They improve the cardinality part of [vcmt52](https://erdosproblemaday.com/submission/vcmt52); they are not a new review request for the older Stage‑7 claim.

## Proof and exact replay

- **Pure/noncube.** Use the [pinned six-anchor mod-144 measure](https://github.com/tuanngocfun/open_solving/tree/5a75740cfa508f3c4d45fdbaa5445bbcc809b22d/erdos-203/astra63-frontier/post-v9-certificates/replay/sixth-anchor) and the odd-occupancy proof in the bundled baseline. At total budget 2,284, if at least 34 distinct actual scheduled odd anchors occur, the full odd reference neutralizes them and leaves at most 2,250 slots. The frozen mod-12-enabled 576-phase Wave‑3 certificate supplies this high branch. For lower occupancy, the Wave‑4 manifest partitions k=0,…,33 into 1,489 gap-free intervals across the 576 canonical phases. On an interval [L,U], one normalized base law is fixed, every finite and synthetic row is upper-bounded using the exact monotone caps at U, and the charged budget is 2,284−L. The exact replayer recomputed each interval's maximizer and obtained worst upper numerator **999998864279010228** over (10^{18}). The 1,489 exact envelopes cover 19,584 phase/occupancy keys; this is not a claim of 19,584 pointwise replays. No dummy earns a debit.
- **Cube.** Use the [pinned mod‑144 product/odd reference](https://github.com/tuanngocfun/open_solving/tree/5a75740cfa508f3c4d45fdbaa5445bbcc809b22d/erdos-203/astra63-frontier/post-v9-certificates/replay/mod144), a uniform lift on the extra 2/3-primary fibers, and transported mod‑12 weights. Cube translations permute slice labels and legal anchor offsets together. For each physical offset and actual mask a legal completion supplies a single fixed law before maximizing all splits. Replay derives the 3,072 legal full phase tuples from 16 representatives and checks all 32 masks. The binding mask has five actual anchor debits, leaving 6,712 charged slots; the exact raw-grid maximum is **999981902619364770** over (10^{18}), split (26,275,6411), verified by exhaustive splits at the binding phase. In the model an active quartic cell for a cube multiplier belongs to a twelfth-power multiplier. The separately replayed twelfth-power bound 12,950 more than suffices for this overlap.
- **Census and tail.** Use the old exact pinned pool through 40,000, then the finite exceptional-order tables. The independent shape scan checks 22 seventh-power tail guards through horizon 600,000, and the GMP residual verifier checks **every** one of 30,917 flagged orders, including orders with no listed prime. It leaves residual one after removing genuine listed rows and the proper-order components, certifying all 4,951 listed rows for 125k. The checked 100k/mixed tables are exact restrictions. The low-occupancy kernel additionally validates the pinned finite tail envelope and its 1,100 infinite guards. This is not a new independent derivation of the earliest baseline or a Lean verification.

## Browse the files on GitHub

| What you need | Where to look |
|---|---|
| Run the checks from a clone | [Replay instructions](replay/REPLAY.md) and [checksum manifest](replay/SHA256SUMS-AUDIT) |
| Wave‑4 verifiers and supporting notes | [Wave‑4 checks](replay/w4check/): [pure/noncube](replay/w4check/occ2285.py), [cube](replay/w4check/cube6718.py), [power families](replay/w4check/power_families_replay.py) |
| Frozen Wave‑4 witnesses | [Certificate manifests](replay/w4input/erdos203_wave4_master_release/manifests/) |
| Exact replay logs | [Pure/noncube](replay/w4check/occ2285.log), [cube](replay/w4check/cube6718.log), [power families](replay/w4check/power_families.log) |
| Inherited inputs and verifiers | [Wave‑3 audit](replay/w3audit/), [census tables](replay/w3input/erdos203_wave3_release/census/), [Wave‑3 witnesses](replay/w3input/erdos203_wave3_release/manifests/) and [pinned baseline ZIP](replay/Erdos203_Mixed_Tail_Council.zip) |

Run the commands in `replay/REPLAY.md` **from the `replay/` directory**. Its files preserve the paths and bytes of the original outer archive so the same checksums and commands work. The instructions still unpack the pinned historical baseline before replay. To download everything at once, use the original [replay.zip](replay.zip).

The result used AI assistance for search, code and adversarial checks; the deliverable distinguishes the shared mathematical inputs and independently implemented replays. No human referee or formal-verification endorsement is claimed.

Replay ZIP SHA-256: `54a079d7c63c6159f8f7b5f84b2a60db82f986618e1f47f5eef2e086aa97eef1`.
