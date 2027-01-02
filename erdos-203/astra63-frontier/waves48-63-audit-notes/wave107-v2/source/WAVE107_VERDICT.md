# Erdős #203 — Wave 107 v2 Candidate Bundle Verdict

- **Status**: `CANDIDATE_WAVE107_PENDING_CODEX_AUDIT`
- **Anchors**: Base `8fe3586c3dde19ea56c2dbac2525bb12e5bdc358`; Preflight `86c9cfd00251509ea422f7da2655eb4b1c2336b9`; Default branch untouched `b4437020f3761252f5f7538008176fa3496f2009`.
- **Governance Invariants (LOCKED)**: `Erdős #203` OPEN; `PR #2` DRAFT/HOLD; `Issue #3` OPEN; `Issue #4` OPEN; `GE100` `557/557` (`c66d7a2`); `Beyond-GE100` `32/32` (`a40eaa4`); `historical_748 / S17-S19` `UNKNOWN_UNSUBTRACTED`; `Batch_1B` `NOT_EXECUTED`.

## Headline Results
1. **Pure-Order Mod-36 Cap `60,000` (Track 6)**: Beats preflight `51,000` (`0.999394`). Exact `Fraction` worst orbit `(0,0,0,1)`: `10610118112622342996804142400530445577053/10629799706854491443971891200000000000000 = 0.998148451074 < 1` (`9,299 -> 2,538`, peel `[1650, 4]`, `286` anchors on `21` odd coords `5..83`, fresh HiGHS LP weights).
2. **Audit-Proof Unrestricted Cardinality `|P| >= 1,506` (Track 7)**: Verified `|P| >= 1,292` strictly PASS on `M=35,000` with freshly recomputed schedule-specific `tail_by_g`, then pushed on `M=60,000` (`9,299` primes, schedule `(26,25)`, `5,800` anchors) to **`|P| >= 1,506`** (`Pure 0.999912628597 < 1`, `Hybrid noncube 0.999913150832 < 1`, `Hybrid cube 0.955120593662 < 1`).
3. **Deterministic Census `M = 100,000` (Track 8)**: `14,856` primes, `267,194` valuations, `max_p = 2,839,915,919`, `max_raw_gcd_bits = 605` at `d = 98,280`, `max_pre_new_residual_bits = 71` at `d = 88,740` (sole `>64`-bit cofactor, factored deterministically by `mpz_class` Brent rho, `0` prob-prime, `0` unfactored).
4. **H3 Hall `|X| = 4` & Interior Sweep `211..353` (Track 5)**: Analytical proof ruling out minimal Hall-deficient `|X| = 4` for all primes `q >= 7`, `m != 0, 1`; ASan/UBSan-clean C++ sweep `211..353` (`25` primes, `12,129,032` normalized graphs, `0` hits outside `{2/3, 3/2}`).
5. **`all48.json` Local Grid Classifier (Track 1)**: Reproduced Row 4 (`q=13, m=2`, `+`) and Row 48 (`q=13, m=3,9`, `-`); added `9` local obstructions (`q=11, 13, 17`) and `4` positive witnesses (`q=17, 19`); `131` branches remain open.
6. **Lean 4.19.0 Extension (Track 9)**: `W107Extensions.lean` preserves Codex's exact 9-theorem prefix (`04040be87...`) + 6 new `import Std` theorems (`0 sorry`/`native_decide`). Local `lean` binary absent; requires external CI compile.
7. **Fail-Closed Gate v2 (Track 10)**: `run_w107_failclosed_gate.py` passes clean fixture (`-B == -BO` byte-identical) and kills `18/18` live mutants (`M1–M18`, exit codes `11–24`).

## Explicit Remaining Gaps
- Lean 4.19.0 CI compilation must run externally on Codex runner.
- `track3_h3_char0` and `track4_h3_unbalanced` still await mounting the exact W105/W106 recurrence builders for characteristic-0 `gcd(P_B, P_B')` and full exclusion pass across the `1,373` enumerated multi-hole unbalanced roots (`1,081` beyond T3's `292`).
- `131` branches in `all48.json` remain unclassified; local obstructions never close arithmetic rows without arithmetic-to-local transfer.
- Erdős #203 remains OPEN.
