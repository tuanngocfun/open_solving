# Erdős Problem #203 — Wave 34–35 Mega-Swarm & Councils Audit Package

**Status:** Erdős Problem #203 remains **OPEN**. All numerical bounds apply strictly to the finite periodic covering model (`S = 10^24`, exact integer / rational arithmetic, `python3 -B -O`, zero bare `assert`s). Published `RELEASE` baselines (`16,652` W18B-01, `10,169` W16, `LB = 8,841` W19B-01, `2.839099` W21B-01) are **strictly untouched**.

## Quick Verification
```bash
sha256sum -c SHA256SUMS.txt
python3 -B -O run_all_verifiers.py
```

## Contents
- `Erdos203_Wave34_35_Master_Report.md`: Complete Wave 34–35 research & adversarial Council report.
- `run_all_verifiers.py`: AST zero-bare-assert checker + master runner.
- `verifiers/verify_L120120_coupled_fibre.py`: Verifies the 25-line `AG(2, 13)` cover witness (`169/169`) AND the exact `(11, 13)` 2-prime coupled-fibre Jamison proof eliminating `L = 120,120` (no index cap).
- `verifiers/verify_structured_families_and_q3.py`: Verifies `q = 3` projection contraction (`v_2 = 6`, `306,180x` vs `lcm`) and unconditional index-free elimination of `P_17# = 510,510` and `L = 330,330`.
- `verifiers/verify_ledger_coincidence_and_bbmst.py`: Verifies exact `S = 10^24` Wave 35 ledgers (`[B]` conservative all-offset-sound `2.071324` and `[A]` conditional `2.067905`), explicit `gcd(m, 6) = 1` offset-coincidence witnesses, and the BBMST `< 2.0` NO-GO barrier.
- `SHA256SUMS.txt`: Cryptographic integrity manifest.
