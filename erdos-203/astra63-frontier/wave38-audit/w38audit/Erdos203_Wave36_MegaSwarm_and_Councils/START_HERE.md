# Erdős Problem #203 — Wave 36 Mega-Swarm & Councils Audit Package

**Status:** Erdős Problem #203 remains **OPEN**. All results apply strictly to the finite periodic covering model (`S = 10^24`, exact integers / `fractions.Fraction`, `python3 -B -O`, zero bare `assert`s). Published `RELEASE` baselines (`16,652` W18B-01, `10,169` W16, `LB = 8,841` W19B-01, `2.839099` W21B-01) are **strictly untouched**.

## Quick Verification
```bash
sha256sum -c SHA256SUMS.txt
python3 -B -O run_all_verifiers.py
```

## Contents
- `Erdos203_Wave36_Master_Report.md`: Complete Wave 36 research & 3-Council adversarial audit report + Wave 37 GO/STOP roadmap.
- `run_all_verifiers.py`: AST zero-bare-assert checker + master runner.
- `verifiers/verify_frontier_coupled_fibre.py`: Independently verifies coincidence-safe `u_max = T // f_min`, all 5 density-resistant frontier eliminations (`180,180`, `240,240`, `288,288`, `432,432`, `576,576`) with `cofactor = 1`, and smallest survivor `L = 166,320`.
- `verifiers/verify_bbmst_tail_and_2_0.py`: Verifies exact `S = 10^24` breakeven (`5.2648%` on `q >= 23`, `delta_crit = 0.06663040`), Council 2's single-prime `q = 23` overclaim catch, and full-range `[23..199]` tight `alpha_r^{max}` `< 2.0` feasibility.
- `verifiers/verify_b0b_coincidence_nogo.py`: Verifies `gcd(2^720-1, 3^720-1)`, `gcd(2^1008-1, 3^1008-1)`, exact coincidence probabilities (`1/5`, `1/7`), and simultaneous CRT witness `m = 2P - 1` proving `NO-GO` on Direction 3.
- `SHA256SUMS.txt`: Cryptographic integrity manifest.
