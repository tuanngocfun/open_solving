# Erdos Problem #203 — Wave 28 Mega-Swarm Master Results

- Status: Problem #203 remains **OPEN**. No GitHub push or external submission.
- Subagents: 10/10 completed in Wave 28 (185 cumulative).
- Arithmetic: Pure exact integer (`S = 10^24`, 0 floats, `python3 -O`-safe).

## Exact Zero-Double-Counting Model B Reconciliation (`S = 10^24`)
- Wave 27 baseline (`W28A-01` E2E PASS `86/86` SHA-256; `W28A-02` `68/68` mutations REJECTED):
  - `I_p`: `2425893040349183639218503` (`2.425893`)
  - `w_p`: `2426594768607552694484826` (`2.426595`) *(note: `W28A-01` flagged `q=41` mode-switch diff of `9757763015358819104` between `W26A-01` whole-tail 1D and `W27C-03` head-2D)*
- Track B (`W28B-01..04`, remaining 12 Heavy-16 primes `q=43..97` `30M -> 100M`, ALL exact `30M` bit-for-bit parity PASS):
  - `I_p` marginal delta: `-41966362888475122397508` (`-0.041966`)
  - `w_p` marginal delta (W27-aligned: `diag-only` `q=43..79` + `mb_diag+off_dp1` `q=83..97`): `-41964021600681616698595` (`-0.041964`)
  - `w_p` marginal delta (all `q=43..97` head-2D `diag+off`): `-41950525846098555352847` (`-0.041951`)
- Track C (`W28C-01..04`, retry `q=157, 167` at `DMAX=5000` + all 42 primes `(250, 500]` at `30M`, `42/44` PASS, `2/44` NO-GO: `q=317, 389` retained from `W24A-02`):
  - `I_p` PASS-only delta: `-14593499128305644257668` (`-0.014593`)
  - `w_p` PASS-only delta: `-14593483648732875891873` (`-0.014593`)
- **Wave 28 Final Reconciled Model B**:
  - `I_p`: `2369333178332402872563327` (`2.369333`), delta vs `RELEASE` `B0b` (`2839098056212535176474457`): `-469764877880132303911130` (`-0.469765`)
  - `w_p` (W27-aligned): `2370037263358138201894358` (`2.370037`), delta vs `RELEASE` `B0b`: `-469060792854396974580099` (`-0.469061`)

## Unchanged `RELEASE` Baselines (Pure vs Cube Strictly Separate)
- Pure `i_p <= 2` Repaired Path I (`W18B-01`): `16,652`
- Pure `i_p <= 3` Path G (`W16`): `10,169`
- Unconditional Cube `225k + p=37` (`W19B-01`): `LB = 8,841` (`N_eff = 8,840`, conditional `8,847`, census `123,268`)
- Zero-New-Assumption Global `B0b` (`W21B-01`): `2.839099` (`2839098056212535176474457 / 10^24`)
