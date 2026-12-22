# Independent Wave 18–21 audit: Git replay

Start with w21audit/WAVE21_INDEPENDENT_AUDIT.md. Inputs w18–w21 are exact extracted originals, and earlier dependencies needed by new portable replay scripts are included separately. The identical Wave 12 replay dependencies are reused from the sibling wave12-audit directory; pinned staging files are generated in a temporary directory. No Git push.

## Quick certificate consumer replay

From the wave21-audit directory, use bash replay_quick.sh; Python 3 standard library only, no network. This checks the exact dual constraints, candidate pencil and five-row pilot, integer budget synthesis, weighted collision diagnostics and the pinned release integrity/ledger gate. It is **not** a full DFT/phase/geometry regeneration.

Longer source-level replays (optional):
- python -O w21audit/work/model_b/independent_modelb_suffix.py (exact finite wheel).
- python -O w21audit/work/rho/w18_replay_portable.py (g++ with OpenMP, about 81s in audit).
- python -O w21audit/work/rho/independent_rho.py (44 first moments; ~minutes).
- python -O w21audit/work/rho/directional_rho_pilot.py (finite genuine directional caps).
- python w21audit/work/lp/run_lp.py; python w21audit/work/lp/means.py; python w21audit/work/lp/extra.py; python w21audit/work/lp/survivor_lp.py (NumPy/SciPy; stored duals verify without them).
- python w21audit/work/cube/replay_low.py; then python w21audit/work/cube/replay_prior.py (g++, GMP, OpenMP; use non-optimized Python as inherited frontier_base prohibits -O). Newest delta: w21audit/work/cube/cof w17audit/cube_delta_orders.txt 2 after low verifier builds cof. Then run python -O w21audit/work/cube/check_partition.py.
- python -O w21audit/work/release/check_repaired_pathi.py for independent ledger checks. W2 cap source replay uses python without -O.

Producer scripts retain historical source paths in original snapshots; generated portable copies under work use relative layout where necessary. Some optional source scripts require SciPy/NumPy/SymPy. This bundle includes original extracted sources as research inputs, not a claim that every original producer is fully portable or regenerated. Check exact SHA256SUMS, and distinguish result logs from fresh execution.

For research, use the weighted factorial lemma as a finite-stage pilot, not the Poisson surrogate.
