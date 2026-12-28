# Erdős Problem #203 — Wave 67 Mega-Swarm Package

- **Base Commit:** `open_solving` PR #2 @ `ff87291` (`52` commits; default branch `b443702` untouched)
- **Verdict:** **HOLD** (Issues #3 and #4 remain `OPEN`; **Erdős Problem #203 remains OPEN**)
- **Hygiene:** AST `0/0/0` (`float`/`assert`/`truediv`) across all Python scripts, `0` `.pyc`/`__pycache__` files, `0` hardcoded container paths, `SHA256SUMS.txt` verified `100%` OK.

## Directory Contents
- `01_h3_reciprocal_9_candidates/` — Exact reciprocal-moment classifier for all 10 residual `K0=0` candidates (`5` ELIMINATED + `5` SURVIVING local sharp-grid covers = `552` directly verified covers), JSON summary, logs, and fail-closed SHA-256 pinned cache loader.
- `02_ecpp_strict_and_cache/` — Hardened left-to-right strict ECPP verifier (`23/23` links + `9/9` CRT/scalar regressions & mutations PASS).
- `03_issue3_semantic_replay/` — Unified fail-closed semantic replay engine defeating `100%` of `ff87291`'s `replay_gate_countermodels.py` (`20/20 PASS`, `250/250` D1 `1/e_p` exact match, `8/8` real stratified replay PASS).
- `04_issue3_hardened_producers/` — Hardened C++ producers (`stage_b_s18_w67.cpp`, `stage_b_s20_w67.cpp`, `gl_bypass_v4_w67.cpp`: `3/3` compile `0` warnings, `590/590` S18 unit tests, `16/16` negative tests exit `2`).
- `05_dir3_symbolic_step4_alignment/` — Step 4 exact `10/10` alignment log (even & odd balanced families `k=2..6`).
- `06_council_redteam_and_github_comments/` — Automated 8-point Red-Team Gate script & log, synthesis report, multi-agent council discussion, delta ledger, and ready-to-post GitHub comments for PR #2, Issue #3, and Issue #4.
- `SHA256SUMS.txt` — Cryptographic checksums of every file in this archive.
