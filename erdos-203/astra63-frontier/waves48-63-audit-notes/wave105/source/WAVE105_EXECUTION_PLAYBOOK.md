# Wave 105 Execution Playbook — Erdős Problem #203

**Status**: `CANDIDATE_WAVE105_PENDING_CODEX_AUDIT`  
**Governance (Locked, Unchanged)**:
- `Erdős #203`: **OPEN** (no unconditional upper bound on `K`, no global closure claimed)
- `PR #2`: **DRAFT/HOLD**; `Issue #3`: **OPEN**; `Issue #4`: **OPEN**
- Default branch `erdos-203-binomial-hybrids`: untouched at `b4437020f3761252f5f7538008176fa3496f2009`
- Ratified `GE100`: `557/557` (`c66d7a22aaa848c04c52fe5e94de87047c4474e9`)
- Ratified `Beyond-GE100` (separate register): `32/32` (`a40eaa48269bd25670b9a9439299322da7969bfb`)
- Prior Codex Mega-Swarm Audit (Wave 104): `41bc2c7ea236f38e52e2500b0f0f88014c3edd4e`
- `historical_748 / S17 / S18 / S19`: `UNKNOWN_UNSUBTRACTED`; `Batch_1B`: `NOT_EXECUTED`

## Clean-Room Verification Commands

```bash
unzip -q erdos203_wave105_receipts_reciprocal_h3_crt_joint_order.zip -d w105_clean
cd w105_clean

# 1. Zero-SyntaxWarning compile check on all Python scripts (Python 3.11/3.12+)
python3 -B -W error::SyntaxWarning -m py_compile *.py

# 2. Full 10-track master regression in BOTH -B and -BO modes
python3 -B  w105_master_regression.py --out /tmp/w105_reg_B.json
python3 -BO w105_master_regression.py --out /tmp/w105_reg_BO.json

# 3. External Lean v4.19.0 kernel verification (Lean not installed on build VM)
lake env lean W105ReceiptAndTopK.lean
```

## Wave 105 Track Summary (Addressing All Wave 104 HOLD Defects & Priorities)

1. **Track 1 — Proof-Carrying Receipt Gate v4 (`w105_proof_carrying_receipt_gate.py`)**:
   - Strictly separates `WITNESS_OBSERVATION` (`W <= B` never certifies a global bound), `BOUND_REFUTATION` (`W > B`), and `EXHAUSTIVE_CONDITIONAL_BOUND` (`NONEMPTY_CORE_ONLY` vs `ALL_RESIDUES_INCLUDING_EMPTY`, reproducing Codex's `1x1` center-scope & `B=7` countermodels, `12/12` fixtures PASS).
   - Preserves full `32/32` W102 dual-mode C++/Python parity (`4,962` prime entries, `5,102` valuations, `gcd_exit=0`, `fan_exit=0`).
2. **Track 2 — Cutoff-Free Receipt Verifier (`w105_cutoff_free_receipt_verifier.py`)**:
   - Verifies `5,170` heavy primes, `962` triple primes, `16/16` witnesses, conditional `K_max = 46, 74, 62, 74`, and exact `75 -> 74` drop diagnosis (`drop_delta = +3`, `B(75): 1997 -> 2000` on `L=10462320, q>1000`).
3. **Track 3 — True Reciprocal A/B H3 Bridge (`w105_h3_true_reciprocal_bridge.py`)**:
   - Direct reciprocal series `prod(1-xt)^{-1}` with `q=13, m=2, (4,11,7,6)` positive control (`44/44` pairs, `A_6=7, A_8=3, A_12=1, A_14=5, B_12=1, B_14=3`, `A_1=0`).
   - Exhaustive tight local-cover censuses (`q=5,7` + structured `q=11,13`) proving `A_1=0` occurs on `1/q` of tight covers (including non-antipodal examples at `q=7`), `v_2=0` and nonsquare normalizations are generic, and truncated proxy `A_k=0 (k>|A|)` fails on `100%` of actual tight covers.
4. **Track 4 — Conditional `r=1` Theorem & Sole Survivor Audit (`w105_h3_r1_theorem_and_survivor.py`)**:
   - Verifies `N+1 = p^m` across `25,347/25,347` pairs (`59` survivors matching `slope__r1_full_theorem.json` identically) + `A_1=0` degenerate unique solution `(0,0)`.
   - Deep-audits sole fixed-`A` survivor `(3,9,5,5), N=10, p=11`: `r=2..4` fails for true reciprocal series, and exhaustive affine-reduced `F_11` cover search (`1,013,265` triples) proves `0` actual covers exist with `(|A|,|B|)=(3,9)` and `|C|+|D| <= 10`.
5. **Track 5 — H3 Fail-Closed All-48 Engine v3 (`w105_h3_all48_failclosed_v3.py`)**:
   - Rejects 0-row, empty `--indices ""`, out-of-range, duplicate, reversed-range, and non-integer selections with `W105_H3_ERR_INVALID_SELECTION` (`exit 1`) and eliminates v2 double-prefix stderr.
   - Full `48/48` replay matches Codex `all48.json` identically (`511` roots, `218` live branches, `0` unfactored cofactors).
6. **Track 6 — Fast C++17+GMP Joint-Order Census & 5M Engine (`w105_joint_order_engine.cpp`, `w105_joint_order_audit.py`)**:
   - Reconciles `5M` cutoffs (`B_1M = 3,963`, `B_5M = 4,731`) in ~2s (eliminating Wave 104's ~10-minute timeout).
   - Exact global joint-order census up to `ord <= 300` (`82` primes), matching `M=100` (`29` primes, `B=1896`) and `M=200` (`59` primes, `B=2277`), and pinning exact critical cap `M_crit = 120` on both `grid_1x1(2000)` (`1998 -> 2015`) and `40x50` (`1991 -> 2009`).
7. **Track 7 — CRT-Primary & Quotient-Grid Density Projection (`w105_crt_primary_density_audit.py`)**:
   - Exact `d_p/e_p` quotient-grid weights (zero Mertens tail estimates), reproducing `5M` `3761064367820154163/3337904208038400000 ≈ 1.1267742 > 1` (neither proof nor cover) and exhaustively cross-checking held-out complete period pools `L in {12, 24, 36, 60, 120, 360}`.
8. **Track 8 — Lean `v4.19.0` Repaired Base + Receipt Soundness (`W105ReceiptAndTopK.lean`)**:
   - Byte-for-byte prefix preservation of Codex's compiling `lean__W104TopKResidual_repaired.lean` (`56` base theorems) + `namespace W105ReceiptSoundness` (`witness_gt_refutes_upper_bound`, `witness_le_insufficient_for_upper_bound`, `pointwise_inferior_prefix_preserves_global_max`), `0` `sorry`/`axiom`/`native_decide`/Mathlib. Requires external `lake env lean` in Lean `v4.19.0`.
9. **Track 9 — Provenance Manifest v9 (`w105_provenance_manifest_v9.py`)**:
   - 10-checkpoint lineage through `41bc2c7`, honest `historical_scope_ledger`, `MANIFEST_SHA256.json` bijection, and `0` `SyntaxWarning` gate across all `.py` files.
10. **Track 10 — Red-Team Gate v5 (`w105_redteam_gate_v5.py`)**:
    - `10/10` live executable mutations (`MUT-77..MUT-86`) killed with `10/10` unique `W105_ERR_*` codes on `-B` and `-BO`.
