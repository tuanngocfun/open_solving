# Erdős Problem #203 — Wave-12 Mega-Swarm Master Package (Codex Handoff)

**Upstream Baseline**: `tuanngocfun/open_solving` (`erdos-203-binomial-hybrids`, `erdos-203/astra63-frontier/wave7-cardinality`, pinned `v9` commit `a199917f681b88b694f44e266bd4d7fb02974ae7`)  
**Sole Author**: Nguyen Tuan Ngoc (ORCID `0009-0002-8306-6269`)  

---

## Strict Scope Guardrails

1. **Erdős Problem #203 remains OPEN.** Nothing in this package claims an unrestricted resolution of Erdős #203.
2. Every certified bound applies strictly to **distinct fixed primes in finite periodic covers in the pinned `v9` model**, with **pure/noncube** vs **cube** kept strictly separate.
3. **Full transparency on what `replay_wave12.sh` verifies**:
   - `bash replay_wave12.sh` verifies `SHA256SUMS`, runs the `10/10` adversarial mutation suite under `python3 -O`, and runs **exact slice-weighted (`R_1 = 1`) binding-phase (`idx = 552`) verification with `O(N^2)` brute-force parity** on the Wave-11/12 milestones (using the inherited exact reconstruction logic!).
   - It does **NOT** claim that a 30-second binding-phase replay replaces a full 576-phase run; to re-run a full 576-phase sweep for one of the three shipped presets from scratch, invoke:
     ```bash
     python3 src/wave12_certifier.py --preset ip2_500k --all-576 --out evidence/ledger_ip2_500k_576.jsonl
     python3 src/wave12_certifier.py --preset ip3_400k --all-576 --out evidence/ledger_ip3_400k_576.jsonl
     python3 src/wave12_certifier.py --preset path_d_500k --all-576 --out evidence/ledger_path_d_500k_576.jsonl
     ```

---

## Quick Verification Commands

```bash
bash replay_wave12.sh --check-only   # Verify SHA256SUMS + 10/10 mutation tests under python3 -O
bash replay_wave12.sh                # Above + live exact slice-weighted (R_1=1) idx=552 replay + Path D
```

---

## Directory Layout

- `START_HERE.md` — This file.
- `inputs/` — Exact pinned `noncube_occ_2401_manifest.json` + all 10 `dependencies/` files from `v9`.
- `src/` — Codex's `reconstruct.py`, `strong_sorted_tail.py`, hardened `wave11_gate_v3.py`, `test_mutations_v3.py`, and unified `wave12_certifier.py` (proper slice-weighted `R_1 = 1`, zero bare `assert`s, unaliased tail-only `w_last`, `O(N^2)` BF parity).
- `evidence/packaged_phase552_replay.jsonl` — Codex's exact reference log for `idx = 552`.
- `replay_wave12.sh` & `SHA256SUMS`.

The shipped evidence JSONL records earlier phase-552 reconstructions only;
it does not contain complete Wave 12 ledgers or a Path D reference run.
The index-17, mod-35, Path D at P=400k, and new cube experiments are not
replayable with the shipped presets. No unrestricted Erdős #203 claim is made.
