# Replay and artifact boundaries

Keep the original Wave 99 ZIP separate. Extract it into a clean directory I, install the required dependencies in a separate environment (tested Python3, gmpy2 2.3.2, ortools 9.15.6755 and g++ C++17). Run `python3 -B test_w99_master_regression.py` and `python3 -BO test_w99_master_regression.py` inside I. The four master logs distinguish missing-dependency and completed tests. Independent scripts use the extracted directory via PYTHONPATH or an explicit argument. From this review folder:

```bash
export PYTHONPATH="$I"
export W99_SOURCE="$I"
python3 -B m1.py "$I"
python3 -B minimal_independent.py "$I/w99_compact_amo_binder.py"
python3 -B minimal_grid_extension.py
python3 -B binder_independent.py
python3 -B amo_peer.py
python3 -B rup_math.py "$I"
python3 -B jtree_independent.py
python3 -B large_jtree_independent.py
python3 -B tree_generalization.py
python3 -B council_tree_pairs.py
python3 -B qr_peer.py
python3 -B cegar_independent.py replay cegar_trace.json
python3 -B provenance_audit.py "$I"
```

See archive.md for replay against the original parent repo checkout with real pinned bytes. For long CEGAR runs, the captured trace is a single actual run and wall-time-dependent counts cannot be expected to match every rerun. Run scripts with -BO as appropriate; the mathematical receipts are scoped, not global proof or production gate. No Batch 1B execution.
