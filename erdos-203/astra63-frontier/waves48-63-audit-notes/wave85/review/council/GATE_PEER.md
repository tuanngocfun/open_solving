# W85 gate council — PASS for live audit and exact record joins; HOLD overall

At baseline `3c8d5de9b4fe4302ebfb6fded8e3049ca567d705` the actual standalone gate result is PASS, 9/9 tracks, 220343 ms, with 600 s per track and 3 workers. Independent semantic checker replay under `python3 -B -O` also passed 35 T01 rows, 101 T02 rows and 18 T03 records. This adds arithmetic verification, not an independent proof of all subgroup or primality predicates.

The further `gate_peer.py` replay binds live new-period rows to the ten independent direct-GMP proofs by exact period ID, shard (normalizing the independent integer shard label to `S18`/`S19`), GCD digest, GCD bit count, known-prime count, residual cofactor and exact rational additive/overlap/tail/final bounds. All ten agree. The 25 prior rows and 10 new rows are disjoint. The 101 submitted known-only screen IDs and exact bounds join bijectively to the independent block witness records. The exact packing peer adds only L=10137600, for 102 screens; all 102 remain distinct from all 35 proven period IDs at this baseline. Thus no double counting of known-only screens as W85 T01 exclusions.

The original summary validator does not require every underlying row ID, prime/order support, disjoint witness, complete factor product or arithmetic bound to be checked from the record. Those are supplied by separate producer runs and individual independent specialist verifiers. T03 pilot summary checks are not a standalone proof transcript: the independent directional certificate supplies its mathematical argument instead. T09 aggregate reconciliation does not itself bind exact row IDs. The successful live result does not certify unrestricted model closure.

Reproduce:
```sh
python3 -B -O ../gate/check_semantics.py --live-dir LIVE --out semantics_all.json
python3 -B -O gate_peer.py --live LIVE --review REVIEW --out gate_peer.json
```

Keep PR #2 HOLD and Issues #3/#4 OPEN until original provenance and theorem obligations are discharged.
