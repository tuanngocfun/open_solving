# Root and canonical regression — independent council

Scoped **PASS** on available independent artifacts and pinned W83 inputs. The submitted W84 unified source replay was still pending at this review's completion; the first outer replay exited 1 with no child diagnostic, and the separate standalone T05 JSON was not yet present. Do not infer source execution PASS from the inherited certificate checks below.

The pinned baseline is 9bc26314f58b79f950fc30ef8277b8be8708ad64. The specialist's fresh dense recurrence output agrees exactly as parsed JSON with W82, and the direct rank, characteristic-zero history, and certificate summaries agree with W83. My own executable `roots_peer_w84.py` independently reconstructs the 8 finite witnesses directly from pinned W83 T04, checks set cardinality, duplicates and residue range, and enumerates all 495 A×B pairs; all covered. It computes M2 by repeated polynomial multiplication and forward Gaussian elimination (different from determinant minors and binomial coefficient used by specialist), confirming six rank-three and two rank-two witnesses. The two rank-two rows both cover 44/44. Rechecked the separate integer 88-pair witness.

Reconciliation of complete finite keys and nonzero-second-moment elimination rows confirms 78 = 74 + 4 + 0, and disjoint 8 = 4 + 4 + 0; no overlap between these two ledgers. Neither ledger is a global actual-prime census. The two singular zero-second/zero-third-moment rows are (4,11,9,4), q=73,m=57 and (4,11,7,6), q=4859273,m=4178242. Fresh execution of the pinned independent W82 h4 kernel checker, restricted to these two keys (four runs), reproduces both branches: h4=0 forces all roots zero by W14, while a normalized nonzero h4 is inconsistent by W8. The normalization is over the algebraic closure using fourth-root dilation, not a claim of a fourth root in the base field.

Canonical regression summary: 75 M2 rank-two keys, 112 unique legal M3 rank-drop roots; 57 residual factorizations, 92 certified primes, 117 recursive certificate nodes, four large roots. Seven characteristic-zero histories match prior independent results. The 62/63 generic rank-three result covers nonzero v2 only; the four rank-two strata require separate treatment. v2=0,v3≠0 canonical branch is not a proof of v2=v3=0. Historical 116 Bezout identity count is inherited and not independently recomputed in T05. These results do not discharge actual-prime labeling, unrestricted lifts, CRT/B1–B5, or original all-k incl. r=1 obligations.

Replay:
```sh
python3 -B -O roots_peer_w84.py --repo CHECKOUT --roots ../roots --out /tmp/roots_peer_w84.json
```

**Issue #4 OPEN; PR #2 HOLD.**
