> **SUPERSEDED in part (Wave66):** prior finite H3 active-slot higher-weight geometric elimination claims are withdrawn. A/B are reciprocal Lagrange moments, not polynomial coefficients vanishing above cardinality. The explicit local F13 Row4 cover refutes the old W6 elimination; corrected replay and scope appear in [Wave66 independent correction](../../wave66/review/VERDICT.md). Other reported results retain only their documented, independently verified scope.

# Independent Wave65 verdict

**HOLD.** Six independent reviewers and the coordinating audit agree on preserving the research draft and leaving #3/#4 open. This is a finite-period/local-algebra project, not a solution to Erdős #203.

## Integrity and provenance

- Archive SHA-256 and all 27 manifest entries match; 28 unique files, all UTF-8.
- All 48 submitted H3 TSV rows reconcile with the supplied log (0 discrepancies). This is log/ledger consistency, not an independent replay.
- D1 +625 reported rows, their new 14-column ledger, and the 12 associated exact GMP checks are not supplied. Keep the previously audited 27,500/32,031 as the evidence-supported archived subset; 28,125/32,031 is a reported count only. 28,125/32,031 rounds to 87.81%, not 87.80% (truncated).
- The new 13-case algebra suite, 18-case finite negative suite, and claimed unreduced Step 4 k=2..6 machine artifact are not supplied as standalone artifacts. The supplied matrix and S20 producer source are byte-identical to Wave64.
- The seven ledger counts in the submitted Issue #3 comment total 62,761. The prior denominator 63,054 additionally includes the disjoint 187 S18 and 106 S19 high-margin rows; adding the new 100 S20 rows gives 63,154 archived rows, before any additional D1 evidence is supplied.

## Issue #3 — finite replay

- Strict historical input gate re-ran: 8/8 tests, 18/18 inputs. Portable S17 replay ran 191/191 with the actual prior files. However, three invalid real-fixture mutations were accepted by the supplied portable checker (negative residual with adjusted total; non-hex G; negative bit length/caps). Derived checker fixes these and rejects all three; 10/10 regression tests and the genuine 191-row check pass. This is shape and identity validation, not proof of complete stripped GCD.
- Two independent S20 checks agree on the 100 new unique IDs, first 100 of pinned prior residual queue and disjoint from prior closures. Exact qS/qR/qTot, residual count/caps and modular divisibility agree for 100/100 conditional on completeness of stored G. Independent prime census: 1,389,259 primes p>=5 up to 22M, 914,181 nonzero joint-order entries, 0 mismatches. Two independent direct GMP full-GCD samples passed, including the worst qTot=5187515/5505192, at L=11010384. 326,882/333,333 is the updated ledger count, leaving **6,451 total**: 181 GE100, 194 in95, 6,076 Stage B. The separate all-100 producer replay completed (399.242 s); root compared all 100 rows, every mathematical field including G_hex exactly matches supplied output, only timing differs. Two direct full-GCD checks remain independently implemented rather than same-code replay.
- The 11 original S18 raw shard files remain absent. The existing 15-row sampling replay is not a full exact bound verifier. Integrate input pins, complete stripped GCD equality and exact total bound checks; recover missing provenance or narrow claims.

## Issue #4 — local algebra

- Original Wave65 checker on fresh environment replays 48 rows but has one unfactored Row32 cofactor (tested=508, live=216), unlike claimed 0/511/218. Exact factor product of 316381867157812957904202121124682158428066468633 is 179675444598409 times 1760852006599762566813775639147537. Compiling historical W64 GMP-ECM helper reproduced Row32 (unfac=0, tested=10, live=7). Package the missing dependency or pin its factor product. The derived checker pins this exact product; the independent deterministic Pocklington supplement establishes primality of the 34-digit factor. Full derived 48/48 replay with ECM explicitly disabled passed: unfac=0, tested=511, live=218; root compared all common TSV fields exactly (status renamed deliberately). Large-factor SymPy checks are probable-prime for >2^64, not complete primality proofs; separate exact Pocklington evidence is under derived-primality.
- The submitted mutation tests import/inspect a missing old checker filename. Derived version targets all-minors, with explicit paths, invalid/duplicate index guards and factor-support status distinct from branch resolution. Corrected mutation tests 4/4 and CLI test groups (now 5 including the pinned factor) pass under optimized Python.
- The ten scoped nonzero-v2 W6–W12 cases independently replay; zero-v2 extension yields only monomial coefficients for the same ten cases, h0=ones, h1=0, one-dimensional M2 kernel. M1 determinants are units for these ten; the translation normalization argument is documented under derived-h3, conditional on the geometric coefficient model and distinct-offset requirement that excludes that monomial, and other LIVE cases still need resolution. This does not cover h1!=0 or the rest of the finite-field branches.
- Beta20: shipped 243 cases match independently. Independent stdlib modular rank / coefficient check verifies the 243 new plus prior 1,341 canonical tuples (1,584 total); two distinct prime/slope witnesses on the 243 new cases. Generic Q(m), normalized h1=0 and v2!=0; no finite specialization theorem. Additional 31,017 full-column-rank checks for v2=0 force remaining coefficients zero over the generic field (not automatically a covering impossibility).
- Matrix: optimized replay passes k=2..5 and recurrence k=10,11, separate k=6 exact elimination passes. Cramer and leading-term induction consistent with normalization; claimed newly shipped unreduced Step 4 mechanism absent. Generic Q(m), not a formal machine-checked induction or all finite-characteristic cases.
- Pocklington proof subset covers 17/18 reported distinct maximum primes >=2^64, with 97 recursive proof nodes and 7 regression tests. One 173-digit maximum unresolved under bounded search; this is neither a proof of compositeness nor a certificate for every bad prime.

## Priority for next iteration

1. Supply missing D1 artifacts and S18 shards. Run full exact per-period replay with fail-closed gate, not further count inflation.
2. Make H3 dependency-independent; record fully verified factor product/primality support and separate every LIVE scope.
3. Turn generic symbolic rank into admissible-configuration proof with explicit normalizations and exceptional characteristic hypotheses. Extend the finite-field branch treatment only after those are frozen.
4. Keep the public status OPEN and retain the draft branch. No merge until outstanding scope/provenance criteria pass.
