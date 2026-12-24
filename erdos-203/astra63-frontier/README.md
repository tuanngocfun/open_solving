# Erdős #203: Astra 6.3 frontier, 12 December 2026

**Status: partial results.** These notes are separate from the preprint and from submissions vcmt52 and 4UAAZ8. They do not settle the existence of $m$ for the original problem. GPT-6.3 Astra explored independent pure-cover and hybrid arguments; Miso checked the arithmetic, integrated the proofs and supplied the replays. No literature-priority, referee, or Lean certification claim is made.

- [v9 manuscript map and evidence freeze](V9_MANUSCRIPT_MAP.md). Proposed theorem order, proof pins and release checks; no manuscript or submission change.
- [Pure covers: a direction-sensitive double peel](double-peel.md). An offset-uniform obstruction with no upper order cutoff for a restricted family. It handles the cluster $`\{23,47,71\}`$ together with 328 further actual non-full-order primes.
- [Three necessary exceptions](three-nonfull.md). Same measures, sharper union accounting and an exact 309-pair replay.
- [Four necessary exceptions for pure covers](four-nonfull.md). Exact off-base savings and a ten-triple gate.
- [Saturated hybrid transport](hybrid-saturation.md). The original transport and cube bound.
- [Four necessary exceptions for standard hybrids](hybrid-four-nonfull.md). The noncube off-base transfer and a restriction on which primes can supply the exceptions.
- [Full order plus odd-order index two](odd-index-two/README.md). An obstruction for both pure and standard hybrid covers, allowing arbitrarily many index-two rows of odd order.
- [Even order at index two](even-index-two/README.md). A 40-row necessity for cubes with only indices 1 and 2, plus a finite bottleneck diagnosis.
- [Finite stages 5 and 7](stages-five-seven/README.md). Incidence corrections to the current-stage second moment on two reference laws and their punctured variants.
- [Hybrid covers: punctured fibres and algebraic density](hybrid.md). Essential odd algebraic cells need at least $2(q-1)$ eligible prime rows, with no restriction on prime order or $q$-adic depth. The standard algebraic cells alone occupy at most $1-15/(2\pi^2)$ of the plane.
- [Initial notes](initial-notes.md). The earlier 1,804-row regression and CRT construction on finitely many rays. The ray direction is closed here: it does not generate a full two-dimensional witness.

## Reproduce

From this directory, use Python 3 (without `-O`):

```sh
python3 check_top_fiber.py
python3 check_mixed_block.py
python3 check_punctured_fibre.py
python3 check_phase_obstruction.py
python3 verify_ray_progression.py
python3 verify_hybrid_four_nonfull.py
```

**Next checkpoint:** use the essential-cell test to prune exact hybrid quotient searches, and look for a majorant that absorbs uncontrolled extra top-level rows from the all-full-order tail. The later three- and four-exception results constrain the *number* of exceptional rows, not unrestricted extensions of the earlier finite regression. The current proof must not be used to assert that any arbitrary extension of the finite regression fails.

## Later research audit (23 December 2026)

[Wave 34–38 research snapshot](wave38-audit/README.md) records the 57 named pure-period exclusions, corrected fibre proofs and residual-capacity method. Its global BBMST ledger is conditional and above one. It is separate from the preprint and prior submissions; see corrections and scope before using earlier pilot budgets.
