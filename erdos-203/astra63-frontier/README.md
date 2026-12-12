# Erdős #203: Astra 6.3 frontier, 12 December 2026

**Status: partial results.** These notes are separate from the preprint and from submissions vcmt52 and 4UAAZ8. They do not settle the existence of (m) for the original problem. GPT-6.3 Astra explored independent pure-cover and hybrid arguments; Miso checked the arithmetic, integrated the proofs and supplied the replays. No literature-priority, referee, or Lean certification claim is made.

- [Pure covers: a direction-sensitive double peel](double-peel.md). An offset-uniform obstruction with no upper order cutoff for a restricted family. It handles the cluster $\{23,47,71\}$ together with 328 further actual non-full-order primes.
- [Three necessary exceptions](three-nonfull.md). Same measures, sharper union accounting and an exact 309-pair replay.
- [Four necessary exceptions for pure covers](four-nonfull.md). Exact off-base savings and a ten-triple gate.
- [Saturated hybrid transport](hybrid-saturation.md). At least two non-full-order primes in general, four if m is a cube.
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
```

**Next checkpoint:** use the essential-cell test to prune exact hybrid quotient searches, and look for a majorant that absorbs uncontrolled extra top-level rows from the all-full-order tail. The 64 pairs unresolved at `242f74a` are still unresolved in their unrestricted formulation. The current proof must not be used to assert that any arbitrary extension of the finite regression fails.
