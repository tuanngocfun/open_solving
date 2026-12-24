# Wave 47 — independent audit and frontier experiments

**Erdős #203 remains open.** This directory records an independent review of Waves 39–46 and new finite, precisely scoped results. It does not assert a complete 6-million-period exclusion or a solution to the original problem.

Read [the synthesis](W47_AUDIT_SYNTHESIS.md) first. It was written before this repository publication and records the review-time status.

| Track | Result | Scope |
| --- | ---: | --- |
| [Exact integer period exclusions](out/combined/PROOF.md) | 6,516,721 of 7,000,000; 483,279 unresolved | Finite pure-cover periods only |
| [q=29 census](out/c_q29full/REPORT.md) | 359 no-cover, 203 cover | 562 canonical H-blind four-direction profiles |
| [q=31 census](out/c_q31full/REPORT.md) | 499 no-cover, 235 cover | 734 canonical H-blind four-direction profiles |
| [q=37 pilot](out/x_q37pilot/REPORT.md) | 19 new exclusions and one witness | Partial local classification |
| [Exact GCD certification](out/d_gcd_cert/REPORT.md) | Four full-scale spot checks | Full Wave 46 closure remains HOLD |
| [Arithmetic bridge](out/x_bridge/REPORT.md) | Exact finite-fibre verification | No global noncoverage claim |

## Layout and provenance

- `src/w39` through `src/w46`: original supplied wave files, preserved byte for byte, including their own manifests. Their presence does not endorse every claim.
- `out/r*`: replay audits; `out/d*`: deeper analyses; `out/x*`: exploratory work; `out/c*`: council checks. The numerical verdicts are in the accompanying reports.
- `RELEASE_SHA256SUMS.txt`: immutable original full review archive manifest, including bulk generated tables. Verify it against the original snapshot at commit [351ece7](https://github.com/tuanngocfun/open_solving/commit/351ece796d0a9de7bd4fcdd229656a32ec7ea285); later Markdown rendering-only edits are tracked by the current `SHA256SUMS.txt`.
- `SHA256SUMS.txt`: files retained in this repository, including publication notes and replay script.
- `REGENERATED_FILES.txt`: eight deterministic bulk tables omitted from version control to avoid redundant large data. The source data in `src/` is retained. Run the script below to restore byte-identical tables.
- Original release ZIP SHA-256: `0161e05884263405cc4784c8748b2a788c338630815a469f3deb0cb15e7c6505`. The ZIP itself and compiled executables are not tracked.

## Reproduce

From this directory, with Python 3, GNU C++17, and GNU coreutils:

```sh
sha256sum -c SHA256SUMS.txt
bash replay_period_tables.sh
sha256sum -c REGENERATED_FILES.txt
python3 -B -O out/c_q29full/registry.py
python3 -B -O out/c_q31full/check.py
```

The bulk-table replay takes several minutes on a typical CPU and needs memory for the 14-million-entry sieve. The other reports describe additional dependencies (GMP, SymPy, optional SciPy), full provenance, and the known limitations of author-provided replay scripts.

Claims marked HOLD or partial remain that way. In particular, matching a common divisor is not certification that it is the entire GCD. The four-direction local classification is not a proof of an arithmetic covering-system obstruction without a valid bridge for all offsets.
