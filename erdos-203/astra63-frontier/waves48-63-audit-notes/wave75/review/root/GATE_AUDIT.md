# Wave 75 release-gate audit (independent root)

Authenticated input: `erdos203_wave75_mega_swarm_complete.zip`, 67,361 bytes, SHA-256 `fd5e4a089e78ab2304e68411241342991e932b272feccc4c1c1ef488ec1b4290`. CRC all entries, 14/14 manifest files, 15 ZIP entries (including manifest), no path traversal/duplicate/symlink, verified before executing the package.

Original standalone preflight: 42/42 pinned dependencies matched pinned clean repository head `d2f356e74a7061ca528047696392e9efad368655`, 17/17 exact-code negative schema cases passed. See `preflight.log`. This demonstrates byte provenance of this particular artifact, not mathematical correctness.

## P0/P1 remaining scope

* Gate Step 0 invokes the package's own preflight script, so a truly independent trusted byte binding is a prerequisite; running an untrusted extracted preflight is not itself an external trust anchor. We separately verified the actual archive hash/manifest before execution. The actual input is clean.
* `--full-heavy` promises all-61 M1..M6 and 66-row 50M census but the only extra subprocess is `w75_t08_strict_census.py`. Neither t01 nor t02 is executed even in that mode. Nine/ten gate labels indicate gate steps, not completed specialist tracks. In particular, exceptions in t02 cannot be discovered there.
* Step 4 and Step 5 trust subprocess exit statuses. T05 reports counts and failure diagnostics but does not make mismatches a fatal check; T06 reports counterexamples to the new saturation claim without an explicit rejection. A published claim should have an independent verifier tying counts and outcomes to exact input keys, not merely a printout.
* Pins and a clean worktree certify a historical base, not all proofs or previously reported statuses. The historical base `d2f356e` is intentionally retained, and default `b443702` is not modified. No reconstructing or publishing the private historical queue.

## Live original gate

The unmodified `--release` run completed 9/9, exit 0; full log `../gate-run.log`. This includes T03 runtime 215046 ms. The optional heavy flag was not used in that run; T08 was independently run by the census reviewer. T01/T02 are absent from both release modes. This exact distinction is important: 9/9 gate steps passed without checking the two major algebra failures.
