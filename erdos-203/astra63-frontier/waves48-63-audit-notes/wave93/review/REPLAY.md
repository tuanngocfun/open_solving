# Public W93 scoped checks

First use the Wave 92 public replay instructions at the W92 reviewed commit `23e4de8e6870552d85dcfc4d2f2739ecf53850f5` and require an actual zero exit for the complete replay, including freshly computed full and folded GCDs. Save the regenerated census. No private input is needed for the following checks.

From the repository root, set A to the absolute path ending in `erdos-203/astra63-frontier/waves48-63-audit-notes`. Set CENSUS to the regenerated census TSV. From a checkout containing the published W93 review run:

```bash
set -euo pipefail
python3 -BO "$A/wave93/review/canary_gate.py" "$A" "$CENSUS" --self-test
python3 -BO "$A/wave93/review/council_power.py"
```

The first command must produce the eight-row summary and four rejection messages in canary_gate.log. It does not attest to freshness of the upstream arithmetic or allow certification of another cohort. The second runs Euclidean GCD, sieve primality, factor stripping and exact divisor orders on the full factor lists preserved in power.log. Its results must match council_power.log. Neither of the two small power periods is excluded by the complete joint-order mass.

The independent W93 incoming-source adversarial probes and W93 GCD CLI receipts are separate diagnostic artifacts. Do not treat their fixture exit codes as a release verdict.
