# Reproduction

Use a separate clean checkout CHECKOUT at pinned baseline 9bc26314f58b79f950fc30ef8277b8be8708ad64. From Wave84 directory:
```sh
(cd source && sha256sum -c SHA256SUMS.txt && zip -q -X /tmp/w84-recreated.zip *)
(cd review && sha256sum -c SHA256SUMS.txt)
python3 -B -O source/external_preflight_w84.py --zip /tmp/w84-recreated.zip --repo CHECKOUT --run-neg-tests --out /tmp/w84-static.json
python3 -B -O source/run_w84_unified_gate.py --repo CHECKOUT --timeout 600 --workers 3 --out /tmp/w84-unified.json
```
The outer dispatch with both flags was attempted and failed, see first_preflight_failure.log. Separate commands retain static and standalone gate outputs. Recreated ZIP metadata can differ, member bytes match manifest. Each audit/council report provides exact independent replay commands. All results restricted to finite/local arithmetic models.
