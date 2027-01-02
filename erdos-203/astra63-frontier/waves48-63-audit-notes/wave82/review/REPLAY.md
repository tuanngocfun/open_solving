# Replay
Use a clean checkout of the pinned baseline 914d2112fdab9a8c60398037a4931aeabf639b46 (separate from this review branch tip). From the Wave82 directory, check source and review manifests separately. To re-create the input archive from the published original source files:
```sh
(cd source && sha256sum -c SHA256SUMS.txt && zip -q -X /tmp/w82-recreated.zip *)
(cd review && sha256sum -c SHA256SUMS.txt)
python3 -B -O source/external_preflight_w82.py --zip /tmp/w82-recreated.zip --repo CHECKOUT --run-neg-tests --dispatch-gate --out /tmp/w82-fresh-preflight.json
```
Recreated ZIP metadata/hash can differ from submitted archive; member bytes match manifest. The original hash is in VERDICT. Live source preflight.json was produced with both flags; local checkout labels normalized to CHECKOUT for portability. See each specialist/council report for independent replay commands. All arithmetic certificates refer to scoped finite/local models only.
