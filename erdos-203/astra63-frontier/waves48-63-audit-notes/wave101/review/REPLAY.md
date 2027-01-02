# Reproduce Wave 101 independent evidence
From this review directory:
```sh
python3 -BO prime_and_integrity.py ../input
python3 -BO cohort/verify_cohort.py cohort/pinned_join.json ../input/ge100_join_reference.json ../input/w101_ge100_open397_certificates.json
python3 -BO gcd_replay.py ../input/w101_ge100_open397_certificates.json
python3 -BO council_arith.py ../input/w101_ge100_open397_certificates.json
python3 -BO fan_independent/replay.py ../input/w101_ge100_open397_certificates.json
python3 -B ../input/test_w101_master_regression.py
python3 -BO ../input/test_w101_master_regression.py
python3 -B ../input/w101_ge100_verifier.py --all
```
GCD replay needs g++ C++17 + GMP, approximately a few minutes. The archived partial shards plus completion shards are checked for exact input products and union, not summed blindly. Certificate files are not changed by GCD replay. The fan replay writes its local evidence and executable. The hashes cover the archived snapshot; regenerated run times differ. No ZIP or compiled binaries committed.
