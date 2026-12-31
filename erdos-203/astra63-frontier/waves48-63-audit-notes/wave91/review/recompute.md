# Standalone prior22 GCD check

With Python 3 and gmpy2 installed, run `python -BO recompute.py`. Keep
`cohort.json`, `mods.tsv` and `realgcd.tsv` beside the script. No project
imports, source archive, network or pre-existing cache is required.

The checker pins the cohort file (SHA-256 after CRLF normalization), reads
prior22, and rejects malformed, duplicate, extra or missing rows in either
table. Each row consists of a decimal period, one tab and the positive
lowercase hexadecimal GCD without padding. Ordering is immaterial.

Three workers evaluate gcd(2^L − 1, 3^L − 1) using the complete integers,
not a cached residue. A successful exit requires both tables to match these
fresh values at every L. This is an independent implementation, not an
independent arithmetic library: the modular checker also uses GMP. This
does not validate cohort provenance, residual bounds or exclusions.
