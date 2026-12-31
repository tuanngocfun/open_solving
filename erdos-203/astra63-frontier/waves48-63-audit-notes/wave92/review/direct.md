# Batch 1A: direct integer replay

Run from wave92/review with gmpy2 installed:

    python -BO direct.py ../../wave91/review/cohort.json

The script checks 61 distinct bounded integer periods disjoint from prior22, sorts by largest prime factor then period using trial division, and compares the first eight to the playbook's ordered list. This checks the canaries, not the historical authenticity of all 61 entries.

For each canary it forms both full powers before the GMP GCD. The eight freshly computed values matched fold.tsv byte for byte (ascending decimal L, tab, lowercase hexadecimal G, LF). In ascending L order the G bit lengths were 1355, 1326, 1065, 948, 1193, 1172, 1268, 1180. All 18 negative controls failed as required: a replacement canary, duplicate cohort ID, and separate L+1 and G+1 mutations for each row.

The comparison requires both ledgers; a missing file is fatal. Shared GMP arithmetic means this is an independent implementation, not an independent arithmetic library. No exclusion or next-batch approval follows.
