# Issue #3: finite provenance remains incomplete

Fresh independent run during this audit: 250/250 full-power GMP D1 rows, 186 EQ1 and 64 GT1, 348,511 primes 5..5M, 2,723 product segments; 145.49 seconds as reported by the executing reviewer. Independent exact divisor arithmetic matched 76 distinct residual primes and 4,590 divisors; worst bound 796123552721/10^12 at L=2433600. Existing inherited known/savings inputs are pinned, not independently derived.

Fresh upstream scope checks: 7/7 primality pins, 5/5 D1 pins, 250 supplied rows, 187/187 public S18 targets, 1683/1683 deterministic fields. The stricter Wave72 public S18 gate confirms distinct membership, G bit lengths, exact charge arithmetic and closure. No new periods are claimed and no new producer run for S18 is claimed. Of the historical 875 rows, 187 public and 10 prior delta replays are accounted for; 678 original delta rows remain outside independently completed provenance, along with S17/S19 obligations. Keep #3 OPEN.

Reproduction (from repository root):

```sh
b=erdos-203/astra63-frontier/waves48-63-audit-notes
python3 -B -O "$b/wave71/source/03_d1_locked_250_gmp/run_w71_d1_locked.py" --checker "$b/wave70/review/d1/independent_d1_full.py" --corrected "$b/wave67/review/derived-finite/d1_strict_corrected_w66_250.tsv" --old "$b/wave66/source/03_dir1_2m_2p5m_14col/gl_2M_2p5M_w66_250_14col.tsv" --raw "$b/wave66/source/03_dir1_2m_2p5m_14col/gl_2M_2p5M_w66_250_raw.tsv" --known "$b/wave66/source/03_dir1_2m_2p5m_14col/chunk_2m_w66_250_in.tsv" --workers 2 --p-cutoff 5000000
python3 -B -O "$b/wave72/review/check_s18_scope.py" --repo-dir .
python3 -B -O "$b/wave72/review/d1/independent_arithmetic.py" "$b/wave67/review/derived-finite/d1_strict_corrected_w66_250.tsv"
```

All three exited 0. Worst public S18 exact qTot=527041/527373 at L=10547460. Direct GMP runner returned PASS W71_D1_LOCKED_250_OF_250_FULL_GMP_VERIFIED.
