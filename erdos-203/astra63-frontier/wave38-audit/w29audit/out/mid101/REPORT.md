# Independent 101–199 Model B correction audit

All 21 prime rows from W27B01/02/03 match the strict positive-envelope identities in `verify_mid101.py`. The exact sum is 261083749135717188761086 / 10^24. Every row chose the full-diagonal replacement `tail_rem + off_mb_hi`, not an old W24 minimum or DP1 candidate. Both retry rows 157/167 select the true W27B02 source.

Source-level: the producers use `w21.compute_pos_gcd_modelb_lo` C1/C2 by row support, then debit the full `compute_cross_c1c2_hi_S` overlap. `off_mb_hi` is computed independently of DP1 with one pooled prior cap for the union of support {5,7}; sieve and exact prior-order intersection envelopes remain inherited assumptions. The initial W22C DFT upper bound builds `(1-D)+D*F5(1)*F7(1)` directly; this function does not use the defective h57 bad-row gcd correction.

A fresh q101 archived producer replay regenerated the finite census (32373 generated, 21997 wheel admitted, 18353 bad, split C1=7030/C2=11323, 3644 genuine). It was stopped deliberately before the costly DFT correction and SxS pass. This is not a full producer rerun or unconditional proof.

Reproduce the source-output arithmetic from project root: `python3 -B -O w29audit/out/mid101/verify_mid101.py`.
