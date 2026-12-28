# Independent Wave66 S18/S20 audit — HOLD for Issue #3

## Results independently reproduced

* **S20:** Wave66's 100 IDs are exactly the next pinned W64 remaining-queue slice [100,200), after the W65 batch, disjoint from all prior closed/GE100/in95 classes. Stage A/C0/W64/W65/W66/GE100/in95/remaining SB are respectively 304490/22092/200/100/100/181/194/5976, totaling 333333; 326982 closed and 6351 remaining. This is a ledger/set partition, not by itself a reproof of all older stages. The original W66 producer (byte-identical to W64) was compiled and replayed over all 100 IDs. All 900 non-timing mathematical fields match; only elapsed times differ. Worst bound 10252499/11019600, L=11019600.
* **S18:** The pinned W58 Stage B target set (6227 IDs) partitions exactly into W59 capff (2864), pre-W63 Stage B closed (2675), and W62 remaining (688). W63 cumulative (3363) is exactly the union of the latter two; common old rows match all mathematical fields. W63 in95 187 exactly matches original in95 set. All partitions are disjoint and in the stated interval. The reported 329601 "StageA" figure is the 326737 Stage A/C0 complement plus 2864 capff, not a Stage A-only count. Thus the 875 missing-shard IDs are reconstructed exactly, from 688+187. Reconstructed TSV is generated physically from prior cumulative ledgers by verify_partitions.py; its SHA is recorded, not a fabricated copy of the missing eleven original sharded files.
* **S18 regenerated sample:** producer unit tests 590/590 pass. Fresh deterministic rerun of first 10 pinned in95 IDs and first 10 W62 residual IDs yields all 180 non-timing mathematical fields identical to both W63 cumulative ledgers and the submitted W66 samples. Remaining 855 rows were not fully regenerated in this audit.
* New independent C++ checker uses a separate linear prime sieve with **joint** multiplicative-order reduction, not separate individual orders and lcm. It reproduces every finite census entry: S18 877656 nonzero entries, S20 914181, both zero mismatches, all p <= 22M. It verifies exact rational qS, qR, qTot, nz and tcap for all 875 reconstructed S18 rows and 100 Wave66 S20 rows **conditional on complete stored G**. It independently computes the entire full integer gcd (not just divisibility) of two powers for two S18 rows (L=10337580 and 10594260), and all five S20 extremals (11015280, 11017188, 11017680, 11019600, 11020284), matching stored G exactly. This closes the W66 sample-only gap for S20 by combining independent bounds with a full actual producer replay.
* Exact-order residual method: remove all known prime factors from stored G, traverse all divisors e of L in ascending order and isolate residual support via gcd of modular powers. Since residual p>22M>L, p does not divide L and LTE prevents extra p-adic multiplicity when passing from e to L. Strip full powers of each support prime, so their product is bounded by the stored group product. The number of distinct residual primes is conservatively capped using smallest possible positive progression representatives p>22M satisfying e|p-1, p odd. This uses no factorization assumption for unknown factors.

## Confirmed regression / semantic defect

The shipped W66 Python S20 verifier calls the full GMP gcd but checks only full_gcd % G_int == 0. It does not verify equality, independently reconstruct qS/qR/nz/tcap, or establish completeness of the self-supplied input slice. Mutation of row L=11015280 to G=1, bits=1 and all bounds/caps=0 was **accepted** including the supposedly exact spot check (true gcd 225 bits, "claimed" 1 bit). Our independent checker rejected it (missing known prime). See logs and mutation generator. This is a certificate-gate defect, not an actual covering counterexample; the supplied genuine S20 ledger itself passes independent tests and actual replay. Avoid treating the shipped checker as a release gate.

Both S18 and S20 producers also accepted a nonexistent input list, printed COMPLETE with N=0, output a header only and exited zero. They need strict input list, CLI bounds and output row-count checks before use as Release gates; see producer_missing_input.log.

Issue #3 remains HOLD, because all earlier claims and 855 unregenerated S18 records need full semantic GCD replay or a narrowed evidence scope; eleven original raw shards are still missing. Reconstructing the content union from archived cumulative rows proves identity, not restored historical per-shard provenance.

## Reproduction from extracted W64/W65/W66 archives

Run in an output/work directory; W64, W65, W66 paths are extracted archive roots. All executables are temporary and not shipped. Prior archive hash must be checked against its published pin; the S18 remaining queue pin is checked directly by the partition script. The census files are additionally rebuilt rather than trusted.

    python3 -B -O verify_partitions.py "$W64" "$W65" "$W66" .
    g++ -O3 -std=c++17 -Wall -Wextra independent_interval.cpp -lgmpxx -lgmp -o independent_interval
    S18CNT="$W64/wave_64/w64_s3/replay_inputs/s18_cnt_e.txt"
    S20CNT="$W64/wave_64/w64_s5/s20_cnt_e.txt"
    S20DIR="$W66/04_dir2_s20_100_200"
    ./independent_interval "$S18CNT" "$S20CNT" s18_union_875.tsv 875 10337580 10594260
    ./independent_interval "$S18CNT" "$S20CNT" "$S20DIR/s20_sb_w66_batch2_100_200.tsv" 100 11015280 11017680 11020284 11019600 11017188
    g++ -O3 -std=c++17 "$W66/02_issue3_replay_and_s18/stage_b_s18_regen.cpp" -lgmpxx -lgmp -pthread -o s18
    ./s18 --unit-test
    { head -10 "$W64/wave_64/w64_s3/replay_inputs/s18_in95_100.txt"; head -10 "$W64/wave_62/w62_s4_dir2_s18/s18_sb_remaining_w62.txt"; } > s18_sample_input.txt
    ./s18 s18_sample_input.txt s18_replay.tsv 0 20 "$S18CNT"
    g++ -O3 -std=c++17 "$S20DIR/stage_b_s20_fixed.cpp" -lgmpxx -lgmp -pthread -o s20
    ./s20 "$W64/wave_64/w64_s5/s20_sb_remaining_w64.txt" s20_replay.tsv 100 100 "$S20CNT"
    python3 -B -O compare_interval_replays.py "$W66" s18_replay.tsv s20_replay.tsv
    python3 -B -O mutate_s20.py "$S20DIR/s20_sb_w66_batch2_100_200.tsv" mutant_s20.tsv
    ./independent_interval "$S18CNT" "$S20CNT" mutant_s20.tsv 100  # must reject

For the shipped mutant acceptance, invoke its CLI with mutant_s20.tsv as --batch-tsv and the unchanged W64/W65 prior files and W66 input-slice. This does not modify supplied artifacts; logs demonstrate the actual test.
