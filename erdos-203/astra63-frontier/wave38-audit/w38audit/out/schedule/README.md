# Wave35 per-prime variable-schedule exact replay
**CONDITIONAL PASS, independently regenerated**, not a claim of unconditional covering obstruction. The supplied Wave34/35 archive only checks supplied constants; it does not give the per-prime generator. Using Wave33's pinned old static positive moment envelopes, fixed wheel prefix101 and uniform Model B transfer, this work independently rediscovers the exact W35 direct sum.

For p>1 and D=1/(1-d), put z=1/(p-1). The unfiltered local factor is $F(p,D)=1+3Dz+2Dz^2$. For integer k>=max(3,ceil(3D)), the binomial terms beyond quadratic are positive and

```math
(1+z)^k-F(p,D)\ge(k-3D)z+\left(\frac{k(k-1)}{2}-2D\right)z^2\ge0.
```

Hence beyond X=50M the previously proved/inherited uniform Rosser–Schoenfeld multiplier is raised to k, not 4. The analytic remainder uses falling factorials:

```math
I_k(m)=\sum_{j=0}^k\frac{k!}{(k-j)!m^j},
```

m=17, with log(50M)>17 by 11^17<50M*4^17 and e<11/4. Set d_suf=37/100; D=100/63 and k=5. Thus $R_{\mathrm{RS}}=(579/577)^5$. The same fixed wheel and positive model transfer apply because the changed primes are all >=211, beyond prefix101 and units modulo385.

For each genuine stage q>=211 use exactly the Wave33 positive absolute increment, not an Euler-product ratio. With G_q^old and G_q^new each predecessor product and c_eff w fixed, increment upper is $\left\lceil c_{\mathrm{eff}}w\frac{G_q^{\mathrm{new}}(\mathrm{high})-G_q^{\mathrm{old}}(\mathrm{low})}{(q-1)^2}\right\rceil$, added to pinned old nonnegative pair-envelope moment. Use the selected charge coefficient to reprice local stage. Applies only to the static positive envelope interpretation already verified conditionally in Wave33, not a moment upper bound that depends on the original distortion law.

Three-band exact coordinate search (delta grid 1/200; nine suffix trials) found d=(11/50,57/200,33/100), suffix d=.37, total **2103159893500710589466726/S**. It does not reproduce the reported improved W35 value.

Then independent numerical coordinate discovery over all 1726 prime stages, with grid {30/200,...,99/200} and exact verification, found selected d in [39/200,7/20]. The backward/forward coordinate sweeps use a fixed-suffix affine continuation for discovery only. No floats enter exact certificate verification. All stage inputs and all 1726 d values are in perprime_ledger.json. Direct 50M replay gives:

- old finite: 980757559243053220517312/S
- repriced finite: 754572195533320446713981/S
- positive raw moment increment: 98370284092903781385354/S
- suffix product at 15187: 589226979911197747199686623/S
- finite suffix raw: 6112578988114595885174/S
- remaining analytic tail: 301185960243866367184/S
- all suffix charge: 96624382224309120468643/S
- **global: 2100755294792011574053623/S, EXACT MATCH Wave35 direct**
- schedule debit relative to W33's independently replayed 2114178560256033532000756/S is 13423265464021957947133/S.

Normalized search uses an upward-rounded suffix coefficient and produces 2100755294792024867066646/S; its gap over direct is 13293013023 units, 164 units larger than reported normalized discrepancy 13293012859 (rounding conventions), not a change in the direct certificate.

No global schedule optimality claim. No q57 LP deduction is automatically imported. This verified schedule still uses inherited static envelopes, W19A08 wheel, transfer, and the RS bound; it cannot itself settle Erdős #203.

## Replay
Run from this directory, Python stdlib only:
```sh
sha256sum -c SHA256SUMS.txt
python3 -B -O verify.py
```
The verifier uses a separate full-array 50M sieve, enumerates q<500 local charge coefficients, rebuilds row arithmetic and all 1726 active prime stages, and recomputes suffix exactly. To redo discovery (optional):
```sh
python3 -B -O schedule.py
python3 -B -O perprime.py
```
Inputs directory is pinned exact Wave33 source data. Wave33 audited the old stage selection and transfer, not the end-to-end inherited producers. The results here are conditional schedule arithmetic, and no external push or submission.
