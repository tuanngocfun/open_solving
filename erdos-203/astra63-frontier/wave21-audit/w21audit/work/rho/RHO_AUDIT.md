# Independent W21T-04 audit (conditioned single-prime rho)

## Decision

PASS for the normalized geometry and 1D first-moment replacement, contingent only on the inherited probability-measure construction and the separately certified second-moment upper bounds. Not a complete independent regeneration of the DFT/pair M2. In particular the global 2.791021 number remains above 1; no proof of no-covering or solution of Erdős 203.

## Checks actually executed

- Matched SHA-256 of rho table, W18A08 result, W20A02 and W20A03 ledgers against W21T04 references.
- Portability-only changes to W18A08 replay script (two absolute paths redirected). Ran under python -O, OpenMP 2 threads. All 248,832 quotient classes replayed; 15/15 rho buckets exactly matched; minimum surviving base count 9,028; max rho 756/383 and C_eff=11770945995591419762/420616723037386655. Sweep 76.63s; end-to-end 81.35s. The quotient reps, CRT maps and roll-up partitions are built and checked by source. Independent W15A02 alpha replay yields C_eff 65500/2257 and validates the nontrivial pruning caps. Checked the eight hardcoded anchor gradient maps against modular exponentiation at every 20,736 base-grid point, 0 discrepancies.
- New independent Python code (no producer imports) regenerates exact generic first moment with directed ceilings and finite bad-row deductions with direct primality/order checks. The q29 witness audit independently matches 949 genuine rows, 289 direction pairs, 9 offset configurations; 0 normalized violations (any target / c=0); 149 wrong-global-denominator violations with arbitrary target and 44 with c=0.
- Exact Scarf output reconciliation for all 44 q values agrees within 0–1 ULP at S=10^24 (M2 upper bound is read from the supplied pair/DFT ledger, not independently reconstructed in this task). Heavy16 exact decrease 19048124930613324436465/S; mid28 decrease 29028997428920508401358/S; total =48077122359533832837823/S.

## Mathematical bridge, explicit scope

Write e_p=2^a 3^b u, A=min(a,4), B=min(b,2). The 2- and 3-adic primitive constraints define a coset in mod16 and mod9 over the base, respectively. For higher exponents, every base-grid point in this coset has exactly the same proportion of higher-digit lifts satisfying the full equation, 2^{-(a-4)_+}3^{-(b-2)_+}. Thus conditional mass on S_t is at most rho(A,B)/(2^a3^b). The odd prior coordinates have the inherited pointwise distortion caps; by reverse integration, the first moment is bounded above by sum of rho(A,B) * product(D_r)/e_p, where the product is for prior odd divisors, not current q. This is an averaged bound, not a pointwise alpha_q bound on every prior fiber.

The universal geometry depends on exhaustively checked 248,832 translation classes, not just the 9 witness classes in the direct q29 test. The exact 511 x 121 affine coset family covers every primitive pair of truncated directions and every offset. For a pair, choose the stronger equation separately in each coordinate (possibly from different members of the pair), relax to the resulting product coset, then use rho(max clipped exponents). To improve this with pair determinants in 2 and 3 one must recompute affine intersection cap (the producer does via separate D0*alpha(H)) and take min; cannot blindly multiply rho by a determinant factor for a more restricted projected coset.

Bad-order subtraction cancels artificial generic upper-bound row terms; it is not asserting a lower bound on actual p probabilities. It uses the identical D_r, wheel acceptance and rho coefficient. A subtle geometric-progression compression starts at exponent 3 and could mix v2=3 and v2>=4. Here safe because exact table rho(3,b)=rho(4,b) for all b, and both have same allowed branches. Any new direction-dependent table must explicitly recheck this or start the periodic summation at 4.

## Further safe tightening (finite genuine rows only)

For a known direction g,h, independent of target, use R(g,h)=min(rho(A,B), D0*alpha(g,h)), where alpha is the exact maximal fraction of a line surviving all *surjectively restricting* anchors. Non-surjective anchors may be omitted for this upper bound. The old first moment overstates a genuine physical row by at least the difference of its two **upper bounds** as a formal reduction of the generic majorant if the generic row is present in the same envelope. Subtract
    sum_{known genuine p} [rho(A,B)-R(g,h)]*product_{r<q,r|e_p} D_r/e_p
with downward rounding, keeping unknown tail and M2 unchanged. The Scarf bound is nondecreasing in the mean upper bound (clamped at mu*=M2/(2delta)), so this is safe. This correction is distinct from M2's affine pair corrections; no double-counting because they upper-bound different moments of the same X. q31 and q71 show modest positive gains; q29 mean improves but Scarf remains clamped. Full pilot log/JSON separate.

A stronger next step preserving one common anchor phase t is to aggregate weighted maxima over offsets of each actual direction on S_t, THEN maximize total charge over t (not maximize each bucket or pair independently). All tail rows still require a valid universal bound. This is computationally heavier and should be tested first at binding finite q; small finite-head improvements alone cannot close B0b.

### Completed 44-prime pilot

The full known-row correction now completed: 66,879 genuine rows, 41,287 improved direction-specific caps; revised exact charge sum numerator 778946033631793584729997 at 10^24. The previous reported exact subtotal was 796290442098975676946436, so the exact improvement is 17344408467182092216439 / 10^24. Replacing just those rows in W21T04's fixed-delta Model A yields 2773676525385819251420195 / 10^24 = 2.773676525386... conditional on the inherited M2 and all other budget components. This is not a Model B merge. It is not a theorem below 1. The computation uses Fraction for every decision; float is only used for diagnostic printing.
