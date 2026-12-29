# Wave 82 T04 independent capacity/cofactor review

**Scoped PASS for arithmetic and enumeration; global HOLD.** The inherited maximal cofactor-power multiplicity law, finite exact capacity table, pure depth >=2 G1/G2 model, and low caps for 2,42,47 are assumptions of these bounds. This review is not a global covering obstruction.

Fresh independent full-power integer GCD evaluation, stripping every proper divisor's GCD support, and trial-prime progression-product capacity checked every q=13 row k=59..186 (128/128 matched). In particular all orders 123..130 have primitive GCD equal to 1, hence exactly zero genuine capacity. The upper capacities elsewhere need not be realizable.

For cutoff C and forbidden tail set Z, take f=min {k>=C:k not in Z}. Every selected tail slot contributes at most 1/f. If a selected low prime power d=p^a occurs with multiplicity n in low slots, the inherited global maximal p-power law forces at least max(0,p-n) tail multiples of d. For one slot divisible by d, its mass loss relative to 1/f is at least h(d)=1/f-1/min{k>=f:k divisible by d,k not in Z}. For a selected set J of distinct-prime powers, the actual loss of a slot satisfying any subset I of J is at least h(product(I)). Exact tests h(product(I))>=sum(h(d),d in I) for all subsets I prevent double-debit. Taking the maximum such safe total penalty gives a valid upper bound, not an exact optimizer except where an independent feasible witness exists. Taking the maximum offset across every low configuration gives the displayed necessity inequalities.

Independent code uses Gray-code enumeration, incremental scaled integer raw masses, exact modular slot masks, and independent all-proper-divisor capacity proofs. Its outputs are:

| model | audited low choices | K necessary | exact positive deficit at K-1 |
|---|---:|---:|---|
| abstract width64 |8192|1412|16741/16789500|
| exclude four zero-capacity witness orders |8192|1424|4037393/783699840|
| exclude all eight zero-capacity orders 123..130 |8192|1503|439289/89693604|
| width128 single-atom penalty |262144|2135|151474633/41029688700|
| **new** width128 safe multi-atom penalty |262144|2136|38921423/13676562900|

The new width128 bound has maximal discounted offset 7932978877/13676562900, with the same maximizing low set as the single-atom calculation. The older width1024 unfiltered mass bound 12096 is numerically stronger under its larger capacity window. These calculations strengthen the narrower relaxation and do not advance the global B1–B5 arithmetic bridge.

The original T04 Step A/B gate tests monotonic strengthening rather than pinning the exact stated K values and deficits. Independently verified values above remove this ambiguity for the delivered artifact; pinning exact report fields in subsequent gate versions is advisable.

Reproduction from this folder:
```sh
python -B -O independent_m6.py /path/to/pinned/open_solving > independent_m6.json
```

No external writes, private queues, or actual-prime realizability claim.
