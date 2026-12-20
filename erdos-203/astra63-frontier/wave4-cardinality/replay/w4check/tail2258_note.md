# Wave-4 noncube 2,258: transport of a numerical tail cap

The producer's exploratory `run_w4_6_nc125_econ.py` prices finite rows under the full inherited odd-coordinate measure, omits its zero-mass scheduled rows, but for synthetic tail rows reads the slot-0 coefficients of the flexible occupancy table. Slot 0 is derived using a different law; there is no general transfer principle. A **numerical domination** is sufficient here and must be checked explicitly.

For each type (group, gcd(e,144)), define

`T = min((9/10) * exact_tail(full_odd, cutoff=40000), exact_tail(full_odd, cutoff=125000))`.

The independently complete 125k all-groups exception census has enumerated all shapes strictly exceeding T, including orders with no rows, and listed every genuine prime therein. Thus under the full odd law, omitted prime rows have coefficient at most T. If T is no larger than the shipped slot-0 coefficient for each type, the shipped cap can legitimately be used as a numerical overbound despite its origin in a different proof. Reweighting base slices does not change this comparison: each projected form is multiplied by the same nonnegative maximal base-fiber mass. Exact outward rounding and sorted prefixes preserve the comparison. The directed split objective is separately monotone in the clipped A,B prefixes and the nonnegative C prefix.

The all-22 type comparison passes, with 17 strict comparisons and 5 equalities; see `tail2258_type_compare.log`. It does not depend on checking a finite sample of actual primes. An additional 40,001–600,000 shape scan checks the same domination after explicitly excluding all flagged 125k shapes; on larger e the inherited seventh-power guards for T apply and hence so does the weaker slot-0 cap. This resolves the concern that the exploratory 2,258 replay mixed two law families. It is more transparent to use T directly in any replacement certificate.
