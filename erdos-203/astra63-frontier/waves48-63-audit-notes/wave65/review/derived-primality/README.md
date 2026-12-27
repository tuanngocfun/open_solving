# Independent primality supplement (partial)

The Wave 65 H3 checker invokes SymPy `isprime`, whose result for integers greater than or equal to 2^64 is a strong probable-prime test, not an unconditional certificate. This does not imply any number in the H3 result is composite. The supplementary search and checker establish primality of 17 of the 18 distinct reported maximum bad primes above that threshold. These maxima are not the entire candidate-prime ledger. One value remains unproved by this bounded search, so this does **not** close the H3 primality-certification gap.

- `prove_max_primes.py` uses SymPy as an untrusted factoring/search aid (factorint limit 20,000, plus three auxiliary composite decompositions found with GNU factor).
- `verify_max_primes.py` is independent, Python standard-library only. It recursively verifies Pocklington's criterion with a fully factored divisor F of n−1 satisfying F²>n, and deterministic 64-bit Miller–Rabin bases for leaves.
- JSON preserves the successful certificates and explicit unresolved target list. Partial factors not used in a proof are irrelevant.
- To replay, pass the archived 48-row summary TSV and `max_primes.json` as the two arguments to the independent checker, using `python3 -B -O`.
- The reported count is limited to 17/18 distinct **maxima** over 2^64, not 17/18 of all primes and not a proof of any global Erdős claim.

The independent checker additionally passes seven unit tests under `-B -O`, including malformed/out-of-range witnesses, missing recursive prime proofs, duplicate factors, insufficient factor mass, a large integer mislabeled as a 64-bit proof, and known small composite checks.
