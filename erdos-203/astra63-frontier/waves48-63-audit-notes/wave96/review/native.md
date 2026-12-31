# W96 Native GCD audit (existing Batch 1A only)

**Arithmetic method sound; scoped PASS, not permission to start new IDs.** Source implements full exact arithmetic `G = gcd(2^L - 1, 3^L - 1)` and a congruent modular route `gcd(A, (3^L - 1) mod A)` for `A = 2^L - 1`. Their equality follows from the Euclidean identity. For `L = 1`, the special-case `G = 1` is correct. For positive periods beyond 10,000 the pure Python fallback is refused; max native period is 25,000,000. W96 real verifier checks native equality before factor/order or bound accounting, rather than trusting internally consistent supplied hashes as in W95. This does **not** certify any additional period, and the conditional theorem still needs its own factor-completeness and geometric checks.

Re-executed with independently calculated Python `math.gcd((1<<L)-1,3**L-1)`, comparing both full and folded routes on all periods 1 through 512 for each stock backend (gmpy2 2.3.2/GMP 6.3.0; ctypes libgmp; pure Python): **1536 dual-route pairs / 1536 PASS**. Six malformed period-domain inputs rejected; 3 large native-disabled periods returned HOLD; 25,000,001 returned HOLD. See `native_small.py` and `native_small.log`.

Pinned W92 fold.tsv and batch.tsv SHA-256 both `631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9`. Independent C++ exact full GCD plus generic modular arithmetic and a separate explicit Mersenne-fold implementation both completed **8/8 PASS** (exit 0, GMP 6.3.0) on these untouched eight entries. They compare exact GMP integers with the ledger; no hash-only comparison. Exact bit lengths of all eight: 1355, 1326, 1065, 948, 1193, 1172, 1268, 1180 (ascending period order). The two W95 disputed periods L=10701600 and L=10920000 have 1193-bit and 1180-bit GCDs; hence the old erroneous values 1 and 7 are mathematically inconsistent. See `native_oracle.log` and `native_fold_oracle.log`.

Non-blocking engineering issues: ctypes `mpz_get_str(NULL,...)` allocates a GMP buffer; only the mpz objects are cleared in the current implementation. Avoid the result-buffer leak by allocating a correctly sized caller-owned buffer. The unbounded in-process cache returns a mutable result dictionary; prefer immutable cached results or copies and bounded lifecycle. These points do not negate the tested one-shot CLI arithmetic. Full/folded routes use shared GMP arithmetic, so distinguish independent formula/implementation checks from independent arithmetic libraries.

Replay (run in the review directory):
```sh
python -BO native_small.py "$W96_SOURCE"
g++ -std=c++17 -O2 -Wall -Wextra native_oracle.cpp -lgmpxx -lgmp -o /tmp/w96-native-oracle
/tmp/w96-native-oracle "$W92_REVIEW/fold.tsv"
g++ -std=c++17 -O2 -Wall -Wextra native_fold_oracle.cpp -lgmpxx -lgmp -o /tmp/w96-native-fold
/tmp/w96-native-fold "$W92_REVIEW/fold.tsv"
```
No merge or issue closure recommended on this evidence alone.
