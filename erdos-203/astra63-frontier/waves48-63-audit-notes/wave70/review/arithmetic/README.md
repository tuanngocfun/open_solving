# General-m census independent review

Scope: p<=5,000,000; original expression m*2^k*3^ell+1. Two pinned upstream file hashes match. Fresh Wave70 original wrapper under optimized Python passes. A genuinely different C++ calculation of joint order (successive division of p-1 common-order candidate), boolean sieve and trial factoring reproduces the canonical output byte-for-byte across all 348,511 primes >3, including 45,095 with odd joint order. All 142 projected-tilt witnesses and four odd-order counterexamples check. q=17 G1 b=13 and q=19 G2 b=18 are the only missing projected tilts below 5M. Six exact pure-q^2 exclusions and origin-fiber identity retained. These are finite local diagnostics, not a global arithmetic obstruction or covering realization. The W69 model mismatch is corrected; overall PR still HOLD on remaining proof scope.

Build `independent_joint_census.cpp` using C++17 and run; compare its stdout to `pinned_scan.log` and `independent_joint_census.log`.
