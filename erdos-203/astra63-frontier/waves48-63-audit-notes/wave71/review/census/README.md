# Independent Wave 71 general-m extended census

Reused the immutable prior public Wave 69 source `scan_all_joint_orders.cpp` from PR head f1303f07fcd3b967989dbe1926183c5eedd9d985; extended the cutoff to 50,000,000 and instrumented the exact same sieve and modular order loops to record threshold snapshots, first projected witness, min joint order (all primes), min odd joint order. No arithmetic or slope model was changed. Source: `scan_50m.cpp`; actual complete stdout `scan_50m.log`; elapsed time `scan_50m.time`. Compile and execute with:

```sh
g++ -O3 -std=c++17 -Wall -Wextra scan_50m.cpp -o /tmp/scan_w71_50m
{ time /tmp/scan_w71_50m > scan_50m.log; } 2> scan_50m.time
```

Exit 0 (24.149s) and no differences in all five claimed counts for p>3 / odd e_p: 348511/45095 (5M), 664577/86113 (10M), 1270605/164473 (20M), 1857857/240461 (30M), 3001132/388513 (50M). No missing projected tilts at 10,20,30,50M. q=17 G1 b=13 first/min 6386323:e6386322. q=19 G2 b=18 first 5544239:e2772119, minimum e through 50M 12259561:e1532445. Global min_e and min_e_odd for each of six q unchanged from 5M.

Every bucket reports min joint order : prime attaining that minimum : joint order at first prime : first prime. Unseen bucket sentinel 2147483647:-1:2147483647:-1. This is a finite, projected tilt census, not simultaneous intercept/cofactor/CRT realization. Report terminology "p = m*2^k*3^ell+1" should be "p divides m*2^k*3^ell+1." No claims of global arithmetic compatibility or proof of Erdős #203.
