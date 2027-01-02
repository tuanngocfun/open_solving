# Independent extension council

**Vote: RELEASE exact finite joint-order cap 1350; HOLD unrestricted result.** Independent implementation checks every exact GCD up to each cap by division, all distinct primes by trial division, and every joint order via modular exponentiation and factor-removal minimality. It then peels CRT-primary classes independently using smallest available prime instead of largest group, with exact rational conditional union bound. Residual period is LCM of all residual orders and quotient modulus 60.

Peel justification: holding the non-primary exponent coordinates fixed, a prime with joint order e has conditional hit mass at most 1/q^{v_q(e)} on the q-primary component of the exponent grid. If the sum for all primes depending on q is <1, there exists a q-primary coordinate avoiding every such prime, uniformly for each choice of the other coordinates; unaffected primes do not depend on q. Thus a hole in the residual pool extends to a hole in the original pool by reversing peel steps.

For quotient modulus 60, a leaf of joint order e has projection color d=gcd(e,60), and conditional lift coverage ≤d/e for one of its d quotient fibres; the rest are zero. Code computes discrete logarithms in the cyclic subgroup of order e then labels fibres via (a*i+b*j) mod d, rather than the producer's powered product partitions. Maximum residual coverage is bounded by exact centers 5,7,11,13,31 union plus the sum of leaf maxima of overlap on the complement, weighted d/e. Equivalent partition masks may be grouped. All integer numerators use unsigned 128-bit; denominators verified below.

No branch pruning is used. The 5 exact center choices include empty options. Simultaneous translation of the 60×60 torus preserves bound (permutes every prime's quotient fibres and leaves intersections unchanged). If the p5 center is nonempty, shift first exponent by a suitable integer (2 has order 4 mod 5) to map its color to zero, leaving the other center choices unrestricted. Thus 2×7×11×13×31=62,062 representative states exhaust all possible maxima, including empty p5. All leaves are evaluated on every state, with grouping only of identical partitions.

| cap | exact primes | residual | peel steps | states | upper bound | decimal | verdict |
|---:|---:|---:|---:|---:|---|---:|---|
| 1300 | 302 | 106 | 71 | 62062 | 8569404385387/8657288640000 | 0.989848524374 | strict |
| 1325 | 308 | 106 | 72 | 62062 | 8569404385387/8657288640000 | 0.989848524374 | strict |
| 1330 | 309 | 106 | 72 | 62062 | 8569404385387/8657288640000 | 0.989848524374 | strict |
| 1335 | 310 | 107 | 72 | 62062 | 94300335125657/95230175040000 | 0.990235868894 | strict |
| 1340 | 310 | 107 | 72 | 62062 | 94300335125657/95230175040000 | 0.990235868894 | strict |
| 1350 | 312 | 108 | 72 | 62062 | 94349934175157/95230175040000 | 0.990756702227 | strict |
| 1360 | 315 | 125 | 72 | 62062 | 5003556820792207/4856738927040000 | 1.030229727387 | non-strict |
| 1365 | 315 | 125 | 72 | 62062 | 5003556820792207/4856738927040000 | 1.030229727387 | non-strict |
| 1370 | 316 | 125 | 72 | 62062 | 5003556820792207/4856738927040000 | 1.030229727387 | non-strict |
| 1375 | 318 | 127 | 72 | 62062 | 35055512921725609/33997172489280000 | 1.031130248634 | non-strict |
| 1400 | 320 | 127 | 73 | 62062 | 35055512921725609/33997172489280000 | 1.031130248634 | non-strict |

The cap1350 result proves exclusion for the complete all-prime finite joint-order family through 1350, not just a prime cutoff. Non-strict caps are inconclusive about actual covers. Crossing is not claimed maximal (interval 1351–1359 not scanned). This does not establish degree-unbounded Erdős #203, nor change canonical period count.

Reproduce from this directory (candidate ledger is in sibling folder):

```sh
g++ -O3 -march=native -Wall -Wextra -Werror order_extension_scan.cpp -o /tmp/order_extension_scan
python3 -BO order_extension_check.py ../order_extension/exact_joint_order_5000.json 1350 /tmp/order1350.txt
/tmp/order_extension_scan </tmp/order1350.txt
```
