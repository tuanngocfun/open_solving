# Two smooth-order necessary conditions for index at most two

These concern finite pure or standard polynomial-coset hybrid covers using **only prime indices at most 2**. An extra row has index 2 and even joint order $e=e_p$; $P^+(e)$ is its largest prime divisor.

1. **Noncube:** such a cover must use 73 or 97, or an extra row with $P^+(e)\ge7$.
2. **Cube:** such a cover must use an extra row with $P^+(e)\ge19$.

There is no cap on order magnitudes or the number of rows. These results are separate from the [finite pair diagnostics](README.md) and the 40-row condition. They do not resolve Erdős #203.

## Noncube: replace the entire stage 5

Allow all extra rows whose largest order factor is 5. On a fixed base fibre, consider the five heavy rows $11,31,41,61,241$, of depth 1 and with distinct directions modulo 5. If $n>0$ are active, their union is at most $(1+4n)/25$ on the uniform reference: each line after the first meets it. If the origin is excluded, saturation gives the sum bound $n/6$. Since $n\le5$, either gives BBMST charge at most $(n-1)_+/5$ at threshold $1/5$.

The earlier 2,3 conditions of these five rows are retained exactly modulo 24. Normalize the targets of 5 and 7 for counting only; every pair of targets occurs, so this translates every anchor configuration into the normalized one. This translation of the base does not alter the deletion at the current coordinate 5. Outside the two anchors the exact maximum of the sum of the five mask sizes minus their union size is 134 points; hence the heavy charge is at most $134/(5\cdot24^2)=67/1440$.

For every other stage-5 row use $(\alpha+\beta-\delta)_+\le(\alpha-\delta)_++\beta$, adding at most $5/4$ times its nominal mass. For $e\le50000$, let $s=5^{v_5(e)}$ and $z=\gcd(24,e/s)$. The base condition has image of order $z$ modulo 24 and uniform lifts above each image point. The largest count $w$ of surviving image points outside 5, 7 and 13 gives row mass at most $wz/(24^2e)$. The omitted orders are charged by geometric sums of the order shapes in each branch, dropping all primality filters. The old odd index-two branch has no stage-5 row ($5^j$ is never 11 mod 12). The resulting cap for **the whole stage 5** is $26531630039/298598400000$.

On higher stages keep the same schedule and reference caps. The stage-5 kernel itself can change, but its pointwise cap $\lambda_5=5/4$, preservation of earlier marginals, and the $1/4$ cap for the 71 trigger still hold. No added row contributes to a higher-stage charge.

From the [pinned old noncube bound](../odd-index-two/README.md), restore at most $413004519942619/12093235200000000$ in previous stage-5 deductions, remove the original stage-5 upper term $1381971486672195/10^{16}$, and insert the new stage upper. The restoration is uniform: take the exact stage-5 $U,H$ and bound the $J,V$ factors using $2y\le x\le11080$. It also covers old downward rounding. Thus replacement works for each offset configuration before maximizing, without retaining any stage-5 saving twice. The new total is $4633414898695690195567/4723920000000000000000<1$.

We may also allow every extra row of 2,3-smooth order apart from 73 and 97. Charge these base-only rows outside the same already charged anchors, using the $3/4$ or $15/16$ transversality factor at 2 from [the even-index-two note](../even-index-two/README.md). An exact census through 4,000,000 plus a geometric remainder gives added cost at most $9210578477/557256278016$. The combined upper is

```math
84806890917763878598331/85030560000000000000000<1.
```

## Cube: sum the full 17-smooth extra family

Use the strengthened cube budget from [the 40-row calculation](../even-index-two/README.md). Here do **not** change the old kernel: charge additional rows directly under the same final measure, outside the same anchor union. Allow all extra orders $e=2^a3^b\prod_{q\in Q}q^{v_q}$ with $a\ge2,b\ge1$ and $`Q=\{5,7,11,13,17\}`$. There is at most one prime per order **among the extra rows**.

Through 4,000,000 the exact census has 4,131 order shapes, of which 717 give the required prime $p=2e+1$. Use the full marginal multiplier at each present odd coordinate, the $3/4$ factor at coordinate 3 and the chosen 2-anchor factor. The nominal total beyond the cutoff is at most

```math
\frac14\prod_{q\in Q}\frac{q}{q-1}-\sum_{\text{all 4,131 shapes }e}\frac1e.
```

Multiply that remainder by $3/4$ and all possible odd inflation factors, omitting the 2-anchor saving. The upper for total extra mass is $12807645791224731597550978316198255413/138339353880592204344832186181222400000$, less than the conservatively retained cube budget of 0.0929. This excludes even the whole 17-smooth extra family; the finite cutoff only bounds its summed marginal, not the theorem's scope.

## Replay

~~~sh
python3 -B -S verify_stage5.py
python3 -B -S check_family.py
~~~

The first script optionally accepts the path to the ban-three log from the [old replay](../odd-index-two/README.md) to verify its hash and its stage-5 line. The cube budget is replayed by [check_cube40.py](../even-index-two/check_cube40.py). No Lean verification is claimed.
