# T04 width-128 capacity council peer

**Scoped PASS.** The new multi-atom bound is valid under the inherited pure depth >=2 G1/G2 mass model, maximal cofactor prime-power law, and pinned per-order capacity assumptions. It is not a universal Erdős obstruction.

Let floor $f=187$. For each distinct prime $p$, choose the highest power $d=p^a$ appearing among low slots. Even if a tail contains a higher power, the inherited global maximal-power law demands at least $p$ slots divisible by that higher power and hence at least $p$ divisible by $d$. Thus with $n_d$ low slots divisible by $d$, tail demand is at least $\max(0,p-n_d)$. Any tail slot with order a multiple of $d$ has loss relative to $1/f$ at least $h(d)=1/f-1/(d\lceil f/d\rceil)$.

For a family $J$ of selected atoms from distinct primes, consider any given tail slot divisible by exactly the subfamily $I\subseteq J$. Because the atoms are coprime, its order is a multiple of $\prod_{d\in I}d$. The all-subsets compatibility test compares $h(\prod_{d\in I}d)$ with $\sum_{d\in I}h(d)$; if all pass, the latter never over-debits a single slot, even where demands overlap. Summing proves the family's safe total debit. Maximizing among safe families still gives a lower bound on true loss. Nonnegative debit also makes pruning by raw offset sound.

Independent implementation capacity_peer.py uses descending raw-mass enumeration rather than Gray code, trial-prime-derived atom masks, and a recursive upper-bound search for compatible atom families. All $2^{18}=262144$ low configurations were considered, with 2395 requiring a debit computation after safe raw-mass pruning. It recovers the exact maximal discounted offset

$$O=7932978877/13676562900.$$

The maximizing low set is [2,42,47,60,72,77,78,100,102,104,108,114,132], with safe family [7,13,19,25,47]. The bound at 2135 slots has strict deficit $12-O-2135/187=38921423/13676562900>0$. Hence **$K\ge2136$**. The all-capacity width-1024 bound is already 12096; this is an improvement in the narrower relaxation only.

Replay on pinned W81 checkout: python -B -O capacity_peer.py /path/to/open_solving

No independently asserted global compatibility or actual-prime realization. Retain HOLD.
