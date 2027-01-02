# Independent general-tree mathematical DP peer

Scope: the integer objective in the stock C++17 engine, not a complete prime pool certificate for an arbitrary period.

For each point list and prime $p$, independently regenerate the residue bin
$r_p=-(2^a3^b)^{-1}\pmod p$. Use every distinct bit mask and an empty mask.
For a complete set of residue-bin choices, form each bag's covered union
$U_B$, each separator's covered union $U_S$, and compute
$V=\sum_B |U_B|-\sum_S|U_S|$. For a valid forest with running intersection,
every actually covered point lies in at least one active bag, and the
number of active bags minus the number of active separator edges is at
least one. Therefore the true covered union is bounded by $V$. The
engine's objective should equal $H-\max V$, where $H=\sum_p h_p^*$.
This method uses no stock Python modules and no dynamic programming.

Six tree templates include a varying-separator chain, a three-child
branch with distinct separators, disconnected forest, maximum-width-four
chain, repeated legal bag (separator size four), and a tree with empty
separators. For 15 fixed-seed inputs per template, vary point counts
(0 to 5), include repeated points, permute prime and bag order, edge order
and orientation. Exhaustively enumerate distinct residue masks. For the
returned C++ witness, independently evaluate the full bag-minus-separator
union objective and require exact equality to the independently enumerated
optimum. Check all asserted strict decisions against true maximal cover.

- 90 valid cases, 1,522,115 assignment enumerations.
- 90 exact matches of H, minimum cost, relaxed union upper, strict flag,
  and direct witness objective.
- Six empty point lists, repeated indexed points.
- Zero strict exclusions in this generic finite sample; no claim about
  complete G(L) or any additional periods follows from these tests.

Compile with g++ -O3 -std=c++17 -Wall -Wextra -Werror. Replay:

```bash
python3 -B general_tree.py /path/to/w100_jtree_w4_engine.cpp
```

**Scoped PASS:** general non-fan DP, valid RIP forests, including varying
separators. The six large-period fan candidates require separate independent
complete-pool verification. This local corpus does not test every general
input parser or prove the global Erdős problem.
