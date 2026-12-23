# Index-free necessary thin-layer condition and effective diagonal tails

**Scope.** These elementary local statements are independent of the index restriction `i_p <= K`; they do not establish nonexistence of a finite cover, and a finite-cover obstruction would not resolve Erdős #203 itself. They apply to the pure finite-periodic setting.

Write `e_p = |<2,3> mod p|`, for primes `p>3`. A hit row for a fixed target in the subgroup is a coset of a rank-two integer lattice of index `e_p`; the period of both exponents divides `e_p`. A row with an impossible target is empty and can be removed.

## 1. Index-free thin q-primary layers

For an inclusion-minimal finite pure cover, take **any** prime factor `q` appearing in some order, not necessarily the largest. Remove all rows with `q|e_p`. Inclusion-minimality implies that the remaining family does not cover. By CRT on the global period, fix all non-q-primary exponent coordinates to a point missed by those rows. Each remaining row with `e_p=q^v s`, `q∤s`, is either empty or has relative density exactly `q^-v` in the free q-primary pair fibre: the row's homomorphism onto its cyclic q-primary subgroup is surjective. Therefore a necessary condition is

```math
\sum_{p:q\mid e_p} q^{-v_q(e_p)}\ge1.
```

This uses only a union bound; there is no independence assumption between hit rows.

Suppose in this block all orders have `1<=s<=B`, `1<=v<=V`. For each order e, the distinct primes of that order divide `2^e-1` and each exceeds e. If m(e) is their number,

```math
m(e)\log(e+1)\le\log(2^e-1)<e\log2.
```

Thus for nonempty blocks and `e=q^v s`,

```math
\begin{gathered}
\sum q^{-v_q(e_p)}<\frac{\log2}{\log q}\,T_BH_V,\\
T_B=B(B+1)/2,\qquad H_V=\sum_{v=1}^{V}1/v.
\end{gathered}
```

The sum over s includes impossible q-divisible s only as a nonnegative upper enlargement. Accordingly the entire block is peelable whenever `T_B H_V log 2 <= log q`. Strictness comes from `log(2^e-1)<e log 2`; no assumption on how large p or i_p is. Because `H_V<=1+log V`, a necessary condition for any such block in a minimal cover is

```math
V>\exp\left(\frac{\log q}{T_B\log2}-1\right).
```

For B=1 the necessary q-power depth grows faster than $q^{1/\ln2}/\exp(1)$. This does not prevent arbitrarily large depths. For V=1, the particularly simple sufficient peel gate is `q > 2^{T_B}`.

A supplementary direction obstruction: for e=qs, s<=B, if q>max(2^B-1,3^B-1), neither projective normal coordinate can vanish modulo q. Otherwise ord_p(2) or ord_p(3) divides s, so p divides 2^s-1 or 3^s-1, yet p>q. This concerns only the indicated rows, not a general coverage contradiction.

## 2. Elementary size bound and high-index diagonal tail

Let `t=floor(sqrt(e_p))`. Then the `(t+1)^2>e_p` products `2^a3^b`, 0<=a,b<=t, cannot all be distinct modulo p. Distinct integer products are unequal by unique prime factorization. Their nonzero difference has absolute value less than 6^t. Consequently

```math
p<6^{\lfloor\sqrt{e_p}\rfloor}.
```

In particular, for integer K with `i_p=(p-1)/e_p>K`, one has `p>=K+2` and

```math
e_p>(\log_6(K+2))^2.
```

This is stronger than the trivial bound obtained from `p<2^e_p`.

For $X\ge4$, put $t=\lfloor\sqrt X\rfloor$. Every p with e_p<=X divides at least one of the nonzero integers

```math
2^{\max(a,0)}3^{\max(b,0)}-2^{\max(-a,0)}3^{\max(-b,0)},
```

where $|a|,|b|\le t$, not both zero, keeping one representative from each sign pair (a,b) and (-a,-b). There are 2t(t+1) representatives, every absolute value <6^t. Product logarithm < 2t^2(t+1) log6 <= $3X^{3/2}\log6$. As every p in an order shell E<e_p<=2E exceeds E, the number of such distinct primes is bounded by $3(2E)^{3/2}\log6/\log E$. Summing dyadic shells yields, for E>=2,

```math
\begin{aligned}
\sum_{p:e_p>E}\frac{1}{e_p^2}
&<\frac{3\cdot2^{3/2}\log6}{(1-2^{-1/2})\sqrt E\log E}\\
&<\frac{52}{\sqrt E\log E}.
\end{aligned}
```

The constant inequality follows, for example, from log6<224/125=1.792 and sqrt2<1414214/1000000. Both can be checked rationally; the logarithm bound follows by summing positive terms of exp(224/125) until their sum exceeds 6. This establishes a quantitative diagonal tail even for unbounded prime indices. With E=(log_6(K+2))^2>=2, high indices have a tail of order O(1/(log K log log K)).

**Critical limitation:** these are *diagonal* terms, not the mixed/gcd-weighted BBMST pair mass. No Cauchy argument can simply convert this to a finite first moment. Indeed $\sum_p 1/e_p$ diverges, since $e_p\le p-1$ and prime reciprocal sum diverges. The Bugeaud–Corvaja–Zannier gcd bound (Mathematische Zeitschrift, DOI https://doi.org/10.1007/s00209-002-0449-z ; later S-unit extension https://arxiv.org/abs/math/0311030) gives subexponential rather than power-saving gcd and does not by itself prove a summable unrestricted layer estimate. For fixed q, even replacing the naive coefficient by o(1) in the harmonic q^v bound is insufficient to imply convergence. Further structural arithmetic or geometry is required.

## 3. Falsifiable next test

Tabulate the exact per-prime primary layer mass and maximum (B,V) on a certified candidate order pool; peel all blocks with either exact mass <1 or analytic H_V gate, repeatedly recomputing after removal. The bundled checker compares analytic and exact peel admissibility on small independently generated prime pools and an optional archived high-order census. Any analytic-peel block contradicting an exact mass >=1 is a failure. The archived high-order-only pool is a diagnostic, not a complete candidate universe. Neither successful peeling nor a residual pool proves a universal claim.
