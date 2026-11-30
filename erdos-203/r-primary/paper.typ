#set page(margin: 0.85in, numbering: "1")
#set text(font: "New Computer Modern", size: 10pt)
#set par(justify: true)
#set heading(numbering: "1.")

#align(center)[
  #text(size: 14pt, weight: "bold")[
    Factorized $r$-Primary Product Measures and Covering Obstructions for Erdős Problem \#203
  ]
  #v(0.4em)
  #text(size: 10pt)[
    Partial results via $r$-primary lattice decomposition, safe prime-power peeling, and formal verification in Lean 4.19.0
  ]
  #v(0.2em)
  #text(size: 9pt, style: "italic")[30 November 2026]
]

#v(0.6em)

*Status and Scope.* Erdős Problem \#203 asks whether there exists a positive integer $m$ coprime to $6$ such that $2^k 3^ell m + 1$ is composite for every pair of nonnegative integers $k, ell >= 0$. The general problem *remains open*. This note establishes three stronger *partial results* ruling out large families of pure covering systems, strictly extending and sharpening the period-$N_17 = "lcm"(1, dots, 17) = 12,252,240$ exclusion ($69,743 / 70,720 approx 0.986185 < 1$).

= Summary of Main Results

For each prime $p > 3$, let $H_p = chevron.l 2, 3 chevron.r subset.eq (ZZ slash p ZZ)^times$ and let $e_p = |H_p| = "lcm"("ord"_p (2), "ord"_p (3))$. A finite set of primes $cal(S) subset.eq PP_(>3)$ forms a *pure covering system* for $m$ (with $gcd(m, 6) = 1$) if for every $k, ell >= 0$ there is some $p in cal(S)$ with $p divides 2^k 3^ell m + 1$.

#table(
  columns: (auto, auto, auto, auto),
  inset: 6pt,
  align: (left, left, left, left),
  [*Regime*], [*Previous Method (5–7–31 slope-1)*], [*This Work ($r$-primary product)*], [*Outcome*],
  [Period $N_17 = "lcm"(1, dots, 17)$], [$69,743 / 70,720 approx 0.986185$], [$93,511 / 165,888 approx 0.563700$], [Excluded (margin $31.6 times$ wider)],
  [Period $N_19 = "lcm"(1, dots, 19)$], [$964,246,123 / 931,170,240 approx 1.035521$], [$71,495,179 / 119,439,360 approx 0.598590$], [*Theorem 1:* $19 times$ larger period excluded],
  [Order cap $e_p <= 10,000$ (any $N$)], [Not applicable (no period bound)], [$183,441,121 / 203,212,800 approx 0.902705$], [*Theorem 2:* All periods excluded],
  [Unrestricted (any $N$, any $e_p$)], [Not applicable], [Top $323$ sum $approx 0.999821 < 1$], [*Theorem 3:* $|cal(S)| >= 324$ unconditionally],
)

- *Theorem 1 (Period $N_19 = "lcm"(1, dots, 19) = 232,792,560$).* For every positive $m$ coprime to $6$, there exist positive integers $k, ell$ such that $2^k 3^ell m + 1$ has no prime divisor dividing $G_19 = gcd(2^(N_19) - 1, 3^(N_19) - 1)$ (all $322$ distinct primes, largest $232,792,561$). Thus no pure covering system has period dividing $232,792,560$.
- *Theorem 2 (Period-Free Order-Cap Exclusion).* No pure covering system of Erdős \#203—regardless of its period $N = "lcm"_(p in cal(S)) e_p$—can consist solely of primes satisfying $e_p <= 10,000$ (all $1,859$ such primes, largest $11,321,831$).
- *Theorem 3 (Unconditional Cardinality Lower Bound).* Every pure covering system for Erdős \#203 requires at least $324$ distinct primes, with no restriction on the period $N$ or the orders $e_p$.

= $r$-Primary Decomposition and Product Measures

*Lemma 1 ($r$-Primary Fibre Factorization).* Fix $p > 3$ and $m$ with $gcd(m, 6) = 1$. The homomorphism $phi_p : ZZ^2 -> H_p$ given by $(k, ell) |-> 2^k 3^ell mod p$ is surjective onto a cyclic group of order $e_p = product_r r^(v_r (e_p))$, so $ZZ^2 slash L_p tilde.equiv product_(r divides e_p) ZZ slash r^(v_r (e_p)) ZZ$ where $L_p = ker phi_p$. Consequently, the hit set $C_p = {(k, ell) in ZZ^2 : p divides 2^k 3^ell m + 1}$ is either empty or a single coset of $L_p$, which factors under the Chinese Remainder Theorem as $C_p = product_(r divides e_p) C_(p, r)$, where each $C_(p, r) subset.eq (ZZ slash r^(v_r (e_p)) ZZ)^2$ is a coset of a sublattice $L_(p, r)$ of index $r^(v_r (e_p))$ with cyclic quotient:
$ L_(p, r) = {(k, ell) : u k + v ell equiv 0 (mod r^(v_r (e_p)))}, quad gcd(u, v, r) = 1. $

*Proof.* Since $H_p subset.eq (ZZ slash p ZZ)^times$ is finite and multiplicative, it is cyclic of order $e_p$. By primary decomposition, $H_p tilde.equiv product_(r divides e_p) H_(p, r)$ with each $H_(p, r)$ cyclic of order $r^(b)$ ($b = v_r(e_p)$). Projecting $2^(e_p slash r^b)$ and $3^(e_p slash r^b)$ onto a generator $g$ of $H_(p, r)$ gives $2^(e_p slash r^b) = g^u$ and $3^(e_p slash r^b) = g^v$ with at least one of $u, v$ coprime to $r$. Thus $2^k 3^ell in H_p$ has trivial $r$-primary component iff $u k + v ell equiv 0 (mod r^b)$. $square$

*Lemma 2 (Factorized Product Measure Union Bound).* Let $N = "lcm"_(p in cal(S)) e_p = product_r r^(A_r)$ be the period of a finite prime pool $cal(S)$. Suppose for each prime $r divides N$ we specify a probability measure $mu_r$ on $(ZZ slash r^(a_r) ZZ)^2$ ($a_r <= A_r$), lifted uniformly to $(ZZ slash r^(A_r) ZZ)^2$ (assigning each lift of $(k_0, ell_0)$ weight $r^(-2(A_r - a_r)) mu_r (k_0, ell_0)$). Let $mu = product_(r divides N) mu_r$ on $(ZZ slash N ZZ)^2$. Then for every $p in cal(S)$ with $C_p != emptyset$:
$ mu(C_p) = product_(r divides e_p) mu_r (C_(p, r)) <= 1 / e_p product_(r divides e_p) "inf"_r (p), $
where the *$r$-primary inflation* of $p$ is
$ "inf"_r (p) = r^(b_r) max_(c in ZZ slash r^(b_r) ZZ) mu_r ({(k, ell) : u k + v ell equiv c (mod r^(b_r))}), quad b_r = min(v_r (e_p), a_r). $
If $sum_(p in cal(S)) mu(C_p) < 1$, then some $(k_0, ell_0) in (ZZ slash N ZZ)^2$ avoids every $C_p$ ($p in cal(S)$); choosing positive representatives $k, ell > 0$ in $(k_0, ell_0)$ yields $2^k 3^ell m + 1$ divisible by no prime in $cal(S) union {2, 3\}$.

*Proof.* By CRT, $C_p$ is a Cartesian product over $r divides N$ of $C_(p, r)$ (for $r divides e_p$) and the full space $(ZZ slash r^(A_r) ZZ)^2$ (for $r divides.not e_p$). Uniform lifting implies that if $v_r(e_p) > a_r$, every coset $u k + v ell equiv c (mod r^(v_r(e_p)))$ projects uniformly $r^(-(v_r(e_p) - a_r))$-to-$1$ onto its mod-$r^(a_r)$ reduction, preserving the inflation bound. By the union bound, $mu(union_(p in cal(S)) C_p) <= sum_(p in cal(S)) mu(C_p) < 1$. $square$

= Explicit Local Measures at $r = 2$, $r = 3$, and $r >= 5$

By translating $(k, ell)$ independently in each $r$-primary factor via CRT, we align the hit cosets of selected heavy primes to $0$ (if a prime's hit set is empty for $m$, shift an arbitrary coset to $0$).

*Lemma 3 (Construction of $mu_2$, $mu_3$, and $mu_r$).*
1. *At $r = 2$ ($a_2 = 4$, avoiding $p = 5$ and $p = 17$):* We have $L_(5, 2) = {k + 3 ell equiv 0 (mod 4)}$ and $L_(17, 2) = {14 k + ell equiv 0 (mod 16)}$. Since $det mat(1, 3; 14, 1) = -41 equiv 7 (mod 16)$ is invertible mod $16$, a single translation shifts both $C_(5, 2)$ and $C_(17, 2)$ to $0$. Define $mu_2$ on $(ZZ slash 16 ZZ)^2$ by
   $ mu_2 (k, ell) = nu_4 (k + 3 ell mod 4) dot nu_16 (14 k + ell mod 16), $
   where $nu_4 (0) = 0$, $nu_4 (1) = nu_4 (3) = 1/16$, $nu_4 (2) = 2/16$, and $nu_16 (0) = 0$, $nu_16 (8) = 2/16$, $nu_16 (y) = 1/16$ otherwise. Then $sum mu_2 = 1$, $mu_2 (C_5) = mu_2 (C_17) = 0$, $"inf"_2 (p) = 1$ whenever $v_2(e_p) = 1$, and $"inf"_2 (p) <= 2$ for every $v_2(e_p) >= 2$.

2. *At $r = 3$ ($a_3 = 2$, avoiding $p = 7$ and $p = 19$):* We have $L_(7, 3) = {k + 2 ell equiv 0 (mod 3)}$ and $L_(19, 3) = {k + 4 ell equiv 0 (mod 9)}$. Since $det mat(1, 2; 1, 4) = 2$ is invertible mod $9$, a translation shifts both to $0$. Define $mu_3$ on $(ZZ slash 9 ZZ)^2$ by
   $ mu_3 (k, ell) = nu_3 (k + 2 ell mod 9) dot nu_9 (k + 4 ell mod 9), $
   where $nu_3 (x) = 0$ if $3 divides x$ and $1/6$ otherwise, and $nu_9 (0) = 0$, $nu_9 (3) = nu_9 (6) = 1/6$, $nu_9 (y) = 1/9$ for $3 divides.not y$. Then $sum mu_3 = 1$, $mu_3 (C_7) = mu_3 (C_19) = 0$, and $"inf"_3 (p) in {1, 3/2}$ for every $v_3(e_p) >= 1$.

3. *At odd primes $r >= 5$ ($a_r = 1$ on $FF_r^2$):*
   - *1-line deletion:* Fix one prime $q$ with $r divides e_q$ and slope $(u_0, v_0) mod r$. Shift $C_(q, r)$ to $L_(q, r)$ and take $mu_r$ uniform on $FF_r^2 without L_(q, r)$ ($r(r - 1)$ points). Then $mu_r (C_q) = 0$, $"inf"_r (p) = 1$ whenever $(u, v)$ is not parallel to $(u_0, v_0) mod r$, and $"inf"_r (p) = r/(r - 1)$ when parallel.
   - *2-line deletion:* Fix two primes $q_1, q_2$ with $r divides e_(q_i)$ and *non-parallel* slopes mod $r$. Since $det != 0 mod r$, a single translation shifts both $C_(q_1, r), C_(q_2, r)$ to lines through $0$; take $mu_r$ uniform on their complement ($(r - 1)^2$ points). Every other line meets the complement in $r - 1$ or $r - 2$ points, giving $mu_r (C_(q_1)) = mu_r (C_(q_2)) = 0$ and $"inf"_r (p) <= r / (r - 1)$ for all other $p$ with $r divides e_p$.

*Proof.* All sums, vanishings on the deleted cosets, and worst-case coset weights for $mu_2$ ($256$ cells) and $mu_3$ ($81$ cells) are verified exhaustively by `checkMeasures`, `mu2MaxCoset`, and `mu3MaxCoset` in Lean 4. For $mu_2$, e.g. $(k + 3 ell mod 4)$ has marginals $(0, 1/4, 1/2, 1/4)$ so every mod-$2$ line has mass $1/2$ (inflation $1$) and every mod-$4$ line has mass $<= 1/2$ (inflation $<= 2$); similarly for $mu_3$ mod $9$ (max coset mass $3/18 = 1/6$, inflation $<= 3/2$). $square$

= Safe Prime and Prime-Power Peeling

*Lemma 4 (Safe Peeling).* Let $cal(P)$ be a finite pool of primes and suppose $r$ is a prime and $j >= 1$ satisfies $j >= 5$ if $r = 2$, $j >= 3$ if $r = 3$, and $j >= 1$ if $r >= 5$. Suppose strictly fewer than $r$ surviving primes $p in cal(P)$ satisfy $v_r(e_p) >= j$. Then for any measure $mu_r$ already defined on $(ZZ slash r^(j-1) ZZ)^2$, each surviving cell in $(ZZ slash r^(j-1) ZZ)^2$ has $r^2$ lifts in $(ZZ slash r^j ZZ)^2$, and each prime with $v_r(e_p) >= j$ projects mod $r^j$ to a coset covering at most $r$ of those $r^2$ lifts (an affine line inside $FF_r^2$). Since $< r$ lines cover at most $(r - 1) r < r^2$ lifts, at least one lift per cell escapes the mod-$r^j$ reductions of all such primes (and hence automatically escapes those primes themselves). Assigning all conditional mass of each cell to an escaping lift gives a valid measure $tilde(mu)_r$ on $(ZZ slash r^j ZZ)^2$ whose marginal on $(ZZ slash r^(j-1) ZZ)^2$ is identical to $mu_r$, while $tilde(mu)_r (C_p) = 0$ for all $p in cal(P)$ with $v_r(e_p) >= j$.

By executing peeling rounds in forward order and constructing the lifted measures $tilde(mu)_r$ in *reverse* round order (so lower-modulus marginals are fixed first and lifted bottom-up), every peeled prime receives measure $0$ while the inflation factors of all surviving primes remain completely unchanged.

= Proofs of Theorems 1, 2, and 3

*Proof of Theorem 1 ($N_19 = 232,792,560$).* Complete factorization of $G_19 = gcd(2^(N_19) - 1, 3^(N_19) - 1)$ yields $322$ distinct primes (maximum prime $232,792,561$). Applying Lemma 3 with $mu_2$ (killing $5, 17$), $mu_3$ (killing $7, 19$), and 2-line deletions at $r in {5, 7, 11, 13, 17, 19}$—specifically $(11, 31)$ at $5$, $(71, 29)$ at $7$, $(23, 67)$ at $11$, $(53, 79)$ at $13$, $(409, 307)$ at $17$, and $(191, 457)$ at $19$—each pair verified non-parallel, Lemma 2 yields
$ sum_(p divides G_19) mu(C_p) = 71,495,179 / 119,439,360 approx 0.598590 < 1. $
(For comparison, on $N_17 = 12,252,240$, the same measure with $r in {2,3,5,7,11,13,17}$ gives $93,511 / 165,888 approx 0.563700 < 1$, whereas the 5–7–31 slope-1 bound gives $964,246,123 / 931,170,240 approx 1.035521 > 1$ on $N_19$.) $square$

*Proof of Theorem 2 ($e_p <= 10,000$, arbitrary period).* Computing $g_d = gcd(2^d - 1, 3^d - 1)$ for every $1 <= d <= 10,000$ and factoring yields the complete set of all $1,859$ primes $p > 3$ with $e_p <= 10,000$ (largest prime $11,321,831$). Three rounds of safe peeling (Lemma 4) peel $370$, $5$, and $2$ prime-power constraints $(r, j)$ respectively, eliminating $1,380$ primes in total—specifically Round 1 peels $(2, 11)$, $(3, 7)$, $(7, 4)$, $(11, 3)$, $(17..47, 2)$, and all primes $r >= 53$; Round 2 peels $(2, 9)$, $(7, 3)$, $41, 43, 47$; Round 3 peels $(13, 2)$ and $37$—leaving $479$ surviving primes with $e_p$ supported on ${2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31}$. Applying Lemma 3 (1-line at $r=5$ killing $11$, 2-line at $r in {7, 11, 13, 17, 19, 23, 29, 31}$) gives
$ sum_(p in "surv") mu(C_p) = 183,441,121 / 203,212,800 approx 0.902705 < 1. $
Since the union bound is $< 1$ on the lifted period space $(ZZ slash N ZZ)^2$ for *any* period $N$, no pure covering system uses only primes with $e_p <= 10,000$. $square$

*Proof of Theorem 3 (Unconditional $|cal(S)| >= 324$).* Fix the measure $mu$ of Lemma 3 on the full set of primes with $e_p <= 10,000$ using 2-line deletions for $5 <= r <= 50$ and 1-line deletions for every prime $r > 50$ appearing in the $e_p <= 10,000$ table (no peeling). Let $alpha(d) = product_(r divides d) alpha_r(d)$ denote the worst-case total inflation factor of an integer $d$, where $alpha_2(d) = 1$ if $2 divides.not d$, $1$ if $v_2(d) = 1$, and $2$ if $4 divides d$; $alpha_3(d) = 3/2$ if $3 divides d$; and $alpha_r(d) = r / (r - 1)$ if $r divides d$ ($r >= 5$).

*Analytic Tail Bound:* For *every* integer $d > 10,000$, we claim $alpha(d) / d <= 77 / 160,016$:
1. Only the prime-power factors $q in {4, 3, 5, 7, 11, 13, dots}$ with $alpha_r > 1$ can increase $alpha(d)$; write $m(d)$ for the product of those minimal prime powers ($4$ when $4 divides d$, $r$ when $r divides d$ for $r >= 3$) dividing $d$, so $m(d) <= d$.
2. Because $alpha_r / r = 1/(r - 1) < 1$ for every $r >= 3$ (and $alpha_2 / 4 = 1/2 < 1$), adding any extra factor $q$ once a product exceeds $10,000$ strictly decreases $alpha / m$.
3. If $m(d)$ uses at most $5$ factors, the five largest multipliers give $alpha(d) <= 2 dot (3/2) dot (5/4) dot (7/6) dot (11/10) = 77/16$, so $alpha(d) / d <= 77 / (16 dot 10,001) = 77 / 160,016 approx 0.0004812$.
4. If $m(d)$ uses at least $6$ factors, then $d >= m(d) >= 4 dot 3 dot 5 dot 7 dot 11 dot 13 = 60,060$, and adding further factors $q >= 17$ only reduces $alpha / d$; thus $alpha(d) / d <= (77/16 dot 13/12) / 60,060 = 1001 / (192 dot 60,060) = 1 / 11,520 < 77 / 160,016$.

In the $e_p <= 10,000$ table, the $323$ largest positive weights $mu(C_p)$ all exceed $77 / 160,016$ (the $323$rd is $1/1464 approx 0.000683$), and their exact sum is $approx 0.999821 < 1$. Therefore, *any* set $cal(S)$ of at most $323$ primes (regardless of period or orders) satisfies $sum_(p in cal(S)) mu(C_p) <= sum_(i=1)^323 w_i < 1$, leaving an uncovered exponent pair. Hence $|cal(S)| >= 324$. $square$

= Verification and Reproduction

Every claim above is backed by both standalone Python (`gmpy2` + `sympy`) checks and compiled Lean 4.19.0 certificates (`native_decide`, depending only on standard Lean axioms `[propext, Lean.ofReduceBool, Quot.sound]`):
- `verify_period19.py`: Factors $G_19$ completely ($322$ primes), checks $N_17$ and $N_19$ bounds for both methods.
- `verify_order_cap_and_min_primes.py`: Enumerates and certifies completeness of all $1,859$ primes with $e_p <= 10,000$, checks all $3$ safe peeling rounds, and verifies Theorems 2 and 3.
- `Period19.lean`: Lean 4.19.0 certificate for Theorem 1 (`gcd_exact` and `period19_certificate`).
- `OrderCap10000.lean`: Lean 4.19.0 certificate for completeness ($1 <= d <= 10,000$), Theorem 2, and Theorem 3 (`order_cap_and_min_primes_certificate`).

Run in this directory:
```sh
uv run --with gmpy2 --with sympy python3 verify_period19.py
uv run --with gmpy2 --with sympy python3 verify_order_cap_and_min_primes.py
lean Period19.lean
lean OrderCap10000.lean
typst compile paper.typ paper.pdf
```
