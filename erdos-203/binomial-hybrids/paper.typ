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
  #text(size: 9pt, style: "italic")[2 December 2026]
]

#v(0.6em)

*Status and Scope.* Erdős Problem \#203 asks whether there exists a positive integer $m$ coprime to $6$ such that $2^k 3^ell m + 1$ is composite for every pair of nonnegative integers $k, ell >= 0$. The general problem *remains open*. The main unconditional contribution of this note is that *every finite pure prime covering system for Erdős \#203—and every finite polynomial-coset hybrid cover in the stated model—requires at least $345$ distinct primes*, with no restriction on the covering period or prime orders (Theorem 3 with the product-measure overlap bound; the baseline union bound gives $324$), together with a period-free exclusion of all primes of joint order $e_p <= 10000$ (Theorem 2). Whether a $345$-prime cover exists remains open. The same 2D $r$-primary product-measure method also yields an independent proof of the period-$N_19 = "lcm"(1, dots, 19) = 232792560$ exclusion (Theorem 1, overlapping Filip Majchrzak's Zenodo v2.0.0 exclusion up to $11 N_19$), an intrinsic if-and-only-if classification of all lattice cosets admitting a Laurent-polynomial factorization (Theorem 4), and extensions of all three obstructions to finite prime-plus-polynomial-coset hybrid covers (Corollaries 4–5).

*Review Status.* The initial $r$-primary note (commit `63cd9b1`, covering Theorems 1–2 and the $324$-prime union bound of Theorem 3) received an independent *VERIFIED* public AI review at `https://erdosproblemaday.com/submission/2uz8xd` (confirming the prime pools, large-gcd factorization, and exact fractions). The classification (Theorem 4), hybrid-cover extensions (Corollaries 4–5), all-slopes Lean check, product-measure overlap upgrade to $345$ (`min_primes_345_certificate`), and separate pure-cover order-cap computations at $15000$ and $20000$ lie outside that public review.

= Summary of Main Results

For each prime $p > 3$, let $H_p = chevron.l 2, 3 chevron.r subset.eq (ZZ slash p ZZ)^times$ and let $e_p = |H_p| = "lcm"("ord"_p (2), "ord"_p (3))$. A finite set of primes $cal(S) subset.eq PP_(>3)$ forms a *pure covering system* for $m$ (with $gcd(m, 6) = 1$) if for every $k, ell >= 0$ there is some $p in cal(S)$ with $p divides 2^k 3^ell m + 1$.

#table(
  columns: (auto, auto, auto, auto),
  inset: 6pt,
  align: (left, left, left, left),
  [*Regime*], [*Previous Method (5–7–31 slope-1)*], [*This Work ($r$-primary product)*], [*Outcome*],
  [Unrestricted (any $N$, any $e_p$)], [Not applicable], [Worst $344$ + alg. $approx 0.999710 < 1$ (union $323$: $0.999951$)], [*Theorem 3 & Cor. 4–5:* $|cal(S)| >= 345$ unconditionally],
  [Order cap $e_p <= 10000$ (any $N$)], [Not applicable (no period bound)], [$183441121 / 203212800 approx 0.902705$], [*Theorem 2 & Cor. 4–5:* Excluded (incl. hybrids)],
  [Period $N_17 = "lcm"(1, dots, 17)$], [$69743 / 70720 approx 0.986185$], [$93511 / 165888 approx 0.563700$], [Excluded (margin $31.6 times$ wider)],
  [Period $N_19 = "lcm"(1, dots, 19)$], [$964246123 / 931170240 approx 1.035521$], [$71495179 / 119439360 approx 0.598590$], [*Theorem 1 & Cor. 4–5:* Independent exclusion (incl. hybrids)],
)

- *Theorem 3 (Unconditional Cardinality Lower Bound, $|cal(S)| >= 345$).* Every pure covering system for Erdős \#203—and every polynomial-coset hybrid cover in Corollary 4—requires at least $345$ distinct primes, with no restriction on the period $N$ or the orders $e_p$ (upgrading the $324$-prime union bound via the product-measure overlap lemma).
- *Theorem 2 (Period-Free Order-Cap Exclusion).* No pure covering system of Erdős \#203—regardless of its period $N = "lcm"_(p in cal(S)) e_p$—can consist solely of primes satisfying $e_p <= 10000$ (all $1859$ such primes, largest $11321831$).
- *Theorem 1 (Period $N_19 = "lcm"(1, dots, 19) = 232792560$, independent proof).* For every positive $m$ coprime to $6$, there exist positive integers $k, ell$ such that $2^k 3^ell m + 1$ has no prime divisor dividing $G_19 = gcd(2^(N_19) - 1, 3^(N_19) - 1)$ (all $322$ distinct primes, largest $232792561$). Thus no pure covering system has period dividing $232792560$. Note that Filip Majchrzak's Zenodo record v2.0.0 (11 November 2026) already claims exclusion for all common orders dividing $11 N_19 = 2560718160$ using $454$ primes, which includes every period covered by Theorem 1; we include Theorem 1 as an independent proof via an explicit product measure that introduces the construction used in Theorems 2 and 3.
- *Theorem 4 (Intrinsic Classification of Factorizable Lattice Cosets).* In the Laurent-polynomial coset model over $QQ[X_1^(plus.minus 1), X_2^(plus.minus 1), Y_2^(plus.minus 1)]$, a finite-index lattice coset $Lambda = t + L subset.eq ZZ^2$ admits a nontrivial factorization of $2^k 3^ell m + 1$ *if and only if* either $m = c^q$ and $Lambda subset.eq q ZZ^2$ for some odd prime $q$, or $m = c^4$ and $Lambda subset.eq (2, 0) + 4 ZZ^2$.
- *Corollary 4 (All Finite Polynomial-Coset Hybrid Covers).* Theorems 1, 2, and 3—including $|cal(S)| >= 345$—remain valid without weakening when $cal(S)$ is supplemented by *any* finite family of finite-index lattice cosets admitting a nontrivial Laurent-polynomial factorization (covering both $m > 1$ and $m = 1$).
- *Corollary 5 (Positive Escape Density).* In every regime of Corollary 4, the surviving pairs contain a full congruence box modulo a common period $M$ (natural density $>= 1/M^2 > 0$), and therefore still escape even if the hybrid cover is further augmented by finitely many $1$-dimensional affine lattice lines and finitely many individual pairs.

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

In the spirit of the distortion / reweighted-measure method developed by Hough (`arXiv:1307.0874`) and Balister–Bollobás–Morris–Sahasrabudhe–Tiba (`arXiv:1811.03547`) for one-dimensional covering systems, we replace the uniform measure on the two-dimensional residue space by a distorted product measure that zeroes heavy low-order congruences while bounding the resulting inflation across all remaining congruence classes. By translating $(k, ell)$ independently in each $r$-primary factor via CRT, we align the hit cosets of selected heavy primes to $0$ (if a prime's hit set is empty for $m$, shift an arbitrary coset to $0$).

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

*Proof.* All sums, vanishings on the deleted cosets, and upper bounds on coset weights for $mu_2$ ($256$ cells) and $mu_3$ ($81$ cells) are verified exhaustively by `checkMeasures`, `mu2MaxCoset`, `mu3MaxCoset`, and `checkAllSlopes` (`all_slopes_certificate` and `order_cap_and_min_primes_certificate` in `OrderCap10000.lean`). In particular, `checkAllSlopes` enumerates every primitive coefficient pair $(u, v)$ and every offset $c$ for $u k + v ell equiv c (mod m)$ across all $255$ primitive pairs modulo $2, 4, 8, 16$ for $mu_2$ (certifying inflation upper bounds $1, 2, 2, 2$, respectively) and all $80$ primitive pairs modulo $3, 9$ for $mu_3$ (certifying inflation upper bounds $3/2, 3/2$). By the uniform-lifting property of Lemma 2, these bounds $"inf"_2 (p) <= 2$ (for all $v_2(e_p) >= 2$) and $"inf"_3 (p) <= 3/2$ (for all $v_3(e_p) >= 1$) hold uniformly for every prime of arbitrary order, including slopes not appearing in any finite order-capped table. $square$

= Safe Prime and Prime-Power Peeling

*Lemma 4 (Safe Peeling).* Let $cal(P)$ be a finite pool of primes and suppose $r$ is a prime and $j >= 1$ satisfies $j >= 5$ if $r = 2$, $j >= 3$ if $r = 3$, and $j >= 1$ if $r >= 5$. Suppose strictly fewer than $r$ surviving primes $p in cal(P)$ satisfy $v_r(e_p) >= j$. Then for any measure $mu_r$ already defined on $(ZZ slash r^(j-1) ZZ)^2$, each surviving cell in $(ZZ slash r^(j-1) ZZ)^2$ has $r^2$ lifts in $(ZZ slash r^j ZZ)^2$, and each prime with $v_r(e_p) >= j$ projects mod $r^j$ to a coset covering at most $r$ of those $r^2$ lifts (an affine line inside $FF_r^2$). Since $< r$ lines cover at most $(r - 1) r < r^2$ lifts, at least one lift per cell escapes the mod-$r^j$ reductions of all such primes (and hence automatically escapes those primes themselves). Assigning all conditional mass of each cell to an escaping lift gives a valid measure $tilde(mu)_r$ on $(ZZ slash r^j ZZ)^2$ whose marginal on $(ZZ slash r^(j-1) ZZ)^2$ is identical to $mu_r$, while $tilde(mu)_r (C_p) = 0$ for all $p in cal(P)$ with $v_r(e_p) >= j$.

By executing peeling rounds in forward order and constructing the lifted measures $tilde(mu)_r$ in *reverse* round order (so lower-modulus marginals are fixed first and lifted bottom-up), every peeled prime receives measure $0$ while the inflation factors of all surviving primes remain completely unchanged.

= Proofs of Theorems 1, 2, and 3

*Proof of Theorem 1 ($N_19 = 232792560$).* Complete factorization of $G_19 = gcd(2^(N_19) - 1, 3^(N_19) - 1)$ yields $322$ distinct primes (maximum prime $232792561$). Applying Lemma 3 with $mu_2$ (killing $5, 17$), $mu_3$ (killing $7, 19$), and 2-line deletions at $r in {5, 7, 11, 13, 17, 19}$—specifically $(11, 31)$ at $5$, $(71, 29)$ at $7$, $(23, 67)$ at $11$, $(53, 79)$ at $13$, $(409, 307)$ at $17$, and $(191, 457)$ at $19$—each pair verified non-parallel, Lemma 2 yields
$ sum_(p divides G_19) mu(C_p) <= 71495179 / 119439360 approx 0.598590 < 1. $
(For comparison, on $N_17 = 12252240$, the same measure with $r in {2,3,5,7,11,13,17}$ gives $93511 / 165888 approx 0.563700 < 1$, whereas the 5–7–31 slope-1 bound gives $964246123 / 931170240 approx 1.035521 > 1$ on $N_19$.) $square$

*Proof of Theorem 2 ($e_p <= 10000$, arbitrary period).* Computing $g_d = gcd(2^d - 1, 3^d - 1)$ for every $1 <= d <= 10000$ and factoring yields the complete set of all $1859$ primes $p > 3$ with $e_p <= 10000$ (largest prime $11321831$). Three rounds of safe peeling (Lemma 4) peel $370$, $5$, and $2$ prime-power constraints $(r, j)$ respectively, eliminating $1380$ primes in total—specifically Round 1 peels $(2, 11)$, $(3, 7)$, $(7, 4)$, $(11, 3)$, $(17..47, 2)$, and all primes $r >= 53$; Round 2 peels $(2, 9)$, $(7, 3)$, $41, 43, 47$; Round 3 peels $(13, 2)$ and $37$—leaving $479$ surviving primes with $e_p$ supported on ${2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31}$. Applying Lemma 3 (1-line at $r=5$ killing $11$, 2-line at $r in {7, 11, 13, 17, 19, 23, 29, 31}$) gives
$ sum_(p in "surv") mu(C_p) <= 183441121 / 203212800 approx 0.902705 < 1. $
Since the union bound is $< 1$ on the lifted period space $(ZZ slash N ZZ)^2$ for *any* period $N$, no pure covering system uses only primes with $e_p <= 10000$. $square$

*Proof of Theorem 3 (Unconditional $|cal(S)| >= 324$).* Fix the measure $mu$ of Lemma 3 on the full set of primes with $e_p <= 10000$ using 2-line deletions for $5 <= r <= 50$ and 1-line deletions for every prime $r > 50$ appearing in the $e_p <= 10000$ table (no peeling). Let $alpha(d) = product_(r divides d) alpha_r(d)$ denote the worst-case total inflation factor of an integer $d$, where $alpha_2(d) = 1$ if $2 divides.not d$, $1$ if $v_2(d) = 1$, and $2$ if $4 divides d$; $alpha_3(d) = 3/2$ if $3 divides d$; and $alpha_r(d) = r / (r - 1)$ if $r divides d$ ($r >= 5$).

*Analytic Tail Bound:* For *every* integer $d > 10000$, we claim $alpha(d) / d <= 77 / 160016$:
1. Only the prime-power factors $q in {4, 3, 5, 7, 11, 13, dots}$ with $alpha_r > 1$ can increase $alpha(d)$; write $m(d)$ for the product of those minimal prime powers ($4$ when $4 divides d$, $r$ when $r divides d$ for $r >= 3$) dividing $d$, so $m(d) <= d$.
2. Because $alpha_r / r = 1/(r - 1) < 1$ for every $r >= 3$ (and $alpha_2 / 4 = 1/2 < 1$), adding any extra factor $q$ once a product exceeds $10000$ strictly decreases $alpha / m$.
3. If $m(d)$ uses at most $5$ factors, the five largest multipliers give $alpha(d) <= 2 dot (3/2) dot (5/4) dot (7/6) dot (11/10) = 77/16$, so $alpha(d) / d <= 77 / (16 dot 10001) = 77 / 160016 approx 0.0004812$.
4. If $m(d)$ uses at least $6$ distinct prime-power factors from $\{4, 3, 5, 7, 11, 13, dots\}$, the six largest ratios $alpha_q / q$ have product
   $ 1/2 dot 1/2 dot 1/4 dot 1/6 dot 1/10 dot 1/12 = 1 / 11520 < 77 / 160016, $
   and every further contributing prime-power factor multiplies $alpha(d) / d$ by a ratio strictly below $1$.

In the $e_p <= 10000$ table, the $323$ largest positive weights $mu(C_p)$ all exceed $tau = 77 / 160016$ (the $323$rd is $1/1464 approx 0.000683$), and their exact sum is $approx 0.999821 < 1$. Therefore, under the plain union bound, any set $cal(S)$ of at most $323$ primes satisfies $sum_(p in cal(S)) mu(C_p) <= sum_(i=1)^323 w_i < 1$, yielding $|cal(S)| >= 324$.

*Product-Measure Overlap Upgrade ($|cal(S)| >= 345$).* We sharpen Theorem 3 to $345$ distinct primes using only the same unpeeled `strat3` product measure $mu = product_r mu_r$ and the $e_p <= 10000$ table. Fix $m$ (hence all shifts) and partition any retained pool $cal(S) subset.eq PP_(>3)$ into three disjoint sets relative to the tail threshold $tau = 77 / 160016$:
- $A$: primes in the $e_p <= 10000$ table with weight bound $w_p > tau$ and prime-power order supported on $\{2, 3\}$ (`19` primes in the table);
- $B$: primes in the $e_p <= 10000$ table with weight bound $w_p > tau$ and $gcd(e_p, 6) = 1$ (`42` primes in the table);
- $C = cal(S) without (A union B)$: every remaining prime in $cal(S)$, including all crossing primes (those with both $r in {2, 3\}$ and some $r >= 5$ dividing $e_p$, `376` of which exceed $tau$ in the table), *all low-weight primes inside the table with $w_p <= tau$*, and *all primes with $e_p > 10000$* (each bounded by $tau$).

By Lemma 1 and Lemma 2, $E_A = union_(p in A) C_p$ depends only on the $\{2, 3\}$-primary coordinates of $(ZZ slash N ZZ)^2$, while $E_B = union_(p in B) C_p$ depends only on the complementary $\{r >= 5\}$-primary coordinates. Because $mu$ is a product measure across distinct primes $r$, the unions $E_A$ and $E_B$ are independent under $mu$—even when hit sets within $A$ or within $B$ overlap arbitrarily (and including when some $C_p = emptyset$). Note that for peeled pools (such as in Section 6), each Lemma 4 peeling lift also acts within a single primary coordinate $r$, preserving coordinate independence across disjoint prime-factor sets; here the cardinality calculation uses the unpeeled `strat3` measure.

Writing $a = min(1, sum_(p in A) w_p)$ and $b = min(1, sum_(p in B) w_p)$ (for the table bounds, $sum_(A) w_p < 1$ and $sum_(B) w_p < 1$ automatically), and noting that $f(x, y) = x + y - x y = 1 - (1 - x)(1 - y)$ is nondecreasing on $[0, 1]^2$, we have
$ mu(union_(p in cal(S)) C_p) <= mu(E_A union E_B) + sum_(p in C) mu(C_p) <= a + b - a b + sum_(p in C) w_p. $
Charging every element of $C$ with $w_p <= tau$ (both high-order primes $e_p > 10000$ and small-weight table primes) at $tau$ is strictly conservative since its contribution to $a + b - a b + sum_C w_p$ is at most $w_p <= tau$. Because there are $376 > 344$ crossing primes above $tau$ in the $e_p <= 10000$ table, the sum $P_C (k_C)$ of the $k_C$ largest crossing weights above $tau$ dominates every mixture of crossing primes and ($\le tau$) residual primes of total size $k_C$. Lean (`checkOverlap345` / `min_primes_345_certificate` in `OrderCap10000.lean`) certifies that every one of the $20 times 43 = 860$ allocations at $K = 344$ has hybrid upper bound strictly below $1$. The Python verifier (`verify_order_cap_and_min_primes.py`) identifies the maximizing allocations and computes the bounds displayed for $K = 344$ and $345$:

#table(
  columns: (auto, auto, auto, auto),
  inset: 6pt,
  align: (right, center, right, right),
  [*Primes $K$*], [*Worst allocation $(k_A, k_B, k_C)$*], [*Pure-cover upper bound*], [*With hybrid allowance*],
  [$344$], [$(18, 25, 301)$], [$0.9995809864 < 1$], [$0.9997101754 < 1$],
  [$345$], [$(18, 25, 302)$], [$1.0001877825 > 1$], [$1.0003169715 > 1$],
)

Thus every pure prime covering system requires at least $345$ distinct primes. $square$

= Algebraic-Hybrid Covers (Theorem 4, Lemma 5, and Corollaries 4–5)

A natural attempt to bypass covering obstructions is to choose $m >= 1$ (with $gcd(m, 6) = 1$) so that $2^k 3^ell m + 1$ factors polynomially along structured lattice cosets in $ZZ^2$. Veljanoski (`https://github.com/veljjanoski/erdos203#setup`) explicitly identified the odd-power ($x^q + 1$) and Sophie Germain ($4x^4 + 1$) factorization shapes and noted via Capelli's theorem that they exhaust factorizations as a polynomial in $t$ when $m = t^(N_0)$. Theorem 4 below, added after commit `63cd9b1`, addresses the explicit coset question for fixed $m$: characterizing *if and only if* which finite-index lattice cosets $Lambda = t + L subset.eq ZZ^2$ admit a nontrivial Laurent-polynomial factorization in the exponent parametrization. Let $L subset.eq ZZ^2$ be any finite-index sublattice and let $Lambda = t + L$ be a coset of $L$. By the Hermite Normal Form (HNF), $L$ has a unique $ZZ$-basis $v_1 = (a_1, 0)$, $v_2 = (a_2, b_2)$ with $a_1, b_2 > 0$ and $0 <= a_2 < a_1$ (nonrectangular when $a_2 > 0$). Choosing any base point $t = (k_0, ell_0) in Lambda inter ZZ_(>= 0)^2$, the nonnegative subcone $Lambda_+ = {(k_0 + a_1 a + a_2 b, ell_0 + b_2 b) : a, b in ZZ_(>= 0)} subset.eq Lambda inter ZZ_(>= 0)^2$ evaluates $2^k 3^ell m + 1$ to
$ 1 + C X_1^(a_1) X_2^(a_2) Y_2^(b_2) |_(X_1 = 2^a, X_2 = 2^b, Y_2 = 3^b), quad C = 2^(k_0) 3^(ell_0) m. $
We say that $Lambda$ *admits a nontrivial Laurent-polynomial factorization* if there exist non-units $A, B in QQ[X_1^(plus.minus 1), X_2^(plus.minus 1), Y_2^(plus.minus 1)]$ such that $2^k 3^ell m + 1 = A(2^a, 2^b, 3^b) B(2^a, 2^b, 3^b)$ for all $(a, b) in ZZ_(>= 0)^2$ (equivalently for any other basis of $L$ via a $ZZ$-linear change of $(a, b)$, since any finite-index coset contains a translated HNF cone). Set $A_4 = (2, 0) + 4 ZZ^2 = {(k, ell) in ZZ^2 : k equiv 2 (mod 4), 4 divides ell}$ and $A_q = q ZZ^2 = {(k, ell) in ZZ^2 : q divides k, q divides ell}$ for odd primes $q >= 3$.

*Theorem 4 (Intrinsic Classification of Factorizable Lattice Cosets).* Fix $m >= 1$ with $gcd(m, 6) = 1$ and let $Lambda = t + L subset.eq ZZ^2$ be any finite-index lattice coset. Then $Lambda$ admits a nontrivial Laurent-polynomial factorization *if and only if* at least one of the following holds:
1. for some odd prime $q$, $m$ is a $q$-th power ($m = c^q$) and $Lambda subset.eq q ZZ^2 = A_q$; or
2. $m$ is a fourth power ($m = c^4$) and $Lambda subset.eq (2, 0) + 4 ZZ^2 = A_4$.
Moreover, in case (1) we have $2^k 3^ell m + 1 = x^q + 1 = (x + 1) sum_(i=0)^(q-1) (-1)^i x^i$ ($x = 2^(k slash q) 3^(ell slash q) c$) on $Lambda$, and in case (2) we have $2^k 3^ell m + 1 = 4x^4 + 1 = (2x^2 - 2x + 1)(2x^2 + 2x + 1)$ ($x = 2^((k-2)/4) 3^(ell/4) c$) on $Lambda$; both canonical integer factors strictly exceed $1$ on every nonnegative cell of $Lambda$ except $(m, k, ell) = (1, 0, 0)$ in $A_q$ (value $2$) and $(1, 2, 0)$ in $A_4$ (value $5$).

*Proof.* *(Sufficiency.)* On $A_q$ with $m = c^q$, every $(k, ell) in A_q inter ZZ_(>= 0)^2$ gives $2^k 3^ell m + 1 = x^q + 1$ with $x = 2^(k slash q) 3^(ell slash q) c in ZZ_(>= 1)$, and $x = 2^((k_0)/q) 3^(ell_0/q) c X_1^(a_1 slash q) X_2^(a_2 slash q) Y_2^(b_2 slash q)$ produces a non-unit factorization in $QQ[X_1^(plus.minus 1), X_2^(plus.minus 1), Y_2^(plus.minus 1)]$ (since $q divides a_1, a_2, b_2$ from $L subset.eq q ZZ^2$). On $A_4$ with $m = c^4$, $4 divides a_1, a_2, b_2$ and $k_0 equiv 2 (mod 4), 4 divides ell_0$, so $x = 2^((k_0 - 2)/4) 3^(ell_0/4) c X_1^(a_1 slash 4) X_2^(a_2 slash 4) Y_2^(b_2 slash 4)$ yields the Aurifeuillean factorization in $QQ[X_1^(plus.minus 1), X_2^(plus.minus 1), Y_2^(plus.minus 1)]$. For $x >= 1$, $x + 1 >= 2$ and $(x^q + 1)/(x + 1) = sum_(j=0)^((q-3)/2) x^(2j+1)(x - 1) + 1 > 1$ iff $x >= 2$, while $2x^2 + 2x + 1 >= 5$ and $2x^2 - 2x + 1 = 2x(x - 1) + 1 > 1$ iff $x >= 2$; thus $x = 1$ occurs uniquely at $(1, 0, 0)$ in $A_q$ and $(1, 2, 0)$ in $A_4$.

*(Necessity.)* Suppose $1 + C 2^(a_1 a + a_2 b) 3^(b_2 b) = A(2^a, 2^b, 3^b) B(2^a, 2^b, 3^b)$ for all $a, b >= 0$ with non-units $A, B in R = QQ[X_1^(plus.minus 1), X_2^(plus.minus 1), Y_2^(plus.minus 1)]$.
- *Zariski density:* Clearing denominators by a monomial $X_1^u X_2^v Y_2^w$ gives a polynomial $H(X_1, X_2, Y_2) = sum_(i, j, r) c_(i, j, r) X_1^i X_2^j Y_2^r in QQ[X_1, X_2, Y_2]$ vanishing at $(2^a, 2^b, 3^b)$ for all $a, b >= 0$. Fixing $a >= 0$, the bases $2^j 3^r$ are pairwise distinct by unique factorization, so Vandermonde interpolation in $b$ forces $sum_i c_(i, j, r) (2^i)^a = 0$ for all $a >= 0$; Vandermonde interpolation in $a$ then gives $c_(i, j, r) = 0$. Hence $F(X_1, X_2, Y_2) = 1 + C X_1^(a_1) X_2^(a_2) Y_2^(b_2) = A B$ holds identically in $R$.
- *Unimodular reduction to $QQ[Z]$:* Set $d = gcd(a_1, a_2, b_2) >= 1$ and write $(a_1, a_2, b_2) = d u$ with primitive $u = (u_1, u_2, u_3) in ZZ^3$. Extend $u$ to a basis $(u, v, w)$ of $ZZ^3$ (determinant $plus.minus 1$). The induced $QQ$-algebra automorphism of $R$ identifies $R tilde.equiv QQ[Z^(plus.minus 1), W_1^(plus.minus 1), W_2^(plus.minus 1)]$ sending $X_1^(u_1) X_2^(u_2) Y_2^(u_3) |-> Z$, turning $F$ into $G(Z) = 1 + C Z^d$. Multiplying the two non-unit factors of $G(Z)$ in $QQ[Z^(plus.minus 1), W_1^(plus.minus 1), W_2^(plus.minus 1)]$ by suitable monomials $W_1^(alpha_i) W_2^(beta_i)$ puts both inside $QQ[Z^(plus.minus 1)][W_1, W_2]$ indivisible by $W_1$ and $W_2$. Since $QQ[Z^(plus.minus 1)]$ is an integral domain and $deg_(W_1)(G) = deg_(W_2)(G) = 0$, both factors depend only on $Z$ and lie in $QQ[Z^(plus.minus 1)] without QQ[Z^(plus.minus 1)]^times$. Shifting each factor by a power of $Z$ so neither is divisible by $Z$ in $QQ[Z]$ gives $Z^(i_1 + i_2) G(Z) = tilde(A)(Z) tilde(B)(Z)$ in the UFD $QQ[Z]$; since $Z divides.not G(Z), tilde(A), tilde(B)$, we get $i_1 + i_2 = 0$ and a nontrivial factorization of $G(Z) = 1 + C Z^d$ in $QQ[Z]$.
- *Capelli's criterion and integrality:* By Capelli's classical binomial theorem, $Z^d + C^(-1) in QQ[Z]$ is reducible iff either $-C^(-1) in (QQ^times)^q$ for some prime $q divides d$, or $4 divides d$ and $-C^(-1) in -4(QQ^times)^4$. Since $-C^(-1) < 0$, $q = 2$ is impossible.
  - If $-C^(-1) = beta^q$ for an odd prime $q divides d$, then $C = (-beta^(-1))^q = c_0^q$ with $c_0 in QQ_(>0)$. Since $C = 2^(k_0) 3^(ell_0) m in ZZ_(>0)$, every $p$-adic valuation satisfies $q v_p(c_0) = v_p(C) >= 0$, so $c_0 in ZZ_(>0)$; as $gcd(m, 6) = 1$, this forces $q divides k_0$, $q divides ell_0$, and $m = c^q$. Together with $q divides d = gcd(a_1, a_2, b_2)$, every $(k, ell) in Lambda$ satisfies $q divides k$ and $q divides ell$, i.e., $Lambda subset.eq A_q$.
  - If $4 divides d$ and $-C^(-1) = -4 beta^4$, then $C = 4 c_0^4$ with $c_0 = (2 |beta|)^(-1) in QQ_(>0)$. For odd $p$, $4 v_p(c_0) = v_p(C) >= 0$, while for $p = 2$, $4 v_2(c_0) = k_0 - 2 >= -2$ implies $v_2(c_0) >= 0$. Hence $c_0 in ZZ_(>0)$, forcing $k_0 equiv 2 (mod 4)$, $4 divides ell_0$, and $m = c^4$. With $4 divides d = gcd(a_1, a_2, b_2)$, every $(k, ell) in Lambda$ lies in $A_4$. $square$

*Remark (Nonrectangular examples and factor groupings).* Note that Theorem 4 classifies *which cosets* admit a factorization (a single coset such as $1 + Z^(15)$ can admit several distinct factor groupings, e.g., cube and fifth-power factors). For example, the nonrectangular index-$18$ sublattice $L = ZZ(6, 0) + ZZ(3, 3)$ has HNF parameters $(a_1, a_2, b_2) = (6, 3, 3)$ and $d = 3$, so $(k_0, ell_0) + L$ factorizes iff $3 divides k_0, 3 divides ell_0$ and $m = c^3$ (i.e., $Lambda subset.eq A_3$). By contrast, the nonrectangular index-$3$ coset $L' = ZZ(3, 0) + ZZ(1, 1)$ ($k equiv ell (mod 3)$) has $d = gcd(3, 1, 1) = 1$ and never factorizes for any $m$.

For instance, $m = c^(12)$ ($c > 1$, $gcd(c, 6) = 1$) simultaneously triggers $A_4$ and $A_3$, covering $1/16 + 1/9 - 1/144 = 24/144 = 1/6$ of the $12 times 12$ uniform grid before any primes are chosen. However, under the weighted measures $mu$ of Theorems 1–3, these algebraic classes carry *zero* (or negligible) measure.

*Lemma 5 (Exact Discrete-Log Alignment and Origin-Safe Peeling).*
1. *(Fourth-power absorption at $r = 2$):* Every $(k, ell) in A_4$ satisfies $k + 3 ell equiv 2 (mod 4)$. When $5 divides.not c$, $c^4 equiv 1 (mod 5)$, so $C_5 = {k + 3 ell equiv 2 (mod 4)} supset.eq A_4$; when $5 divides c$, $C_5 = emptyset$ and we align the zeroed mod-$4$ line of $mu_2$ to ${k + 3 ell equiv 2 (mod 4)}$. In both cases, $mu_2 (C_5 union A_4) = mu_2 (C_17) = 0$.
2. *(Odd-prime absorption at $q >= 3$):* Suppose $q >= 3$ is an odd prime and $p > 3$ is a deleted prime in $mu_q$ satisfying $q divides (p - 1)$ and $v_q(e_p) = v_q(p - 1)$ (note no restriction on $q^2 divides.not p - 1$ is needed). If $p divides c$, $C_p = emptyset$ and we translate $L_(p, q)$ to pass through $(0, 0) in FF_q^2$. If $p divides.not c$, let $g$ be a primitive root modulo $p$ with $2 equiv g^a$, $3 equiv g^b$, $c equiv g^s$, $-1 equiv g^((p-1)/2) (mod p)$. Then $2^k 3^ell c^q equiv -1 (mod p)$ becomes $a k + b ell + q s equiv (p - 1)/2 (mod p - 1)$. Since $q$ is odd, $q divides (p - 1)/2$, so reducing modulo $q$ yields $a k + b ell equiv 0 (mod q)$. Because $v_q(e_p) = v_q(p - 1)$, $q divides.not (p - 1)/e_p = gcd(a, b, p - 1)$, so $(a, b) != (0, 0) (mod q)$ and the congruence defines the mod-$q$ line $L_(p, q)$ through $(0, 0) = A_q$. Deleting $L_(p, q)$ therefore gives $mu_q (C_p union A_q) = 0$.
3. *(Origin-safe peeling):* For any odd prime $q >= 5$ peeled at $j = 1$ in Lemma 4, $< q$ lines in $FF_q^2$ leave at least $q$ uncovered points; avoiding $(0, 0) = A_q$ as well still leaves at least $q - 1 >= 1$ valid points, and bottom-up lifting preserves $(k, ell) != (0, 0) (mod q)$.

*Corollary 4 (All Finite Polynomial-Coset Hybrid Covers).* Fix any admissible integer $m >= 1$ with $gcd(m, 6) = 1$, a finite prime pool $cal(S) subset.eq PP_(>3)$, and any finite family ${Lambda_i}_(i in I)$ of finite-index lattice cosets in $ZZ^2$, each admitting a nontrivial Laurent-polynomial factorization of $2^k 3^ell m + 1$ in the sense of Theorem 4. If any one of the following holds:
1. $"lcm"_(p in cal(S)) e_p divides N_19 = "lcm"(1, dots, 19) = 232792560$,
2. $max_(p in cal(S)) e_p <= 10000$ (for arbitrary period), or
3. $|cal(S)| <= 344$ (for arbitrary period and arbitrary orders; baseline union bound $|cal(S)| <= 323$),
then there exists a positive pair $(k_*, ell_*) in ZZ_(>0)^2$ such that $2^(k_*) 3^(ell_*) m + 1$ is divisible by no prime in $cal(S) union {2, 3\}$ and $(k_*, ell_*) in.not union_(i in I) Lambda_i$.

*Proof of Corollary 4.* By Theorem 4, each $Lambda_i$ lies inside $A_4$ (with $m = c^4$) or $A_q$ for some odd prime $q$ (with $m = c^q$).
- *Transfer for $m = 1$:* Suppose first $m = 1$. For each $Lambda_i$, pick one qualifying exponent $e_i in {q_i, 4}$ from Theorem 4, let $D = "lcm"(1, e_1, e_2, dots)$ (with $D = 1$ if $I = emptyset$), and set $b = 1 + 6 product_(p in cal(S)) p$ and $m' = b^D > 1$. Then $gcd(m', 6) = 1$, $m'$ satisfies every required power condition for all $Lambda_i$, and $m' equiv 1 (mod p)$ for every $p in cal(S)$. Any positive pair $(k_*, ell_*)$ escaping $cal(S)$ and all $Lambda_i$ for $m'$ also escapes every $p in cal(S)$ and all $Lambda_i$ for $m = 1$. Thus we may assume $m > 1$, so only finitely many odd primes $q$ can satisfy $m = c^q$.

Now we verify each regime for $m > 1$:
- *(Extension of Theorem 1, $N_19$):* By Lemma 5(1)–(2) (`checkHybrid19` in `Period19.lean`), $mu_2(A_4) = 0$ and every deleted prime at $q in {3, 5, 7, 11, 13, 17, 19}$ satisfies $v_q(e_p) = v_q(p - 1)$, so $mu(A_q) = 0$ for all $q <= 19$. For the finitely many odd primes $q >= 23$ with $m = c^q$, $gcd(q, N_19) = 1$, so appending the CRT factor $mu_q = delta_((1, 1))$ on $FF_q^2$ sets $mu(A_q) = 0$ without altering any prime weight. The exact bound $71495179 / 119439360 < 1$ holds unchanged.
- *(Extension of Theorem 2, $e_p <= 10000$):* Every deleted prime at $q in {3, 5, 7, 11, 13, 17, 19, 23, 29, 31}$ satisfies $v_q(e_p) = v_q(p - 1)$, and every peeled odd prime $(q, 1)$ satisfies $q >= 37$ (`checkHybrid2` in `OrderCap10000.lean`), leaving $>= q - 1 >= 36$ points outside $A_q$. For primes peeled at level one, retain the origin-safe choices from Lemma 5 throughout lifting. For odd primes $q$ absent from the original pool period, append $mu_q = delta_((1, 1))$. This keeps $mu(A_q) = 0$ for all $q$ and $mu_2(A_4) = 0$, leaving the bound $183441121 / 203212800 < 1$ unchanged.
- *(Extension of Theorem 3, $|cal(S)| >= 345$):* All $372$ odd primes $q <= 10000$ in `strat3` have a deleted prime with $v_q(e_p) = v_q(p - 1)$ (`checkHybrid3` in `OrderCap10000.lean`), giving $mu(A_q) = 0$ alongside $mu(A_3) = mu(A_4) = 0$. For the remaining $855$ odd primes $5 <= q <= 10000$ not in `strat3`, $mu_q$ is uniform on $FF_q^2$, so $mu(A_q) = 1/q^2 <= (floor(10^9 slash q^2) + 1)/10^9$, summing to at most $79189 / 10^9$. For all odd primes $q > 10000$, telescoping over odd integers $2n + 1 >= 10001$ yields
  $ sum_(q > 10000) 1 / q^2 <= sum_(n = 5000)^infinity 1 / (2n + 1)^2 < 1 / 2 sum_(n = 5000)^infinity (1 / (2n) - 1 / (2n + 2)) = 1 / (20000) = 50000 / 10^9. $
  Hence all admissible binomial algebraic classes together contribute at most $129189 / 10^9 approx 0.0001292$. Adding this full hybrid allowance to the $323$-prime union bound gives $"topSum3" + 129189 / 10^9 approx 0.9999506 < 1$ (`checkHybrid3`), while adding it to the product-measure overlap bound for *any* $344$ primes gives at most $0.9997101754 < 1$ across all $(k_A, k_B, k_C)$ allocations (`checkOverlap345` / `min_primes_345_certificate`). Hence any hybrid covering system still requires at least $345$ distinct primes. $square$

*Corollary 5 (Positive Escape Density and Stability under Affine Lines).* Under the hypotheses of Corollary 4, let $M$ be any positive common multiple of ${e_p : p in cal(S)}$ and ${[ZZ^2 : L_i] : i in I}$. Then the set of positive escaping pairs contains a full residue class $(k_*, ell_*) + M ZZ_(>= 0)^2$, which has natural density $1/M^2 > 0$ in ${1, dots, T}^2$. Even if the hybrid cover is further augmented by finitely many $1$-dimensional affine lattice lines and finitely many individual pairs, the surviving pairs still have lower natural density at least $1/M^2 > 0$. (This density measures escape from the prescribed finite cover and makes no assertion about how often surviving values are prime.)

*Proof of Corollary 5.* For each $p in cal(S)$, $2^M equiv 3^M equiv 1 (mod p)$, so divisibility $p divides 2^k 3^ell m + 1$ depends only on $(k, ell) (mod M)$. For each coset $Lambda_i = t_i + L_i$, Lagrange's theorem gives $M ZZ^2 subset.eq L_i$, so membership $(k, ell) in Lambda_i$ also depends only on $(k, ell) (mod M)$. Therefore, for any escaping pair $(k_*, ell_*) in ZZ_(>0)^2$ supplied by Corollary 4, every positive pair $(k, ell) equiv (k_*, ell_*) (mod M)$ escapes $cal(S) union {2, 3}$ and every $Lambda_i$; in expanding squares ${1, dots, T}^2$, these pairs have natural density $1 / M^2 > 0$. Any finite union of $1$-dimensional affine lattice lines and individual points intersects ${1, dots, T}^2$ in $O(T)$ points, leaving lower natural density at least $1 / M^2 > 0$. $square$

= Additional Computational Order-Cap Results (Outside Reviewed Commits)

Separate pure-cover computations (conducted outside commit `63cd9b1` and outside the publicly reviewed scope) report stronger obstructions for *pure* prime covering systems using the accompanying combined-screen Python data:

- *Order cap $e_p <= 15000$ (plain union bound):* Factoring $g_d = gcd(2^d - 1, 3^d - 1)$ for $1 <= d <= 15000$ yields $2671$ primes. Two rounds of safe peeling leave $792$ primes, with product-measure union bound
  $ sum_(p in cal(S)) mu(C_p) <= 420026718015391 / 421071146496000 approx 0.997520 < 1. $
- *Order cap $e_p <= 20000$ (product-measure overlap bound):* Factoring $g_d$ for $1 <= d <= 20000$ yields $3469$ primes; two rounds of safe peeling leave $950$ primes with union bound $407696227786387 / 402763705344000 approx 1.012247$ (so `combined_screen.py` reports `OrderCap_20000_complete` as surviving all four baseline screens). Because each Lemma 4 peeling lift acts within a single prime coordinate $r$, coordinate independence is preserved. Pairing $p = 71$ ($e_71 = 35$, weight $1/35$) with the $163$ positive-weight primes whose *orders* are coprime to $35$ from the $479$-survivor subset of the $10000$ pool (verified by `../combined-screen/verify_overlap_pools.py` to meet all $21$ peeling thresholds internally, sum $12066617 / 26611200$) subtracts $12066617 / 931392000$, lowering the bound to $402478236463843 / 402763705344000 approx 0.999291 < 1$; applying the full $\{2, 3\} | \{>= 5\}$ bipartition on that same $479$-survivor subset lowers it further to $0.996453 < 1$.
- *$41$-smooth orders up to $100000$ (product-measure overlap bound):* On the $1964$ primes with $41$-smooth $e_p <= 100000$ (`combined_screen.py` union bound $8576281624411604657 / 8537331916713600000 approx 1.004562$, baseline `SURVIVES ALL 4`), pairing $p = 71$ ($1/35$) with $\{13, 37, 97\}$ (weights $1/12 + 1/24 + 1/24 = 1/6$) subtracts $1/210$ to give $8535627662903444657 / 8537331916713600000 approx 0.999800 < 1$; the $\{2, 3\} | \{>= 5\}$ bipartition on the $479$-survivor subset gives $0.988768 < 1$. Both pool overlap reductions are independently reproduced by `../combined-screen/verify_overlap_pools.py`.

Subject to the Python `combined_screen.py` completeness sweep and the covering, peeling, and independence arguments in this manuscript, these computations exclude any pure covering system inside those pools. They use exact rational arithmetic, have not been formalized in Lean, and await independent review. The hybrid-cover extensions above continue to use the $10000$ cap.

= Verification and Reproduction

The finite numerical ingredients of Theorems 1–2 and the $324$-prime baseline of Theorem 3 were publicly reviewed at commit `63cd9b1` (`https://erdosproblemaday.com/submission/2uz8xd`). Added after that public review are `checkAllSlopes` (`all_slopes_certificate` for Lemma 3), the product-measure overlap certificate `checkOverlap345` (`min_primes_345_certificate` upgrading $|cal(S)| >= 324$ to $|cal(S)| >= 345$ for both pure and hybrid covers), Theorem 4, Corollaries 4–5, and the separate Python computations at $15000$ and $20000$ above.

The numerical certificates use standalone Python (`gmpy2` + `sympy`) checks, a deterministic Lean generator (`gen_lean.py`), and compiled Lean 4.19.0 certificates (`native_decide`, depending only on standard Lean axioms `[propext, Lean.ofReduceBool, Quot.sound]`):
- `verify_period19.py`: Factors $G_19$ completely ($322$ primes), checks $N_17$, Theorem 1 ($N_19$), and Corollary 4 alignment.
- `verify_order_cap_and_min_primes.py`: Enumerates and certifies completeness of all $1859$ primes with $e_p <= 10000$, checks all $3$ safe peeling rounds, Theorems 2–3, the $345$-prime overlap upgrade (`|A|=19`, `|B|=42`, `|C|=376`, worst `K=344` allocation `(18, 25, 301)`), and Corollary 4.
- `gen_lean.py`: Deterministically generates `Period19.lean` and `OrderCap10000.lean` from `period19_data.json` and `order_cap_10000_data.json`.
- `Period19.lean`: Lean 4.19.0 certificate for Theorem 1 (`gcd_exact`, `period19_certificate`), Corollary 4 (`checkHybrid19`), and `all_slopes_certificate`.
- `OrderCap10000.lean`: Lean 4.19.0 certificate for completeness ($1 <= d <= 10000$), `checkAllSlopes` (`all_slopes_certificate`), Theorems 2–3 (`order_cap_and_min_primes_certificate`), the $345$-prime overlap bound `checkOverlap345` (`min_primes_345_certificate`), and Corollary 4 (`checkHybrid2`, `checkHybrid3`).
- `../combined-screen/verify_overlap_pools.py`: Standalone Python verifier for the separate $e_p <= 20000$ and $41$-smooth overlap exclusions on `combined_screen_results.json`.

Run in this directory:
```sh
uv run --with gmpy2 --with sympy python3 verify_period19.py
uv run --with gmpy2 --with sympy python3 verify_order_cap_and_min_primes.py
python3 gen_lean.py
lean Period19.lean
lean OrderCap10000.lean
python3 ../combined-screen/verify_overlap_pools.py
typst compile paper.typ paper.pdf
```

= References

1. P. Erdős, *Erdős Problem \#203*, `https://www.erdosproblems.com/203`.
2. B. Hough, *Solution of the minimum modulus problem for covering systems*, Ann. of Math. (2) *181* (2015), 361–382 (`https://arxiv.org/abs/1307.0874`).
3. P. Balister, B. Bollobás, R. Morris, J. Sahasrabudhe, and M. Tiba, *On the Erdős covering problem: the density of the uncovered set*, Invent. Math. *228* (2022), 377–414 (`https://arxiv.org/abs/1811.03547`).
4. F. Majchrzak, *Erdős Problem \#203: a complete prime pool and finite-period certificate at common order 2,560,718,160*, Zenodo record v2.0.0 (11 November 2026), `https://doi.org/10.5281/zenodo.24140115`.
5. Veljanoski, *erdos203* repository README, `https://github.com/veljjanoski/erdos203#setup`.
6. Independent public referee report on the initial $r$-primary note (commit `63cd9b1`), *erdosproblemaday.com*, `https://erdosproblemaday.com/submission/2uz8xd`.
