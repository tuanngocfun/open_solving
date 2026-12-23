# Independent all-index period census and mandatory-overlap obstruction

## Scope
Pure finite periodic cover, no bound on p or index. For fixed period L, every selected prime $p>3$ must satisfy $e(p)\mid L$, where $e=\operatorname{lcm}(\operatorname{ord}_p(2),\operatorname{ord}_p(3))$. Thus candidate pool is the prime support of $G_L=\gcd(2^L-1,3^L-1)$. Each row is empty or one fibre of the surjective character map from $(\mathbb{Z}/L\mathbb{Z})^2$ to its cyclic image of order $e$. We may add hypothetical valid nonempty rows for absent/empty candidates; coverage can only increase. These are finite-period obstructions only, not the original Erdős question.

## Independent completeness and primality
census.py discovers factors via divisor-ordered GCD splitting and SymPy factorint; verification is separate exact standard-library arithmetic. For each L, the recorded distinct primes are all $<2^{64}$ (maximum 1,921,921 across these ten pools), so deterministic seven-base Miller–Rabin is valid. No reliance on a probable-prime result beyond that range. A Pocklington recursive verifier is included for potential larger primes, not needed here. Each $p$ divides $G_L$, $e\mid L$, $e\mid p-1$, modular powers of 2,3 at e are one, and each proper divisor is tested for joint minimality. Divide out each distinct prime to exhaustion; residual $G_L=1$. Hence exact completeness, including any arbitrarily large prime that might have divided G_L. The census log records prime count, maximum p and G_L bit length.

## Exact previous core overlap
On $(\mathbb{Z}/M\mathbb{Z})^2$ construct all character-fibre masks by direct modular multiplication recurrence, and fix the first target to unity by global translation (all possible nonempty targets are translates). Remaining targets exhaustive. Core (5,7,13) has M=12, 72 leaves, max covered=62/144=31/72; core (+19) M=36,1296 leaves, max=618/1296=103/216. p23 has order11 coprime to M, so its fibre is independent of the core union by CRT. Subtracting union mass from sum of individual densities gives exactly 43/396 and 145/1188 respectively. All five W37 claimed deficits independently reproduced, with complete ten-pool census. See overlap_initial.log.

## New stronger Hunter extension
For each $p$ and prime $q\mid e$, write $(a,b)$ for its primitive normal over $\mathbb{F}_q$, normalized to $(1,k)$ if $2^{e/q}\ne1$ with $k=\log_{2^{e/q}}(3^{e/q})$, or $(0,1)$ otherwise. This is the reduction modulo q of a normal for the cyclic-character component at $q^{v(e)}$. For two candidate primes p,r with orders e,f, their joint character map is onto $C_e\times C_f$ if all shared prime factors q of e,f have nonzero determinant of their normalized normals modulo q. Proof: in each shared q-component, the two normalized coefficient vectors are invertible over $\mathbb{Z}/q^{\max(v_q(e),v_q(f))}\mathbb{Z}$ since determinant is a unit, extending coefficients at smaller depth arbitrarily. Therefore any two target congruences can be solved. For unshared factors individual primitiveness gives onto. CRT combines components independently. Uniform Haar on the torus pushes forward to uniform product. Thus every pair of nonempty fibres intersects with exact density $1/(ef)$. A non-surjective pair is assigned lower intersection zero (conservative).

Starting with exact core union bound $U_0$, greedily add each remaining row C linked to one previously included row A. Then $u(U\cup C)=u(U)+u(C)-u(U\cap C)\le u(U)+1/e_C-u(A\cap C)$. Chosen edge lower bound is valid uniformly across all offsets. Maximizing edge weight over current set is merely a heuristic for savings; validity holds regardless of choice. Sum individual densities less exact initial core debt and all selected edge weights is a valid upper coverage bound, with no double subtraction because each debit is charged only while adding a new row. Starting without an initial core gives standard Hunter spanning-tree inequality. Every row including absent rows is augmented first as explained. No assumption on independence among more than two rows, no averaging over m. Exact Fraction script hunter.py and output hunter.log.

The new bound is $<1$ for every W37 survivor, including L=720720 with a narrow but strictly positive exact margin. This uses standard Hunter inequality, not a literature novelty claim; novelty of these numeric finite-period certificates relative to external submissions not established.

|L|pure coverage upper|deficit|
|---:|---:|---:|
|1081080|4629943/4989600|359657/4989600|
|166320|235643/249480|13837/249480|
|277200|2372/2475|103/2475|
|360360|195799/216216|20417/216216|
|480480|6321349/7207200|885851/7207200|
|540540|28324427/32432400|4107973/32432400|
|600600|14784239/18018000|3233761/18018000|
|720720|194497/196560|2063/196560|
|864864|31199657/38054016|6854359/38054016|
|960960|5636959/6406400|769441/6406400|
