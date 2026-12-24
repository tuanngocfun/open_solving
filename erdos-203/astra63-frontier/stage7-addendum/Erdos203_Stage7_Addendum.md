# Stage-7 Whole-Stage Replacement Addendum: Noncube $P^+(e_p) \ge 11$ Witness for Erdős Problem #203

> **Erratum:** See [the fifth-power puncture correction](erratum/PUNCTURE_ERRATUM.md). The theorem is unchanged; the certified noncube-hybrid total is 0.9982954446… < 1. The original pure-cover calculation is unchanged. The text below is retained as the historical addendum.

**Status:** Standalone post-`v9` addendum prepared for independent audit (separate from `v9` at commit [a199917](https://github.com/tuanngocfun/open_solving/commit/a199917f681b88b694f44e266bd4d7fb02974ae7) and pending Erdős Problem a Day submission `RRSNZQ`). This note does **not** exclude the full index-$\le 2$ family and does **not** resolve Erdős Problem #203.

## 1. Main Statement

Let $\mathcal{P}$ be the finite set of fixed primes $p > 3$ in either a finite pure cover or a finite cover in the specified polynomial-coset hybrid model of Definition 1.1 of the [v9 preprint](https://github.com/tuanngocfun/open_solving/blob/a199917f681b88b694f44e266bd4d7fb02974ae7/erdos-203/preprint/Erdos203_Preprint_v9_ORCID.pdf). Write $e_p = \vert{}\langle 2, 3 \rangle \le \mathbb{F}_p^\times\vert{}$, $i_p = (p-1)/e_p$, and $P^+(e)$ for the largest prime factor of $e > 1$ (with $P^+(1)=1$).

> **Theorem (Stage-7 witness obstruction, noncube branch).**
>
> In every finite pure cover, and in every finite cover in the specified polynomial-coset hybrid model with **noncube** $m$, if $i_p \le 2$ for every $p \in \mathcal{P}$, then $\mathcal{P}$ must contain $73$, $97$, or at least one even-order index-two prime $p$ ($p \equiv 1 \pmod{24}$, $12 \mid e_p$) with $P^+(e_p) \ge 11$. There is no upper cap on $e_p$ or $\vert{}\mathcal{P}\vert{}$.

This strengthens the noncube branch of Corollary 1.4 in `v9` (which required $73$, $97$, or an even-order index-two prime with $P^+(e_p) \ge 7$) by replacing the entire stage-$7$ additive charge of the pinned `odd-index-two` certificate while keeping all higher stages ($q > 7$), the stage-$5$ replacement, and the infinite suffix untouched.

## 2. Exact Ledger, Isolated Stage-7 Removal, and Give-Back

We start from the verified `v9` stage-$5$-replacement noncube bound at commit [864d38c](https://github.com/tuanngocfun/open_solving/tree/864d38c4b5d4aba00b87083fc60b0355553af595/erdos-203/astra63-frontier/stages-five-seven):

```math
B_{\mathrm{start}} = \frac{84806890917763878598331}{85030560000000000000000} \approx 0.9973695447585418,
```

which already permits all $`\{2,3\}`$-smooth even-order index-two primes other than $`\{73, 97\}`$ and all even-order index-two primes with $P^+(e_p) = 5$.

### 2.1 Isolating the old stage-7 additive term (no double subtraction)

In the pinned C++ wheel verifier [wheel\_index2odd.cpp](https://github.com/tuanngocfun/open_solving/blob/13c5121640b8c70d084457a81f96539b05deb54c/erdos-203/astra63-frontier/odd-index-two/wheel_index2odd.cpp) (lines 355 and 396–399), the interval accumulators `known`, `cross`, and `both` are initialized once before the stage loop and updated cumulatively (`+=`), with `head = known + cross + both`. Because interval addition adds upper endpoints verbatim, the exact isolated additive upper bound contributed by stage $q=7$ alone (covering known pairs, cross terms, and wheel-complement `both` terms at $q=7$) is the difference of the upper endpoints at $q=7$ and $q=5$ in `ban-three.log` (SHA-256 `42c1d3c248499d2a0bdfa3084eecf67edcaffb713c42910c64a8dece85b88146`):

```math
\mathrm{head}_7^{\mathrm{iso}} = \frac{2075167015778506 - 1381971486672195}{10^{16}} = \frac{693195529106311}{10^{16}} = 0.0693195529106311.
```

No stage-$5$ contribution is removed a second time. (Note: an earlier internal draft reported $0.914634887$ by mistakenly subtracting the cumulative `head` at $q=7$; that figure is withdrawn.)

### 2.2 Uniform restoration of old stage-7 known-pair deductions

In the `odd-index-two` certificate, the stage-$7$ known-pair table contains $43$ charged rows ($42$ full-order and $1$ odd-order index-two, excluding the measure-zero row $p=71$). Using the exact BBMST stage-$7$ prefactor $\frac{1}{4\delta_7(1-\delta_7)} = \frac{2500}{1539}$ (with $\delta_7 = 19/100$) and the old conditional trigger multiplier $1 + \frac{13}{36}b$ (where $\frac{13}{36} = (7/6)^2 - 1$, $b = 1$ if $5$ divides either order and $1/4$ otherwise), the four off-anchor deduction totals at stage $7$ are:

* $J_7 = \frac{341}{2639385} \approx 0.0001291968$,

* $U_7 = \frac{85968887624725901}{21458306048377282560} \approx 0.0040063222$,

* $H_7 = \frac{5392401532949}{950357233576800} \approx 0.0056740785$,

* $V_7 = \frac{25}{133025004} \approx 1.879346 \times 10^{-7}$.

Across all $124{,}416$ mod-$144$ anchor configurations, $2y \le x \le 11080$, and the global deductions in the old certificate are downward-rounded sums over stages. Restoring the uniform upper bound

```math
G_7 = \frac{11080}{20736}(J_7 + V_7) + U_7 + H_7 = \frac{1046042596855454209}{107291530241886412800} \approx 0.0097495356296734
```

before maximizing over offsets is therefore strictly conservative and leaves the stage-$5$ restoration intact. The strict allowance available for the entire replacement stage-$7$ cap is:

```math
\mathrm{Budget}_7 = 1 - B_{\mathrm{start}} + \mathrm{head}_7^{\mathrm{iso}} - G_7 = \frac{1042747481046625484765253906107}{16764301600294752000000000000000} \approx 0.0622004725224158.
```

## 3. Preservation of Downstream Stages ($q > 7$) and Reference Law

Replacing the stage-$7$ upper-bound charge does **not** alter the stage-$7$ reference law or the stage-$5$ kernel:

1. **Unchanged reference deletion for** $p=71$**:** Since $e_{71} = 35 = 5 \cdot 7$, the mod-$7$ line $C_{71,7}$ is erased from the stage-$7$ reference fibre **only** on the trigger event $`E_5 = \{X_5 \in C_{71,5}\}`$. No second line is erased from the reference fibre, and $p=71$ retains measure $0$ under the reference law (and all subsequent distorted laws).

2. **Conditional BBMST density cap** $\lambda_7 = 100/81$**:** Form the standard BBMST update at stage $7$ for the enlarged union of all stage-$7$ rows (full-order, odd-order index-two excluding $71$, and even-order index-two). For every fixed predecessor fibre $x_{<7}$, the updated stage-$7$ kernel preserves the predecessor marginal and satisfies the pointwise density bound

   ```math
   \frac{d\mu_7(\cdot \mid x_{<7})}{d\mu_7^{\mathrm{ref}}(\cdot \mid x_{<7})} \le \frac{1}{1-\delta_7} = \frac{100}{81} = \lambda_7
   ```

   **relative to the fixed local reference law** $\mu_7^{\mathrm{ref}}(\cdot \mid x_{<7})$ (not relative to the uniform law; the separate $7/6$ factor bounds the one-line deletion in $\mu_7^{\mathrm{ref}}$ relative to uniform on $E_5$).

3. **Unchanged downstream integration (**$q > 7$**):** Every stage $q > 7$ in the pinned certificate depends on stage $7$ only through the conditional cap $\lambda_7 = 100/81$, the unchanged trigger control ($\lambda_5/5 = 1/4$ when unconstrained at $5$), and the local primitive geometry at $q > 7$. None of those downstream bounds requires the old stage-$7$ pointwise density, so all stages $q > 7$ and the infinite suffix above $q=7$ remain valid verbatim.

## 4. Replacement Stage-7 Cap (No Anchor-Enumeration Variant)

We anchor the theorem on the simpler **`no anchor-enumeration`** variant (`exact predecessor` + 2-term Bonferroni `old.retained`), avoiding the $4$- and $5$-anchor bitmask enumeration (`free_anchor`) while retaining a clear margin of $\approx 0.001706$.

### 4.1 Finite census and exact $r$-adic predecessor intersections ($e_p \le 50{,}000$)

Enumerating all primes $p$ with $e_p \le 50{,}000$, $i_p \le 2$, $P^+(e_p) = 7$, and $p \ne 71$ (independently verified both prime-first and order-first) yields exactly $74$ **primes**:

* $42$ full-order primes ($i_p = 1$),

* $1$ odd-order index-two prime ($i_p = 2$, $2 \nmid e_p$, excluding $71$),

* $31$ even-order index-two primes ($i_p = 2$, $12 \mid e_p$).

For each ordered pair $(p, u)$ among these $74$ primes, write $S$, $W$, and $V$ for the exact reduced lists of prime-power congruences (each entry recording its modulus $m$) at the predecessor coordinates $r = 2, 3, 5$, respectively. At each $`r \in \{2, 3, 5\}`$, any pair of affine congruences at depths $M \ge N$ is either empty or a translate of its homogeneous intersection. Pivoting on the deeper primitive form $u_1 x + v_1 y \equiv 0 \pmod M$ and eliminating into the second form $u_2 x + v_2 y \equiv 0 \pmod N$ constrains the free variable to depth

```math
N' = \frac{N}{\gcd(N,\, u_1 v_2 - v_1 u_2)} = r^{\max(0,\, v_r(N) - v_r(\det))},
```

valid for all prime-power depths $M \ge N \ge 1$. Because the reduced system is triangular with $N' \le M$, its projection onto $(\mathbb{Z}/16\mathbb{Z})^2$ (at $r=2$) and $(\mathbb{Z}/9\mathbb{Z})^2$ (at $r=3$) has uniform lift multiplicity even when $M > 16$ or $M > 9$.

For each anchor $`a \in \{5, 7, 13, 17, 19, 37\}`$ whose character maps the projected homogeneous kernel $H \le (\mathbb{Z}/144\mathbb{Z})^2$ surjectively onto $\mathbb{Z}/e_a\mathbb{Z}$, every affine translate $z_0 + H$ hits the anchor coset with exact probability $1/e_a$, and any pair $(a, b)$ of usable anchors meets on $z_0 + H$ with probability at most $1/\vert{}(\phi_a, \phi_b)(H)\vert{}$. Taking the minimum of $1 - \sum_{a \in S} \frac{1}{e_a} + \sum_{a < b \in S} \frac{1}{\vert{}(\phi_a, \phi_b)(H)\vert{}}$ over subsets $S$ of usable anchors (`old.retained`) gives a uniform off-anchor survival bound $t \in (0, 1]$ valid for all offsets.

At coordinate $7$, let

* $h = \frac{19}{25}$ if $v_7(e_p) = v_7(e_u) = 1$ and $p, u$ have distinct mod-$7$ directions (and $h = 1$ otherwise),

* $g = (7/6)^j$, where $`j \in \{0, 1, 2\}`$ counts how many of $p, u$ share the erased mod-$7$ direction of $p=71$.

At coordinate $5$, define the trigger bound $c = \mathrm{density}_5(V)$ by $c = 1/4$ when $(p, u)$ imposes **no mod-**$5$ **constraint** ($5 \nmid e_p e_u$), $c = 1/5$ when $V$ consists of a single congruence transverse to $E_5$ mod $5$, and $c = 1$ otherwise (including when $V$ has two congruences forcing $(0,0) \bmod 5$). Applying $\lambda_5 = 5/4$ whenever $(p, u)$ carries at least one mod-$5$ constraint (written $\mathbf{1}_{5 \mid e_p e_u}$), each ordered pair $(p, u)$ contributes at most

```math
\frac{2500}{1539 \cdot 7^{v_7(e_p) + v_7(e_u)}} \cdot \frac{\lambda_5^{\mathbf{1}_{5 \mid e_p e_u}}}{\prod_{m \in S \cup W \cup V} m} \cdot t \cdot \bigl(h + (g - h)c\bigr),
```

taking the pointwise minimum with the relaxed predecessor bound. Summing over all $74^2 = 5{,}476$ ordered pairs gives the exact finite charge:

```math
C_7^{\mathrm{fin}} = \frac{127550203649153011837}{2288885978493576806400} \approx 0.0557258879855167.
```

### 4.2 Infinite smooth geometric tail ($e_p > 50{,}000$)

By the increment inequality $\frac{(\alpha + \beta - \delta_7)_+}{1 - \delta_7} \le \frac{(\alpha - \delta_7)_+}{1 - \delta_7} + \frac{\beta}{1 - \delta_7}$, every unlisted stage-$7$ prime ($e_p > 50{,}000$, $P^+(e_p) = 7$, $i_p \le 2$) increases the stage-$7$ charge by at most its distorted marginal times $\lambda_7 = 100/81$. Conservatively multiplying every unlisted row by $\lambda_5 \cdot \frac{7}{6} \cdot \lambda_7 = \frac{5}{4}\cdot\frac{7}{6}\cdot\frac{100}{81}$ and summing $1/e$ over **all** arithmetic order shapes $e = 2^a 3^b 5^c 7^d$ ($d \ge 1$) with at most one prime per $(i_p, e)$ gives three closed-form geometric series:

* **Full-order (**$i_p = 1$**,** $a \ge 1$**, excluding** $a \ge 3 \land b \ge 1$ **since** $24 \mid e \implies p \equiv 1 \pmod{24} \implies i_p \ge 2$**):** raw total $\frac{11}{8}\cdot\frac{5}{4}\cdot\frac{1}{6}$, minus $153$ shapes with $e \le 50{,}000$ (nominal tail $\approx 0.0011913738$).

* **Even-order index-two (**$i_p = 2$**,** $a \ge 2, b \ge 1$**):** raw total $\frac{1}{4}\cdot\frac{5}{4}\cdot\frac{1}{6}$, minus $112$ shapes with $e \le 50{,}000$ (nominal tail $\approx 0.0014419139$).

* **Odd-order index-two (**$i_p = 2$**,** $a = b = 0$**,** $c, d$ **both odd since** $5^c 7^d \equiv 11 \pmod{12}$**):** raw total $\frac{5}{24}\cdot\frac{7}{48}$, minus $5$ shapes with $e \le 50{,}000$ (nominal tail $\approx 0.0000155305$).

Multiplying the sum of the three nominal tails by $\frac{5}{4}\cdot\frac{7}{6}\cdot\frac{100}{81}$ gives:

```math
C_7^{\mathrm{tail}} = \frac{1246238322797}{261322719436800} \approx 0.0047689627808974.
```

### 4.3 Combined upper bound

Adding the finite replacement charge and smooth geometric tail yields:

```math
C_7^{\mathrm{rep}} = C_7^{\mathrm{fin}} + C_7^{\mathrm{tail}} \approx 0.0604948507664142 < \mathrm{Budget}_7 \approx 0.0622004725224158,
```

and the complete verified upper bound is:

```math
B_{\mathrm{total}} = B_{\mathrm{start}} - \mathrm{head}_7^{\mathrm{iso}} + G_7 + C_7^{\mathrm{rep}} = \frac{16735708042761116283494023437643}{16764301600294752000000000000000} \approx 0.9982943782439984 < 1,
```

with exact positive slack

```math
1 - B_{\mathrm{total}} = \frac{28593557533635716505976562357}{16764301600294752000000000000000} \approx 0.0017056217560016.
```

## 5. Hybrid Algebraic Punctures at $q = 5$, $q = 7$, and Simultaneously at $q = 5$ and $q = 7$

A noncube integer $m$ excludes the cube algebraic cell $3\mathbb{Z}^2$, so the $`\{2,3\}`$-base law is unchanged, but $m$ may still be a $5$-th power, a $7$-th power, or a $35$-th power (both $5\mathbb{Z}^2$ and $7\mathbb{Z}^2$ active simultaneously), as well as a $4$-th power (already absorbed by the locked $p=5$ anchor row). Because every fixed prime in our theorem has $`i_p \in \{1, 2\}`$, **every** mod-$5$ and mod-$7$ hit equation is **saturated** ($5 \nmid i_p$ and $7 \nmid i_p$), so its projected line passes through the origin $(0,0) \bmod q$.

We verify all three puncture regimes directly:

1. **Coordinate** $7$ **punctured (**$`\mathbb{F}_7^2 \setminus \{(0,0)\}`$**), fixed coordinate-**$5$ **fibre:**

   By CRT independence of coordinates $5$ and $7$ in the product reference law, the stage-$7$ fibre law depends on coordinate $5$ only through the indicator $\mathbf{1}_{E_5}$.

   * *Untriggered fibre (*$E_5^c$*):* Every active row of depth $7^j$ ($j \ge 1$) is saturated, so its punctured mass is $\frac{7^{1-j}}{8} = \frac{7}{8}\cdot 7^{-j} < 7^{-j}$. Let $X$ be the unpunctured nominal sum, $N$ the number of active depth-$1$ rows, and $\alpha = \alpha^{\mathrm{punc}}$ the punctured union mass. Since $\alpha \le X - N/56$ and $X \ge N/7$, we have $X^2 - 4\delta_7(\alpha - \delta_7) = (X^2 - \alpha^2) + (\alpha - 2\delta_7)^2 \ge X^2 - \alpha^2 \ge \frac{N}{56}(\frac{2N}{7} - \frac{N}{56}) = \frac{15}{64}\cdot\frac{N^2}{49}$. Writing $n_1, \dots, n_8$ for the counts of active depth-$1$ rows across the $8$ projective directions in $\mathbb{P}^1(\mathbb{F}_7)$, the number of ordered distinct-direction pairs is $2T = N^2 - \sum_{i=1}^8 n_i^2 \le \frac{7}{8}N^2$ by Cauchy–Schwarz. Hence the total reduction $\frac{6}{25}\cdot\frac{2T}{49} \le \frac{6}{25}\cdot\frac{7}{8}\cdot\frac{N^2}{49} = 0.21\cdot\frac{N^2}{49} \le \frac{15}{64}\cdot\frac{N^2}{49}\text{ (strict for }N>0\text{)}$ is paid in full, preserving $h = 19/25$ on all distinct-direction depth-$1$ pairs (while tail marginals satisfy $\frac{7}{8}\cdot 7^{-d} < 7^{-d}$).

   * *Triggered fibre (*$E_5$*):* Because $p=71$ has $i_{71} = 2$ ($7 \nmid i_{71}$), its erased mod-$7$ line $C_{71,7}$ is saturated and **already contains the punctured origin** $(0,0) \bmod 7$. Erasing $C_{71,7}$ therefore produces the exact same $42$-point reference law on $\mathbb{F}_7^2 \setminus C_{71,7}$ as in the unpunctured case, so the triggered endpoint factor $g = (7/6)^j$ holds verbatim.

2. **Coordinate** $5$ **punctured (**$`\mathbb{F}_5^2 \setminus \{(0,0)\}`$**):**

   Every active mod-$5$ hit equation—including the trigger $`E_5 = \{X_5 \in C_{71,5}\}`$—is saturated and passes through $(0,0) \bmod 5$:

   * If $(p, u)$ imposes no mod-$5$ constraint ($5 \nmid e_p e_u$): $\mu_5^{\mathrm{punc}}(E_5) = \frac{4}{24} = \frac{1}{6} < \frac{1}{5}$, so $\mu_5(E_5) \le \frac{5}{4}\cdot\frac{1}{6} = \frac{5}{24} < \frac{1}{4} = 1/4$.

   * If $V$ is a single equation of depth $5^c$: $\mu_5^{\mathrm{punc}}(V) = \frac{5^{1-c}}{6} < 5^{-c}$. If $V$ is transverse to $E_5$ mod $5$, their mod-$5$ lines intersect only at $(0,0)$, so $\mu_5^{\mathrm{punc}}(V \cap E_5) = 0 < \frac{1}{5}\cdot 5^{-c}$. If $V$ is parallel to $E_5$ mod $5$, then $\mathrm{density}_5(V) = 1$ and $\mu_5(V \cap E_5) \le \mu_5(V) \le \frac{5}{4}\cdot 5^{-c}$.

   * If $V$ has two equations (either transverse mod $5$, or parallel mod $5$ with exact triangular reduction constraining the free variable mod $5$): the mod-$5$ projection of $V$ is $`\{(0,0)\}`$, which is deleted, so $\mu_5^{\mathrm{punc}}(V) = \mu_5^{\mathrm{punc}}(V \cap E_5) = 0$.

3. **Simultaneous puncture at both** $q = 5$ **and** $q = 7$ **(**$35$**-th power** $m$**):**

   For every ordered pair $(p, u)$, we have $`g \in \{1, 7/6, 49/36\} \ge 1 \ge h \in \{19/25, 1\}`$, so $g - h \ge 0$ unconditionally. Integrating the stage-$7$ fibre bound $h + (g - h)\mathbf{1}_{E_5}$ over the stage-$5$ law gives

   ```math
   \mathbb{E}_{\mu_5}\!\bigl[\mathbf{1}_V\bigl(h + (g - h)\mathbf{1}_{E_5}\bigr)\bigr] = h\,\mu_5(V) + (g - h)\,\mu_5(V \cap E_5).
   ```

   Because both coefficients $h > 0$ and $g - h \ge 0$ are nonnegative, and by (2) both $\mu_5(V)$ and $\mu_5(V \cap E_5)$ under the punctured mod-$5$ law are bounded above by their unpunctured majorants, the finite bound $z \cdot t \cdot (h + (g-h)c)$ and the tail bound hold uniformly whether $5$ alone, $7$ alone, or **both** $5$ **and** $7$ **simultaneously** are punctured.

## 6. Deterministic Replay & Audit Controls

From the extracted review bundle `Erdos203_Stage7_Corrected_Review.zip` (SHA-256 `3c9a6ac9684e0ac119a4da493e49ac4e35156f649e9b4b440b99dd2c6f15fc3e`; Python 3.10+, standard library only):

```
sh replay.sh


```

The replay verifies the SHA-256 of `baseline/ban-three.log`, confirms the exact rational ledger above, and checks four negative controls:

* **Withdrawn double-subtraction control:** subtracting cumulative `head` at $q=7$ reproduces the erroneous `0.9146348868` and is explicitly flagged.

* **Coarse control (no transversality or trigger split):** fails at `1.1755933559 > 1`.

* **Transverse-only control (no exact** $r$**-adic predecessor intersections or anchor cut):** fails at `1.0528320355 > 1`.

* **Anchor-only control (exact anchor subsets without** $r$**-adic predecessor refinement):** fails at `> 1`.

### Summary Table

| Component | Exact Rational | Decimal | 
| ----- | ----- | ----- | 
| `v9` stage-5 noncube start ($B_{\mathrm{start}}$) | `84806890917763878598331 / 85030560000000000000000` | `0.997369545` | 
| Isolated old stage-7 head ($\mathrm{head}_7^{\mathrm{iso}}$) | `693195529106311 / 10000000000000000` | `0.069319553` | 
| Uniform stage-7 give-back ($G_7$) | `1046042596855454209 / 107291530241886412800` | `0.009749536` | 
| Strict stage-7 allowance ($\mathrm{Budget}_7$) | `1042747481046625484765253906107 / 16764301600294752000000000000000` | `0.062200473` | 
| Finite replacement ($74$ primes, no anchor enum) | `127550203649153011837 / 2288885978493576806400` | `0.055725888` | 
| Smooth geometric tail ($e > 50{,}000$, $3$ families) | `1246238322797 / 261322719436800` | `0.004768963` | 
| **Final total (**$B_{\mathrm{total}}$**)** | **`16735708042761116283494023437643 / 16764301600294752000000000000000`** | **`0.998294378`** | 
| **Positive slack (**$1 - B_{\mathrm{total}}$**)** | **`28593557533635716505976562357 / 16764301600294752000000000000000`** | **`0.001705622`** |
