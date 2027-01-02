# W97 peer: compact AMO projection proof and actual dimension estimates

**SCOPED PASS for encoding mathematics, HOLD as a new certificate or solver claim.** Plain sequential AMO solves the reported clause explosion but itself breaches the 20,000-variable cap near the published experimental frontier. A block/commander or binary implication formulation is a better next experiment under the current checker caps.

## 1. Proof of the sequential encoding

For ordered distinct residue-choice variables $x_1,\dots,x_n$, $n\ge2$, introduce $n-1$ auxiliary prefix flags $s_1,\dots,s_{n-1}$. Include:

- $\neg x_1\lor s_1$;
- for $i=2,\dots,n-1$: $\neg x_i\lor s_i$, $\neg s_{i-1}\lor s_i$, and $\neg x_i\lor\neg s_{i-1}$;
- $\neg x_n\lor\neg s_{n-1}$.

If two input variables $x_i,x_j$ are true, with $i<j$, the first forces $s_i$ true (and $i<n$). The chain forces $s_{j-1}$ true, contradicting the clause from $x_j$. Conversely, any input with at most one true can be extended by $s_i=\bigvee_{k=1}^{i} x_k$, satisfying every clause. Hence the projection onto the original choices is exactly AMO; no ALO constraint is imposed. For $n=0,1$ emit no clauses or auxiliaries. For $n\ge2$, count $n-1$ auxiliary variables and $3n-4$ clauses, versus $n(n-1)/2$ pairwise clauses. A small-group hybrid chooses pairwise for $n\le5$, sequential otherwise.

This establishes mathematical equivalence of AMO alone. The full restricted-point CNF must still be constructed from the authenticated complete arithmetic prime pool and canonical residue mapping. Fresh auxiliary IDs must not alias original choices or another prime's auxiliaries.

## 2. Two lower-auxiliary alternatives

**Binary implication AMO.** For $n\ge2$, assign each choice $x_i$ the fixed, distinct binary code of integer $i-1$ using $b=\lceil\log_2 n\rceil$ shared fresh Boolean variables. Emit $b$ implications per input: if $x_i$ is true, every code bit takes its prescribed sign. Two different true inputs conflict on a differing bit; none true allows every bit assignment; exactly one true admits its code. Thus the existential projection is exactly AMO. Counts: $b$ auxiliary variables, $nb$ clauses.

**Block8 AMO.** Partition the original inputs into consecutive blocks of at most eight. For $n\le8$ retain pairwise. Otherwise use pairwise AMO within each block, one fresh flag $y_j$ per block, and implication $x_i\implies y_j$ for the members of that block. Impose sequential AMO on the $g=\lceil n/8\rceil$ flags. Any two true inputs either violate local AMO or force two conflicting block flags. Conversely set block flags to the OR of inputs within each block, then extend sequential flags as above. This introduces $2g-1$ auxiliaries and $n+3g-4+\sum_j b_j(b_j-1)/2$ clauses. This is linear in $n$, but does not prove faster solver behavior.

## 3. Independent executable verification

`python -BO linear_amo.py /path/to/unpacked/W97` (standard library). With explicit exceptions rather than optimized-away assertions, all 165,859 combined input/auxiliary assignments passed: sequential 43,691; pairwise/sequential hybrid 43,071; binary 3,947; block size 3, 13,199; block size 8, 61,951. All five encodings checked every input pattern for $n=0,\dots,8$ (511 patterns each); block8 additionally checked $n=9,\dots,12$ (8,191 total input patterns), exercising nontrivial inter-block links. Exact clause and auxiliary-count formulas independently matched emitted encodings for $n=1,\dots,64$.

For each target period, independently counted distinct modular products $2^a3^b\bmod p$ rather than using the incoming CNF builder. Negation of inverse is a bijection on nonzero residues, so this gives exact bin counts. Counts use W97 deterministic seed procedure with seed 2026097, including $(0,0)$ then distinct RNG points. The complete arithmetic prime records were obtained by W97's arithmetic freeze; W97 M1 has separately verified those records. Sizes below are *deterministic seed prefixes*, not purported reproduction of the original undisclosed 328/371-step CEGAR traces. Each entry is total variables / original CNF clauses, including point coverage clauses.

| Period | Points | Pairwise | Sequential | Binary implication | Block8 |
|---|---:|---:|---:|---:|---:|
| 55440 | 120 | 4,439 / 218,354 | 8,823 / 13,217 | 4,788 / 30,458 | 5,536 / 21,328 |
| 55440 | 358 | 10,295 / 1,391,082 | 20,535 / 31,023 | 10,703 / 88,379 | 12,856 / 50,108 |
| 55440 | 400 | 11,165 / 1,667,868 | 22,275 / 33,675 | 11,575 / 96,654 | 13,942 / 54,368 |
| 55440 | 600 | 14,832 / 3,171,130 | 29,609 / 44,876 | 15,254 / 135,461 | 18,521 / 72,465 |
| 55440 | 800 | 17,850 / 4,878,913 | 35,645 / 54,130 | 18,282 / 169,858 | 22,297 / 87,395 |
| 65520 | 120 | 4,543 / 220,715 | 9,030 / 13,525 | 4,902 / 31,227 | 5,665 / 21,804 |
| 65520 | 358 | 10,232 / 1,349,818 | 20,408 / 30,830 | 10,648 / 87,357 | 12,782 / 49,786 |
| 65520 | 400 | 11,068 / 1,613,737 | 22,080 / 33,380 | 11,486 / 95,308 | 13,826 / 53,861 |
| 65520 | 600 | 14,454 / 3,002,789 | 28,852 / 43,738 | 14,883 / 130,934 | 18,058 / 70,616 |
| 65520 | 800 | 17,376 / 4,653,844 | 34,696 / 52,704 | 17,814 / 163,823 | 21,714 / 85,062 |

W97 checker input caps are 20,000 total variables and 200,000 clauses. It also caps cumulative original plus learned clauses at 200,000, so an input below the cap is not sufficient to replay an arbitrary-length proof. Binary passes both input caps at 800 points but leaves only about 30,000–36,000 clause additions. Block8 passes both at 600 and leaves over 127,000 clause additions; this may be a more balanced starting point if proof sizes are large. All three alternatives are projected equivalent, not guaranteed to match proof sizes or time. Full JSON contains all counts and 30/1000-point endpoints.

## 4. Recommended W98 implementation

1. Add versioned canonical AMO encoding(s) to the complete-input certificate contract; keep residue variables and auxiliary namespaces separately explicit. Begin with Block8 and binary, compare against pairwise on equal small point sets. Retain sequential as a baseline but measure its total auxiliary variable costs.
2. Make the canonical builder avoid materializing quadratic pairwise clauses entirely when alternate encoding is selected. Current CP-SAT uses its native `AddAtMostOne` downstream but the upstream builder has already expanded pairwise CNF; controlling this overhead does not itself establish CDCL speed.
3. Authenticate all original arithmetic, point sets, var maps, auxiliary maps, exact clause bytes, and certificate before proof replay. Independently regenerate each encoding, decode SAT using original variable IDs only, and replay UNSAT certificates in both checkers against identical CNF. Enforce cumulative proof limits and retain proof artifacts.
4. Compare run time, original/learned clauses, peak memory, and independently certified outcomes on the same persisted CEGAR seed/point sequence. No solver speed or new exclusion was tested here. A point-subset contradiction with authentic input and checked RUP/LRAT would exclude that fixed period only.

No new frontier exclusion; no Batch 1B; retain 160/557, PR #2 HOLD and Issues #3/#4 OPEN.
