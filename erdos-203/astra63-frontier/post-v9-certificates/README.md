# Erdős #203: additional certificates after v9

This directory separates three questions: how many fixed primes a finite cover needs, which order factors a restricted hybrid needs, and where the present bounding methods lose precision. None answers the original existence question in Erdős #203. These additions do not modify the submitted v9 PDF or request publication of a review.

A fixed prime means a prime $p>3$ whose divisibility coset is used in the finite cover. Write $e_p=|\langle 2,3\rangle|$ in $\mathbb{F}_p^\times$, and $i_p=(p-1)/e_p$. “Hybrid” always refers to the polynomial-coset model specified in [v9](https://github.com/tuanngocfun/open_solving/blob/a199917f681b88b694f44e266bd4d7fb02974ae7/erdos-203/preprint/Erdos203_Preprint_v9_ORCID.pdf).

- **Cardinality without an index or order limit.** [Six-anchor replay](replay/sixth-anchor/README.md): at least 1,732 distinct fixed primes for pure/noncube hybrid covers. [Five-anchor replay](replay/mod144/README.md): at least 3,290 for cube hybrids in the model (and the earlier 1,654 bound for pure/noncube). The older [mod-36 replay](replay/mod36/README.md) is retained as a baseline. The complete table to order 40,000 plus 41 individually resolved higher-order primes is only part of the certificate; an analytic guard covers the remaining orders.
- **Cube hybrid, with every index at most two.** [Stronger nested multiplicities](replay/FRONTIER_REPORT.md). At least 326 distinct even-order index-two primes must have an order factor at least 37. At least seven must have an order factor at least 67. At least two must have one at least 71, by the [stage-67 extension](replay/cube67/README.md). These are nested requirements, not counts to add.
- **Pure and noncube, with every index at most two.** The [multiplicity replay](stage7-multiplicity/NONCUBE_MULTIPLICITY.md) gives two even-order index-two primes with an order factor at least 11 when 73 and 97 are absent. The [stage-11 extension](stage7-multiplicity/STAGE11_MULTIPLICITY.md) raises the order-factor requirement to at least 13, and requires at least five such primes when 313, 409 and 457 are also absent. This uses the [Stage-7 correction](../stage7-addendum/erratum/PUNCTURE_ERRATUM.md).
- **Structural consequence.** Below 3,290 fixed primes, a pure or noncube hybrid cover needs an [inconsistent family of two or three saturated mod-3 lines](replay/mod144/THREE_PRIMARY_OBSTRUCTION.md).
- **Method diagnostics.** The same report documents a sharp single-profile minimax and counterexamples to reusing flat pair caps. An [exact witness](replay/mod144/NONCUBE_METHOD_LIMIT.md) also shows why reweighting this specific noncube first-moment scorer cannot establish the suggested budget of 2,548. A lower bound on a particular upper-bound formula is not a lower bound on true coverage.

Run `cd replay && sha256sum -c SHA256SUMS && VERIFY_ALL=1 VERIFY_NEW=1 bash replay.sh` to rebuild the main certificate. Bash, Python 3 with NumPy, Node.js, and G++ with C++17 are required. `FRONTIER_ONLY=1 VERIFY_ALL=1 VERIFY_NEW=1 bash replay.sh` uses the included older stage outputs while rebuilding the new refinements. No floating-point optimizer is needed for these certificates. They are computational partial results, not Lean formalizations.

Run the independent Stage-7/11 chain from this directory:

~~~sh
python3 -B -S stage7-multiplicity/check_stage11.py ../stage7-addendum/replay > /tmp/stage11_multiplicity.log
diff -u stage7-multiplicity/stage11_multiplicity.log /tmp/stage11_multiplicity.log
~~~
