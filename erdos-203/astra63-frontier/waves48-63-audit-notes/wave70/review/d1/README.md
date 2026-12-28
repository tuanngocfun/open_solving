# Wave 70 D1 independent review

**Scoped PASS** for this fixed Wave 66 batch of 250 periods, not a generic or unconditional closure.

* The W70 B1 regression harness verifies genuine corrected W67 table, genuine archived decimal 7-column table, and known/saving 250-row input by SHA-256. Actual independent W70 parser execution on these tables under optimized Python confirms 250/250 exact charge arithmetic and 250/250 legacy decimal structure; source's old W66 1/p table is rejected with the expected exact-order mismatch. The archived legacy table is diagnostic only.
* Independent fresh trial division and joint order minimization from L confirmed every factor product, all 76 unique residual primes and all 250 exact rational row charges against pinned known, raw, old and corrected inputs. Exactly 64 old weights are wrong. The corrected worst charge is 796123552721/1000000000000 at L=2433600, strictly below one. At L=2430234 exact orders 810078 and 1215117 produce 5/2430234.
* A fresh independent full GMP replay checked 250/250 rows, 186 zero residual (G=1) and 64 nontrivial. It used full powers, direct gcd, and 348,511 freshly sieved primes greater than three partitioned into 2,723 segments. Each segment product is squarefree, so gcd with the segment product identifies the distinct strip primes. Each such prime is divided from the residual to exhaustion. Exact residual integer, bit length and distinct stripped-prime count matched all 250 rows. This goes beyond W70's 78 sampled exact GMP comparisons. Exit 0, 102.57 seconds; actual observed log is included. The portable checker is reconstructed from the two independent live commands and has been syntax checked.
* The main/general API is not generally safe for arbitrary arguments: the known/saving terms are pinned for cutoff 5M but main accepts a different cutoff; itself it does not pin the corrected file (the regression harness does); chunk is optional in direct calls, and sampling can omit every GMP comparison. No claim beyond the pinned release batch. Enforce cutoff 5M and explicit selected inputs for a general release API, label partial checks and legacy diagnostic correctly. Distinct factor requirement conservatively rejects repeated residual factors; the actual pinned batch is squarefree and all rows are verified. This verifier does not independently prove the inherited known/saving terms, only their identity and correct downstream arithmetic.

**HOLD PR #2 / #3** until remaining finite/provenance and other reviewer gates clear. Do not re-open the already-correct D1 arithmetic or replace verified code merely to change style.

## Reproduce

Run the included independent script with the pinned upstream files:

```sh
python3 -B -O independent_d1_full.py \
  --corrected d1_strict_corrected_w66_250.tsv \
  --old gl_2M_2p5M_w66_250_14col.tsv \
  --raw gl_2M_2p5M_w66_250_raw.tsv \
  --known chunk_2m_w66_250_in.tsv
```

The canonical inputs are the previously archived Wave 66 files and Wave 67 corrected review table. No private queues or external transfers.
