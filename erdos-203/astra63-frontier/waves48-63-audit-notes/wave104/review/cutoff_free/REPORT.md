# Wave104 cutoff-free conditional top-K extension (independent)

Inputs: exact H(40×50) from sibling `review/heavy` (specifically `heavy_weights.tsv` and factor/primality receipts), W104 Track1 fixtures, full GCD prime supports independently verified by topk agent. Python generated arbitrary-precision integers 2^a3^b and reduced all 2,000 points modulo every listed prime. All 5,170 heavy weights matched the independent census; 50 additional base primes had weight 1. No C++ arithmetic on prime values: C++ uses point-index membership lists. All 5,005 center choices, including every empty center, were enumerated exactly. Native compile -O3 -std=c++17 -Wall -Wextra -Werror; 18.393 seconds measured locally.

| L | q_min | q≤200k K_max, B(K), B(K+1) | all q>q_min K_max, B(K), B(K+1) |
| --: | --: | --: | --: |
|10004400|1000|46, 1996, 2001|46, 1996, 2001|
|10208880|1000|74, 1996, 2000|74, 1999, 2003|
|10462320|500|62, 1998, 2003|62, 1998, 2003|
|10462320|1000|75, 1997, 2001|74, 1996, 2000|

Strict bound is B(K)<2000. As all nonheavy admissible primes are singleton on S, residual T≠∅ gives exact largest-weight budget component K+sum(top-K nonnegative heavy excesses). All-heavy universe is finite, and any necessary padding can use distinct nonheavy primes outside the finite base and above q_min; T empty contributes zero rather than K. For q≤200k the exact same formula applies at these K since there are more admissible singleton primes than K (full candidate pool size greatly exceeds heavy count+100). The bound is a sum of individual maximum fibre sizes, not exact achievable coverage; B≥2000 is inconclusive, and no independent arithmetic upper bound on the actual number of external primes K has been proved. Hence this eliminates arbitrary external-prime subsets only **conditioned on the stated K budget and lower cutoff**; no new unconditional or global Erdos #203 exclusion.

Reproduce (from this directory):
```
python3 -BO prepare.py > prep.json
g++ -std=c++17 -Wall -Wextra -Werror -O3 sweep.cpp -o /tmp/w104-cutoff-sweep
/tmp/w104-cutoff-sweep <input.txt > sweep.log
python3 -BO summarize.py
python3 -BO witness_check.py
```
Generated input (21 MB) SHA256 230f4d45c1cca1bffc8f30382ebde7e355dc9f919572c33483e9525f6df8324f is intentionally omitted; regenerate using prepare.py.

Direct Python residue recomputation of all 16 attaining witnesses passed (14.950s); all-heavy thresholds use respectively 4987, 4998, 5068, 4999 eligible heavy primes. At tight q>1000 cases L=10208880 and L=10462320, 314927, 2519423 and 4534963 enter the residual top-K list. See witnesses.json.
