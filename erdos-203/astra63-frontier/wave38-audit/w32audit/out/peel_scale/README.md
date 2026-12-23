# Scaled finite polynomial-peeling replays
Both experiments independently regenerated the genuine prime universe and reran every pruning mode using `../peeling/polynomial_peel.py` under `python3 -B -O`. The two older Jamison counts are reproduced. Results concern only unrestricted offsets in **finite p and index bounded pure pools**, not a global Erdős #203 obstruction or a prime-count lower bound.

| p cutoff | index cap | genuine starting rows | count core | directional core | Jamison core | polynomial core | extra eliminated vs Jamison |
|---|---:|---:|---:|---:|---:|---:|---:|
|2,000,000|2|134,514|30,111|30,076|23,344|22,431|913 (3.91%)|
|500,000|3|39,243|8,862|8,862|6,979|6,750|229 (3.28%)|

The 2M run has seven homogeneous-polynomial witness layers q=41,17,233,229,227,211,223, and the 500k run four q=131,127,7,113. Independent witness replay uses trial division, order minimization, brute discrete logarithms, direct grouped binomial convolutions and exact set differences; all 11 layer checks pass. It verifies all logged primes, slopes, depths and coefficient identities, but uses archived final survivor sets rather than independently regenerating every earlier peeling round. Union of newly witnessed rows includes primes already absent after Jamison: 2,236 union vs 913 net new at 2M; 699 union vs 229 net new at 500k.

Reproduce from this directory:
```sh
python3 -B -O ../peeling/polynomial_peel.py --pmax 2000000 --index 2 > pilot_2m_i2.json
python3 -B -O ../peeling/polynomial_peel.py --pmax 500000 --index 3 > pilot_500k_i3.json
python3 -B -O independent_witnesses.py
```
