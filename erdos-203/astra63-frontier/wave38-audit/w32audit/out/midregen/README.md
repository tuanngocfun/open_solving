# Midrange W32 genuine-head geometry pricing: independent replay
Scope: q prime 101..199, exact order e<=30,000,000, candidate branches i<=2 under the pinned pure Model B wheel. This is partial verification of a local aggregate, **not** an independently certified global bound. The previous-law RHO/affine constants and W27 B0/B1 tail envelope are inherited.

Scripts run from the existing audit workspace:
```sh
g++ -O3 -std=c++17 -Wall -Wextra -Werror w32audit/src/kernel/kernel_hardened_u256.cpp -o w32audit/out/midregen/kernel
python3 -B -O w32audit/out/midregen/replay.py > w32audit/out/midregen/replay.jsonl
python3 -B -O w32audit/out/midregen/independent_census.py > w32audit/out/midregen/census.jsonl
python3 -B -O w32audit/out/midregen/producer_census.py > w32audit/out/midregen/producer_census.jsonl
python3 -B -O w32audit/out/midregen/verify_results.py
```

replay.py adapts the previous W30 host only in 3 ways: compute mod-q normals also for deep rows (needed to classify mixed transverse pairs), enlarge predecessor mask to 256 bits, and parse 6 outputs. The W27 original Python Model B pair kernel used the same directed rounding; compare full off-diagonal positive envelope with W27 archive for every q. The source enumerator verifies prime/order, and the independent census separately iterates all e=q*k with k<=30M/q, uses the smallest-prime-factor table on k and complete Eratosthenes on possible p up to 60M. It filters by largest prime q, branch residues, wheel, and modular powers, and compares sorted survivor hashes as well as counts. No primality probabilistic assumption in the independent census.

The local geometry bound is established by the endpoint-packing, Hunter tree and finite quadratic minimization proof in w29audit/out/moments/PROOF.md. Independently maximize the two-variable mixed coefficient with exact integer/rational arithmetic using the same proof's formulas but freshly calculated for each q, verified by a separate quadratic-minimum check. D=A-A', B=q^2 B0, Cmix=q C0, E=q(C0-C02) with all coefficients nonnegative, B,Cmix<=A and E<=Cmix. In the canonical kernel, off_sum partition includes four disjoint contributions: shallow transverse, shallow parallel, mixed (subclassified transverse), and deep/deep. Reprice only these positive terms: floor(D*cross*q^2/2 + ((A-Cmix)*mixed+E*mixed_transverse+(A-B)*deep)*q^2/2). Use the floor of the combined per-row rational gain, not independent rounded floors; leave all tail unchanged. For each q ensure W29 full replacement envelope (rather than no-diagonal minimum) was selected before lowering coefficient. This does not prove the inherited C1/C2 correction algebra, which is checked separately in Wave29.

The arithmetic kernel's stand-alone malformed-input safety is covered by separate ingress audit, not claimed here. In this replay the input is produced by a canonical trusted host.

Directed rounding justification: if U=ceil(A q²/2 (tail+off)) and G is the exact coefficient replacement on *the same positive upper summands*, then U−floor(G)≥ceil(A q²/2(tail+off)−G). This is not subtracting an upper bound on realized intersection: it replaces its old upper coefficient term by a smaller nonnegative coefficient in the same envelope.

All 21/21 primary pricing stages regenerated, complete survivor inventories matched via SHA256 for 75,846 genuine rows. All 10,902 finite coefficient checks proved. Combined per-row floors match reported `123752761078808164616/S`; separate floor totals sum to 8 fewer units. The optional direction audit validates the group elements themselves (primitive and correctly associated logarithmic slopes) for a prefix of stages. It was stopped at handoff and expressly not a 21/21 full audit; see summary.json.
