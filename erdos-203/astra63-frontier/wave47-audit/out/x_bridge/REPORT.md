# Arithmetic top-fibre bridge: exact pilot (known rows only)

## Identity and implementation

Fix a pure finite period L and prime q|L; let Q=L/q. Write a fibre as (k+xQ,l+yQ), where 0≤k,l<Q and x,y∈F_q. This partitions the period grid; the q-primary top coordinates are scaled by a unit relative to standard CRT digits.

For an actual prime p>3 with e=|⟨2,3⟩| dividing L and target r∈F_p^×, let z=r/(2^k3^l) mod p. If e|Q (v_q(e)<v_q(L)), both lift factors are 1; the row is all q² points if z=1, empty otherwise.

For v_q(e)=v_q(L), let w=e/q, t=Q/w, g=2^w mod p and h=3^w mod p. At least one of g,h has exact order q; both lie in the same q-subgroup. Choose the nontrivial generator G (prefer g), get exact discrete logs u=log_G(g), v=log_G(h), and t is a unit modulo q. The row is empty when z is not in ⟨G⟩; otherwise the hit condition is precisely
$$
tux+tvy=\log_G(z)\pmod q.
$$
Normalize by a nonzero coefficient for comparing distinct lines. This derivation does not require full order-e discrete logs. The direct checker separately computes pow(2,k+xQ,p) and pow(3,l+yQ,p) and compares their product to the fixed target at all q² cells. All supplied exact joint orders are rechecked from their prime divisors and primality is rechecked by trial division.

## Replay results

Command: `python -B -O verify_bridge.py`. Seed: 2032931. Source W46 census SHA256 `e715e1b4b87fd0c625c33d760392b51ad67705ad3fb0934557e95a67b1f155d1`.

- 104 W46 periods (58 for q=29, 46 for q=31) × 4 offset modes = 416 known-row-only fibres.
- 16 additional fibres from independently sieved real prime pools, including v_q(L)=2 with true lower rows having v_q(e)=1, and all q+1 directions represented at top depth 1.
- **432 fibres, 13,328 row-fibre incidences, 11,904,848 direct modular-power cell comparisons: zero mismatches.**
- 309 lower-row hits; 11,347 lower-row misses; 965 active top rows; 707 inactive top rows. 217 fibres had no lower hit. Both axis directions verified at both q.
- 965 active top rows become 964 distinct lines after normalization, confirming that multiplicity by prime differs from distinct line counting even in this pilot.
- 44 fibres have >4 active top directions. In particular, the generated q29 pool contains 30 distinct directions and the generated q31 pool contains 32. Choosing each target equal to 2^k3^l at the fibre base creates concurrent top lines; the direct checker confirms complete 841/841 and 961/961 local covers respectively, despite no lower hit. These per-prime targets are consistent with a single integer m via CRT (m≡−r^{-1} mod p for each prime). This demonstrates exactly why a four-direction theorem cannot be assumed to apply to every arithmetic fibre.

Offset modes include common unit target, arbitrary nonzero targets (including subgroup misses), forced random top-point hits, and deliberately inactive lower rows. All mode offsets are synthetic and can be realized by CRT for distinct primes. This is **not** a globally covering m or a YES construction: only the selected fibre and known rows are tested.

## Next proof obligation

Obtain a rigorous offset-independent simultaneous bound on active top directions and *distinct* lines on at least one fibre not hit by lower rows. Unknown residual primes must also be bounded. The present 104 W46 periods are previously excluded, so no new arithmetic exclusion is claimed. The finite geometry census remains valuable but no inference to open Erdős #203 is warranted without the missing bridge.
