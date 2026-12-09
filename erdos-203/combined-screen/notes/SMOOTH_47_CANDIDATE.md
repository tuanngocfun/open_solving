# Erdős #203: 47-smooth pure-cover exclusion (candidate for independent audit)

**Scope.** This is a proposed exclusion of finite pure covers of exponent pairs by primes p > 3 with 47-smooth joint order e_p = |<2,3> mod p| at most 100,000. It is not an exclusion of hybrid covers or a solution of the original problem. The exact arithmetic below has a reproducible Python replay. The mathematical argument and this revision have not been reviewed by the Erdős Problem a Day site. Its [published verdict nnc2bz](https://erdosproblemaday.com/submission/nnc2bz) concerns the 43-smooth result at commit `3e0b736` only.

```sh
# From the repository root, Python 3.10+, standard library only:
python3 erdos-203/combined-screen/tools/verify_smooth_47_candidate.py --full
```

Without `--full`, this rechecks the 899 new order indices using the pinned 43-smooth seed; the full run checks all 9,639 gcd residuals. Both runs recompute the local histograms, exact bounds, directions and the negative controls. For Neon’s reported replay of the pinned candidate, the geometry regression fixtures, and the failed uniform-weight pilot, see [NEON_REAUDIT.md](NEON_REAUDIT.md).

## 1. Pool, local equations and peeling

For every eligible order d, use g_d = gcd(2^d−1, 3^d−1). A prime p > 3 divides g_d exactly when e_p divides d. The census checks the exact joint orders and the prime decompositions by division to residual 1; the order set is downward-closed. Two safe peeling rounds on the **full** 2,339-prime pool leave 2,236 rows. Of these, 2,061 are prime to 47 in joint order, and 175 have v_47(e_p)=1. In particular this is not the 2,040-row 43-smooth core.

Fix arbitrary offsets for the prime cosets. Allowing arbitrary offsets also covers the original pure model; an empty event can be ignored or enlarged to a coset. The bases 2 and 3 generate a cyclic group of order e_p. In each prime-power component r^k of that order one of the projected discrete logarithms is a unit, so the event in the exponent-pair CRT coordinates is a primitive affine congruence u x + v y = c mod r^k. A normal is a coefficient pair, not a direction vector for the line itself; kernels are perpendicular to the normals, so the count is equivalent.

## 2. A better product measure on all coordinates except 47

Use the paper's translated 2-primary and 3-primary measures, killing p = 5,17 and p = 7,19, respectively. The indicated pairs of normals have invertible determinant modulo 2 and 3, so their two arbitrary deletion offsets can be translated to zero simultaneously. At 5 and 7, translate one selected line to zero and use the uniform measure on its complement. At each of 11, 13, 17, 19, 23, 29, 31, 37, 41 and 43, translate the intersection of two selected, nonparallel lines to the origin. All selected primes and normals are pinned in the replay; the two selected rows for each factor are old rows and their mod-r events have zero mass.

**The change from the unsuccessful uniform-complement pilot:** In F_r², the nonzero points are partitioned into r+1 rays, one nonzero part of a 1D subspace for each projective direction. Delete the two zero-offset lines, leaving r−1 rays. Give each allowed ray total mass 1/r, except for one pinned allowed ray with total mass 2/r. This sums to 1. Distribute each ray's mass uniformly among its r−1 points. The origin has zero mass.

If an event's kernel ray has mass x (possibly zero), its zero-offset line has mass x. Every nonzero-offset line hits each other ray in exactly one point and misses its own ray, so its mass is (1−x)/(r−1). Thus its maximum over all offsets is 1/(r−1), 1/r, or 2/r when the kernel ray is deleted, ordinary, or doubled, respectively. This also covers newly added 47-divisible rows with a constraint at r=43. The actual local histogram is enumerated in the replay and checked against this formula. At a higher modulus r^k, choose uniform lifts; primitivity gives precisely r^(−(k−1)) times the mod-r hit weight. The 2/3 measures lift uniformly above their own base depth using the same argument.

The product is chosen anew for any fixed offsets, but all weights used below are **uniform upper bounds over those offsets**. No distribution on the offsets is assumed.

## 3. Positive escape mass and a 47-fiber contradiction

Let w_i be the product upper bounds for all 2,061 old rows. Let A contain the rows supported on {2,3} and B the rows with orders coprime to 6. Their union hit events depend on disjoint CRT factor blocks and are independent under this product. If a and b are the sums of upper weights in those groups, the mass of those two union events together is at most a+b−ab, since a,b ≤ 1. Add a union bound for all remaining rows. Thus for U, the set avoiding all old rows, its mass epsilon satisfies

```text
epsilon >= L = 1 − sum(w_i) + a*b
             = 14022278371315184780020918752247 / 1444872543306436787500792074240000
             ≈ 0.00970485489.
```

For each of the 175 new rows, let C_p be the hit event on these complementary coordinates only, with upper weight w_p after removing its 47-factor. For every point in U, the active primes (those whose C_p contains the point) must cover its F_47² fiber if a cover exists. All core 47 normals omit (1,11) and at most seven are parallel. A complete affine pencil would need all 48 directions; a pencil centered at infinity would need 47 parallel lines. Therefore the cover lines plus the line at infinity dualize to a nontrivial projective blocking set. [Blokhuis's prime-order blocking-set bound](https://doi.org/10.1007/BF01305953) is 3(47+1)/2 points, hence at least 71 distinct affine cover lines, and consequently at least 71 active prime rows.

But for a point conditioned to lie in U the average number of active rows is bounded above by the sum of min(1,w_p/L), because mu(U ∩ C_p) ≤ min(epsilon,w_p) and epsilon ≥ L. The exact replay gives 31 capped terms and

```text
sum_p min(1,w_p/L)
  = 892160744931224037349539750405097 / 14022278371315184780020918752247
  ≈ 63.62452101623 < 71.
```

The exact slack is `103421019432154082031945481004440 / 14022278371315184780020918752247`. This rules out the assumed core cover for the arbitrary fixed offsets.

## 4. Lift back to the full pool

Reverse the recorded peeling rounds, as in Lemma 4 of the [covering-system manuscript](../../binomial-hybrids/paper.pdf). For a recorded (r,j), hold the current exponent pair mod r^(j−1) fixed (and hold other primary coordinates fixed). Each selected row forbids at most one affine line of lifts in the next F_r² layer. The start-of-round count is less than r, so the union cannot fill this layer. Choose a lift outside their union and extend the higher digits arbitrarily. The rows that survived that round have valuation below j in that coordinate, so their avoidance is preserved. At different r in the same round the coordinates can be chosen independently: for each restored row it suffices that it miss in one coordinate at which it was peeled. Repeating in reverse lifts a core escape to the full pool. Positive exponents can be chosen by adding a common CRT period.

## Independent re-audit requests

1. Recompute the full pool and exact orders with an independently written gcd/CRT routine; test an omission and the first-round counts on the enlarged pool.
2. Check the arbitrary-offset translations, the higher-power lift, and exact ray maxima against point enumeration. Recompute the 2/3 selections and pay particular attention to mixed 43×47 rows.
3. Recompute the product weights, L, and exact mean without importing this verifier. Replacing the doubled rays with uniform mass on the same support must fail the direct escape test. Check the projective duality bound and reverse lift separately from the arithmetic.
4. Only after those checks, draft a new submission pinned to this revision. Do not describe the 43 review as having verified this extension.

The doubled-ray construction was found during the GPT-6.2 Astra audit; the Dot implemented the independently structured replay and proof note. Neon’s subsequent review of the pinned candidate is recorded separately in [NEON_REAUDIT.md](NEON_REAUDIT.md).
