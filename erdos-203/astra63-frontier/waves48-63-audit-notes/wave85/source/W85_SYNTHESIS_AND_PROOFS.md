# Erdős Problem #203 — Wave 85 Super-Swarm Synthesis, Proofs & Verification Report

**Base Commit (PR #2 HEAD):** `3c8d5de9b4fe4302ebfb6fded8e3049ca567d705` (`3c8d5de`)
**Default Branch (`erdos-203-binomial-hybrids`):** `b4437020f3761252f5f7538008176fa3496f2009` (untouched)
**Gate Label:** `W85_UNIFIED_GATE_AUDIT_ALL_TRACKS` (non-`RELEASE`)
**Parallel Specialist Subagents Executed (Wave 85):** `3` (W85-D1 `T01`, W85-D2 `T02/T03`, W85-D3 `T04–T07 + 871 pins`)
**Governance:** PR #2 **HOLD**, Issue #3 **OPEN**, Issue #4 **OPEN**, Erdős #203 **OPEN**, `no_private_queue_published: true`, `private_w62_688_accessed: false`.

> **Scope Honesty:** No global proof of Erdős Problem #203 is claimed. All GE100 exclusions apply strictly to pure fixed finite periods, all `top-24` and disjoint `3`/`4`-prime block flips are *known-only screens* (`p <= 22,000,000`) rather than full exclusion proofs, the `Q=2` integer offset infeasibility applies to the single pinned complete period `L=10057320`, and all CRT/AP bounds carry their stated model restrictions.

## 1. GE100 Batch-10 Exclusions (Track `T01`) — `35 / 557` Cumulative

- Re-verified all `25` prior exclusions across 3 pairwise-disjoint cohorts (`13` W82/W83 + `10` W84 source + `2` W84 Council MW promotions `10805760, 10783080`) with fail-closed residual verification.
- **Wave 85 Batch-10 (ranks 21–30): `10 / 10` newly excluded** by full GMP GCD (`0` uncertified Miller–Rabin probable primes charged as prime, `10/10` also `< 1` under pure conservative AP cap; `4` `trivial_one` residuals + `6` `certified_prime_factored` residuals):
  1. `S19 10726560` (`gcd_bits=807`, `R=0x479b861`, cert prime `75085921`, bound `61115113/64359360 < 1`)
  2. `S19 10680120` (`gcd_bits=1141`, `R=0x1`, bound `123983363/130534800 < 1`)
  3. `S19 10698480` (`gcd_bits=821`, `R=0x1981d59`, cert prime `26746201`, bound `121949257/128381760 < 1`)
  4. `S18 10433280` (`gcd_bits=1081`, `R=0x1`, bound `163565407/172149120 < 1`)
  5. `S19 10756800` (`gcd_bits=1049`, `R=0x1`, bound `20441479/21513600 < 1`)
  6. `S19 10999800` (`gcd_bits=1141`, `R=0xc5375d1`, cert prime `206796241`, bound `8716013/9166500 < 1`)
  7. `S18 10522512` (`gcd_bits=1110`, `R=0x185eef1`, cert prime `25554673`, bound `3122933809/3283023744 < 1`)
  8. `S19 10846800` (`gcd_bits=721`, `R=0x1`, bound `3714930941/3904848000 < 1`)
  9. `S18 10555776` (`gcd_bits=1294`, `R=0x33979b1`, cert prime `54098353`, bound `15064705/15833664 < 1`)
  10. `S19 10832400` (`gcd_bits=1265`, `R=0x1e62521`, cert prime `31860001`, bound `3093370579/3249720000 < 1`)
- **Cumulative total:** `25 + 10 = 35 / 557` excluded, **`522` remaining open**.

## 2. Expanded Overlap Graph & Disjoint `3`/`4`-Prime Cartesian Blocks (Track `T02`)

- Census reproduced from `wave84/review/ge100/ge100_census.cpp` (`p <= 22,000,000`, SHA-256 `fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d`, `49,240` occurrences).
- On the `246` targets that remained nonpositive after greedy + `top-16` pairwise matching:
  - **Part A (`top-24` pairwise overlap matching):** improved net bound on `105 / 246` targets (`top24_non_optimal_heuristic_components = 246` using valid greedy + local-swap matching on components `> 18` vertices), flipped **`0 / 246`**.
  - **Part B (Disjoint `3`-prime and `4`-prime Cartesian blocks on `top-16`):** certified via CRT + Nakayama surjectivity criterion (`246/246` have valid triples, `23,515` triples total; `152/246` have valid quads, `7,398` quads total). Beat both `top-16` and `top-24` on **`246 / 246`** targets and **flipped `101 / 246` targets** to strictly `< 1` known-only net mass!
  - Top flipped witnesses: `L=10339560` (`block_net=2182321487/2274703200`, 4-prime block `[5,7,23,71]` saving `37/420`), `L=10173240` (`2148552353/2238112800`), `L=10852380` (`13899691/14469840`).
  - **Important caveat:** These `101` flips are known-only screens (`p <= 22,000,000`), not full exclusions. Promoting them requires full GMP GCD, residual order-binning, and exact `Fraction` tail verification in Wave 86.

## 3. Mixed-Order Fiber Law & Integer One-Offset-Per-Prime Pilot (Track `T03`)

- **Mixed-order fiber law (`15` cases verified across `Q=6=2*3` and `Q=15=3*5`, all 4 divisibility categories):** confirmed `g = gcd(Q, e_p)` gives exact conditional mass `g/e_p` on `(Q*Q)//g` projected support cells per target and `0` elsewhere.
- **Mixed background theorem (`3` cases):** verified exact `1/k` independence when `gcd(e_p/q, L_0) = 1` (`q=3, B=[23]` and `q=5, B=[23]`), plus the noncoprime counterexample (`q=3, B=[5,17], p=7`, `gcd(2,16) != 1`, conditional mass `7/15 != 1/2`).
- **One-offset-per-prime integer assignment pilot (no mechanical `K`-widening!):**
  - Pinned complete verified period: `L = 10057320` (`residual_hex = 0x1`, `73` primes, exact additive mass `sum(1/e_p) = 47893/47892 > 1`).
  - Modulus `Q = 2` (`(Z/2Z)^2 = 4` cells; `3` odd-order background primes contributing `23/585` per cell; `70` even-order primes with mod-2 directions `(0,1):25, (1,0):25, (1,1):20`).
  - Exact branch-and-bound result: **`INFEASIBLE` in `7` search nodes** (cap `250,000`), breaking the unrestricted fractional relaxation.

## 4. Delayed-Tilt AP, Regressions, Provenance, Governance & Pins (Tracks `T04–T09`)

- **`T04`:** Delayed-tilt AP theorem (`q >= 23`): `1,016` active configs = `1,012` exact integer contradiction certificates (`8,009` terms, `22,264` supplementary unit checks, unit support `|rhs| in {1,2,7,8,9,10}`) + `4` two-label constructive families (`[-10,-9],[-10,9],[-9,10],[9,10]`, `136` checks). Re-verified `q=17` `4,330/4,330` mandatory C-only (`224` covers), M6 width-128 `2,136` (deficit `38921423/13676562900` at `2,135`), AP single `2,040/92/0`, `q=17` `tie_fixed_lb_orbits=9`, two-residue `15,564/1,102/18`, and two-moduli CRT restricted bounds `577,143 / 705,399 / 793,583` (`2,000` exact GCDs).
- **`T05`:** `W4` Bezout `785 -> 302` (`56` strata, `116` Bezout identities), `78` roots (`74/4/0` + `2` singular `W8`), `8` exceptions (`4/4/0`), canonical `v_2=0, v_3!=0` (`0` survivors, `92` primes, `117` nodes), char-0 `62/63` rank-3, `4` rank-2 shapes.
- **`T06`:** `S19` `85/85` numerical replacement closure (`6,081 = 6,045 + 36`, `2,633` primes), `GE100` `557/557` (`49,240` occ, `10,157` pairs, `9,169` distinct `e`), separated historical gaps (`85` S19 originals missing, `678` S18 delta unresolved), `3,854` tracked files scanned (`0` private queue hits), `wave84/source/SHA256SUMS.txt` (`14/14`) & `wave84/review/SHA256SUMS.txt` (`89/89` + manifest = `90`, total `105` files).
- **`T07`:** Strict cert schema (`90/90` primes, `100` Pocklington nodes, `24/24` negative tamper tests), `wave82/83/84` manifests present (`6/6`), `0` `__pycache__`, strict governance at `3c8d5de`.
- **`T08`:** `178/178` negative mocks rejected + valid baselines accepted.
- **`T09`:** Cross-track reconciliation `35 + 522 == 557`, census SHA-256 & `49,240` occ consistent, **`871/871` transitive SHA-256 pins verified** at `3c8d5de`.

## 5. Dispatch Hardening (Fixing Wave 84 Outer Timeout Defect)

- `run_w85_unified_gate.py` raises the default per-track timeout from `240s` to **`600s`** (with `3` parallel workers) and retains full failing track `stdout_tail`, `stderr_tail`, `rc`, `timed_out`, and `validator_errors` inside both `unified_gate.json` and `external_preflight_w85.py` stderr output.
