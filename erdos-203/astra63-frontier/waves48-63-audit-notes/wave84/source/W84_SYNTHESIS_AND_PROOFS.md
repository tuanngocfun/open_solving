# Erdős Problem #203 — Wave 84 Super-Swarm Synthesis, Proofs & Audit Report

- **Repository:** `tuanngocfun/open_solving`
- **Base PR #2 HEAD (`review/waves48-63-audit-notes-20261227`):** `9bc26314f58b79f950fc30ef8277b8be8708ad64` (`9bc2631`, including Wave 83 Mega-Swarm Council 21 commits / 102 files)
- **Default branch (`erdos-203-binomial-hybrids`):** `b4437020f3761252f5f7538008176fa3496f2009` (untouched)
- **Governance:** PR #2 = **HOLD** | Issue #3 = **OPEN** | Issue #4 = **OPEN** | Erdős #203 = **OPEN** | Private W62 `688`-period queue = **excluded** (`no_private_queue_published: true`, `private_w62_688_accessed: false`)
- **Execution footprint:** `3` parallel Wave 84 specialist subagents + coordinator, `9/9` unified audit tracks (`81/81` checks PASS, non-release audit label `W84_UNIFIED_GATE_AUDIT_ALL_TRACKS`), `162/162` T08 negative mocks rejected, `17/17` external preflight archive/dispatch negative controls rejected, `766/766` transitive SHA-256 pins verified, AST `0/0/0` (`0` float literals, `0` `ast.Assert`, `0` `ast.Div`), `0` CRLF, `0` bare CR, `0` `__pycache__`, `python3 -B -O`.

---

## 1. Direction 1 — Fail-Closed GE100 Batch-10 & Exact Max-Weight Matching (`T01`)

Directly implementing Wave 83 Council (`wave83/review/council/GE100_PEER.md` & `NEXT_PRIORITIES.md`):

- **Fail-Closed Residual Primality Policy (Council Fix):** Every period computes exact `gcd(2^L - 1, 3^L - 1)` in C++17 GMP. After dividing out all known primes `p <= 22,000,000`, any residual cofactor `R > 1` is NEVER charged as a single prime via Miller-Rabin probable primality: factors `<= 10^12` are deterministically trial-division certified up to `isqrt(p)`, and any uncertified cofactor is charged conservatively via exact AP packing (`p ≡ 1 mod lcm(e, 2)`) without assuming primality. Both `exact_bound` and `conservative_ap_bound` are recorded for every period.
- **Prior 13 Re-Verification (`13/13` PASS):** All `3` Wave 82 pilots and `10` Wave 83 Batch-10 exclusions re-verified with `0` uncertified probable primes charged.
- **Wave 84 Next Batch-10 (`10 / 10` NEWLY EXCLUDED, `10/10` also `< 1` under pure conservative AP cap):**
  1. `S19 10879920`: `R = 1`, exact & AP bound `17936057/18921600 < 1`
  2. `S17 10068480`: trial-division certified residual prime `40273921` (`e = 10068480, v = 1`), bound `429488657/453081600 < 1`
  3. `S17 10044000`: `R = 1`, bound `19042493/20088000 < 1`
  4. `S19 10728900`: `R = 1`, bound `45774341/48280050 < 1`
  5. `S18 10350000`: `R = 1`, bound `706644727/745200000 < 1`
  6. `S19 10838880`: `R = 1`, bound `61672031/65033280 < 1`
  7. `S17 10174500`: trial-division certified residual prime `40698001` (`e = 10174500, v = 1`), bound `86841113/91570500 < 1`
  8. `S18 10532160`: trial-division certified residual prime `60852481` (`e = 1170240, v = 1`), bound `59942573/63192960 < 1`
  9. `S18 10592400`: `R = 1`, bound `120595459/127108800 < 1`
  10. `S18 10627200`: trial-division certified residual prime `201916801` (`e = 5313600, v = 1`), bound `37357/39360 < 1`
- **Cumulative Public GE100 Ledger (exact ID-set union, zero overlap):** **`23 / 557`** rigorously excluded in the pure finite-period model, **`534 / 557`** remaining open (no extrapolation, no subtraction from historical counts).
- **Exact Integer Max-Weight Matching Screen (`248` Nonpositive Known-Only Targets):** Pure-integer bitmask DP on the top-16 2D-CRT overlap graph flipped **`2 / 248`** targets to strictly positive known-only margin:
  - `S19 / 10805760`: greedy `-17867/32417280` -> exact MW `+1219/2701440` (known net `2700221/2701440`)
  - `S19 / 10783080`: greedy `-1747433/7116832800` -> exact MW `+80909/474455520` (known net `474374611/474455520`)
  (Screen only; full GCDs not yet computed on these 2 newly promoted candidates.)

---

## 2. Direction 2 — Arithmetic-Prime Bridge `K = 1,000`, `q ∤ e_p` Fiber Law & Two-Moduli CRT (`T02`, `T03`)

### 2.1 Constrained-GCD Capacity Extension to `K = 1,000` & `q ∤ e_p` Law (`T02`, `9/9` checks)
- Re-verified all `16` `k_min` witnesses, template geometry (`32/36/44/56` lines, `120/150/218/332` exclusive cells), and exact Wave 83 Council `K = 500` bounds (`15,997 / 18,001 / 22,028 / 28,029`).
- Extended exact modular-power constrained-GCD primitive stripping to **`K = 1,000`** (`16,000` exact `(q, m, k)` cases, conservative tail `1/1001`, zero decimal approximations):
  - `q = 17`: `15,997` -> **`31,926`** (`8,968 / 5,967 / 12,996 / 3,995`, gain `+15,929`)
  - `q = 19`: `18,001` -> **`35,941`** (`10,985 / 7,963 / 12,999 / 3,994`, gain `+17,940`)
  - `q = 23`: `22,028` -> **`43,990`** (`15,009 / 12,005 / 12,994 / 3,982`, gain `+21,962`)
  - `q = 29`: `28,029` -> **`55,985`** (`21,011 / 17,998 / 12,995 / 3,981`, gain `+27,956`)
- **`q ∤ e_p` Uniform Exclusive-Fiber Law:** By CRT, whenever `gcd(q, e_p) = 1`, `(x, y) mod (q * e_p) -> ((x, y) mod q, 2^x 3^y mod p)` is product-independent, so every coset of `p` has exact uniform relative mass `1/e_p` on **every** fiber mod `q` (`q`-times attenuated per exclusive fiber compared to `q/e_p` on one line when `q | e_p`). Exhaustively verified across all `q^2` fibers on the first `5` non-dividing primes for each `q ∈ {17, 19, 23, 29}` and scanned across `p <= 50,000`.
- **Scope Boundary:** Bounds apply strictly to the restricted 4-family exclusive-line model with `q | e_p` and one coset per prime; any unrestricted bound must account for `q ∤ e_p` primes and arbitrary projected line supports.

### 2.2 Local Lifting Regression & Simultaneous Two-Moduli CRT Census (`T03`, `11/11` checks)
- Re-verified `q = 17` wrap (`60/14/14` -> `74/16`, `0/833`), `q >= 19` (`60/16/12` -> `76/22`), unimodular `29x29` minor (`det = +1`, `90/90`), AND the Wave 83 Council **`>= 22` output slots** corollary (necessary only under fixed projections and singleton `A/B`, NOT claimed attainable). Fixed `runtime_seconds` -> `elapsed_ms`.
- **Two-Moduli Simultaneous Prime-Label Census (`p <= 200,000`, `q1*q2 | e_p`):**
  - `(13, 17)`: `88` primes (`73` distinct slope pairs), `3` in 4-direction template (`0` diag / `3` offdiag), template `sum(1/e_p) = 21517/256508512`, `sum(q1*q2/e_p) = 21517/1160672`.
  - `(17, 19)`: `57` primes (`53` pairs), `2` in template (`1` diag / `1` offdiag), `sum(1/e_p) = 83/1290708`, `sum(q1*q2/e_p) = 83/3996`.
  - `(17, 23)`: `44` primes (`42` pairs), `3` in template (`0` diag / `3` offdiag), `sum(1/e_p) = 51225/752138548`, `sum(q1*q2/e_p) = 51225/1923628`.
  - `(19, 23)`: `44` primes (`41` pairs), `1` in template (`0` diag / `1` offdiag), `sum(1/e_p) = 1/133722`, `sum(q1*q2/e_p) = 1/306`.
  (Pinned finite-prime census `p <= 200,000`, not an all-primes obstruction.)

---

## 3. Direction 3 — AP `q >= 23` Theorem, `q = 17` Membership Closure, Provenance & Wave 84 Audit Gate (`T04`–`T09`)

- **`T04` (`10/10` checks):** Independently verified the Wave 83 Council all-large-prime AP theorem (`q >= 23`): `1,016` active configurations = **`1,012`** exact integer contradiction certificates (`8,009` terms verified) + **`4`** two-label families (`(-10,-9), (-10,9), (-9,10), (9,10)`), `240` direct cover samples. **Closed the `q = 17` verifier membership gap**: all **`4,330 / 4,330`** certificate terms across `224` `q = 17` covers verified as mandatory C-only pairs (`0` bad, `0` duplicates). Re-verified M6 `width-128 = 2,136` (`deficit 38921423/13676562900` at `2,135`), AP `2,040/92/0`, `q=17` `tie_fixed_lb_orbits = 9`, two-residue `15,564/1,102/18`, `164` analytic `22`-slot covers.
- **`T05` (`9/9` checks):** Zero-regression `W4` Bezout `785 -> 302` bits (`56` strata, `116` Bezout), `78` roots (`74/4/0` + `2` `W8` singular), `8` exceptions (`4/4/0`), canonical `v_2 = 0, v_3 != 0` (`0` survivors, `92` primes, `117` nodes), char-0 `62/63` generic rank-3, `4` rank-2 shapes.
- **`T06` (`8/8` checks):** `S19` `85/85` numerical closure (`6,081 = 6,045 + 36`, `2,633` primes); `GE100` `557/557` (`49,240` occ, `10,157` prime/order pairs vs `9,169` distinct `e` values); separated historical gaps (`85` S19 originals missing, `678` S18 delta unresolved); `3,749` git tracked files scanned (`0` private W62 queue files); `wave83/source/SHA256SUMS.txt` (`14/14`) and `wave83/review/SHA256SUMS.txt` (`86/86`).
- **`T07` (`7/7` checks):** Strict cert schema (`90/90` primes, `100` nodes, `24/24` tamper tests) + Wave 84 governance (`PR #2 HOLD`, `Issues #3/#4 OPEN`, `Erdős #203 OPEN`, `b443702`, `9bc2631`, `0` `__pycache__`).
- **`T08` (`8/8` checks, `162/162` negative mocks):** Enforces fail-closed `T01` residual & exact-bound checks, `K = 1,000` direction-sum arithmetic, `q = 17` `4,330`-term membership, non-`RELEASE` audit gate label, and cross-track ID-join reconciliation.
- **`T09` (`7/7` checks):** Direct cross-track reconciler verifying `11/11` Wave 84 scripts AST `0/0/0`, `0` `__pycache__`, `557` direct GE100 count, `23` disjoint union (`13 + 10`) + `534` open == `557`, `102` `wave83/` files, and **`766 / 766`** transitive SHA-256 pins at `9bc2631`.
