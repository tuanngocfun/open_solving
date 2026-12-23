# Erdős Problem #203 — Wave 23 Master Results

**Status:** Erdős Problem #203 remains **OPEN**. No GitHub push or external submission.
**Subagent accounting:** 10/10 Wave 23 Mega-Swarm subagents completed (`135` cumulative subagents across Waves 16–23).

## Verified RELEASE Baselines (Pure/Noncube vs Cube Strictly Separate)
- **Pure `i_p <= 2` Repaired Path I (`RELEASE`):** `F(i_p <= 2) >= 16,652`
- **Pure `i_p <= 3` Path G (`RELEASE`):** `F(i_p <= 3) >= 10,169`
- **Unconditional Cube `225k + p=37` (`RELEASE`):** `LB = 8,841` (`N_eff = 8,840`, conditional all-6-present `8,847`, census `123,268` orders)
- **Zero-New-Assumption Global `B0b` (`RELEASE`, Council E):** `2.839099` (`2839098056212535176474457 / 10^24`)

## Wave 23 Highlights (`S = 10^24`)

### 1. Track B — Exact Joint Model B `M=385` DFT Reprice on `(250, 15187)` (`1,719` primes)
- Baseline (`W22C-01` Model B, `MAX_RHO`): `2695823470105695877213054` (`2.695824`)
- `W23B-01` `(250, 500]` (42 primes, `0` floats, `0` asserts, `python3 -O`):
  - `W20A-04` Model A `MAX_RHO`: `272846797643922109048716` (`0.272847`)
  - Exact Model B `MAX_RHO`: `257393782648510646521010` (`0.257394`) — saving `-15453014995411462527706` (`-5.6636%`)
  - Beats naive scaled `W21A-03` (`0.264948`) by `-0.007553` (`-2.8510%`)
  - Exact `(A,B)-rho`: `252332413341329575799855` (`0.252333`)
- `W23B-02` `(500, 1000]` (73 primes, `0` floats, `0` asserts, `python3 -O`):
  - `W19A-03` Model A BBMST D2+D4+D6: `246258555675537396962663` (`0.246259`)
  - Exact Model B BBMST D2+D4+D6: `233828479730559856473803` (`0.233829`) — saving `-12430075944977540488860` (`-5.0476%`)
- `W23B-03` `(1000, 2000]` (135 primes, `0` floats, `0` asserts, `python3 -O`):
  - `W19A-03` Model A BBMST D2+D4+D6: `190395030293320023111603` (`0.190396`)
  - Exact Model B BBMST D2+D4+D6: `181336932449962229167233` (`0.181337`) — saving `-9058097843357793944370` (`-4.7575%`)
- `W23B-04` `(2000, 15187)` (1,469 primes, exact `__int128` 2D DFT, signed deductions preserved):
  - `W19A-04` Model A: `268325845201905149090885` (`0.268326`)
  - Exact safe Model B: `261735300083955623096953` (`0.261736`) — saving `-6590545117949525993932` (`-0.006591`)
- **Total Track B exact saving:** `-43531733901696322954868` (`-0.043532`)
- **Model B total after Track B:** **`2652291736203999554258186` (`2.652292`)**

### 2. Track C — Degree-3 Survivor–Complement LP (`q=5,7`, `16,128` cols, `min_slack=0`)
- Baseline `W22A-01` (`delta=3/20`, `rho_map` OFF): `0.4938175664157342`
- `W23C-01` (deg-3 conditional moments on `u`, `delta=3/20`, `rho_map` OFF):
  - `243736946600540540975136376303 / 493614044497350000000000000000` (`0.4937804126880937`, saving `-0.0000371537`)
- `W23C-02` (independent `rho_map` soundness re-check + deg-3 sweep across `delta`):
  - `delta=3/20`, `rho_map` ON: `19931195817887736425110875282353228837812159 / 40432779326525047160433704550000000000000000` (`0.4929464694`, saving `-0.0008339433` vs OFF / `-0.0008710970` vs `W22A-01`)
  - `delta=1/4`: OFF `0.4453048830` | ON `0.4443597473`
  - `delta=3/10`: OFF `0.4215397600` | ON `0.4205271147`
  - `delta=1/2`: OFF `0.3199012504` | ON `0.3184835468`
  - `delta=3/5`: OFF `0.2878564496` | ON `0.2860843201`
- **Model B + W23C-02 (`rho_map` ON):** `2651420639209236067840610` (`2.651421`)

### 3. Track A — Whole-Stage Weighted `e_2 / e_3` Certification (`q=29, 31, 37` + Heavy-16 Scan)
- `W23A-01` (`q=29`): **PASS — BEATS Scarf!** Rigorous whole-stage `C_2 * E[e_2] <= 35511951980457678668558 / 10^24` (`0.035512`) vs `W20A-02` Scarf `0.036069` (`-0.000557`, `-1.5440%`).
- `W23A-02` (`q=31`): **NO-GO** whole-stage (`0.031290` vs Scarf `0.030880`, `+1.33%`, dominated by `e > 5M` tail).
- `W23A-03` (`q=37`): **BEATS Scarf** under `I_p in {0, 1}` convention (`C_2 * E[e_2] <= 0.030501` vs Scarf `0.030783`, `-0.92%`). Caveat: extending to multiset `w_p = v_q * I_p` for the `116/1102` survivors with `v_q >= 2` requires adding the `v_q(v_q-1)` diagonal excess.
- `W23A-04` (Heavy-16 scan): Exact combinatorial obstruction proved: naive `C_2 * (q^2 M_2 / 2) / BBMST = 4a(n*-a) / (n*(n*-1)) > 1` strictly for all `q`.
- **Model B + W23C-02 (`rho_map` ON) + W23A-01 (`q=29`):** **`2650863733090242477667362` (`2.650864`)**
