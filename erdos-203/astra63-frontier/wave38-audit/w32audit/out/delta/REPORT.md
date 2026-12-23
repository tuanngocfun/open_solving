# Wave 33 independent variable-distortion audit (conditional, not a solution)

## What was actually reproduced

The supplied W32 script prints the three advertised finite Euler products under
both normal Python and `python -B -O`: 1.193854115, 1.311514559, 1.507537554
(floored at 1e9). Its local identity is correct. But it has 6 bare assertions
(disabled by `-O`), one floating literal in the sieve, **no input stage ledger**,
no computation of the actual stage sums after a new schedule, and no infinite
suffix reconstruction. Thus it is not a certificate of the claimed −0.171945...
increment. This is a proof gap, not proof that the final numerical inequality
is false.

## Counterexample to the proposed transfer

The unrestricted local ordered-pair sum is
`F(r,D)=1+D(3r-1)/(r-1)^2`: sum D/r^max(a,b) over (a,b) != (0,0), where
there are 2m+1 pairs with max(a,b)=m. Increasing D from 20/17 to 4/3 changes
the unrestricted sum by F(r,4/3)/F(r,20/17), but changes **each term with nonzero
support at r** by 17/15. These ratios differ strictly. Likewise 10/7 versus
20/17 gives 17/14 on nonzero support.

Concrete genuine index-1 rows (independent modular order tests in
`verify_counterexample.py`):
* q=223, p=470531, order=470530=2·5·211·223;
  p=2677, order=2676=2²·3·223.
  A pair sum restricted to these endpoints changes by 17/15, beyond
  the alleged predecessor ratio 573019/571755.
* q=2011, p=8056067, order=8056066=2·2003·2011;
  p=24133, order=24132=2²·3·2011.
  The ratio is 17/14, beyond predecessor ratio 39831153/39816133.

The admissibility/surviving/affine-reduced row sum is not an unrestricted
Euler product; its support can be concentrated. Hence a product ratio on the
unrestricted sum cannot be applied multiplicatively to a reduced stage
without a separate domination proof. Model B pooled 5/7 weighting is not the
issue in these examples; its multiplier is unchanged.

## Conditional repair: absolute positive increment

Fix a static nonnegative envelope of ordered pairs after the old proof's
composite deletions, diagonal deletion (if used), and geometric savings.
For every pair write its generic cap kernel as
`K_D(x,y)=a(x,y) * ∏_{r<q, r|lcm(x,y)} D_r`, with `a≥0` independent
of the changed D_r. Model B's pooled 5/7 multiplier (either 1 or 17/20
relative to separate caps) is fixed. The surviving envelope replaces some
`a` by smaller nonnegative coefficients, or deletes terms. If D_new≥D_old,
the increase in that envelope is bounded by the increase in the unrestricted
generic kernel with the wheel restrictions alone. In particular this does not
require any statistical independence of active predecessors.

Let P_q(D)=∏_{5≤r<q} F(r,D_r). The inherited W19A08 generic bound with fixed
prefix wheel is C_eff*w*P_q(D)/(q−1)^2. For a changed schedule strictly
beyond the fixed wheel prefix, the same bound applies to the positive
difference, because each fixed suffix valuation pair supplies a unit
shift to the prefix wheel and all coefficients of the difference are
nonnegative. Thus add
`ΔM_q=C_eff*w*(P_q(new)-P_q(old))/(q−1)^2`
to the old **moment** upper bound, not to the old charge. Then multiply by
the correct new local charge coefficient. Use P_new upward and P_old downward
at scale 10^24. Apply no fresh relative Model B discount to ΔM_q.
All old correction lower bounds are retained only insofar as they are
supported by the static pair-envelope formulation: pruning, diagonal removal,
and the fixed affine/direction geometry caps are independent of δ changes and
increasing D scales their nonnegative contributions monotonically.
Do not apply this transfer to an independently optimized first-moment/Scarf
charge with changing optimizer, or to a different reference law.

For [211,499] W30-S9 uses C₂(q)q²/2, where with a=qδ and n=max(2,floor(2a)),
C₂(q)=(n−a)/(q(1−δ) choose(n,2)).
The maximizing integer follows from successive coefficient differences having
sign 2a−n−1. Use this exact factor at both old and new δ.
For q≥503 the inherited factor is 1/[4δ(1−δ)]. The old moment bound is taken
from explicit W24 q_final, or from **old stage upper divided by old factor**
when only that final output is available, rounded upward. This is valid only
where the old stage was itself an upper bound on that moment times that factor.
This condition is verified structurally for W30-S9's selected rows in
[211,499] (old correction raw coefficient, not the invalid W24 Scarf minimum),
and [503,1999] (all 208 winners are cross_upper using continuous stage factor).
The four invalid old minima are already restored: q=211,257,317,389.
The repaired sum q211..499 is 307157455201991108849821/S.
The q503..1999 selected sum is 417069503880990739148313/S.
The W24 q2003..15173 sum is 256530600160071372519178/S.
They sum to 980757559243053220517312/S.

**Scope**: this is an independent arithmetic certificate for a *conditional
static-envelope transfer*. It does not regenerate W24 DFT producers, W30-S9
cross corrections or prove all inherited geometry. A source-level proof of
the static-envelope interpretation is required before promotion from
CONDITIONAL; if any selected row is a bound on the true moment but not on
the static majorant, it cannot be reused by this transfer.

## Infinite suffix

Use W19A08's inherited fixed-prefix uniform wheel upper:
* Q0≥2003: prefix1009, w=483746185419315208017331/S;
* Q0≥211: prefix101, w=509513958059491394227440/S.
The suffix head recomputes all predecessor products and sums, using an
odd-only complete sieve through 50,000,000. The uniform Model B transfer
R is still valid since all changed coordinates r≥211 are units modulo
385 and the bound was taken over all unit shifts. Pooling 5,7 remains fixed.
No old suffix scalar is rescaled by an unconditioned Euler ratio.

Beyond 50M, keep δ_suf ≤1/4, hence D≤4/3. For p>1,
F(p,4/3)≤(1−1/p)^(-4): multiply by (p−1)^4 and subtract the numerator,
giving (10p²−8p+1)/3>0. Therefore W30's analytic R_RS=(579/577)^4 and
integral using log(50M)>17 still apply after replacing P(50M) by the
variable-schedule product. The RS proof itself and the prefix-wheel/Model B
uniform transfer remain inherited assumptions; positive outer integration
does not require unchanged δ before 50M. The local suffix charge divisor is
4δ_suf(1−δ_suf).

## Exact candidate results (all conditional, S=10^24)

Baseline Wave30 fresh suffix 2323833265210098180870209/S, not Wave32 LP
or 4-ell exploratory deductions. All unchanged q below Q0 preserved.
* **Q0=211, δ=1/4 through infinity:** old finite 980757559243053220517312/S
  → 792136683957913377056632/S; total positive moment increment
  94513888436369095111423/S; suffix 93516988932662953481898/S
  → 93521765059088847556795/S. Global
  **2135217166051384231484426/S** = 2.135217166051384231484426,
  numerical gain 188616099158713949385783/S.
* Q0=503, δ=1/4 through infinity (conservative prefix101):
  2155453561700593160188853/S.
* Q0=2003, δ=3/10 finite, suffix δ=1/4: old finite
  256530600160071372519178/S →170512309582024302560838/S; suffix
  80826227148156946724229/S. Global 2225124212847545104154200/S.
* Q0=2003, δ=3/10 finite, suffix revert δ=3/20:
  2255943627841092243524172/S.
* **Suffix-only** δ≥15187=1/4, unchanged all finite stages:
  suffix 67701929467963067176265/S; global 2298018205745398294564576/S.
  This has the simplest compatibility proof because no finite charge changes.

These results remain over 2.1, not <1, and concern only the restricted
finite-periodic covering framework. They do not resolve Erdős #203.
Earlier release bounds untouched. No external submissions.

## Replay

Run from this directory. Three pinned inherited JSON inputs are included.
```sh
(cd inputs && sha256sum -c SHA256SUMS.txt)
python3 -B -O reprice.py --ledger211 > regenerated_ledger211.json
cmp regenerated_ledger211.json ledger211.json
```
The standalone counterexample script verifies genuine order rows independently
and inspects the pinned supplied verifier in inputs/.

## Follow-up: exact piecewise grid search

The 1,331 grid candidates tested in `schedule_search.py` use δ on
[211,499], [503,1999], [2003,15173] independently, each in
{6/40,7/40,...,16/40}; δ_suf=1/4. A normalized independent positive
suffix recurrence with initial product 1 gives a uniform upper bound
linear in P(15187), and all finite stage increments use the same fixed
prefix101 wheel. The best grid point was (9/40,11/40,13/40), yielding
2114178560256049656239716/S. This is only the best tested grid point,
not a global optimization theorem. A full direct 50M replay and stage-wise
ledger for this choice is supplied as `ledger_grid.json`, generated by
`python3 -B -O reprice.py --ledger-grid`.
The supplied original producer verifier is copied to `inputs/` for AST
audit, so the counterexample and replay no longer require access to the
original W32 source directory.
Full direct replay improves the conservative normalized-grid rounding slightly:
new finite 760001171486120876772069/S, positive raw moment increment
99128138294574422116468/S, suffix 104618671735530648357688/S, and
**global 2114178560256033532000756/S**, a reduction of
209654704954064648869453/S against the Wave30 fresh-suffix baseline.
