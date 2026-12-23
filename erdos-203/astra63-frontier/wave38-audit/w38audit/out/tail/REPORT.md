# Index≤2 exact infinite first moment and counterexample to uniform α-distortion

## Exact certificate

For index i=(p−1)/e_p∈{1,2}, prime p=i e+1. For fixed r=P⁺(e), all e are r-smooth with v_r≥1, and
$\sum_e 1/e$ converges absolutely via a finite product of geometric series. Restrict candidate indices by necessary mod24 tests: i=1 requires a=v₂(e)≥1 and cannot have both a≥3 and b=v₃(e)≥1, because p≡1 mod24 makes both 2 and 3 quadratic residues. For i=2 both 2,3 must be quadratic residues; p≡±1 mod24, so e≡0 or11 mod12, hence either a≥2,b≥1 or a=b=0. Our branch allows all odd coprime-3 e rather than only e≡11 mod12, a conservative relaxation.

Use wheel M=385=5·7·11. For r≥23, all true p>r>11 and so gcd(i e+1,M)=1. At each prime u≤r, valuation states (u^v mod M,min(v,c)) are eventually periodic, even if u divides M. Each initial state contributes u^{-v}, and each periodic representative contributes u^{-v}/(1−u^{-period}). Compute exact rational weights but ceil each coefficient at S=10²⁴. Combine by residue multiplication convolution, using integer product sums and ceil /S. All coefficients nonnegative, so every round is outward. The 2/3 states track branch admissibility exactly at this relaxation. At each r, force v_r≥1. Sum final residue pairs admitted by wheel. This upper-bounds the generic infinite mass.

Enumerate every finite candidate with p=i e+1≤X by exact sieve of largest small factors and an inductive smoothness bit. Subtract the **floor** of S/e for each generic finite candidate. Reinsert only genuine p via primality and simultaneous minimal subgroup order checks, **ceiling** S/e. Thus finite genuine head plus infinite generic remainder bounds true first moment over all p, not just p≤X. No bare assertions, floats, or external dependencies.

For X=5M and r∈[23,199], 202005 generic finite candidates, 38064 genuine finite rows. Summed generic infinite upper=2064705305157410510626525/S, generic head lower=1973540928029263670446733/S, tail upper=91164377128146840179792/S. Genuine head upper=539338263364051820133961/S. Total unconditional first moment ≤630502640492198660313753/S (<0.630503). This differs from Wave37 all-index finite sample by scope. It neither bounds all indices nor permits a uniform BBMST reduction.

Replay: python3 -B -O alpha_index2.py > alpha_index2_5m.json

## Actual rank-2 witness against uniform distortion transfer

At q=23, six genuine index≤2 rows
(p,e)=(47,23),(139,138),(277,276),(829,828),(1657,828),(3313,1656).
Choose m≡−1 modulo all six, m≡1 modulo the eight B0b anchors (5,7,13,17,19,37,73,97), m≡1 mod6, and include only those anchors and the six rows before future r=29 target rows. The predecessor zero point survives the anchors. No lower 5/7 bad rows are needed. The six q23 active affine lines through origin have slopes 6,14,15,20,12,1 modulo23, verified by group-character maps. Distinct directions imply union cardinality 1+6(23−1)=133, hence α_cond=133/529>.15. The pointwise derivative on nonhits is exactly 1/(1−.15)=20/17, regardless of low unconditional means.

Actual future pair (4003,4002),(22679,11339) has distinct r23 projected normals and largest order factor29. Let L=1632816, choose k=354960 with k≡1 mod23 and k≡0 mod L/23, ell=0. CRT chooses m=8915165125770799820875568479827421 respecting all anchor and six-row residues, m≡2922 mod4003 and m≡4251 mod22679. Both future target rows hit at (k,0). Their q23 projections intersect precisely in (1,0), outside all six bad lines. Thus the target pair's q23 fibre intersection, not merely an isolated coordinate point, has mass inflated exactly 20/17.

Meanwhile the fresh proven unconditional index≤2 sum for stage23, **over all prime magnitudes**, is ≤80823974020463147047717/S (≈.080824 <δ=.15). Even replacing the finite sample by a rigorous infinite upper cannot justify using this number as a pointwise fibre α. The six witness rows alone have uniform marginal mean95/1656, much smaller than the true conditional fibre α. The actual pointwise derivative exceeds any D proposed via $1/(1-\alpha_{\mathrm{unconditional}})$. This does not disprove a separate average pair-specific analysis, but does invalidate a uniform transfer or naive use of the raw Euler factor ratio for such support.

Replay: python3 -B -O q23_witness.py

## Sound direction for further work

For real fibre bad fraction α and threshold δ, derive the secant bound

```math
\frac{1}{1-\min(\delta,\alpha)}\le1+(D-1)\min(1,\alpha/\delta)\le1+(D-1)\alpha/\delta.
```

For future target pair predecessor event E, integrate the second term against the actual predecessor law. A bad row e=r^v·s contributes at most r^{-v} times its earlier event B^−; therefore $\mathbb E[\alpha\mathbf{1}_E]\le\sum_p r^{-v}\mu_{<r}(E\cap B^-_p)$. This is a new triple-event intersection budget, not a scalar first moment. Under uniform CRT the event E depends on projected period L_E, and conditioning on any congruence mod L_E gives an upper fraction gcd(s,L_E)/s for the new primitive congruence: at each prime-power coordinate the unspecified digits supply the required uniform residue modulo the missing power, or incompatibility gives zero. Thus a coarse proven positive predecessor-distortion density cap on union support E∪B can majorize this term using a support-dependent series $\sum\gcd(s,L_E)/e$ times distortion factors from newly admitted support. This series is finite under index≤2 and smooth fixed r; exact residue convolution and finite-head subtraction remain available. Take the minimum of the resulting valid **absolute** target mass cap and the old positive cap. Never combine with refined affine/ρ coefficients without independently showing compatible same-law triple caps. The saturation witness shows some targets cannot improve. No numerical ledger credit awarded.
