# Independent midrange pricing council

**Verdict: CONDITIONAL PASS** for the 21 stages q=101..199 (30M head, pinned Model B, delta=3/20). This is not a full end-to-end proof of the inherited global envelope.

## Source identity and coefficient proof

The replay supplies the same ordered-weight scale-S positive pair envelopes as W27B01..03; all 21 off-diagonal values equal the archived producer values. The old W29-S2 selected stage values were not inferred from the fresh savings: we recomputed, for every q,

$$
T=Q_{pg,hi}-D_{gen,lo}-O_{gen,lo},\quad
U_{old}=\left\lceil\frac{Aq^2}{2}(T+O_{MB,hi})\right\rceil.
$$

The alternative no-diagonal candidate was no smaller, and these old values equal the actual W29 per-row selected reprice fields. Hence no hidden minimum branch can invalidate a naive subtraction from the wrong envelope.

The local inequality concerns the within-fibre union on a uniform fresh q-adic two-coordinate grid. It combines endpoint packing of deep weights, a Hunter forest of transverse shallow intersections and attachments from deep rows, and two endpoint bounds in mixed-transverse mass. The mixed coefficient certificates reduce to nonnegative integer quadratics. Their integer minimum is at zero or floor/ceil of the vertex for small s; once s is at least ceil(b/C0), the slope is nonnegative and the pure-shallow n=0 case suffices. The independent consumer recomputes A,A-D,B from neighboring integer maxima, checks the two endpoint coefficients by this minimization, and verifies 10,902 finite inequalities. The assumptions hold at delta=3/20 for all these q.

## Safe coefficient replacement

Let O be the old positive-summand upper weight of the same head-head pairs. The exact canonical kernel partitions O into five mutually exclusive classes; with cross shallow X, total mixed M, mixed transverse Y, and total deep/deep Z these weights are

* shallow nontransverse: O-X-M-Z;
* shallow transverse: X;
* mixed nontransverse: M-Y;
* mixed transverse: Y;
* deep/deep: Z.

All weights are nonnegative. The kernel assigns the same rounded comb_mb_hi used in the old whole O sum to exactly one class for each unordered pair (the numerical weight contains the ordered multiplicity). Previous-coordinate factors are upper bounds on the activation moments under the inherited law, after q^-depth normalization; q²/2 converts to unordered x_i*x_j units. No assumption that these upper bounds are tight is needed.

Apply coefficients respectively A, A-D, C_mix, C_mix-E, B, all nonnegative and at most A. Keep the nonnegative tail envelope T at A. The exact new upper charge before final rounding is this positive linear combination times q²/2. Its difference from the old unrounded expression is G. Thus ceil(new) <= ceil(old)-floor(G). This identity is sound even if pair cap upper estimates are loose, because the difference is between two upper-envelope expressions using the **same** summands, not a claimed lower bound on unknown realized intersection. Subtracting a cap on the realized overlap would not be legitimate.

## Numerical replay

- 21/21 correct prime stage identities and W29 old full source selection.
- Old source-selected sum: 261083749135717188761086/S.
- Combined per-row floor debit: 123752761078808164616/S.
- New conservative sum: 260959996374638380596470/S.
- Independently computing ceil of the directly replaced expression gives 260959996374638380596460/S, ten scaled units smaller. Keep the conservative reported debit.
- 10,902 exact coefficient checks; separate sums differ from combined per-row floor by 8 scaled units (reported correctly).

The inherited RHO/affine, generic C1/C2 corrected-tail and uniform-fibre reference-law hypotheses remain necessary. No extra credit for W24 invalid minima or DP1. The debit may be combined with a schedule starting q>=211 only if upstream q<=199 law remains unchanged, and with the q<=97 changes only if they change charge bounds rather than the actual previous-coordinate kernel. Do not stack savings that alter the reference law.

Run from the audit-workspace root:
```sh
python3 -B -O w32audit/out/midregen/council/check_replacement.py
```
The script is an independent exact consumer of the prior source ledger and the new replay output; it does not regenerate primes or pair caps itself. No global theorem claimed.
