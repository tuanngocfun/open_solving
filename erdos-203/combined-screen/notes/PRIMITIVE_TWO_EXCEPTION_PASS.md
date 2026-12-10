# One bounded projection pass for two exceptional primes

Input: the 309 unordered pairs in the
[conditional-71 certificate](PRIMITIVE_CONDITIONAL71.md).
The full-order portion of a hypothetical cover is still unlimited.
A bound below 1 excludes its pair; a bound at or above 1 is
inconclusive, not evidence of a cover.

The pass uses only affine-line deletions on odd CRT coordinates.
It does not iterate over triples, or over a new family of schedules.
It tries the ordinary certificate and two fixed refinements: the
existing conditional \(5\to7\) certificate, and one fresh mod-840
replay which deletes a line at 43. This was chosen because the most
frequent exceptional prime in the input is 431, of order 43.

## Uniform projection deletions

For a row whose order is divisible by an odd prime \(r\ge5\),
its \(r\)-primary hit set projects into one affine line mod \(r\).
Forbid that line at the reference stage \(r\), before applying
the original BBMST kernel. This extinguishes the row for every
offset. When deleting \(n_r\) lines at that coordinate the
reference density cap relative to uniform is
\[
c_r=\frac{r}{r-n_r}
\]
because the excluded union has at most \(n_r r\) points mod \(r\).
The estimate covers coincident, parallel, and intersecting lines.
An empty exceptional hit can be handled by choosing any line.
With no deletion use \(c_r=1\).

A reference change at the current stage \(q\) multiplies its
second-moment charge by at most \(c_q^2\). An earlier change at
\(r<q\) multiplies a pair bound by at most \(c_r\), once, and
a later change preserves the previously charged marginals.
Thus if \(T_q\) is the certified majorant before the additional
deletions, a valid upper bound on the **increase** in the
full-order charge is
\[
\sum_{q\le997} \left(c_q^2\prod_{r<q}c_r-1\right)T_q
\]
plus the corresponding scalar-tail bound. The replay isolates each
\(T_q\) using an upper cumulative endpoint minus a lower preceding
endpoint, not a subtraction of two upper endpoints. Above 997 use
the product of \(c_r\) for all head deletions and \(c_r^2\) for
all suffix deletions as a uniform upper factor. The base-only
charge is unaffected by deletions on odd coordinates. Any
undeleted row costs at most its original \(w(e)\) times \(c_r\)
for each deleted coordinate \(r\mid e\).

The pass tries either leaving a row undeleted or each of its
available odd projections. If two rows choose the same coordinate
it uses \(n_r=2\), not the product of two successive one-line caps.
When both orders contain only 2 and 3, neither has such a
projection. For these rows the base-overlap deduction below is
the available improvement.

## Two fixed refinements

* **43 replay:** For any selected exceptional row of order divisible
  by 43, use a reference conditioned off its projected line.
  The new original certificate multiplies the distortion density
  cap at 43 by \(43/42\), only when a later pair constrains 43.
  It multiplies the stage-43 charge by \((43/42)^2\), and leaves
  the other thresholds unchanged. Every pair-complement component
  uses the same inflated earlier cap. The suffix envelope already
  includes the capped 43 factor once. The other row can be charged,
  or can be deleted at a distinct coordinate using the replay's
  new incremental bounds. Same-coordinate collisions instead use
  the ordinary simultaneous recipe above.
* **Conditional \(5\to7\):** If the selected exceptional row has
  order divisible by 35, its hit implies a fixed line condition
  at each of 5 and 7, so the proof for 71 works unchanged even if
  there are additional primary conditions. An undeleted other row
  has its ordinary mass cap, multiplied by \(7/6\) only if it
  constrains 7. Alternatively delete its projection at \(r>7\).
  All charged terms affected by the additional deletion are at
  stages \(q>7\), where the conditional kernel's pair multiplier is
  at most \(7/6\). The conditional incremental bound is therefore
  at most \(7/6\) times the ordinary incremental bound for the
  new projection alone. We do not reuse this overlay at 5 or 7,
  where the trigger measure or reference would itself change.

## Base-only exceptions: guaranteed forest leaves

The original uniform base bound uses the certified
[full-order forest](PRIMITIVE_THREE_ODD_COORDINATES.md). For an
exceptional row supported only at 2 and 3, try attaching it as
a new leaf to one of the verified small full-order anchors
\(5,7,13,17,19,37\). These anchors are already among the original
forest vertices, with dummy cosets if missing from an actual cover.
If the local directions are transverse at each shared primary prime,
the guaranteed overlap is \(1/(e\,e_{\rm anchor})\) for all offsets.
Subtract the largest such overlap for each new leaf from the union
bound. If both exceptional rows are base-only, attaching both as
leaves still gives a forest. All projection variants retain the
same uniform base, so this deduction can be combined with any of
them.

## Result and stopping point

The fresh projection-43 trace has exact numerators at scale \(10^{16}\):
head 9191472809020063, unit-shift envelope 1835511073020830292,
finite suffix 517363156703842, and infinite suffix 2372549986575.
Only the head and suffix charges are added, for a full-order
upper bound \(0.971120851571048\) under that reference.

| Input group (groups may overlap) | Tested | Excluded | Inconclusive |
|---|---:|---:|---:|
| All pairs | 309 | 245 | 64 |
| Contains 431 | 120 | 120 | 0 |
| Contains 73 | 97 | 87 | 10 |
| Contains any of 23, 47, 71 | 80 | 30 | 50 |
| Both orders supported only at 2 and 3 | 7 | 6 | 1 |

Of the 64 inconclusive pairs, the closest bound to 1 is for
\((601,6553)\), about \(1.000061455\). The pair \((73,97)\)
is the only base-only pair left, and \((23,71)\) has the weakest
bound in this pass, about \(1.024319\). These results do **not**
establish three necessary exceptions. The existing lower bound
of two is unchanged. This is the stopping point of the bounded
experiment; no triple or quadruple census was attempted.

The [full pair ledger](../data/primitive_two_exception_pass.csv)
lists exact rational upper bounds and the selected recipe for
every pair.

## Replay

The two exact traces and the final screen use one frozen threshold
schedule and the unchanged candidate census.

```sh
g++ -std=c++17 -O3 -Wall -Wextra -Werror \
  erdos-203/combined-screen/tools/verify_primitive_residue_wheel.cpp \
  -o /tmp/erdos203_pair_wheel
python3 -S -O erdos-203/combined-screen/tools/verify_primitive_pair_pass.py \
  /tmp/erdos203_pair_wheel /tmp/erdos203_pair_pass.csv
```
