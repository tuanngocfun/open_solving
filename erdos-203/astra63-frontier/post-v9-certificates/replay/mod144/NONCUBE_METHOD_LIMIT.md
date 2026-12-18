# A finite obstruction to this noncube scorer at budget 2,548

This is a **method limit, not a covering result**. The mod-144 block
scorer in this directory keeps the five anchors `(5, 7, 13, 19, 17)`,
the same odd-coordinate deletion schedule, and an independent
worst-offset bound for each non-anchor prime. On the noncube anchor
orbit represented by `(0, 3, 0, 9, 0)`, this scorer cannot certify
exclusion of the budget 2,548: its best cap is at least **1.0146201293**.
The bound already follows from genuine rows of order at most 40,000;
it does not use phantom unseen rows or any estimate for the infinite
tail.

For a legal probability law on this orbit, let $w_x$ denote the mass
of each safe coset of $K=\langle(12,24)\rangle$. The cap for a
primitive row projected to $(h,a,b)$ is its positive coefficient
times $\max_t\sum_{x: ax_1+bx_2=t\bmod h}w_x$. Multiplying
$a,b$ by a unit only relabels offsets. One may assume a $K$-invariant
law here: translations in $K$ preserve the anchor complement and
permute each row's residual target classes. Averaging over $K$ does
not raise any of the individual maximized caps by convexity. The
clipped score is nondecreasing in these caps.

The JSON witness fixes 171 entries of group B (the largest genuine
caps, independent of the base law) and an explicit list of 2,377
genuine A/C rows. Group A consists of orders supported only on 2 and 3;
B is coprime to 6, and all other orders are in group C. The unclipped
score of the selected rows is bounded from below by replacing each
rowwise maximum with the stated probability mixture of targets of its
profile. The weighted score is now one affine functional of the law.
Checking it at each of the 857 safe cosets gives a lower bound for
every probability law. This is a rational dual witness: the
checker verifies it directly, with no optimizer.

If the sum of all genuine A caps is less than 1, clipping is inert on
all the selected rows. Otherwise, put all genuine A rows in the
budget, choose no B rows, and fill the remaining slots with genuine
C rows. Every C cap is at least its coefficient divided by $h$,
since the $h$ target classes partition the law. The exact checker
confirms this second branch also gives the stated lower bound after
clipping. Adding any unseen contributions cannot decrease a maximum
of this monotone scorer.

This obstruction does not preclude other anchor/deletion choices,
a measure adapted to additional offsets, sharper union geometry,
or a larger census with a different method. In particular it does
not assert the existence or nonexistence of a cover with 2,548 primes.

~~~sh
python3 -B -S check_noncube_floor.py
~~~

