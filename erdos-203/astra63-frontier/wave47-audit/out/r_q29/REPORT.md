# q=29, N=56 independent orbit audit

**Scope:** the finite four-direction affine-line cover census, not Erdős #203 itself.

Reproduction: `python3 -B -O verify_q29.py`. Only Python stdlib. The explicit guard function remains effective under optimized Python. The census is generated from scratch from all positive line-count partitions of 56 with each count at most 28, with slopes 2..28; strict H-blindness is tested on each representative in the S4 orbit.

Independent normalization: after permuting the four forms X, Y, X+Y, X+mY, let the first two forms be U,V. Write the third as lambda U+mu V and fourth as alpha U+beta V, with coefficients recovered by 2x2 determinants. The new coordinates X'=lambda U, Y'=mu V make the fourth slope $\beta\lambda/(\alpha\mu)$. This independently reconstructs the S4 action instead of importing the author cross-ratio. Central coefficient computed directly by binomial convolution. Every cover witness is checked on all 841 grid points and has exactly 56 distinct lines with legal offsets in the four families; canonical orbit labels are recomputed.

## Observed results

- 562 distinct strictly H-blind canonical orbits.
- Reconstructed 105 even-parity rectangle choices as actual m=-1 covers, yielding 98 distinct orbits.
- Wave 45 saved 198 survivor records are distinct, subset of the strict universe outside the 98; complement has 266 reported exclusions.
- Reconstructed 13 odd-rectangle family witnesses and 38 cycle witnesses of Wave 45 from their formulas, with 44 distinct witnesses inside the 198 survivors. 12 reported eliminations disjoint; remaining 142 exactly.
- Replayed all 56 Wave 46 stored witnesses independently: 841/841 points, correct canonical label and 56 lines. The 29 reported eliminations are distinct, disjoint from all 56 witnesses and in the 142.
- Remaining open orbit labels equal exactly the 57 saved labels, all canonical. Accounting: 562 = 98 + 266 + 12 + 44 + 29 + 56 + 57.

**Important limitation:** this script proves the universe, explicit realizable witness classifications, and disjoint set accounting. It does not independently establish the 266+12+29 elimination arguments; those must be separately audited. Thus it verifies the ledger membership of 57 *reported* unresolved orbits, not that all other 307 reported exclusions are mathematical theorems. Do not present local finite line-cover witnesses as Erdős #203 YES covers.

See `replay.log` for actual run output.
