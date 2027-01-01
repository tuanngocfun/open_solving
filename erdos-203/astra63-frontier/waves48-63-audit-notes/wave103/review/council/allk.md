# Council peer review: H3 All-k and actual-prime transfer

**Vote: scoped PASS for normalized minor determinant and finite diagnostics; HOLD Issue #4.**

For w=2r and c,d>=w, subtract first normalized column B from C and D. Their linear entries are -w and -w eps respectively. Replacing D-B by (D-B)-eps(C-B) yields only the quadratic difference w(w+1)eps(eps-1)/2, so the determinant is w^2(w+1)eps(1-eps)/2 = 2r^2(2r+1)eps(1-eps). This identity is an integer polynomial and can be reduced mod p. In odd characteristic, p|r gives rank 1; otherwise p|2r+1 or eps in {0,1} gives rank 2, else rank 3. For p>=5 under eps=-2^a3^b, eps is nonzero, yielding the stated rank-drop iff for the minor.

An independent sieve and odd-part modular exponent check reproduces 155 of 1227 primes whose generated subgroup excludes -1. That is slope-safe, not safe for unrestricted r: p=23 is slope-safe but r=23 gives rank 1. Fixed-r characteristic conditions remain.

At eps=1 the two adjusted columns coincide; the r=1 augmented determinant against RHS -A is 6 binom(c+d+1,4). Nonzero over Q for c+d>=3, this may vanish in finite characteristic. Independent literal augmented-matrix Gauss elimination for the 83 slope hits (39 primes) yields 25 consistent and 58 inconsistent systems, matching each of the 25 prior cases exactly. Thus the characteristic-zero obstruction cannot close finite-field survivors; these consistent minor systems are not actual covers. Finite-slope valuation conclusions also require checks of numerator zeros and original reciprocal coefficients. Leading coefficient in formal eps does not control all nonzero finite eps. This does not establish closure of original H3 or actual-prime transfer uniformly over (r,a,b).

Reproduce: python3 -BO allk_peer.py (checks output against independent_BO.json in the recorded audit path; uses direct augmented rank rather than determinant shortcut). See allk_peer.json.
