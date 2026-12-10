# Covering-system submission draft for author review

This draft is separate from the [finite-square submission](SUBMISSION.md).
No new public evaluation is claimed. Do not use the “settles the
problem” category or infer a referee verdict from the local replays.

**Problem number:** 203
**Category:** A verified partial result (a case, a bound, an exact value).
The verification here is an exact replay, not prior acceptance by the site.

**Links:** Give permalinks to the [paper PDF](binomial-hybrids/paper.pdf)
and this revision’s [reproduction index](combined-screen/README.md),
one per line. The index points to the individual proof notes and scripts.

## Write-up to adapt

These are partial results on covering systems for Erdős Problem #203.
Let \(e_p=\operatorname{lcm}(\operatorname{ord}_p(2),\operatorname{ord}_p(3))\)
for each prime \(p>3\).

1. No finite pure cover has only 53-smooth joint orders at most 100,000.
2. No finite pure cover has all joint orders at most 35,000, with no smoothness restriction.
3. Every finite pure cover and every finite polynomial-coset hybrid
   of Theorem 4 requires at least 1,200 distinct primes \(p>3\), with
   no restriction on orders or period. Here the extra cosets are
   those contained in an active odd-power locus \(q\mathbb Z^2\)
   or the active fourth-power locus \((2,0)+4\mathbb Z^2\).

The method uses a mod-36 distribution, local line deletions and
independent block bounds. The bounded replays check complete pools by
gcd residual division. The cardinality replay works on the unpeeled
35,000-order census and controls arbitrary larger orders analytically;
in particular the first threshold-crossing support is evaluated before
pruning its descendants. The hybrid replay checks noncubes and cubes
separately, with worst upper bounds 0.991267629940 and 0.948316868427
respectively (rounded; the comparisons are exact). Review the written
arguments as well as the Python replays. The latest results are not
formalized in Lean.

The earlier [43-smooth review](https://erdosproblemaday.com/submission/nnc2bz)
covered only its pinned proof. The previous pure order-28,000 result is
credited in the manuscript to [S. Ambepitiya](https://erdosproblemaday.com/submission/p373ba).
Neither prior review covers these new results. No claim is made to
settle the existence of a multiplier in the original problem.

## AI and independent checks field

Suggested disclosure, to be corrected by the submitter before sending:

> OpenAI ChatGPT (Miso; exact model version not displayed) developed the
> mod-36 arguments and wrote and ran the exact Python replays. Google
> Gemini 4 Neon suggested deletion schedules and reviewed the threshold
> and hybrid cases. Anthropic Claude’s public review was for the earlier
> 43-smooth result, not this package. No independent human verification
> is claimed here.

Add the actual model versions if known and describe only checks the
submitter personally carried out. The optional credit name and required
reply email belong in the form, not this public draft. Leave publication
consent unchecked for private email feedback; opt in only deliberately.
