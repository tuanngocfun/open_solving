# Wave 7: next tests

1. **Keep the release scoped.** The 2,401 conclusion concerns distinct fixed
   primes in the finite periodic v9 model, not the existence of a multiplier
   for Erdős #203. An accepted arithmetic ledger does not certify the
   completeness of the upstream prime census on its own.
2. **Replace coarse finite bins with exact rows in the bounded-index branch.**
   Keep the catch-all above the finite prime cutoff unchanged. First test the
   old weights on a fixed budget of 2,499; optimize only if the exact census
   still leaves failures. The calculation must keep separate primes sharing
   a joint order and account for removed anchors exactly once. A new global
   result needs every canonical phase, not successes on a handful of them.
3. **Use truly conditional residual bounds, or stop.** At one legal binding
   phase, condition on the required previous coordinates. For head mass
   \(h\), residual \(0\le r\le u\le1-h\), and \(t=(\delta-h)_+\), use
   \((r-t)_+\le(1-t/u)_+r\) when \(u>0\): the chord bound for the convex
   function \((r-t)_+\) on \([0,u]\). Exact bitsets or a tree bound using
   intersections computed on the same fibre can price the head. Freeze
   downstream density caps. If the frozen additive certificate already fails
   on a legal configuration with an exact head and its residual charge set to
   zero, improving the tail alone cannot make that certificate pass.
4. **Narrow Lean work.** Formalize a proposition with explicit premises,
   such as slot monotonicity or prefix clipping. The uncompiled Wave 7
   specification and its Python mirror are not Lean verification.

Why the proposed marginal-product subtraction fails: on
\(\mathbb F_5^2\times\mathbb F_7^2\), let \(A\) be \(x_5=0,x_7=0\)
and \(B\) be \(y_5=0,x_7=1\). Both have mass \(1/35\) and the lines at 5
are transverse, but \(A\cap B=\varnothing\). Subtracting the product of
marginals underestimates union mass by \(1/1225\). This is a counterexample
to the generic inequality, not a claim that these exact rows occur in the
prime census. Disjoint sets of prior coordinates alone do not imply
independence under an arbitrary distorted law.
