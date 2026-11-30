# Erdős problem 203 — period 12,252,240

This research note gives a partial obstruction for pure prime covering systems whose period divides 12,252,240. The existence question in Erdős problem 203 remains open.

- [Proof and result (PDF)](period.pdf)
- [LaTeX source](period.tex)
- [Lean arithmetic certificate](Period17.lean)
- [Independent arithmetic check](verify.py)

Run `lean Period17.lean` with Lean 4.19.0. The certificate checks the finite arithmetic using `native_decide`, which trusts the compiled evaluator. The group-theoretic covering argument appears in the PDF.

Run `python3 verify.py` with SymPy 1.14.0 and gmpy2 2.3.2 to reproduce the exact factorization and bound. The exploratory programs `pool.py` and `lines.py` use the same dependencies.
