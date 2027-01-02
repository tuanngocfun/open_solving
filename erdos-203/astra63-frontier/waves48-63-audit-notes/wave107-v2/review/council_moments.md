# Independent council, W107 track 3/4

**Vote: scoped RELEASE for root census and necessary pure-branch calculations; HOLD on full H3 elimination/transfer and characteristic-zero proof.**

I reviewed the W106 definition `U(c,d,k)=[z^k](1+z)^c(1+ez)^d`. Its quadratic after multiplying by two is `c(c−1)+2cde+d(d−1)e²`, not the W107 polynomial with c,d exchanged. At c+d=p and e=−8, Fermat implies the actual quadratic mod p is `9d(9d−7)`; d nonzero, p≥5, hence 9d=7, i.e. the swapped-label law is consistent only if the label convention is recorded and transformed. This is necessary U2 vanishing, not existence of a cover. The orientation concern is genuine.

I independently implemented repeated-multiplication coefficient recurrence and Cramer determinant solution of active columns, then checked every necessary row at each weight. This does not import the other agent's Gaussian elimination code. Exact sample results under -B/-BO:
- (c,d,p,e)=(2,3,191,116): h2 excluded w4; h3 excluded w3.
- (15,3,19,10): h2 excluded w4; h3 not excluded through w6.
- (5,16,97,48): h2 not excluded through w6; h3 excluded w6.
- (3,29,37,19) and (41,40,409,178): both survive necessary rows through w6.

All five reproduce, byte-identically in both optimization modes; 265 joint pure-branch exclusions counted from specialist's 1373-row file. The 265 count itself is a tally of specialist's full run, not a second full replay. Normalization to h2=1 (h3=0) or h3=1 (h2=0) is conditional on splitting of the actual distinct cubic A; a split pure cubic gives the needed square/cube root for scaling. It is not a treatment of arbitrary h2,h3. The reciprocal series must not be truncated as though A/B elementary. Only C,D active coefficient lengths truncate. 

Mixed h2*h3 nonzero was not solved, and failure to find contradiction is not witness of a cover. Track3 includes NotImplementedError builders, so no completed characteristic-zero splitting analysis and no all-prime cover classification. No link mapping these roots to original arithmetic rows or elimination of all 48 ledger rows has been made. Maintain Issue #4 OPEN, PR #2 HOLD. Reproducibility: council_moments_check.py with specialist moments/pure_low.json, both modes; accompanying logs.
