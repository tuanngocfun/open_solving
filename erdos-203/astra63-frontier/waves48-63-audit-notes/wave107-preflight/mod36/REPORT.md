# W107 preflight: existing mod-36 proof extension, independent of W107 package

Input is fresh independent census `../census/pool.txt` (p,e), produced by census specialist through 60000. The verifier uses unmodified prior repository code and certificates pinned to 8fe3586: `screen_smooth_47.py` (reverse prime-power peeling), `verify_mod36_smooth53.py` (exact Fraction coefficients and 12 orbit weights), `data/order35000_mod36.json` anchor list, and `data/smooth53_mod36.json` weights. Reuse of anchors is explicitly checked by coefficients on every core. No candidate W107 assets used.

Both `python -B audit.py` and `python -BO audit.py` produced byte-identical outputs; likewise for `audit_extension.py`. Decimal figures are descriptive; exact Fraction bounds and 12-orbit lists in JSONL are authoritative.

| cap | pool | core | worst exact decimal | strict |
| --- | --- | --- | --- | --- |
| 35000 | 5713 | 1704 | 0.961318584788 | yes |
| 40000 | 6443 | 1850 | 0.969452622433 | yes |
| 45000 | 7171 | 2071 | 0.992624563776 | yes |
| 50000 | 7871 | 2200 | 0.998403599736 | yes |
| 51000 | 8017 | 2223 | 0.999393992265 | yes |
| 52000 | 8148 | 2247 | 1.000340597201 | no |
| 53000 | 8296 | 2272 | 1.001265515313 | no |
| 54000 | 8445 | 2303 | 1.002449889245 | no |
| 55000 | 8586 | 2333 | 1.003553907584 | no |
| 60000 | 9299 | 2538 | 1.036059537874 | no |

51000 strict worst = 7056220724428886173259740979866184255803 / 7060499441706335060762726400000000000000. This extends the established prior bounded pure-cover method, contingent on the complete exact census. It does not independently reproduce the W107 *specific* stronger 50000 margin, changed optimization or unrestricted hybrid/cardinality claim. Nonstrict cases are inconclusive, not covers. No maximum possible cap inferred.
