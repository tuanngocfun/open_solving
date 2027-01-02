# Independent council: W106 census and density

**Vote: RELEASE scoped exact support; CORRECT raw GCD bit claim; HOLD global extension.**

Independent `council_census.py` computes each of the two modular orders separately by reducing p−1 using its exact prime factors, then takes their LCM. All 5,713 pairs passed separate primality checking and order reconstruction. The 10k, 20k and 35k data are nested exactly; the 35k pool agrees setwise with the pinned prior repository. The two Python modes produce byte-identical outputs. The full native exact residual check of the specialist independently covers all 35,000 d, establishing completeness for this supplied finite pool; my check does not rerun the entire native scan.

A fresh Python stdlib GCD at L=32760 is exactly
`1998348989818894363820347204533936632677154450785974495113727576547164453812417027627921082326133681404440999830503381767925`.
Its length is **410 bits**, 46 relevant factors strip it to 1. Thus the original max=50 bits cannot refer to the raw GCD. The specialist's full native maximum 410 is consistent. If 50 is meant for an intermediate residue, require a precisely identified statistic, not an unqualified maximum.

Exact Fraction-weighted tail density shares for d36 in {12,18,36}: 71.880055753% over (1350,10000], 72.530496150% over (10000,35000], on 1547 and 3854 rows respectively. These are finite weighted mass ratios, not probability bounds for an unbounded cover. The W106 source density script does not itself verify the complete support or prove any new record. Prior ORDER35000_MOD36 already excludes the bounded pure-order pool using reverse peeling and weighted mod-36 anchors; the new standalone cap1427 is method progress, not a stronger global or pure result. Keep overall governance HOLD.

Replay `python -B council_census.py` and `python -BO council_census.py`, compare outputs. JSON records the independently reconstructed result.
