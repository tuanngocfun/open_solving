# Independent council — inherited schedule pure-order extension

**PASS to 50,000 and 51,000 on our own fresh census and the prior 35,000 anchor/weight schedule.** This is independent evidence, not replay of absent Wave107 ZIP and not its reported tighter 0.983567901293 bound.

The separate `council_independent.py` imports no project verifier. It factors each order by trial division, repeats simultaneous reverse prime-power peel (holding fixed unaffected digits, strict removed-row count < q), verifies all anchor eligibility on the surviving core, checks actual projected direction and fixed character bijections, reconstructs all 12 offset orbits, and computes each projected coset by actual modular residue `2^(e/d*x)3^(e/d*y) mod p` for d=gcd(e,36). This bypasses the specialist profile/CRT implementation. Every integer vector is checked for nonnegative exact mass 10^9 and no fixed-anchor hits. All A and B block masses are <=1. Every exact bound on all 12 orbits matches the specialist in both modes, and council B/BO outputs are byte-identical.

| cap | full pool | post-peel | exact worst bound | status |
|---:|---:|---:|---|---|
|50000|7871|2200|7049228058531954104786030087386355404603/7060499441706335060762726400000000000000|strict|
|51000|8017|2223|7056220724428886173259740979866184255803/7060499441706335060762726400000000000000|strict|

At each cap, all **241 odd anchors** are unique and present after peeling, with v_q(e)=1 and distinct primitive projection lines within their group; the four fixed anchors survive. For k distinct anchor directions modulo q, the deleted union has at most kq-(k-1) points (every new line intersects a previous line), so at least (q-1)(q-k+1) remain. A leaf with at least one transverse anchor has at most q-1 points of its q-point line remaining, hence conditional mass <=1/(q-k+1). At k=1, parallel leaf cost factor q/(q-1) and transverse factor 1. Extra q-primary higher digits remain uniform. Different odd CRT coordinates condition independently. Given the fixed 2/3-center weights and independent odd-coordinate measures, the pure 2/3-only block and coprime-to-6 block are independent; their capped union is A+B−AB, with mixed block C added by union bound. Iterated peel reverses by choosing the next high digit avoiding fewer than q excluded lines, which extends a point avoiding the core to an avoiding point for the full bounded pool. No lower-bound inference from a failed upper bound.

Scope only pure one-target-per-prime model with all exact joint orders <=51000, conditional on complete regenerated census (separately verified). Does not establish unrestricted cardinality1292, hybrid closure, or a general Erdős #203 solution. PR2 and Issues3/4 remain HOLD/OPEN awaiting source and original acceptance requirements.

Reproduce beside census/ via `python3 -B council_independent.py` and `python3 -BO council_independent.py` in mod36/.
