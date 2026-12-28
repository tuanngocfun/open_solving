# Independent geometry / lifting council (W75 Tracks 06 and 09)

**Verdict: scoped mathematical PASS; HOLD for the global claim.** Both original scripts ran directly under `python3 -B -O` (see `t06.log`, `t09.log`). The main theorem below is valid; however, the release archive describes an algebraic proof without actually supplying it, and the W75 search prints rather than rejects a counterexample to its new saturation theorem. We provide an independent proof and executable checks. This does not close Issues #3 / #4.

## Exact geometry (proof, not only search)

Let `O = (F_q*)²` in an affine plane over a finite field. Suppose a family of distinct nonempty lines covers `O` with size `n`, max parallel class size `t` and `1≤t<q−1` (the second largest direction size is `t2`).

1. The minimum number without further conditions is at least `q−1`, since a line meets at most `q−1` points of `O`. If a maximal direction is axial, a missing **nonzero** axis line has `q−1` points, all supplied by the `n−t` nonparallel lines, so `n≥q−1+t`. Otherwise a missing parallel line has at least `q−2` points, giving `n≥q−2+t`. The pencil of all nonzero slopes through origin and `t−1` translates of one pencil line attains the latter bound, but is locally redundant for `t≥2`. This recovers the Wave74 Council correction.

2. At equality `n=q−2+t`, the maximal direction cannot be axial. Scale coordinates to normalize it to slope 1, with selected intercept set `S⊂F_q`, `|S|=t`. The intercept 0 must be selected: otherwise that unselected line has `q−1` points versus only `q−2` available remaining lines. Every remaining line must therefore meet each unselected intercept line `y=x+b` with `b∉S` at one point of `O`, and these intersections must be distinct (exact saturation).

3. A remaining horizontal line must be `y=a` for nonzero `a∈S` (its intersection with the y-axis has slope-1 intercept a). A remaining vertical line must be `x=−a` for such a. A remaining oblique line `y=d x+c`, with `d≠0,1`, must have both axis-intersection slope-1 intercepts `c,c/d∈S`. If `c=0` it is an origin-pencil line; otherwise these are two *distinct* nonzero elements. For `t=2`, this makes every remaining oblique line a pencil line. Each axis direction has only one admissible line. Thus `t2=1` as proposed.

4. A stronger classification at the boundary follows: if `S={0,a}`, the allowed axis lines each intersect *every* remaining candidate origin pencil line of slope `d≠0,1` at an unselected intercept: `b=a(1−1/d)` or `b=a(1−d)`, respectively. Such an intersection lies in `O`; no overlap on an unselected line is allowed. Thus selecting either axis line excludes every oblique pencil line; there are only two allowed axis lines, too few to supply `q−2≥3` lines. Consequently, **every equality cover with `t=2,q≥5` is the full origin pencil plus one translate of one pencil line**.

### Generalization for q > t² (new, scoped lemma)

At equality, the admissible nonpencil lines consist of `2(t−1)` axis lines and `(t−1)(t−2)` off-origin obliques (one per *ordered distinct* pair of axis-intersection intercepts `a,b∈S\{0}`), totaling `t(t−1)`.

Each such nonpencil line can coexist with at most `t−2` origin-pencil lines different from slope 1. To prove this, consider the intersection slope-1 intercept `b=y−x` with pencil line `y=e x`, `e≠0,1`. For an admissible axis line this intercept is an injective function of e and excludes 0 and its own nonzero intercept a. Thus at most `t−2` intersections lie among selected intercepts. For off-origin line `y=d x+c` the intercept is `c(e−1)/(e−d)` for `e≠d`, also injective, excluding 0,c,c/d; at most `t−3` intersections lie among selected intercepts, plus the one parallel slope e=d with no intersection. All such intersections are on `O`. Pairwise disjointness on unselected intercepts is mandatory.

If any nonpencil line is present, the remaining `q−2` lines number at most `t(t−1)+(t−2)=t²−2`. Hence `q≤t²`. Contrapositive: for `q>t²`, the `q−2` remaining lines must be precisely the origin-pencil lines of slopes different from 0 and 1. Since the selected intercepts contain 0, the total covering is a full origin pencil plus `t−1` redundant translates.

**Corollary (local irredundancy only):** if `2≤t<q−1`, `q>t²`, and a covering of O is irredundant *as a family on O*, then `n≥q−1+t`. In a globally minimal congruence system projections can have redundancy, so the corollary cannot simply be inserted into the global census without proving the relevant lifting condition. Duplicated local lines can be discarded for geometry; globally distinct cosets projecting to the same local line cannot necessarily be discarded globally. This is an explicit finite-field theorem, not a proof of Erdős #203.

The theorem applies over arbitrary finite fields; the independent verifier uses prime fields only. The exact q=5 traversal in W75 checks 541,681 sets (all sizes 1–6 plus restricted n=7 maximal vertical class size 3), not all 2^28 subsets. W75 q=7 t=2 search is symmetry-reduced, complete given the saturation conditions: five normalized used-intercept sets with b=1 unselected yield five covers, no repeated other direction. For t≥3 W75 reports positive examples at q=5 and q=7, so do not extend the t=2 claim without an additional hypothesis. W75's original script does not fail if t2≥2 at t1=2 in either q=5 or q=7 search; it prints the counts and examples. The independent verifier uses explicit raising checks.

## Fiber preservation

Assume `r≥2`, positive `L,Q` with `r|L,Q|L`. A top-r fiber consists of `x0+k(L/r) modulo L`. Its residue mod Q is constant iff `Q|(L/r)`: sufficiency from divisibility, necessity by examining k=0,1 at x0=0. The same necessary condition follows for membership `x mod Q != 0` for all fibers by the same zero-base witness. This applies componentwise to the actual two-axis nonzero projection, including `r=q` when enough digits remain: `v_q(L)≥v_q(Q)+1` for prime q. Merely preserving the projection is not enough to prove line-disjointness or lifting globally. If Q is not already among modulus divisors of L, include Q in the full period L.

## Track09: exact toy models, not general bridge theorems

- M1 gives the correct union-bound CRT product `(1−14/15)(1−1/11)=2/33` from coprime LCM blocks 60 and 11; exact scalar parallel case first-block uncovered minimum 8/60 gives 4/33. Restricting other residues to odd is safe when the even residues are covered by modulus 2: replacing an even residue by an odd one cannot lose any odd coverage. Not a global claim about arbitrary affine slopes.
- M2 genuinely uses depth 0 (mod 2 at q=3), depth 2 (mod 9) and a mod 3 fiber inside period 18. Full mod-3 fiber size 36 → 8 → 4. CRT-refined fiber 9 → 2 → 0. This correctly demonstrates why omitting depth-zero lines is not generally valid, but does not exhibit linked prime orders.
- M3 correctly enumerates the 2-axis punctured torus. **Editorial defect:** the comment says “with t=1 axis-aligned line x=1, q−2 remaining vertical lines cover O” yet that family has parallel multiplicity q−1, not 1. It is not a witness for the axis-max bound's t=1 case. The actual numerical assertion is only a remainder cardinality, and the printed bound is correct under the specified maximal-class hypothesis.
- M4 finite truncation examples verified exactly: cutoff sum 167/385 < 1/2 and uncovered product 48/77 > 1/2; extension crosses both thresholds. The empty prime pool p≤11 can miss tail prime 13 covering all three synthetic targets. This is a valid caution, not a tail bound for actual order-supported cosets.
- M5 nine examples check the correct iff as above. B1–B5 genuinely printed and explicitly OPEN. Their specification alone cannot remove the mathematical gaps; B1 should mention projection moduli when defining L.

## Governance and return

The narrow theorem and repaired models warrant archival publication with this proof and reproducibility artifacts, but not merging the overall proof or closing Issues #3/#4. No external submission. Track06/09 do not establish necessary support for the entire H3 classification, finite certificate completeness, or a global unrestricted cutoff-free obstruction. 
