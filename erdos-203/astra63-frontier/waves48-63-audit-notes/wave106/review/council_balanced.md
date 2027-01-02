# Council: balanced resultant and complete local adjacent-zero obstruction

**PASS** for fixed-hole discriminants, q17 collision, corrected recurrence. Stock r=2 geometric argument is invalid because (q−2)/2 is not an integer for odd q. The specialist's recurrence is rigorous; the following independent extension removes its 2c≤q−1 restriction for all admissible excess r.

Let q odd prime, A,B⊂F_q have sizes a,b, b≥2, C,D⊂F_q have equal size c≥1, and slope m≠0,1. Write e=m⁻¹. Assume 2c=b+r with r≥1 and a≥r+3. A cover by x+y∈C or x+m y∈D requires the product of 2c linear factors to vanish on A×B. Its remainder modulo the two monic coordinate root polynomials must vanish. Top-degree monomials x^i y^(2c−i) for i<a, 2c−i<b are unaffected by reductions of other top-degree monomials (every reduction lowers total degree). In particular i=r+1,r+2 are admissible because b≥2 and a≥r+3. Their coefficients are m^c U_i, where U_i=[z^i](1+z)^c(1+ez)^c, hence U_(r+1)=U_(r+2)=0.

Logarithmic differentiation as a polynomial identity (no characteristic division required) yields
(n+1)U_(n+1)=(c−n)(1+e)U_n+e(2c−n+1)U_(n−1).
If 2c<q, e(2c−n+1) is nonzero for n=r+1,…,1, so consecutive zeros descend all the way to U0=0, contradiction.

**New extension, 2c≥q:** Since a≤q and b≤q, r≤q−3, so 2c=b+r≤2q−3 and c<q. Write s=2c−q (odd, 1≤s≤q−2). Since b≤q, r≥s. If r=s the initial zeros already give U_(s+1)=0; otherwise propagate from n=r+1 down to n=s+2. The coefficient e(2c−n+1) is nonzero for all these n. This also works for b=q. But expand
U(z)=Σ_(j=0)^c binom(c,j)(e−1)^j z^j(1+z)^(q+s−j).
In degrees ≤s+1<q, for j≤s the factor (1+z)^q ≡ 1+z^q leaves only (1+z)^(s−j), so these terms do not contribute to degree s+1. Only j=s+1 contributes and
U_(s+1)=binom(c,s+1)(e−1)^(s+1)≠0 mod q,
because s+1≤c<q. Contradiction. Thus no such balanced cover exists for any admissible excess r, not just r=1,2. This is a local obstruction, not a global H3 classification.

For r=1, b=q−h, h even, 2≤h<q, c=(q−h+1)/2, U2 times 8 equals (h−1)((h+1)(1+e²)+2(h−1)e). Since h−1≠0 mod q, the discriminant −16h applies when −h is a quadratic nonresidue. Degenerate leading coefficient h+1=0 causes no nonresidue case. For h=2 the quadratic 3e²+2e+3 evaluates at 3/2,2/3 to 51/4,17/3, respectively: exactly q=17 among primes≥5, collision of necessary conditions only.

Independent test generates coefficients by direct binomial convolution, compares recurrence, checks adjacent non-vanishing for all admissible b,r across primes 5..89 with 2≤b<q, and verifies the cross-boundary coefficient formula, fixed-hole discriminants and collision. No stock code imported. Run python3 -B council_balanced.py and python3 -BO council_balanced.py. See JSON outputs. 
