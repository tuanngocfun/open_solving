# Cross-check of the analytic centering extension

Let (K(m)=\sum_j \binom{c}{b-1-j}\binom{d}{j}m^j), with out-of-range binomial coefficients zero. Balance (a+b=c+d+2). Define coefficients (k_j) accordingly. The adjacent-binomial identity gives

$$ (j+1)(c-b+2+j)k_{j+1}=(d-j)(b-1-j)k_j. $$

This polynomial identity holds at support boundaries as well, without division. Hence the ODE in the specialist's report follows by equating coefficients,

$$ m(1-m)K''+[c-b+2+(d+b-2)m]K'-d(b-1)K=0. $$

At any root (m_0\ne0,1) of multiplicity (r\ge2), the lowest-order term of this equation is the second derivative term: its coefficient is (m_0(1-m_0)r(r-1)\) times the leading local coefficient. It is nonzero in characteristic (q\) because (2\le r\le\deg K\le d<q). This is a contradiction. Nonzero (K\) follows because its nonempty coefficient support has products of binomial coefficients of tops (c,d<q); each is nonzero modulo q.

The ordinary first-weight determinant identity (cd \det(M_{1,CD})=m(m-1)(K')^2\) on (K=0\) then ensures invertibility. Translate the input sets independently to zero sums using the inverse of a and b; translate the output sets compatibly. First-weight equations with v_A=v_B=0 force both output sums zero. This establishes **existence of a centered representative**, not that every original coordinate representation has zero sums.

The proof uses (a,b\ge2,c,d\ge1,q>\max(a,b,c,d)\), balance, proper nondegenerate slope, and the ordinary covering remainder identities. It holds in this broader balanced local model, while the all-leading-weight elimination of subbranch B is still only proved for the 61 canonical beta=11 shapes. It does not address arbitrary global configurations, characteristic dividing degrees, or other branches. Root checked the coefficient recurrence and determinant identity; peer cross-review independently addresses the same.
