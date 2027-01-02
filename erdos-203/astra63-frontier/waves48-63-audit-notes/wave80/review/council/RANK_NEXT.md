# W4 obstruction on the rank-three M2 kernel

A finite extension, not a global closure theorem. See rank_next.py and rank_next.json; replay with Python 3 -B -O rank_next.py (stdlib only).

At a legal K0 root in a proper prime with rank M2=3, the reciprocal coefficient vector at weight 2 lies on the kernel line. With A and B reciprocal, reverse their elementary-coefficient signs in the T01 kernel vector: h=(-ma(a+1), b(b+1), (m-1)c(c-1), -m(m-1)d(d-1)). The code independently verifies M2 h=0 and h nonzero in each case tested. For v2≠0 write v2=t h with t≠0. At weight 4, since v1=0, the known nonlinear RHS depends only on pairwise products of v2; terms containing v3 would require a weight-1 factor. For a=3 the absent elementary fourth moment forces reciprocal h4(A)=h2(A)^2; include this term in RHS. B has size 11 throughout; C,D are direct coefficients. Thus the augmented W4 matrix consistency is independent of t: its RHS scales by t², an invertible field element. There is no assumption that each t is a square.

Independent modular exact rank test across the 61 canonical shapes, every prime q>max(shape), q≤149, every legal K0 root of rank 3:

- 1,621 rank-three cases checked.
- 1,403 eliminated by W4 augmented-rank obstruction.
- 218 consistent necessary systems, no cover implied.
- 0 bad kernel vectors.

Example shape (3,11,10,2), q=13, m=2: active B,C weight-four matrix has rank 2 but augmented rank 3; RHS (0,0,12,4,3), rows (0,0),(0,0),(4,4),(5,2),(0,7).

Next: compute augmented W4 maximal-minor polynomials in m over Q[m], reduce modulo K0 and derive exact resultant-prime locus (exclude m=0,1 and rank-drop strata); include exceptional denominators and the a=3 reciprocal correction. Only then extend beyond q≤149, and analyze remaining rank-consistent cases through W5/W6. This does not resolve v2≠0 or justify issue closure.
