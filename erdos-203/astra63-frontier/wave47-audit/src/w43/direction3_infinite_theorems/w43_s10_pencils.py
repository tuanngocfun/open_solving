import sys
import math
sys.path.insert(0, '/working_dir/c_ff82ee156f3b1a03')
import w43_s10_q23_and_f10 as w43

def left_nullspace_mod(M, q):
    """Left nullspace of M = nullspace of M^T."""
    nr, nc = len(M), len(M[0])
    MT = [[M[r][c] for r in range(nr)] for c in range(nc)]
    return w43.nullspace_mod(MT, q)

def analyze_quadratic_pencil(label, a, b, c, d, mv, q):
    alpha, beta, get_G, lin_M, quad_rhs = w43.build_context(a, b, c, d, mv, q)
    tgs2, M2 = lin_M(2)
    ns2 = w43.nullspace_mod(M2, q)
    tgs4, M4 = lin_M(4)
    lns4 = left_nullspace_mod(M4, q)
    print(f"\n=== {label}: {(a,b,c,d,mv)} mod {q} ===")
    print(f"  ns2 dim={len(ns2)}, M4 shape=({len(M4)}, {len(M4[0])}), left_null(M4) dim={len(lns4)}")
    u1, u2 = ns2[0], ns2[1]
    print(f"  u1 = {u1}")
    print(f"  u2 = {u2}")

    # Test every projective point (s, t) in P^1(GF(q)) plus (0, 0)
    proj_pts = [(1, t) for t in range(q)] + [(0, 1)]
    survivors = []
    for (s, t) in proj_pts:
        u = [(s * u1[i] + t * u2[i]) % q for i in range(4)]
        q4 = quad_rhs(4, *u, tgs4, 2)
        proj = [sum(lns4[ri][ci] * q4[ci] for ci in range(len(q4))) % q for ri in range(len(lns4))]
        if all(x == 0 for x in proj):
            survivors.append((s, t, u))
    print(f"  Quadratic pencil Q(s,t)=0 mod {q} projective solutions: {len(survivors)} / {len(proj_pts)}")
    for (s, t, u) in survivors:
        print(f"    (s,t)=({s},{t}) -> e2=(A,B,C,D)={u}")

    # Also test (0, 0) -> e2 = 0 -> M_4 -> M_8 quadratic pencil!
    ns4 = w43.nullspace_mod(M4, q)
    tgs8, M8 = lin_M(8)
    cols8 = [ci for ci, sz in [(0, alpha), (1, beta), (2, c), (3, d)] if sz >= 8]
    M8_sub = [[row[ci] for ci in cols8] for row in M8]
    if len(ns4) == 1:
        u4 = ns4[0]
        q8 = quad_rhs(8, *u4, tgs8, 4)
        rk8 = w43.rref_mod(M8_sub, q)[2] if M8_sub else 0
        aug8 = [M8_sub[ri] + [q8[ri]] for ri in range(len(M8_sub))] if M8_sub else [[q8[ri]] for ri in range(len(tgs8))]
        rk_aug8 = w43.rref_mod(aug8, q)[2]
        print(f"  At e2=0: [M_4 -> M_8] ns4={u4}, rk(M8)={rk8}/{len(cols8)}, rk([M8|q8])={rk_aug8} "
              f"=> e4_forced_0={(rk_aug8 == rk8 + 1)}")

for (a, b, c, d, mv) in [(11, 11, 11, 11, 2), (13, 13, 13, 5, 2), (17, 9, 9, 9, 2)]:
    analyze_quadratic_pencil("q=23 H-blind", a, b, c, d, mv, 23)

print("\n--- Bonus: 10x10 F_10(m) at q=19 ---")
for mv in (2, 10):
    analyze_quadratic_pencil("10x10 F_10 q=19", 9, 9, 9, 9, mv, 19)
