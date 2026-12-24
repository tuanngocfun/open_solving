#!/usr/bin/env python3
import sys
sys.path.insert(0, "/working_dir/c_b76d92dfc7923259")
from w44_c3_audit import build_Mk_mod, rref_rank_ns, quad_rhs_mod_generic

q_big = 22525821200903835350949943
roots = [11396457545155537503641203, 15403525402910773149802263]
for mv in roots:
    mats = {k: build_Mk_mod(13, 13, 12, 12, k, mv, q_big) for k in (1, 2, 3, 4, 5, 6)}
    rk2, ns2 = rref_rank_ns(mats[2], q_big)
    rk4, _ = rref_rank_ns(mats[4], q_big)
    rhs4_h, rhs4_s8 = quad_rhs_mod_generic(13, 13, 12, 12, 4, 2, ns2[0], mv, q_big)
    aug4_h, _ = rref_rank_ns([mats[4][i] + [rhs4_h[i]] for i in range(5)], q_big)
    aug4_s8, _ = rref_rank_ns([mats[4][i] + [rhs4_s8[i]] for i in range(5)], q_big)
    print(f"q={q_big}, m={mv}:")
    print(f"  STEP 1 (M2->M4): rk2={rk2}/4 (null={len(ns2)}), rk4={rk4}/4, rk([M4|h])={aug4_h}, rk([M4|s8])={aug4_s8}  => e2=0 PROVEN? {aug4_h > rk4 and aug4_s8 > rk4}")
    rk3, ns3 = rref_rank_ns(mats[3], q_big)
    rk6, _ = rref_rank_ns(mats[6], q_big)
    rhs6_h, rhs6_s8 = quad_rhs_mod_generic(13, 13, 12, 12, 6, 3, ns3[0], mv, q_big)
    aug6_h, _ = rref_rank_ns([mats[6][i] + [rhs6_h[i]] for i in range(7)], q_big)
    aug6_s8, _ = rref_rank_ns([mats[6][i] + [rhs6_s8[i]] for i in range(7)], q_big)
    print(f"  STEP 2 (M3->M6, given e1=e2=e4=e5=0): rk3={rk3}/4 (null={len(ns3)}), rk6={rk6}/4, rk([M6|h])={aug6_h}, rk([M6|s8])={aug6_s8}  => e3=0 PROVEN? {aug6_h > rk6 and aug6_s8 > rk6}")
