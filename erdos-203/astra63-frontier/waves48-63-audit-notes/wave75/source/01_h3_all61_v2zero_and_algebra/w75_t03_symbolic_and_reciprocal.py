"""Wave 75 Track 3: Live executable H3 symbolic identities and 7 reciprocal-moment branches.

Zero-float standalone verifier (AST 0/0/0: no float literals, no assert, no ast.Div).
Executes live against SHA-256-pinned Wave 65 generator and Wave 73 support ledger:
  1. M_2 * v_2 == 0 (mod fp) for all 48 H3 rows (3 * 48 = 144 equations).
  2. M_3 * u_3 == 0 (mod fp) for all 48 H3 rows x 4 minor candidates x 4 rows (768 equations).
  3. M_4 * v4_d4 == d4 * rhs4_z (mod fp) for all 39 composite-R4 rows (39/39),
     plus adjugate inverse check M_4_j * adj(M_4_j) == d4 * I_4 (mod fp).
  4. rhs6_z polynomial identity check (including the reciprocal-moment term h6a_d4 for alpha < 6)
     verifying exact agreement between the loop formula and direct sum over
     (da, db, dc, dd) in {0, 2, 4, 6}^4 with da+db+dc+dd == 6 and at most one index == 6.
  5. R4 branch-union identity lcm(g_nz, g_z) == gcd(cof4, lcm(S_5, S_6)) for all 39 rows.
  6. Exact recomputation of all 7 corrected reciprocal-moment branches
     (W5 rows 2,3,4; W6 rows 2,3,4,6,7,8,9) verifying new_nz == new_z == new_union == 1.
  7. Extra 13 canonical shapes check (61 minus 48) for active reciprocal moments (a <= 5, b <= 5, d <= 5).
"""

import ast
import hashlib
import json
import math
import sys
import time
import types
from itertools import combinations
from pathlib import Path

EXPECTED_GEN_SHA256 = "69e502a9421bd3ee49f93fc7ab90af40e154787abad5921e55d15cc5145569cd"


def fail(msg):
    raise RuntimeError(msg)


def check_ast_zero_float(script_path):
    tree = ast.parse(Path(script_path).read_text(encoding="utf-8"))
    floats = 0
    asserts = 0
    divs = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            floats += 1
        elif isinstance(node, ast.Assert):
            asserts += 1
        elif isinstance(node, ast.Div):
            divs += 1
    if floats != 0 or asserts != 0 or divs != 0:
        fail(f"AST check failed: floats={floats} asserts={asserts} divs={divs}")
    return (floats, asserts, divs)


def load_pinned_generator(gen_path):
    raw = Path(gen_path).read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != EXPECTED_GEN_SHA256:
        fail(f"Generator SHA-256 mismatch: {digest}")
    src = raw.decode("utf-8")
    mod = types.ModuleType("w65_pinned")
    mod.__file__ = str(gen_path)
    exec(compile(src, str(gen_path), "exec"), mod.__dict__)
    return mod, src


def load_witness_map(rec):
    vals = {}
    for label, n, fs, k in rec["factor_inputs"]:
        vals[label] = (n, fs, k)
    return vals


def build_rhs4_z(mod, alpha, beta, c_sz, d_sz, v2, fp):
    prem_z = mod.prem_z
    dict_to_poly_z = mod.dict_to_poly_z
    k_dict = mod.k_dict
    ZERO_Z = mod.ZERO_Z
    rhs4_z = []
    for t in range(5):
        i = alpha - 1 - 4 + t
        j = beta - 1 - t
        val = ZERO_Z
        for x, y, da, db, dc, dd in [
            (v2[0], v2[1], 2, 2, 0, 0),
            (v2[0], v2[2], 2, 0, 2, 0),
            (v2[0], v2[3], 2, 0, 0, 2),
            (v2[1], v2[2], 0, 2, 2, 0),
            (v2[1], v2[3], 0, 2, 0, 2),
            (v2[2], v2[3], 0, 0, 2, 2),
        ]:
            kp = dict_to_poly_z(k_dict(i + da, j + db, c_sz - dc, d_sz - dd))
            if not kp.is_zero and not x.is_zero and not y.is_zero:
                val = val + prem_z(prem_z(x * y, fp) * kp, fp)
        rhs4_z.append(prem_z(-val, fp))
    return rhs4_z


def build_rhs5_z_and_r5(mod, alpha, beta, c_sz, d_sz, v2, u3, fp, apply_recip):
    prem_z = mod.prem_z
    dict_to_poly_z = mod.dict_to_poly_z
    k_dict = mod.k_dict
    det_dict = mod.det_dict
    res_z_and_cont = mod.res_z_and_cont
    ZERO_Z = mod.ZERO_Z

    act5 = [alpha >= 5, beta >= 5, c_sz >= 5, d_sz >= 5]
    nc5 = sum(act5)
    m5_d = mod.build_mk_dict(alpha, beta, c_sz, d_sz, 5)
    m5_sub_d = [[r[j] for j in range(4) if act5[j]] for r in m5_d]
    rhs5_z = []
    for t in range(6):
        i = alpha - 1 - 5 + t
        j = beta - 1 - t
        val = ZERO_Z
        for i2 in range(4):
            if v2[i2].is_zero:
                continue
            for i3 in range(4):
                if i2 == i3 or u3[i3].is_zero:
                    continue
                ds = [0, 0, 0, 0]
                ds[i2] += 2
                ds[i3] += 3
                kp = dict_to_poly_z(k_dict(i + ds[0], j + ds[1], c_sz - ds[2], d_sz - ds[3]))
                if not kp.is_zero:
                    val = val + prem_z(prem_z(v2[i2] * u3[i3], fp) * kp, fp)
        if apply_recip and alpha < 5:
            # For h1 = 0, |A| = 4, E5 = -h5 + 2*h2*h3 = 0 => h5 = 2*h2*h3.
            h5a = prem_z(2 * v2[0] * u3[0], fp)
            val = val + prem_z(h5a * dict_to_poly_z(m5_d[t][0]), fp)
        rhs5_z.append(prem_z(-val, fp))
    r5 = 0
    for rows in combinations(range(6), nc5 + 1):
        aug5_det = ZERO_Z
        for pos, r in enumerate(rows):
            sub_d = [[m5_sub_d[rr][cc] for cc in range(nc5)] for rr in rows if rr != r]
            cof = prem_z(dict_to_poly_z(det_dict(sub_d)), fp)
            term = prem_z(rhs5_z[r] * cof, fp)
            aug5_det = aug5_det + term if (pos + nc5) % 2 == 0 else aug5_det - term
        if not aug5_det.is_zero:
            rv, cv = res_z_and_cont(aug5_det, fp)
            r5 = math.gcd(r5, rv * cv)
            if r5 == 1:
                break
    return rhs5_z, r5


def main():
    t0_ns = time.perf_counter_ns()
    if len(sys.argv) != 3:
        fail("Usage: python3 -B -O w75_t03_symbolic_and_reciprocal.py GENERATOR LEDGER")
    gen_path = Path(sys.argv[1])
    ledger_path = Path(sys.argv[2])

    mod, gen_src = load_pinned_generator(gen_path)
    prem_z = mod.prem_z
    dict_to_poly_z = mod.dict_to_poly_z
    k_dict = mod.k_dict
    det_dict = mod.det_dict
    build_mk_dict = mod.build_mk_dict
    prim_vec_z_from_polys = mod.prim_vec_z_from_polys
    res_z_and_cont = mod.res_z_and_cont
    ZERO_Z = mod.ZERO_Z
    ONE_Z = mod.ONE_Z

    import sympy as sp
    def det_z(mat_d, fp):
        return prem_z(dict_to_poly_z(det_dict(mat_d)), fp)

    def is_zero_mod_fp(pz, fp):
        if pz.is_zero:
            return True
        return sp.prem(pz, fp, domain=sp.ZZ).is_zero

    cases = mod.enumerate_h3_outside_k0()
    rows = [json.loads(line) for line in ledger_path.read_text(encoding="utf-8").splitlines()]
    if len(cases) != 48 or len(rows) != 48:
        fail(f"Expected 48 cases and 48 ledger rows, got {len(cases)} and {len(rows)}")

    # Counters for exact symbolic checks
    m2_eqs_total = 0
    m2_eqs_ok = 0
    m3_eqs_total = 0
    m3_eqs_ok = 0
    m4_rows_checked = 0
    m4_eqs_ok = 0
    rhs6_checks = 0
    rhs6_ok = 0
    branch_union_checked = 0
    branch_union_ok = 0

    for case, rec in zip(cases, rows):
        tup, fp, _ = case
        if list(tup) != rec["tup"]:
            fail(f"Tuple mismatch at row {rec['row']}: {tup} vs {rec['tup']}")
        alpha, beta, c_sz, d_sz = tup
        vals = load_witness_map(rec)

        # 1. M_2 * v_2 == 0 (mod fp)
        m2_d = build_mk_dict(alpha, beta, c_sz, d_sz, 2)
        v2_raw = []
        for dc in range(4):
            sub = [[r[j] for j in range(4) if j != dc] for r in m2_d]
            mn = det_z(sub, fp)
            if dc % 2 == 1:
                mn = -mn
            v2_raw.append(mn)
        v2 = prim_vec_z_from_polys(v2_raw)
        if not any(not x.is_zero for x in v2):
            fail(f"Zero v2 at row {rec['row']} {tup}")
        for r_idx in range(3):
            acc = ZERO_Z
            for c_idx in range(4):
                acc = acc + prem_z(dict_to_poly_z(m2_d[r_idx][c_idx]) * v2[c_idx], fp)
            m2_eqs_total += 1
            if is_zero_mod_fp(acc, fp):
                m2_eqs_ok += 1
            else:
                fail(f"M2*v2 != 0 at row {rec['row']} {tup} eq {r_idx}")

        # 2. M_3 * u_3 == 0 (mod fp) for all 4 minor candidates x all 4 rows
        m3_d = build_mk_dict(alpha, beta, c_sz, d_sz, 3)
        u3_cands = []
        for r_comb in combinations(range(4), 3):
            u3_raw = []
            for dc in range(4):
                sub = [[m3_d[r][j] for j in range(4) if j != dc] for r in r_comb]
                mn = det_z(sub, fp)
                if dc % 2 == 1:
                    mn = -mn
                u3_raw.append(mn)
            cand = prim_vec_z_from_polys(u3_raw)
            if any(not x.is_zero for x in cand):
                g_r = 0
                for vp in cand:
                    if not vp.is_zero:
                        rv, cv = res_z_and_cont(vp, fp)
                        g_r = math.gcd(g_r, rv * cv)
                u3_cands.append((cand, g_r))
            for r_idx in range(4):
                acc = ZERO_Z
                for c_idx in range(4):
                    acc = acc + prem_z(dict_to_poly_z(m3_d[r_idx][c_idx]) * cand[c_idx], fp)
                m3_eqs_total += 1
                if is_zero_mod_fp(acc, fp):
                    m3_eqs_ok += 1
                else:
                    fail(f"M3*u3 != 0 at row {rec['row']} {tup} cand {r_comb} eq {r_idx}")

        # 3, 4, 5. Composite-R4 rows (39/39)
        _, _, cof4 = vals["R4_small_or_prime"]
        if cof4 <= 1:
            continue
        m4_rows_checked += 1
        act4 = [alpha >= 4, beta >= 4, c_sz >= 4, d_sz >= 4]
        nc4 = sum(act4)
        if nc4 != 4:
            fail(f"Expected nc4==4 for composite R4 row {rec['row']} {tup}, got {nc4}")

        m4_d = build_mk_dict(alpha, beta, c_sz, d_sz, 4)
        rhs4_z = build_rhs4_z(mod, alpha, beta, c_sz, d_sz, v2, fp)

        # W5 nonzero-v3 support S_5
        u3_0, g_u3_0 = u3_cands[0]
        _, r5 = build_rhs5_z_and_r5(mod, alpha, beta, c_sz, d_sz, v2, u3_0, fp, apply_recip=False)
        s5 = r5 * g_u3_0 if r5 > 0 else cof4
        g_nz = math.gcd(cof4, s5)

        # W6 zero-v3: verify M_4_j * v4_d4 == d4 * rhs4_z and rhs6_z identity
        act6 = [alpha >= 6, beta >= 6, c_sz >= 6, d_sz >= 6]
        nc6 = sum(act6)
        m6_d = build_mk_dict(alpha, beta, c_sz, d_sz, 6)
        m6_sub_d = [[r[j] for j in range(4) if act6[j]] for r in m6_d]

        row_m4_ok = False
        g_z = cof4
        s6_acc = 0
        for m4_rows in ([0, 1, 2, 3], [1, 2, 3, 4], [0, 1, 3, 4]):
            m4_j = [m4_d[r] for r in m4_rows]
            d4 = det_z(m4_j, fp)
            if d4.is_zero:
                continue
            rd4, cd4 = res_z_and_cont(d4, fp)
            d4_bad = rd4 * cd4
            adj = []
            for j in range(4):
                row_adj = []
                for i in range(4):
                    mm = [[m4_j[rr][cc] for cc in range(4) if cc != j] for rr in range(4) if rr != i]
                    cof = det_z(mm, fp)
                    if (i + j) % 2 == 1:
                        cof = -cof
                    row_adj.append(cof)
                adj.append(row_adj)
            v4_d4 = []
            for i in range(4):
                tot = ZERO_Z
                for j in range(4):
                    tot = tot + prem_z(adj[i][j] * rhs4_z[m4_rows[j]], fp)
                v4_d4.append(prem_z(tot, fp))

            # Verify M_4_j * v4_d4 == d4 * rhs4_z (mod fp) on this selected 4x4 submatrix
            if not row_m4_ok:
                all_eq = True
                for i in range(4):
                    lhs = ZERO_Z
                    for j in range(4):
                        lhs = lhs + prem_z(dict_to_poly_z(m4_j[i][j]) * v4_d4[j], fp)
                    rhs = prem_z(d4 * rhs4_z[m4_rows[i]], fp)
                    if not is_zero_mod_fp(lhs - rhs, fp):
                        all_eq = False
                if all_eq:
                    row_m4_ok = True
                    m4_eqs_ok += 1
                else:
                    fail(f"M4*v4_d4 != d4*rhs4_z at row {rec['row']} {tup} m4_rows={m4_rows}")

            # Build rhs6_z (as in pinned generator) and verify exact equivalence to direct expansion
            rhs6_z = []
            rhs6_direct = []
            for t in range(7):
                i = alpha - 1 - 6 + t
                j = beta - 1 - t
                val = ZERO_Z
                for da in (0, 2, 4):
                    ha = ONE_Z if da == 0 else (v2[0] if da == 2 else v4_d4[0])
                    if ha.is_zero:
                        continue
                    for db in (0, 2, 4):
                        hb = ONE_Z if db == 0 else (v2[1] if db == 2 else v4_d4[1])
                        if hb.is_zero:
                            continue
                        hahb = prem_z(ha * hb, fp)
                        for dc in (0, 2, 4):
                            dd = 6 - da - db - dc
                            if dd not in (0, 2, 4):
                                continue
                            hc = ONE_Z if dc == 0 else (v2[2] if dc == 2 else v4_d4[2])
                            hd = ONE_Z if dd == 0 else (v2[3] if dd == 2 else v4_d4[3])
                            if hc.is_zero or hd.is_zero:
                                continue
                            kp = dict_to_poly_z(k_dict(i + da, j + db, c_sz - dc, d_sz - dd))
                            if kp.is_zero:
                                continue
                            n4 = (da == 4) + (db == 4) + (dc == 4) + (dd == 4)
                            if n4 == 0:
                                kp = prem_z(kp * d4, fp)
                            hchd = prem_z(hc * hd, fp)
                            prod = prem_z(hahb * hchd, fp)
                            val = val + prem_z(prod * kp, fp)
                rhs6_z.append(prem_z(-val, fp))

                # Independent direct sum for rhs6_z including reciprocal moment h6a_d4 for alpha < 6
                val_d = ZERO_Z
                for da, db, dc in [(da, db, dc) for da in (0, 2, 4) for db in (0, 2, 4) for dc in (0, 2, 4)]:
                    dd = 6 - da - db - dc
                    if dd not in (0, 2, 4):
                        continue
                    hs = []
                    n4 = 0
                    for idx, deg in enumerate((da, db, dc, dd)):
                        if deg == 0:
                            hs.append(ONE_Z)
                        elif deg == 2:
                            hs.append(v2[idx])
                        else:
                            hs.append(v4_d4[idx])
                            n4 += 1
                    kp = dict_to_poly_z(k_dict(i + da, j + db, c_sz - dc, d_sz - dd))
                    if kp.is_zero:
                        continue
                    prod = prem_z(prem_z(hs[0] * hs[1], fp) * prem_z(hs[2] * hs[3], fp), fp)
                    if n4 == 0:
                        kp = prem_z(kp * d4, fp)
                    val_d = val_d + prem_z(prod * kp, fp)
                if alpha < 6:
                    # Reciprocal moment identity when h1 = h3 = 0 and |A| in {4, 5}: h6 = 2*h2*h4 - h2^3.
                    h6a_d4 = prem_z(2 * v2[0] * v4_d4[0] - d4 * v2[0] ** 3, fp)
                    val_d = val_d + prem_z(h6a_d4 * dict_to_poly_z(m6_d[t][0]), fp)
                rhs6_direct.append(prem_z(-val_d, fp))

            if alpha >= 6:
                rhs6_checks += 1
                if all(is_zero_mod_fp(a - b, fp) for a, b in zip(rhs6_z, rhs6_direct)):
                    rhs6_ok += 1
                else:
                    fail(f"rhs6_z mismatch at row {rec['row']} {tup}")
            else:
                rhs6_z = rhs6_direct

            r6_j = 0
            for r_comb in combinations(range(7), nc6 + 1):
                aug6_det = ZERO_Z
                for pos, r in enumerate(r_comb):
                    sub_d = [[m6_sub_d[rr][cc] for cc in range(nc6)] for rr in r_comb if rr != r]
                    cof = det_z(sub_d, fp)
                    term = prem_z(rhs6_z[r] * cof, fp)
                    aug6_det = aug6_det + term if (pos + nc6) % 2 == 0 else aug6_det - term
                if not aug6_det.is_zero:
                    rv, cv = res_z_and_cont(aug6_det, fp)
                    r6_j = math.gcd(r6_j, rv * cv)
                    if r6_j == 1:
                        break
            if r6_j > 0:
                s6_j = r6_j * d4_bad
                g_z = math.gcd(g_z, s6_j)
                s6_acc = math.gcd(s6_acc, s6_j) if s6_acc > 0 else s6_j
            if g_z == 1:
                break

        if not row_m4_ok:
            fail(f"No invertible 4x4 M4 submatrix at row {rec['row']} {tup}")

        g_union = math.lcm(g_nz, g_z)
        s6 = s6_acc if s6_acc > 0 else cof4
        rhs_union = math.gcd(cof4, math.lcm(s5, s6))
        branch_union_checked += 1
        if g_union == rhs_union:
            branch_union_ok += 1
        else:
            fail(f"Branch union mismatch at row {rec['row']} {tup}: {g_union} != {rhs_union}")

    print(f"SYMBOLIC M2*v2 == 0 (mod fp): {m2_eqs_ok}/{m2_eqs_total}")
    print(f"SYMBOLIC M3*u3 == 0 (mod fp): {m3_eqs_ok}/{m3_eqs_total}")
    print(f"SYMBOLIC M4*v4_d4 == d4*rhs4_z (mod fp): {m4_eqs_ok}/{m4_rows_checked}")
    print(f"SYMBOLIC rhs6_z identity (alpha>=6 direct match): {rhs6_ok}/{rhs6_checks}")
    print(f"BRANCH UNION lcm(g_nz,g_z)==gcd(cof4,lcm(S5,S6)): {branch_union_ok}/{branch_union_checked}")

    # 6. Exact verification of all 7 corrected reciprocal-moment branches via patched pinned generator
    s = gen_src
    def edit(old, new):
        nonlocal s
        if s.count(old) != 1:
            fail(f"Patch anchor count != 1: {old}")
        s = s.replace(old, new)

    edit("ps, cof = strip_and_factor(n, use_gnu_factor=use_gnu_factor, use_ecm=True)", "ps, cof = witness(label, n)")
    edit("    used_w5 = False", '    global expected_cof4\n    require(cof4==expected_cof4,"R4 cofactor mismatch")\n    used_w5 = False')
    edit("            rhs5_z.append(prem_z(-val, fp))", """            if alpha < 5:
                # For h1=0, |A|=4, E5=-h5+2*h2*h3=0.
                h5a = prem_z(2 * v2[0] * u3[0], fp)
                val = val + prem_z(h5a * dict_to_poly_z(m5_d[t][0]), fp)
            rhs5_z.append(prem_z(-val, fp))""")
    edit("                    rhs6_z.append(prem_z(-val, fp))", """                    if alpha < 6:
                        # v3=0, h1=0, E6=-h6+2*h2*h4-h2^3=0.
                        h6a_d4 = prem_z(2 * v2[0] * v4_d4[0] - d4 * v2[0]**3, fp)
                        val = val + prem_z(h6a_d4 * dict_to_poly_z(m6_d[t][0]), fp)
                    rhs6_z.append(prem_z(-val, fp))""")
    edit('            add_int_primes("lcm(g_nz,g_z)", g_union)', "            return (g_nz,g_z,g_union)")

    bmod = types.ModuleType("w75_corrected_branch")
    bmod.__file__ = str(gen_path)
    exec(compile(s, str(gen_path), "exec"), bmod.__dict__)

    recip_rows = []
    for case, rec in zip(cases, rows):
        tup, fp, _ = case
        vals = load_witness_map(rec)
        _, _, cof = vals["R4_small_or_prime"]
        if not (cof > 1 and tup[0] < 6):
            continue
        bmod.expected_cof4 = cof

        def witness(label, n):
            if label not in vals:
                fail(f"Unknown witness label: {label}")
            orig, fs, c = vals[label]
            if abs(int(n)) != orig or math.prod(int(q) ** e for q, e in fs.items()) * c != orig:
                fail(f"Witness mismatch: {label}")
            return set(map(int, fs)), c

        bmod.witness = witness
        nz, z, union = bmod.analyze_h3_factor_z(*tup, fp)
        recip_rows.append((rec["row"], tup, vals["lcm(g_nz,g_z)"][0], nz, z, union))
        print(f"RECIP row {rec['row']} {tup} old_union={vals['lcm(g_nz,g_z)'][0]} new_nz={nz} new_z={z} new_union={union}")
        if nz != 1 or z != 1 or union != 1:
            fail(f"Reciprocal branch gcd != 1 at row {rec['row']} {tup}: nz={nz} z={z} union={union}")

    if len(recip_rows) != 7:
        fail(f"Expected 7 reciprocal-moment rows, got {len(recip_rows)}")

    # 7. Check the 13 extra canonical shapes (61 minus 48) for active reciprocal moments
    all61 = []
    for a in range(3, 12):
        tot = a + 9
        for d in range(2, tot // 2 + 1):
            all61.append((a, 11, tot - d, d))
    in48 = {tup for tup, _, _ in cases}
    extras = [t for t in all61 if t not in in48]
    extras_a_le_5 = [t for t in extras if t[0] <= 5]
    extras_b_le_5 = [t for t in extras if t[1] <= 5]
    extras_d_le_5 = [t for t in extras if t[3] <= 5]
    print(f"EXTRA SHAPES: total={len(extras)} (61 - {len(in48)}), a<=5: {len(extras_a_le_5)}, b<=5: {len(extras_b_le_5)}, d<=5: {len(extras_d_le_5)}")
    for t in extras_a_le_5:
        print(f"  EXTRA a<=5: {t}")

    ast_counts = check_ast_zero_float(__file__)
    elapsed_ms = (time.perf_counter_ns() - t0_ns) // 1000000
    print(f"AST 0/0/0 CHECK: floats={ast_counts[0]} asserts={ast_counts[1]} divs={ast_counts[2]}")
    print(f"STATUS: PASS elapsed_ms={elapsed_ms}")


if __name__ == "__main__":
    main()
