import os
#!/usr/bin/env python3
"""Wave 75 Track 8: Strict zero-float (AST 0/0/0) 66-row census verifier.

Compiles and runs /tmp/w75_mixed_pools_and_alld2.cpp live, rejects duplicates,
enforces the exact 54 + 12 = 66 Cartesian key universe, verifies all 54/54
G1/G2 rows and all 12/12 ALL_D2 rows (zero unchecked rows!), checks strict
mode and pool monotonicity on counts and charge floors, and cross-checks
all 25/25 W74 published tuples and all 12/12 Wave 73 B/C baselines.
"""
import ast
import json
import runpy
import subprocess
import tempfile
import time
from itertools import product
from pathlib import Path

CPP_SRC = Path(__file__).resolve().parent.joinpath("w75_mixed_pools_and_alld2.cpp")
W74_PY = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w75")).joinpath("erdos-203", "astra63-frontier", "waves48-63-audit-notes", "wave74", "source", "02_incidence_peeling_and_escape", "verify_w74_incidence_and_escape.py")
W73_JSON = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w75")).joinpath("erdos-203", "astra63-frontier", "waves48-63-audit-notes", "wave73", "review", "peeling", "mixed_floor_corrections.json")

QS = (5, 7, 11, 13, 17, 19)
POOLS_G12 = ("A", "B", "C")
MODES_G12 = ("W73_EXACT", "W73_STRONGER", "W74_T2")
MODES_ALL_D2 = ("W73_STRONGER", "W74_T2")
FIELDS = (
    "q", "pool", "mode", "init", "ng", "rounds",
    "grp_c1", "grp_c2", "grp_c3", "surv",
    "d0", "d1", "d2", "ch0", "ch1", "ch2",
)
NUM_FIELDS = FIELDS[3:]
W73_ALL_D2_BASELINE = {
    5: 33691,
    7: 15878,
    11: 5960,
    13: 4164,
    17: 2259,
    19: 1805,
}

EXPECTED_66 = {(5, 'A', 'W73_EXACT'): (48510, 48510, 4, 12127, 2, 0, 7202, 0, 0, 7202, 0, 0, 474345799),
 (5, 'A', 'W73_STRONGER'): (48510, 48510, 3, 12127, 3, 0, 7168, 0, 0, 7168, 0, 0, 473490497),
 (5, 'A', 'W74_T2'): (48510, 48510, 3, 12127, 2, 2, 7152, 0, 0, 7152, 0, 0, 473347748),
 (5, 'ALL_D2', 'W73_STRONGER'): (145123, 145123, 2, 24270, 4, 0, 33691, 0, 0, 33691, 0, 0, 2430154859),
 (5, 'ALL_D2', 'W74_T2'): (145123, 145123, 2, 24270, 4, 1, 33684, 0, 0, 33684, 0, 0, 2430117871),
 (5, 'B', 'W73_EXACT'): (629690, 48510, 3, 104937, 1, 0, 134460, 0, 118066, 16394, 0, 2373646588, 559153855),
 (5, 'B', 'W73_STRONGER'): (629690, 48510, 3, 104937, 1, 0, 134460, 0, 118066, 16394, 0, 2373646588, 559153855),
 (5, 'B', 'W74_T2'): (629690, 48510, 3, 104937, 1, 1, 134427, 0, 118033, 16394, 0, 2373621588, 559153855),
 (5, 'C', 'W73_EXACT'): (2904519,
                         48510,
                         3,
                         414931,
                         0,
                         0,
                         669147,
                         474634,
                         172931,
                         21582,
                         2096990833,
                         2484186189,
                         597819245),
 (5, 'C', 'W73_STRONGER'): (2904519,
                            48510,
                            3,
                            414931,
                            0,
                            0,
                            669147,
                            474634,
                            172931,
                            21582,
                            2096990833,
                            2484186189,
                            597819245),
 (5, 'C', 'W74_T2'): (2904519,
                      48510,
                      3,
                      414931,
                      0,
                      0,
                      669147,
                      474634,
                      172931,
                      21582,
                      2096990833,
                      2484186189,
                      597819245),
 (7, 'A', 'W73_EXACT'): (17536, 17536, 4, 5205, 1, 0, 1774, 0, 0, 1774, 0, 0, 346428665),
 (7, 'A', 'W73_STRONGER'): (17536, 17536, 3, 5201, 6, 0, 1749, 0, 0, 1749, 0, 0, 345825043),
 (7, 'A', 'W74_T2'): (17536, 17536, 3, 5201, 6, 0, 1749, 0, 0, 1749, 0, 0, 345825043),
 (7, 'ALL_D2', 'W73_STRONGER'): (70249, 70249, 3, 12551, 4, 0, 15878, 0, 0, 15878, 0, 0, 1665384830),
 (7, 'ALL_D2', 'W74_T2'): (70249, 70249, 3, 12551, 4, 0, 15878, 0, 0, 15878, 0, 0, 1665384830),
 (7, 'B', 'W73_EXACT'): (438666, 17536, 3, 74308, 1, 0, 92629, 0, 86383, 6246, 0, 2058928109, 432400046),
 (7, 'B', 'W73_STRONGER'): (438666, 17536, 3, 74308, 2, 0, 92623, 0, 86377, 6246, 0, 2058911984, 432400046),
 (7, 'B', 'W74_T2'): (438666, 17536, 3, 74308, 2, 0, 92623, 0, 86377, 6246, 0, 2058911984, 432400046),
 (7, 'C', 'W73_EXACT'): (2948419,
                         17536,
                         3,
                         414965,
                         2,
                         0,
                         688592,
                         541260,
                         138618,
                         8714,
                         2348800166,
                         2197479849,
                         457708636),
 (7, 'C', 'W73_STRONGER'): (2948419,
                            17536,
                            4,
                            414964,
                            4,
                            0,
                            687020,
                            539966,
                            138359,
                            8695,
                            2347918799,
                            2197169112,
                            457601402),
 (7, 'C', 'W74_T2'): (2948419, 17536, 4, 414964, 4, 1, 687013, 539960, 138358, 8695, 2347917411, 2197168472, 457601402),
 (11, 'A', 'W73_EXACT'): (4407, 4407, 7, 1665, 7, 0, 142, 0, 0, 142, 0, 0, 65609629),
 (11, 'A', 'W73_STRONGER'): (4407, 4407, 7, 1665, 7, 0, 142, 0, 0, 142, 0, 0, 65609629),
 (11, 'A', 'W74_T2'): (4407, 4407, 7, 1665, 7, 0, 142, 0, 0, 142, 0, 0, 65609629),
 (11, 'ALL_D2', 'W73_STRONGER'): (27016, 27016, 3, 5448, 1, 0, 5960, 0, 0, 5960, 0, 0, 1919461943),
 (11, 'ALL_D2', 'W74_T2'): (27016, 27016, 3, 5448, 1, 0, 5960, 0, 0, 5960, 0, 0, 1919461943),
 (11, 'B', 'W73_EXACT'): (275184, 4407, 3, 47468, 0, 0, 58399, 0, 56555, 1844, 0, 2575318021, 173784749),
 (11, 'B', 'W73_STRONGER'): (275184, 4407, 4, 47467, 2, 0, 58329, 0, 56487, 1842, 0, 2575235123, 173759820),
 (11, 'B', 'W74_T2'): (275184, 4407, 3, 47467, 1, 1, 58329, 0, 56487, 1842, 0, 2575235123, 173759820),
 (11, 'C', 'W73_EXACT'): (2978523,
                          4407,
                          4,
                          414965,
                          1,
                          0,
                          705379,
                          602422,
                          100344,
                          2613,
                          2436423152,
                          2740916906,
                          196013132),
 (11, 'C', 'W73_STRONGER'): (2978523,
                             4407,
                             4,
                             414965,
                             1,
                             0,
                             705379,
                             602422,
                             100344,
                             2613,
                             2436423152,
                             2740916906,
                             196013132),
 (11, 'C', 'W74_T2'): (2978523, 4407, 3, 414964, 1, 2, 705372, 602415, 100344, 2613, 2436421672, 2740916906, 196013132),
 (13, 'A', 'W73_EXACT'): (2682, 2682, 10, 1159, 8, 0, 0, 0, 0, 0, 0, 0, 0),
 (13, 'A', 'W73_STRONGER'): (2682, 2682, 7, 1158, 9, 0, 0, 0, 0, 0, 0, 0, 0),
 (13, 'A', 'W74_T2'): (2682, 2682, 7, 1158, 9, 0, 0, 0, 0, 0, 0, 0, 0),
 (13, 'ALL_D2', 'W73_STRONGER'): (19141, 19141, 2, 3946, 4, 0, 4164, 0, 0, 4164, 0, 0, 1803531181),
 (13, 'ALL_D2', 'W74_T2'): (19141, 19141, 2, 3946, 4, 0, 4164, 0, 0, 4164, 0, 0, 1803531181),
 (13, 'B', 'W73_EXACT'): (232295, 2682, 3, 40507, 1, 0, 48685, 0, 47580, 1105, 0, 2003828282, 659686887),
 (13, 'B', 'W73_STRONGER'): (232295, 2682, 3, 40507, 1, 0, 48685, 0, 47580, 1105, 0, 2003828282, 659686887),
 (13, 'B', 'W74_T2'): (232295, 2682, 3, 40507, 1, 0, 48685, 0, 47580, 1105, 0, 2003828282, 659686887),
 (13, 'C', 'W73_EXACT'): (2984673,
                          2682,
                          3,
                          414965,
                          0,
                          0,
                          710004,
                          619966,
                          88419,
                          1619,
                          2523705363,
                          2189453578,
                          675290484),
 (13, 'C', 'W73_STRONGER'): (2984673,
                             2682,
                             4,
                             414964,
                             2,
                             0,
                             708454,
                             618557,
                             88279,
                             1618,
                             2522999236,
                             2189026171,
                             675282208),
 (13, 'C', 'W74_T2'): (2984673, 2682, 4, 414964, 2, 1, 708447, 618551, 88278, 1618, 2522997789, 2189025744, 675282208),
 (17, 'A', 'W73_EXACT'): (1263, 1263, 5, 608, 4, 0, 0, 0, 0, 0, 0, 0, 0),
 (17, 'A', 'W73_STRONGER'): (1263, 1263, 4, 606, 4, 0, 0, 0, 0, 0, 0, 0, 0),
 (17, 'A', 'W74_T2'): (1263, 1263, 4, 606, 4, 0, 0, 0, 0, 0, 0, 0, 0),
 (17, 'ALL_D2', 'W73_STRONGER'): (11034, 11034, 3, 2421, 1, 0, 2259, 0, 0, 2259, 0, 0, 1242827024),
 (17, 'ALL_D2', 'W74_T2'): (11034, 11034, 3, 2421, 1, 1, 2236, 0, 0, 2236, 0, 0, 1241318560),
 (17, 'B', 'W73_EXACT'): (177088, 1263, 3, 31230, 1, 0, 37454, 0, 36908, 546, 0, 1938282110, 222039302),
 (17, 'B', 'W73_STRONGER'): (177088, 1263, 3, 31230, 2, 0, 37442, 0, 36896, 546, 0, 1938247809, 222039302),
 (17, 'B', 'W74_T2'): (177088, 1263, 4, 31230, 2, 1, 37070, 0, 36527, 543, 0, 1932704735, 221980441),
 (17, 'C', 'W73_EXACT'): (2991361,
                          1263,
                          4,
                          414964,
                          1,
                          0,
                          713610,
                          640876,
                          71900,
                          834,
                          2573682247,
                          2133470305,
                          233568169),
 (17, 'C', 'W73_STRONGER'): (2991361,
                             1263,
                             3,
                             414960,
                             5,
                             0,
                             713610,
                             640876,
                             71900,
                             834,
                             2573682247,
                             2133470305,
                             233568169),
 (17, 'C', 'W74_T2'): (2991361, 1263, 3, 414960, 5, 1, 713603, 640870, 71899, 834, 2573680843, 2133469025, 233568169),
 (19, 'A', 'W73_EXACT'): (851, 851, 4, 435, 4, 0, 0, 0, 0, 0, 0, 0, 0),
 (19, 'A', 'W73_STRONGER'): (851, 851, 3, 430, 9, 0, 0, 0, 0, 0, 0, 0, 0),
 (19, 'A', 'W74_T2'): (851, 851, 3, 430, 9, 0, 0, 0, 0, 0, 0, 0, 0),
 (19, 'ALL_D2', 'W73_STRONGER'): (8747, 8747, 3, 1939, 1, 0, 1805, 0, 0, 1805, 0, 0, 771706727),
 (19, 'ALL_D2', 'W74_T2'): (8747, 8747, 3, 1939, 1, 0, 1805, 0, 0, 1805, 0, 0, 771706727),
 (19, 'B', 'W73_EXACT'): (158182, 851, 3, 28210, 0, 0, 33644, 0, 33249, 395, 0, 1585327255, 109480723),
 (19, 'B', 'W73_STRONGER'): (158182, 851, 4, 28210, 3, 0, 33211, 0, 32845, 366, 0, 1579797952, 101601497),
 (19, 'B', 'W74_T2'): (158182, 851, 4, 28210, 3, 0, 33211, 0, 32845, 366, 0, 1579797952, 101601497),
 (19, 'C', 'W73_EXACT'): (2993236, 851, 4, 414961, 4, 0, 714671, 648149, 65925, 597, 2607809523, 1779591907, 120054928),
 (19, 'C', 'W73_STRONGER'): (2993236,
                             851,
                             3,
                             414961,
                             4,
                             0,
                             714671,
                             648149,
                             65925,
                             597,
                             2607809523,
                             1779591907,
                             120054928),
 (19, 'C', 'W74_T2'): (2993236, 851, 3, 414961, 4, 1, 714664, 648142, 65925, 597, 2607808043, 1779591907, 120054928)}

def require(cond, msg):
    if not cond:
        raise AssertionError(msg)


def check_ast_zero_float(path):
    tree = ast.parse(path.read_text(), filename=str(path))
    float_lits = 0
    truedivs = 0
    float_calls = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_lits += 1
        elif isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
            truedivs += 1
        elif isinstance(node, ast.Call):
            fn = node.func
            if isinstance(fn, ast.Name) and fn.id in ("float", "round", "Decimal"):
                float_calls += 1
            elif isinstance(fn, ast.Attribute) and fn.attr in ("truediv", "fsum"):
                float_calls += 1
    require((float_lits, truedivs, float_calls) == (0, 0, 0),
            f"AST float check failed: {(float_lits, truedivs, float_calls)}")
    return (float_lits, truedivs, float_calls)


def main():
    ast_counts = check_ast_zero_float(Path(__file__))
    require(CPP_SRC.is_file(), f"Missing C++ source: {CPP_SRC}")
    require(W74_PY.is_file(), f"Missing W74 source py: {W74_PY}")
    require(W73_JSON.is_file(), f"Missing W73 baseline json: {W73_JSON}")

    with tempfile.TemporaryDirectory() as td:
        bin_path = Path(td).joinpath("w75_mixed_pools_and_alld2")
        t0 = time.perf_counter_ns()
        subprocess.run(
            ["g++", "-O3", "-std=c++17", str(CPP_SRC), "-o", str(bin_path)],
            check=True,
        )
        t1 = time.perf_counter_ns()
        out = subprocess.check_output([str(bin_path)], text=True)
        t2 = time.perf_counter_ns()

    compile_ms = (t1 - t0) // 1000000
    run_ms = (t2 - t1) // 1000000

    lines = out.splitlines()
    require(len(lines) == 67, f"Expected 67 lines, got {len(lines)}")
    require(lines[0] == "CENSUS 3001132", f"Unexpected header: {lines[0]!r}")

    expected_g12_keys = set(product(QS, POOLS_G12, MODES_G12))
    expected_alld2_keys = set(product(QS, ("ALL_D2",), MODES_ALL_D2))
    expected_universe = expected_g12_keys | expected_alld2_keys
    require(len(expected_g12_keys) == 54, "Bad G1/G2 universe size")
    require(len(expected_alld2_keys) == 12, "Bad ALL_D2 universe size")
    require(len(expected_universe) == 66, "Bad total universe size")
    require(set(EXPECTED_66.keys()) == expected_universe, "EXPECTED_66 key mismatch")

    rows = {}
    for line in lines[1:]:
        toks = line.split()
        require(len(toks) == len(FIELDS) + 1 and toks[0] == "RES",
                f"Malformed line: {line!r}")
        pairs = [tok.split("=", 1) for tok in toks[1:]]
        require(all(len(p) == 2 for p in pairs), f"Bad kv pair in: {line!r}")
        require(len({k for k, _ in pairs}) == len(FIELDS) and
                {k for k, _ in pairs} == set(FIELDS),
                f"Field set mismatch in: {line!r}")
        raw = dict(pairs)
        key = (int(raw["q"]), raw["pool"], raw["mode"])
        require(key not in rows, f"Duplicate key rejected: {key}")
        nums = {}
        for k in NUM_FIELDS:
            val_s = raw[k]
            require(val_s.isdigit(), f"Non-integer value {k}={val_s!r} in {key}")
            nums[k] = int(val_s)
        require(nums["surv"] == nums["d0"] + nums["d1"] + nums["d2"],
                f"surv != d0+d1+d2 for {key}")
        require(nums["surv"] <= nums["init"], f"surv > init for {key}")
        require(nums["d2"] <= nums["ng"] <= nums["init"], f"ng bound fail for {key}")
        if key[1] in ("A", "ALL_D2"):
            require(nums["init"] == nums["ng"], f"init != ng for {key}")
            require(nums["d0"] == 0 and nums["d1"] == 0, f"nonzero d0/d1 for {key}")
            require(nums["ch0"] == 0 and nums["ch1"] == 0, f"nonzero ch0/ch1 for {key}")
        if key[1] == "B":
            require(nums["d0"] == 0 and nums["ch0"] == 0, f"nonzero d0/ch0 for {key}")
        if key[2] != "W74_T2":
            require(nums["grp_c3"] == 0, f"nonzero grp_c3 for non-T2 mode {key}")
        rows[key] = nums

    require(set(rows.keys()) == expected_universe,
            f"Cartesian universe mismatch: missing={expected_universe - set(rows.keys())} extra={set(rows.keys()) - expected_universe}")

    # 1. Verify ALL 66/66 rows (54/54 G1/G2 + 12/12 ALL_D2)
    for key, exp_tuple in EXPECTED_66.items():
        got_tuple = tuple(rows[key][k] for k in NUM_FIELDS)
        require(got_tuple == exp_tuple, f"Row mismatch {key}: got={got_tuple} exp={exp_tuple}")

    # 2. Cross-check 25/25 W74 published tuples
    expected_74 = runpy.run_path(str(W74_PY))["EXPECTED_50M"]
    require(len(expected_74) == 25, f"Unexpected W74 tuple count: {len(expected_74)}")
    for key, exp in expected_74.items():
        got = tuple(rows[key][k] for k in ("surv", "d0", "d1", "d2", "ch0", "ch1", "ch2"))
        require(got == exp, f"W74 mismatch {key}: got={got} exp={exp}")

    # 3. Cross-check 12/12 Wave 73 B/C baselines (72 integer counts + charge floors)
    expected_73 = json.loads(W73_JSON.read_text())["primes_q"]
    for q, pool in product(QS, ("B", "C")):
        orig = expected_73[str(q)]["pool_" + pool.lower()]
        v = rows[(q, pool, "W73_EXACT")]
        require([v["d0"], v["d1"], v["d2"]] == orig["surviving_by_depth"],
                f"W73 counts mismatch {(q, pool)}")
        require([v["ch0"], v["ch1"], v["ch2"]] == orig["charge_floor_1e9_by_depth"],
                f"W73 floors mismatch {(q, pool)}")

    # 4. Strict mode monotonicity (W73_EXACT >= W73_STRONGER >= W74_T2)
    mono_fields = ("surv", "d0", "d1", "d2", "ch0", "ch1", "ch2")
    for q, pool in product(QS, POOLS_G12):
        r0 = rows[(q, pool, "W73_EXACT")]
        r1 = rows[(q, pool, "W73_STRONGER")]
        r2 = rows[(q, pool, "W74_T2")]
        require(r0["init"] == r1["init"] == r2["init"], f"mode init mismatch {(q, pool)}")
        require(r0["ng"] == r1["ng"] == r2["ng"], f"mode ng mismatch {(q, pool)}")
        for k in mono_fields:
            require(r0[k] >= r1[k] >= r2[k], f"mode nonmonotone {(q, pool, k)}: {r0[k]}, {r1[k]}, {r2[k]}")

    for q in QS:
        r1 = rows[(q, "ALL_D2", "W73_STRONGER")]
        r2 = rows[(q, "ALL_D2", "W74_T2")]
        require(r1["init"] == r2["init"] == r1["ng"] == r2["ng"], f"ALL_D2 init mismatch q={q}")
        for k in mono_fields:
            require(r1[k] >= r2[k], f"ALL_D2 mode nonmonotone {(q, k)}: {r1[k]}, {r2[k]}")
        require(r1["surv"] == W73_ALL_D2_BASELINE[q],
                f"ALL_D2 W73_STRONGER baseline mismatch q={q}: {r1['surv']} != {W73_ALL_D2_BASELINE[q]}")

    # 5. Strict pool monotonicity (Pool C >= Pool B >= Pool A; ALL_D2 >= A)
    for q, mode in product(QS, MODES_G12):
        pa = rows[(q, "A", mode)]
        pb = rows[(q, "B", mode)]
        pc = rows[(q, "C", mode)]
        require(pa["ng"] == pb["ng"] == pc["ng"], f"pool ng mismatch {(q, mode)}")
        for k in ("init", "surv", "d0", "d1", "d2", "ch0", "ch1", "ch2"):
            require(pc[k] >= pb[k] >= pa[k],
                    f"pool nonmonotone {(q, mode, k)}: C={pc[k]}, B={pb[k]}, A={pa[k]}")

    for q, mode in product(QS, MODES_ALL_D2):
        pa = rows[(q, "A", mode)]
        pd = rows[(q, "ALL_D2", mode)]
        for k in ("init", "surv", "d2", "ch2"):
            require(pd[k] >= pa[k],
                    f"ALL_D2 vs A nonmonotone {(q, mode, k)}: ALL_D2={pd[k]}, A={pa[k]}")

    print(f"AST_ZERO_FLOAT: float_lits={ast_counts[0]} truedivs={ast_counts[1]} float_calls={ast_counts[2]}")
    print(f"TIMING: compile_ms={compile_ms} run_ms={run_ms}")
    print("PASS: 66/66 exact Cartesian keys (54/54 G1/G2 + 12/12 ALL_D2), 0 duplicates, 0 unchecked rows")
    print("PASS: 25/25 Wave 74 published tuples verified")
    print("PASS: 12/12 Wave 73 B/C baselines verified (72 integer counts and charge floors)")
    print("PASS: strict mode monotonicity (W73_EXACT >= W73_STRONGER >= W74_T2) on counts and charges")
    print("PASS: strict pool monotonicity (Pool C >= Pool B >= Pool A; ALL_D2 >= Pool A) on counts and charges")
    print("ALL_D2_T2_DELTAS:")
    for q in QS:
        s1 = rows[(q, "ALL_D2", "W73_STRONGER")]
        s2 = rows[(q, "ALL_D2", "W74_T2")]
        ds = s2["surv"] - s1["surv"]
        dc = s2["ch2"] - s1["ch2"]
        print(
            f"  q={q} init={s1['init']} g12={rows[(q, 'A', 'W73_STRONGER')]['init']} "
            f"W73_STRONGER={s1['surv']} (ch2={s1['ch2']}) "
            f"W74_T2={s2['surv']} (ch2={s2['ch2']}) "
            f"grp_c3={s2['grp_c3']} delta_surv={ds} delta_ch2={dc}"
        )


if __name__ == "__main__":
    main()
