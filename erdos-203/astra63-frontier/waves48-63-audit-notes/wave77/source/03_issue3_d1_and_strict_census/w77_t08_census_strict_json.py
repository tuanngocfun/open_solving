#!/usr/bin/env python3
"""Wave 77 Track 8: Strict Key-Validated Census Verifier & JSON Reporter.

AST 0/0/0 (0 float literals, 0 assert statements, 0 ast.Div nodes; also 0
float/round/Decimal/truediv/fsum calls). Honors ERDOS_REPO_DIR, fixes W76's
source-resolution provenance defect via deterministic repo-relative lookup +
SHA-256 verification against the pinned W75/W76 C++ kernel, supports
--toy-cutoff and --run-50m, and emits a single structured JSON summary line.
"""
import argparse
import ast
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import isqrt, lcm
import os
from pathlib import Path
import runpy
import subprocess
import tempfile
import time

DEFAULT_REPO = Path("/tmp/repo_w77")
PINNED_CPP_SHA256 = "a5f6614cb7e4f0a7b1018d266c5b4ef5026174bf06628fa1eea9ece327f544fc"
W76_REL_CPP = Path("erdos-203/astra63-frontier/waves48-63-audit-notes/wave76/source/04_issue3_and_strict_50m_census/w75_mixed_pools_and_alld2.cpp")
W75_REL_CPP = Path("erdos-203/astra63-frontier/waves48-63-audit-notes/wave75/source/02_corrected_escape_and_strict_66_census/w75_mixed_pools_and_alld2.cpp")

QS = (5, 7, 11, 13, 17, 19)
POOLS_G12 = ("A", "B", "C")
MODES_G12 = ("W73_EXACT", "W73_STRONGER", "W74_T2")
MODES_ALL_D2 = ("W73_STRONGER", "W74_T2")
ALL_MODES = ("W73_EXACT", "W73_STRONGER", "W74_T2")

FIELDS = (
    "q", "pool", "mode", "init", "ng", "rounds",
    "grp_c1", "grp_c2", "grp_c3", "surv",
    "d0", "d1", "d2", "ch0", "ch1", "ch2",
)
NUM_FIELDS = FIELDS[3:]
TOY_NAMES = ("init", "ng", "rounds", "grp_c1", "grp_c2", "grp_c3", "surv", "d0", "d1", "d2")

W73_ALL_D2_BASELINE = {
    5: 33691,
    7: 15878,
    11: 5960,
    13: 4164,
    17: 2259,
    19: 1805,
}

EXPECTED_66 = {
    (5, "A", "W73_EXACT"): (48510, 48510, 4, 12127, 2, 0, 7202, 0, 0, 7202, 0, 0, 474345799),
    (5, "A", "W73_STRONGER"): (48510, 48510, 3, 12127, 3, 0, 7168, 0, 0, 7168, 0, 0, 473490497),
    (5, "A", "W74_T2"): (48510, 48510, 3, 12127, 2, 2, 7152, 0, 0, 7152, 0, 0, 473347748),
    (5, "ALL_D2", "W73_STRONGER"): (145123, 145123, 2, 24270, 4, 0, 33691, 0, 0, 33691, 0, 0, 2430154859),
    (5, "ALL_D2", "W74_T2"): (145123, 145123, 2, 24270, 4, 1, 33684, 0, 0, 33684, 0, 0, 2430117871),
    (5, "B", "W73_EXACT"): (629690, 48510, 3, 104937, 1, 0, 134460, 0, 118066, 16394, 0, 2373646588, 559153855),
    (5, "B", "W73_STRONGER"): (629690, 48510, 3, 104937, 1, 0, 134460, 0, 118066, 16394, 0, 2373646588, 559153855),
    (5, "B", "W74_T2"): (629690, 48510, 3, 104937, 1, 1, 134427, 0, 118033, 16394, 0, 2373621588, 559153855),
    (5, "C", "W73_EXACT"): (2904519, 48510, 3, 414931, 0, 0, 669147, 474634, 172931, 21582, 2096990833, 2484186189, 597819245),
    (5, "C", "W73_STRONGER"): (2904519, 48510, 3, 414931, 0, 0, 669147, 474634, 172931, 21582, 2096990833, 2484186189, 597819245),
    (5, "C", "W74_T2"): (2904519, 48510, 3, 414931, 0, 0, 669147, 474634, 172931, 21582, 2096990833, 2484186189, 597819245),
    (7, "A", "W73_EXACT"): (17536, 17536, 4, 5205, 1, 0, 1774, 0, 0, 1774, 0, 0, 346428665),
    (7, "A", "W73_STRONGER"): (17536, 17536, 3, 5201, 6, 0, 1749, 0, 0, 1749, 0, 0, 345825043),
    (7, "A", "W74_T2"): (17536, 17536, 3, 5201, 6, 0, 1749, 0, 0, 1749, 0, 0, 345825043),
    (7, "ALL_D2", "W73_STRONGER"): (70249, 70249, 3, 12551, 4, 0, 15878, 0, 0, 15878, 0, 0, 1665384830),
    (7, "ALL_D2", "W74_T2"): (70249, 70249, 3, 12551, 4, 0, 15878, 0, 0, 15878, 0, 0, 1665384830),
    (7, "B", "W73_EXACT"): (438666, 17536, 3, 74308, 1, 0, 92629, 0, 86383, 6246, 0, 2058928109, 432400046),
    (7, "B", "W73_STRONGER"): (438666, 17536, 3, 74308, 2, 0, 92623, 0, 86377, 6246, 0, 2058911984, 432400046),
    (7, "B", "W74_T2"): (438666, 17536, 3, 74308, 2, 0, 92623, 0, 86377, 6246, 0, 2058911984, 432400046),
    (7, "C", "W73_EXACT"): (2948419, 17536, 3, 414965, 2, 0, 688592, 541260, 138618, 8714, 2348800166, 2197479849, 457708636),
    (7, "C", "W73_STRONGER"): (2948419, 17536, 4, 414964, 4, 0, 687020, 539966, 138359, 8695, 2347918799, 2197169112, 457601402),
    (7, "C", "W74_T2"): (2948419, 17536, 4, 414964, 4, 1, 687013, 539960, 138358, 8695, 2347917411, 2197168472, 457601402),
    (11, "A", "W73_EXACT"): (4407, 4407, 7, 1665, 7, 0, 142, 0, 0, 142, 0, 0, 65609629),
    (11, "A", "W73_STRONGER"): (4407, 4407, 7, 1665, 7, 0, 142, 0, 0, 142, 0, 0, 65609629),
    (11, "A", "W74_T2"): (4407, 4407, 7, 1665, 7, 0, 142, 0, 0, 142, 0, 0, 65609629),
    (11, "ALL_D2", "W73_STRONGER"): (27016, 27016, 3, 5448, 1, 0, 5960, 0, 0, 5960, 0, 0, 1919461943),
    (11, "ALL_D2", "W74_T2"): (27016, 27016, 3, 5448, 1, 0, 5960, 0, 0, 5960, 0, 0, 1919461943),
    (11, "B", "W73_EXACT"): (275184, 4407, 3, 47468, 0, 0, 58399, 0, 56555, 1844, 0, 2575318021, 173784749),
    (11, "B", "W73_STRONGER"): (275184, 4407, 4, 47467, 2, 0, 58329, 0, 56487, 1842, 0, 2575235123, 173759820),
    (11, "B", "W74_T2"): (275184, 4407, 3, 47467, 1, 1, 58329, 0, 56487, 1842, 0, 2575235123, 173759820),
    (11, "C", "W73_EXACT"): (2978523, 4407, 4, 414965, 1, 0, 705379, 602422, 100344, 2613, 2436423152, 2740916906, 196013132),
    (11, "C", "W73_STRONGER"): (2978523, 4407, 4, 414965, 1, 0, 705379, 602422, 100344, 2613, 2436423152, 2740916906, 196013132),
    (11, "C", "W74_T2"): (2978523, 4407, 3, 414964, 1, 2, 705372, 602415, 100344, 2613, 2436421672, 2740916906, 196013132),
    (13, "A", "W73_EXACT"): (2682, 2682, 10, 1159, 8, 0, 0, 0, 0, 0, 0, 0, 0),
    (13, "A", "W73_STRONGER"): (2682, 2682, 7, 1158, 9, 0, 0, 0, 0, 0, 0, 0, 0),
    (13, "A", "W74_T2"): (2682, 2682, 7, 1158, 9, 0, 0, 0, 0, 0, 0, 0, 0),
    (13, "ALL_D2", "W73_STRONGER"): (19141, 19141, 2, 3946, 4, 0, 4164, 0, 0, 4164, 0, 0, 1803531181),
    (13, "ALL_D2", "W74_T2"): (19141, 19141, 2, 3946, 4, 0, 4164, 0, 0, 4164, 0, 0, 1803531181),
    (13, "B", "W73_EXACT"): (232295, 2682, 3, 40507, 1, 0, 48685, 0, 47580, 1105, 0, 2003828282, 659686887),
    (13, "B", "W73_STRONGER"): (232295, 2682, 3, 40507, 1, 0, 48685, 0, 47580, 1105, 0, 2003828282, 659686887),
    (13, "B", "W74_T2"): (232295, 2682, 3, 40507, 1, 0, 48685, 0, 47580, 1105, 0, 2003828282, 659686887),
    (13, "C", "W73_EXACT"): (2984673, 2682, 3, 414965, 0, 0, 710004, 619966, 88419, 1619, 2523705363, 2189453578, 675290484),
    (13, "C", "W73_STRONGER"): (2984673, 2682, 4, 414964, 2, 0, 708454, 618557, 88279, 1618, 2522999236, 2189026171, 675282208),
    (13, "C", "W74_T2"): (2984673, 2682, 4, 414964, 2, 1, 708447, 618551, 88278, 1618, 2522997789, 2189025744, 675282208),
    (17, "A", "W73_EXACT"): (1263, 1263, 5, 608, 4, 0, 0, 0, 0, 0, 0, 0, 0),
    (17, "A", "W73_STRONGER"): (1263, 1263, 4, 606, 4, 0, 0, 0, 0, 0, 0, 0, 0),
    (17, "A", "W74_T2"): (1263, 1263, 4, 606, 4, 0, 0, 0, 0, 0, 0, 0, 0),
    (17, "ALL_D2", "W73_STRONGER"): (11034, 11034, 3, 2421, 1, 0, 2259, 0, 0, 2259, 0, 0, 1242827024),
    (17, "ALL_D2", "W74_T2"): (11034, 11034, 3, 2421, 1, 1, 2236, 0, 0, 2236, 0, 0, 1241318560),
    (17, "B", "W73_EXACT"): (177088, 1263, 3, 31230, 1, 0, 37454, 0, 36908, 546, 0, 1938282110, 222039302),
    (17, "B", "W73_STRONGER"): (177088, 1263, 3, 31230, 2, 0, 37442, 0, 36896, 546, 0, 1938247809, 222039302),
    (17, "B", "W74_T2"): (177088, 1263, 4, 31230, 2, 1, 37070, 0, 36527, 543, 0, 1932704735, 221980441),
    (17, "C", "W73_EXACT"): (2991361, 1263, 4, 414964, 1, 0, 713610, 640876, 71900, 834, 2573682247, 2133470305, 233568169),
    (17, "C", "W73_STRONGER"): (2991361, 1263, 3, 414960, 5, 0, 713610, 640876, 71900, 834, 2573682247, 2133470305, 233568169),
    (17, "C", "W74_T2"): (2991361, 1263, 3, 414960, 5, 1, 713603, 640870, 71899, 834, 2573680843, 2133469025, 233568169),
    (19, "A", "W73_EXACT"): (851, 851, 4, 435, 4, 0, 0, 0, 0, 0, 0, 0, 0),
    (19, "A", "W73_STRONGER"): (851, 851, 3, 430, 9, 0, 0, 0, 0, 0, 0, 0, 0),
    (19, "A", "W74_T2"): (851, 851, 3, 430, 9, 0, 0, 0, 0, 0, 0, 0, 0),
    (19, "ALL_D2", "W73_STRONGER"): (8747, 8747, 3, 1939, 1, 0, 1805, 0, 0, 1805, 0, 0, 771706727),
    (19, "ALL_D2", "W74_T2"): (8747, 8747, 3, 1939, 1, 0, 1805, 0, 0, 1805, 0, 0, 771706727),
    (19, "B", "W73_EXACT"): (158182, 851, 3, 28210, 0, 0, 33644, 0, 33249, 395, 0, 1585327255, 109480723),
    (19, "B", "W73_STRONGER"): (158182, 851, 4, 28210, 3, 0, 33211, 0, 32845, 366, 0, 1579797952, 101601497),
    (19, "B", "W74_T2"): (158182, 851, 4, 28210, 3, 0, 33211, 0, 32845, 366, 0, 1579797952, 101601497),
    (19, "C", "W73_EXACT"): (2993236, 851, 4, 414961, 4, 0, 714671, 648149, 65925, 597, 2607809523, 1779591907, 120054928),
    (19, "C", "W73_STRONGER"): (2993236, 851, 3, 414961, 4, 0, 714671, 648149, 65925, 597, 2607809523, 1779591907, 120054928),
    (19, "C", "W74_T2"): (2993236, 851, 3, 414961, 4, 1, 714664, 648142, 65925, 597, 2607808043, 1779591907, 120054928),
}


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def check_ast_zero_zero_zero(path):
    tree = ast.parse(path.read_text(), filename=str(path))
    float_lits = 0
    assert_nodes = 0
    truedivs = 0
    float_calls = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_lits += 1
        elif isinstance(node, ast.Assert):
            assert_nodes += 1
        elif isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
            truedivs += 1
        elif isinstance(node, ast.Call):
            fn = node.func
            if isinstance(fn, ast.Name) and fn.id in ("float", "round", "Decimal"):
                float_calls += 1
            elif isinstance(fn, ast.Attribute) and fn.attr in ("truediv", "fsum"):
                float_calls += 1
    require(
        (float_lits, assert_nodes, truedivs, float_calls) == (0, 0, 0, 0),
        f"AST 0/0/0 check failed: floats={float_lits} asserts={assert_nodes} divs={truedivs} calls={float_calls}",
    )
    return {
        "float_literals": float_lits,
        "assert_nodes": assert_nodes,
        "ast_div_nodes": truedivs,
        "float_calls": float_calls,
    }


def resolve_cpp_src(repo_dir):
    candidates = (
        repo_dir.joinpath(W76_REL_CPP),
        repo_dir.joinpath(W75_REL_CPP),
    )
    for path in candidates:
        if path.is_file():
            digest = sha256(path.read_bytes()).hexdigest()
            require(
                digest == PINNED_CPP_SHA256,
                f"C++ SHA-256 mismatch for {path}: got={digest} exp={PINNED_CPP_SHA256}",
            )
            return path, digest
    raise FileNotFoundError(f"Could not find pinned w75_mixed_pools_and_alld2.cpp in {candidates}")


def expected_key_universe():
    g12 = set(product(QS, POOLS_G12, MODES_G12))
    alld2 = set(product(QS, ("ALL_D2",), MODES_ALL_D2))
    require(len(g12) == 54, "Bad G1/G2 universe size")
    require(len(alld2) == 12, "Bad ALL_D2 universe size")
    total = g12 | alld2
    require(len(total) == 66, "Bad total universe size")
    require(set(EXPECTED_66.keys()) == total, "EXPECTED_66 key mismatch")
    return total


def parse_and_verify_output(out_text, expected_74, expected_73):
    lines = out_text.splitlines()
    require(len(lines) == 67, f"Expected 67 lines, got {len(lines)}")
    require(lines[0] == "CENSUS 3001132", f"Unexpected header: {lines[0]!r}")

    universe = expected_key_universe()
    rows = {}
    for line in lines[1:]:
        toks = line.split()
        require(len(toks) == len(FIELDS) + 1 and toks[0] == "RES", f"Malformed line: {line!r}")
        pairs = [tok.split("=", 1) for tok in toks[1:]]
        require(all(len(p) == 2 for p in pairs), f"Bad kv pair in: {line!r}")
        keys_in_row = [k for k, _ in pairs]
        require(
            len(set(keys_in_row)) == len(FIELDS) and set(keys_in_row) == set(FIELDS),
            f"Field set mismatch in: {line!r}",
        )
        raw = dict(pairs)
        require(raw["q"].isdigit(), f"Non-integer q={raw['q']!r}")
        key = (int(raw["q"]), raw["pool"], raw["mode"])
        require(key in universe, f"Unexpected key: {key}")
        require(key not in rows, f"Duplicate key rejected: {key}")
        nums = {}
        for k in NUM_FIELDS:
            val_s = raw[k]
            require(val_s.isdigit(), f"Non-integer value {k}={val_s!r} in {key}")
            nums[k] = int(val_s)
        require(nums["surv"] == nums["d0"] + nums["d1"] + nums["d2"], f"surv != d0+d1+d2 for {key}")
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

    require(
        set(rows.keys()) == universe,
        f"Cartesian universe mismatch: missing={universe - set(rows.keys())} extra={set(rows.keys()) - universe}",
    )

    for key, exp_tuple in EXPECTED_66.items():
        got_tuple = tuple(rows[key][k] for k in NUM_FIELDS)
        require(got_tuple == exp_tuple, f"Row mismatch {key}: got={got_tuple} exp={exp_tuple}")

    require(len(expected_74) == 25, f"Unexpected W74 tuple count: {len(expected_74)}")
    for key, exp in expected_74.items():
        got = tuple(rows[key][k] for k in ("surv", "d0", "d1", "d2", "ch0", "ch1", "ch2"))
        require(got == exp, f"W74 mismatch {key}: got={got} exp={exp}")

    for q, pool in product(QS, ("B", "C")):
        orig = expected_73[str(q)]["pool_" + pool.lower()]
        v = rows[(q, pool, "W73_EXACT")]
        require([v["d0"], v["d1"], v["d2"]] == orig["surviving_by_depth"], f"W73 counts mismatch {(q, pool)}")
        require([v["ch0"], v["ch1"], v["ch2"]] == orig["charge_floor_1e9_by_depth"], f"W73 floors mismatch {(q, pool)}")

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
        require(
            r1["surv"] == W73_ALL_D2_BASELINE[q],
            f"ALL_D2 W73_STRONGER baseline mismatch q={q}: {r1['surv']} != {W73_ALL_D2_BASELINE[q]}",
        )

    for q, mode in product(QS, MODES_G12):
        pa = rows[(q, "A", mode)]
        pb = rows[(q, "B", mode)]
        pc = rows[(q, "C", mode)]
        require(pa["ng"] == pb["ng"] == pc["ng"], f"pool ng mismatch {(q, mode)}")
        for k in ("init", "surv", "d0", "d1", "d2", "ch0", "ch1", "ch2"):
            require(pc[k] >= pb[k] >= pa[k], f"pool nonmonotone {(q, mode, k)}: C={pc[k]}, B={pb[k]}, A={pa[k]}")

    for q, mode in product(QS, MODES_ALL_D2):
        pa = rows[(q, "A", mode)]
        pd = rows[(q, "ALL_D2", mode)]
        for k in ("init", "surv", "d2", "ch2"):
            require(pd[k] >= pa[k], f"ALL_D2 vs A nonmonotone {(q, mode, k)}: ALL_D2={pd[k]}, A={pa[k]}")

    return rows


def run_parser_reject_tests(expected_74, expected_73):
    t0 = time.perf_counter_ns()
    lines = ["CENSUS 3001132"]
    for (q, pool, mode), nums in EXPECTED_66.items():
        fields = dict(zip(FIELDS, (q, pool, mode, *nums)))
        lines.append("RES " + " ".join(f"{k}={v}" for k, v in fields.items()))

    parse_and_verify_output("\n".join(lines) + "\n", expected_74, expected_73)

    row = lines[1]
    cases = {
        "header_wrong": ["CENSUS 3001131", *lines[1:]],
        "missing_row": lines[:-1],
        "duplicate_row_same_length": [*lines[:-1], row],
        "extra_field": [lines[0], row + " bogus=0", *lines[2:]],
        "duplicate_field": [lines[0], row.replace("ch2=", "ch1="), *lines[2:]],
        "negative_count": [lines[0], row.replace("surv=7202", "surv=-7202"), *lines[2:]],
        "wrong_charge": [lines[0], row.replace("ch2=474345799", "ch2=474345800"), *lines[2:]],
        "wrong_mode": [lines[0], row.replace("W73_EXACT", "FAKE"), *lines[2:]],
        "wrong_pool": [lines[0], row.replace("pool=A", "pool=Z"), *lines[2:]],
        "nonzero_mode_c3": [lines[0], row.replace("grp_c3=0", "grp_c3=1"), *lines[2:]],
        "wrong_depth": [lines[0], row.replace("d1=0", "d1=1"), *lines[2:]],
        "blank_row": [lines[0], "", *lines[2:]],
    }
    require(len(cases) == 12, f"Expected 12 negative cases, got {len(cases)}")
    rejected = {}
    for name, ls in cases.items():
        try:
            parse_and_verify_output("\n".join(ls) + "\n", expected_74, expected_73)
        except (ValueError, KeyError) as exc:
            rejected[name] = str(exc)
        else:
            raise ValueError(f"Parser unexpectedly accepted malformed case: {name}")
    elapsed_ms = (time.perf_counter_ns() - t0) // 1000000
    return {
        "positive_accepted": 1,
        "negative_rejected": len(rejected),
        "negative_total": len(cases),
        "rejected_reasons": rejected,
        "elapsed_ms": elapsed_ms,
    }


def compare_historical_w74_logs(w74_census_dir):
    known = {}
    for fname in ("mixed_50m.log", "any_d2_50m.log"):
        fpath = w74_census_dir.joinpath(fname)
        require(fpath.is_file(), f"Missing historical log: {fpath}")
        lines = fpath.read_text().splitlines()
        require(lines[0] == "CENSUS 3001132", f"Unexpected header in {fname}")
        for line in lines:
            if not line.startswith("RES "):
                continue
            vals = dict(tok.split("=", 1) for tok in line.split()[1:])
            pool = "ALL_D2" if fname == "any_d2_50m.log" else vals["pool"]
            key = (int(vals["q"]), pool, vals["mode"])
            require(key not in known, f"Duplicate key in historical logs: {key}")
            row_tuple = tuple(int(vals[k]) for k in NUM_FIELDS)
            require(key in EXPECTED_66 and row_tuple == EXPECTED_66[key], f"Historical mismatch for {key}")
            known[key] = row_tuple
    require(len(known) == 60, f"Expected 60 historical keys, got {len(known)}")
    new_keys = set(EXPECTED_66.keys()) - set(known.keys())
    expected_new = {(q, "ALL_D2", "W74_T2") for q in QS}
    require(new_keys == expected_new, f"Unexpected new key set: {new_keys}")
    return {
        "matched_rows": len(known),
        "total_rows": len(EXPECTED_66),
        "matched_integer_fields": len(known) * len(NUM_FIELDS),
        "new_keys_isolated": sorted([q, p, m] for q, p, m in new_keys),
    }


def toy_factors(n):
    ret = {}
    for d in range(2, isqrt(n) + 1):
        if d * d > n:
            break
        while n % d == 0:
            ret[d] = ret.get(d, 0) + 1
            n //= d
    if n > 1:
        ret[n] = 1
    return ret


def toy_order(a, p):
    x = a % p
    k = 1
    while x != 1:
        x = (x * a) % p
        k += 1
    return k


def toy_slope(p, e, r):
    a = pow(2, e // r, p)
    b = pow(3, e // r, p)
    if a == 1:
        require(b != 1, "nonprimitive")
        return None
    return next(k for k in range(r) if pow(a, k, p) == b)


def toy_depth(e, q):
    if e % q:
        return 0
    if e % (q * q):
        return 1
    return 2


def toy_selected(d, p, e, q, pool):
    if pool == "ALL_D2":
        return d == 2
    if d < 2:
        return (d == 1 and pool == "B") or pool == "C"
    a = pow(2, e // (q * q), p)
    b = pow(3, e // (q * q), p)
    if pow(a, q, p) == 1:
        return False
    return next(k for k in range(q * q) if pow(a, k, p) == b) % q in (0, 1)


def toy_peel(q, pool, mode, records):
    rows = {p: e for p, e in records if toy_selected(toy_depth(e, q), p, e, q, pool)}
    original = len(rows)
    g = sum(toy_depth(e, q) == 2 for e in rows.values())
    rounds = 0
    cs = Counter()
    while rows:
        groups = defaultdict(lambda: defaultdict(list))
        for p, e in rows.items():
            for r, s in toy_factors(e).items():
                groups[r][s].append((p, e))
        eliminate = set()
        for r, d_map in groups.items():
            heavy = d_map[max(d_map)]
            n = len(heavy)
            directions = Counter(toy_slope(p, e, r) for p, e in heavy)
            t1, t2 = (sorted(directions.values(), reverse=True) + [0, 0])[:2]
            if n < r:
                reason = 1
            elif (mode == 0 and n == r and t1 < r) or (mode >= 1 and t1 < r and n < r + t1):
                reason = 2
            elif mode == 2 and t1 < r and n == r + t1 and t2 >= 2 and t1 * (t1 - 1) + t2 < r:
                reason = 3
            else:
                reason = 0
            if reason:
                eliminate.update(p for p, _ in heavy)
                cs[reason] += 1
        if not eliminate:
            break
        rows = {p: e for p, e in rows.items() if p not in eliminate}
        rounds += 1
    counts = [sum(toy_depth(e, q) == d for e in rows.values()) for d in range(3)]
    weights = (1, q, q * q)
    charges = [
        sum((Fraction(weights[d], e) for e in rows.values() if toy_depth(e, q) == d), Fraction())
        for d in range(3)
    ]
    scaled_floors = tuple((x.numerator * (10 ** 9)) // x.denominator for x in charges)
    return (original, g, rounds, cs[1], cs[2], cs[3], len(rows), *counts, *scaled_floors)


def run_toy_crosscheck(cpp_src, cutoff):
    t0 = time.perf_counter_ns()
    src = cpp_src.read_text()
    old_check = 'if (l != h) throw std::runtime_error("indeterminate floor");'
    require(src.count(old_check) == 1, "Missing floor-check marker in C++ source")
    diagnostic = src.replace(old_check, "")
    old_out = 'std::cout << " ch" << d << "=" << (U)l;'
    require(diagnostic.count(old_out) == 1, "Missing floor-output marker in C++ source")
    diagnostic = diagnostic.replace(old_out, 'std::cout << " ch" << d << "=" << (U)l << ":" << (U)h;')

    records = [
        (p, lcm(toy_order(2, p), toy_order(3, p)))
        for p in range(5, cutoff + 1)
        if all(p % d for d in range(2, isqrt(p) + 1))
    ]
    with tempfile.TemporaryDirectory() as td:
        toy_cpp = Path(td).joinpath("toy.cpp")
        toy_bin = Path(td).joinpath("toy")
        toy_cpp.write_text(diagnostic)
        subprocess.run(
            ["g++", "-O3", "-std=c++17", f"-DCENSUS_P={cutoff}", str(toy_cpp), "-o", str(toy_bin)],
            check=True,
        )
        out = subprocess.check_output([str(toy_bin)], text=True)

    lines = out.splitlines()
    require(lines[0] == f"CENSUS {len(records)}", f"Toy prime count mismatch: {lines[0]}")
    expected_keys = {(q, p, m) for q in QS for p in ("A", "B", "C", "ALL_D2") for m in range(3) if p != "ALL_D2" or m != 0}
    seen_keys = set()
    ambiguous = 0
    for line in lines[1:]:
        toks = line.split()
        require(toks[0] == "RES", f"Bad toy row header: {line}")
        vals = dict(tok.split("=", 1) for tok in toks[1:])
        q = int(vals["q"])
        pool = vals["pool"]
        mode = ALL_MODES.index(vals["mode"])
        key = (q, pool, mode)
        require(key not in seen_keys, f"Duplicate toy key: {key}")
        seen_keys.add(key)
        exp = toy_peel(q, pool, mode, records)
        got = tuple(int(vals[k]) for k in TOY_NAMES)
        require(got == exp[:len(TOY_NAMES)], f"Toy mismatch {key}: got={got} exp={exp[:len(TOY_NAMES)]}")
        for d in range(3):
            lo_s, hi_s = vals[f"ch{d}"].split(":", 1)
            lo = int(lo_s)
            hi = int(hi_s)
            exp_floor = exp[len(TOY_NAMES) + d]
            require(lo <= exp_floor <= hi and hi - lo <= 1, f"Toy bracket mismatch {key} d={d}: {lo}:{hi} vs {exp_floor}")
            if lo != hi:
                ambiguous += 1
    require(seen_keys == expected_keys, "Toy missing/extra keys")
    elapsed_ms = (time.perf_counter_ns() - t0) // 1000000
    return {
        "cutoff": cutoff,
        "direct_joint_orders": len(records),
        "rows_matched": len(seen_keys),
        "rows_total": 66,
        "noncharge_ints_matched": len(seen_keys) * len(TOY_NAMES),
        "fraction_floor_inclusions": len(seen_keys) * 3,
        "straddling_brackets": ambiguous,
        "elapsed_ms": elapsed_ms,
    }


def run_live_50m(cpp_src, expected_74, expected_73):
    with tempfile.TemporaryDirectory() as td:
        bin_path = Path(td).joinpath("w75_mixed_pools_and_alld2")
        t0 = time.perf_counter_ns()
        subprocess.run(
            ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", str(cpp_src), "-o", str(bin_path)],
            check=True,
        )
        t1 = time.perf_counter_ns()
        out = subprocess.check_output([str(bin_path)], text=True)
        t2 = time.perf_counter_ns()

    compile_ms = (t1 - t0) // 1000000
    run_ms = (t2 - t1) // 1000000
    rows = parse_and_verify_output(out, expected_74, expected_73)

    deltas = {}
    for q in QS:
        s1 = rows[(q, "ALL_D2", "W73_STRONGER")]
        s2 = rows[(q, "ALL_D2", "W74_T2")]
        deltas[str(q)] = {
            "init": s1["init"],
            "w73_stronger_surv": s1["surv"],
            "w74_t2_surv": s2["surv"],
            "delta_surv": s2["surv"] - s1["surv"],
            "w73_stronger_ch2": s1["ch2"],
            "w74_t2_ch2": s2["ch2"],
            "delta_ch2": s2["ch2"] - s1["ch2"],
            "grp_c3": s2["grp_c3"],
        }

    return {
        "executed": True,
        "compile_ms": compile_ms,
        "run_ms": run_ms,
        "total_ms": compile_ms + run_ms,
        "rows_matched": len(rows),
        "integer_fields_matched": len(rows) * len(NUM_FIELDS),
        "raw_sha256": sha256(out.encode("utf-8")).hexdigest(),
        "w74_published_tuples": 25,
        "w73_bc_baselines": 12,
        "all_d2_t2_deltas": deltas,
    }


def main():
    parser = argparse.ArgumentParser(description="Wave 77 Track 8 strict JSON census verifier")
    parser.add_argument("--run-50m", action="store_true", help="Compile and run full P=50,000,000 census live")
    parser.add_argument("--toy-cutoff", type=int, default=5000, help="Cutoff for exact Fraction toy cross-check")
    args = parser.parse_args()

    wall_t0 = time.perf_counter_ns()
    ast_audit = check_ast_zero_zero_zero(Path(__file__))

    repo_dir = Path(os.environ.get("ERDOS_REPO_DIR", str(DEFAULT_REPO)))
    require(repo_dir.is_dir(), f"Missing ERDOS_REPO_DIR: {repo_dir}")

    cpp_src, cpp_sha256 = resolve_cpp_src(repo_dir)
    w74_py = repo_dir.joinpath(
        "erdos-203/astra63-frontier/waves48-63-audit-notes/wave74/source/02_incidence_peeling_and_escape/verify_w74_incidence_and_escape.py"
    )
    w73_json = repo_dir.joinpath(
        "erdos-203/astra63-frontier/waves48-63-audit-notes/wave73/review/peeling/mixed_floor_corrections.json"
    )
    w74_census_dir = repo_dir.joinpath(
        "erdos-203/astra63-frontier/waves48-63-audit-notes/wave74/review/census"
    )
    require(w74_py.is_file(), f"Missing W74 source py: {w74_py}")
    require(w73_json.is_file(), f"Missing W73 baseline json: {w73_json}")

    expected_74 = runpy.run_path(str(w74_py))["EXPECTED_50M"]
    expected_73 = json.loads(w73_json.read_text())["primes_q"]

    parser_neg = run_parser_reject_tests(expected_74, expected_73)
    historical = compare_historical_w74_logs(w74_census_dir)
    toy = run_toy_crosscheck(cpp_src, args.toy_cutoff)

    if args.run_50m:
        live_50m = run_live_50m(cpp_src, expected_74, expected_73)
    else:
        live_50m = {"executed": False, "note": "pass --run-50m to execute full P=50,000,000 census"}

    total_ms = (time.perf_counter_ns() - wall_t0) // 1000000
    summary = {
        "track": "T08",
        "status": "PASS",
        "repo_dir": str(repo_dir),
        "cpp_src": str(cpp_src),
        "cpp_sha256": cpp_sha256,
        "ast": ast_audit,
        "parser_fixtures": parser_neg,
        "historical_w74": historical,
        "toy": toy,
        "live_50m": live_50m,
        "wall_total_ms": total_ms,
    }
    print(json.dumps(summary, sort_keys=False))


if __name__ == "__main__":
    main()
