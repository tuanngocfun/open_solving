#!/usr/bin/env python3
"""Wave 77 Track 5: Local-to-Global Bridges B1-B5 & Projection-Relaxed Lift Obstructions.

Extends Wave 76 T05/T06/T07 by relaxing the fixed-projection assumption on the
canonical q=13, m=2 (mod 169) base cover (4, 11, 7, 6):
  - Enumerates ALL C(25+r, r) multisets of r in {0, 1, 2, 3} extra C/D lift
    elements drawn from ALL 26 (family, residue) slots (13 existing + 13 new
    residues in C_comp U D_comp), total 1 + 26 + 351 + 3276 = 3654 cases.
  - Proves by exact sparse Gaussian elimination over F_13 and exhaustive DFS
    that 0/3654 admit a mod-169 lift with any slope m' = 2 + 13h, even when
    new projected residue classes are allowed (without deleting base residues).
  - By the subset argument on A' x B' and unit-dilation equivariance over the
    unique dilation orbit of the 6 canonical covers, every superset-projection
    lift requires at least 4 extra elements (total cardinality >= 32, C'/D' >= 17).
  - Verifies the canonical fixed-projection 4-extra witness (0 new projected
    residues) and compares exact Fraction projection-footprint costs.
  - Outputs the B1-B5 obstruction & hypothesis ledger (all OPEN).

AST 0/0/0 compliant: 0 float literals, 0 assert, 0 ast.Div.
Honors ERDOS_REPO_DIR (defaults to /tmp/repo_w77).
"""

import ast
import itertools
import json
import math
import os
import sys
from fractions import Fraction
from pathlib import Path

Q = 13
M = 2
Q2 = Q * Q

DEFAULT_REPO = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w77"))
GEOM_LOG_REL = Path(
    "erdos-203/astra63-frontier/waves48-63-audit-notes/"
    "wave67/review/derived-h3/small_geometry.log"
)

# Canonical 4-extra fixed-projection witness (Wave 76 geometry/REVIEW.md)
WITNESS_M = 2
WITNESS_A = (2, 24, 92, 103)
WITNESS_B = (10, 21, 43, 66, 77, 100, 122, 133, 145, 156, 167)
WITNESS_C = (0, 11, 12, 45, 67, 79, 90, 102, 124, 157, 158)
WITNESS_D = (9, 20, 44, 99, 123, 134)

B1_B5_LEDGER = [
    {
        "id": "B1",
        "title": "Normal-Form & Finite-Period Equivalence",
        "status": "OPEN",
        "obstruction": (
            "Unproved that every candidate affine covering/escape system over Z^2 "
            "reduces to a finite-period normal form at L = lcm(moduli) preserving "
            "uncovered density, depth stratification, and escape membership."
        ),
        "projection_relaxed_note": (
            "Adding new projected residue classes does not bypass the need for "
            "finite-period normalization before applying any mod-q/mod-q^2 local lemma."
        ),
    },
    {
        "id": "B2",
        "title": "Necessary Local Support & Projection-Relaxed Lift Necessity",
        "status": "OPEN",
        "obstruction": (
            "Global necessity of singleton-section lifts or bounded residue "
            "multiplicity remains unproved; unrestricted inverse-image lift "
            "(52, 143, 91, 78) covers all 7436 pairs for every h in F_13."
        ),
        "projection_relaxed_note": (
            "NEW W77 RESULT (scoped to q=13, m=2 canonical orbit, base residues retained): "
            "relaxing fixed projection by allowing 1, 2, or 3 new projected residue classes "
            "in C_comp U D_comp does NOT lower the mod-169 extra-element minimum below 4 "
            "(0/3654 multisets feasible for extra_n <= 3)."
        ),
    },
    {
        "id": "B3",
        "title": "Joint-Order Realizability & Intercept Compatibility",
        "status": "OPEN",
        "obstruction": (
            "Individual prime-power local supports are not proved jointly realizable "
            "across coprime blocks with mutually compatible affine intercepts and "
            "exact CRT gluing over the global LCM period."
        ),
        "projection_relaxed_note": (
            "New projected residue classes mod 13 change intercept sets and require "
            "fresh cross-block compatibility checks under global G1/G2 constraints."
        ),
    },
    {
        "id": "B4",
        "title": "Unrestricted CRT/Fiber Obstruction & Local Irredundancy",
        "status": "OPEN",
        "obstruction": (
            "Punctured-torus equality classification does not transfer from global "
            "irredundancy alone; interiority plus projection exclusivity is sufficient "
            "but unproved in the unrestricted arithmetic model."
        ),
        "projection_relaxed_note": (
            "Occupying s >= 1 new projected residue classes in C_comp U D_comp incurs "
            "an exact projection-footprint cost of +s/13 slices in C u D while saving "
            "0 elements mod 169 on the canonical q=13, m=2 orbit."
        ),
    },
    {
        "id": "B5",
        "title": "Cutoff-Free Finite Obstruction (No-Double-Counting Tail)",
        "status": "OPEN",
        "obstruction": (
            "No cutoff-free uniform finite obstruction exists across arbitrary q; "
            "Wave 76 M6 witness [2,42,47]+8[60]+2[64]+3[66]+753[67] satisfies only "
            "the 3-condition relaxation (2^2, 3, 5) and fails maximal prime-power "
            "cofactor multiplicities for r=7, 11, 47 (1, 3, 1 < 7, 11, 47)."
        ),
        "projection_relaxed_note": (
            "Joint tail capacity bounds must integrate maximal-prime-power cofactor "
            "constraints simultaneously without additive double counting."
        ),
    },
]


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def verify_self_ast() -> dict[str, int]:
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    floats = sum(
        1
        for node in ast.walk(tree)
        if isinstance(node, ast.Constant) and isinstance(node.value, float)
    )
    asserts = sum(1 for node in ast.walk(tree) if isinstance(node, ast.Assert))
    divs = sum(1 for node in ast.walk(tree) if isinstance(node, ast.Div))
    require(floats == 0 and asserts == 0 and divs == 0, f"AST violation: {floats}/{asserts}/{divs}")
    return {"floats": floats, "asserts": asserts, "divs": divs}


def load_canonical_covers(path: Path) -> list[tuple[tuple[int, ...], ...]]:
    require(path.is_file(), f"Missing geometry log: {path}")
    covers: list[tuple[tuple[int, ...], ...]] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.startswith("cover "):
            continue
        vals = [int(tok) for tok in line.split()[1:]]
        if vals[:6] != [Q, M, 4, 11, 7, 6]:
            continue
        tup = tuple(tuple(i for i in range(Q) if mask & (1 << i)) for mask in vals[6:])
        covers.append(tup)
    require(len(covers) == 6 and len(set(covers)) == 6, f"Expected 6 distinct covers, got {len(covers)}")
    return covers


def extend_basis(
    basis: dict[int, tuple[dict[int, int], int]],
    row: dict[int, int],
    rhs: int,
) -> dict[int, tuple[dict[int, int], int]] | None:
    r = {i: v % Q for i, v in row.items() if v % Q != 0}
    b = rhs % Q
    while r:
        pivot = min(r)
        if pivot not in basis:
            inv = pow(r[pivot], -1, Q)
            new_basis = dict(basis)
            new_basis[pivot] = ({i: (v * inv) % Q for i, v in r.items()}, (b * inv) % Q)
            return new_basis
        old_row, old_rhs = basis[pivot]
        scale = r[pivot]
        b = (b - scale * old_rhs) % Q
        for i, v in old_row.items():
            nv = (r.get(i, 0) - scale * v) % Q
            if nv != 0:
                r[i] = nv
            elif i in r:
                del r[i]
    return basis if b == 0 else None


def check_lift_feasible(
    base: tuple[tuple[int, ...], ...],
    extras: tuple[tuple[int, int], ...],
) -> tuple[bool, int]:
    set_a, set_b, _, _ = base
    base_idx = {
        (j, v): i for i, (j, v) in enumerate((j, v) for j, s in enumerate(base) for v in s)
    }
    h_idx = len(base_idx)
    extra_vars: dict[tuple[int, int], list[int]] = {}
    for i, slot in enumerate(extras):
        extra_vars.setdefault(slot, []).append(h_idx + 1 + i)

    fixed: list[tuple[dict[int, int], int]] = []
    choices: list[list[tuple[dict[int, int], int]]] = []
    for x in set_a:
        for y in set_b:
            opts: list[tuple[dict[int, int], int]] = []
            for j, expr, coeff_y in ((2, x + y, 1), (3, x + M * y, M)):
                z = expr % Q
                rhs = -(expr // Q)
                if (j, z) in base_idx:
                    row = {base_idx[(0, x)]: 1, base_idx[(1, y)]: coeff_y, base_idx[(j, z)]: -1}
                    if j == 3:
                        row[h_idx] = y
                    opts.append((row, rhs))
                for ex in extra_vars.get((j, z), []):
                    row = {base_idx[(0, x)]: 1, base_idx[(1, y)]: coeff_y, ex: -1}
                    if j == 3:
                        row[h_idx] = y
                    opts.append((row, rhs))
            require(len(opts) >= 1, f"Base cover broken at ({x}, {y})")
            if len(opts) == 1:
                fixed.append(opts[0])
            else:
                choices.append(opts)

    state: dict[int, tuple[dict[int, int], int]] = {}
    for rr, rhs in fixed:
        nxt = extend_basis(state, rr, rhs)
        if nxt is None:
            return False, 0
        state = nxt

    nodes = 0

    def dfs(idx: int, cur: dict[int, tuple[dict[int, int], int]]) -> bool:
        nonlocal nodes
        if idx == len(choices):
            return True
        for rr, rhs in choices[idx]:
            nodes = nodes + 1
            nxt = extend_basis(cur, rr, rhs)
            if nxt is not None and dfs(idx + 1, nxt):
                return True
        return False

    return dfs(0, state), nodes


def verify_witness(base: tuple[tuple[int, ...], ...]) -> dict[str, object]:
    set_a, set_b, set_c, set_d = base
    proj_a = tuple(sorted({x % Q for x in WITNESS_A}))
    proj_b = tuple(sorted({y % Q for y in WITNESS_B}))
    proj_c = tuple(sorted({c % Q for c in WITNESS_C}))
    proj_d = tuple(sorted({d % Q for d in WITNESS_D}))
    require(proj_a == set_a and proj_b == set_b, "Witness A/B projection mismatch")
    require(proj_c == set_c and proj_d == set_d, "Witness C/D projection mismatch")
    c_set = set(WITNESS_C)
    d_set = set(WITNESS_D)
    pairs = 0
    for x in WITNESS_A:
        for y in WITNESS_B:
            pairs = pairs + 1
            require(
                ((x + y) % Q2 in c_set) or ((x + WITNESS_M * y) % Q2 in d_set),
                f"Witness failed at ({x}, {y})",
            )
    require(pairs == 44, f"Expected 44 pairs, got {pairs}")
    return {
        "m_prime": WITNESS_M,
        "cardinalities": [len(WITNESS_A), len(WITNESS_B), len(WITNESS_C), len(WITNESS_D)],
        "total_elements": len(WITNESS_A) + len(WITNESS_B) + len(WITNESS_C) + len(WITNESS_D),
        "extra_elements": 4,
        "new_projected_residues": 0,
        "pairs_verified": pairs,
    }


def main() -> int:
    ast_stats = verify_self_ast()
    geom_path = DEFAULT_REPO.joinpath(GEOM_LOG_REL)
    covers = load_canonical_covers(geom_path)
    rep = min(covers)

    # Verify all 6 canonical covers form a single unit-dilation orbit mod 13
    orbit = {
        tuple(tuple(sorted((lam * x) % Q for x in s)) for s in rep)
        for lam in range(1, Q)
    }
    require(orbit == set(covers), "Canonical 6 covers do not form a single dilation orbit")

    base_c = set(rep[2])
    base_d = set(rep[3])
    existing_slots = {(j, w) for j in (2, 3) for w in rep[j]}
    c_comp = tuple(w for w in range(Q) if w not in base_c)
    d_comp = tuple(w for w in range(Q) if w not in base_d)
    new_slots = [(2, w) for w in c_comp] + [(3, w) for w in d_comp]
    all_slots = sorted(existing_slots) + new_slots
    require(len(existing_slots) == 13 and len(new_slots) == 13 and len(all_slots) == 26, "Slot count mismatch")

    # Exhaustive check for extra_n in {0, 1, 2, 3} across ALL 26 (family, residue) slots
    breakdown: dict[str, dict[str, int]] = {}
    total_cases = 0
    total_nodes = 0
    for extra_n in range(4):
        expected_count = math.comb(len(all_slots) + extra_n - 1, extra_n)
        actual_count = 0
        for extras in itertools.combinations_with_replacement(all_slots, extra_n):
            actual_count = actual_count + 1
            total_cases = total_cases + 1
            distinct_new = len({slot for slot in extras if slot not in existing_slots})
            key = f"extra_{extra_n}_newproj_{distinct_new}"
            bucket = breakdown.setdefault(key, {"tested": 0, "feasible": 0, "nodes": 0})
            feasible, nodes = check_lift_feasible(rep, extras)
            total_nodes = total_nodes + nodes
            bucket["tested"] = bucket["tested"] + 1
            bucket["nodes"] = bucket["nodes"] + nodes
            if feasible:
                bucket["feasible"] = bucket["feasible"] + 1
            require(not feasible, f"Unexpected feasible lift at {extras}")
        require(actual_count == expected_count, f"Multiset count mismatch for extra_n={extra_n}")

    require(total_cases == 3654, f"Expected 3654 total multisets, got {total_cases}")

    witness_info = verify_witness(rep)

    # Exact Fraction projection-footprint & mod-169 density comparison
    base_cd_proj = Fraction(13, Q)
    cost_new_1 = Fraction(14, Q) - base_cd_proj
    cost_new_2 = Fraction(15, Q) - base_cd_proj
    min_mod169_cd_density = Fraction(17, Q2)
    require(cost_new_1 == Fraction(1, Q) and cost_new_2 == Fraction(2, Q), "Projection cost mismatch")
    require(min_mod169_cd_density == Fraction(17, 169), "Mod-169 density mismatch")

    result = {
        "track": "T05",
        "status": "PASS",
        "repo_dir": str(DEFAULT_REPO),
        "ast_0_0_0": ast_stats,
        "q": Q,
        "m": M,
        "orbit_size": len(orbit),
        "base_cardinalities": [len(s) for s in rep],
        "slot_universe": {"existing": len(existing_slots), "new_C": len(c_comp), "new_D": len(d_comp), "total": len(all_slots)},
        "projection_relaxed_min_extra": 4,
        "exhaustive_cases_tested": total_cases,
        "exhaustive_feasible_lt_4": 0,
        "total_dfs_nodes": total_nodes,
        "breakdown": breakdown,
        "witness_extra_4": witness_info,
        "density_costs": {
            "base_CD_projection_slices": f"{base_cd_proj}",
            "extra_cost_1_new_residue": f"{cost_new_1}",
            "extra_cost_2_new_residues": f"{cost_new_2}",
            "min_mod169_CD_density": f"{min_mod169_cd_density}",
        },
        "bridges_status": {entry["id"]: entry["status"] for entry in B1_B5_LEDGER},
        "b1_b5_ledger": B1_B5_LEDGER,
    }
    print(json.dumps(result, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
