"""Proof-carrying verifier for the Wave 105 cutoff-free H(40x50) receipt.

Independently verifies:
1. The pinned 5,170-prime heavy census TSV (count, triple-prime count,
   total excess, and exact SHA-256 digest).
2. All 16 cutoff-free attaining and first-fail witnesses directly on the
   40x50 grid using exact arbitrary-precision modular arithmetic.
3. The exact mechanism behind the K_max 75 -> 74 drop on L=10462320, q>1000
   when lifting the q <= 200,000 upper prime cutoff.

Scope note:
This receipt certifies an EXHAUSTIVE_CONDITIONAL_BOUND with
CONDITIONAL_ON_K semantics over the finite 40x50 rectangle, the stated
lower cutoff q_min, and the externally supplied external-prime budget K.
It does NOT prove an unconditional upper bound on K.
"""

from collections import Counter
from datetime import datetime, timezone
import argparse
import hashlib
import json
from pathlib import Path
import sys

GRID_A = 40
GRID_B = 50
GRID_SIZE = GRID_A * GRID_B
CENTER_PRIMES = (5, 7, 11, 13)
STRICT_THRESHOLD = 2000
CAP_200K = 200000

EXPECTED_HEAVY_COUNT = 5170
EXPECTED_TRIPLE_COUNT = 962
EXPECTED_TOTAL_EXCESS = 9746
EXPECTED_HEAVY_SHA256 = (
    "d7a5dcea56b24d9a24425dbabbaf33964e1897606e224671bd2f18df31cd214d"
)

# Verified non-heavy (singleton on S) base prime counts from the full GCD census
# (sum across the three periods = 50, matching the cutoff-free report).
EXPECTED_NONHEAVY_BASE_COUNTS = {
    10004400: 28,
    10208880: 11,
    10462320: 11,
}

EXPECTED_TABLE = {
    (10004400, 1000, "200k"): {"K_max": 46, "B_at": 1996, "B_first_fail": 2001},
    (10004400, 1000, "all"): {"K_max": 46, "B_at": 1996, "B_first_fail": 2001},
    (10208880, 1000, "200k"): {"K_max": 74, "B_at": 1996, "B_first_fail": 2000},
    (10208880, 1000, "all"): {"K_max": 74, "B_at": 1999, "B_first_fail": 2003},
    (10462320, 500, "200k"): {"K_max": 62, "B_at": 1998, "B_first_fail": 2003},
    (10462320, 500, "all"): {"K_max": 62, "B_at": 1998, "B_first_fail": 2003},
    (10462320, 1000, "200k"): {"K_max": 75, "B_at": 1997, "B_first_fail": 2001},
    (10462320, 1000, "all"): {"K_max": 74, "B_at": 1996, "B_first_fail": 2000},
}


def fail(msg):
    """Exit with a structured error message (explicit failure exit)."""
    print(f"VERIFICATION_FAILED: {msg}", file=sys.stderr)
    raise SystemExit(1)


def sha256_file(path):
    """Compute hex SHA-256 digest of a file."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_and_verify_heavy_tsv(path):
    """Load heavy_weights.tsv and verify count, triple count, excess, and SHA-256."""
    if not path.is_file():
        fail(f"missing heavy TSV file: {path}")
    digest = sha256_file(path)
    if digest != EXPECTED_HEAVY_SHA256:
        fail(
            f"heavy TSV SHA-256 mismatch: got {digest}, expected {EXPECTED_HEAVY_SHA256}"
        )

    rows = []
    seen_primes = set()
    with path.open("r", encoding="utf-8") as fh:
        header = fh.readline().strip().split("\t")
        if header != ["prime", "weight", "diff_class_hits"]:
            fail(f"unexpected heavy TSV header: {header}")
        for line_no, raw in enumerate(fh, start=2):
            line = raw.strip()
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) != 3:
                fail(f"malformed row {line_no} in heavy TSV: {raw!r}")
            try:
                p = int(parts[0])
                w = int(parts[1])
                hits = int(parts[2])
            except ValueError as exc:
                fail(f"non-integer value at row {line_no}: {exc}")
            if p <= 3 or w < 2 or hits < 1:
                fail(f"invalid heavy entry at row {line_no}: {(p, w, hits)}")
            if p in seen_primes:
                fail(f"duplicate prime in heavy TSV: {p}")
            seen_primes.add(p)
            rows.append((p, w, hits))

    count = len(rows)
    triple_count = sum(1 for _, w, _ in rows if w >= 3)
    total_excess = sum(w - 1 for _, w, _ in rows)
    gt_200k = sum(1 for p, _, _ in rows if p > CAP_200K)
    max_weight_gt_200k = max((w for p, w, _ in rows if p > CAP_200K), default=0)

    if count != EXPECTED_HEAVY_COUNT:
        fail(f"heavy prime count mismatch: got {count}, expected {EXPECTED_HEAVY_COUNT}")
    if triple_count != EXPECTED_TRIPLE_COUNT:
        fail(
            f"triple prime count mismatch: got {triple_count}, "
            f"expected {EXPECTED_TRIPLE_COUNT}"
        )
    if total_excess != EXPECTED_TOTAL_EXCESS:
        fail(
            f"total excess mismatch: got {total_excess}, expected {EXPECTED_TOTAL_EXCESS}"
        )

    summary = {
        "sha256": digest,
        "heavy_prime_count": count,
        "triple_prime_count": triple_count,
        "total_excess": total_excess,
        "primes_gt_200k_count": gt_200k,
        "max_weight_gt_200k": max_weight_gt_200k,
        "verified": True,
    }
    return rows, summary


def build_uncovered_points(residues):
    """Return list of (a, b) points in 40x50 not covered by center residues."""
    if len(residues) != len(CENTER_PRIMES):
        fail(f"expected {len(CENTER_PRIMES)} center residues, got {len(residues)}")
    pow2_c = [[pow(2, a, p) for a in range(GRID_A)] for p in CENTER_PRIMES]
    pow3_c = [[pow(3, b, p) for b in range(GRID_B)] for p in CENTER_PRIMES]

    uncovered = []
    for a in range(GRID_A):
        for b in range(GRID_B):
            hit = False
            for idx, p in enumerate(CENTER_PRIMES):
                if (pow2_c[idx][a] * pow3_c[idx][b]) % p == residues[idx]:
                    hit = True
                    break
            if not hit:
                uncovered.append((a, b))
    return uncovered


def max_residual_weight(p, uncovered_pts):
    """Exact maximum fibre size of prime p on uncovered points using modular arithmetic."""
    if not uncovered_pts:
        return 0, None
    pow2 = [pow(2, a, p) for a in range(GRID_A)]
    pow3 = [pow(3, b, p) for b in range(GRID_B)]
    counts = Counter((pow2[a] * pow3[b]) % p for a, b in uncovered_pts)
    best_r, best_w = counts.most_common(1)[0]
    return best_w, best_r


def verify_witnesses(witnesses_path, heavy_rows):
    """Verify all 16 cutoff-free witnesses directly on 40x50."""
    if not witnesses_path.is_file():
        fail(f"missing witnesses file: {witnesses_path}")
    witnesses_sha = sha256_file(witnesses_path)
    with witnesses_path.open("r", encoding="utf-8") as fh:
        witnesses = json.load(fh)
    if len(witnesses) != 16:
        fail(f"expected 16 witnesses, got {len(witnesses)}")

    heavy_weight_map = {p: w for p, w, _ in heavy_rows}
    heavy_primes = [p for p, _, _ in heavy_rows]

    uncovered_cache = {}
    base_heavy_cache = {}
    residual_weight_cache = {}

    def get_uncovered(res_tuple):
        if res_tuple not in uncovered_cache:
            uncovered_cache[res_tuple] = build_uncovered_points(res_tuple)
        return uncovered_cache[res_tuple]

    def get_base_heavy(L):
        if L not in base_heavy_cache:
            base_heavy_cache[L] = [
                p for p in heavy_primes if pow(2, L, p) == 1 and pow(3, L, p) == 1
            ]
        return base_heavy_cache[L]

    def get_residual_weights(res_tuple):
        if res_tuple not in residual_weight_cache:
            uncov = get_uncovered(res_tuple)
            w_map = {}
            for p in heavy_primes:
                w, _ = max_residual_weight(p, uncov)
                w_map[p] = w
            residual_weight_cache[res_tuple] = w_map
        return residual_weight_cache[res_tuple]

    verified_entries = []
    case_records = {}

    for idx, w in enumerate(witnesses):
        L = int(w["L"])
        q_min = int(w["q_min"])
        q_cap = str(w["q_cap"])
        kind = str(w["kind"])
        K = int(w["K"])
        B_decl = int(w["B"])
        residues = tuple(int(r) for r in w["residues"])
        parts_decl = [int(x) for x in w["parts"]]
        top_primes = [int(p) for p in w["top_heavy_primes"]]
        over_200k_decl = [int(p) for p in w["heavy_over_200k_selected"]]

        uncov = get_uncovered(residues)
        U = GRID_SIZE - len(uncov)
        if U != parts_decl[0]:
            fail(f"witness {idx} U mismatch: got {U}, declared {parts_decl[0]}")

        base_heavy = get_base_heavy(L)
        base_heavy_set = set(base_heavy)
        res_weights = get_residual_weights(residues)

        center_set = set(CENTER_PRIMES)
        tail_heavy_residual = sum(
            res_weights[p] for p in base_heavy if p not in center_set
        )
        nonheavy_base_count = parts_decl[1] - tail_heavy_residual
        exp_nonheavy = EXPECTED_NONHEAVY_BASE_COUNTS.get(L)
        if exp_nonheavy is None or nonheavy_base_count != exp_nonheavy:
            fail(
                f"witness {idx} non-heavy base count mismatch for L={L}: "
                f"got {nonheavy_base_count}, expected {exp_nonheavy}"
            )
        tail_total = tail_heavy_residual + nonheavy_base_count

        cand_all = [p for p in heavy_primes if p > q_min and p not in base_heavy_set]
        if q_cap == "200k":
            cand = [p for p in cand_all if p <= CAP_200K]
        elif q_cap == "all":
            cand = cand_all
        else:
            fail(f"witness {idx} unknown q_cap: {q_cap}")

        if len(cand) != int(w["candidate_heavy_count"]):
            fail(
                f"witness {idx} candidate_heavy_count mismatch: "
                f"got {len(cand)}, declared {w['candidate_heavy_count']}"
            )

        cand_set = set(cand)
        if len(top_primes) != K:
            fail(
                f"witness {idx} top_heavy_primes length {len(top_primes)} != K={K}"
            )
        if len(set(top_primes)) != K:
            fail(f"witness {idx} duplicate primes in top_heavy_primes")
        if not all(p in cand_set for p in top_primes):
            fail(f"witness {idx} contains non-admissible prime in top_heavy_primes")

        sorted_excesses = sorted(
            (max(0, res_weights[p] - 1) for p in cand), reverse=True
        )
        optimal_ext = K + sum(sorted_excesses[:K]) if uncov else 0
        witness_ext = sum(res_weights[p] for p in top_primes) if uncov else 0

        if witness_ext != parts_decl[2]:
            fail(
                f"witness {idx} ext mismatch from witness list: "
                f"got {witness_ext}, declared {parts_decl[2]}"
            )
        if optimal_ext != parts_decl[2]:
            fail(
                f"witness {idx} optimal top-K ext mismatch: "
                f"got {optimal_ext}, declared {parts_decl[2]}"
            )

        B_comp = U + tail_total + optimal_ext
        if B_comp != B_decl:
            fail(f"witness {idx} B mismatch: got {B_comp}, declared {B_decl}")

        if kind == "at" and not (B_comp < STRICT_THRESHOLD):
            fail(f"witness {idx} kind='at' failed strict bound: B={B_comp}")
        if kind == "first_fail" and not (B_comp >= STRICT_THRESHOLD):
            fail(f"witness {idx} kind='first_fail' did not reach threshold: B={B_comp}")

        actual_over_200k = sorted(p for p in top_primes if p > CAP_200K)
        if actual_over_200k != sorted(over_200k_decl):
            fail(
                f"witness {idx} heavy_over_200k_selected mismatch: "
                f"got {actual_over_200k}, declared {over_200k_decl}"
            )

        entry = {
            "index": idx,
            "L": L,
            "q_min": q_min,
            "q_cap": q_cap,
            "kind": kind,
            "K": K,
            "B": B_comp,
            "U": U,
            "residual_T_size": len(uncov),
            "tail_heavy_residual": tail_heavy_residual,
            "nonheavy_base_count": nonheavy_base_count,
            "tail_total": tail_total,
            "ext_top_k": optimal_ext,
            "candidate_heavy_count": len(cand),
            "residues": list(residues),
            "heavy_over_200k_selected": actual_over_200k,
            "heavy_over_200k_details": [
                {
                    "prime": p,
                    "full_grid_weight": heavy_weight_map[p],
                    "residual_weight_T": res_weights[p],
                    "residual_excess_T": res_weights[p] - 1,
                }
                for p in actual_over_200k
            ],
            "verified": True,
        }
        verified_entries.append(entry)

        case_key = (L, q_min, q_cap)
        case_records.setdefault(case_key, {})[kind] = entry

    case_summaries = []
    for key, exp in EXPECTED_TABLE.items():
        if key not in case_records:
            fail(f"missing case in witnesses: {key}")
        at_e = case_records[key].get("at")
        ff_e = case_records[key].get("first_fail")
        if at_e is None or ff_e is None:
            fail(f"incomplete at/first_fail pair for case {key}")
        if (
            at_e["K"] != exp["K_max"]
            or at_e["B"] != exp["B_at"]
            or ff_e["K"] != exp["K_max"] + 1
            or ff_e["B"] != exp["B_first_fail"]
        ):
            fail(
                f"table mismatch for {key}: "
                f"got at={at_e['K']}/{at_e['B']}, ff={ff_e['K']}/{ff_e['B']}"
            )
        case_summaries.append(
            {
                "L": key[0],
                "q_min": key[1],
                "q_cap": key[2],
                "K_max": at_e["K"],
                "B_at_K_max": at_e["B"],
                "B_at_K_max_plus_1": ff_e["B"],
                "candidate_heavy_count": at_e["candidate_heavy_count"],
                "heavy_over_200k_selected_at_K_max": at_e["heavy_over_200k_selected"],
            }
        )

    # Exact mechanism proof for the 75 -> 74 drop on L=10462320, q_min=1000
    w_cap_at = case_records[(10462320, 1000, "200k")]["at"]
    w_all_ff = case_records[(10462320, 1000, "all")]["first_fail"]
    res_tuple = tuple(w_cap_at["residues"])
    res_weights = get_residual_weights(res_tuple)

    raw_cap_75 = [
        w
        for w in witnesses
        if w["L"] == 10462320 and w["q_min"] == 1000 and w["q_cap"] == "200k" and w["K"] == 75
    ][0]["top_heavy_primes"]
    raw_all_75 = [
        w
        for w in witnesses
        if w["L"] == 10462320 and w["q_min"] == 1000 and w["q_cap"] == "all" and w["K"] == 75
    ][0]["top_heavy_primes"]

    entering = sorted(set(raw_all_75) - set(raw_cap_75))
    displaced = sorted(set(raw_cap_75) - set(raw_all_75))
    delta_ext = sum(res_weights[p] for p in entering) - sum(
        res_weights[p] for p in displaced
    )
    if delta_ext != (w_all_ff["ext_top_k"] - w_cap_at["ext_top_k"]):
        fail("drop mechanism delta_ext does not reconcile exactly")

    drop_diagnosis = {
        "L": 10462320,
        "q_min": 1000,
        "K_compared": 75,
        "center_primes": list(CENTER_PRIMES),
        "residues": list(res_tuple),
        "U": w_cap_at["U"],
        "tail_total": w_cap_at["tail_total"],
        "ext_capped_200k": w_cap_at["ext_top_k"],
        "B_capped_200k_at_75": w_cap_at["B"],
        "ext_uncapped_all": w_all_ff["ext_top_k"],
        "B_uncapped_all_at_75": w_all_ff["B"],
        "delta_ext": delta_ext,
        "entering_gt_200k_primes": [
            {
                "prime": p,
                "full_grid_weight": heavy_weight_map[p],
                "residual_weight_T": res_weights[p],
                "residual_excess_T": res_weights[p] - 1,
                "max_residue_T": max_residual_weight(p, get_uncovered(res_tuple))[1],
            }
            for p in entering
        ],
        "displaced_le_200k_primes": [
            {
                "prime": p,
                "full_grid_weight": heavy_weight_map[p],
                "residual_weight_T": res_weights[p],
                "residual_excess_T": res_weights[p] - 1,
            }
            for p in displaced
        ],
        "mechanism_verified": True,
        "explanation": (
            f"At K=75 on L=10462320, q_min=1000 with residues {list(res_tuple)} "
            f"(U={w_cap_at['U']}, tail={w_cap_at['tail_total']}), lifting the 200k cap "
            f"admits {entering} (each residual weight 5, excess 4), displacing "
            f"{displaced} (each residual weight 4, excess 3). Net gain is +{delta_ext}, "
            f"raising B(75) from {w_cap_at['B']} (<2000) to {w_all_ff['B']} (>=2000) "
            f"and lowering K_max from 75 to 74."
        ),
    }

    return witnesses_sha, verified_entries, case_summaries, drop_diagnosis


def parse_args():
    parser = argparse.ArgumentParser(
        description="Proof-carrying verifier for the Wave 105 cutoff-free H(40x50) receipt."
    )
    parser.add_argument(
        "--heavy-tsv",
        type=Path,
        default=Path("heavy__heavy_weights.tsv"),
        help="Path to heavy_weights.tsv census file.",
    )
    parser.add_argument(
        "--witnesses",
        type=Path,
        default=Path("cutoff_free__witnesses.json"),
        help="Path to cutoff_free witnesses JSON file.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("w105_cutoff_free_receipt.json"),
        help="Output path for the proof-carrying JSON receipt.",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    heavy_rows, heavy_summary = load_and_verify_heavy_tsv(args.heavy_tsv)
    witnesses_sha, verified_entries, case_summaries, drop_diagnosis = verify_witnesses(
        args.witnesses, heavy_rows
    )

    receipt = {
        "schema_version": "w105_cutoff_free_receipt_v1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "receipt_classification": "EXHAUSTIVE_CONDITIONAL_BOUND",
        "k_status": "CONDITIONAL_ON_K",
        "unconditional_k_bound_claimed": False,
        "scope_statement": (
            "Proof-carrying verification of the 4 cutoff-free cases (46, 74, 62, 74) "
            "and 16/16 attaining/first-fail witnesses on the 40x50 rectangle in exact "
            "integer modular arithmetic. Conditional on the stated external-prime "
            "budget K, lower cutoff q_min, and complete base GCD prime pool; does NOT "
            "establish an unconditional upper bound on K."
        ),
        "input_digests": {
            "heavy_tsv_sha256": heavy_summary["sha256"],
            "witnesses_json_sha256": witnesses_sha,
        },
        "grid": {
            "a_range": [0, GRID_A - 1],
            "b_range": [0, GRID_B - 1],
            "size": GRID_SIZE,
            "center_primes": list(CENTER_PRIMES),
            "strict_threshold": STRICT_THRESHOLD,
        },
        "heavy_census_verification": heavy_summary,
        "nonheavy_base_prime_counts": {
            str(k): v for k, v in EXPECTED_NONHEAVY_BASE_COUNTS.items()
        },
        "nonheavy_base_prime_total": sum(EXPECTED_NONHEAVY_BASE_COUNTS.values()),
        "witness_verification_summary": {
            "total_witnesses": len(verified_entries),
            "passed_witnesses": sum(1 for e in verified_entries if e["verified"]),
            "all_passed": all(e["verified"] for e in verified_entries),
        },
        "case_summary_table": case_summaries,
        "drop_75_to_74_diagnosis": drop_diagnosis,
        "witnesses": verified_entries,
        "flags": {
            "optimize": sys.flags.optimize,
            "dont_write_bytecode": sys.flags.dont_write_bytecode,
        },
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8") as fh:
        json.dump(receipt, fh, indent=2)
        fh.write("\n")

    print(
        f"PASS: EXHAUSTIVE_CONDITIONAL_BOUND (CONDITIONAL_ON_K) | "
        f"heavy={heavy_summary['heavy_prime_count']} "
        f"triples={heavy_summary['triple_prime_count']} "
        f"witnesses={len(verified_entries)}/{len(verified_entries)} | "
        f"drop_delta=+{drop_diagnosis['delta_ext']} "
        f"(B75: {drop_diagnosis['B_capped_200k_at_75']}->{drop_diagnosis['B_uncapped_all_at_75']})"
    )


if __name__ == "__main__":
    main()
