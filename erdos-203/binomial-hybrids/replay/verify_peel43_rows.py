"""Rebuild all five first-round prime-square blocks and CRT data from the reviewed JSON."""

from math import isqrt
from pathlib import Path
import json
import re

HERE = Path(__file__).resolve().parents[1]
EXPECTED_COUNTS = {23: 21, 31: 15, 37: 11, 41: 8, 43: 6}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def recompute(cert, q=43):
    m = q * q
    eligible = [row for row in cert["rows"] if row["e"] % m == 0]
    require(len(eligible) == EXPECTED_COUNTS[q] == len({r["p"] for r in eligible}),
            f"unexpected start-of-round rows for ({q},2)")
    require([q, 2, len(eligible)] in cert["smooth43_peel_rounds"][0],
            f"round-one ledger does not record this ({q},2) block")
    ledger = sorted((row["p"], row["e"]) for row in cert["peeled_div43_primes"]
                    if [1, q, 2, len(eligible)] in row["matched_peels"])
    require(ledger == sorted((row["p"], row["e"]) for row in eligible if row["e"] % 43 == 0),
            "peel records do not match the start-of-round rows")

    proof_rows = []
    for row in eligible:
        p, e = row["p"], row["e"]
        require(p > 3 and all(p % i for i in range(2, isqrt(p) + 1)), f"not prime: {p}")
        require(e % (m * q) != 0, f"higher {q}-valuation at {p}")
        require(pow(2, e, p) == pow(3, e, p) == 1, f"order does not divide e at {p}")
        require(all(e % k or pow(2, e // k, p) != 1 or pow(3, e // k, p) != 1
                    for k in range(2, e + 1)), f"order is not minimal at {p}")
        g, h = pow(2, e // m, p), pow(3, e // m, p)
        require(pow(g, m, p) == 1 and pow(g, q, p) != 1, f"wrong projected order at {p}")
        slope = next((i for i in range(m) if pow(g, i, p) == h), None)
        require(slope is not None and row["odd_slopes"][str(q)] == [1, slope % q],
                f"projection does not match the recorded direction at {p}")
        proof_rows.append((p, e, slope))
    return sorted(proof_rows)


def verify_rows(source, expected, name="rows"):
    match = re.search(rf"^def {re.escape(name)} : List Row :=\s*\[([^\]]*)\]", source, re.MULTILINE)
    require(match is not None, "Lean row declaration missing")
    entries = re.findall(r"⟨\s*(\d+),\s*(\d+),\s*(\d+)⟩", match[1])
    observed = [tuple(map(int, entry)) for entry in entries]
    require(observed == expected, "Lean rows differ from the independently rebuilt block data")


def verify_grid(source, first_round, name="otherRoundOneModuli", omitted=(23, 43)):
    match = re.search(rf"^def {re.escape(name)} : List Nat :=\s*\[([^\]]*)\]",
                      source, re.MULTILINE)
    require(match is not None, "Lean round-one grid declaration missing")
    observed = [tuple(map(int, part.strip().split("^"))) for part in match[1].split(",")]
    expected = [(q, j) for q, j, _ in first_round if not (q in omitted and j == 2)]
    require(observed == expected, "Lean CRT grid differs from the recorded first round")


if __name__ == "__main__":
    cert = json.loads((HERE.parent / "combined-screen" / "smooth_43_certificate.json").read_text())
    blocks = {}
    batch = (HERE / "lean" / "PeelSquareBatch.lean").read_text()
    for q in EXPECTED_COUNTS:
        blocks[q] = recompute(cert, q)
        if q in (23, 43):
            verify_rows((HERE / "lean" / f"Peel{q}Layer.lean").read_text(), blocks[q])
        else:
            verify_rows(batch, blocks[q], f"rows{q}")
        print(f"All {len(blocks[q])} ({q},2) rows match.")
    ids = [p for rows in blocks.values() for p, _, _ in rows]
    require(len(set(ids)) == len(ids) == 61, "expected 61 distinct prime-square rows")
    first_round = cert["smooth43_peel_rounds"][0]
    require({q for q, j, _ in first_round if j == 2} == set(EXPECTED_COUNTS),
            "prime-square block coverage differs from the first round")
    verify_grid((HERE / "lean" / "PeelRoundCRT.lean").read_text(), first_round)
    verify_grid(batch, first_round, "remainingModuli", EXPECTED_COUNTS)
    print("All 61 rows are distinct; the five verified and nine external cells match the ledger.")
