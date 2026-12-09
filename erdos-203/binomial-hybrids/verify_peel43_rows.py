"""Cross-check the Lean (43,2) dataset against the reviewed JSON certificate."""

from math import isqrt
from pathlib import Path
import json
import re

HERE = Path(__file__).resolve().parent
Q = 43
M = Q * Q


def require(condition, message):
    if not condition:
        raise ValueError(message)


def recompute(cert):
    eligible = [row for row in cert["rows"] if row["e"] % M == 0]
    require(len(eligible) == 6, "expected six start-of-round rows")
    require([Q, 2, len(eligible)] in cert["smooth43_peel_rounds"][0],
            "round-one ledger does not record this (43,2) block")
    ledger = sorted((row["p"], row["e"]) for row in cert["peeled_div43_primes"]
                    if [1, Q, 2, len(eligible)] in row["matched_peels"])
    require(ledger == sorted((row["p"], row["e"]) for row in eligible),
            "peel records do not match the start-of-round rows")

    proof_rows = []
    for row in eligible:
        p, e = row["p"], row["e"]
        require(p > 3 and all(p % i for i in range(2, isqrt(p) + 1)), f"not prime: {p}")
        require(e % (M * Q) != 0, f"higher 43-valuation at {p}")
        require(pow(2, e, p) == pow(3, e, p) == 1, f"order does not divide e at {p}")
        require(all(e % k or pow(2, e // k, p) != 1 or pow(3, e // k, p) != 1
                    for k in range(2, e + 1)), f"order is not minimal at {p}")
        g, h = pow(2, e // M, p), pow(3, e // M, p)
        require(pow(g, M, p) == 1 and pow(g, Q, p) != 1, f"wrong projected order at {p}")
        slope = next((i for i in range(M) if pow(g, i, p) == h), None)
        require(slope is not None and row["odd_slopes"]["43"] == [1, slope % Q],
                f"projection does not match the recorded direction at {p}")
        proof_rows.append((p, e, slope))
    return sorted(proof_rows)


def verify_rows(source, expected):
    match = re.search(r"^def rows : List Row :=\s*\[([^\]]*)\]", source, re.MULTILINE)
    require(match is not None, "Lean row declaration missing")
    entries = re.findall(r"⟨\s*(\d+),\s*(\d+),\s*(\d+)⟩", match[1])
    observed = [tuple(map(int, entry)) for entry in entries]
    require(observed == expected, "Lean rows differ from the independently rebuilt (43,2) data")


if __name__ == "__main__":
    cert = json.loads((HERE.parent / "combined-screen" / "smooth_43_certificate.json").read_text())
    expected = recompute(cert)
    verify_rows((HERE / "Peel43Layer.lean").read_text(), expected)
    print("All six (prime, joint order, normalized slope mod 1849) rows match:", expected)
