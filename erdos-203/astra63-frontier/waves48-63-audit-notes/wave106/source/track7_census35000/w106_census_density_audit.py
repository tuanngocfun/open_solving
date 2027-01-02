import json
import math
from fractions import Fraction
from pathlib import Path

PKG_ROOT = Path(__file__).resolve().parent.parent


def main():
    c35 = json.loads((PKG_ROOT / "data" / "census_35000.json").read_text())
    sup = [tuple(x) for x in c35["support"]]
    checkpoints = {}
    for M in (100, 200, 300, 1000, 1100, 1350, 2000, 5000, 10000, 20000, 35000):
        sub = [(p, e) for p, e in sup if e <= M]
        checkpoints[str(M)] = len(sub)

    expected = {
        "100": 29, "200": 59, "300": 82, "1000": 238, "1100": 262,
        "1350": 312, "2000": 442, "5000": 1006, "10000": 1859,
        "20000": 3469, "35000": 5713,
    }
    if checkpoints != expected:
        raise RuntimeError(f"Checkpoint mismatch: {checkpoints} vs {expected}")

    # Mod-36 tail concentration in (1350, 10000] and (10000, 35000]
    intervals = {}
    for label, lo, hi in (("1350_to_10000", 1350, 10000), ("10000_to_35000", 10000, 35000)):
        sub = [(p, e) for p, e in sup if lo < e <= hi]
        tot_d36 = sum(math.gcd(e, 36) / e for _, e in sub)
        heavy_d36 = sum(math.gcd(e, 36) / e for _, e in sub if math.gcd(e, 36) in (12, 18, 36))
        intervals[label] = {
            "count": len(sub),
            "sum_d36_over_e": round(tot_d36, 6),
            "d36_in_12_18_36_share_pct": round(100.0 * heavy_d36 / tot_d36, 2),
        }

    print(json.dumps({"checkpoints": checkpoints, "mod36_tail_intervals": intervals}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
