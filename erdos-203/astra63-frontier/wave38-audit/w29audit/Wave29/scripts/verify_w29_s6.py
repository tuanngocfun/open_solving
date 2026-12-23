#!/usr/bin/env python3
"""W29-S6 independent pure-integer verification (S = 10^24, zero float literals)."""
import ast
import json
import zipfile
from fractions import Fraction
from math import gcd
from pathlib import Path

BASE = Path("/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/redteam_w28")
S = 10**24
D = Fraction(20, 17)
DELTA = Fraction(3, 20)


def floor_S(z: Fraction) -> int:
    num = z.numerator * S
    return num // z.denominator


def ceil_S(z: Fraction) -> int:
    num = z.numerator * S
    return -((-num) // z.denominator)


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def main() -> None:
    # 0. AST check: zero float literals in this script and head_correct_joint_reprice.py
    for script_path in [Path(__file__), BASE / "expanded_review/head_correct_joint_reprice.py"]:
        tree = ast.parse(script_path.read_text())
        floats = [
            (n.lineno, n.value)
            for n in ast.walk(tree)
            if isinstance(n, ast.Constant) and isinstance(n.value, float)
        ]
        print(f"AST float check {script_path.name}: {len(floats)} floats")

    # 1. Verify q=11..23 expanded-base head rows from logs
    rows = []
    for log_name in [
        "expanded_review/q11_correct_joint_reprice.log",
        "expanded_review/head_correct_joint_reprice.log",
    ]:
        for line in (BASE / log_name).read_text().splitlines():
            if line.startswith("{"):
                rows.append(json.loads(line))
    rows.sort(key=lambda r: r["q"])
    assert [r["q"] for r in rows] == [11, 13, 17, 19, 23]

    expected_new = {
        11: 107376917705474691759246,
        13: 65161066421517072831985,
        17: 38677164880733094967485,
        19: 36997964876771778088753,
        23: 52950476108273832068330,
    }
    total_new = 0
    total_old = 0
    for r in rows:
        q = r["q"]
        assert r["new_charge_S"] == expected_new[q], f"mismatch q={q}"
        assert r["tail_rem_S"] >= 0, f"negative tail q={q}"
        assert r["m2_S"] > 0, f"nonpositive m2 q={q}"
        assert r["saving_vs_old_S"] == r["old_charge_S"] - r["new_charge_S"]
        # Check C1 + C2 - Cross rounded consistency (within 2 ULP)
        c12x = r["C1_floor_S"] + r["C2_floor_S"] - r["cross_ceil_S"]
        diff_ulp = r["corr_floor_S"] - c12x
        assert 0 <= diff_ulp <= 2, f"unexpected ULP diff q={q}: {diff_ulp}"
        total_new += r["new_charge_S"]
        total_old += r["old_charge_S"]
        print(
            f"q={q}: new={r['new_charge_S']} old={r['old_charge_S']} "
            f"saving={r['saving_vs_old_S']} tail_rem={r['tail_rem_S']} ulp_gap={diff_ulp}"
        )

    assert total_new == 301163589992770469715799
    assert total_old == 323541616417217271339460
    print(f"SUM new_q11_23 = {total_new} (expected 301163589992770469715799)")
    print(f"SUM old_q11_23 = {total_old} (saving = {total_old - total_new})")

    # 2. Verify q=11 DFT resolution exact integer comparisons
    wrong_kernel = 524732007109249192254774
    dft_upper = 522427536734014740743671
    correct_union_wheel = 522334242700003276792815
    c1c2_generic_lo = 522151670921531732104013
    print(f"q11 wrong - dft_upper        = {wrong_kernel - dft_upper} (>0, apparent violation)")
    print(f"q11 dft_upper - correct_wheel = {dft_upper - correct_union_wheel} (>0, NO violation)")
    print(f"q11 dft_upper - c1c2_gen_lo   = {dft_upper - c1c2_generic_lo} (>0, NO violation)")
    print(f"q11 correct_wheel - c1c2_lo   = {correct_union_wheel - c1c2_generic_lo} (>0, consistent)")

    # 3. Verify q=13 counterexample (e=65,91; p=131,183)
    q = 13
    e1, e2 = 65, 91
    p1, p2 = 2 * e1 + 1, 2 * e2 + 1
    assert p1 == 131 and p2 == 183
    assert gcd(p1, 385) == 1 and gcd(p2, 385) == 1
    print(f"q=13 counterexample: p1={p1} prime={is_prime(p1)}, p2={p2} prime={is_prime(p2)} (3*61)")
    # Branch count i=2 for both (a=0, b=0), base kernel f(0,0)=1 (since rho(0,0)=1? Check exact: 4/20111)
    # K = 4 * D / (e1 * e2) * ... wait: e1=5*13, e2=7*13, lcm(e1,e2)=5*7*13=455, and extra 13 gives 455*13?
    # Note: 5 * 7 * 13 * 13? No, 20111 = 17 * 1183 = 17 * 7 * 13 * 13!
    # Yes! q=13 enters with 1/q^2 in joint factor (not lcm), so 1/(5*7*13^2) = 1/5915.
    # Multiply by 4 branches (2x2) * D = 4 * (20/17) / (5*7*13*13) = 80 / (17 * 5915) = 80/100555? Wait:
    # 5 * 7 * 13 * 13 = 5915; 80 / 5 = 16; 16 / (17*7*13*13) = 16/20111? No, 4/20111!
    # Because 5*7*13*13 = 5915; 1/(5*7*13*13) * D = 20/(17*5915) = 4/(17*1183) = 4/20111!
    # So the 4 numerator cancels with the 1 from 5? Let's check exact arithmetic:
    K = D / Fraction(5 * 7 * 13 * 13, 1)
    Kp = (D * D) / Fraction(5 * 7 * 13 * 13, 1)
    assert K == Fraction(4, 20111), f"K={K}"
    assert Kp == Fraction(80, 341887), f"Kp={Kp}"
    assert Kp / K == D
    assert Kp - K == Fraction(12, 341887)
    print(f"q=13 exact: K={K}, K'={Kp}, K'/K={Kp/K}, excess={Kp-K}")

    # 4. Verify q=5, q=7 joint block from W28A01
    with zipfile.ZipFile(BASE / "inputs/Erdos203_Wave28_Master_Results.zip") as zf:
        w28a01 = json.loads(zf.read("w28a01_modelb_w27_e2e_replay_results.json"))
    q57 = w28a01["w23c02_q57_exact_check"]
    q57_frac = Fraction(q57["exact_fraction"])
    q57_ceil = ceil_S(q57_frac)
    assert q57_ceil == 492946469420970724022189
    print(f"q=5,7 joint exact ceil_S = {q57_ceil} (matches w28a01 recorded_ceil_S)")

    # 5. Check partial prefix candidate exact integer sum
    heavy_fb = json.loads((BASE / "dp1/fallback.json").read_text())
    heavy0 = sum(x["chosen_safe"] for x in heavy_fb["rows"] if 29 <= x["q"] <= 97)
    heavy_save = sum(
        json.loads(s)["charge_saving_S"]
        for s in (BASE / "tail/omitted_correction.log").read_text().splitlines()
        if s.startswith("{")
    )
    sieve_save = json.loads((BASE / "tail/tail_sieve.log").read_text())["charge_save_S"]
    prefix = q57_ceil + total_new + heavy0 - heavy_save - sieve_save
    assert prefix == 1002803861176583532440473
    print(f"Partial prefix candidate = {prefix}/S (excess above 1 = {prefix - S}/S)")


if __name__ == "__main__":
    main()
