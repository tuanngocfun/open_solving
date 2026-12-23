#!/usr/bin/env python3
"""Compile and test kernel_hardened_u256.cpp (-Wall -Wextra -Werror, u256 bitmask r=251, omitted gpair rejection)."""
import subprocess, tempfile
from pathlib import Path

def main():
    cpp = Path(__file__).parent / "kernel_hardened_u256.cpp"
    with tempfile.TemporaryDirectory() as td:
        bin_path = Path(td) / "kernel_u256"
        res = subprocess.run(
            ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror", str(cpp), "-o", str(bin_path)],
            capture_output=True, text=True
        )
        if res.returncode != 0: raise RuntimeError(f"Compile failed: {res.stderr}")

        # Test 1: High-prime mask r=251 (> 127, impossible in u128!) with valid complete gpair table
        mask_251 = str(1 << 251)
        S = str(10**24)
        valid_input = " ".join([
            "257", "2", "1", "1", "0", "0", S,
            "1", "1", "1",
            "0", "0", "0", "1", "1", "251", "1", "1", mask_251, "1", "251", "1", "251", "1", "2", "251",
            "0", "0", "0", "1", "1", "251", "1", "2", mask_251, "1", "251", "1", "251", "1", "3", "251",
            "0", "2",
            "0", "0", "1", "1",
        ]) + "\n"
        r1 = subprocess.run([str(bin_path)], input=valid_input, capture_output=True, text=True)
        if r1.returncode != 0: raise RuntimeError(f"High-prime u256 run failed: {r1.stderr}")

        # Test 2: Omitted gpair attack (n_groups=2 requires 3 gpairs, only 2 supplied)
        bad_gp = " ".join([
            "257", "2", "2", "2", "0", "0", S,
            "1", "1", "1",
            "0", "0", "0", "0", "1", "1", "1", "1", "0", "0",
            "0", "0", "0", "0", "1", "1", "1", "2", "0", "0",
            "0", "1", "1", "1",
            "0", "0", "1", "1",
            "1", "1", "1", "1",
        ]) + "\n"
        r2 = subprocess.run([str(bin_path)], input=bad_gp, capture_output=True, text=True)
        if r2.returncode == 0: raise RuntimeError("Omitted gpair MUST be rejected")

        # Test 3: Out-of-range r=256 rejected
        bad_r = valid_input.replace(" 251 1 251 1 2 251 ", " 256 1 256 1 2 256 ")
        r3 = subprocess.run([str(bin_path)], input=bad_r, capture_output=True, text=True)
        if r3.returncode == 0: raise RuntimeError("r=256 MUST be rejected")

    print("KERNEL_HARDENED_U256_TESTS_PASS (compile -Werror + r=251 u256 + omitted-gpair + r=256 reject)")

if __name__ == "__main__":
    main()
