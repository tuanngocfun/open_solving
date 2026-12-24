#!/usr/bin/env python3
"""Save exact Wave 44 Phase-1 W44-S6 status and remaining factor schedule for
L = 8,821,612,800 = 3 * 2,940,537,600 = 2^8 * 3^4 * 5^2 * 7 * 11 * 13 * 17 (d(L) = 2,160).
Exact integers, safe under python3 -B -O, zero bare asserts.
"""
import json
import math
from pathlib import Path

BASE = Path("/working_dir/c_1203f525a203074f")
L = 8_821_612_800
L0 = 2_940_537_600
M_OTHER = 35
K = L // (256 * 81 * M_OTHER)  # 12,155


def phi(n):
    r = n
    p = 2
    while p * p <= n:
        if n % p == 0:
            while n % p == 0:
                n //= p
            r -= r // p
        p += 1
    if n > 1:
        r -= r // n
    return r


def d_count(n):
    c = 1
    p = 2
    while p * p <= n:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            c *= (e + 1)
        p += 1
    if n > 1:
        c *= 2
    return c


def load_done(path):
    done = {}
    cpu = 0.0
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        left, _, comm = line.partition("#")
        parts = left.split()
        mode, a, b, m = int(parts[2]), int(parts[3]), int(parts[4]), int(parts[5])
        done[(mode, a, b, m)] = int(parts[6], 16)
        for tok in comm.split():
            if tok.startswith("t_tot="):
                cpu += float(tok.split("=")[1])
    return done, cpu


def main():
    done_f23, cpu_f23 = load_done(BASE / "f23_8821_le21m.txt")
    done_f1, cpu_f1 = load_done(BASE / "f1_8821_le10m.txt")
    done_all = {}
    done_all.update(done_f23)
    done_all.update(done_f1)

    p1 = math.prod(done_f1.values())
    p2 = math.prod(done_f23.values())
    G0 = int(Path("/working_dir/c_2e4e004295f7472d/g_2940m.txt").read_text().split()[1], 16)
    G0_s = G0
    for p in (2, 3, 5, 7):
        while G0_s % p == 0:
            G0_s //= p

    rem_f1 = []
    rem_f23 = []
    for a in range(9):
        for b in range(5):
            for m in (1, 5, 7, 35):
                mode = 2 if b == 4 else 1
                key = (mode, a, b, m)
                if key not in done_all:
                    ab = K * phi((2**a) * (3**b) * m)
                    entry = {"a": a, "b": b, "m": m, "abits": ab}
                    if mode == 2:
                        rem_f23.append(entry)
                    else:
                        rem_f1.append(entry)

    rem_f1.sort(key=lambda x: x["abits"])
    rem_f23.sort(key=lambda x: x["abits"])

    status = {
        "L": L,
        "L0": L0,
        "d_L": d_count(L),
        "M_other": M_OTHER,
        "k": K,
        "G0_bits": G0.bit_length(),
        "completed_factors": len(done_all),
        "total_factors": 180,
        "saved_files": [
            str(BASE / "gcd_3l_81.cpp"),
            str(BASE / "f23_8821_le21m.txt"),
            str(BASE / "f1_8821_le10m.txt"),
        ],
        "partial_F1_done": len(done_f1),
        "partial_F1_bits": p1.bit_length(),
        "partial_F1_cpu_s": round(cpu_f1, 2),
        "partial_F23_done": len(done_f23),
        "partial_F23_bits": p2.bit_length(),
        "partial_F23_cpu_s": round(cpu_f23, 2),
        "partial_lower_bound_G_bits": (G0_s * p1 * p2).bit_length(),
        "coprime_checks": {
            "gcd_p1_p2": math.gcd(p1, p2),
            "gcd_G0s_p1": math.gcd(G0_s, p1),
            "gcd_G0s_p2": math.gcd(G0_s, p2),
            "pow2_L_p1p2": pow(2, L, p1 * p2),
            "pow3_L_p1p2": pow(3, L, p1 * p2),
        },
        "remaining_f1_count": len(rem_f1),
        "remaining_f1_max_abits": rem_f1[-1]["abits"] if rem_f1 else 0,
        "remaining_f1_sum_abits": sum(x["abits"] for x in rem_f1),
        "remaining_f23_count": len(rem_f23),
        "remaining_f23_max_abits": rem_f23[-1]["abits"] if rem_f23 else 0,
        "remaining_f23_sum_abits": sum(x["abits"] for x in rem_f23),
        "remaining_f1": rem_f1,
        "remaining_f23": rem_f23,
        "complete_g_8821m_assembled": False,
        "certifications_run": False,
        "erdos_203_status": "OPEN",
    }
    out = BASE / "status_8821m.json"
    out.write_text(json.dumps(status, indent=2))
    print(f"SAVED {out}")
    print(f"Completed: {len(done_all)}/180 | F1: {len(done_f1)}/144 ({p1.bit_length()}b) | F23: {len(done_f23)}/36 ({p2.bit_length()}b)")
    print(f"Remaining: {len(rem_f1)} F1 (sum={status['remaining_f1_sum_abits']:,}b, max={status['remaining_f1_max_abits']:,}b) | "
          f"{len(rem_f23)} F23 (sum={status['remaining_f23_sum_abits']:,}b, max={status['remaining_f23_max_abits']:,}b)")


if __name__ == "__main__":
    main()
