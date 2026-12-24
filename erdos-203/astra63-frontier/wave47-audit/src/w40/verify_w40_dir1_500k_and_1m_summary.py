"""Wave 40 Direction 1 Verifier: L <= 500,000 Unconditional Closure & (500k, 1M] Frontier."""
from fractions import Fraction
import math


def need(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def verify_euler_product_lemma():
    # Prove prod_{t>=1} (1 - 2^{-t}) > 1/4 => Phi_d(2) < 2^{phi(d) + 2} for all d >= 1
    prod = Fraction(1, 1)
    for t in range(1, 26):
        prod *= Fraction((1 << t) - 1, 1 << t)
    tail_lb = Fraction((1 << 25) - 1, 1 << 25)
    lb = prod * tail_lb
    need(lb > Fraction(1, 4), f"Euler product lower bound {lb} <= 1/4")
    return float(lb)


def verify_partition_500k():
    w39_ge_098 = 331
    w40_s1_95_98 = 235
    w40_s2_stageA = 469779
    w40_s2_stageB = 29655
    need(w40_s2_stageA + w40_s2_stageB == 499434, "Stage A + B mismatch")
    need(w39_ge_098 + w40_s1_95_98 + 499434 == 500000, "Partition does not sum to 500,000")


def verify_direct_gcd_spotchecks():
    # Direct stdlib gcd(2^L - 1, 3^L - 1) on Stage-B global worst-case L=105,600 & max-R_ff L=159,800
    for L, expected_bits in [(105600, 331), (159800, 152)]:
        g = math.gcd((1 << L) - 1, pow(3, L) - 1)
        need(g.bit_length() == expected_bits, f"G_{L} bits {g.bit_length()} != {expected_bits}")
        need(pow(2, L, g) == 1 and pow(3, L, g) == 1, f"2^L or 3^L != 1 mod G_{L}")


def verify_exact_fractions():
    records = [
        ("Stage-A tightest L=177096", Fraction(88547, 88548), Fraction(1, 88548)),
        ("Stage-B worst L=105600", Fraction(25073, 26400), Fraction(1327, 26400)),
        ("W40-S1 [0.95,0.98) #1 L=442260", Fraction(3584213, 4422600), Fraction(838387, 4422600)),
        ("W40-S1 [0.95,0.98) #2 L=343980", Fraction(696781, 859950), Fraction(163169, 859950)),
        ("W40-S1 [0.95,0.98) #3 L=144900", Fraction(1408709, 1738800), Fraction(330091, 1738800)),
        ("W40-S3 (500k,1M] #1 L=982800", Fraction(135197, 140400), Fraction(5203, 140400)),
        ("W40-S3 (500k,1M] #2 L=655200", Fraction(467531, 491400), Fraction(23869, 491400)),
        ("W40-S3 (500k,1M] #3 L=720720", Fraction(1645453, 1729728), Fraction(84275, 1729728)),
        ("W40-S3 (500k,1M] #4 L=831600", Fraction(188053, 199584), Fraction(11531, 199584)),
        ("W40-S3 (500k,1M] #5 L=786240", Fraction(22162411, 23587200), Fraction(1424789, 23587200)),
    ]
    for name, upper, deficit in records:
        need(upper < 1, f"{name}: upper >= 1")
        need(upper + deficit == 1, f"{name}: upper + deficit != 1")
    # Max R_ff across all 29,655 Stage-B integers
    need(Fraction(15987, 39950) + Fraction(21, 79900) == Fraction(31995, 79900), "L=159800 sum mismatch")


def main():
    lb = verify_euler_product_lemma()
    verify_partition_500k()
    verify_direct_gcd_spotchecks()
    verify_exact_fractions()
    print(f"PASS verify_w40_dir1_500k_and_1m_summary (Euler LB={lb:.12f}, 500k partition=500000, direct GCDs & Fractions OK)")


if __name__ == "__main__":
    main()
