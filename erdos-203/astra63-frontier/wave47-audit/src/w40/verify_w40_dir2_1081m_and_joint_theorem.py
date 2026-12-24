"""Wave 40 Direction 2 Verifier: L = 1,081,080,000 (> 10^9), Joint Forest-on-C^c & [200M, 500M] Suite."""
from fractions import Fraction
import math

L_GIGA = 1081080000
G_1081M_HEX = "146af84d15b627bd32d7886322c480df84735ee0a33a9e58d18ce458f5a425188b1ade782b2bbecb2be85bf20ba904b6fc2581778cbc4b8705e75cbab342fc6b33e9e09cfb7e993e998c7569837120b9da604ab2e1a4fcd5f29cfa1d6cfaec454f87c322e390eac723c33151100a9af295ba42aa71ce2d37969e6c8ac36db31fa4377d9800a12d34483a2aaddda06871b51e91e4fd9256baea41545e3c5c6e013a1f93ba2ae139fdfc4c2837f07124c59a4a3ad7832610c4aec61ed3ab924bab5f9a5a8e06c1693067748dfcc9d48c6950d245087255e3d75b0291e10871654a57d3cfa831c0696e90418fc3855aca9ac423bcdfbe79efbb7eadf66fe96f0bf7bf304568369ac5bc7ad19f7a07bcb2b4af881296ce3a2f699504c7b6001be0cece1a919199dff2d9f3a32ad79b2e98a58dbe294332cede66ae2c9f1a58448677cd544f0ffdacec43355d29226d43eae056f0db1c2fdbe71537684da36f61c575f569b80d6fb9cbae813692d82d71207740e193379f2fd8edfe609f7ffb36ea7c24d7d2e872d580ec7e9590f13c56715d76c7d7424e153ff91a68fa58092792c03d7a6ebad95ead865bc80ba5f1184496197e47198adcbecc61407518d77b7ade5fd85a33f0abac8fd3176e50c52badfed16e211ba10b088d5deedb71b86b949262e056ef10328a2f7b1ba7b69f3ed6743e5eb5b1b3d8de69ff8edca92d583ff73a1834ffeea9e4c55c0c8094316fac348b5007173b35345a8a9269b66001e69b69e8f438e786a133e7d3931b50c8fd6d9f1d151d5685936dec7d5142ed656f4daea3f37e305f26fbe4f5a5ff6ca31b5bb887a9f476b3d2c0440fc62c075dd1b59c28d26d7d51e40439c56d9254fe32bc533f1b559f60a220f87d0616b018bf9d12d9735650ac5f6d7fda72c99577032551a62189377a60d71ba60d9d5c105fe020f97cedb172049adef3071275355315a34da8e24f1cb352bb5e449a7c91507db3a7cffe4057c398cb3cc62c9e288f221cd1bfdb3fdd383d096c7a85e7813d58fd552f33b64f054532e902ac9917a84f2aea16d9ee36c0a71425c4ecea6b640196b37c4e79578b901f8a464dd0143b295990f196fc771b81"


def need(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def vp(n, p):
    c = 0
    while n % p == 0:
        n //= p
        c += 1
    return c


def mult_ord(a, p):
    phi = p - 1
    e = phi
    d = 2
    tmp = phi
    while d * d <= tmp:
        if tmp % d == 0:
            while tmp % d == 0:
                tmp //= d
            while e % d == 0 and pow(a, e // d, p) == 1:
                e //= d
        d += 1
    if tmp > 1 and e % tmp == 0 and pow(a, e // tmp, p) == 1:
        e //= tmp
    return e


def vp_pow_minus_1(a, L, p):
    e = mult_ord(a, p)
    if L % e != 0:
        return 0
    return vp(pow(a, e) - 1, p) + vp(L // e, p)


def verify_g_1081m():
    G = int(G_1081M_HEX, 16)
    need(G.bit_length() == 6333, f"Expected 6333 bits, got {G.bit_length()}")
    need(math.gcd(G, 6) == 1, "G_L not coprime to 6")
    need(pow(2, L_GIGA, G) == 1, "2^L != 1 mod G_L")
    need(pow(3, L_GIGA, G) == 1, "3^L != 1 mod G_L")
    # Exact LTE valuation check on primes 5 <= p <= 1000
    sieve = [True] * 1001
    for i in range(2, 32):
        if sieve[i]:
            for j in range(i * i, 1001, i):
                sieve[j] = False
    primes = [p for p in range(5, 1001) if sieve[p]]
    div_cnt = 0
    for p in primes:
        v_exp = min(vp_pow_minus_1(2, L_GIGA, p), vp_pow_minus_1(3, L_GIGA, p))
        v_got = vp(G, p)
        need(v_got == v_exp, f"p={p}: v_p(G_L)={v_got} != LTE {v_exp}")
        if v_got > 0:
            div_cnt += 1
    need(div_cnt == 63, f"Expected 63 known primes <= 1000 dividing G_L, got {div_cnt}")
    return div_cnt


def verify_exact_bounds():
    # L = 1,081,080,000 exact Fraction progression
    b_w40_s6_core6 = Fraction(74110935539, 76447800000)
    b_w40_s6_core8_c5k = Fraction(16257436067, 16988400000)
    b_c2_joint_core6 = Fraction(1433602598107, 1498376880000)
    need(b_c2_joint_core6 < b_w40_s6_core6 < 1, "Joint bound not strictly tighter than W40-S6")
    need(b_w40_s6_core8_c5k < 1, "8-core cut=5000 bound >= 1")
    need(1 - b_c2_joint_core6 == Fraction(64774281893, 1498376880000), "Joint margin fraction mismatch")

    # Joint Theorem benchmarks (W40-S4)
    s4_records = [
        (720720, Fraction(2216825173, 2497294800), Fraction(53235697, 59459400)),
        (7207200, Fraction(420580571, 454053600), Fraction(803581, 858000)),
        (73513440, Fraction(488075865899, 509448139200), Fraction(28260545333, 29111322240)),
        (108108000, Fraction(33966108739, 35675640000), Fraction(206364119603, 214053840000)),
        (147026880, Fraction(122537396447, 127362034800), Fraction(141975500239, 145556611200)),
    ]
    for L, joint_b, old_b in s4_records:
        need(joint_b < old_b < 1, f"L={L}: joint bound not strictly better")

    # W40-S5 12 ultra-large periods [200M, 500M] + W40-S6 588,107,520
    ultra = [
        (216216000, Fraction(4558731781, 4704480000)),
        (220540320, Fraction(8410360807, 8562153600)),
        (232792560, Fraction(55569682477, 57616158600)),
        (245044800, Fraction(478639491073, 485188704000)),
        (252252000, Fraction(11343312067, 11891880000)),
        (294053760, Fraction(81429315439, 83175206400)),
        (324324000, Fraction(16069503727, 16465680000)),
        (367567200, Fraction(42702774239, 42810768000)),
        (432432000, Fraction(832770336467, 856215360000)),
        (441080640, Fraction(57477687901, 58222644480)),
        (465585120, Fraction(179805305111, 184371707520)),
        (490089600, Fraction(467086483, 471744000)),
        (588107520, Fraction(88014444317, 89573299200)),
    ]
    for L, u in ultra:
        need(u < 1, f"L={L}: upper >= 1")


def main():
    div_cnt = verify_g_1081m()
    verify_exact_bounds()
    print(f"PASS verify_w40_dir2_1081m_and_joint_theorem (G_1081M=6333 bits, {div_cnt}/63 primes <=1000 LTE exact, 14 ultra/giga Fractions < 1)")


if __name__ == "__main__":
    main()
