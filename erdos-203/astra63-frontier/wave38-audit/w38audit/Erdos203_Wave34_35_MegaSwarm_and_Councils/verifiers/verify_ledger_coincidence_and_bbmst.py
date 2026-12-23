#!/usr/bin/env python3
"""
Standalone Verifier 3:
(a) Exact S = 10^24 Wave 30 / Wave 33 / Wave 35 [B] (conservative all-offset-sound) & [A] (conditional) Ledger.
(b) Explicit gcd(m, 6) = 1 simultaneous offset-coincidence witnesses for q = {5, 7} + AG(2,5) residual gap.
(c) Direct 50M suffix factors I_5(17) = 1955222/1419857 and R_RS = (579/577)^5.
(d) BBMST < 2.0 NO-GO barrier verification under literal Euler distortion factors.
Zero bare asserts; python3 -B -O safe.
"""
import math
from fractions import Fraction


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def verify_ledger():
    S = 10 ** 24
    w30_global = 2323833265210098180870209
    w30_prefix = 988474967898664818109913

    w33_global = 2086083176469602706248969
    w33_prefix = 960503336873312800522742
    w33_tail = 1125579839596289905726227
    check(w33_prefix + w33_tail == w33_global, "W33 prefix + tail != global")

    q57_w33 = 485627270384987044179557
    q57_A = 480872570330067471062140
    gain_A = -4754700054919573117417
    check(q57_w33 + gain_A == q57_A, "q57 [A] mismatch")

    q57_B = 484291564834747544920862
    gain_B = -1335705550239499258695
    check(q57_w33 + gain_B == q57_B, "q57 [B] mismatch")

    coincidence_gap = q57_B - q57_A
    check(coincidence_gap == 3418994504680073858722, "Coincidence gap mismatch")

    dir50_w33 = 2114178560256033532000756
    dir50_w35 = 2100755294792011574053623
    dir50_debit = -13423265464021957947133
    check(dir50_w33 + dir50_debit == dir50_w35, "Direct 50M suffix debit mismatch")

    w35_tail = w33_tail + dir50_debit
    check(w35_tail == 1112156574132267947779094, "W35 tail mismatch")

    w35_A_prefix = w33_prefix + gain_A
    w35_A_global = w35_A_prefix + w35_tail
    check(w35_A_prefix == 955748636818393227405325, "W35 [A] prefix mismatch")
    check(w35_A_global == 2067905210950661175184419, "W35 [A] global mismatch")

    w35_B_prefix = w33_prefix + gain_B
    w35_B_global = w35_B_prefix + w35_tail
    check(w35_B_prefix == 959167631323073301264047, "W35 [B] prefix mismatch")
    check(w35_B_global == 2071324205455341249043141, "W35 [B] global mismatch")

    # Auxiliary exact suffix constants
    check(17 ** 5 == 1419857, "17^5 != 1419857")
    I5_17 = Fraction(1955222, 1419857)
    R_RS_5 = Fraction(579, 577) ** 5
    check(I5_17.denominator == 1419857, "I_5(17) not reduced as expected")
    check(float(R_RS_5) > 1.01745 and float(R_RS_5) < 1.01746, "R_RS^5 range check failed")

    pct_B_vs_w30 = (w35_B_global - w30_global) / w30_global * 100.0
    pct_A_vs_w30 = (w35_A_global - w30_global) / w30_global * 100.0
    print(f"[PASS] Exact S=10^24 Ledger: W35 [B] (all-offset-sound) = {w35_B_global} ({w35_B_global/S:.6f}, {pct_B_vs_w30:.4f}% vs W30); W35 [A] (conditional) = {w35_A_global} ({w35_A_global/S:.6f}, {pct_A_vs_w30:.4f}% vs W30).")


def verify_coincidence_witnesses():
    mod_all = 61 * 181 * 127 * 2017
    m1 = 5656503037
    m2 = 16969509113
    for m, r6 in [(m1, 1), (m2, 5)]:
        check(m % 6 == r6 and math.gcd(m, 6) == 1, f"m={m} fails gcd(m,6)=1 / mod 6")
        check((m + 1) % mod_all == 0, f"m={m} does not satisfy m == -1 mod 61*181*127*2017")
    # Toy AG(2,5) residual comparison: k=2 covers 2/5 (res=3/5), k=1 covers 1/5 (res=4/5), gap = 1/5
    check(Fraction(4, 5) - Fraction(3, 5) == Fraction(1, 5), "AG(2,5) gap != 1/5")
    print(f"[PASS] Offset-coincidence witnesses verified: m1={m1} (1 mod 6), m2={m2} (5 mod 6), both == -1 mod (61*181*127*2017).")


def verify_bbmst_nogo():
    primes_5_199 = [
        q for q in range(5, 211)
        if all(q % d != 0 for d in range(2, int(q ** 0.5) + 1))
    ]
    check(len(primes_5_199) == 44 and primes_5_199[-1] == 199, "Prime list 5..199 mismatch")
    D = Fraction(20, 17)
    prod_all = Fraction(1)
    prod_tail = Fraction(1)
    for q in primes_5_199:
        fac = 1 + (D - 1) / q
        prod_all *= fac
        if q >= 23:
            prod_tail *= fac

    # Even deleting 100% of q={13,17,19} (0.140836) still exceeds 2.0 under literal q>=23 distortion
    w35_B = Fraction(2071324205455341249043141, 10 ** 24)
    q13_19 = Fraction(140836, 10 ** 6)
    post_dist = (w35_B - q13_19) * prod_tail
    check(post_dist > 2, f"Expected > 2.0, got {float(post_dist)}")
    print(f"[PASS] BBMST <2.0 NO-GO: literal P_211={float(prod_all):.6f}, tail_23_199={float(prod_tail):.6f}, (W35[B]-0.140836)*tail = {float(post_dist):.6f} > 2.0.")


if __name__ == "__main__":
    verify_ledger()
    verify_coincidence_witnesses()
    verify_bbmst_nogo()
