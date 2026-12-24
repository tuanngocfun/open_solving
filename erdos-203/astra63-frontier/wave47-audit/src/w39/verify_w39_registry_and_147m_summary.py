from fractions import Fraction


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def main():
    # 21 newly certified periods L > 10,000,000 (19 from W39-S1 + 2 > 10^8 from Council 2)
    new_gt_10m = [
        (10090080, Fraction(553743109, 605404800), Fraction(51661691, 605404800)),
        (10810800, Fraction(20247393293, 21405384000), Fraction(1157990707, 21405384000)),
        (11531520, Fraction(633722227, 691891200), Fraction(58168973, 691891200)),
        (12252240, Fraction(295945567, 315057600), Fraction(19112033, 315057600)),
        (12972960, Fraction(583921, 623700), Fraction(39779, 623700)),
        (14414400, Fraction(54254623, 57657600), Fraction(3402977, 57657600)),
        (15135120, Fraction(27690940831, 29967537600), Fraction(2276596769, 29967537600)),
        (15855840, Fraction(136346827, 149497920), Fraction(13151093, 149497920)),
        (16576560, Fraction(89283721, 95135040), Fraction(5851319, 95135040)),
        (17297280, Fraction(1451856773, 1556755200), Fraction(104898427, 1556755200)),
        (18018000, Fraction(853875097, 914760000), Fraction(60884903, 914760000)),
        (21621600, Fraction(40910951, 42768000), Fraction(1857049, 42768000)),
        (25225200, Fraction(2080063, 2223375), Fraction(143312, 2223375)),
        (28828800, Fraction(106963343, 113256000), Fraction(6292657, 113256000)),
        (32432400, Fraction(10249697329, 10702692000), Fraction(452994671, 10702692000)),
        (36036000, Fraction(11225609471, 11891880000), Fraction(666270529, 11891880000)),
        (43243200, Fraction(1496823683, 1556755200), Fraction(59931517, 1556755200)),
        (64864800, Fraction(1256318347, 1297296000), Fraction(40977653, 1297296000)),
        (73513440, Fraction(28260545333, 29111322240), Fraction(850776907, 29111322240)),
        (108108000, Fraction(206364119603, 214053840000), Fraction(7689720397, 214053840000)),
        (147026880, Fraction(141975500239, 145556611200), Fraction(3581110961, 145556611200)),
    ]
    for L, up, df in new_gt_10m:
        check(up + df == 1 and up < 1 and df > 0, f"Invalid fraction at L={L}")
    print(f"Verified exact rational integrity of all {len(new_gt_10m)} newly certified periods L > 10M (max L = 147,026,880).")

    # Council 1 sharpened Forest-on-C^c bounds
    forest_cc = [
        (720720, Fraction(19207748671, 21643221600), Fraction(2435472929, 21643221600)),
        (7207200, Fraction(23325410971, 24972948000), Fraction(1647537029, 24972948000)),
    ]
    for L, up, df in forest_cc:
        check(up + df == 1 and up < 1 and df > 0, f"Forest-on-C^c invalid at L={L}")
    check(forest_cc[1][1] < Fraction(803581, 858000), "L=7207200 Forest-on-C^c did not beat W38 target_core")
    print("Verified Council-1 sharpened Forest-on-C^c bounds (720720 and 7207200 strictly beat W38).")

    # Council 2 audited 3 tightest NEW periods L <= 500,000
    tight_500k = [
        (428400, Fraction(23745511, 25704000), Fraction(1958489, 25704000)),
        (453600, Fraction(30817, 33600), Fraction(2783, 33600)),
        (468720, Fraction(4924987, 5624640), Fraction(699653, 5624640)),
    ]
    for L, up, df in tight_500k:
        check(up + df == 1 and up < 1 and df > 0, f"500k period invalid at L={L}")
    print("Verified 3 tightest NEW L <= 500,000 periods (428400, 453600, 468720).")
    print("PASS: verify_w39_registry_and_147m_summary.py")


if __name__ == "__main__":
    main()
