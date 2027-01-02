import json
from fractions import Fraction


def main():
    p = 11
    inv = {x: pow(x, p - 2, p) for x in range(1, p)}
    hits_a1 = 0
    nontrivial = []
    for x1 in range(1, p):
        for x2 in range(1, p):
            for y1 in range(1, p):
                for y2 in range(1, p):
                    if (inv[x1] + inv[x2] - inv[y1] - inv[y2]) % p == 0:
                        hits_a1 += 1
                        if tuple(sorted((x1, x2))) != tuple(sorted((y1, y2))):
                            nontrivial.append((x1, x2, y1, y2))

    indiv = {}
    joint = {}
    cur_joint = list(nontrivial)
    for r in range(2, 6):
        indiv_r = [
            t for t in nontrivial
            if (pow(inv[t[0]], r, p) + pow(inv[t[1]], r, p) - pow(inv[t[2]], r, p) - pow(inv[t[3]], r, p)) % p == 0
        ]
        cur_joint = [
            t for t in cur_joint
            if (pow(inv[t[0]], r, p) + pow(inv[t[1]], r, p) - pow(inv[t[2]], r, p) - pow(inv[t[3]], r, p)) % p == 0
        ]
        indiv[str(r)] = len(indiv_r)
        joint[str(r)] = len(cur_joint)

    # Full-support modular blind-spot countermodel: H_{10, r}
    harmonic_mod_p = {}
    harmonic_real = {}
    for r in range(1, p - 1):
        s_mod = sum(pow(inv[j], r, p) for j in range(1, p)) % p
        s_rat = sum(Fraction(1, j ** r) for j in range(1, p))
        harmonic_mod_p[str(r)] = s_mod
        if r <= 5:
            harmonic_real[str(r)] = round(float(s_rat), 6)
        if s_mod != 0:
            raise RuntimeError(f"Expected H_10,{r} == 0 mod 11")

    if hits_a1 != 910 or len(nontrivial) != 720 or joint["2"] != 0:
        raise RuntimeError("Unexpected p=11 reciprocal bridge counts")

    print(json.dumps({
        "p": p,
        "a1_hits_out_of_10000": hits_a1,
        "nontrivial_a1": len(nontrivial),
        "higher_order_individual_zeros": indiv,
        "higher_order_joint_zeros": joint,
        "full_support_H10_r_mod_11": harmonic_mod_p,
        "full_support_H10_r_real_r1_to_5": harmonic_real,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
