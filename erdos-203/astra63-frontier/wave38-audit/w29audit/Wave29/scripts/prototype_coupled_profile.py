"""Exact pure-integer/Fraction prototype for W29-S8:
Coupled small-stage profiles, base reweighting, and q=5 pencil + q=11,13 checks.
Zero float literals. python3 -B -O safe.
"""
from fractions import Fraction
from math import gcd, isqrt

DELTA = Fraction(3, 20)
D_BASE = Fraction(1, 1 - DELTA)  # 20/17
ONE_MINUS_DELTA = Fraction(17, 20)


def h_delta(a):
    if a <= DELTA:
        return Fraction(0, 1)
    return (a - DELTA) / ONE_MINUS_DELTA


def ord_mod(a, p):
    x = 1
    for t in range(1, p):
        x = (x * a) % p
        if x == 1:
            return t
    raise ValueError("no order")


def v_p(n, p):
    c = 0
    while n % p == 0:
        n //= p
        c += 1
    return c


def is_prime(n):
    return n > 1 and all(n % d != 0 for d in range(2, isqrt(n) + 1))


def fmt_frac(f, digits=12):
    """Exact decimal formatting of a Fraction without floats."""
    sign = "-" if f < 0 else ""
    num = abs(f.numerator)
    den = f.denominator
    ip = num // den
    rem = num % den
    out = []
    for _ in range(digits):
        rem *= 10
        out.append(str(rem // den))
        rem %= den
    return f"{sign}{ip}.{''.join(out)}"


def q5_line_mask(p, e):
    """Return bitmask of the 5 points in F_5^2 for the q=5 projection congruence."""
    a = pow(2, e // 5, p)
    b = pow(3, e // 5, p)
    mask = 0
    for u in range(5):
        for v in range(5):
            if (pow(a, u, p) * pow(b, v, p)) % p == 1:
                mask |= 1 << (5 * u + v)
    if mask.bit_count() != 5:
        raise ValueError(("bad line", p, mask.bit_count()))
    return mask


def base_hit_mask_grid(p, e, mod2, mod3, target=1):
    """Exact base-grid hit condition 2^x * 3^y = target (mod p) reduced to mod2 x mod3.
    For the subgroup H = <2,3> mod p of order e, the congruence 2^x 3^y == target (mod p)
    has a solution iff target in H. When target=1, it defines a lattice L in Z^2.
    For the q-free projection at (mod2, mod3) dividing (2^{v2(e)}, 3^{v3(e)}),
    a cell (x2, x3) is active iff there exist lifts with 2^x 3^y == target mod p,
    projected onto the 2/3-primary part of H!
    """
    # Exact projection onto the (2^{a}, 3^{b}) part: raise to power u = e / (2^a * 3^b)
    v2 = v_p(e, 2)
    v3 = v_p(e, 3)
    u = e // ((2 ** v2) * (3 ** v3))
    # For target=1, 2^{ux} 3^{uy} == 1 (mod p) defines the exact base condition.
    # For any base coordinate (x2 mod 2^v2, x3 mod 3^v3), it is active iff
    # pow(2, u*x2, p) * pow(3, u*x3, p) % p == pow(target, u, p).
    # For coarser grid (mod2, mod3) dividing (2^v2, 3^v3), we record the exact
    # conditional probability (fraction of lifts that activate).
    a2 = pow(2, u, p)
    a3 = pow(3, u, p)
    tu = pow(target, u, p)
    p2v = 2 ** v2
    p3v = 3 ** v3
    step2 = max(1, p2v // mod2)
    step3 = max(1, p3v // mod3)
    probs = {}
    for x2 in range(mod2):
        for x3 in range(mod3):
            hits = 0
            total = step2 * step3
            for i in range(step2):
                cx2 = (x2 + i * mod2) % p2v
                p2 = pow(a2, cx2, p)
                for j in range(step3):
                    cx3 = (x3 + j * mod3) % p3v
                    if (p2 * pow(a3, cx3, p)) % p == tu:
                        hits += 1
            probs[(x2, x3)] = Fraction(hits, total)
    return probs, v2, v3, u


def greedy_reweight(risks, d_cap=D_BASE):
    """Exact solution to:
    min_{0 <= w_x <= d_cap, (1/N) sum w_x = 1} (1/N) sum w_x * risks[x]
    and max version (adversarial reweighting).
    """
    n = len(risks)
    # Min: put d_cap on smallest risks
    order_asc = sorted(risks)
    budget = Fraction(n, 1)
    min_val = Fraction(0, 1)
    for r in order_asc:
        take = d_cap if budget >= d_cap else budget
        min_val += take * r
        budget -= take
        if budget == 0:
            break
    # Max: put d_cap on largest risks
    order_desc = sorted(risks, reverse=True)
    budget = Fraction(n, 1)
    max_val = Fraction(0, 1)
    for r in order_desc:
        take = d_cap if budget >= d_cap else budget
        max_val += take * r
        budget -= take
        if budget == 0:
            break
    return min_val / n, max_val / n


def run_q5_pencil_prototype():
    print("=== PART A: EXACT q=5 6-PRIME PENCIL (PROPOSAL.md verify_pencil.py) ===")
    rows = (41, 61, 9721, 11, 31, 241)
    # Grid: 2^3 = 8, 3^1 = 3 => 24 cells (note 9721 has v3=5, so at mod3=3 it has
    # unresolved deep factor 3^4 = 81; we handle it with exact conditional probability!)
    mod2, mod3 = 8, 3
    row_data = []
    for p in rows:
        a, b = ord_mod(2, p), ord_mod(3, p)
        e = a * b // gcd(a, b)
        mask = q5_line_mask(p, e)
        probs, v2, v3, u = base_hit_mask_grid(p, e, mod2, mod3, target=1)
        row_data.append((p, e, (p - 1) // e, v2, v3, u, mask, probs))
        nonzero = sum(1 for v in probs.values() if v > 0)
        mean_p = sum(probs.values()) / (mod2 * mod3)
        print(
            f"  p={p:4d} e={e:4d} idx={(p-1)//e} (v2={v2},v3={v3}) "
            f"active_cells={nonzero:2d}/24 mean_act={mean_p} ({fmt_frac(mean_p, 6)})"
        )

    # 1. Exact risk on the 24-cell coarse grid (2^3 x 3^1) for target=1 (all 6 aligned)
    # For the 5 rows with v3 <= 1, activation on (x2, x3) is deterministic {0,1}.
    # For p=9721 (v3=5), given (x2, x3), activation is Bernoulli with exact prob probs[(x2,x3)].
    # (It is independent of the other 5 rows' activations on the coarse grid because 9721's
    # extra 3-adic condition is in Z/3^5Z / Z/3Z, conditioned on x3 mod 3.)
    # Wait: let's compute the exact expected union h_delta(alpha) on each (x2, x3) cell!
    risks_exact = []
    risks_union_cap = []
    alphas_mean = []
    for x2 in range(mod2):
        for x3 in range(mod3):
            det_mask = 0
            p9721_prob = Fraction(0, 1)
            p9721_mask = 0
            sum_lin = Fraction(0, 1)
            for p, e, idx, v2, v3, u, mask, probs in row_data:
                pr = probs[(x2, x3)]
                sum_lin += pr * Fraction(1, 5)
                if p == 9721:
                    p9721_prob = pr
                    p9721_mask = mask
                else:
                    if pr not in (Fraction(0, 1), Fraction(1, 1)):
                        raise ValueError(("expected det", p, pr))
                    if pr == 1:
                        det_mask |= mask
            a_off = Fraction(det_mask.bit_count(), 25)
            a_on = Fraction((det_mask | p9721_mask).bit_count(), 25)
            r_cell = (1 - p9721_prob) * h_delta(a_off) + p9721_prob * h_delta(a_on)
            a_mean = (1 - p9721_prob) * a_off + p9721_prob * a_on
            risks_exact.append(r_cell)
            risks_union_cap.append(h_delta(min(Fraction(1, 1), sum_lin)))
            alphas_mean.append(a_mean)

    unif_exact = sum(risks_exact) / len(risks_exact)
    unif_union_cap = sum(risks_union_cap) / len(risks_union_cap)
    min_w, max_w = greedy_reweight(risks_exact, D_BASE)
    min_wu, max_wu = greedy_reweight(risks_union_cap, D_BASE)
    mean_alpha = sum(alphas_mean) / len(alphas_mean)
    jensen_lower = h_delta(mean_alpha)
    max_risk = max(risks_exact)

    print("\n  -- Results on Z/8Z x Z/3Z (24 cells, ALL targets=1) --")
    print(f"  Mean union alpha:                  {mean_alpha} = {fmt_frac(mean_alpha)}")
    print(f"  Jensen lower h_delta(E[alpha]):    {jensen_lower} = {fmt_frac(jensen_lower)}")
    print(f"  Pointwise max h_delta at (0,0):    {max_risk} = {fmt_frac(max_risk)}")
    print(f"  Uniform base E_unif[h_delta(a)]:   {unif_exact} = {fmt_frac(unif_exact)}")
    print(f"  Uniform union-cap E[h_d(sum p/5)]: {unif_union_cap} = {fmt_frac(unif_union_cap)}")
    print(f"  Reweight min_w (D_base=20/17):     {min_w} = {fmt_frac(min_w)}")
    print(f"  Reweight max_w (adversarial):      {max_w} = {fmt_frac(max_w)}")
    print(f"  Gain (unif_exact - min_w):         {unif_exact - min_w} = {fmt_frac(unif_exact - min_w)}")
    print(f"  Penalty (max_w - unif_exact):      {max_w - unif_exact} = {fmt_frac(max_w - unif_exact)}")
    print(f"  Check pointwise worst cell (0,0):  alpha_on=25/25, alpha_off=21/25, p9721=1/81 => r={risks_exact[0]} = {fmt_frac(risks_exact[0])}")

    # 2. Check all 24x24 / 24^2 offset-averaging: since rows have DISTINCT primes,
    # an adversarial offset tuple (t_1,...,t_6) can shift each row's base grid independently!
    # The worst-case aligned offset (t_j = 1 for all j) puts all 6 rows at (0,0) simultaneously.
    # For independent uniform offsets (typical m), E_t[h_delta] is lower.
    # Compute the exact cell-wise risk on the FULL Z/8Z x Z/243Z grid? No, 8*243 = 1944 cells!
    # Easy and exact!
    mod2_f, mod3_f = 8, 243
    det_masks_full = [0] * (mod2_f * mod3_f)
    for p, e, idx, v2, v3, u, mask, _ in row_data:
        a2, a3 = pow(2, u, p), pow(3, u, p)
        # Only need to compute on (mod 2^v2, mod 3^v3) and broadcast
        p2v, p3v = 2 ** v2, 3 ** v3
        for x2 in range(p2v):
            for x3 in range(p3v):
                if (pow(a2, x2, p) * pow(a3, x3, p)) % p == 1:
                    for cx2 in range(x2, mod2_f, p2v):
                        for cx3 in range(x3, mod3_f, p3v):
                            det_masks_full[cx2 * mod3_f + cx3] |= mask
    full_risks = [h_delta(Fraction(mk.bit_count(), 25)) for mk in det_masks_full]
    full_unif = sum(full_risks) / len(full_risks)
    full_min_w, full_max_w = greedy_reweight(full_risks, D_BASE)
    sat_count = sum(1 for mk in det_masks_full if mk.bit_count() == 25)
    print(f"\n  -- Full depth Z/8Z x Z/243Z ({len(full_risks)} cells, ALL targets=1) --")
    print(f"  Saturated 25/25 cells:             {sat_count}/{len(full_risks)}")
    print(f"  Uniform base E_unif[h_delta(a)]:   {full_unif} = {fmt_frac(full_unif)}")
    print(f"  Reweight min_w (D_base=20/17):     {full_min_w} = {fmt_frac(full_min_w)}")
    print(f"  Reweight max_w (adversarial):      {full_max_w} = {fmt_frac(full_max_w)}")
    print(f"  Exact gain (full_unif - min_w):    {full_unif - full_min_w} = {fmt_frac(full_unif - full_min_w)}")
    print(f"  Note: 100% alignment at (0,0) IS verified in full_risks[0] = {full_risks[0]}")

    # 3. Now compare: what is the MAXIMUM over ALL base-aligned offset tuples?
    # With just the 2 smallest rows (11 and 31) on Z/2Z x Z/3Z (6 cells):
    # Check what happens when an adversary shifts offsets (t_11, t_31) vs fixed w_x.
    # For fixed w_x, if EVERY row's offset is chosen freely by the adversary, the adversary
    # picks the offset tuple that puts the hit onto the highest-weighted cell x!
    # Therefore, under free offsets with NO coupling constraint, the minimax optimal w_x
    # is simply UNIFORM w_x = 1!
    print("\n  -- Structural insight: Free-offset minimax theorem --")
    p11, e11, _, _, _, _, m11, _ = [r for r in row_data if r[0] == 11][0]
    p31, e31, _, _, _, _, m31, _ = [r for r in row_data if r[0] == 31][0]
    # On Z/2Z x Z/3Z (6 cells), row 11 hits 3 cells (x2 == t2 mod 2), row 31 hits 1 cell ((x2,x3) == (s2,s3))
    # Any weight w with sum w = 6 has max_{t2, s2, s3} E_w[h_delta] achieved by putting
    # s2 = t2 (aligned) on the cell with max w_x!
    # Exact check with uniform w vs perturbed w = (20/17, 20/17, 20/17, 14/17, 14/17, 14/17):
    a_pair = Fraction((m11 | m31).bit_count(), 25)  # 9/25
    a_11 = Fraction(m11.bit_count(), 25)           # 5/25
    a_31 = Fraction(m31.bit_count(), 25)           # 5/25
    h_pair = h_delta(a_pair)
    h_11 = h_delta(a_11)
    h_31 = h_delta(a_31)
    print(f"  q5 pair (11,31): alpha_11={a_11}, alpha_31={a_31}, alpha_union={a_pair}")
    print(f"  h_delta(11)={h_11} ({fmt_frac(h_11,6)}), h_delta(31)={h_31} ({fmt_frac(h_31,6)}), h_delta(union)={h_pair} ({fmt_frac(h_pair,6)})")

    # Compute worst-case offset expected risk for uniform w vs non-uniform w
    def worst_case_11_31(w):
        best = Fraction(0, 1)
        for t2 in range(2):
            for s2 in range(2):
                for s3 in range(3):
                    val = Fraction(0, 1)
                    for x2 in range(2):
                        for x3 in range(3):
                            hit11 = (x2 == t2)
                            hit31 = (x2 == s2 and x3 == s3)
                            if hit11 and hit31:
                                r = h_pair
                            elif hit11:
                                r = h_11
                            elif hit31:
                                r = h_31
                            else:
                                r = Fraction(0, 1)
                            val += w[x2 * 3 + x3] * r
                    val /= 6
                    if val > best:
                        best = val
        return best

    w_unif = [Fraction(1, 1)] * 6
    w_skew = [Fraction(20, 17), Fraction(20, 17), Fraction(20, 17), Fraction(14, 17), Fraction(14, 17), Fraction(14, 17)]
    wc_unif = worst_case_11_31(w_unif)
    wc_skew = worst_case_11_31(w_skew)
    print(f"  Free-offset max risk (uniform w=1):   {wc_unif} = {fmt_frac(wc_unif)}")
    print(f"  Free-offset max risk (skewed w):      {wc_skew} = {fmt_frac(wc_skew)}")
    print(f"  Gain of reweighting vs free offsets:  {wc_unif - wc_skew} = {fmt_frac(wc_unif - wc_skew)} (<= 0!)")

    # What about when offsets are COUPLED (e.g. from the 8-anchor orbit sigma:
    # if an anchor removes (0,0) mod (2,3), only 5/6 cells remain, wait:
    # if the orbit S_sigma has |S_sigma| < 6, uniform on S_sigma ALREADY beats 1/6? No,
    # renormalizing to S_sigma makes surviving cells have weight 6/|S_sigma|!)
    print("\n  -- Anchor-punctured orbit effect (S_sigma subset of Z/2Z x Z/3Z) --")
    # Suppose 1 cell (0,0) is removed by anchors (so |S_sigma| = 5).
    # Renormalized uniform on S_sigma puts weight 6/5 on the 5 surviving cells and 0 on (0,0).
    # If the adversary can STILL pick offsets freely, it places (s2, s3) in S_sigma!
    # So worst-case on S_sigma (uniform 1/5 on each cell) vs uniform on Z/6Z (1/6 on each cell):
    def worst_case_on_S(w_dict):
        best = Fraction(0, 1)
        tot = sum(w_dict.values())
        for t2 in range(2):
            for s2 in range(2):
                for s3 in range(3):
                    val = Fraction(0, 1)
                    for (x2, x3), wx in w_dict.items():
                        hit11 = (x2 == t2)
                        hit31 = (x2 == s2 and x3 == s3)
                        if hit11 and hit31:
                            r = h_pair
                        elif hit11:
                            r = h_11
                        elif hit31:
                            r = h_31
                        else:
                            r = Fraction(0, 1)
                        val += wx * r
                    val /= tot
                    if val > best:
                        best = val
        return best

    s_full = {(x2, x3): Fraction(1, 1) for x2 in range(2) for x3 in range(3)}
    s_punc = {(x2, x3): Fraction(1, 1) for x2 in range(2) for x3 in range(3) if (x2, x3) != (0, 0)}
    wc_s_full = worst_case_on_S(s_full)
    wc_s_punc = worst_case_on_S(s_punc)
    print(f"  Worst-case on full 6-cell grid:       {wc_s_full} = {fmt_frac(wc_s_full)}")
    print(f"  Worst-case on 5-cell punctured grid:  {wc_s_punc} = {fmt_frac(wc_s_punc)}")
    print(f"  Diff (punctured - full):              {wc_s_punc - wc_s_full} = {fmt_frac(wc_s_punc - wc_s_full)}")
    print("  Because anchors exclude (0,0) and adversary picks target=(s2,s3) in S_sigma,")
    print("  worst-case risk under free offsets INCREASES from 1/6-weighted to 1/5-weighted!")


def run_q5_q7_joint_fibre_prototype():
    print("\n=== PART B: EXACT CORRELATED {5,7} FIBRE ACTIVATION (JOINT BLOCK) ===")
    # Consider a single genuine q=5 line L5 (density 1/5 in F_5^2) and a single genuine
    # q=7 line L7 (density 1/7 in F_7^2), vs a JOINT q=35 row (density 1/35 in F_5^2 x F_7^2).
    # In the BBMST Model B joint {5,7} block (delta = 3/20), compare:
    #   (1) Independent/product union bound on F_5^2 x F_7^2:
    #       alpha_union = 1 - (1 - 1/5)(1 - 1/7) = 11/35 = 0.314286
    #   (2) Separate sequential blocks (q=5 then q=7):
    #       h_delta(1/5) + h_delta(1/7)
    #   (3) Joint union charge h_delta(11/35)
    #   (4) Exact D=20/17 distortion on a subsequent q=11 row pair when {5,7} supports
    #       are disjoint (5-only x 7-only): true D vs erroneous D^2.
    a5 = Fraction(1, 5)
    a7 = Fraction(1, 7)
    a_prod = 1 - (1 - a5) * (1 - a7)
    a_add = a5 + a7
    print(f"  Single 5-row a5={a5} ({fmt_frac(a5,6)}), 7-row a7={a7} ({fmt_frac(a7,6)})")
    print(f"  Joint exact union a_prod=1-(4/5)(6/7): {a_prod} = {fmt_frac(a_prod)}")
    print(f"  Additive union bound a5+a7:            {a_add} = {fmt_frac(a_add)}")
    print(f"  h_delta(a5) + h_delta(a7) sequential:  {h_delta(a5)+h_delta(a7)} = {fmt_frac(h_delta(a5)+h_delta(a7))}")
    print(f"  h_delta(a_prod) joint block:           {h_delta(a_prod)} = {fmt_frac(h_delta(a_prod))}")
    print(f"  h_delta(a_add) additive bound:         {h_delta(a_add)} = {fmt_frac(h_delta(a_add))}")
    print(f"  Joint savings vs additive (same blk):  {h_delta(a_add)-h_delta(a_prod)} = {fmt_frac(h_delta(a_add)-h_delta(a_prod))}")

    # Now add a third row: a joint 35-row of density 1/35.
    # Compare product (independent coordinates) vs maximal overlap (correlated) vs disjoint:
    # For a single 5-row (x=0 in F5), single 7-row (y=0 in F7), and a joint 35-row (u=0 in F35):
    # Exact overlap probability depends on direction compatibility!
    # Minimum union: joint 35-row lies inside L5 x L7 (exact intersection = 1/35 => union = 11/35).
    # Maximum union: joint 35-row misses L5 x L7 (disjoint => union = 12/35).
    # Independent: 1 - (4/5)(6/7)(34/35) = 1 - 816/1225 = 409/1225.
    a_min = a_prod  # 11/35
    a_ind = 1 - (1 - a5) * (1 - a7) * (1 - Fraction(1, 35))
    a_max = Fraction(12, 35)
    print(f"\n  Adding 1 joint 35-row (density 1/35) to (L5, L7):")
    print(f"  h_delta(a_min=11/35):   {h_delta(a_min)} = {fmt_frac(h_delta(a_min))}")
    print(f"  h_delta(a_ind=409/1225):{h_delta(a_ind)} = {fmt_frac(h_delta(a_ind))}")
    print(f"  h_delta(a_max=12/35):   {h_delta(a_max)} = {fmt_frac(h_delta(a_max))}")
    print(f"  Spread (max - min):     {h_delta(a_max)-h_delta(a_min)} = {fmt_frac(h_delta(a_max)-h_delta(a_min))}")
    print("  Note: joint Hunter/MST upper uses the inclusion-exclusion minimum/intersection cap;")
    print("  for a 5-row and 7-row, |L5 x L7| = 1/35 is EXACT (product of F5^2 and F7^2),")
    print("  NOT zero. That 1/35 overlap saves (1/35)/(17/20) = 4/119 = 0.033613 vs additive.")

    # Exact verification of the disjoint 5-only x 7-only prior distortion in q>=11:
    # From pairlaw/PROOF.md: D=20/17 charged ONCE for the union support {5,7}.
    d_err_ratio = D_BASE  # 20/17
    print(f"\n  Disjoint 5-only x 7-only pair distortion (K' vs K): ratio = {d_err_ratio} = {fmt_frac(d_err_ratio)}")
    print(f"  True cap factor: D_57 = {D_BASE} (once for union), NOT D_57^2 = {D_BASE**2}")


def run_prefix_gap_accounting():
    print("\n=== PART C: EXACT q<=97 PREFIX GAP BUDGET ===")
    S = 10 ** 24
    joint = 492946469420970724022189
    head = 301163589992770469715799
    heavy_net = 208693801762842338702485
    total = joint + head + heavy_net
    excess = total - S
    print(f"  joint (q5,7):        {joint:>25d} = {fmt_frac(Fraction(joint, S))}")
    print(f"  head (q11..23):      {head:>25d} = {fmt_frac(Fraction(head, S))}")
    print(f"  heavy (q29..97) net: {heavy_net:>25d} = {fmt_frac(Fraction(heavy_net, S))}")
    print(f"  TOTAL q<=97:         {total:>25d} = {fmt_frac(Fraction(total, S))}")
    print(f"  EXCESS above 1.0:    {excess:>25d} = {fmt_frac(Fraction(excess, S))}")
    print(f"  Excess as % of joint:{fmt_frac(Fraction(excess * 100, joint), 6)}%")
    print(f"  Excess as % of head: {fmt_frac(Fraction(excess * 100, head), 6)}%")
    print(f"  Excess as % of heavy:{fmt_frac(Fraction(excess * 100, heavy_net), 6)}%")
    # Note the expanded_base additional saving from expand_head.log (Wait: that used the old direct h57 formula!)
    old_expand_save = 13587279019643413542757
    print(f"\n  [HOLD - old direct h57] expand_head.log claimed saving: {old_expand_save:>25d} = {fmt_frac(Fraction(old_expand_save, S))}")
    print(f"  Even if 100% of old expand_head saving survived C1/C2,")
    print(f"  it would be {fmt_frac(Fraction(old_expand_save, S))} > excess {fmt_frac(Fraction(excess, S))}!")
    # Compare with conservative 17/20 scaling of old_expand_save (NOT a proof, just order-of-magnitude bound check):
    scaled_est = (old_expand_save * 17) // 20
    print(f"  Conservative 17/20 * old_expand_save (heuristic only):  {scaled_est:>25d} = {fmt_frac(Fraction(scaled_est, S))}")
    print("  WARNING: That 17/20 figure is NOT a certified lower bound on true C1/C2 expanded_base gain")
    print("  without rebuilding expand_head.py with the exact B0/B1 row-support split!")


if __name__ == "__main__":
    run_q5_pencil_prototype()
    run_q5_q7_joint_fibre_prototype()
    run_prefix_gap_accounting()
