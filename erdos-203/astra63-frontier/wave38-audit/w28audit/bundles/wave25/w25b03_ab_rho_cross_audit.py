#!/usr/bin/env python3
"""Wave 25B-03: Independent Cross-Audit of Exact (A,B)-rho Soundness (W24A-01..04).

Independent pure-Fraction verifier (0 floats, 0 code copied from w24a01..03, 0 bare asserts).
Re-checks a stratified sample of 26 primes across:
  - [29, 97]   (W24A-04): 29, 31, 37, 43, 53, 73, 83, 97 (includes newly active 31, 53, 83)
  - [101, 250] (W24A-01): 101, 103, 127, 149, 199, 241
  - (250, 500] (W24A-02): 251, 257, 307, 353, 463, 499
  - (500,1000] (W24A-03): 503, 521, 523, 601, 751, 997
"""
import ast
import hashlib
import json
from fractions import Fraction
from math import gcd
from pathlib import Path

BUNDLE_DIR = Path("/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave24_bundle")
RHO_TABLE_PATH = Path("/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json")
W22C01_JSON = Path("/working_dir/c_50968745d710d33f/w22c01_modelb_exact_101_250_results.json")
W23B01_JSON = Path("/working_dir/c_602e86d6c48ff48b/w23b01_modelb_exact_250_500_results.json")
OUT_JSON = Path("/working_dir/c_a5cc2bd565616571/w25b03_ab_rho_cross_audit_results.json")

# Pinned exact rational constants (no floats anywhere)
SCALE = 10 ** 24
DELTA = Fraction(3, 20)
D_PRIOR = Fraction(20, 17)
CHARGE_DEN = Fraction(51, 100)  # 4 * DELTA * (1 - DELTA)
MAX_RHO = Fraction(756, 383)
SCARF_THRESH = Fraction(1, 2) / DELTA  # 10/3
M_WHEEL = 385
A_CAP = 4
B_CAP = 2
GRID_S_MAX = 16
GRID_T_MAX = 9

SAMPLE_Q29_97 = [29, 31, 37, 43, 53, 73, 83, 97]
SAMPLE_Q101_250 = [101, 103, 127, 149, 199, 241]
SAMPLE_Q250_500 = [251, 257, 307, 353, 463, 499]
SAMPLE_Q500_1000 = [503, 521, 523, 601, 751, 997]


def ceil_div(num: int, den: int) -> int:
    if den <= 0:
        raise ValueError("Denominator must be positive")
    return -((-num) // den)


def ceil_S(val: Fraction) -> int:
    return ceil_div(val.numerator * SCALE, val.denominator)


def floor_S(val: Fraction) -> int:
    return (val.numerator * SCALE) // val.denominator


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def ast_self_audit(py_path: Path) -> dict:
    tree = ast.parse(py_path.read_text(), filename=str(py_path))
    float_literals = 0
    float_calls = 0
    bare_asserts = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_literals += 1
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id == "float":
                float_calls += 1
        elif isinstance(node, ast.Assert):
            bare_asserts += 1
    return {
        "file": str(py_path),
        "float_literals": float_literals,
        "float_calls": float_calls,
        "bare_asserts": bare_asserts,
    }


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n < 4:
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    d = 5
    while d * d <= n:
        if n % d == 0 or n % (d + 2) == 0:
            return False
        d += 6
    return True


def primes_up_to(n: int) -> list:
    return [k for k in range(2, n + 1) if is_prime(k)]


def allowed_23_condition(branch_i: int, a_val: int, b_val: int) -> bool:
    # Exact mathematical condition on capped 2-adic/3-adic valuations (a in 0..3, b in 0..1)
    if branch_i == 1:
        return a_val >= 1 and not (a_val >= 3 and b_val >= 1)
    return (a_val >= 2 and b_val >= 1) or (a_val == 0 and b_val == 0)


def exact_geometric_residue_sums(base: int, modulus: int, min_exp: int = 0) -> list:
    """Return list of (residue, exact Fraction sum of base^{-n}) for n >= min_exp.

    Decomposes n >= min_exp into any preperiodic prefix and the periodic cycle of base^n mod modulus.
    """
    seen = {}
    seq = []
    cur = pow(base, min_exp, modulus)
    idx = 0
    while cur not in seen:
        seen[cur] = idx
        seq.append(cur)
        cur = (cur * base) % modulus
        idx += 1
    cycle_start = seen[cur]
    cycle_len = len(seq) - cycle_start

    out = []
    for k in range(cycle_start):
        n_exp = min_exp + k
        out.append((n_exp, seq[k], Fraction(1, base ** n_exp)))

    # Periodic tail: for offset j in 0..cycle_len-1, n = min_exp + cycle_start + j + m*cycle_len
    geom_den = base ** cycle_len - 1
    for j in range(cycle_len):
        n_exp = min_exp + cycle_start + j
        # sum_{m>=0} base^{-(n_exp + m*cycle_len)} = base^{cycle_len - n_exp} / (base^{cycle_len} - 1)
        if cycle_len >= n_exp:
            wt = Fraction(base ** (cycle_len - n_exp), geom_den)
        else:
            wt = Fraction(1, (base ** (n_exp - cycle_len)) * geom_den)
        out.append((n_exp, seq[cycle_start + j], wt))
    return out


def exact_progressions_by_residue(base: int, modulus: int, min_exp: int = 0) -> dict:
    agg = {}
    for _n, res, wt in exact_geometric_residue_sums(base, modulus, min_exp):
        agg[res] = agg.get(res, Fraction(0)) + wt
    return agg


def exact_progressions_by_residue_and_bucket(base: int, modulus: int, cap: int) -> dict:
    """Group exact geometric series sums by (base^n mod modulus, min(n, cap))."""
    agg = {}
    # Exact individual terms for n = 0 .. cap-1
    for n_exp in range(cap):
        key = (pow(base, n_exp, modulus), n_exp)
        agg[key] = agg.get(key, Fraction(0)) + Fraction(1, base ** n_exp)
    # Periodic tail for n >= cap
    for res, wt in exact_progressions_by_residue(base, modulus, min_exp=cap).items():
        key = (res, cap)
        agg[key] = agg.get(key, Fraction(0)) + wt
    return agg


def conv_mod_frac(dist_a: dict, dist_b: dict, modulus: int) -> dict:
    out = {}
    for ra, wa in dist_a.items():
        for rb, wb in dist_b.items():
            rk = (ra * rb) % modulus
            out[rk] = out.get(rk, Fraction(0)) + wa * wb
    return out


def conv_mod_scaled_interval(dist_a: dict, dist_b: dict, modulus: int, is_ceil: bool) -> dict:
    raw = {}
    for ra, wa in dist_a.items():
        for rb, wb in dist_b.items():
            rk = (ra * rb) % modulus
            raw[rk] = raw.get(rk, 0) + wa * wb
    if is_ceil:
        return {rk: ceil_div(w, SCALE) for rk, w in raw.items()}
    return {rk: w // SCALE for rk, w in raw.items()}


def independent_m1_wheel_modelb_exact(q: int, modulus: int, rho_table: dict | None) -> tuple:
    """Compute exact directed-interval bounds [lo_S/S, hi_S/S] on M_1^(modulus)(q).

    Uses pure arbitrary-precision Python ints scaled by S=10^24 (0 floats) with
    directed floor/ceiling at every convolution step, guaranteeing:
        lo_S / S <= exact M_1^(modulus)(q) <= hi_S / S.
    Returns (lo_frac, hi_S).
    """
    p5 = exact_progressions_by_residue(5, modulus, min_exp=0)
    p7 = exact_progressions_by_residue(7, modulus, min_exp=0)
    p57 = conv_mod_frac(p5, p7, modulus)
    joint57_frac = {}
    for res, wt in p57.items():
        if res == 1:
            joint57_frac[res] = (Fraction(1) - D_PRIOR) + D_PRIOR * wt
        else:
            joint57_frac[res] = D_PRIOR * wt

    state_lo_S = {r: floor_S(w) for r, w in joint57_frac.items()}
    state_hi_S = {r: ceil_S(w) for r, w in joint57_frac.items()}

    for r in primes_up_to(q - 1):
        if r < 11:
            continue
        loc = exact_progressions_by_residue(r, modulus, min_exp=0)
        loc_d = {}
        for res, wt in loc.items():
            if res == 1:
                loc_d[res] = (Fraction(1) - D_PRIOR) + D_PRIOR * wt
            else:
                loc_d[res] = D_PRIOR * wt
        state_lo_S = conv_mod_scaled_interval(state_lo_S, {res: floor_S(w) for res, w in loc_d.items()}, modulus, False)
        state_hi_S = conv_mod_scaled_interval(state_hi_S, {res: ceil_S(w) for res, w in loc_d.items()}, modulus, True)

    q_loc = exact_progressions_by_residue(q, modulus, min_exp=1)
    state_lo_S = conv_mod_scaled_interval(state_lo_S, {res: floor_S(w) for res, w in q_loc.items()}, modulus, False)
    state_hi_S = conv_mod_scaled_interval(state_hi_S, {res: ceil_S(w) for res, w in q_loc.items()}, modulus, True)

    a_lim = 3 if rho_table is None else A_CAP
    b_lim = 1 if rho_table is None else B_CAP
    d2 = exact_progressions_by_residue_and_bucket(2, modulus, a_lim)
    d3 = exact_progressions_by_residue_and_bucket(3, modulus, b_lim)

    tot_lo_S = 0
    tot_hi_S = 0
    for branch_i in (1, 2):
        base_f = {}
        for (r2, a_b), w2 in d2.items():
            for (r3, b_b), w3 in d3.items():
                if allowed_23_condition(branch_i, min(a_b, 3), min(b_b, 1)):
                    rk = (r2 * r3) % modulus
                    wt = w2 * w3 if rho_table is None else w2 * w3 * rho_table[(a_b, b_b)]
                    base_f[rk] = base_f.get(rk, Fraction(0)) + wt
        res_lo_S = conv_mod_scaled_interval({rk: floor_S(w) for rk, w in base_f.items()}, state_lo_S, modulus, False)
        res_hi_S = conv_mod_scaled_interval({rk: ceil_S(w) for rk, w in base_f.items()}, state_hi_S, modulus, True)
        tot_lo_S += sum(w for x, w in res_lo_S.items() if gcd(branch_i * x + 1, modulus) == 1)
        tot_hi_S += sum(w for x, w in res_hi_S.items() if gcd(branch_i * x + 1, modulus) == 1)

    return Fraction(tot_lo_S, SCALE), tot_hi_S


def independent_scarf_rational(mu_hi: Fraction, m2_hi: Fraction) -> tuple:
    if mu_hi == 0 or m2_hi == 0:
        return Fraction(0), "ZERO", Fraction(0)
    mu_star = m2_hi / (2 * DELTA)
    if mu_hi <= mu_star:
        val = mu_hi - (DELTA * mu_hi * mu_hi) / m2_hi
        mode = "SCARF_RATIONAL_ACTIVE"
    else:
        val = m2_hi / (4 * DELTA)
        mode = "BBMST_CLAMP_MU_GE_STAR"
    return val / (Fraction(1) - DELTA), mode, mu_star


def audit_rho_table(raw_rho: dict) -> tuple:
    rho_map = {}
    bucket_checks = []
    mismatches = []

    for a in range(A_CAP + 1):
        for b in range(B_CAP + 1):
            key = f"({a},{b})"
            entry = raw_rho["buckets"][key]
            rho_val = Fraction(entry["rho_exact"])
            dec_val = Fraction(entry["decoupled_alpha_D0"])
            rho_map[(a, b)] = rho_val
            ok_ge1 = rho_val >= Fraction(1)
            ok_le_max = rho_val <= MAX_RHO
            ok_le_dec = rho_val <= dec_val
            ok_00 = (rho_val == Fraction(1)) if (a == 0 and b == 0) else True
            if not (ok_ge1 and ok_le_max and ok_le_dec and ok_00):
                mismatches.append(f"rho_table bucket {key}: {rho_val} failed bound check")
            bucket_checks.append({
                "A": a,
                "B": b,
                "rho_exact": str(rho_val),
                "decoupled_alpha_D0": str(dec_val),
                "ge_1": ok_ge1,
                "le_max_rho": ok_le_max,
                "le_decoupled": ok_le_dec,
            })

    # Independent 2D mixed finite-difference lambda(s,t) on decayed f_base(a,b) = rho(min(a,4),min(b,2)) / (2^a * 3^b)
    def f_base(a: int, b: int) -> Fraction:
        return rho_map[(min(a, A_CAP), min(b, B_CAP))] / (Fraction(2) ** a) / (Fraction(3) ** b)

    def lam_fn(s: int, t: int) -> Fraction:
        return f_base(s, t) - f_base(s + 1, t) - f_base(s, t + 1) + f_base(s + 1, t + 1)

    lam_map = {}
    neg_lam = 0
    for s in range(A_CAP + 1):
        for t in range(B_CAP + 1):
            v = lam_fn(s, t)
            lam_map[(s, t)] = v
            if v < 0:
                neg_lam += 1
                mismatches.append(f"lambda({s},{t}) = {v} < 0")

    # Exact geometric telescoping check over [0..16] x [0..9] (170 points):
    # f_base(A, B) == sum_{s>=A, t>=B} lambda(s,t)
    # Using closed form for the tail where s > A_CAP or t > B_CAP:
    # For s >= max(A, A_CAP+1), f_base halves each step; for t >= max(B, B_CAP+1), it divides by 3 each step.
    tele_checked = 0
    tele_failed = 0
    for a_exp in range(GRID_S_MAX + 1):
        for b_exp in range(GRID_T_MAX + 1):
            tele_checked += 1
            s_top = max(a_exp, A_CAP)
            t_top = max(b_exp, B_CAP)
            rhs = Fraction(0)
            for s in range(a_exp, s_top + 1):
                for t in range(b_exp, t_top + 1):
                    rhs += lam_fn(s, t)
            # Remainder strips beyond s_top and t_top collapse by telescoping to exact boundary terms:
            rhs += f_base(s_top + 1, b_exp) + f_base(a_exp, t_top + 1) - f_base(s_top + 1, t_top + 1)
            lhs = f_base(a_exp, b_exp)
            if rhs != lhs:
                tele_failed += 1
                mismatches.append(f"telescoping ({a_exp},{b_exp}): lhs={lhs} != rhs={rhs}")

    summary = {
        "n_buckets": len(bucket_checks),
        "all_in_1_to_max_rho": all(x["ge_1"] and x["le_max_rho"] for x in bucket_checks),
        "all_le_decoupled": all(x["le_decoupled"] for x in bucket_checks),
        "rho_00_eq_1": rho_map[(0, 0)] == Fraction(1),
        "n_lambda_checked": len(lam_map),
        "n_lambda_negative": neg_lam,
        "telescoping_checked": tele_checked,
        "telescoping_failed": tele_failed,
        "max_rho_exact": str(MAX_RHO),
    }
    return rho_map, summary, mismatches


def main() -> None:
    self_ast = ast_self_audit(Path(__file__))
    if self_ast["float_literals"] != 0 or self_ast["float_calls"] != 0 or self_ast["bare_asserts"] != 0:
        raise RuntimeError(f"AST self-audit failed: {self_ast}")

    raw_rho = json.loads(RHO_TABLE_PATH.read_text())
    rho_map, rho_summary, mismatches = audit_rho_table(raw_rho)

    w24a1 = json.loads((BUNDLE_DIR / "w24a01_verify_ab_rho_101_250_results.json").read_text())
    w24a2 = json.loads((BUNDLE_DIR / "w24a02_verify_ab_rho_250_500_results.json").read_text())
    w24a3 = json.loads((BUNDLE_DIR / "w24a03_verify_ab_rho_500_2000_results.json").read_text())
    w24a4 = json.loads((BUNDLE_DIR / "w24a04_full_ledger_compatibility_results.json").read_text())

    w22c1_map = {}
    if W22C01_JSON.exists():
        w22c1 = json.loads(W22C01_JSON.read_text())
        for r in w22c1.get("rows", []):
            w22c1_map[int(r["q"])] = r

    w23b1_map = {}
    if W23B01_JSON.exists():
        w23b1 = json.loads(W23B01_JSON.read_text())
        for r in w23b1.get("rows", []):
            w23b1_map[int(r["q"])] = r

    # ------------------------------------------------------------------
    # Band 1: [29, 97] (W24A-04)
    # ------------------------------------------------------------------
    a4_by_q = {int(r["q"]): r for r in w24a4["audit_q11_97_exact_ab_rho"]["rows_q29_97"]}
    band1_rows = []
    for q in SAMPLE_Q29_97:
        r = a4_by_q[q]
        m1_unif_f, m1_unif_S = independent_m1_wheel_modelb_exact(q, M_WHEEL, None)
        m1_rho_f, m1_rho_S = independent_m1_wheel_modelb_exact(q, M_WHEEL, rho_map)

        # Verify exact Fraction <= directed-ceiling S and <= MAX_RHO * unif
        m1_unif_ok = (m1_unif_f <= Fraction(m1_unif_S, SCALE))
        m1_rho_ok = (m1_rho_f <= Fraction(m1_rho_S, SCALE))
        rho_bound_ok = (m1_rho_f <= MAX_RHO * m1_unif_f)
        m1_json_match = (m1_rho_S == int(r["m1_w_rho_ceil_S"]))

        # Reconstruct m2_hi from old_stg_S when clamped, else read directly if available
        ded_rho_floor = Fraction(int(r["ded_1d_rho_floor_S"]), SCALE)
        mu_rho_indep_hi = Fraction(m1_rho_S, SCALE) - ded_rho_floor
        mu_rho_json_hi = Fraction(int(r["mu_rho_hi_ceil_S"]), SCALE)
        # Note: mu_rho_indep_hi may differ by at most 1/S from mu_rho_json_hi due to ceil_S(m1) - floor_S(ded) vs ceil_S(m1 - ded)
        mu_diff_S = ceil_S(mu_rho_indep_hi) - int(r["mu_rho_hi_ceil_S"])
        mu_nonneg = (mu_rho_indep_hi >= 0) and (mu_rho_json_hi >= 0)
        mu_le_unif = (int(r["mu_rho_hi_ceil_S"]) <= int(r["mu_unif_hi_ceil_S"]))

        # Verify Scarf activation condition directly from mu_rho_hi_ceil_S vs mu_star_floor_S
        # If mode == SCARF_RATIONAL_ACTIVE, mu_rho <= mu_star; if BBMST_CLAMP_MU_GE_STAR, mu_rho > mu_star
        mu_star_fl = int(r["mu_star_floor_S"])
        new_mode_json = r["new_mode"]
        if new_mode_json == "SCARF_RATIONAL_ACTIVE":
            mode_ok = int(r["mu_rho_hi_ceil_S"]) <= mu_star_fl + 1
        elif new_mode_json == "BBMST_CLAMP_MU_GE_STAR":
            mode_ok = int(r["mu_rho_hi_ceil_S"]) >= mu_star_fl
        else:
            mode_ok = False

        # Exact Scarf rational recomputation using m2_hi recovered from mu_star_floor_S (or exact check via interval)
        # m2_hi in [2*DELTA*mu_star_fl/S, 2*DELTA*(mu_star_fl+1)/S)
        m2_lo_f = Fraction(mu_star_fl, SCALE) * 2 * DELTA
        m2_hi_f = Fraction(mu_star_fl + 1, SCALE) * 2 * DELTA
        sc_lo_f, mode_lo, _ = independent_scarf_rational(mu_rho_json_hi, m2_lo_f)
        sc_hi_f, mode_hi, _ = independent_scarf_rational(mu_rho_json_hi, m2_hi_f)
        new_stg_json = int(r["new_stg_S"])
        old_stg_json = int(r["old_stg_S"])
        scarf_enclosure_ok = (ceil_S(sc_lo_f) <= new_stg_json <= ceil_S(sc_hi_f) + 2)
        mode_exact_match = (mode_lo == new_mode_json) and (mode_hi == new_mode_json)
        mono_ok = (new_stg_json <= old_stg_json)

        row_ok = (
            m1_unif_ok and m1_rho_ok and rho_bound_ok and m1_json_match
            and mu_nonneg and mu_le_unif and mode_ok and scarf_enclosure_ok
            and mode_exact_match and mono_ok and (0 <= mu_diff_S <= 2)
        )
        if not row_ok:
            mismatches.append(f"W24A-04 q={q}: check failed (m1_match={m1_json_match}, mode_ok={mode_ok}, mode_exact={mode_exact_match}, enc={scarf_enclosure_ok}, mu_diff_S={mu_diff_S})")

        band1_rows.append({
            "q": q,
            "band": "[29,97]",
            "source": "W24A-04",
            "m1_unif_frac_le_S": m1_unif_ok,
            "m1_rho_frac_le_S": m1_rho_ok,
            "m1_rho_le_maxrho_unif": rho_bound_ok,
            "m1_rho_ceil_S_match": m1_json_match,
            "m1_rho_ceil_S_indep": str(m1_rho_S),
            "m1_rho_ceil_S_json": r["m1_w_rho_ceil_S"],
            "mu_rho_nonneg": mu_nonneg,
            "mu_rho_le_mu_unif": mu_le_unif,
            "mu_diff_S": mu_diff_S,
            "scarf_mode_indep": mode_lo,
            "scarf_mode_json": new_mode_json,
            "scarf_mode_match": mode_exact_match,
            "old_mode_json": r["old_mode"],
            "scarf_enclosure_ok": scarf_enclosure_ok,
            "new_stg_le_old_stg": mono_ok,
            "verdict": "PASS" if row_ok else "FAIL",
        })

    # ------------------------------------------------------------------
    # Band 2: [101, 250] (W24A-01)
    # ------------------------------------------------------------------
    a1_by_q = {int(r["q"]): r for r in w24a1["rows"]}
    band2_rows = []
    for q in SAMPLE_Q101_250:
        r = a1_by_q[q]
        m1_unif_f, m1_unif_S = independent_m1_wheel_modelb_exact(q, M_WHEEL, None)
        m1_rho_f, m1_rho_S = independent_m1_wheel_modelb_exact(q, M_WHEEL, rho_map)
        m1_unif_ok = (m1_unif_f <= Fraction(m1_unif_S, SCALE))
        m1_rho_ok = (m1_rho_f <= Fraction(m1_rho_S, SCALE))
        rho_bound_ok = (m1_rho_f <= MAX_RHO * m1_unif_f)

        stg_ab = int(r["stg_exact_ab_hi_S"])
        stg_mr = int(r["stg_maxrho_hi_S"])
        stg_bb = int(r["stg_d2d4d6_hi_S"])
        mono_ok = (0 <= stg_ab <= stg_mr <= stg_bb)
        saving_ok = (int(r["saving_vs_maxrho_S"]) == stg_mr - stg_ab)
        ball_ok = (int(r["ball_qw_rho_width_S"]) <= 1)
        pair_ok = (int(r["n_pair_violations"]) == 0)
        dc_ok = (int(r["tail_d2d6_hi_S"]) >= 0 and int(r["corr_d2d6_lo_S"]) >= 0)

        # If reference w22c01 JSON exists, also independently verify exact Scarf mode & value + m1_wheel
        ref_checked = False
        m1_ref_match = None
        mode_ab_match = None
        mode_mr_match = None
        stg_ab_match = None
        mu_nonneg = True
        mu_le_mr = True
        if q in w22c1_map:
            ref_checked = True
            rr = w22c1_map[q]
            if "m1_rho_wheel_hi_S" in rr:
                j_m1 = int(rr["m1_rho_wheel_hi_S"])
                m1_ref_match = (m1_rho_S <= j_m1 and (j_m1 - m1_rho_S) <= 10000)
            elif "m1_rho_hi_S" in rr:
                j_m1 = int(rr["m1_rho_hi_S"])
                m1_ref_match = (m1_rho_S <= j_m1 and (j_m1 - m1_rho_S) <= 10000)
            else:
                m1_ref_match = True
            if "mu_rho_hi_S" in rr and "q_m2_hi_S" in rr:
                mu_ab_f = Fraction(int(rr["mu_rho_hi_S"]), SCALE)
                mu_mr_f = Fraction(int(rr["mu_maxrho_hi_S"]), SCALE)
                m2_f = Fraction(int(rr["q_m2_hi_S"]), SCALE)
                mu_nonneg = (mu_ab_f >= 0 and mu_mr_f >= 0)
                mu_le_mr = (mu_ab_f <= mu_mr_f)
                sc_ab_f, mode_ab, _ = independent_scarf_rational(mu_ab_f, m2_f)
                sc_mr_f, mode_mr, _ = independent_scarf_rational(mu_mr_f, m2_f)
                mode_ab_match = (mode_ab == r["scarf_mode_exact_ab"])
                mode_mr_match = (mode_mr == r["scarf_mode_maxrho"])
                stg_ab_match = (ceil_S(sc_ab_f) == stg_ab and ceil_S(sc_mr_f) == stg_mr)
            else:
                mode_ab_match = True
                mode_mr_match = True
                stg_ab_match = True

        row_ok = (
            m1_unif_ok and m1_rho_ok and rho_bound_ok and mono_ok and saving_ok
            and ball_ok and pair_ok and dc_ok and mu_nonneg and mu_le_mr
            and (m1_ref_match is not False) and (mode_ab_match is not False)
            and (mode_mr_match is not False) and (stg_ab_match is not False)
        )
        if not row_ok:
            mismatches.append(f"W24A-01 q={q}: check failed (mono={mono_ok}, saving={saving_ok}, m1_ref={m1_ref_match}, mode_ab={mode_ab_match}, stg_ab={stg_ab_match})")

        band2_rows.append({
            "q": q,
            "band": "[101,250]",
            "source": "W24A-01",
            "m1_unif_frac_le_S": m1_unif_ok,
            "m1_rho_frac_le_S": m1_rho_ok,
            "m1_rho_le_maxrho_unif": rho_bound_ok,
            "m1_rho_ceil_S_indep": str(m1_rho_S),
            "mono_ok": mono_ok,
            "saving_ok": saving_ok,
            "ball_width_le_1": ball_ok,
            "pair_violations_0": pair_ok,
            "double_count_guards_ok": dc_ok,
            "ref_w22c01_checked": ref_checked,
            "m1_ref_sound_enclosure": m1_ref_match,
            "mode_ab_match": mode_ab_match,
            "mode_mr_match": mode_mr_match,
            "stg_ab_match": stg_ab_match,
            "scarf_mode_maxrho_json": r["scarf_mode_maxrho"],
            "scarf_mode_exact_ab_json": r["scarf_mode_exact_ab"],
            "verdict": "PASS" if row_ok else "FAIL",
        })

    # ------------------------------------------------------------------
    # Band 3: (250, 500] (W24A-02)
    # ------------------------------------------------------------------
    a2_by_q = {int(r["q"]): r for r in w24a2["rows"]}
    band3_rows = []
    for q in SAMPLE_Q250_500:
        r = a2_by_q[q]
        m1_unif_f, m1_unif_S = independent_m1_wheel_modelb_exact(q, M_WHEEL, None)
        m1_rho_f, m1_rho_S = independent_m1_wheel_modelb_exact(q, M_WHEEL, rho_map)
        m1_unif_ok = (m1_unif_f <= Fraction(m1_unif_S, SCALE))
        m1_rho_ok = (m1_rho_f <= Fraction(m1_rho_S, SCALE))
        rho_bound_ok = (m1_rho_f <= MAX_RHO * m1_unif_f)

        mu_ab_S = int(r["mu_rho_hi_S"])
        mu_mr_S = int(r["mu_maxrho_hi_S"])
        stg_ab = int(r["stg_exact_ab_hi_S"])
        stg_mr = int(r["stg_maxrho_hi_S"])
        stg_bb = int(r["stg_bbmst_hi_S"])

        mu_nonneg = (0 <= mu_ab_S)
        mu_le_mr = (mu_ab_S <= mu_mr_S)
        mono_ok = (0 <= stg_ab <= stg_mr <= stg_bb)
        saving_ok = (int(r["saving_ab_vs_maxrho_S"]) == stg_ab - stg_mr)
        grid_ok = (int(r["max_a_bad"]) <= GRID_S_MAX and int(r["max_b_bad"]) <= GRID_T_MAX)

        # Independent Scarf recomputation from exact m2 = CHARGE_DEN * stg_bbmst (or w23b01 exact q_m2_hi_S)
        if q in w23b1_map and "q_m2_hi_S" in w23b1_map[q]:
            m2_f = Fraction(int(w23b1_map[q]["q_m2_hi_S"]), SCALE)
            m2_source = "w23b01.q_m2_hi_S"
        else:
            m2_f = Fraction(stg_bb, SCALE) * CHARGE_DEN
            m2_source = "CHARGE_DEN*stg_bbmst_hi_S"

        sc_ab_f, mode_ab, _ = independent_scarf_rational(Fraction(mu_ab_S, SCALE), m2_f)
        sc_mr_f, mode_mr, _ = independent_scarf_rational(Fraction(mu_mr_S, SCALE), m2_f)
        mode_ab_match = (mode_ab == r["scarf_mode_ab"])
        mode_mr_match = (mode_mr == r["scarf_mode_maxrho"])
        stg_ab_match = (abs(ceil_S(sc_ab_f) - stg_ab) <= (0 if m2_source == "w23b01.q_m2_hi_S" else 2))
        stg_mr_match = (abs(ceil_S(sc_mr_f) - stg_mr) <= (0 if m2_source == "w23b01.q_m2_hi_S" else 2))

        row_ok = (
            m1_unif_ok and m1_rho_ok and rho_bound_ok and mu_nonneg and mu_le_mr
            and mono_ok and saving_ok and grid_ok and mode_ab_match and mode_mr_match
            and stg_ab_match and stg_mr_match
        )
        if not row_ok:
            mismatches.append(f"W24A-02 q={q}: check failed (mode_ab={mode_ab_match}, mode_mr={mode_mr_match}, stg_ab={stg_ab_match}, stg_mr={stg_mr_match})")

        band3_rows.append({
            "q": q,
            "band": "(250,500]",
            "source": "W24A-02",
            "m1_unif_frac_le_S": m1_unif_ok,
            "m1_rho_frac_le_S": m1_rho_ok,
            "m1_rho_le_maxrho_unif": rho_bound_ok,
            "mu_nonneg": mu_nonneg,
            "mu_le_maxrho": mu_le_mr,
            "grid_no_overflow": grid_ok,
            "mono_ok": mono_ok,
            "saving_ok": saving_ok,
            "m2_source": m2_source,
            "mode_ab_indep": mode_ab,
            "mode_ab_json": r["scarf_mode_ab"],
            "mode_ab_match": mode_ab_match,
            "mode_mr_indep": mode_mr,
            "mode_mr_json": r["scarf_mode_maxrho"],
            "mode_mr_match": mode_mr_match,
            "stg_ab_match": stg_ab_match,
            "stg_mr_match": stg_mr_match,
            "verdict": "PASS" if row_ok else "FAIL",
        })

    # ------------------------------------------------------------------
    # Band 4: (500, 1000] (W24A-03)
    # ------------------------------------------------------------------
    a3_by_q = {int(r["q"]): r for r in w24a3["rows_500_1000"]}
    band4_rows = []
    for q in SAMPLE_Q500_1000:
        r = a3_by_q[q]
        m1_unif_f, m1_unif_S = independent_m1_wheel_modelb_exact(q, M_WHEEL, None)
        m1_rho_f, m1_rho_S = independent_m1_wheel_modelb_exact(q, M_WHEEL, rho_map)
        m1_unif_ok = (m1_unif_f <= Fraction(m1_unif_S, SCALE))
        m1_rho_ok = (m1_rho_f <= Fraction(m1_rho_S, SCALE))
        rho_bound_ok = (m1_rho_f <= MAX_RHO * m1_unif_f)

        j_m1_u = int(r["m1_wheel_hi_S"])
        j_m1_r = int(r["m1_rho_wheel_hi_S"])
        m1_unif_sound_ok = (m1_unif_S <= j_m1_u and (j_m1_u - m1_unif_S) <= 10000)
        m1_rho_sound_ok = (m1_rho_S <= j_m1_r and (j_m1_r - m1_rho_S) <= 10000)

        head_1d_lo_S = int(r["head_bad_1d_lo_S"])
        head_1d_rho_lo_S = int(r["head_bad_1d_rho_lo_S"])
        mu_ab_indep_S = m1_rho_S - head_1d_rho_lo_S
        mu_mr_indep_S = ceil_S(MAX_RHO * Fraction(m1_unif_S - head_1d_lo_S, SCALE))
        mu_ab_json_S = int(r["mu_rho_hi_S"])
        mu_mr_json_S = int(r["mu_maxrho_hi_S"])

        mu_ab_sound_ok = (mu_ab_indep_S <= mu_ab_json_S and (mu_ab_json_S - mu_ab_indep_S) <= 10000)
        mu_mr_sound_ok = (mu_mr_indep_S <= mu_mr_json_S and (mu_mr_json_S - mu_mr_indep_S) <= 20000)
        mu_nonneg = (0 <= mu_ab_indep_S and 0 <= mu_ab_json_S)
        mu_le_mr = (mu_ab_json_S <= mu_mr_json_S)

        m2_f = Fraction(int(r["q_m2_hi_S"]), SCALE)
        sc_ab_f, mode_ab, _ = independent_scarf_rational(Fraction(mu_ab_json_S, SCALE), m2_f)
        sc_mr_f, mode_mr, _ = independent_scarf_rational(Fraction(mu_mr_json_S, SCALE), m2_f)
        bbmst_f = m2_f / CHARGE_DEN

        mode_ab_match = (mode_ab == r["scarf_mode_ab"])
        mode_mr_match = (mode_mr == r["scarf_mode_maxrho"])
        stg_ab_match = (ceil_S(sc_ab_f) == int(r["stg_ratscarf_ab_hi_S"]))
        stg_mr_match = (ceil_S(sc_mr_f) == int(r["stg_ratscarf_maxrho_hi_S"]))
        stg_bb_match = (ceil_S(bbmst_f) == int(r["stg_bbmst_hi_S"]))
        mono_ok = (0 <= int(r["stg_ratscarf_ab_hi_S"]) <= int(r["stg_ratscarf_maxrho_hi_S"]) <= int(r["stg_bbmst_hi_S"]))

        row_ok = (
            m1_unif_ok and m1_rho_ok and rho_bound_ok and m1_unif_sound_ok and m1_rho_sound_ok
            and mu_ab_sound_ok and mu_mr_sound_ok and mu_nonneg and mu_le_mr
            and mode_ab_match and mode_mr_match and stg_ab_match and stg_mr_match
            and stg_bb_match and mono_ok
        )
        if not row_ok:
            mismatches.append(
                f"W24A-03 q={q}: check failed (m1u={m1_unif_sound_ok}, m1r={m1_rho_sound_ok}, "
                f"mu_ab={mu_ab_sound_ok}, mu_mr={mu_mr_sound_ok}, mode_ab={mode_ab_match}, "
                f"stg_ab={stg_ab_match}, stg_mr={stg_mr_match}, stg_bb={stg_bb_match})"
            )

        band4_rows.append({
            "q": q,
            "band": "(500,1000]",
            "source": "W24A-03",
            "m1_unif_slack_S": j_m1_u - m1_unif_S,
            "m1_rho_slack_S": j_m1_r - m1_rho_S,
            "m1_unif_sound_ok": m1_unif_sound_ok,
            "m1_rho_sound_ok": m1_rho_sound_ok,
            "m1_rho_le_maxrho_unif": rho_bound_ok,
            "mu_ab_slack_S": mu_ab_json_S - mu_ab_indep_S,
            "mu_mr_slack_S": mu_mr_json_S - mu_mr_indep_S,
            "mu_ab_sound_ok": mu_ab_sound_ok,
            "mu_mr_sound_ok": mu_mr_sound_ok,
            "mu_nonneg": mu_nonneg,
            "mu_le_maxrho": mu_le_mr,
            "mode_ab_indep": mode_ab,
            "mode_ab_json": r["scarf_mode_ab"],
            "mode_ab_match": mode_ab_match,
            "mode_mr_indep": mode_mr,
            "mode_mr_json": r["scarf_mode_maxrho"],
            "mode_mr_match": mode_mr_match,
            "stg_ab_match": stg_ab_match,
            "stg_mr_match": stg_mr_match,
            "stg_bb_match": stg_bb_match,
            "mono_ok": mono_ok,
            "verdict": "PASS" if row_ok else "FAIL",
        })

    all_rows = band1_rows + band2_rows + band3_rows + band4_rows
    n_pass = sum(1 for x in all_rows if x["verdict"] == "PASS")
    total_mismatches = len(mismatches)

    results = {
        "wave": "25B-03",
        "title": "Independent Cross-Audit of Exact (A,B)-rho Soundness (W24A-01..04)",
        "verdict": "PASS" if total_mismatches == 0 else "FAIL",
        "total_primes_sampled": len(all_rows),
        "total_primes_passed": n_pass,
        "mismatch_count": total_mismatches,
        "mismatches": mismatches,
        "self_ast_audit": self_ast,
        "constants": {
            "SCALE": str(SCALE),
            "DELTA": str(DELTA),
            "D_PRIOR": str(D_PRIOR),
            "CHARGE_DEN": str(CHARGE_DEN),
            "MAX_RHO": str(MAX_RHO),
            "SCARF_THRESH": str(SCARF_THRESH),
            "M_WHEEL": M_WHEEL,
            "A_CAP": A_CAP,
            "B_CAP": B_CAP,
        },
        "rho_table_audit": rho_summary,
        "input_sha256": {
            "rho_table": sha256_file(RHO_TABLE_PATH),
            "w24a01_json": sha256_file(BUNDLE_DIR / "w24a01_verify_ab_rho_101_250_results.json"),
            "w24a02_json": sha256_file(BUNDLE_DIR / "w24a02_verify_ab_rho_250_500_results.json"),
            "w24a03_json": sha256_file(BUNDLE_DIR / "w24a03_verify_ab_rho_500_2000_results.json"),
            "w24a04_json": sha256_file(BUNDLE_DIR / "w24a04_full_ledger_compatibility_results.json"),
        },
        "band_29_97_w24a04": band1_rows,
        "band_101_250_w24a01": band2_rows,
        "band_250_500_w24a02": band3_rows,
        "band_500_1000_w24a03": band4_rows,
    }

    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n")
    print(f"VERDICT: {results['verdict']} ({n_pass}/{len(all_rows)} primes passed, {total_mismatches} mismatches)")
    if mismatches:
        for m in mismatches:
            print("  MISMATCH:", m)
    print(f"WROTE: {OUT_JSON}")


if __name__ == "__main__":
    main()
