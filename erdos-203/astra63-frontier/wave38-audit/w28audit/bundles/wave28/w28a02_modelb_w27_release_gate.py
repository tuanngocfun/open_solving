#!/usr/bin/env python3
"""Wave 28A-02: Hardened Release Gate & Negative-Mutation Adversarial Suite
for Wave 27 Model B (I_p: 2425893040349183639218503, w_p: 2426594768607552694484826).

Guarantees:
- 0 floats anywhere in gate logic or serialized JSON output.
- 0 bare asserts (uses explicit GateRejection exceptions; python3 -O clean).
- Full SHA-256 verification against Wave 24 (23), Wave 25 (21), Wave 26 (21), and Wave 27 (21) SHA256SUMS.txt.
- 68 in-memory negative-mutation adversarial tests (all must be REJECTED):
  * All 56 Wave 26/25/24 integrity invariants from W27A-03 (MUT-01..MUT-56)
  * 12 new Wave 27-specific adversarial attack vectors (MUT-57..MUT-68):
    - W27A-01 off-diag omission, sign-flip, and wrong prime (3 tests)
    - Track B NO-GO accidental application: q=157, q=167 (2 tests)
    - Track B prime delta sign-flip (q=101) and duplication across [101, 250] (q=211) (2 tests)
    - Track C 30M vs 100M double-subtraction (1 test)
    - Track C wrong w_p vs I_p substitution on q=29/37/41 (1 test)
    - DMAX metadata tampering (1 test)
    - RELEASE B0b delta mismatch (1 test)
    - Wave 27 SHA-256 tamper (1 test)
"""
from copy import deepcopy
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys

W24_BUNDLE_DIR = Path(
    "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave24_bundle"
)
W25_BUNDLE_DIR = Path(
    "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave25_bundle"
)
W26_BUNDLE_DIR = Path(
    "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave26_bundle"
)
W27_BUNDLE_DIR = Path(
    "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave27_bundle"
)
OUT_JSON = Path(
    "/working_dir/c_a602bc414d30f309/w28a02_modelb_w27_release_gate_results.json"
)

S = 10 ** 24
DELTA_NUM = 3
DELTA_DEN = 20
D_PRIOR_STR = "20/17"
MAX_RHO_STR = "756/383"
CHARGE_DEN_NUM = 51
CHARGE_DEN_DEN = 100

# Wave 24 Model B baselines (exact S = 10^24 integers)
EXPECTED_CLEAN_AFTER_W23C02_S = 2651420639209236067840610
EXPECTED_M1_RHO_SAVING_11_97_S = -14921330572283509768684
EXPECTED_AFTER_TRACK_A_S = 2607818624383351275144050
EXPECTED_W24_FINAL_MODEL_B_S = 2602613924459467024566275
EXPECTED_W23A01_MINUS_W20A02_S = -556906118993590173248
RELEASE_B0B_S = 2839098056212535176474457

# Wave 25 Model B-native 30M targets (exact S = 10^24 integers)
EXPECTED_W25_Q29_OLD_S = 34472739118847886342718
EXPECTED_W25_Q29_NEW_IP_S = 21960128016398570574789
EXPECTED_W25_Q29_NEW_WP_S = 22005223585822326431316
EXPECTED_W25_Q29_DELTA_IP_S = -12512611102449315767929
EXPECTED_W25_Q29_DELTA_WP_S = -12467515533025559911402

EXPECTED_W25_Q31_OLD_S = 29010339802232376260657
EXPECTED_W25_Q31_NEW_IP_S = 17822777285501323102329
EXPECTED_W25_Q31_NEW_WP_S = 17826635924162547421227
EXPECTED_W25_Q31_DELTA_IP_S = -11187562516731053158328
EXPECTED_W25_Q31_DELTA_WP_S = -11183703878069828839430
MODEL_A_W24B03_Q31_30M_S = 18819448119875303905605

EXPECTED_W25_Q37_OLD_S = 29063279625389912410212
EXPECTED_W25_Q37_NEW_IP_S = 18300785403426765486610
EXPECTED_W25_Q37_NEW_WP_D0_S = 18668969097008804503266
EXPECTED_W25_Q37_DELTA_IP_S = -10762494221963146923602
EXPECTED_W25_Q37_DELTA_WP_D0_S = -10394310528381107906946

EXPECTED_W25_FINAL_MODEL_B_IP_S = 2568151256618323508716416
EXPECTED_W25_FINAL_MODEL_B_WP_S = 2568568394519990527908497

# Wave 26 Heavy-16 remainder (q=41..97) Model B-native 30M targets (exact S = 10^24 integers)
W26_PRIMES = (41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97)
W26_DIAG_ONLY_PRIMES = (83, 89, 97)

EXPECTED_W26_DELTA_IP_SUM_S = -93141562953889918258279
EXPECTED_W26_DELTA_WP_SUM_S = -92891114185568210041949
EXPECTED_W26_FINAL_MODEL_B_IP_S = 2475009693664433590458137
EXPECTED_W26_FINAL_MODEL_B_WP_S = 2475677280334422317866548

EXPECTED_W26_REPLACEMENTS = {
    "41": {
        "origin": "MODEL_B_NATIVE_W26A01",
        "wp_scope": "diag+off",
        "old_S": 28553677332603968169208,
        "new_ip_S": 17883919954096944409804,
        "new_wp_S": 17988218024093579478104,
    },
    "43": {
        "origin": "MODEL_B_NATIVE_W26A02",
        "wp_scope": "diag+off",
        "old_S": 29789484072728215781519,
        "new_ip_S": 19396578600365142242498,
        "new_wp_S": 19397557413826713237779,
    },
    "47": {
        "origin": "MODEL_B_NATIVE_W26A03",
        "wp_scope": "diag+off",
        "old_S": 28398608737542306616066,
        "new_ip_S": 19015198404397830615336,
        "new_wp_S": 19016218933356410164165,
    },
    "53": {
        "origin": "MODEL_B_NATIVE_W26A04",
        "wp_scope": "diag+off",
        "old_S": 26735713618490398208141,
        "new_ip_S": 17597325561221376818914,
        "new_wp_S": 17597749111871478935238,
    },
    "59": {
        "origin": "MODEL_B_NATIVE_W26B01",
        "wp_scope": "diag+off",
        "old_S": 22243641337538159857829,
        "new_ip_S": 16124824338854774849999,
        "new_wp_S": 16155221151086063583829,
    },
    "61": {
        "origin": "MODEL_B_NATIVE_W26B01",
        "wp_scope": "diag+off",
        "old_S": 24513600858178138664589,
        "new_ip_S": 17627860744296739692273,
        "new_wp_S": 17646274007477374234395,
    },
    "67": {
        "origin": "MODEL_B_NATIVE_W26B02",
        "wp_scope": "diag+off",
        "old_S": 23582160972264747777507,
        "new_ip_S": 16931628568316049011229,
        "new_wp_S": 16961295919010760647923,
    },
    "71": {
        "origin": "MODEL_B_NATIVE_W26B02",
        "wp_scope": "diag+off",
        "old_S": 22406325723224465905116,
        "new_ip_S": 16717502927351973947641,
        "new_wp_S": 16738430941317097101100,
    },
    "73": {
        "origin": "MODEL_B_NATIVE_W26B03",
        "wp_scope": "diag+off",
        "old_S": 23668134029497742081769,
        "new_ip_S": 17585926124375718976253,
        "new_wp_S": 17612995249960793650361,
    },
    "79": {
        "origin": "MODEL_B_NATIVE_W26B03",
        "wp_scope": "diag+off",
        "old_S": 21788976218553257344577,
        "new_ip_S": 16627723472847778503996,
        "new_wp_S": 16644816988179865969181,
    },
    "83": {
        "origin": "MODEL_B_NATIVE_W26B04",
        "wp_scope": "diag-only",
        "old_S": 23404642544040066156709,
        "new_ip_S": 16630972181136220927241,
        "new_wp_S": 16631036920697685145031,
    },
    "89": {
        "origin": "MODEL_B_NATIVE_W26B04",
        "wp_scope": "diag-only",
        "old_S": 21599916950530585982327,
        "new_ip_S": 15870323188795180030764,
        "new_wp_S": 15870387675000281648463,
    },
    "97": {
        "origin": "MODEL_B_NATIVE_W26B04",
        "wp_scope": "diag-only",
        "old_S": 18835984443011622812950,
        "new_ip_S": 14369519818258027074080,
        "new_wp_S": 14369550316757361520789,
    },
}

# W21A-02 5M baseline parity anchors (q=29, 31, 37)
EXPECTED_5M_STATS_W25 = {
    "w25a01": {"n_gen": 6132, "n_adm": 4409, "n_bad": 3460, "n_surv": 949, "tail_d_odd_orders": 2618},
    "w25a02": {"n_gen": 7026, "n_adm": 4988, "n_bad": 3954, "n_surv": 1034, "tail_d_odd_orders": 3053},
    "w25a03": {"n_gen": 7385, "n_adm": 5204, "n_bad": 4102, "n_surv": 1102, "tail_d_odd_orders": 3300},
}

# W21A-02 5M baseline parity anchors (Wave 26: q=41, 43, 47, 53, 83, 89, 97)
EXPECTED_5M_STATS_W26 = {
    41: {"n_gen": 7888, "n_adm": 5541, "n_bad": 4406, "n_surv": 1135, "tail_d_odd_orders": 3631},
    43: {"n_gen": 8567, "n_adm": 5987, "n_bad": 4777, "n_surv": 1210, "tail_d_odd_orders": 4000},
    47: {"n_gen": 8988, "n_adm": 6226, "n_bad": 5020, "n_surv": 1206, "tail_d_odd_orders": 4225},
    53: {"n_gen": 9132, "n_adm": 6284, "n_bad": 5055, "n_surv": 1229, "tail_d_odd_orders": 4311},
    83: {"n_gen": 10349, "n_adm": 6988, "n_bad": 5737, "n_surv": 1251, "tail_d_odd_orders": 5103},
    89: {"n_gen": 10291, "n_adm": 6906, "n_bad": 5659, "n_surv": 1247, "tail_d_odd_orders": 5049},
    97: {"n_gen": 10076, "n_adm": 6772, "n_bad": 5598, "n_surv": 1174, "tail_d_odd_orders": 5016},
}

# Model A W25C-01..04 representative standalone deltas (MUST NOT be stacked on Model B)
MODEL_A_W25C_DELTAS_S = {
    41: -11385000000000000000000,
    43: -11765000000000000000000,
    47: -10978000000000000000000,
    53: -10255000000000000000000,
}

PURE_CUBE_FORBIDDEN_KEYS = {
    "cube_225k_p37",
    "cube_lb",
    "pure_lb",
    "pure_ip_le_2",
    "pure_ip_le_3",
    "path_i_lb",
    "path_g_lb",
}

W24_JSON_FILES = {
    "a4": "w24a04_full_ledger_compatibility_results.json",
    "a1": "w24a01_verify_ab_rho_101_250_results.json",
    "a2": "w24a02_verify_ab_rho_250_500_results.json",
    "a3": "w24a03_verify_ab_rho_500_2000_results.json",
    "c1": "w24c01_head_dft_2000_6000_results.json",
    "c2": "w24c02_head_dft_6000_15187_results.json",
    "c3": "w24c03_head_dft_identity_audit_results.json",
}

W25_JSON_FILES = {
    "w25a01": "w25a01_q29_modelb_30m_results.json",
    "w25a02": "w25a02_q31_modelb_30m_results.json",
    "w25a03": "w25a03_q37_modelb_30m_results.json",
    "w25c01": "w25c01_q41_30m_audit_results.json",
    "w25c02": "w25c02_q43_30m_audit_results.json",
    "w25c03": "w25c03_q47_30m_audit_results.json",
    "w25c04": "w25c04_q53_30m_audit_results.json",
}

W26_JSON_FILES = {
    "w26a01": "w26a01_q41_modelb_30m_results.json",
    "w26a02": "w26a02_q43_modelb_30m_results.json",
    "w26a03": "w26a03_q47_modelb_30m_results.json",
    "w26a04": "w26a04_q53_modelb_30m_results.json",
    "w26b01": "w26b01_q59_61_modelb_30m_results.json",
    "w26b02": "w26b02_q67_71_modelb_30m_results.json",
    "w26b03": "w26b03_q73_79_modelb_30m_results.json",
    "w26b04": "w26b04_q83_89_97_modelb_30m_results.json",
}

W27_JSON_FILES = {
    "w27a01": "w27a01_q83_89_97_offdiag_audit_results.json",
    "w27b01": "w27b01_q101_131_modelb_30m_results.json",
    "w27b02": "w27b02_q137_167_modelb_30m_results.json",
    "w27b03": "w27b03_q173_199_modelb_30m_results.json",
    "w27b04": "w27b04_q211_241_modelb_30m_results.json",
    "w27c01": "w27c01_q29_modelb_100m_results.json",
    "w27c02": "w27c02_q31_modelb_100m_results.json",
    "w27c03": "w27c03_q37_41_modelb_100m_results.json",
}

# Wave 27 targets (exact S = 10^24 integers)
EXPECTED_W27A01_OFFDIAG_INC_WP_S = 25435863897349559555
EXPECTED_W27A01_PER_Q_INC_WP_S = {
    "83": 10387224225732324270,
    "89": 10211977120211161014,
    "97": 4836662551406074271,
}
EXPECTED_W26_WITH_W27A01_WP_S = 2475702716198319667426103

W27B_NO_GO_PRIMES = (157, 167)
W27B_NO_GO_DELTAS_IP_S = {
    157: 175158052702999492308,
    167: 620498242502310783578,
}
EXPECTED_W27B_DMAX = {
    "w27b01": 5000,
    "w27b02": 2000,
    "w27b03": 5000,
    "w27b04": 2000,
}
EXPECTED_W27B_BAND_PRIMES = {
    "w27b01": (101, 103, 107, 109, 113, 127, 131),
    "w27b02": (137, 139, 149, 151, 157, 163, 167),
    "w27b03": (173, 179, 181, 191, 193, 197, 199),
    "w27b04": (211, 223, 227, 229, 233, 239, 241),
}
EXPECTED_W27B_DELTA_IP_SUM_S = -35039907802344915770314
EXPECTED_W27B_DELTA_WP_SUM_S = -35039678930308863811186

EXPECTED_W27C_DMAX = {
    "w27c01": ("DMAX", 5000),
    "w27c02": ("dmax", 5000),
    "w27c03": ("d_max", 5000),
}
EXPECTED_W27C_MARGINAL_IP_S = {
    "29": -3273524460754095126263,
    "31": -3677986040175045027154,
    "37": -3525698135934589955053,
    "41": -3599536876041305360850,
}
EXPECTED_W27C_MARGINAL_WP_S = {
    "29": -3273524460754095126262,
    "31": -3677929203819882340801,
    "37": -3520044357854696161627,
    "41": -3596770638029435501401,
}
EXPECTED_W27C_DELTA_IP_SUM_S = -14076745512905035469320
EXPECTED_W27C_DELTA_WP_SUM_S = -14068268660458109130091

EXPECTED_W27_FINAL_MODEL_B_IP_S = 2425893040349183639218503
EXPECTED_W27_FINAL_MODEL_B_WP_S = 2426594768607552694484826
EXPECTED_W27_SAVING_VS_RELEASE_B0B_IP_S = EXPECTED_W27_FINAL_MODEL_B_IP_S - RELEASE_B0B_S
EXPECTED_W27_SAVING_VS_RELEASE_B0B_WP_S = EXPECTED_W27_FINAL_MODEL_B_WP_S - RELEASE_B0B_S


class GateRejection(Exception):
    def __init__(self, code, message):
        super().__init__(f"[{code}] {message}")
        self.code = code
        self.message = message


def require(cond, code, message):
    if not cond:
        raise GateRejection(code, message)


def cdiv(a, b):
    return (a + b - 1) // b if a >= 0 else -((-a) // b)


def is_prime(n):
    if n < 2:
        return False
    if n in (2, 3):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    i = 5
    while i * i <= n:
        if n % i == 0 or n % (i + 2) == 0:
            return False
        i += 6
    return True


def primes_in_range(lo_inc, hi_exc):
    return [n for n in range(lo_inc, hi_exc) if is_prime(n)]


def parse_no_float_json(raw_bytes, label):
    def reject_float(s):
        raise GateRejection("FLOAT_CONTAMINATION", f"{label}: float literal {s!r} in JSON")

    def reject_const(s):
        raise GateRejection("FLOAT_CONTAMINATION", f"{label}: non-finite constant {s!r} in JSON")

    try:
        return json.loads(
            raw_bytes.decode("utf-8"),
            parse_float=reject_float,
            parse_constant=reject_const,
        )
    except GateRejection:
        raise
    except Exception as exc:
        raise GateRejection("JSON_PARSE_ERROR", f"{label}: {exc}")


def scan_no_floats(obj, path):
    if isinstance(obj, float):
        raise GateRejection("FLOAT_CONTAMINATION", f"{path}: Python float detected ({obj!r})")
    if isinstance(obj, dict):
        for k, v in obj.items():
            scan_no_floats(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            scan_no_floats(v, f"{path}[{i}]")


def scan_no_pure_cube_mix(obj, path):
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k in PURE_CUBE_FORBIDDEN_KEYS:
                raise GateRejection(
                    "PURE_CUBE_MIX",
                    f"{path}.{k}: forbidden Pure/Cube record key injected into Model B",
                )
            scan_no_pure_cube_mix(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            scan_no_pure_cube_mix(v, f"{path}[{i}]")


def fmt_dec_S(val, scale=S, places=12):
    neg = val < 0
    v = -val if neg else val
    whole = v // scale
    rem = v % scale
    pow10 = 10 ** places
    frac_scaled = (rem * pow10 + scale // 2) // scale
    if frac_scaled >= pow10:
        whole += 1
        frac_scaled -= pow10
    s = f"{whole}.{frac_scaled:0{places}d}"
    return f"-{s}" if neg else s


def fmt_dec6_ceil(val):
    scaled = cdiv(val, 10 ** 18)
    return f"{scaled // 10 ** 6}.{scaled % 10 ** 6:06d}"


def _read_sha_bundle(bundle_dir, json_map):
    sha_lines = (bundle_dir / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
    expected_sha = {}
    for line in sha_lines:
        line = line.strip()
        if not line:
            continue
        digest, fname = line.split(None, 1)
        expected_sha[fname] = digest

    raw_files = {}
    for fname in expected_sha:
        raw_files[fname] = (bundle_dir / fname).read_bytes()

    parsed = {}
    for key, fname in json_map.items():
        parsed[key] = parse_no_float_json(raw_files[fname], fname)

    return expected_sha, raw_files, parsed


def load_bundle_state():
    w24_sha, w24_raw, w24_json = _read_sha_bundle(W24_BUNDLE_DIR, W24_JSON_FILES)
    w25_sha, w25_raw, w25_json = _read_sha_bundle(W25_BUNDLE_DIR, W25_JSON_FILES)
    w26_sha, w26_raw, w26_json = _read_sha_bundle(W26_BUNDLE_DIR, W26_JSON_FILES)
    w27_sha, w27_raw, w27_json = _read_sha_bundle(W27_BUNDLE_DIR, W27_JSON_FILES)

    w25_ledger = {
        "w24_base_model_b_S": str(EXPECTED_W24_FINAL_MODEL_B_S),
        "replacements_Ip": {
            "29": {
                "old_w24a04_S": str(EXPECTED_W25_Q29_OLD_S),
                "new_w25a_S": str(EXPECTED_W25_Q29_NEW_IP_S),
                "delta_S": str(EXPECTED_W25_Q29_DELTA_IP_S),
                "model_origin": "MODEL_B_NATIVE_W25A01",
            },
            "31": {
                "old_w24a04_S": str(EXPECTED_W25_Q31_OLD_S),
                "new_w25a_S": str(EXPECTED_W25_Q31_NEW_IP_S),
                "delta_S": str(EXPECTED_W25_Q31_DELTA_IP_S),
                "model_origin": "MODEL_B_NATIVE_W25A02",
            },
            "37": {
                "old_w24a04_S": str(EXPECTED_W25_Q37_OLD_S),
                "new_w25a_S": str(EXPECTED_W25_Q37_NEW_IP_S),
                "delta_S": str(EXPECTED_W25_Q37_DELTA_IP_S),
                "model_origin": "MODEL_B_NATIVE_W25A03",
            },
        },
        "replacements_wp_strictest": {
            "29": {
                "old_w24a04_S": str(EXPECTED_W25_Q29_OLD_S),
                "new_w25a_S": str(EXPECTED_W25_Q29_NEW_WP_S),
                "delta_S": str(EXPECTED_W25_Q29_DELTA_WP_S),
                "model_origin": "MODEL_B_NATIVE_W25A01",
            },
            "31": {
                "old_w24a04_S": str(EXPECTED_W25_Q31_OLD_S),
                "new_w25a_S": str(EXPECTED_W25_Q31_NEW_WP_S),
                "delta_S": str(EXPECTED_W25_Q31_DELTA_WP_S),
                "model_origin": "MODEL_B_NATIVE_W25A02",
            },
            "37": {
                "old_w24a04_S": str(EXPECTED_W25_Q37_OLD_S),
                "new_w25a_S": str(EXPECTED_W25_Q37_NEW_WP_D0_S),
                "delta_S": str(EXPECTED_W25_Q37_DELTA_WP_D0_S),
                "model_origin": "MODEL_B_NATIVE_W25A03",
            },
        },
        "extra_model_a_deltas_S": {},
        "total_Ip_S": str(EXPECTED_W25_FINAL_MODEL_B_IP_S),
        "total_wp_strictest_S": str(EXPECTED_W25_FINAL_MODEL_B_WP_S),
    }

    w26_repl_ip = {}
    w26_repl_wp = {}
    for q_str, spec in EXPECTED_W26_REPLACEMENTS.items():
        w26_repl_ip[q_str] = {
            "old_w24a04_S": str(spec["old_S"]),
            "new_w26_S": str(spec["new_ip_S"]),
            "delta_S": str(spec["new_ip_S"] - spec["old_S"]),
            "model_origin": spec["origin"],
        }
        w26_repl_wp[q_str] = {
            "old_w24a04_S": str(spec["old_S"]),
            "new_w26_S": str(spec["new_wp_S"]),
            "delta_S": str(spec["new_wp_S"] - spec["old_S"]),
            "model_origin": spec["origin"],
            "wp_scope": spec["wp_scope"],
        }

    w26_ledger = {
        "w25_base_Ip_S": str(EXPECTED_W25_FINAL_MODEL_B_IP_S),
        "w25_base_wp_S": str(EXPECTED_W25_FINAL_MODEL_B_WP_S),
        "replacements_Ip": w26_repl_ip,
        "replacements_wp": w26_repl_wp,
        "extra_model_a_deltas_S": {},
        "w26b04_wp_scope": "diag-only",
        "total_Ip_S": str(EXPECTED_W26_FINAL_MODEL_B_IP_S),
        "total_wp_S": str(EXPECTED_W26_FINAL_MODEL_B_WP_S),
    }

    return {
        "w24_expected_sha": w24_sha,
        "w24_raw_files": w24_raw,
        "w24_json": w24_json,
        "w25_expected_sha": w25_sha,
        "w25_raw_files": w25_raw,
        "w25_json": w25_json,
        "w26_expected_sha": w26_sha,
        "w26_raw_files": w26_raw,
        "w26_json": w26_json,
        "w25_ledger": w25_ledger,
        "w26_ledger": w26_ledger,
        "w27_expected_sha": w27_sha,
        "w27_raw_files": w27_raw,
        "w27_json": w27_json,
        "w27_ledger": {
            "w26_base_Ip_S": str(EXPECTED_W26_FINAL_MODEL_B_IP_S),
            "w26_base_wp_S": str(EXPECTED_W26_FINAL_MODEL_B_WP_S),
            "w27a01_offdiag_increment_wp_S": str(EXPECTED_W27A01_OFFDIAG_INC_WP_S),
            "w27a01_per_q_inc_wp_S": {k: str(v) for k, v in EXPECTED_W27A01_PER_Q_INC_WP_S.items()},
            "track_b_nogo_applied_primes": [],
            "track_b_delta_Ip_S": str(EXPECTED_W27B_DELTA_IP_SUM_S),
            "track_b_delta_wp_S": str(EXPECTED_W27B_DELTA_WP_SUM_S),
            "track_c_marginal_Ip_S": {k: str(v) for k, v in EXPECTED_W27C_MARGINAL_IP_S.items()},
            "track_c_marginal_wp_S": {k: str(v) for k, v in EXPECTED_W27C_MARGINAL_WP_S.items()},
            "track_c_delta_Ip_S": str(EXPECTED_W27C_DELTA_IP_SUM_S),
            "track_c_delta_wp_S": str(EXPECTED_W27C_DELTA_WP_SUM_S),
            "total_Ip_S": str(EXPECTED_W27_FINAL_MODEL_B_IP_S),
            "total_wp_S": str(EXPECTED_W27_FINAL_MODEL_B_WP_S),
            "release_b0b_S": str(RELEASE_B0B_S),
            "saving_vs_release_b0b_Ip_S": str(EXPECTED_W27_SAVING_VS_RELEASE_B0B_IP_S),
            "saving_vs_release_b0b_wp_S": str(EXPECTED_W27_SAVING_VS_RELEASE_B0B_WP_S),
        },
    }


def verify_prime_band(rows, expected_primes, band_name, q_key="q"):
    qs = [int(r[q_key]) for r in rows]
    require(len(qs) == len(set(qs)), "PRIME_DUPLICATION", f"{band_name}: duplicate prime(s) detected")
    q_set = set(qs)
    exp_set = set(expected_primes)
    missing = sorted(exp_set - q_set)
    extra = sorted(q_set - exp_set)
    require(not missing, "PRIME_OMISSION", f"{band_name}: missing prime(s) {missing[:5]}")
    require(not extra, "PRIME_EXTRA", f"{band_name}: unexpected prime/composite(s) {extra[:5]}")
    return q_set


def verify_sha256_bundle(expected_sha, raw_files, min_count, label):
    require(len(expected_sha) >= min_count, "SHA256_MISSING", f"{label}: expected >={min_count} entries, got {len(expected_sha)}")
    for fname, exp_digest in expected_sha.items():
        require(fname in raw_files, "SHA256_FILE_MISSING", f"{label}: missing file bytes for {fname}")
        got_digest = hashlib.sha256(raw_files[fname]).hexdigest()
        require(
            got_digest == exp_digest,
            "SHA256_TAMPER",
            f"{label}: SHA-256 mismatch on {fname}: expected {exp_digest[:12]}..., got {got_digest[:12]}...",
        )


def verify_modelb_w26_release_gate(state):
    """Comprehensive pure-integer release gate for Wave 26 Model B."""
    # 1. SHA-256 integrity across Wave 24, Wave 25, AND Wave 26 bundles
    verify_sha256_bundle(state["w24_expected_sha"], state["w24_raw_files"], 23, "Wave24")
    verify_sha256_bundle(state["w25_expected_sha"], state["w25_raw_files"], 21, "Wave25")
    verify_sha256_bundle(state["w26_expected_sha"], state["w26_raw_files"], 21, "Wave26")

    w24_docs = state["w24_json"]
    w25_docs = state["w25_json"]
    w26_docs = state["w26_json"]
    w25_ledger = state["w25_ledger"]
    w26_ledger = state["w26_ledger"]

    # 2. Float-free audit across all payloads & ledgers
    for key, obj in w24_docs.items():
        scan_no_floats(obj, f"w24.{key}")
    for key, obj in w25_docs.items():
        scan_no_floats(obj, f"w25.{key}")
    for key, obj in w26_docs.items():
        scan_no_floats(obj, f"w26.{key}")
    scan_no_floats(w25_ledger, "w25_ledger")
    scan_no_floats(w26_ledger, "w26_ledger")

    a4 = w24_docs["a4"]
    a1 = w24_docs["a1"]
    a2 = w24_docs["a2"]
    a3 = w24_docs["a3"]
    c1 = w24_docs["c1"]
    c2 = w24_docs["c2"]
    c3 = w24_docs["c3"]

    # 3. Scale factor S & global constant consistency
    require(int(a4["scale_S"]) == S, "SCALE_MISMATCH", f"a4 scale_S={a4['scale_S']} != {S}")
    require(int(a3["constants"]["S"]) == S, "SCALE_MISMATCH", f"a3 S={a3['constants']['S']} != {S}")
    require(int(c1["constants"]["S"]) == S, "SCALE_MISMATCH", f"c1 S={c1['constants']['S']} != {S}")
    require(int(c2["constants"]["S"]) == S, "SCALE_MISMATCH", f"c2 S={c2['constants']['S']} != {S}")

    require(a4["constants"]["delta"] == f"{DELTA_NUM}/{DELTA_DEN}", "CONST_MISMATCH", "a4 delta mismatch")
    require(a4["constants"]["D_PRIOR"] == D_PRIOR_STR, "CONST_MISMATCH", "a4 D_PRIOR mismatch")
    require(a4["constants"]["MAX_RHO"] == MAX_RHO_STR, "CONST_MISMATCH", "a4 MAX_RHO mismatch")
    require(a4["constants"]["CHARGE_DEN"] == f"{CHARGE_DEN_NUM}/{CHARGE_DEN_DEN}", "CONST_MISMATCH", "a4 CHARGE_DEN mismatch")

    require(a3["constants"]["DELTA"] == f"{DELTA_NUM}/{DELTA_DEN}", "CONST_MISMATCH", "a3 DELTA mismatch")
    require(c1["constants"]["DELTA"] == f"{DELTA_NUM}/{DELTA_DEN}", "CONST_MISMATCH", "c1 DELTA mismatch")
    require(c2["constants"]["DELTA"] == f"{DELTA_NUM}/{DELTA_DEN}", "CONST_MISMATCH", "c2 DELTA mismatch")
    require(c1["constants"]["CHARGE_DEN"] == f"{CHARGE_DEN_NUM}/{CHARGE_DEN_DEN}", "CONST_MISMATCH", "c1 CHARGE_DEN mismatch")
    require(c2["constants"]["CHARGE_DEN"] == f"{CHARGE_DEN_NUM}/{CHARGE_DEN_DEN}", "CONST_MISMATCH", "c2 CHARGE_DEN mismatch")

    # 4. Pure vs Cube separation check across all bundles & ledgers
    require(a1.get("pure_cube_separate") is True, "PURE_CUBE_MIX", "a1 pure_cube_separate != True")
    for key, obj in w24_docs.items():
        scan_no_pure_cube_mix(obj, f"w24.{key}")
    for key, obj in w25_docs.items():
        scan_no_pure_cube_mix(obj, f"w25.{key}")
    for key, obj in w26_docs.items():
        scan_no_pure_cube_mix(obj, f"w26.{key}")
    scan_no_pure_cube_mix(w25_ledger, "w25_ledger")
    scan_no_pure_cube_mix(w26_ledger, "w26_ledger")

    # 5. Wave 24 cross-model double-counting audit (W23A-01 MUST NOT be stacked on Model B)
    ndc = a4["non_double_counting_audit"]
    w23a = ndc["w23a01_q29_stacked_on_model_b"]
    require(
        w23a["verdict"] == "FAIL_CROSS_MODEL_DOUBLE_COUNTING",
        "CROSS_MODEL_DOUBLE_COUNT",
        f"Unexpected w23a01 verdict: {w23a['verdict']}",
    )
    clean_blk = ndc["clean_model_b_total_after_w23c02_and_m1_rho_11_97"]
    require(
        clean_blk["zero_double_counting_verified"] is True,
        "CROSS_MODEL_DOUBLE_COUNT",
        "zero_double_counting_verified is not True",
    )
    require(
        clean_blk["excludes_unsound_w23a01_model_a_delta"] is True,
        "CROSS_MODEL_DOUBLE_COUNT",
        "excludes_unsound_w23a01_model_a_delta is not True",
    )
    w23c = ndc["w23c02_plus_model_b"]
    require(
        w23c["verdict"] == "PASS_ZERO_DOUBLE_COUNTING",
        "CROSS_MODEL_DOUBLE_COUNT",
        f"Unexpected w23c02 verdict: {w23c['verdict']}",
    )
    w23c_sav = int(w23c["w23c02_q57_on_ceil_S"]) - int(w23c["w22a01_q57_S"])
    require(w23c_sav == int(w23c["w23c02_saving_vs_w22a01_S"]), "ARITH_MISMATCH", "w23c02 saving mismatch")
    mb_plus_w23c = int(w23c["model_b_after_track_b_S"]) + w23c_sav
    require(
        mb_plus_w23c == int(w23c["model_b_plus_w23c02_S"]) == EXPECTED_CLEAN_AFTER_W23C02_S,
        "ARITH_MISMATCH",
        "Model B + W23C-02 baseline mismatch",
    )

    # 6. Prime coverage, disjointness & boundary verification ([11, 15187))
    bands = [
        ("a4_q11_23", a4["audit_q11_97_exact_ab_rho"]["rows_q11_23"], primes_in_range(11, 24)),
        ("a4_q29_97", a4["audit_q11_97_exact_ab_rho"]["rows_q29_97"], primes_in_range(29, 98)),
        ("a1_101_250", a1["rows"], primes_in_range(101, 251)),
        ("a2_251_500", a2["rows"], primes_in_range(251, 501)),
        ("a3_501_1000", a3["rows_500_1000"], primes_in_range(501, 1001)),
        ("a3_1001_2000", a3["rows_1000_2000"], primes_in_range(1001, 2001)),
        ("c1_2001_6000", c1["rows_2000_6000"], primes_in_range(2001, 6001)),
        ("c2_6001_15187", c2["rows_6000_15187"], primes_in_range(6001, 15187)),
    ]
    union_qs = set()
    for name, rows, exp_ps in bands:
        qs = verify_prime_band(rows, exp_ps, name)
        overlap = union_qs & qs
        require(not overlap, "PRIME_OVERLAP", f"Band {name} overlaps prior primes: {sorted(overlap)[:5]}")
        union_qs |= qs

    exp_all = set(primes_in_range(11, 15187))
    require(union_qs == exp_all, "PRIME_COVERAGE_GAP", f"Union size {len(union_qs)} != {len(exp_all)}")
    require(15187 not in union_qs, "COMPOSITE_BOUNDARY", "15187 is composite (exclusive bound) and must not appear")

    # 7. W24A-04 M_1 exact (A,B)-rho audit (incl. q=31, 53, 83 active)
    a4_aud = a4["audit_q11_97_exact_ab_rho"]
    q11_old = sum(int(r["old_stg_S"]) for r in a4_aud["rows_q11_23"])
    q11_new = sum(int(r["new_stg_S"]) for r in a4_aud["rows_q11_23"])
    require(q11_old == int(a4_aud["q11_23_summary"]["old_sum_S"]), "A4_SUM_MISMATCH", "q11_23 old sum mismatch")
    require(q11_new == int(a4_aud["q11_23_summary"]["new_sum_S"]), "A4_SUM_MISMATCH", "q11_23 new sum mismatch")
    require(q11_new - q11_old == int(a4_aud["q11_23_summary"]["saving_S"]), "A4_SUM_MISMATCH", "q11_23 saving mismatch")

    q29_old = 0
    q29_new = 0
    q29_by_q = {}
    for r in a4_aud["rows_q29_97"]:
        q = int(r["q"])
        os_ = int(r["old_stg_S"])
        ns_ = int(r["new_stg_S"])
        sv_ = int(r["saving_S"])
        require(ns_ - os_ == sv_, "A4_ROW_MISMATCH", f"q={q}: saving_S != new - old")
        require(ns_ <= os_, "A4_MONOTONICITY", f"q={q}: new_stg_S > old_stg_S")
        q29_old += os_
        q29_new += ns_
        q29_by_q[q] = r

    for must_active_q in (31, 53, 83):
        r = q29_by_q[must_active_q]
        require(
            r["new_mode"] == "SCARF_RATIONAL_ACTIVE" and int(r["saving_S"]) < 0,
            "M1_RHO_REVERTED",
            f"q={must_active_q} reverted or lost M1 exact (A,B)-rho saving",
        )

    sav_q29_97 = q29_new - q29_old
    require(q29_old == int(a4_aud["q29_97_summary"]["old_sum_S"]), "A4_SUM_MISMATCH", "q29_97 old sum mismatch")
    require(q29_new == int(a4_aud["q29_97_summary"]["new_sum_S"]), "A4_SUM_MISMATCH", "q29_97 new sum mismatch")
    require(sav_q29_97 == int(a4_aud["q29_97_summary"]["saving_S"]), "A4_SUM_MISMATCH", "q29_97 saving mismatch")

    tot_m1_sav = (q11_new - q11_old) + sav_q29_97
    require(tot_m1_sav == int(a4_aud["total_m1_exact_ab_rho_saving_11_97_S"]), "M1_RHO_DROPPED", "total M1 saving mismatch")
    require(tot_m1_sav == EXPECTED_M1_RHO_SAVING_11_97_S, "M1_RHO_DROPPED", "total M1 saving != expected")
    require(
        mb_plus_w23c + tot_m1_sav == int(clean_blk["S"]),
        "CROSS_MODEL_DOUBLE_COUNT",
        "clean_blk.S != mb_plus_w23c + tot_m1_sav",
    )

    # 8. W24A-01 / W24A-02 / W24A-03 sums & monotonicity
    a1_maxrho = sum(int(r["stg_maxrho_hi_S"]) for r in a1["rows"])
    a1_ab = sum(int(r["stg_exact_ab_hi_S"]) for r in a1["rows"])
    for r in a1["rows"]:
        require(int(r["stg_exact_ab_hi_S"]) <= int(r["stg_maxrho_hi_S"]), "A1_MONOTONICITY", f"q={r['q']} regression")
    require(a1_maxrho == int(a1["summary"]["maxrho_hi_S"]), "A1_SUM_MISMATCH", "a1 maxrho sum mismatch")
    require(a1_ab == int(a1["summary"]["exact_ab_hi_S"]), "A1_SUM_MISMATCH", "a1 exact_ab sum mismatch")
    sav_a1 = a1_ab - a1_maxrho
    require(sav_a1 == int(a1["summary"]["delta_exact_ab_minus_maxrho_S"]), "A1_SUM_MISMATCH", "a1 saving mismatch")

    a2_maxrho = sum(int(r["stg_maxrho_hi_S"]) for r in a2["rows"])
    a2_ab = sum(int(r["stg_exact_ab_hi_S"]) for r in a2["rows"])
    for r in a2["rows"]:
        require(int(r["stg_exact_ab_hi_S"]) <= int(r["stg_maxrho_hi_S"]), "A2_MONOTONICITY", f"q={r['q']} regression")
    require(a2_maxrho == int(a2["summary"]["exact_modelb_maxrho_hi_S"]), "A2_SUM_MISMATCH", "a2 maxrho sum mismatch")
    require(a2_ab == int(a2["summary"]["exact_modelb_exact_ab_hi_S"]), "A2_SUM_MISMATCH", "a2 exact_ab sum mismatch")
    sav_a2 = a2_ab - a2_maxrho
    require(sav_a2 == int(a2["summary"]["diff_exact_ab_vs_maxrho_S"]), "A2_SUM_MISMATCH", "a2 saving mismatch")

    a3_500_sav = sum(int(r["saving_ab_vs_maxrho_S"]) for r in a3["rows_500_1000"])
    a3_1000_sav = sum(int(r["saving_ab_vs_maxrho_S"]) for r in a3["rows_1000_2000"])
    require(a3_500_sav == int(a3["summary_500_1000"]["saving_ab_vs_maxrho_S"]), "A3_SUM_MISMATCH", "a3 500..1000 mismatch")
    require(a3_1000_sav == int(a3["summary_1000_2000"]["saving_ab_vs_maxrho_S"]), "A3_SUM_MISMATCH", "a3 1000..2000 mismatch")

    after_track_a = mb_plus_w23c + tot_m1_sav + sav_a1 + sav_a2 + a3_500_sav + a3_1000_sav
    require(after_track_a == EXPECTED_AFTER_TRACK_A_S, "TRACK_A_TOTAL_MISMATCH", f"after_track_a={after_track_a}")

    # 9. W24C-01 (2000, 6000]: exact sign, upper bound C_rho^{(35)}_hi, directed rounding
    c1_add_sav_sum = 0
    for r in c1["rows_2000_6000"]:
        q = int(r["q"])
        H = int(r["dft_H_lo_S"])
        C35_hi = int(r["corr_35_sym_hi_S"])
        Call_hi = int(r["corr_all_sym_hi_S"])
        aff = int(r["aff_save_lo_S"])
        require(0 <= C35_hi <= Call_hi, "INTERVAL_INVALID", f"c1 q={q}: invalid C_rho^(35) bound")
        net_exp = max(0, H - C35_hi - aff)
        require(net_exp == int(r["net_35_lo_S"]), "SIGN_OR_BOUND_ERROR", f"c1 q={q}: net_35_lo_S mismatch")
        save_pre_exp = (net_exp * DELTA_NUM) // DELTA_DEN
        require(save_pre_exp == int(r["save_pre_lo_S"]), "SIGN_OR_BOUND_ERROR", f"c1 q={q}: save_pre_lo_S mismatch")
        q_new_exp = int(r["w19a04_q_final_hi_S"]) - save_pre_exp
        require(q_new_exp == int(r["modelb_q_final_hi_S"]), "SIGN_OR_BOUND_ERROR", f"c1 q={q}: modelb_q_final_hi_S mismatch")
        stg_new_exp = cdiv(q_new_exp * CHARGE_DEN_DEN, CHARGE_DEN_NUM)
        require(stg_new_exp == int(r["modelb_stg_fin_hi_S"]), "CHARGE_MISMATCH", f"c1 q={q}: modelb_stg_fin_hi_S mismatch")
        add_sav = int(r["w23_modelb_stg_fin_hi_S"]) - stg_new_exp
        require(add_sav == int(r["add_save_stg_vs_w23_S"]), "C1_ROW_MISMATCH", f"c1 q={q}: add_save_stg_vs_w23_S mismatch")
        c1_add_sav_sum += add_sav

    require(
        c1_add_sav_sum == int(c1["combined_2000_15187_with_w23_tail"]["add_saving_vs_w23_stg_S"]),
        "C1_SUM_MISMATCH",
        "c1 add_saving_vs_w23_stg_S mismatch",
    )

    # 10. W24C-02 (6000, 15187): interval order (lo <= hi), exact sign, upper bound C_rho^{(35)}_hi
    c2_add_sav_sum = 0
    for r in c2["rows_6000_15187"]:
        q = int(r["q"])
        H = int(r["dft_H_lo_S"])
        Cr_lo = int(r["C_rho_lo_S"])
        Cr_hi = int(r["C_rho_hi_S"])
        C35_lo = int(r["C_rho_35_lo_S"])
        C35_hi = int(r["C_rho_35_hi_S"])
        aff = int(r["aff_save_lo_S"])
        require(0 <= Cr_lo <= Cr_hi, "INTERVAL_INVERSION", f"c2 q={q}: C_rho_lo > C_rho_hi")
        require(0 <= C35_lo <= C35_hi, "INTERVAL_INVERSION", f"c2 q={q}: C_rho_35_lo > C_rho_35_hi")
        require(C35_hi <= Cr_hi, "INTERVAL_INVALID", f"c2 q={q}: C_rho_35_hi > C_rho_hi")
        net_exp = max(0, H - C35_hi - aff)
        require(net_exp == int(r["net_35_lo_new_S"]), "SIGN_OR_BOUND_ERROR", f"c2 q={q}: net_35_lo_new_S mismatch")
        save_pre_exp = (net_exp * DELTA_NUM) // DELTA_DEN
        require(save_pre_exp == int(r["save_pre_lo_new_S"]), "SIGN_OR_BOUND_ERROR", f"c2 q={q}: save_pre_lo_new_S mismatch")
        q_new_exp = int(r["w19a04_q_final_hi_S"]) - save_pre_exp
        require(q_new_exp == int(r["w24c02_q_final_hi_S"]), "SIGN_OR_BOUND_ERROR", f"c2 q={q}: w24c02_q_final_hi_S mismatch")
        stg_new_exp = cdiv(q_new_exp * CHARGE_DEN_DEN, CHARGE_DEN_NUM)
        require(stg_new_exp == int(r["w24c02_stg_fin_hi_S"]), "CHARGE_MISMATCH", f"c2 q={q}: w24c02_stg_fin_hi_S mismatch")
        add_sav = int(r["w23b04_stg_fin_hi_S"]) - stg_new_exp
        require(add_sav == int(r["add_stg_save_vs_w23b04_S"]), "C2_ROW_MISMATCH", f"c2 q={q}: add_stg_save_vs_w23b04_S mismatch")
        c2_add_sav_sum += add_sav

    require(
        c2_add_sav_sum == int(c2["combined_2000_15187"]["add_saving_vs_w23b04_stg_S"]),
        "C2_SUM_MISMATCH",
        "c2 add_saving_vs_w23b04_stg_S mismatch",
    )

    # 11. W24C-03 soundness proof verification
    require(c3["zero_floats"] is True and c3["zero_bare_asserts"] is True, "C3_SOUNDNESS", "c3 flags failed")
    require(c3["local_factor_identity_test"]["status"] == "PASS", "C3_SOUNDNESS", "c3 local factor test failed")
    require(c3["boundary_and_random_tests"]["status"] == "PASS", "C3_SOUNDNESS", "c3 boundary/random test failed")
    require(
        c3["w23b04_and_aff35_audit"]["all_1469_rows_exact_arithmetic_verified"] is True,
        "C3_SOUNDNESS",
        "c3 1469-row check failed",
    )

    # 12. Wave 24 clean Model B baseline verification
    w24_final_S = after_track_a - c1_add_sav_sum - c2_add_sav_sum
    require(w24_final_S == EXPECTED_W24_FINAL_MODEL_B_S, "W24_FINAL_MISMATCH", f"w24_final_S={w24_final_S}")
    require(int(w25_ledger["w24_base_model_b_S"]) == w24_final_S, "W24_BASE_MISMATCH", "ledger w24_base_model_b_S mismatch")

    # 13. Wave 25 Track A: Model B-native 30M replacements (q=29, 31, 37) + 5M parity vs W21A-02
    w25a01 = w25_docs["w25a01"]
    w25a02 = w25_docs["w25a02"]
    w25a03 = w25_docs["w25a03"]

    for key, doc, stats_path in [
        ("w25a01", w25a01, "baseline_5M_modelb_verified"),
        ("w25a02", w25a02, "baseline_5M_verified"),
        ("w25a03", w25a03, "baseline_5M_verified"),
    ]:
        st_got = doc[stats_path]["stats"]
        for field, exp_val in EXPECTED_5M_STATS_W25[key].items():
            require(
                int(st_got[field]) == exp_val,
                "PARITY_5M_REGRESSION",
                f"{key} 5M parity regression on {field}: got {st_got[field]}, expected {exp_val}",
            )

    require(
        w25a02["references"]["W24B03_q31_ModelA_30M"]["direct_plug_in_compatible_with_ModelB"] is False,
        "MODEL_A_PLUGIN_FOR_Q31",
        "W24B-03 must remain flagged direct_plug_in_compatible_with_ModelB=False",
    )

    q29_old_doc = int(w25a01["w24a04_modelb_q29_reference"]["new_stg_S"])
    require(q29_old_doc == int(q29_by_q[29]["new_stg_S"]) == EXPECTED_W25_Q29_OLD_S, "W25A_REF_MISMATCH", "q=29 W24A-04 ref mismatch")
    q29_ip_doc = int(w25a01["extended_30M_modelb"]["bounds_vs_W24A04_ModelB"]["dp1_all_sxs_exact_full_diag_sub_I_p"]["C2_e2_ceil_S"])
    q29_wp_doc = int(w25a01["extended_30M_modelb"]["bounds_vs_W24A04_ModelB"]["dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_1d"]["C2_e2_ceil_S"])
    require(q29_wp_doc > q29_ip_doc, "VQ_EXCESS_OMITTED", "q=29 w_p strictest (1D wholetail) must strictly exceed I_p bound")
    require(q29_ip_doc == EXPECTED_W25_Q29_NEW_IP_S, "W25A_VALUE_MISMATCH", "q=29 I_p mismatch")
    require(q29_wp_doc == EXPECTED_W25_Q29_NEW_WP_S, "W25A_VALUE_MISMATCH", "q=29 w_p mismatch")
    require(q29_ip_doc - q29_old_doc == int(w25a01["verdict"]["best_30M_I_p_delta_S"]), "W25A_DELTA_MISMATCH", "q=29 I_p delta mismatch")
    require(q29_wp_doc - q29_old_doc == int(w25a01["verdict"]["best_30M_multiset_1d_delta_S"]), "W25A_DELTA_MISMATCH", "q=29 w_p delta mismatch")

    q31_old_doc = int(w25a02["references"]["W24A04_q31_ModelB"]["S"])
    require(q31_old_doc == int(q29_by_q[31]["new_stg_S"]) == EXPECTED_W25_Q31_OLD_S, "W25A_REF_MISMATCH", "q=31 W24A-04 ref mismatch")
    q31_ip_doc = int(w25a02["verdict"]["new_q31_ModelB_Ip_S"])
    q31_wp_doc = int(w25a02["verdict"]["new_q31_ModelB_wp_S"])
    require(q31_ip_doc != MODEL_A_W24B03_Q31_30M_S, "MODEL_A_PLUGIN_FOR_Q31", "q=31 used Model A W24B-03 instead of W25A-02")
    require(q31_wp_doc > q31_ip_doc, "VQ_EXCESS_OMITTED", "q=31 w_p multiset must strictly exceed I_p bound")
    require(q31_ip_doc == EXPECTED_W25_Q31_NEW_IP_S, "W25A_VALUE_MISMATCH", "q=31 I_p mismatch")
    require(q31_wp_doc == EXPECTED_W25_Q31_NEW_WP_S, "W25A_VALUE_MISMATCH", "q=31 w_p mismatch")
    require(q31_ip_doc - q31_old_doc == int(w25a02["verdict"]["saving_vs_W24A04_q31_Ip_S"]), "W25A_DELTA_MISMATCH", "q=31 I_p delta mismatch")

    q37_old_doc = int(w25a03["modelb_w24a04_reference"]["q37_contrib_S"])
    require(q37_old_doc == int(q29_by_q[37]["new_stg_S"]) == EXPECTED_W25_Q37_OLD_S, "W25A_REF_MISMATCH", "q=37 W24A-04 ref mismatch")
    q37_ip_doc = int(w25a03["verdict"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["C2_E_e2_ceil_S"])
    q37_wp_doc = int(w25a03["verdict"]["wp_full_head_multiset_D0"]["C2_E_e2_ceil_S"])
    require(q37_wp_doc > q37_ip_doc, "VQ_EXCESS_OMITTED", "q=37 w_p D0 full-head multiset must strictly exceed I_p bound")
    require(int(w25a03["extended_30M"]["vq_head_multiset_excess"]["e2_full_head_multiset_excess_D0"]["exact_S"]) > 0, "VQ_EXCESS_OMITTED", "q=37 D0 v_q excess must be > 0")
    require(q37_ip_doc == EXPECTED_W25_Q37_NEW_IP_S, "W25A_VALUE_MISMATCH", "q=37 I_p mismatch")
    require(q37_wp_doc == EXPECTED_W25_Q37_NEW_WP_D0_S, "W25A_VALUE_MISMATCH", "q=37 w_p D0 mismatch")
    require(q37_ip_doc - q37_old_doc == int(w25a03["verdict"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["exact_delta_vs_W24A04_S"]), "W25A_DELTA_MISMATCH", "q=37 I_p delta mismatch")
    require(q37_wp_doc - q37_old_doc == int(w25a03["verdict"]["wp_full_head_multiset_D0"]["exact_delta_vs_W24A04_S"]), "W25A_DELTA_MISMATCH", "q=37 w_p D0 delta mismatch")

    # 14. Enforce ZERO Model A W25C-01..04 injection into Wave 25 or Wave 26 ledgers
    require(
        len(w25_ledger["extra_model_a_deltas_S"]) == 0,
        "MODEL_A_W25C_INJECTION",
        f"Forbidden Model A W25C delta(s) injected onto Wave 25 Model B: {list(w25_ledger['extra_model_a_deltas_S'].keys())}",
    )
    require(
        len(w26_ledger["extra_model_a_deltas_S"]) == 0,
        "MODEL_A_W25C_INJECTION",
        f"Forbidden Model A W25C delta(s) injected onto Wave 26 Model B: {list(w26_ledger['extra_model_a_deltas_S'].keys())}",
    )

    # 15. Reconcile Wave 25 ledger replacements
    expected_repl_ip = {
        "29": (q29_old_doc, q29_ip_doc, "MODEL_B_NATIVE_W25A01"),
        "31": (q31_old_doc, q31_ip_doc, "MODEL_B_NATIVE_W25A02"),
        "37": (q37_old_doc, q37_ip_doc, "MODEL_B_NATIVE_W25A03"),
    }
    expected_repl_wp = {
        "29": (q29_old_doc, q29_wp_doc, "MODEL_B_NATIVE_W25A01"),
        "31": (q31_old_doc, q31_wp_doc, "MODEL_B_NATIVE_W25A02"),
        "37": (q37_old_doc, q37_wp_doc, "MODEL_B_NATIVE_W25A03"),
    }

    def _check_and_sum_repl_w25(repl_map, exp_map, mode_name):
        require(set(repl_map.keys()) == set(exp_map.keys()), "REPLACEMENT_SET_MISMATCH", f"{mode_name}: keys mismatch")
        delta_sum = 0
        for q_str, (exp_old, exp_new, exp_orig) in exp_map.items():
            entry = repl_map[q_str]
            require(
                entry["model_origin"] == exp_orig,
                "MODEL_A_PLUGIN_FOR_Q31" if q_str == "31" else "PROVENANCE_MISMATCH",
                f"{mode_name} q={q_str}: origin {entry['model_origin']} != {exp_orig}",
            )
            old_v = int(entry["old_w24a04_S"])
            new_v = int(entry["new_w25a_S"])
            del_v = int(entry["delta_S"])
            require(old_v == exp_old, "DOUBLE_SUBTRACTION", f"{mode_name} q={q_str}: old_w24a04_S mismatch ({old_v} != {exp_old})")
            require(new_v == exp_new, "MODEL_A_PLUGIN_FOR_Q31" if q_str == "31" else "W25A_VALUE_MISMATCH", f"{mode_name} q={q_str}: new_w25a_S mismatch ({new_v} != {exp_new})")
            require(new_v - old_v == del_v, "DOUBLE_SUBTRACTION", f"{mode_name} q={q_str}: delta_S != new - old")
            delta_sum += del_v
        return delta_sum

    delta_sum_ip_w25 = _check_and_sum_repl_w25(w25_ledger["replacements_Ip"], expected_repl_ip, "W25_I_p")
    delta_sum_wp_w25 = _check_and_sum_repl_w25(w25_ledger["replacements_wp_strictest"], expected_repl_wp, "W25_w_p_strictest")

    recomputed_w25_ip_S = w24_final_S + delta_sum_ip_w25
    recomputed_w25_wp_S = w24_final_S + delta_sum_wp_w25

    require(
        int(w25_ledger["total_Ip_S"]) == recomputed_w25_ip_S == EXPECTED_W25_FINAL_MODEL_B_IP_S,
        "DOUBLE_SUBTRACTION",
        f"w25_ledger total_Ip_S ({w25_ledger['total_Ip_S']}) != recomputed ({recomputed_w25_ip_S})",
    )
    require(
        int(w25_ledger["total_wp_strictest_S"]) == recomputed_w25_wp_S == EXPECTED_W25_FINAL_MODEL_B_WP_S,
        "DOUBLE_SUBTRACTION",
        f"w25_ledger total_wp_strictest_S ({w25_ledger['total_wp_strictest_S']}) != recomputed ({recomputed_w25_wp_S})",
    )
    require(recomputed_w25_wp_S > recomputed_w25_ip_S, "VQ_EXCESS_OMITTED", "W25 w_p total must strictly exceed I_p total")
    require(recomputed_w25_wp_S < w24_final_S < RELEASE_B0B_S, "RELEASE_COMPARISON", "Wave 25 Model B ordering failed")

    # 16. Track C standalone isolation flags check (W25C-01..04)
    require(w25_docs["w25c03"]["model_label"] == "MODEL_A_ONLY_NOT_STACKABLE_ON_MODEL_B", "TRACK_C_ISOLATION", "w25c03 model_label tampered")
    require(w25_docs["w25c03"]["model_b_w24a04_reference_only"]["stackable_with_this_model_a_run"] is False, "TRACK_C_ISOLATION", "w25c03 stackable flag must be False")
    require(w25_docs["w25c03"]["verdict"]["zero_cross_model_double_counting"] is True, "TRACK_C_ISOLATION", "w25c03 zero_cross_model_double_counting must be True")
    require(w25_docs["w25c04"]["model_isolation"]["zero_cross_model_double_counting"] is True, "TRACK_C_ISOLATION", "w25c04 zero_cross_model_double_counting must be True")

    # 17. Wave 26 5M parity checks against W21A-02 (q=41, 43, 47, 53, 83, 89, 97)
    w26a01 = w26_docs["w26a01"]
    w26a02 = w26_docs["w26a02"]
    w26a03 = w26_docs["w26a03"]
    w26a04 = w26_docs["w26a04"]
    w26b01 = w26_docs["w26b01"]
    w26b02 = w26_docs["w26b02"]
    w26b03 = w26_docs["w26b03"]
    w26b04 = w26_docs["w26b04"]

    w26_5m_sources = [
        (41, w26a01["baseline_5M_modelb_verified"]["stats"]),
        (43, w26a02["baseline_5M_verified"]["stats"]),
        (47, w26a03["baseline_5M_verified"]["stats"]),
        (53, w26a04["baseline_5M_verified"]["stats"]),
        (83, w26b04["results_by_q"]["83"]["baseline_5M_verified"]["stats"]),
        (89, w26b04["results_by_q"]["89"]["baseline_5M_verified"]["stats"]),
        (97, w26b04["results_by_q"]["97"]["baseline_5M_verified"]["stats"]),
    ]
    for q_val, st_got in w26_5m_sources:
        for field, exp_val in EXPECTED_5M_STATS_W26[q_val].items():
            require(
                int(st_got[field]) == exp_val,
                "PARITY_5M_REGRESSION",
                f"w26 q={q_val} 5M parity regression on {field}: got {st_got[field]}, expected {exp_val}",
            )

    # 18. Wave 26 v_q excess strictly positive checks (focus on q=41, q=67, and all 13 primes)
    q41_b = w26a01["extended_30M_modelb"]["bounds_vs_W24A04_ModelB"]
    q41_ip_doc = int(q41_b["dp1_all_sxs_exact_full_diag_sub_I_p"]["C2_e2_ceil_S"])
    q41_wp_doc = int(q41_b["dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_1d_plus_off_dp1"]["C2_e2_ceil_S"])
    require(q41_wp_doc > q41_ip_doc, "VQ_EXCESS_OMITTED", "q=41 w_p (1D wholetail diag+off) must strictly exceed I_p bound")

    q67_s = w26b02["results_by_q"]["67"]["summary_30M"]
    q67_ip_doc = int(q67_s["Ip_ceil_S"])
    q67_wp_doc = int(q67_s["wp_diag_plus_off_ceil_S"])
    require(q67_wp_doc > q67_ip_doc, "VQ_EXCESS_OMITTED", "q=67 w_p (diag+off) must strictly exceed I_p bound")

    # 19. Cross-verify every Wave 26 prime doc value against W24A-04 & W26 ledger
    doc_values_w26 = {
        "41": (q41_ip_doc, q41_wp_doc),
        "43": (int(w26a02["verdict"]["new_q43_ModelB_Ip_S"]), int(w26a02["verdict"]["new_q43_ModelB_wp_S"])),
        "47": (int(w26a03["verdict"]["new_q47_ModelB_Ip_S"]), int(w26a03["verdict"]["new_q47_ModelB_wp_S"])),
        "53": (int(w26a04["verdict"]["new_q53_ModelB_Ip_S"]), int(w26a04["verdict"]["new_q53_ModelB_wp_S"])),
        "59": (int(w26b01["results"]["59"]["verdict"]["new_ModelB_Ip_S"]), int(w26b01["results"]["59"]["verdict"]["new_ModelB_wp_S"])),
        "61": (int(w26b01["results"]["61"]["verdict"]["new_ModelB_Ip_S"]), int(w26b01["results"]["61"]["verdict"]["new_ModelB_wp_S"])),
        "67": (q67_ip_doc, q67_wp_doc),
        "71": (int(w26b02["results_by_q"]["71"]["summary_30M"]["Ip_ceil_S"]), int(w26b02["results_by_q"]["71"]["summary_30M"]["wp_diag_plus_off_ceil_S"])),
        "73": (int(w26b03["results_by_q"]["73"]["summary"]["Ip_30M_S"]), int(w26b03["results_by_q"]["73"]["summary"]["wp_mb_diag_plus_off_dp1_30M_S"])),
        "79": (int(w26b03["results_by_q"]["79"]["summary"]["Ip_30M_S"]), int(w26b03["results_by_q"]["79"]["summary"]["wp_mb_diag_plus_off_dp1_30M_S"])),
        "83": (int(w26b04["results_by_q"]["83"]["summary"]["new_ModelB_30M_Ip_S"]), int(w26b04["results_by_q"]["83"]["summary"]["new_ModelB_30M_wp_S"])),
        "89": (int(w26b04["results_by_q"]["89"]["summary"]["new_ModelB_30M_Ip_S"]), int(w26b04["results_by_q"]["89"]["summary"]["new_ModelB_30M_wp_S"])),
        "97": (int(w26b04["results_by_q"]["97"]["summary"]["new_ModelB_30M_Ip_S"]), int(w26b04["results_by_q"]["97"]["summary"]["new_ModelB_30M_wp_S"])),
    }

    require(w26_ledger["w26b04_wp_scope"] == "diag-only", "DIAG_ONLY_MISLABELED", f"W26B-04 wp_scope must be 'diag-only', got {w26_ledger['w26b04_wp_scope']!r}")

    require(
        int(w26_ledger["w25_base_Ip_S"]) == recomputed_w25_ip_S,
        "W25_BASE_MISMATCH",
        "w26_ledger w25_base_Ip_S mismatch",
    )
    require(
        int(w26_ledger["w25_base_wp_S"]) == recomputed_w25_wp_S,
        "W25_BASE_MISMATCH",
        "w26_ledger w25_base_wp_S mismatch",
    )

    exp_w26_keys = {str(q) for q in W26_PRIMES}
    require(set(w26_ledger["replacements_Ip"].keys()) == exp_w26_keys, "REPLACEMENT_SET_MISMATCH", "W26 I_p keys mismatch")
    require(set(w26_ledger["replacements_wp"].keys()) == exp_w26_keys, "REPLACEMENT_SET_MISMATCH", "W26 w_p keys mismatch")

    delta_sum_ip_w26 = 0
    delta_sum_wp_w26 = 0
    for q_str in sorted(exp_w26_keys, key=int):
        q_int = int(q_str)
        spec = EXPECTED_W26_REPLACEMENTS[q_str]
        exp_old = int(q29_by_q[q_int]["new_stg_S"])
        require(exp_old == spec["old_S"], "W26_REF_MISMATCH", f"q={q_str}: W24A-04 ref mismatch")

        doc_ip, doc_wp = doc_values_w26[q_str]
        require(doc_ip == spec["new_ip_S"], "W26_VALUE_MISMATCH", f"q={q_str}: doc I_p mismatch")
        require(doc_wp == spec["new_wp_S"], "W26_VALUE_MISMATCH", f"q={q_str}: doc w_p mismatch")
        require(doc_wp > doc_ip, "VQ_EXCESS_OMITTED", f"q={q_str}: w_p must strictly exceed I_p")

        e_ip = w26_ledger["replacements_Ip"][q_str]
        e_wp = w26_ledger["replacements_wp"][q_str]

        require(e_ip["model_origin"] == spec["origin"], "PROVENANCE_MISMATCH", f"W26 I_p q={q_str}: bad origin")
        require(e_wp["model_origin"] == spec["origin"], "PROVENANCE_MISMATCH", f"W26 w_p q={q_str}: bad origin")
        require(
            e_wp["wp_scope"] == spec["wp_scope"],
            "DIAG_ONLY_MISLABELED",
            f"W26 w_p q={q_str}: expected wp_scope={spec['wp_scope']!r}, got {e_wp['wp_scope']!r}",
        )

        old_ip = int(e_ip["old_w24a04_S"])
        new_ip = int(e_ip["new_w26_S"])
        del_ip = int(e_ip["delta_S"])
        require(old_ip == exp_old, "DOUBLE_SUBTRACTION", f"W26 I_p q={q_str}: old_w24a04_S mismatch")
        require(new_ip == doc_ip, "W26_VALUE_MISMATCH", f"W26 I_p q={q_str}: new_w26_S mismatch")
        require(new_ip - old_ip == del_ip, "DOUBLE_SUBTRACTION", f"W26 I_p q={q_str}: delta_S != new - old")
        delta_sum_ip_w26 += del_ip

        old_wp = int(e_wp["old_w24a04_S"])
        new_wp = int(e_wp["new_w26_S"])
        del_wp = int(e_wp["delta_S"])
        require(old_wp == exp_old, "DOUBLE_SUBTRACTION", f"W26 w_p q={q_str}: old_w24a04_S mismatch")
        require(new_wp == doc_wp, "W26_VALUE_MISMATCH", f"W26 w_p q={q_str}: new_w26_S mismatch")
        require(new_wp - old_wp == del_wp, "DOUBLE_SUBTRACTION", f"W26 w_p q={q_str}: delta_S != new - old")
        delta_sum_wp_w26 += del_wp

    require(delta_sum_ip_w26 == EXPECTED_W26_DELTA_IP_SUM_S, "W26_DELTA_SUM_MISMATCH", f"W26 delta_Ip={delta_sum_ip_w26}")
    require(delta_sum_wp_w26 == EXPECTED_W26_DELTA_WP_SUM_S, "W26_DELTA_SUM_MISMATCH", f"W26 delta_wp={delta_sum_wp_w26}")

    recomputed_w26_ip_S = recomputed_w25_ip_S + delta_sum_ip_w26
    recomputed_w26_wp_S = recomputed_w25_wp_S + delta_sum_wp_w26

    require(
        int(w26_ledger["total_Ip_S"]) == recomputed_w26_ip_S == EXPECTED_W26_FINAL_MODEL_B_IP_S,
        "DOUBLE_SUBTRACTION",
        f"w26_ledger total_Ip_S ({w26_ledger['total_Ip_S']}) != recomputed ({recomputed_w26_ip_S})",
    )
    require(
        int(w26_ledger["total_wp_S"]) == recomputed_w26_wp_S == EXPECTED_W26_FINAL_MODEL_B_WP_S,
        "DOUBLE_SUBTRACTION",
        f"w26_ledger total_wp_S ({w26_ledger['total_wp_S']}) != recomputed ({recomputed_w26_wp_S})",
    )
    require(recomputed_w26_wp_S > recomputed_w26_ip_S, "VQ_EXCESS_OMITTED", "W26 w_p total must strictly exceed I_p total")
    require(recomputed_w26_wp_S < recomputed_w25_wp_S < w24_final_S < RELEASE_B0B_S, "RELEASE_COMPARISON", "Wave 26 Model B ordering failed")

    return {
        "verdict": "PASS",
        "wave24_sha256_files_verified": len(state["w24_expected_sha"]),
        "wave25_sha256_files_verified": len(state["w25_expected_sha"]),
        "wave26_sha256_files_verified": len(state["w26_expected_sha"]),
        "total_primes_verified": len(union_qs),
        "heavy16_primes_verified": 16,
        "wave24_model_b_S": str(w24_final_S),
        "wave24_model_b_dec6_ceil": fmt_dec6_ceil(w24_final_S),
        "wave25_model_b_Ip_S": str(recomputed_w25_ip_S),
        "wave25_model_b_wp_S": str(recomputed_w25_wp_S),
        "wave26_delta_Ip_S": str(delta_sum_ip_w26),
        "wave26_delta_Ip_dec12": fmt_dec_S(delta_sum_ip_w26, places=12),
        "wave26_delta_wp_S": str(delta_sum_wp_w26),
        "wave26_delta_wp_dec12": fmt_dec_S(delta_sum_wp_w26, places=12),
        "wave26_model_b_Ip_S": str(recomputed_w26_ip_S),
        "wave26_model_b_Ip_dec6_ceil": fmt_dec6_ceil(recomputed_w26_ip_S),
        "wave26_model_b_Ip_dec12": fmt_dec_S(recomputed_w26_ip_S, places=12),
        "wave26_model_b_wp_S": str(recomputed_w26_wp_S),
        "wave26_model_b_wp_dec6_ceil": fmt_dec6_ceil(recomputed_w26_wp_S),
        "wave26_model_b_wp_dec12": fmt_dec_S(recomputed_w26_wp_S, places=12),
        "w26b04_wp_scope": w26_ledger["w26b04_wp_scope"],
        "saving_vs_release_b0b_Ip_S": str(recomputed_w26_ip_S - RELEASE_B0B_S),
        "saving_vs_release_b0b_Ip_dec12": fmt_dec_S(recomputed_w26_ip_S - RELEASE_B0B_S, places=12),
    }




def verify_modelb_w27_release_gate(state):
    """Comprehensive pure-integer release gate for Wave 27 Model B."""
    # First run full Wave 24/25/26 gate verbatim
    w26_res = verify_modelb_w26_release_gate(state)

    # 20. SHA-256 integrity across Wave 27 bundle (21 files)
    verify_sha256_bundle(state["w27_expected_sha"], state["w27_raw_files"], 21, "Wave27")

    w27_docs = state["w27_json"]
    w27_ledger = state["w27_ledger"]

    # 21. Float-free & Pure/Cube isolation checks across Wave 27
    for key, obj in w27_docs.items():
        scan_no_floats(obj, f"w27.{key}")
        scan_no_pure_cube_mix(obj, f"w27.{key}")
    scan_no_floats(w27_ledger, "w27_ledger")
    scan_no_pure_cube_mix(w27_ledger, "w27_ledger")

    # 22. W27A-01 (q=83, 89, 97) off-diag audit verification
    w27a01 = w27_docs["w27a01"]
    agg = w27a01["aggregate_q83_89_97"]
    inc_sum_doc = 0
    for q_str in ("83", "89", "97"):
        r = w27a01["results_by_q"][q_str]
        require(
            r["parity_vs_W26B04"] == "EXACT_BIT_FOR_BIT_MATCH",
            "W27A01_PARITY_MISMATCH",
            f"w27a01 q={q_str} parity != EXACT_BIT_FOR_BIT_MATCH",
        )
        inc_q = int(r["bounds"]["wp_multiset_mb_diag_plus_off_dp1_exact_full_diag_sub"]["increment_vs_W26B04_diag_only_S"])
        require(inc_q > 0, "W27A01_OFFDIAG_SIGN", f"w27a01 q={q_str} off-diag increment must be > 0, got {inc_q}")
        require(
            inc_q == EXPECTED_W27A01_PER_Q_INC_WP_S[q_str],
            "W27A01_OFFDIAG_VALUE",
            f"w27a01 q={q_str} off-diag increment mismatch: {inc_q}",
        )
        require(
            int(w27_ledger["w27a01_per_q_inc_wp_S"][q_str]) == inc_q,
            "W27A01_OFFDIAG_WRONG_PRIME",
            f"w27_ledger q={q_str} off-diag increment mismatch",
        )
        inc_sum_doc += inc_q

    require(
        inc_sum_doc == int(agg["increment_wp_mb_off_vs_W26B04_diag_only_sum_S"]) == EXPECTED_W27A01_OFFDIAG_INC_WP_S,
        "W27A01_OFFDIAG_SUM",
        f"w27a01 aggregate off-diag increment mismatch: {inc_sum_doc}",
    )
    ledger_inc = int(w27_ledger["w27a01_offdiag_increment_wp_S"])
    require(ledger_inc > 0, "W27A01_OFFDIAG_SIGN", f"w27_ledger off-diag increment must be > 0, got {ledger_inc}")
    require(
        ledger_inc == EXPECTED_W27A01_OFFDIAG_INC_WP_S,
        "W27A01_OFFDIAG_OMITTED",
        f"w27_ledger off-diag increment ({ledger_inc}) != expected ({EXPECTED_W27A01_OFFDIAG_INC_WP_S})",
    )
    w26_wp_plus_offdiag = int(w26_res["wave26_model_b_wp_S"]) + ledger_inc
    require(
        w26_wp_plus_offdiag == EXPECTED_W26_WITH_W27A01_WP_S,
        "W27A01_BASE_MISMATCH",
        f"W26 w_p + W27A-01 mismatch: {w26_wp_plus_offdiag}",
    )

    # 23. Track B [101, 250] DMAX metadata, prime coverage, NO-GO exclusion & PASS-only sums
    for key, exp_dmax in EXPECTED_W27B_DMAX.items():
        got_dmax = int(w27_docs[key]["parameters"]["dmax"])
        require(got_dmax == exp_dmax, "DMAX_TAMPER", f"{key}: dmax={got_dmax} != {exp_dmax}")

    require(
        len(w27_ledger["track_b_nogo_applied_primes"]) == 0,
        "TRACK_B_NOGO_APPLIED",
        f"NO-GO prime(s) accidentally applied in Track B: {w27_ledger['track_b_nogo_applied_primes']}",
    )

    union_tb = set()
    for key, exp_ps in EXPECTED_W27B_BAND_PRIMES.items():
        qs = verify_prime_band(w27_docs[key]["rows"], exp_ps, key)
        overlap = union_tb & qs
        require(not overlap, "PRIME_OVERLAP", f"Track B {key} overlaps prior primes: {sorted(overlap)}")
        union_tb |= qs
    require(union_tb == set(primes_in_range(101, 251)), "PRIME_COVERAGE_GAP", "Track B union != primes in [101, 250]")

    tb_ip_b1 = 0
    tb_wp_b1 = 0
    for r in w27_docs["w27b01"]["rows"]:
        di = int(r["delta_Ip_S"])
        dw = int(r["delta_wp_S"])
        require(r["status_Ip"] == "PASS" and r["status_wp"] == "PASS", "TRACK_B_STATUS", f"w27b01 q={r['q']} not PASS")
        require(di < 0 and dw < 0, "TRACK_B_DELTA_SIGN", f"w27b01 q={r['q']} PASS delta must be < 0")
        require(int(r["new_Ip_S"]) - int(r["w24a01_stg_exact_ab_hi_S"]) == di, "TRACK_B_ROW_ARITH", f"w27b01 q={r['q']} Ip arith")
        require(int(r["new_wp_S"]) - int(r["w24a01_stg_exact_ab_hi_S"]) == dw, "TRACK_B_ROW_ARITH", f"w27b01 q={r['q']} wp arith")
        tb_ip_b1 += di
        tb_wp_b1 += dw

    tb_ip_b2 = 0
    tb_wp_b2 = 0
    for r in w27_docs["w27b02"]["rows"]:
        q = int(r["q"])
        comp = r["comparison"]
        di = int(comp["delta_Ip_S"])
        dw = int(comp["delta_wp_S"])
        if q in W27B_NO_GO_PRIMES:
            require(comp["status_Ip"] == "NO-GO" and comp["status_wp"] == "NO-GO", "TRACK_B_NOGO_APPLIED", f"w27b02 q={q} must be NO-GO")
            require(di > 0 and dw > 0, "TRACK_B_NOGO_SIGN", f"w27b02 NO-GO q={q} must have positive delta")
        else:
            require(comp["status_Ip"] == "PASS" and comp["status_wp"] == "PASS", "TRACK_B_STATUS", f"w27b02 q={q} not PASS")
            require(di < 0 and dw < 0, "TRACK_B_DELTA_SIGN", f"w27b02 q={q} PASS delta must be < 0")
            tb_ip_b2 += di
            tb_wp_b2 += dw

    tb_ip_b3 = 0
    tb_wp_b3 = 0
    for r in w27_docs["w27b03"]["rows"]:
        di = int(r["delta_Ip_S"])
        dw = int(r["delta_wp_S"])
        require(r["verdict_Ip"] == "PASS" and r["verdict_wp"] == "PASS", "TRACK_B_STATUS", f"w27b03 q={r['q']} not PASS")
        require(di < 0 and dw < 0, "TRACK_B_DELTA_SIGN", f"w27b03 q={r['q']} PASS delta must be < 0")
        tb_ip_b3 += di
        tb_wp_b3 += dw

    tb_ip_b4 = 0
    tb_wp_b4 = 0
    for r in w27_docs["w27b04"]["rows"]:
        di = int(r["delta_S"])
        wp_blk = r["e2_bounds"]["wp_multiset_dp1_exact_full_diag_sub"]
        dw = int(wp_blk["delta_vs_W24A01_S"])
        require(r["status"] == "PASS" and wp_blk["status"] == "PASS", "TRACK_B_STATUS", f"w27b04 q={r['q']} not PASS")
        require(di < 0 and dw < 0, "TRACK_B_DELTA_SIGN", f"w27b04 q={r['q']} PASS delta must be < 0")
        tb_ip_b4 += di
        tb_wp_b4 += dw

    tb_ip_sum = tb_ip_b1 + tb_ip_b2 + tb_ip_b3 + tb_ip_b4
    tb_wp_sum = tb_wp_b1 + tb_wp_b2 + tb_wp_b3 + tb_wp_b4
    require(tb_ip_sum == int(w27_ledger["track_b_delta_Ip_S"]) == EXPECTED_W27B_DELTA_IP_SUM_S, "TRACK_B_SUM_MISMATCH", f"Track B Ip sum={tb_ip_sum}")
    require(tb_wp_sum == int(w27_ledger["track_b_delta_wp_S"]) == EXPECTED_W27B_DELTA_WP_SUM_S, "TRACK_B_SUM_MISMATCH", f"Track B wp sum={tb_wp_sum}")

    # 24. Track C DMAX metadata & 30M -> 100M marginal savings (zero double-subtraction, no w_p/I_p swap)
    for key, (field, exp_dmax) in EXPECTED_W27C_DMAX.items():
        got_dmax = int(w27_docs[key]["parameters"][field])
        require(got_dmax == exp_dmax, "DMAX_TAMPER", f"{key}: {field}={got_dmax} != {exp_dmax}")

    c1_doc = w27_docs["w27c01"]
    c2_doc = w27_docs["w27c02"]
    c3_doc = w27_docs["w27c03"]
    doc_tc_ip = {
        "29": int(c1_doc["verdict"]["marginal_saving_I_p_vs_30M_S"]),
        "31": int(c2_doc["verdict"]["saving_vs_W25A02_30M_Ip_S"]),
        "37": int(c3_doc["results"]["37"]["marginal_saving_vs_30M"]["Ip_100M"]["delta_S"]),
        "41": int(c3_doc["results"]["41"]["marginal_saving_vs_30M"]["Ip_100M"]["delta_S"]),
    }
    doc_tc_wp = {
        "29": int(c1_doc["verdict"]["marginal_saving_w_p_1d_vs_30M_S"]),
        "31": int(c2_doc["verdict"]["saving_vs_W25A02_30M_wp_S"]),
        "37": int(c3_doc["results"]["37"]["marginal_saving_vs_30M"]["wp_full_head_D0_100M"]["delta_S"]),
        "41": int(c3_doc["results"]["41"]["marginal_saving_vs_30M"]["wp_head_2d_dp1_100M"]["delta_S"]),
    }

    tc_ip_sum = 0
    tc_wp_sum = 0
    for q_str in ("29", "31", "37", "41"):
        got_ip = int(w27_ledger["track_c_marginal_Ip_S"][q_str])
        got_wp = int(w27_ledger["track_c_marginal_wp_S"][q_str])
        require(got_ip == doc_tc_ip[q_str] == EXPECTED_W27C_MARGINAL_IP_S[q_str], "TRACK_C_DOUBLE_SUB_OR_MISMATCH", f"Track C Ip q={q_str} mismatch: {got_ip}")
        require(got_wp == doc_tc_wp[q_str] == EXPECTED_W27C_MARGINAL_WP_S[q_str], "TRACK_C_WP_IP_SUBSTITUTION", f"Track C wp q={q_str} mismatch: {got_wp}")
        require(got_wp != got_ip, "TRACK_C_WP_IP_SUBSTITUTION", f"Track C q={q_str}: w_p marginal delta must not equal I_p delta")
        tc_ip_sum += got_ip
        tc_wp_sum += got_wp

    require(tc_ip_sum == int(w27_ledger["track_c_delta_Ip_S"]) == EXPECTED_W27C_DELTA_IP_SUM_S, "TRACK_C_SUM_MISMATCH", f"Track C Ip sum={tc_ip_sum}")
    require(tc_wp_sum == int(w27_ledger["track_c_delta_wp_S"]) == EXPECTED_W27C_DELTA_WP_SUM_S, "TRACK_C_SUM_MISMATCH", f"Track C wp sum={tc_wp_sum}")

    # 25. Final Wave 27 reconciliation & RELEASE B0b delta check
    recomputed_w27_ip = int(w26_res["wave26_model_b_Ip_S"]) + tb_ip_sum + tc_ip_sum
    recomputed_w27_wp = w26_wp_plus_offdiag + tb_wp_sum + tc_wp_sum

    require(
        int(w27_ledger["total_Ip_S"]) == recomputed_w27_ip == EXPECTED_W27_FINAL_MODEL_B_IP_S,
        "W27_TOTAL_MISMATCH",
        f"w27_ledger total_Ip_S ({w27_ledger['total_Ip_S']}) != recomputed ({recomputed_w27_ip})",
    )
    require(
        int(w27_ledger["total_wp_S"]) == recomputed_w27_wp == EXPECTED_W27_FINAL_MODEL_B_WP_S,
        "W27_TOTAL_MISMATCH",
        f"w27_ledger total_wp_S ({w27_ledger['total_wp_S']}) != recomputed ({recomputed_w27_wp})",
    )
    require(recomputed_w27_wp > recomputed_w27_ip, "VQ_EXCESS_OMITTED", "W27 w_p must strictly exceed I_p")
    require(recomputed_w27_wp < int(w26_res["wave26_model_b_wp_S"]) < RELEASE_B0B_S, "RELEASE_COMPARISON", "W27 ordering failed")

    exp_rel_ip = recomputed_w27_ip - RELEASE_B0B_S
    exp_rel_wp = recomputed_w27_wp - RELEASE_B0B_S
    require(
        int(w27_ledger["release_b0b_S"]) == RELEASE_B0B_S
        and int(w27_ledger["saving_vs_release_b0b_Ip_S"]) == exp_rel_ip == EXPECTED_W27_SAVING_VS_RELEASE_B0B_IP_S
        and int(w27_ledger["saving_vs_release_b0b_wp_S"]) == exp_rel_wp == EXPECTED_W27_SAVING_VS_RELEASE_B0B_WP_S,
        "RELEASE_B0B_DELTA_MISMATCH",
        "RELEASE B0b delta mismatch in w27_ledger",
    )

    return {
        "verdict": "PASS",
        "wave24_sha256_files_verified": w26_res["wave24_sha256_files_verified"],
        "wave25_sha256_files_verified": w26_res["wave25_sha256_files_verified"],
        "wave26_sha256_files_verified": w26_res["wave26_sha256_files_verified"],
        "wave27_sha256_files_verified": len(state["w27_expected_sha"]),
        "total_primes_verified": w26_res["total_primes_verified"],
        "track_b_primes_verified": len(union_tb),
        "wave26_with_w27a01_wp_S": str(w26_wp_plus_offdiag),
        "track_b_delta_Ip_S": str(tb_ip_sum),
        "track_b_delta_wp_S": str(tb_wp_sum),
        "track_c_delta_Ip_S": str(tc_ip_sum),
        "track_c_delta_wp_S": str(tc_wp_sum),
        "wave27_model_b_Ip_S": str(recomputed_w27_ip),
        "wave27_model_b_Ip_dec6_ceil": fmt_dec6_ceil(recomputed_w27_ip),
        "wave27_model_b_Ip_dec12": fmt_dec_S(recomputed_w27_ip, places=12),
        "wave27_model_b_wp_S": str(recomputed_w27_wp),
        "wave27_model_b_wp_dec6_ceil": fmt_dec6_ceil(recomputed_w27_wp),
        "wave27_model_b_wp_dec12": fmt_dec_S(recomputed_w27_wp, places=12),
        "saving_vs_release_b0b_Ip_S": str(exp_rel_ip),
        "saving_vs_release_b0b_Ip_dec12": fmt_dec_S(exp_rel_ip, places=12),
        "saving_vs_release_b0b_wp_S": str(exp_rel_wp),
        "saving_vs_release_b0b_wp_dec12": fmt_dec_S(exp_rel_wp, places=12),
    }


def _recompute_c2_row_with_net(r, net_val):
    save_pre = (net_val * DELTA_NUM) // DELTA_DEN
    q_new = int(r["w19a04_q_final_hi_S"]) - save_pre
    stg_new = cdiv(q_new * CHARGE_DEN_DEN, CHARGE_DEN_NUM)
    r["net_35_lo_new_S"] = str(net_val)
    r["save_pre_lo_new_S"] = str(save_pre)
    r["w24c02_q_final_hi_S"] = str(q_new)
    r["w24c02_stg_fin_hi_S"] = str(stg_new)
    r["add_stg_save_vs_w23b04_S"] = str(int(r["w23b04_stg_fin_hi_S"]) - stg_new)


def _recompute_c1_row_with_net(r, net_val):
    save_pre = (net_val * DELTA_NUM) // DELTA_DEN
    q_new = int(r["w19a04_q_final_hi_S"]) - save_pre
    stg_new = cdiv(q_new * CHARGE_DEN_DEN, CHARGE_DEN_NUM)
    r["net_35_lo_S"] = str(net_val)
    r["save_pre_lo_S"] = str(save_pre)
    r["modelb_q_final_hi_S"] = str(q_new)
    r["modelb_stg_fin_hi_S"] = str(stg_new)
    r["add_save_stg_vs_w23_S"] = str(int(r["w23_modelb_stg_fin_hi_S"]) - stg_new)


def build_mutations():
    # --- Core Wave 24 mutations (MUT-01..MUT-24, W25B-02 parity) ---
    def mut01_inject_w23a01_delta(st):
        blk = st["w24_json"]["a4"]["non_double_counting_audit"]["clean_model_b_total_after_w23c02_and_m1_rho_11_97"]
        blk["S"] = str(int(blk["S"]) + EXPECTED_W23A01_MINUS_W20A02_S)

    def mut02_excludes_flag_false(st):
        blk = st["w24_json"]["a4"]["non_double_counting_audit"]["clean_model_b_total_after_w23c02_and_m1_rho_11_97"]
        blk["excludes_unsound_w23a01_model_a_delta"] = False

    def mut03_w23a01_verdict_pass(st):
        st["w24_json"]["a4"]["non_double_counting_audit"]["w23a01_q29_stacked_on_model_b"]["verdict"] = "PASS"

    def mut04_c2_sign_flip(st):
        c2 = st["w24_json"]["c2"]
        r = c2["rows_6000_15187"][0]
        net_bad = int(r["dft_H_lo_S"]) + int(r["C_rho_35_hi_S"]) - int(r["aff_save_lo_S"])
        _recompute_c2_row_with_net(r, net_bad)
        c2["combined_2000_15187"]["add_saving_vs_w23b04_stg_S"] = str(
            sum(int(x["add_stg_save_vs_w23b04_S"]) for x in c2["rows_6000_15187"])
        )

    def mut05_c2_lower_bound_sub(st):
        c2 = st["w24_json"]["c2"]
        r = c2["rows_6000_15187"][0]
        net_bad = max(0, int(r["dft_H_lo_S"]) - int(r["C_rho_35_lo_S"]) - int(r["aff_save_lo_S"]))
        _recompute_c2_row_with_net(r, net_bad)
        c2["combined_2000_15187"]["add_saving_vs_w23b04_stg_S"] = str(
            sum(int(x["add_stg_save_vs_w23b04_S"]) for x in c2["rows_6000_15187"])
        )

    def mut06_c1_sign_flip(st):
        c1 = st["w24_json"]["c1"]
        r = c1["rows_2000_6000"][0]
        net_bad = int(r["dft_H_lo_S"]) + int(r["corr_35_sym_hi_S"]) - int(r["aff_save_lo_S"])
        _recompute_c1_row_with_net(r, net_bad)
        c1["combined_2000_15187_with_w23_tail"]["add_saving_vs_w23_stg_S"] = str(
            sum(int(x["add_save_stg_vs_w23_S"]) for x in c1["rows_2000_6000"])
        )

    def mut07_drop_m1_exact_rho(st):
        st["w24_json"]["a4"]["audit_q11_97_exact_ab_rho"]["total_m1_exact_ab_rho_saving_11_97_S"] = "0"

    def _revert_q_in_a4(st, target_q):
        aud = st["w24_json"]["a4"]["audit_q11_97_exact_ab_rho"]
        for r in aud["rows_q29_97"]:
            if int(r["q"]) == target_q:
                r["new_mode"] = "BBMST_CLAMP_MU_GE_STAR"
                r["new_stg_S"] = r["old_stg_S"]
                r["saving_S"] = "0"
                break
        new_sum = sum(int(r["new_stg_S"]) for r in aud["rows_q29_97"])
        old_sum = sum(int(r["old_stg_S"]) for r in aud["rows_q29_97"])
        aud["q29_97_summary"]["new_sum_S"] = str(new_sum)
        aud["q29_97_summary"]["saving_S"] = str(new_sum - old_sum)
        aud["total_m1_exact_ab_rho_saving_11_97_S"] = str(new_sum - old_sum)

    def mut08_revert_q31(st):
        _revert_q_in_a4(st, 31)

    def mut09_revert_q53(st):
        _revert_q_in_a4(st, 53)

    def mut10_revert_q83(st):
        _revert_q_in_a4(st, 83)

    def mut11_omit_q29(st):
        rows = st["w24_json"]["a4"]["audit_q11_97_exact_ab_rho"]["rows_q29_97"]
        st["w24_json"]["a4"]["audit_q11_97_exact_ab_rho"]["rows_q29_97"] = [r for r in rows if int(r["q"]) != 29]

    def mut12_dup_q97(st):
        rows = st["w24_json"]["a4"]["audit_q11_97_exact_ab_rho"]["rows_q29_97"]
        rows.append(deepcopy([r for r in rows if int(r["q"]) == 97][0]))

    def mut13_omit_q101(st):
        rows = st["w24_json"]["a1"]["rows"]
        st["w24_json"]["a1"]["rows"] = [r for r in rows if int(r["q"]) != 101]

    def mut14_dup_q251(st):
        rows = st["w24_json"]["a2"]["rows"]
        rows.append(deepcopy([r for r in rows if int(r["q"]) == 251][0]))

    def mut15_omit_q503(st):
        rows = st["w24_json"]["a3"]["rows_500_1000"]
        st["w24_json"]["a3"]["rows_500_1000"] = [r for r in rows if int(r["q"]) != 503]

    def mut16_omit_q1009(st):
        rows = st["w24_json"]["a3"]["rows_1000_2000"]
        st["w24_json"]["a3"]["rows_1000_2000"] = [r for r in rows if int(r["q"]) != 1009]

    def mut17_dup_q2003(st):
        rows = st["w24_json"]["c1"]["rows_2000_6000"]
        rows.append(deepcopy([r for r in rows if int(r["q"]) == 2003][0]))

    def mut18_omit_q6007(st):
        rows = st["w24_json"]["c2"]["rows_6000_15187"]
        st["w24_json"]["c2"]["rows_6000_15187"] = [r for r in rows if int(r["q"]) != 6007]

    def mut19_wrong_scale_S(st):
        st["w24_json"]["a4"]["scale_S"] = str(10 ** 23)

    def mut20_float_contamination(st):
        st["w24_json"]["a1"]["summary"]["injected_float"] = json.loads("0.030193")

    def mut21_sha256_tamper_w24(st):
        fname = W24_JSON_FILES["c2"]
        b = bytearray(st["w24_raw_files"][fname])
        b[-1] = b[-1] ^ 0x01
        st["w24_raw_files"][fname] = bytes(b)

    def mut22_pure_cube_mix(st):
        st["w24_json"]["a4"]["cube_225k_p37"] = {"LB": 8841, "mixed_with_model_b": True}

    def mut23_invert_c35_interval(st):
        r = st["w24_json"]["c2"]["rows_6000_15187"][0]
        r["C_rho_35_lo_S"], r["C_rho_35_hi_S"] = r["C_rho_35_hi_S"], r["C_rho_35_lo_S"]

    def mut24_invert_crho_interval(st):
        r = st["w24_json"]["c2"]["rows_6000_15187"][0]
        r["C_rho_lo_S"], r["C_rho_hi_S"] = r["C_rho_hi_S"], r["C_rho_lo_S"]

    # --- Wave 25 mutations (MUT-25..MUT-36, W26C-02 parity) ---
    def _inject_w25c_delta(st, q):
        d = MODEL_A_W25C_DELTAS_S[q]
        st["w25_ledger"]["extra_model_a_deltas_S"][str(q)] = str(d)
        st["w25_ledger"]["total_Ip_S"] = str(int(st["w25_ledger"]["total_Ip_S"]) + d)

    def mut25_inject_w25c01_q41(st):
        _inject_w25c_delta(st, 41)

    def mut26_inject_w25c02_q43(st):
        _inject_w25c_delta(st, 43)

    def mut27_inject_w25c03_q47(st):
        _inject_w25c_delta(st, 47)

    def mut28_inject_w25c04_q53(st):
        _inject_w25c_delta(st, 53)

    def _double_subtract_w25_q(st, q_str, extra_delta):
        st["w25_ledger"]["total_Ip_S"] = str(int(st["w25_ledger"]["total_Ip_S"]) + extra_delta)
        st["w25_ledger"]["replacements_Ip"][q_str]["delta_S"] = str(
            int(st["w25_ledger"]["replacements_Ip"][q_str]["delta_S"]) + extra_delta
        )

    def mut29_double_sub_q29(st):
        _double_subtract_w25_q(st, "29", EXPECTED_W25_Q29_DELTA_IP_S)

    def mut30_double_sub_q31(st):
        _double_subtract_w25_q(st, "31", EXPECTED_W25_Q31_DELTA_IP_S)

    def mut31_double_sub_q37(st):
        _double_subtract_w25_q(st, "37", EXPECTED_W25_Q37_DELTA_IP_S)

    def mut32_plugin_w24b03_for_q31(st):
        entry = st["w25_ledger"]["replacements_Ip"]["31"]
        entry["new_w25a_S"] = str(MODEL_A_W24B03_Q31_30M_S)
        entry["delta_S"] = str(MODEL_A_W24B03_Q31_30M_S - EXPECTED_W25_Q31_OLD_S)
        entry["model_origin"] = "MODEL_A_W24B03"
        st["w25_ledger"]["total_Ip_S"] = str(
            EXPECTED_W25_FINAL_MODEL_B_IP_S - EXPECTED_W25_Q31_NEW_IP_S + MODEL_A_W24B03_Q31_30M_S
        )

    def mut33_omit_vq_excess_q37_wp(st):
        doc = st["w25_json"]["w25a03"]
        ip_val = doc["verdict"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["C2_E_e2_ceil_S"]
        doc["verdict"]["wp_full_head_multiset_D0"]["C2_E_e2_ceil_S"] = ip_val
        doc["extended_30M"]["vq_head_multiset_excess"]["e2_full_head_multiset_excess_D0"]["exact_S"] = "0"

    def mut34_omit_vq_excess_q29_wp(st):
        doc = st["w25_json"]["w25a01"]
        b = doc["extended_30M_modelb"]["bounds_vs_W24A04_ModelB"]
        b["dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_1d"]["C2_e2_ceil_S"] = b["dp1_all_sxs_exact_full_diag_sub_I_p"]["C2_e2_ceil_S"]

    def mut35_5m_parity_regression_w21a02(st):
        st["w25_json"]["w25a02"]["baseline_5M_verified"]["stats"]["n_surv"] += 1

    def mut36_sha256_tamper_w25(st):
        fname = W25_JSON_FILES["w25a02"]
        b = bytearray(st["w25_raw_files"][fname])
        b[-1] = b[-1] ^ 0x01
        st["w25_raw_files"][fname] = bytes(b)

    # --- New Wave 26 mutations (MUT-37..MUT-56) ---
    def _make_w26_double_sub(q_str):
        def _fn(st):
            spec = EXPECTED_W26_REPLACEMENTS[q_str]
            extra_delta = spec["new_ip_S"] - spec["old_S"]
            st["w26_ledger"]["total_Ip_S"] = str(int(st["w26_ledger"]["total_Ip_S"]) + extra_delta)
            st["w26_ledger"]["replacements_Ip"][q_str]["delta_S"] = str(
                int(st["w26_ledger"]["replacements_Ip"][q_str]["delta_S"]) + extra_delta
            )
        return _fn

    def mut50_5m_parity_regression_q41(st):
        st["w26_json"]["w26a01"]["baseline_5M_modelb_verified"]["stats"]["n_surv"] += 1

    def mut51_5m_parity_regression_q53(st):
        st["w26_json"]["w26a04"]["baseline_5M_verified"]["stats"]["n_surv"] += 1

    def mut52_5m_parity_regression_q83(st):
        st["w26_json"]["w26b04"]["results_by_q"]["83"]["baseline_5M_verified"]["stats"]["n_surv"] += 1

    def mut53_omit_vq_excess_q41_wp(st):
        b = st["w26_json"]["w26a01"]["extended_30M_modelb"]["bounds_vs_W24A04_ModelB"]
        b["dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_1d_plus_off_dp1"]["C2_e2_ceil_S"] = (
            b["dp1_all_sxs_exact_full_diag_sub_I_p"]["C2_e2_ceil_S"]
        )

    def mut54_omit_vq_excess_q67_wp(st):
        s = st["w26_json"]["w26b02"]["results_by_q"]["67"]["summary_30M"]
        s["wp_diag_plus_off_ceil_S"] = s["Ip_ceil_S"]

    def mut55_mislabel_w26b04_diag_only_as_diag_plus_off(st):
        st["w26_ledger"]["w26b04_wp_scope"] = "diag+off"
        for q_str in ("83", "89", "97"):
            st["w26_ledger"]["replacements_wp"][q_str]["wp_scope"] = "diag+off"

    def mut56_sha256_tamper_w26(st):
        fname = W26_JSON_FILES["w26b04"]
        b = bytearray(st["w26_raw_files"][fname])
        b[-1] = b[-1] ^ 0x01
        st["w26_raw_files"][fname] = bytes(b)

    muts = [
        ("MUT-01", "cross_model_double_count", "Inject W23A-01 - W20A-02 delta onto Wave 24 Model B total", mut01_inject_w23a01_delta),
        ("MUT-02", "cross_model_double_count", "Flip excludes_unsound_w23a01_model_a_delta to False", mut02_excludes_flag_false),
        ("MUT-03", "cross_model_double_count", "Flip w23a01_q29_stacked_on_model_b verdict to PASS", mut03_w23a01_verdict_pass),
        ("MUT-04", "sign_flip_c35", "Sign-flip -delta*C_rho^(35) to +delta*C_rho^(35) on w24c02 q=6007", mut04_c2_sign_flip),
        ("MUT-05", "lower_bound_sub_c35", "Substitute C_rho_35_lo for C_rho_35_hi on w24c02 q=6007", mut05_c2_lower_bound_sub),
        ("MUT-06", "sign_flip_c35", "Sign-flip -delta*C_rho^(35) to +delta*C_rho^(35) on w24c01 q=2003", mut06_c1_sign_flip),
        ("MUT-07", "m1_rho_drop", "Drop M_1 exact (A,B)-rho saving to 0", mut07_drop_m1_exact_rho),
        ("MUT-08", "m1_rho_revert", "Revert q=31 from SCARF_RATIONAL_ACTIVE to BBMST clamp", mut08_revert_q31),
        ("MUT-09", "m1_rho_revert", "Revert q=53 from SCARF_RATIONAL_ACTIVE to BBMST clamp", mut09_revert_q53),
        ("MUT-10", "m1_rho_revert", "Revert q=83 from SCARF_RATIONAL_ACTIVE to BBMST clamp", mut10_revert_q83),
        ("MUT-11", "boundary_prime", "Omit boundary prime q=29 from w24a04", mut11_omit_q29),
        ("MUT-12", "boundary_prime", "Duplicate boundary prime q=97 in w24a04", mut12_dup_q97),
        ("MUT-13", "boundary_prime", "Omit boundary prime q=101 from w24a01", mut13_omit_q101),
        ("MUT-14", "boundary_prime", "Duplicate boundary prime q=251 in w24a02", mut14_dup_q251),
        ("MUT-15", "boundary_prime", "Omit boundary prime q=503 from w24a03 (500,1000]", mut15_omit_q503),
        ("MUT-16", "boundary_prime", "Omit boundary prime q=1009 from w24a03 (1000,2000]", mut16_omit_q1009),
        ("MUT-17", "boundary_prime", "Duplicate boundary prime q=2003 in w24c01", mut17_dup_q2003),
        ("MUT-18", "boundary_prime", "Omit boundary prime q=6007 from w24c02", mut18_omit_q6007),
        ("MUT-19", "scale_factor", "Corrupt scale_S from 10^24 to 10^23 in w24a04", mut19_wrong_scale_S),
        ("MUT-20", "float_contamination", "Inject float value into serialized w24a01 payload", mut20_float_contamination),
        ("MUT-21", "sha256_tamper", "Flip 1 bit in Wave 24 w24c02 raw JSON bytes", mut21_sha256_tamper_w24),
        ("MUT-22", "pure_cube_mix", "Inject cube_225k_p37 record into w24a04 Model B ledger", mut22_pure_cube_mix),
        ("MUT-23", "interval_inversion", "Invert C_rho^(35) interval (lo > hi) on w24c02 q=6007", mut23_invert_c35_interval),
        ("MUT-24", "interval_inversion", "Invert full C_rho interval (lo > hi) on w24c02 q=6007", mut24_invert_crho_interval),
        ("MUT-25", "w25c_model_a_injection", "Inject Model A W25C-01 (q=41) delta directly onto Model B", mut25_inject_w25c01_q41),
        ("MUT-26", "w25c_model_a_injection", "Inject Model A W25C-02 (q=43) delta directly onto Model B", mut26_inject_w25c02_q43),
        ("MUT-27", "w25c_model_a_injection", "Inject Model A W25C-03 (q=47) delta directly onto Model B", mut27_inject_w25c03_q47),
        ("MUT-28", "w25c_model_a_injection", "Inject Model A W25C-04 (q=53) delta directly onto Model B", mut28_inject_w25c04_q53),
        ("MUT-29", "double_subtraction", "Double-subtract q=29 (apply W25A-01 saving while keeping W24A-04)", mut29_double_sub_q29),
        ("MUT-30", "double_subtraction", "Double-subtract q=31 (apply W25A-02 saving while keeping W24A-04)", mut30_double_sub_q31),
        ("MUT-31", "double_subtraction", "Double-subtract q=37 (apply W25A-03 saving while keeping W24A-04)", mut31_double_sub_q37),
        ("MUT-32", "model_a_plugin_q31", "Plug Model A W24B-03 (0.018819) directly for q=31 instead of W25A-02", mut32_plugin_w24b03_for_q31),
        ("MUT-33", "vq_excess_omitted", "Omit v_q excess on w_p strictest D0 mode for q=37 (w25a03)", mut33_omit_vq_excess_q37_wp),
        ("MUT-34", "vq_excess_omitted", "Omit v_q excess on w_p strictest 1D wholetail mode for q=29 (w25a01)", mut34_omit_vq_excess_q29_wp),
        ("MUT-35", "parity_5m_regression", "5M parity regression against W21A-02 on q=31 (n_surv + 1)", mut35_5m_parity_regression_w21a02),
        ("MUT-36", "sha256_tamper", "Flip 1 bit in Wave 25 w25a02 raw JSON bytes", mut36_sha256_tamper_w25),
    ]

    for idx, q_int in enumerate(W26_PRIMES, start=37):
        q_str = str(q_int)
        muts.append((
            f"MUT-{idx:02d}",
            "w26_double_subtraction",
            f"Double-subtract q={q_str} (apply Wave 26 saving while keeping W24A-04)",
            _make_w26_double_sub(q_str),
        ))

    muts.extend([
        ("MUT-50", "w26_parity_5m_regression", "5M parity regression against W21A-02 on q=41 (w26a01 n_surv + 1)", mut50_5m_parity_regression_q41),
        ("MUT-51", "w26_parity_5m_regression", "5M parity regression against W21A-02 on q=53 (w26a04 n_surv + 1)", mut51_5m_parity_regression_q53),
        ("MUT-52", "w26_parity_5m_regression", "5M parity regression against W21A-02 on q=83 (w26b04 n_surv + 1)", mut52_5m_parity_regression_q83),
        ("MUT-53", "w26_vq_excess_omitted", "Omit v_q excess on w_p (1D wholetail diag+off) for q=41 (w26a01)", mut53_omit_vq_excess_q41_wp),
        ("MUT-54", "w26_vq_excess_omitted", "Omit v_q excess on w_p (diag+off) for q=67 (w26b02)", mut54_omit_vq_excess_q67_wp),
        ("MUT-55", "w26_diag_only_mislabeled", "Mislabel W26B-04 (q=83, 89, 97) diag-only as diag+off", mut55_mislabel_w26b04_diag_only_as_diag_plus_off),
        ("MUT-56", "sha256_tamper", "Flip 1 bit in Wave 26 w26b04 raw JSON bytes", mut56_sha256_tamper_w26),
    ])


    # --- New Wave 27 mutations (MUT-57..MUT-68) ---
    def mut57_w27a01_omit_offdiag(st):
        st["w27_ledger"]["w27a01_offdiag_increment_wp_S"] = "0"
        st["w27_ledger"]["total_wp_S"] = str(int(st["w27_ledger"]["total_wp_S"]) - EXPECTED_W27A01_OFFDIAG_INC_WP_S)

    def mut58_w27a01_sign_flip_offdiag(st):
        st["w27_ledger"]["w27a01_offdiag_increment_wp_S"] = str(-EXPECTED_W27A01_OFFDIAG_INC_WP_S)
        st["w27_ledger"]["total_wp_S"] = str(int(st["w27_ledger"]["total_wp_S"]) - 2 * EXPECTED_W27A01_OFFDIAG_INC_WP_S)

    def mut59_w27a01_wrong_prime_offdiag(st):
        p = st["w27_ledger"]["w27a01_per_q_inc_wp_S"]
        p["89"], p["97"] = p["97"], p["89"]

    def mut60_track_b_apply_nogo_q157(st):
        st["w27_ledger"]["track_b_nogo_applied_primes"].append(157)
        d = W27B_NO_GO_DELTAS_IP_S[157]
        st["w27_ledger"]["track_b_delta_Ip_S"] = str(int(st["w27_ledger"]["track_b_delta_Ip_S"]) + d)
        st["w27_ledger"]["total_Ip_S"] = str(int(st["w27_ledger"]["total_Ip_S"]) + d)

    def mut61_track_b_apply_nogo_q167(st):
        st["w27_ledger"]["track_b_nogo_applied_primes"].append(167)
        d = W27B_NO_GO_DELTAS_IP_S[167]
        st["w27_ledger"]["track_b_delta_Ip_S"] = str(int(st["w27_ledger"]["track_b_delta_Ip_S"]) + d)
        st["w27_ledger"]["total_Ip_S"] = str(int(st["w27_ledger"]["total_Ip_S"]) + d)

    def mut62_track_b_delta_sign_flip_q101(st):
        r = st["w27_json"]["w27b01"]["rows"][0]
        r["delta_Ip_S"] = str(-int(r["delta_Ip_S"]))

    def mut63_track_b_dup_q211(st):
        rows = st["w27_json"]["w27b04"]["rows"]
        rows.append(deepcopy(rows[0]))

    def mut64_track_c_double_sub_30m_100m(st):
        extra = EXPECTED_W25_Q29_DELTA_IP_S
        st["w27_ledger"]["track_c_marginal_Ip_S"]["29"] = str(int(st["w27_ledger"]["track_c_marginal_Ip_S"]["29"]) + extra)
        st["w27_ledger"]["track_c_delta_Ip_S"] = str(int(st["w27_ledger"]["track_c_delta_Ip_S"]) + extra)
        st["w27_ledger"]["total_Ip_S"] = str(int(st["w27_ledger"]["total_Ip_S"]) + extra)

    def mut65_track_c_wp_ip_substitution(st):
        for q_str in ("29", "37", "41"):
            st["w27_ledger"]["track_c_marginal_wp_S"][q_str] = st["w27_ledger"]["track_c_marginal_Ip_S"][q_str]

    def mut66_dmax_metadata_tamper(st):
        st["w27_json"]["w27b01"]["parameters"]["dmax"] = 2000

    def mut67_release_b0b_delta_mismatch(st):
        st["w27_ledger"]["saving_vs_release_b0b_Ip_S"] = str(int(st["w27_ledger"]["saving_vs_release_b0b_Ip_S"]) + 1000)

    def mut68_sha256_tamper_w27(st):
        fname = W27_JSON_FILES["w27a01"]
        b = bytearray(st["w27_raw_files"][fname])
        b[-1] = b[-1] ^ 0x01
        st["w27_raw_files"][fname] = bytes(b)

    muts.extend([
        ("MUT-57", "w27a01_offdiag", "Omit W27A-01 off-diag increment on w_p (revert to diag-only)", mut57_w27a01_omit_offdiag),
        ("MUT-58", "w27a01_offdiag", "Sign-flip W27A-01 off-diag increment on q=83,89,97", mut58_w27a01_sign_flip_offdiag),
        ("MUT-59", "w27a01_offdiag", "Swap wrong prime off-diag increment between q=89 and q=97 in W27A-01", mut59_w27a01_wrong_prime_offdiag),
        ("MUT-60", "w27b_nogo_applied", "Accidentally apply Track B NO-GO prime q=157 into Model B total", mut60_track_b_apply_nogo_q157),
        ("MUT-61", "w27b_nogo_applied", "Accidentally apply Track B NO-GO prime q=167 into Model B total", mut61_track_b_apply_nogo_q167),
        ("MUT-62", "w27b_delta_tamper", "Sign-flip Track B delta_Ip_S on q=101 (w27b01)", mut62_track_b_delta_sign_flip_q101),
        ("MUT-63", "w27b_delta_tamper", "Duplicate Track B prime q=211 across [101, 250] (w27b04)", mut63_track_b_dup_q211),
        ("MUT-64", "w27c_double_subtraction", "Double-subtract 30M vs 100M on q=29 in Track C", mut64_track_c_double_sub_30m_100m),
        ("MUT-65", "w27c_wp_ip_substitution", "Substitute I_p marginal deltas into w_p on q=29/37/41 in Track C", mut65_track_c_wp_ip_substitution),
        ("MUT-66", "w27_dmax_tamper", "Tamper DMAX metadata in w27b01 from 5000 to 2000", mut66_dmax_metadata_tamper),
        ("MUT-67", "w27_release_b0b_delta", "Corrupt RELEASE B0b saving delta in w27_ledger", mut67_release_b0b_delta_mismatch),
        ("MUT-68", "sha256_tamper", "Flip 1 bit in Wave 27 w27a01 raw JSON bytes", mut68_sha256_tamper_w27),
    ])

    return muts


def main():
    base_state = load_bundle_state()
    baseline_result = verify_modelb_w27_release_gate(base_state)

    mutations = build_mutations()
    mutation_results = []
    rejected_count = 0
    for mut_id, category, desc, fn in mutations:
        mut_state = {
            "w24_expected_sha": dict(base_state["w24_expected_sha"]),
            "w24_raw_files": dict(base_state["w24_raw_files"]),
            "w24_json": deepcopy(base_state["w24_json"]),
            "w25_expected_sha": dict(base_state["w25_expected_sha"]),
            "w25_raw_files": dict(base_state["w25_raw_files"]),
            "w25_json": deepcopy(base_state["w25_json"]),
            "w26_expected_sha": dict(base_state["w26_expected_sha"]),
            "w26_raw_files": dict(base_state["w26_raw_files"]),
            "w26_json": deepcopy(base_state["w26_json"]),
            "w25_ledger": deepcopy(base_state["w25_ledger"]),
            "w26_ledger": deepcopy(base_state["w26_ledger"]),
            "w27_expected_sha": dict(base_state["w27_expected_sha"]),
            "w27_raw_files": dict(base_state["w27_raw_files"]),
            "w27_json": deepcopy(base_state["w27_json"]),
            "w27_ledger": deepcopy(base_state["w27_ledger"]),
        }
        fn(mut_state)
        try:
            verify_modelb_w27_release_gate(mut_state)
            mutation_results.append({
                "id": mut_id,
                "category": category,
                "description": desc,
                "status": "FAILED_TO_REJECT",
                "error_code": None,
                "error_message": None,
            })
        except GateRejection as exc:
            rejected_count += 1
            mutation_results.append({
                "id": mut_id,
                "category": category,
                "description": desc,
                "status": "REJECTED",
                "error_code": exc.code,
                "error_message": exc.message,
            })

    total_muts = len(mutations)
    all_ok = (baseline_result["verdict"] == "PASS") and (rejected_count == total_muts)
    out = {
        "wave": "28A-02",
        "title": "Hardened Release Gate & Negative-Mutation Adversarial Suite for Wave 27 Model B",
        "w24_bundle_dir": str(W24_BUNDLE_DIR),
        "w25_bundle_dir": str(W25_BUNDLE_DIR),
        "w26_bundle_dir": str(W26_BUNDLE_DIR),
        "w27_bundle_dir": str(W27_BUNDLE_DIR),
        "arithmetic": "Exact int / fractions.Fraction only (0 floats in gate logic, 0 float literals, 0 bare asserts)",
        "python_optimize_flag": sys.flags.optimize,
        "overall_verdict": "PASS" if all_ok else "FAIL",
        "baseline": baseline_result,
        "negative_mutations_summary": {
            "total": total_muts,
            "rejected": rejected_count,
            "failed_to_reject": total_muts - rejected_count,
            "score": f"{rejected_count}/{total_muts}",
        },
        "negative_mutations": mutation_results,
    }

    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"WROTE: {OUT_JSON}")
    print(
        f"BASELINE: {baseline_result['verdict']} | "
        f"W27_Ip={baseline_result['wave27_model_b_Ip_S']} ({baseline_result['wave27_model_b_Ip_dec6_ceil']}) | "
        f"W27_wp={baseline_result['wave27_model_b_wp_S']} ({baseline_result['wave27_model_b_wp_dec12']})"
    )
    print(
        f"SHA256 verified: W24={baseline_result['wave24_sha256_files_verified']}, "
        f"W25={baseline_result['wave25_sha256_files_verified']}, "
        f"W26={baseline_result['wave26_sha256_files_verified']}, "
        f"W27={baseline_result['wave27_sha256_files_verified']} | "
        f"Primes verified: {baseline_result['total_primes_verified']} (Track B: {baseline_result['track_b_primes_verified']})"
    )
    print(f"NEGATIVE MUTATIONS: {rejected_count}/{total_muts} REJECTED")
    if not all_ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
