"""Unconditional Cube p=37 192-Sub-Orbit (16 x 12) Certifier.

Adds the free anchor p=37 (ord_pair_23(37) = 36, 36 | 144) on top of a
verified universal e_cut Cube certificate (e.g. 200k or 225k).

Mathematical notes:
  - Existing anchors: {5:(4,1,3), 7:(6,2,1), 13:(12,1,4), 19:(18,1,13), 17:(16,14,1)}
    (reserved_anchors = 5, K = {(12i, 24i) mod 144}, |K| = 12, |Q| = 1728).
  - New anchor: p=37 has exact joint order e=36 and profile (36, 1, 26).
    Since 12*(1 + 2*26) = 12*53 == 12 (mod 36) != 0, p=37 is NOT K-invariant.
    Its exact stabilizer inside K is K_37 = {(36i, 72i) mod 144} (|K_37| = 4),
    giving the finer quotient Q_37 = (Z/144Z)^2 / K_37 of size 5184 = 1728 * 3.
  - Because w is NOT K-invariant once p=37 forbids 1 of 3 K_37-sub-cosets on
    matching K-cosets, every prime and tail form MUST be reduced with respect to
    K_37 via h_37 = gcd(g, 36*(a + 2*b)), NOT h = gcd(g, 12*(a + 2*b)).
  - Disjointness: p=37 is in frontier_base.rows (NOT in A, used, base, anchors,
    known_extra, or verified_primes_40k_*). It is explicitly excluded from
    finite_profiles so there is ZERO double counting.
  - Orbit partition: In the Cube case, p=37 adds 12 admissible residues
    r in {0, 3, 6, ..., 33} to each of the 16 base orbits (192 sub-orbits total).
    Because the kernel of H_new -> H_old on the 37-coordinate is {0, 12, 24}
    (size 3), |H_new| = 576 = 3 * 192, partitioning allowed_new (36,864 points)
    into exactly 64 distinct H_new-orbits of size 576 (each containing 3 of the
    192 sub-orbits, namely r, r+12, r+24).
  - Total reserved anchors: 6 (5 base + p=37), so LB = N_eff + 7, budget_N = LB - 1.
  - Exact integer arithmetic only; zero bare asserts; zero floats in certification.
"""

import argparse
import hashlib
import json
import sys
import time
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import accumulate, product, repeat
from math import gcd
from pathlib import Path

from sympy import isprime

DEPS_MOD144 = Path('/working_dir/c_05ebc1c45a6b7b9d/artifacts/wave12_release/inputs/dependencies/mod144')
sys.path.insert(0, str(DEPS_MOD144))
import frontier_base as fb
from tail144 import exact_tail

S = 10**9
S2 = S * S
M = 144
P_NEW = 37
E_NEW = 36


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(f"CERTIFICATION FAILED: {msg}")


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_json_no_dups(path: Path):
    def hook(pairs):
        d = {}
        for k, v in pairs:
            if k in d:
                raise ValueError(f"CERTIFICATION FAILED: duplicate JSON key {k!r}")
            d[k] = v
        return d
    return json.loads(path.read_text(), object_pairs_hook=hook)


def reduce_form_37(t):
    g, a, b = t
    h = gcd(g, 36 * (a + 2 * b))
    if h == 1:
        return (1, 0, 0)
    return (h, a % h, b % h)


def find_verified_primes_key(cert: dict) -> str:
    keys = [k for k in cert if k.startswith('verified_primes_')]
    require(len(keys) == 1, f"Expected exactly 1 verified_primes_* key, found {keys}")
    return keys[0]


def find_exact_tail_key(cert: dict) -> str:
    keys = [k for k in cert if k.startswith('exact_tail_')]
    require(len(keys) == 1, f"Expected exactly 1 exact_tail_* key, found {keys}")
    return keys[0]


def max_splits_exact(W, N: int):
    W_top = [sorted(a, reverse=True)[:N] for a in W]
    A, B, C = [list(accumulate(x, initial=0)) for x in W_top]
    best = (-1, None)
    for j in range(N + 1):
        b = min(S, B[j])
        r = N - j
        lo = 0
        hi = r
        while lo < hi:
            i = (lo + hi) // 2
            da = min(S, A[i + 1]) - min(S, A[i])
            diff = (S - b) * da - S * W_top[2][r - i - 1]
            if diff > 0:
                lo = i + 1
            else:
                hi = i
        i = lo
        z = b * S + (S - b) * min(S, A[i]) + S * C[r - i]
        if z > best[0]:
            best = (z, (i, j, r - i))
    return best


def verify_p37_arithmetic():
    require(isprime(P_NEW), f"{P_NEW} is not prime")
    require(144 % E_NEW == 0, f"{E_NEW} does not divide 144")
    require(pow(2, E_NEW, P_NEW) == 1 and pow(3, E_NEW, P_NEW) == 1, "2^e or 3^e != 1 mod 37")
    for q in fb.fac(E_NEW):
        require(pow(2, E_NEW // q, P_NEW) != 1 or pow(3, E_NEW // q, P_NEW) != 1,
                f"joint order strictly divides {E_NEW} at q={q}")
    prof37 = fb.profile(P_NEW, E_NEW)
    require(prof37 == (36, 1, 26), f"Unexpected profile(37, 36): {prof37}")
    return prof37


def verify_k37_invariance_and_quotient(K37, Q37):
    require(len(K37) == 4, f"Expected |K_37| == 4, got {len(K37)}")
    require(len(Q37) == 5184, f"Expected |Q_37| == 5184, got {len(Q37)}")
    for a, b in K37:
        require((a, b) in fb.K, f"K_37 element {(a, b)} not in K")
        require(a % 36 == 0 and b % 36 == 0, f"K_37 element {(a, b)} not in 36Z x 36Z")
    # Check reduced-form K_37-invariance across all g | 144
    for g in [2**i * 3**j for i in range(5) for j in range(3)]:
        for raw_t in fb.primitive_type(g):
            h, a, b = reduce_form_37(raw_t)
            require((36 * (a + 2 * b)) % h == 0, f"Reduced form {(h, a, b)} not K_37-invariant")
            for k, l in Q37[:64]:
                r0 = (a * k + b * l) % h
                for dk, dl in K37:
                    require((a * (k + dk) + b * (l + dl)) % h == r0,
                            f"K_37-transport failed for {(h, a, b)} at {(k, l)}")


def verify_orbit_partition(prof37):
    base_old = dict(fb.base)
    base_new = {**base_old, P_NEW: prof37}
    orders_new = tuple(t[0] for t in base_new.values())
    require(orders_new == (4, 6, 12, 18, 16, 36), f"Unexpected orders_new: {orders_new}")

    def offset_new(x, y):
        return tuple(fb.hit(t, x, y) for t in base_new.values())

    H_new = {offset_new(x, y) for x, y in fb.TORUS if x % 3 == 0 and y % 3 == 0}
    require(len(H_new) == 576, f"Expected |H_new| == 576, got {len(H_new)}")

    ker_37 = sorted({v[-1] for v in H_new if v[:-1] == (0, 0, 0, 0, 0)})
    require(ker_37 == [0, 12, 24], f"Unexpected kernel of H_new -> H_old: {ker_37}")

    reps_old = fb.orbit_reps(True)
    require(len(reps_old) == 16, f"Expected 16 base orbits, got {len(reps_old)}")
    allowed_all = set(product(*(range(0, m, 3 if m % 3 == 0 else 1) for m in orders_new)))
    require(len(allowed_all) == 36864, f"Expected 36864 allowed tuples, got {len(allowed_all)}")

    reps_64 = [(rep, r) for rep in reps_old for r in (0, 3, 6, 9)]
    require(len(reps_64) == 64, "Expected 64 canonical H_new orbits")

    remaining = set(allowed_all)
    for rep, r in reps_64:
        full = rep + (r,)
        for v in H_new:
            pt = tuple((a + b) % m for a, b, m in zip(full, v, orders_new))
            require(pt in remaining, f"Orbit overlap at {pt} for canonical rep {full}")
            remaining.remove(pt)
    require(len(remaining) == 0, f"Unpartitioned tuples remaining: {len(remaining)}")

    # Verify all 192 sub-orbits (16 x 12) map 3-to-1 to the 64 canonical orbits
    suborbits_192 = [(rep, r) for rep in reps_old for r in range(0, 36, 3)]
    require(len(suborbits_192) == 192, "Expected 192 sub-orbits")
    for rep, r in suborbits_192:
        canon_r = r % 12
        diff = (r - canon_r) % 36
        require(diff in ker_37, f"Sub-orbit {(rep, r)} not H_new-equivalent to {(rep, canon_r)}")

    return reps_old, reps_64, suborbits_192, H_new, ker_37


def build_lifted_weights(rep_old, w_old, r37, prof37, q_to_children):
    cells_old = fb.safe_cells(True, rep_old)
    require(len(cells_old) == len(w_old), f"Weight length mismatch on {rep_old}")
    require(all(type(x) is int and x >= 0 for x in w_old), f"Non-integer/negative weight on {rep_old}")
    require(sum(w_old) == S, f"Base weight sum != S on {rep_old}")

    cells_new = []
    w_new = []
    for (k, l), w in zip(cells_old, w_old):
        surv = [c for c in q_to_children[(k, l)] if fb.hit(prof37, c[0], c[1]) != r37]
        m = len(surv)
        require(m in (2, 3), f"Expected 2 or 3 surviving Q_37 children, got {m}")
        q_val, rem = divmod(w, m)
        for idx, c in enumerate(surv):
            # Explicitly confirm surviving cell avoids ALL 6 anchors
            require(c[0] % 3 != 0 or c[1] % 3 != 0, f"Forbidden cube cell {c}")
            for a_val, b_val in zip(fb.offset(c[0], c[1]), rep_old):
                require(a_val != b_val, f"Cell {c} violates base anchor {rep_old}")
            require(fb.hit(prof37, c[0], c[1]) != r37, f"Cell {c} violates p=37 residue {r37}")
            cells_new.append(c)
            w_new.append(q_val + (1 if idx < rem else 0))

    total = sum(w_new)
    require(total == S, f"Lifted weight sum {total} != {S}")
    return cells_new, w_new


def make_mass_table(cells_new, w_new, unique_tl):
    # Precompute exact max admissible mass for every unique (t, lock) form once per sub-orbit.
    table = {}
    for t, lock in unique_tl:
        h, a, b = t
        vals = [0] * h
        for (k, l), v in zip(cells_new, w_new):
            vals[(a * k + b * l) % h] += v
        table[(t, lock)] = max(vals[j] for j in fb.admissible(t, True, lock))
    return table


def eval_from_mass_table(mass_table, fp_grouped, tail37, N: int):
    far = [0, 0, 0]
    for grp, t, c in tail37:
        m = -(-(c.numerator * mass_table[(t, False)] * S) // (c.denominator * S))
        if m > far[grp]:
            far[grp] = m
    W = [[], [], []]
    for grp in range(3):
        out_g = W[grp]
        for t, c, lock in fp_grouped[grp]:
            out_g.append(-(-(c.numerator * mass_table[(t, lock)] * S) // (c.denominator * S)))
        out_g.extend(repeat(far[grp], N))
    return max_splits_exact(W, N)


def eval_at_N_fast(mass_table, far, fp_tops, N: int):
    # Used inside binary search: exact upper bound evaluation using pre-sorted caps
    W = [list(fp_tops[grp]) + [far[grp]] * N for grp in range(3)]
    return max_splits_exact(W, N)


def main():
    parser = argparse.ArgumentParser(description="Unconditional Cube p=37 192-Sub-Orbit Certifier")
    parser.add_argument(
        '--cert-json',
        type=Path,
        default=Path('/working_dir/c_f1747e554a7d588a/wave16_pkg/02_cube_200k_8464/cert_cube_universal_200k_complete.json'),
        help='Input universal Cube certificate JSON (e.g. 200k or 225k)',
    )
    parser.add_argument(
        '--out-json',
        type=Path,
        default=None,
        help='Output certificate JSON path (defaults to cert_cube_p37_<ecut>k_192orbits.json in cwd)',
    )
    args = parser.parse_args()

    t0 = time.time()
    cert_path = args.cert_json.resolve()
    cert_sha = sha256_file(cert_path)
    cert = load_json_no_dups(cert_path)

    require(cert.get('family') == 'cube', "Input cert family must be 'cube'")
    require(cert.get('scale_S') == S and cert.get('scale_S2') == str(S2), "Scale mismatch")
    require(cert.get('reserved_anchors') == 5, "Input cert must have reserved_anchors == 5")

    e_cut = int(cert['e_cut'])
    tail_base = int(cert.get('tail_base', 144))
    tail_height = int(cert.get('tail_height', 800000))
    tail_exp = int(cert['tail_exponent'])
    vp_key = find_verified_primes_key(cert)
    tail_key = find_exact_tail_key(cert)

    out_path = args.out_json
    if out_path is None:
        tag = f"{e_cut // 1000}k" if e_cut % 1000 == 0 else str(e_cut)
        out_path = Path(f'/working_dir/c_72900dac084a984e/cert_cube_p37_{tag}_192orbits.json')

    print(f"Input cert: {cert_path}", flush=True)
    print(f"Input SHA-256: {cert_sha}", flush=True)
    print(f"e_cut={e_cut}, tail_base={tail_base}, tail_height={tail_height}, tail_exponent={tail_exp}", flush=True)

    # 1. Verify p=37 arithmetic & disjointness
    prof37 = verify_p37_arithmetic()
    require(P_NEW not in fb.A, "p=37 unexpectedly in fb.A")
    require(P_NEW not in fb.used, "p=37 unexpectedly in fb.used")
    require(P_NEW not in fb.base, "p=37 unexpectedly in fb.base")
    require(P_NEW not in fb.known_extra, "p=37 unexpectedly in fb.known_extra")
    require(not any(P_NEW in ps for ps in fb.anchors.values()), "p=37 unexpectedly in fb.anchors")
    in_fb_rows = P_NEW in fb.rows
    require(in_fb_rows and fb.rows[P_NEW] == E_NEW, "Expected p=37:36 in fb.rows")

    extra_all = {}
    for ps, e in cert[vp_key]:
        p = int(ps)
        require(p != P_NEW, f"p=37 found in {vp_key}; must reconcile!")
        require(p not in extra_all, f"Duplicate prime {p} in {vp_key}")
        extra_all[p] = int(e)
    print(f"[PASS] Disjointness verified: p=37 NOT in A/used/base/anchors/known_extra/{vp_key} "
          f"({len(extra_all)} extra primes); explicitly excluded from fb.rows during profile build", flush=True)

    # 2. Verify K_37 quotient and reduced-form invariance
    K37 = tuple((36 * i % M, 72 * i % M) for i in range(4))
    Q37 = sorted({min(((x + a) % M, (y + b) % M) for a, b in K37) for x, y in fb.TORUS})
    verify_k37_invariance_and_quotient(K37, Q37)
    print(f"[PASS] K_37 = {{(36i, 72i) mod 144}} (|K_37|=4, |Q_37|=5184) invariance & transport verified", flush=True)

    # 3. Verify exact 64 canonical H_new orbits & 192 (16 x 12) sub-orbits partition
    reps_old, reps_64, suborbits_192, H_new, ker_37 = verify_orbit_partition(prof37)
    print(f"[PASS] Exact orbit partition verified: |allowed_new|=36864, |H_new|=576, ker_37={ker_37}, "
          f"64 canonical orbits, 192 (16x12) sub-orbits (3-to-1)", flush=True)

    # 4. Replay exact tail
    tail_map, witness_map, proof_exp = exact_tail(
        fb.fl, e_cut, base=tail_base, height=tail_height, exponent=tail_exp
    )
    require(proof_exp == tail_exp, "Tail exponent mismatch")
    expected_tail = {
        f'{b},{g}': {'value': f'{v.numerator}/{v.denominator}', 'witness_order': witness_map[(b, g)]}
        for (b, g), v in sorted(tail_map.items())
    }
    require(cert[tail_key] == expected_tail, f"{tail_key} mismatch")
    print(f"[PASS] exact_tail(fl, {e_cut}, base={tail_base}, height={tail_height}, exponent={tail_exp}) "
          f"matched all {len(expected_tail)} keys", flush=True)

    # 5. Build K_37-reduced finite profiles (explicitly EXCLUDING p=37) and tail forms
    fp_grouped = [[], [], []]
    excluded_p37_count = 0
    for p, e in {**fb.rows, **fb.known_extra, **extra_all}.items():
        if p in fb.used or p == 17:
            continue
        if p == P_NEW:
            excluded_p37_count += 1
            continue
        t = reduce_form_37(fb.profile(p, e))
        c = F(t[0], e)
        for q in fb.fac(e):
            if q < 5:
                continue
            if q > 35000:
                c *= F(q * q, q * q - 1)
            elif q not in fb.anchors or len(fb.anchors[q]) > 1 or fb.norm(p, e, q) == fb.norm(fb.anchors[q][0], fb.rows[fb.anchors[q][0]], q):
                c *= fb.fl[q]
        lock = (e % 3 == 0 and ((p - 1) // e) % 3 != 0)
        fp_grouped[fb.row_group(e)].append((t, c, lock))
    require(excluded_p37_count == 1, f"Expected to exclude p=37 exactly once, got {excluded_p37_count}")

    tail37 = []
    for (grp, g), c in sorted(tail_map.items()):
        for h, a, b in set(map(reduce_form_37, fb.primitive_type(g))):
            tail37.append((grp, (h, a, b), h * c))

    unique_tl = set()
    for grp in range(3):
        for t, c, lock in fp_grouped[grp]:
            unique_tl.add((t, lock))
    for grp, t, c in tail37:
        unique_tl.add((t, False))
    print(f"[PASS] Built K_37-reduced profiles: {sum(len(x) for x in fp_grouped)} primes "
          f"(groups={[len(x) for x in fp_grouped]}), {len(tail37)} tail forms, {len(unique_tl)} unique (t, lock)",
          flush=True)

    # 6. Precompute Q -> Q_37 mapping and per-canonical-orbit mass tables
    q_to_children = defaultdict(list)
    for c37 in Q37:
        parent = min(((c37[0] + a) % M, (c37[1] + b) % M) for a, b in fb.K)
        q_to_children[parent].append(c37)
    require(all(len(v) == 3 for v in q_to_children.values()), "Q_37 children count != 3")

    w_by_rep = {tuple(oe['rep']): oe['weights'] for oe in cert['orbits']}
    require(set(w_by_rep.keys()) == set(reps_old), "Input cert orbits do not match the 16 base orbits")

    print("Precomputing lifted Q_37 mass tables & sorted caps for all 64 canonical orbits...", flush=True)
    t_pre = time.time()
    # We also cache by (rep, r37) for all 192 sub-orbits later
    orbit_data_64 = {}
    for rep, r37 in reps_64:
        cells_new, w_new = build_lifted_weights(rep, w_by_rep[rep], r37, prof37, q_to_children)
        mt = make_mass_table(cells_new, w_new, unique_tl)
        far = [0, 0, 0]
        for grp, t, c in tail37:
            m = -(-(c.numerator * mt[(t, False)] * S) // (c.denominator * S))
            if m > far[grp]:
                far[grp] = m
        fp_caps = [
            sorted(
                (-(-(c.numerator * mt[(t, lock)] * S) // (c.denominator * S)) for t, c, lock in fp_grouped[grp]),
                reverse=True,
            )
            for grp in range(3)
        ]
        orbit_data_64[(rep, r37)] = (len(cells_new), sum(w_new), mt, far, fp_caps)
    print(f"[PASS] Precomputed 64 canonical orbits in {time.time() - t_pre:.2f}s", flush=True)

    # 7. Exact binary search for global N_eff across all 64 canonical orbits
    #    (Start from input cert global_N_eff - 500 up to +2000; widen if needed.)
    base_n = int(cert['global_N_eff'])
    lo, hi = max(1, base_n - 500), base_n + 2000

    def all_pass(N: int) -> bool:
        for key in reps_64:
            _, _, _, far, fp_caps = orbit_data_64[key]
            W = [fp_caps[grp][:N] + [far[grp]] * N for grp in range(3)]
            z, _ = max_splits_exact(W, N)
            if z >= S2:
                return False
        return True

    require(all_pass(lo), f"Lower search bound N_eff={lo} failed!")
    while all_pass(hi):
        lo = hi
        hi += 2000

    while lo < hi:
        mid = (lo + hi + 1) // 2
        if all_pass(mid):
            lo = mid
        else:
            hi = mid - 1

    N_eff = lo
    reserved_anchors = 6
    LB = N_eff + reserved_anchors + 1
    budget_N = LB - 1
    print(f"[PASS] Certified global N_eff={N_eff}, reserved_anchors={reserved_anchors}, "
          f"budget_N={budget_N}, LB={LB} (delta vs input LB={cert['lower_bound']}: +{LB - cert['lower_bound']})",
          flush=True)

    # 8. Independently certify ALL 192/192 sub-orbits at N_eff
    suborbit_entries = []
    max_z = -1
    max_suborbit = None
    for rep, r37 in suborbits_192:
        canon_r = r37 % 12
        cells_new, w_new = build_lifted_weights(rep, w_by_rep[rep], r37, prof37, q_to_children)
        mt = make_mass_table(cells_new, w_new, unique_tl)
        z, sp = eval_from_mass_table(mt, fp_grouped, tail37, N_eff)
        require(z < S2, f"Sub-orbit ({list(rep)}, {r37}) FAILED budget: z={z} >= {S2}")
        margin = S2 - z
        if z > max_z:
            max_z = z
            max_suborbit = (list(rep), r37)
        suborbit_entries.append({
            'rep': list(rep),
            'r37': r37,
            'canonical_orbit': [list(rep), canon_r],
            'n_cells_q37': len(cells_new),
            'sum_weights': sum(w_new),
            'z_at_global_N_eff_num': str(z),
            'z_at_global_N_eff_den': str(S2),
            'margin': str(margin),
            'split_at_global_N_eff': list(sp),
            'status': 'PASS',
        })

    require(len(suborbit_entries) == 192, "Expected 192 certified sub-orbit entries")
    elapsed_s = time.time() - t0

    out_obj = {
        'schema_version': 'erdos203.cube.p37.192suborbits.v1',
        'family': 'cube',
        'closure_type': f'UNIVERSAL weight-independent COMPLETE census with free anchor p=37 (e=36, 36|144) on K_37 quotient (5184 cells)',
        'e_cut': e_cut,
        'tail_base': tail_base,
        'tail_height': tail_height,
        'tail_exponent': tail_exp,
        'new_anchor': {
            'p': P_NEW,
            'e': E_NEW,
            'profile': list(prof37),
            'k_subgroup': [list(x) for x in K37],
            'k_subgroup_size': len(K37),
            'quotient_size': len(Q37),
            'excluded_from_finite_profiles': True,
            'present_in_input_verified_primes': False,
        },
        'orbit_structure': {
            'base_orbits': 16,
            'p37_admissible_residues_per_orbit': 12,
            'total_suborbits': 192,
            'canonical_h_new_orbits': 64,
            'h_new_size': len(H_new),
            'ker_h_new_to_h_old_on_37': ker_37,
            'allowed_tuples_partitioned': 36864,
            'exact_partition_verified': True,
        },
        'reserved_anchors': reserved_anchors,
        'global_N_eff': N_eff,
        'budget_N': budget_N,
        'lower_bound': LB,
        'input_lower_bound': cert['lower_bound'],
        'lb_gain': LB - cert['lower_bound'],
        'worst_suborbit': {
            'rep': max_suborbit[0],
            'r37': max_suborbit[1],
        },
        'worst_z_num': str(max_z),
        'worst_z_den': str(S2),
        'worst_margin': str(S2 - max_z),
        'scale_S': S,
        'scale_S2': str(S2),
        'provenance': {
            'input_cert_path': str(cert_path),
            'input_cert_sha256': cert_sha,
            'input_schema_version': cert.get('schema_version'),
            'input_verified_primes_key': vp_key,
            'input_verified_primes_count': len(extra_all),
            'finite_profiles_count_excl_p37': sum(len(x) for x in fp_grouped),
            'tail_forms_count_k37': len(tail37),
            'weight_lift_rule': 'For each surviving Q_37 child of a Q cell (2 if r37 == hit(37,k,l) mod 12 else 3), assign q + (1 if idx < rem else 0) where q, rem = divmod(w, m).',
        },
        'base_orbits_16_weights': [
            {'rep': list(rep), 'weights': w_by_rep[rep]} for rep in reps_old
        ],
        'suborbits_192': suborbit_entries,
        'suborbits_passed': len(suborbit_entries),
        'elapsed_s': round(elapsed_s, 2),
    }

    out_path.write_text(json.dumps(out_obj, separators=(',', ':')))
    out_sha = sha256_file(out_path)
    print(f"\n[COMPLETE] 192/192 sub-orbits PASS!")
    print(f"  Certified LB     : {LB} (N_eff={N_eff}, reserved_anchors={reserved_anchors}, budget_N={budget_N}, gain=+{LB - cert['lower_bound']})")
    print(f"  Worst sub-orbit  : rep={max_suborbit[0]}, r37={max_suborbit[1]}")
    print(f"  Worst z / S^2    : {max_z} / {S2}")
    print(f"  Worst margin     : {S2 - max_z:,}")
    print(f"  Elapsed          : {elapsed_s:.2f}s")
    print(f"  Output JSON      : {out_path}")
    print(f"  Output SHA-256   : {out_sha}")


if __name__ == '__main__':
    main()
