#!/usr/bin/env python3
"""Wave 83 Track T05: Compact M6 2,136 Verification & AP/q=17 Regression.

Pure Python 3 stdlib only. CLI: --repo <path> --out <path>.
AST 0/0/0 (0 float literals, 0 ast.Assert, 0 ast.Div). 0 CRLF, 0 bare CR.
Run with: python3 -B -O /tmp/w83_t05_m6_2136_and_ap_regression.py --repo <path> --out <path>

Scope note (per wave82/review/council/NEXT_PRIORITIES.md s5):
  All M6 bounds (width-64 abstract 1,412 / Step A 1,424 / Step B 1,503;
  width-128 trivial 2,132 / single-atom 2,135 / Council multi-atom 2,136)
  inherit the maximal cofactor-power multiplicity law, pinned finite capacity
  table, and restricted pure depth>=2 G1/G2 model. Models are kept explicitly
  separated and are NOT universal Erdos #203 obstructions. Global B1-B5 remain
  OPEN. The older width-1024 unfiltered mass bound (12,096) is numerically
  larger in its wider relaxation window.
"""
import argparse
import ast
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
import json
import math
from pathlib import Path
import sys
import time


def frac_str(f):
    return f"{f.numerator}:{f.denominator}".replace(":", chr(47))


def require(cond, msg, errors):
    if not cond:
        errors.append(str(msg))
        return False
    return True


def check_ast_and_eol(script_path, errors):
    raw_bytes = Path(script_path).read_bytes()
    crlf_count = raw_bytes.count(b"\r\n")
    bare_cr_count = raw_bytes.count(b"\r") - crlf_count
    eol_ok = crlf_count == 0 and bare_cr_count == 0
    require(eol_ok, f"EOL check failed: crlf={crlf_count} bare_cr={bare_cr_count}", errors)

    source = raw_bytes.decode("utf-8")
    tree = ast.parse(source, filename=str(script_path))
    floats = 0
    asserts = 0
    divs = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            floats += 1
        elif isinstance(node, ast.Assert):
            asserts += 1
        elif isinstance(node, ast.Div):
            divs += 1
    ast_ok = floats == 0 and asserts == 0 and divs == 0
    require(
        ast_ok,
        f"AST check failed: floats={floats} asserts={asserts} divs={divs}",
        errors,
    )
    return {
        "floats": floats,
        "asserts": asserts,
        "divs": divs,
        "crlf": crlf_count,
        "bare_cr": bare_cr_count,
    }


def ceil_div(a, b):
    return (a + b - 1) // b


def prime_powers(n):
    out = {}
    d = 2
    while d * d <= n:
        if n % d == 0:
            pw = 1
            while n % d == 0:
                n = n // d
                pw = pw * d
            out[d] = pw
        d += 1
    if n > 1:
        out[n] = n
    return out


def isprime(n):
    return n >= 2 and all(n % d for d in range(2, math.isqrt(n) + 1))


def fresh_primitive_capacity(q, k):
    e = q * q * k
    g = math.gcd((1 << e) - 1, pow(3, e) - 1)
    for d in range(1, math.isqrt(e) + 1):
        if e % d:
            continue
        for v in ({d, e // d} - {e}):
            h = math.gcd(g, math.gcd((1 << v) - 1, pow(3, v) - 1))
            while h > 1:
                g = g // h
                h = math.gcd(g, h)
    nprod = 1
    c = 0
    j = 1
    s = math.lcm(2, e)
    while nprod * (1 + j * s) <= g:
        if isprime(1 + j * s):
            nprod *= 1 + j * s
            c += 1
        j += 1
    return (c, int(g > 1))


def load_and_verify_capacity(repo_dir, errors):
    cap_path = repo_dir.joinpath(
        "erdos-203",
        "astra63-frontier",
        "waves48-63-audit-notes",
        "wave77",
        "review",
        "tail",
        "capacity-1024.tsv",
    )
    if not require(cap_path.is_file(), f"missing capacity table: {cap_path}", errors):
        return {}, 0, 0
    rows = {}
    for line in cap_path.read_text(encoding="utf-8").splitlines():
        parts = line.split()
        if len(parts) != 4:
            require(False, f"bad capacity row: {line}", errors)
            continue
        q, k, c, nz = (int(x) for x in parts)
        require((q, k) not in rows, f"duplicate capacity row {(q, k)}", errors)
        rows[(q, k)] = (c, nz)
    require(len(rows) == 6144, f"expected 6144 capacity rows, got {len(rows)}", errors)

    fresh = {k: fresh_primitive_capacity(13, k) for k in range(59, 187)}
    matched = sum(1 for k, v in fresh.items() if rows.get((13, k)) == v)
    require(matched == 128, f"expected 128/128 q=13 fresh matches, got {matched}", errors)
    zero_tail = sorted(k for k in range(123, 131) if fresh[k][0] == 0)
    require(zero_tail == list(range(123, 131)), f"unexpected zero-cap orders 123..130: {zero_tail}", errors)

    caps = {2: 1, 42: 1, 47: 1}
    for k, (c, _nz) in fresh.items():
        caps[k] = c
    return caps, len(rows), matched


def solve_m6_bound(caps, cut, forbidden, penalty_mode):
    """Exact M6 bound solver using descending raw-mass pruning.

    penalty_mode in {"none", "single", "multi"}.
    """
    forbidden_set = frozenset(forbidden)
    floor = min(k for k in range(cut, cut + len(forbidden_set) + 1) if k not in forbidden_set)
    slots = sorted(k for k in caps if k < cut and caps[k])
    if not all(caps[k] == 1 for k in slots):
        raise ValueError("unexpected low-slot multiplicity != 1")

    @lru_cache(None)
    def loss(power):
        m = ceil_div(floor, power) * power
        while m in forbidden_set:
            m += power
        return Fraction(1, floor) - Fraction(1, m)

    @lru_cache(None)
    def compatible(atoms):
        for r in range(2, len(atoms) + 1):
            for sub in combinations(atoms, r):
                prod = 1
                for x in sub:
                    prod *= x
                if loss(prod) < sum((loss(x) for x in sub), Fraction(0, 1)):
                    return False
        return True

    atom_list = []
    seen_pd = set()
    for k in slots:
        for p, d in prime_powers(k).items():
            seen_pd.add((p, d))
    all_atoms = sorted(seen_pd, reverse=True)
    for p, d in all_atoms:
        mask = sum(1 << i for i, k in enumerate(slots) if k % d == 0)
        atom_list.append((p, d, mask))

    u = [Fraction(1, k) - Fraction(1, floor) for k in slots]
    scale = math.lcm(floor, *(x.denominator for x in u), *(loss(d).denominator for _p, d, _m in atom_list))
    weights = [int(scale * x) for x in u]
    debits = {d: int(scale * loss(d)) for _p, d, _m in atom_list}
    atom_scaled = [(p, d, mask, debits[d]) for p, d, mask in atom_list]

    n_states = 1 << len(slots)
    raw = [0] * n_states
    for mask in range(1, n_states):
        lsb = mask & -mask
        raw[mask] = raw[mask ^ lsb] + weights[lsb.bit_length() - 1]

    best = -1
    best_mask = 0
    best_atoms = ()
    evaluated = 0

    order = sorted(range(n_states), key=raw.__getitem__, reverse=True)
    for mask in order:
        if raw[mask] <= best:
            break
        evaluated += 1
        if penalty_mode == "none":
            obj = raw[mask]
            if obj > best:
                best = obj
                best_mask = mask
                best_atoms = ()
            continue

        selected_p = set()
        active_deb = {}
        for p, d, bits, w in atom_scaled:
            if p in selected_p or not (mask & bits):
                continue
            selected_p.add(p)
            deficit = p - (mask & bits).bit_count()
            if w > 0 and deficit > 0:
                active_deb[d] = deficit * w

        if penalty_mode == "single":
            if active_deb:
                d_max = max(active_deb, key=active_deb.__getitem__)
                best_debit = active_deb[d_max]
                use = (d_max,)
            else:
                best_debit = 0
                use = ()
        else:
            active_keys = tuple(sorted(active_deb))
            suffix = [0] * (len(active_keys) + 1)
            for idx in range(len(active_keys) - 1, -1, -1):
                suffix[idx] = suffix[idx + 1] + active_deb[active_keys[idx]]

            local_best = [0]
            local_use = [()]

            def search(pos, chosen, score):
                if score > local_best[0]:
                    local_best[0] = score
                    local_use[0] = chosen
                if score + suffix[pos] <= local_best[0]:
                    return
                for idx in range(pos, len(active_keys)):
                    cand = chosen + (active_keys[idx],)
                    if compatible(cand):
                        search(idx + 1, cand, score + active_deb[active_keys[idx]])

            search(0, (), 0)
            best_debit = local_best[0]
            use = local_use[0]

        obj = raw[mask] - best_debit
        if obj > best:
            best = obj
            best_mask = mask
            best_atoms = use

    offset = Fraction(best, scale)
    target = Fraction(12, 1)
    rem = (target - offset) * floor
    k_min = ceil_div(rem.numerator, rem.denominator)
    deficit_below = target - offset - Fraction(k_min - 1, floor)
    return {
        "cut": cut,
        "floor": floor,
        "forbidden_tail": sorted(forbidden_set),
        "penalty_mode": penalty_mode,
        "low_slots_count": len(slots),
        "choices": n_states,
        "evaluated_after_pruning": evaluated,
        "K_min": k_min,
        "offset": frac_str(offset),
        "deficit_at_K_minus_1": frac_str(deficit_below),
        "maximizing_low": [k for i, k in enumerate(slots) if (best_mask >> i) & 1],
        "safe_atoms_at_max": list(best_atoms),
        "offset_frac": offset,
        "deficit_frac": deficit_below,
    }


def strip_fracs(entry):
    return {k: v for k, v in entry.items() if k not in ("offset_frac", "deficit_frac")}


def verify_m6_section(repo_dir, errors):
    caps, total_rows, q13_matched = load_and_verify_capacity(repo_dir, errors)
    if not caps:
        return {}

    # width-64 models (explicitly separated)
    w64_abs = solve_m6_bound(caps, 123, set(), "multi")
    w64_step_a = solve_m6_bound(caps, 123, {123, 125, 126, 130}, "multi")
    w64_step_b = solve_m6_bound(caps, 123, set(range(123, 131)), "multi")

    # width-128 models (explicitly separated)
    w128_trivial = solve_m6_bound(caps, 187, set(), "none")
    w128_single = solve_m6_bound(caps, 187, set(), "single")
    w128_multi = solve_m6_bound(caps, 187, set(), "multi")

    # Exact pinned checks
    require(w64_abs["K_min"] == 1412, f"w64 abstract expected 1412, got {w64_abs['K_min']}", errors)
    require(w64_abs["deficit_frac"] == Fraction(16741, 16789500), "w64 abstract deficit mismatch", errors)

    require(w64_step_a["K_min"] == 1424, f"w64 step A expected 1424, got {w64_step_a['K_min']}", errors)
    require(w64_step_a["K_min"] - w64_abs["K_min"] == 12, "w64 step A delta != +12", errors)
    require(w64_step_a["deficit_frac"] == Fraction(4037393, 783699840), "w64 step A deficit mismatch", errors)

    require(w64_step_b["K_min"] == 1503, f"w64 step B expected 1503, got {w64_step_b['K_min']}", errors)
    require(w64_step_b["K_min"] - w64_abs["K_min"] == 91, "w64 step B delta != +91", errors)
    require(w64_step_b["deficit_frac"] == Fraction(439289, 89693604), "w64 step B deficit mismatch", errors)

    require(w128_trivial["K_min"] == 2132, f"w128 trivial expected 2132, got {w128_trivial['K_min']}", errors)
    require(w128_single["K_min"] == 2135, f"w128 single expected 2135, got {w128_single['K_min']}", errors)
    require(w128_single["deficit_frac"] == Fraction(151474633, 41029688700), "w128 single deficit mismatch", errors)

    require(w128_multi["K_min"] == 2136, f"w128 multi expected 2136, got {w128_multi['K_min']}", errors)
    require(w128_multi["offset_frac"] == Fraction(7932978877, 13676562900), "w128 multi offset mismatch", errors)
    require(w128_multi["deficit_frac"] == Fraction(38921423, 13676562900), "w128 multi deficit mismatch", errors)
    require(
        w128_multi["maximizing_low"] == [2, 42, 47, 60, 72, 77, 78, 100, 102, 104, 108, 114, 132],
        "w128 multi maximizing low set mismatch",
        errors,
    )
    require(
        w128_multi["safe_atoms_at_max"] == [7, 13, 19, 25, 47],
        "w128 multi safe atoms mismatch",
        errors,
    )

    # Cross-check against pinned w128_combined.json artifact
    w128_ref_path = repo_dir.joinpath(
        "erdos-203/astra63-frontier/waves48-63-audit-notes/wave82/review/capacity/w128_combined.json"
    )
    require(w128_ref_path.is_file(), f"missing {w128_ref_path}", errors)
    if w128_ref_path.is_file():
        w128_ref = json.loads(w128_ref_path.read_text(encoding="utf-8"))
        require(w128_ref["K_min"] == w128_multi["K_min"], "w128_combined.json K_min mismatch", errors)
        require(w128_ref["offset"] == w128_multi["offset"], "w128_combined.json offset mismatch", errors)
        require(w128_ref["deficit"] == w128_multi["deficit_at_K_minus_1"], "w128_combined.json deficit mismatch", errors)
        require(w128_ref["low"] == w128_multi["maximizing_low"], "w128_combined.json low mismatch", errors)

    return {
        "scope_note": (
            "Pure depth>=2 G1/G2 model with inherited maximal cofactor-power multiplicity law "
            "and finite capacity-1024.tsv table. Not a global Erdos #203 obstruction. "
            "Width-1024 unfiltered mass bound (12,096) is numerically larger in its wider window."
        ),
        "capacity_table_rows": total_rows,
        "q13_fresh_capacity_matches": q13_matched,
        "width_64_models": {
            "abstract": strip_fracs(w64_abs),
            "step_a_forbid4": {**strip_fracs(w64_step_a), "delta_vs_abstract": w64_step_a["K_min"] - w64_abs["K_min"]},
            "step_b_forbid8": {**strip_fracs(w64_step_b), "delta_vs_abstract": w64_step_b["K_min"] - w64_abs["K_min"]},
        },
        "width_128_models": {
            "trivial_no_cofactor": strip_fracs(w128_trivial),
            "single_atom_cofactor": strip_fracs(w128_single),
            "council_multi_atom_cofactor": strip_fracs(w128_multi),
        },
    }


def sparse_insert(basis, row, rhs, q):
    r = {k: v % q for k, v in row.items() if v % q}
    z = rhs % q
    while r:
        piv = min(r)
        if piv not in basis:
            inv = pow(r[piv], -1, q)
            return {
                **basis,
                piv: ({k: (v * inv) % q for k, v in r.items()}, (z * inv) % q),
            }
        b_row, b_rhs = basis[piv]
        factor = r[piv]
        for k, v in b_row.items():
            nv = (r.get(k, 0) - factor * v) % q
            if nv:
                r[k] = nv
            elif k in r:
                del r[k]
        z = (z - factor * b_rhs) % q
    return basis if z == 0 else None


def build_ap_options(q, k, new_items, t):
    C = list(range(k - 9, 10 - k))
    D = list(range(-k, k + 1))
    for fam, val in new_items:
        if fam == "C":
            C.append(val)
        elif fam == "D":
            D.append(val)
        else:
            raise ValueError("unknown family")
    rows = []
    for a, b in product(range(-5, 6), repeat=2):
        opts = []
        for fam, s, vals in (("C", a + b, C), ("D", a - b, D)):
            for v in vals:
                if (s - v) % q == 0:
                    carry = (s - v) // q
                    coeff_b = 1 if fam == "C" else q - 1
                    rhs = (-carry - (t * b if fam == "D" else 0)) % q
                    eq = {("A", a): 1, ("B", b): coeff_b, (fam, v): q - 1}
                    opts.append((fam, v, eq, rhs))
        rows.append(opts)
    return C, D, rows


def initial_mandatory_basis(q, rows):
    basis = {}
    for opts in rows:
        if len(opts) == 1:
            _fam, _v, eq, rhs = opts[0]
            basis = sparse_insert(basis, eq, rhs, q)
            if basis is None:
                return None
    return basis


def solve_disjunction(q, rows, basis):
    while True:
        todo = []
        changed = False
        for opts in rows:
            viable = []
            already_implied = False
            for _fam, _v, eq, rhs in opts:
                b = sparse_insert(basis, eq, rhs, q)
                if b is not None:
                    if b is basis:
                        already_implied = True
                        break
                    viable.append(b)
            if already_implied:
                continue
            if not viable:
                return None
            if len(viable) == 1:
                basis = viable[0]
                changed = True
            else:
                todo.append((opts, viable))
        if not changed:
            break
    if not todo:
        return basis
    opts, viable = min(todo, key=lambda item: len(item[1]))
    others = [o for o, _ in todo if o is not opts]
    for b in viable:
        found = solve_disjunction(q, others, b)
        if found is not None:
            return found
    return None


def extract_and_verify_ap_solution(q, C, D, basis, t):
    vals = {}
    for piv, (b_row, b_rhs) in sorted(basis.items(), reverse=True):
        acc = b_rhs
        for var, coeff in b_row.items():
            if var != piv:
                acc = (acc - coeff * vals.get(var, 0)) % q
        vals[piv] = acc
    mod = q * q
    AA = [(a + q * vals.get(("A", a), 0)) % mod for a in range(-5, 6)]
    BB = [(b + q * vals.get(("B", b), 0)) % mod for b in range(-5, 6)]
    CC = [(c + q * vals.get(("C", c), 0)) % mod for c in C]
    DD = [(d + q * vals.get(("D", d), 0)) % mod for d in D]
    m = t * q - 1
    c_set = set(CC)
    d_set = set(DD)
    covered = sum(1 for a, b in product(AA, BB) if (a + b) % mod in c_set or (a + m * b) % mod in d_set)
    return (
        len(set(AA)) == 11
        and len(set(BB)) == 11
        and len(set(CC)) == len(C)
        and len(set(DD)) == len(D)
        and covered == 121
    )


def bitmask(seq):
    val = 0
    for x in seq:
        val |= 1 << x
    return val


def build_strict_c_rows_q17(cover, m):
    q = 17
    A, B, C, D = cover
    d_set = set(D)
    rows = []
    for x, y in product(A, B):
        if (x + m * y) % q in d_set:
            continue
        c = (x + y) % q
        eq = {("A", x): 1, ("B", y): 1, ("C", c): q - 1}
        rhs = (-((x + y) // q)) % q
        rows.append((c, eq, rhs))
    return rows


def solve_strict_c_mod17(rows, drop_mask):
    q = 17
    basis = {}
    for i, (c, eq, rhs) in enumerate(rows):
        if (drop_mask >> c) & 1:
            continue
        r = eq.copy()
        z = rhs
        u = {i: 1}
        while r:
            piv = max(r)
            if piv not in basis:
                inv = pow(r[piv], -1, q)
                basis[piv] = (
                    {k: (v * inv) % q for k, v in r.items()},
                    (z * inv) % q,
                    {j: (v * inv) % q for j, v in u.items()},
                )
                break
            b_row, b_rhs, b_u = basis[piv]
            factor = r[piv]
            z = (z - factor * b_rhs) % q
            for k, v in b_row.items():
                nv = (r.get(k, 0) - factor * v) % q
                if nv:
                    r[k] = nv
                elif k in r:
                    del r[k]
            for j, v in b_u.items():
                nv = (u.get(j, 0) - factor * v) % q
                if nv:
                    u[j] = nv
                elif j in u:
                    del u[j]
        else:
            if z != 0:
                coeff = Counter()
                chk_rhs = 0
                support = 0
                for j, v in u.items():
                    cj, eqj, rhsj = rows[j]
                    support |= 1 << cj
                    for k, val in eqj.items():
                        coeff[k] += v * val
                    chk_rhs += v * rhsj
                if any(v % q for v in coeff.values()) or chk_rhs % q != z:
                    raise ValueError("invalid q=17 certificate")
                return False, support
    return True, 0


def verify_extra_c_lb_orbit(cover, m, expected_lb):
    rows = build_strict_c_rows_q17(cover, m)
    C = cover[2]
    conflicts = []
    for k in range(expected_lb + 1):
        for drop in combinations(C, k):
            dm = bitmask(drop)
            if any((dm & f) == 0 for f in conflicts):
                continue
            ok, supp = solve_strict_c_mod17(rows, dm)
            if ok:
                return k == expected_lb
            if supp == 0 or (dm & supp) != 0:
                return False
            conflicts = [f for f in conflicts if (f & supp) != supp]
            conflicts.append(supp)
    return False


def cover_orbit_key(cover, dilation=1):
    return tuple(tuple(sorted((x * dilation) % 17 for x in part)) for part in cover)


def verify_ap_single_residue(repo_dir, errors):
    ref_ap_path = repo_dir.joinpath(
        "erdos-203/astra63-frontier/waves48-63-audit-notes/wave79/review/m2/ap_small_primes.json"
    )
    ind_ap_path = repo_dir.joinpath(
        "erdos-203/astra63-frontier/waves48-63-audit-notes/wave80/review/ap/independent.json"
    )
    if not require(ref_ap_path.is_file(), f"missing {ref_ap_path}", errors):
        return {}
    if not require(ind_ap_path.is_file(), f"missing {ind_ap_path}", errors):
        return {}
    ref_data = json.loads(ref_ap_path.read_text(encoding="utf-8"))
    ind_data = json.loads(ind_ap_path.read_text(encoding="utf-8"))

    small_primes = (13, 17, 19, 23, 29, 31, 37, 41)
    base_cases = []
    for q in small_primes:
        for k in range(1, 5):
            if max(11, 19 - 2 * k, 2 * k + 1) >= q:
                continue
            A = list(range(-5, 6))
            B = list(range(-5, 6))
            C = {x % q for x in range(k - 9, 10 - k)}
            D = {x % q for x in range(-k, k + 1)}
            legal = [
                m
                for m in range(q)
                if all((a + b) % q in C or (a + m * b) % q in D for a, b in product(A, B))
            ]
            require(legal == [q - 1], f"unexpected base slopes at q={q}, k={k}: {legal}", errors)
            base_cases.append({"q": q, "k": k, "cover_slopes": legal})
    require(len(base_cases) == 28, f"expected 28 base cases, got {len(base_cases)}", errors)
    require(base_cases == ref_data["finite_base_slope_cases"], "28 base cases mismatch vs w79", errors)

    configs_tested = 0
    necessary_consistent = 0
    full_covers = 0
    per_prime_configs = Counter()
    per_prime_necessary = Counter()
    surviving_keys = set()

    for q in (13, 17, 19):
        for k in range(1, 5):
            if q <= max(11, 19 - 2 * k, 2 * k + 1):
                continue
            C_base = list(range(k - 9, 10 - k))
            D_base = list(range(-k, k + 1))
            for fam, vals in (("C", C_base), ("D", D_base)):
                used = {v % q for v in vals}
                for z in range(q):
                    if z in used:
                        continue
                    for t in range(1, q):
                        configs_tested += 1
                        per_prime_configs[q] += 1
                        _C, _D, rows = build_ap_options(q, k, ((fam, z),), t)
                        basis = initial_mandatory_basis(q, rows)
                        if basis is None:
                            continue
                        necessary_consistent += 1
                        per_prime_necessary[q] += 1
                        surviving_keys.add((q, k, fam, z, t))
                        if solve_disjunction(q, rows, basis) is not None:
                            full_covers += 1

    ref_keys = set()
    for block in ind_data:
        for fam in ("C", "D"):
            for entry in block["new"][fam]:
                ref_keys.add((block["q"], block["k"], fam, entry["z"], entry["t"]))

    require(configs_tested == 2040, f"expected 2040 configs, got {configs_tested}", errors)
    require(necessary_consistent == 92, f"expected 92 necessary, got {necessary_consistent}", errors)
    require(full_covers == 0, f"expected 0 covers, got {full_covers}", errors)
    require(surviving_keys == ref_keys, "AP single-residue surviving keys mismatch", errors)

    return {
        "base_cases_verified": len(base_cases),
        "configs_tested": configs_tested,
        "necessary_consistent": necessary_consistent,
        "full_covers": full_covers,
        "per_prime_configs": {str(k): v for k, v in sorted(per_prime_configs.items())},
        "per_prime_necessary": {str(k): v for k, v in sorted(per_prime_necessary.items())},
    }


def verify_q17_audit(repo_dir, errors):
    q = 17
    n = q * q
    w79_dir = repo_dir.joinpath("erdos-203/astra63-frontier/waves48-63-audit-notes/wave79/review/q17")
    w80_dir = repo_dir.joinpath("erdos-203/astra63-frontier/waves48-63-audit-notes/wave80/review/q17")
    w81_path = repo_dir.joinpath(
        "erdos-203/astra63-frontier/waves48-63-audit-notes/wave81/review/ap/q17_independent.json"
    )
    cert_path = w79_dir.joinpath("independent_q17.json")
    relax_path = w79_dir.joinpath("exact_relaxation.json")
    witness_path = w80_dir.joinpath("independent_witness.json")
    live_path = w80_dir.joinpath("live_t05.json")
    for p in (cert_path, relax_path, witness_path, live_path, w81_path):
        if not require(p.is_file(), f"missing {p}", errors):
            return {}

    cert_data = json.loads(cert_path.read_text(encoding="utf-8"))
    relax_data = json.loads(relax_path.read_text(encoding="utf-8"))
    witness_data = json.loads(witness_path.read_text(encoding="utf-8"))
    live_data = json.loads(live_path.read_text(encoding="utf-8"))
    w81_data = json.loads(w81_path.read_text(encoding="utf-8"))

    covers_verified = 0
    for shape_row in cert_data:
        m = shape_row["m"]
        shape = shape_row["shape"]
        seen = set()
        for entry in shape_row["entries"]:
            A, B, C, D = (set(part) for part in entry["cover"])
            key = tuple(tuple(sorted(s)) for s in (A, B, C, D))
            require(key not in seen, "duplicate q=17 cover", errors)
            seen.add(key)
            require([len(s) for s in (A, B, C, D)] == shape, "q=17 shape mismatch", errors)
            require(
                all((x + y) % q in C or (x + m * y) % q in D for x, y in product(A, B)),
                "invalid F_17 cover",
                errors,
            )
            cert = entry["certificate"]
            coeff = Counter()
            rhs = 0
            for x, y, z, c in cert["rows"]:
                coeff[("A", x)] += c
                coeff[("B", y)] += c
                coeff[("C", z)] -= c
                rhs -= c * ((x + y) // q)
            require(
                (not any(v % q for v in coeff.values())) and rhs % q == cert["rhs_mod17"] and rhs % q != 0,
                "invalid q=17 modular cert",
                errors,
            )
            covers_verified += 1
        require(len(seen) == shape_row["full"], "q=17 shape full count mismatch", errors)

    pure_c_verified = 0
    orbits_verified = 0
    for shape_row, relax_row, live_shape, ref_ind in zip(
        cert_data, relax_data, live_data["shapes"], w81_data
    ):
        original = {cover_orbit_key(x["cover"]) for x in shape_row["entries"]}
        seen_orbits = set()
        sizes = []
        for rv, pv, sv in zip(
            relax_row["orbits"], shape_row["replacement_witnesses"], live_shape["orbits_detail"]
        ):
            ck = cover_orbit_key(rv["cover"])
            orbit = {cover_orbit_key(ck, d) for d in range(1, q)}
            seen_orbits |= orbit
            sizes.append(len(orbit))
            u = pv["pure_c_witness"]
            c_set = set(u["C"])
            ok_pure = (
                (not u["D"])
                and u["size"] == len(u["C"])
                and u["size"] >= sv["best_unrestricted"]
                and all((x + y) % n in c_set for x, y in product(u["A"], u["B"]))
            )
            require(ok_pure, "pure-C witness verification failed", errors)
            pure_c_verified += 1
            ok_lb = verify_extra_c_lb_orbit(tuple(tuple(part) for part in rv["cover"]), relax_row["m"], rv["exact_relaxation_minimum"])
            require(ok_lb, "orbit extra_c_lb verification failed", errors)
            orbits_verified += 1
        require(seen_orbits == original, "q=17 orbit partition incomplete", errors)
        require(sizes == ref_ind["orbit_sizes"], "q=17 orbit sizes mismatch", errors)

    strict_drops = 0
    ties = 0
    upper_only = 0
    for sb in live_data["shapes"]:
        base_cd = sb["base_cd_size"]
        for od in sb["orbits_detail"]:
            diff = (base_cd + od["extra_c_lb"]) - od["best_unrestricted"]
            if diff > 0:
                strict_drops += 1
            elif diff == 0:
                ties += 1
            else:
                upper_only += 1

    mw = witness_data["mixed_witness"]
    c_set = set(mw["C"])
    d_set = set(mw["D"])
    pairs_covered = sum(
        1 for x, y in product(mw["A"], mw["B"]) if (x + y) % n in c_set or (x + mw["lift_m"] * y) % n in d_set
    )

    require(covers_verified == 224, f"expected 224 covers, got {covers_verified}", errors)
    require(orbits_verified == 20, f"expected 20 orbits, got {orbits_verified}", errors)
    require(pure_c_verified == 20, f"expected 20 pure-C witnesses, got {pure_c_verified}", errors)
    require((strict_drops, ties, upper_only) == (8, 9, 3), f"expected (8,9,3), got {(strict_drops, ties, upper_only)}", errors)
    require(ties == 9, f"expected tie_fixed_lb_orbits=9, got {ties}", errors)
    require(pairs_covered == 99 and mw["size"] == 23 and mw["lift_m"] == 97, "mixed 23-slot witness mismatch", errors)

    return {
        "covers_verified": covers_verified,
        "orbits_verified": orbits_verified,
        "pure_c_witnesses_verified": pure_c_verified,
        "strict_drops": strict_drops,
        "tie_fixed_lb_orbits": ties,
        "upper_only": upper_only,
        "mixed_23slot_pairs_covered": pairs_covered,
        "mixed_23slot_lift_m": mw["lift_m"],
    }


def verify_ap_two_residue(repo_dir, errors):
    ref_path = repo_dir.joinpath(
        "erdos-203/astra63-frontier/waves48-63-audit-notes/wave81/review/ap/two_residue_extension.jsonl"
    )
    if not require(ref_path.is_file(), f"missing {ref_path}", errors):
        return {}
    ref_rows = [json.loads(line) for line in ref_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    ref_by_qk = {(r["q"], r["k"]): (r["configs"], r["necessary"], r["covers"]) for r in ref_rows}

    total_configs = 0
    total_necessary = 0
    total_covers = 0
    sat_verified = 0
    sat_pairs = set()
    rows_out = []

    for q in (13, 17, 19):
        for k in range(1, 5):
            if q <= max(11, 19 - 2 * k, 2 * k + 1):
                continue
            new_items = [
                (fam, z)
                for fam, vs in (("C", list(range(k - 9, 10 - k))), ("D", list(range(-k, k + 1))))
                for z in range(q)
                if z not in {v % q for v in vs}
            ]
            n_cfg = 0
            n_nec = 0
            n_cov = 0
            for pair in combinations(new_items, 2):
                for t in range(1, q):
                    n_cfg += 1
                    C, D, rows = build_ap_options(q, k, pair, t)
                    basis = initial_mandatory_basis(q, rows)
                    if basis is None:
                        continue
                    n_nec += 1
                    sol = solve_disjunction(q, rows, basis)
                    if sol is not None:
                        n_cov += 1
                        if extract_and_verify_ap_solution(q, C, D, sol, t):
                            sat_verified += 1
                            sat_pairs.add((q, k, tuple(pair)))
            require((n_cfg, n_nec, n_cov) == ref_by_qk.get((q, k)), f"two-residue mismatch at q={q}, k={k}", errors)
            total_configs += n_cfg
            total_necessary += n_nec
            total_covers += n_cov
            rows_out.append({"q": q, "k": k, "configs": n_cfg, "necessary": n_nec, "covers": n_cov})

    require(total_configs == 15564, f"expected 15564 configs, got {total_configs}", errors)
    require(total_necessary == 1102, f"expected 1102 necessary, got {total_necessary}", errors)
    require(total_covers == 18 and sat_verified == 18, f"expected 18 verified covers, got {total_covers}/{sat_verified}", errors)
    require(sat_pairs == {(19, 1, (("C", 9), ("C", 10)))}, f"unexpected sat pairs: {sat_pairs}", errors)

    return {
        "configs_tested": total_configs,
        "necessary_consistent": total_necessary,
        "full_covers": total_covers,
        "sat_cases_verified": sat_verified,
        "sat_projection_pair": [["C", 9], ["C", 10]],
        "table": rows_out,
    }


def verify_analytic_22slot(errors):
    primes = (19, 23, 29, 31, 37)
    instances = 0
    for q in primes:
        for r in (1, 2):
            mod = q ** r
            for m in range(q - 1, mod, q):
                A = tuple(x % mod for x in range(-5, 6))
                B = tuple(x % mod for x in range(-5, 6))
                C = tuple(x % mod for x in range(-8, 11))
                D = tuple((a + m * b) % mod for a, b in ((-5, -5), (-5, -4), (-4, -5)))
                c_set = set(C)
                d_set = set(D)
                ok = (
                    len(C) == 19
                    and len(D) == 3
                    and len({x % q for x in C}) == 19
                    and {x % q for x in D} == {0, 1, q - 1}
                    and all((a + b) % mod in c_set or (a + m * b) % mod in d_set for a, b in product(A, B))
                )
                require(ok, f"analytic 22-slot failed at q={q}, r={r}, m={m}", errors)
                instances += 1
        mod = q ** 3
        for m in (q - 1, 2 * q - 1, mod - q - 1, mod - 1):
            A = tuple(x % mod for x in range(-5, 6))
            B = tuple(x % mod for x in range(-5, 6))
            C = tuple(x % mod for x in range(-8, 11))
            D = tuple((a + m * b) % mod for a, b in ((-5, -5), (-5, -4), (-4, -5)))
            c_set = set(C)
            d_set = set(D)
            ok = (
                len({x % q for x in C}) == 19
                and {x % q for x in D} == {0, 1, q - 1}
                and all((a + b) % mod in c_set or (a + m * b) % mod in d_set for a, b in product(A, B))
            )
            require(ok, f"analytic 22-slot r=3 failed at q={q}, m={m}", errors)
            instances += 1
    require(instances == 164, f"expected 164 analytic instances, got {instances}", errors)
    return {
        "primes": list(primes),
        "r_values": [1, 2, 3],
        "instances_verified": instances,
        "output_slots": 22,
    }


def main():
    t0_ns = time.monotonic_ns()
    parser = argparse.ArgumentParser(
        description="Wave 83 Track T05: Compact M6 2,136 & AP Regression."
    )
    parser.add_argument("--repo", required=True, help="Path to repository checkout")
    parser.add_argument("--out", required=True, help="Path to output JSON file")
    args = parser.parse_args()

    errors = []
    ast_info = check_ast_and_eol(__file__, errors)
    repo_dir = Path(args.repo)
    require(repo_dir.is_dir(), f"repo directory not found: {repo_dir}", errors)

    m6 = verify_m6_section(repo_dir, errors) if repo_dir.is_dir() else {}
    ap_single = verify_ap_single_residue(repo_dir, errors) if repo_dir.is_dir() else {}
    q17 = verify_q17_audit(repo_dir, errors) if repo_dir.is_dir() else {}
    ap_two = verify_ap_two_residue(repo_dir, errors) if repo_dir.is_dir() else {}
    analytic_22 = verify_analytic_22slot(errors)

    elapsed_ms = (time.monotonic_ns() - t0_ns) // 1000000

    checks = {
        "ast_0_0_0": bool(ast_info["floats"] == 0 and ast_info["asserts"] == 0 and ast_info["divs"] == 0),
        "line_endings_lf_only": bool(ast_info["crlf"] == 0 and ast_info["bare_cr"] == 0),
        "m6_q13_capacity_128_verified": bool(m6.get("q13_fresh_capacity_matches") == 128),
        "m6_w64_abstract_1412_verified": bool(m6.get("width_64_models", {}).get("abstract", {}).get("K_min") == 1412),
        "m6_w64_step_a_1424_verified": bool(m6.get("width_64_models", {}).get("step_a_forbid4", {}).get("K_min") == 1424),
        "m6_w64_step_b_1503_verified": bool(m6.get("width_64_models", {}).get("step_b_forbid8", {}).get("K_min") == 1503),
        "m6_w128_trivial_2132_verified": bool(m6.get("width_128_models", {}).get("trivial_no_cofactor", {}).get("K_min") == 2132),
        "m6_w128_single_2135_verified": bool(m6.get("width_128_models", {}).get("single_atom_cofactor", {}).get("K_min") == 2135),
        "m6_w128_multi_2136_verified": bool(
            m6.get("width_128_models", {}).get("council_multi_atom_cofactor", {}).get("K_min") == 2136
            and m6.get("width_128_models", {}).get("council_multi_atom_cofactor", {}).get("deficit_at_K_minus_1") == "38921423/13676562900".replace("/", chr(47))
        ),
        "ap_single_28_2040_92_0_verified": bool(
            ap_single.get("base_cases_verified") == 28
            and ap_single.get("configs_tested") == 2040
            and ap_single.get("necessary_consistent") == 92
            and ap_single.get("full_covers") == 0
        ),
        "q17_224_20_8_9_3_verified": bool(
            q17.get("covers_verified") == 224
            and q17.get("orbits_verified") == 20
            and q17.get("strict_drops") == 8
            and q17.get("tie_fixed_lb_orbits") == 9
            and q17.get("upper_only") == 3
            and q17.get("mixed_23slot_pairs_covered") == 99
        ),
        "ap_two_residue_15564_1102_18_verified": bool(
            ap_two.get("configs_tested") == 15564
            and ap_two.get("necessary_consistent") == 1102
            and ap_two.get("full_covers") == 18
        ),
        "analytic_22slot_164_verified": bool(analytic_22.get("instances_verified") == 164),
        "no_errors": bool(len(errors) == 0),
        "b1_b5_status_open": True,
    }
    all_ok = all(type(v) is bool and v is True for v in checks.values())

    result = {
        "track": "W83_T05",
        "status": "PASS" if all_ok else "FAIL",
        "elapsed_ms": elapsed_ms,
        "errors": errors,
        "ast_counts": {
            "floats": ast_info["floats"],
            "asserts": ast_info["asserts"],
            "divs": ast_info["divs"],
        },
        "line_endings": {
            "crlf": ast_info["crlf"],
            "bare_cr": ast_info["bare_cr"],
        },
        "b1_b5_all_open": True,
        "m6_bounds": m6,
        "ap_single_residue": ap_single,
        "q17_audit": q17,
        "ap_two_residue_extension": ap_two,
        "analytic_22slot_cover_family": analytic_22,
        "checks": checks,
    }

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    sys.stdout.write(json.dumps(result, separators=(",", ":")) + "\n")
    if not all_ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
