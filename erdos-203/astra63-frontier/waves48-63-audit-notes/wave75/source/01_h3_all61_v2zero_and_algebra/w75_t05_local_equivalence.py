import os
#!/usr/bin/env python3
"""Wave 75 Track 5: Reconciled 529-root verification, geometric equivalence of 552 covers,
and exact mod-q^2 Hensel lifting linear obstruction check.

Zero floating-point arithmetic throughout.
"""
from collections import Counter, defaultdict
from pathlib import Path
import json
import hashlib
from math import comb

REPO = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w75"))
BASE = REPO.joinpath('erdos-203/astra63-frontier/waves48-63-audit-notes')
SMALL_LOG = BASE.joinpath('wave67/review/derived-h3/small_geometry.log')
DET_LOG = BASE.joinpath('wave74/review/algebra/check_h3_det_content.log')
W67_SUMMARY = BASE.joinpath('wave67/source/01_h3_reciprocal_9_candidates/h3_all10_reciprocal_summary.json')
CACHE_W66 = BASE.joinpath('wave67/review/derived-ecpp/historical_cache_w66.json')
LEDGER_48 = BASE.joinpath('wave73/source/01_h3_full_48_support_ledger/h3_support_all48.jsonl')


def mask_to_set(mask, q):
    return frozenset(i for i in range(q) if (mask >> i) & 1)


def set_to_mask(S):
    m = 0
    for x in S:
        m |= 1 << x
    return m


def dilate_set(S, lam, q):
    return frozenset((lam * x) % q for x in S)


def comp_set(S, q):
    return frozenset(i for i in range(q) if i not in S)


def check_cover(A, B, C, D, q, m):
    for x in A:
        for y in B:
            if (x + y) % q not in C and (x + m * y) % q not in D:
                return False
    return True


def verify_reconciliation():
    if hashlib.sha256(CACHE_W66.read_bytes()).hexdigest() != 'b336a3e54c91337dcce98030817fc76f7dd3decb2ac91f72fae2bf1c98d938bd':

        raise RuntimeError('CACHE_W66 sha256 mismatch')
    hist = json.loads(CACHE_W66.read_text())['tested']
    ledger = [json.loads(l) for l in LEDGER_48.read_text().splitlines()]
    lkeys = [(r['row'], tuple(r['tup']), int(q), m) for r in ledger for q, roots in r['roots'].items() for m in roots]
    hkeys = [(i, tuple(t), q, m) for i, t, q, m, *_ in hist]
    if not (len(lkeys) == len(set(lkeys)) == len(hkeys) == len(set(hkeys)) == 511):
        raise RuntimeError('Verification check failed')
    if not (set(lkeys) == set(hkeys)):
        raise RuntimeError('Verification check failed')

    counts = Counter()
    survivors = set()
    for ridx, tup, q, m in hkeys:
        a, b, c, d = tup
        if max(tup) > q:
            k = 'SIZE_EXCEEDS_Q'
        elif c == q or d == q:
            k = 'TRIVIAL_FULL_DIAG_SCOPE'
        elif a == q or b == q:
            k = 'FULL_AXIS_CD_EXCL'
        elif c == q - 1 or d == q - 1:
            k = 'NEAR_FULL_DIAG_EXCL'
        else:
            k0 = sum(comb(c, b - 1 - j) * comb(d, j) * pow(m, j, q)
                     for j in range(max(0, b - 1 - c), min(b - 1, d) + 1)) % q
            k = 'K0_NONZERO_EXCL' if k0 else 'SURVIVES_GEOM_AND_K0'
            if not k0:
                survivors.add((ridx, tup, q, m))
        counts[k] += 1

    # Count extra 61-shape M3 rank-drop roots from check_h3_det_content.log
    extra_roots = 0
    extra_k0_zero = 0
    extra_primes = set()
    for line in DET_LOG.read_text().splitlines():
        if line.startswith('EXTRA TEST '):
            parts = line.split()
            q = int(parts[6])
            rc = int(parts[8])
            k0z = int(parts[10])
            extra_primes.add(q)
            extra_roots += rc
            extra_k0_zero += k0z

    if not (extra_roots == 18):
        raise RuntimeError(f'Expected 18 extra roots, got {extra_roots}')
    if not (extra_k0_zero == 1):
        raise RuntimeError(f'Expected 1 extra K0=0 root, got {extra_k0_zero}')
    if not (len(extra_primes) == 17):
        raise RuntimeError(f'Expected 17 extra primes, got {len(extra_primes)}')
    print(f'[RECONCILIATION] 511-root partition: {dict(sorted(counts.items()))}')
    print(f'[RECONCILIATION] Extra 61-shape M3 rank-drop roots: {extra_roots} ({len(extra_primes)} primes), '
          f'K0!=0: {extra_roots - extra_k0_zero}, K0=0: {extra_k0_zero} (eliminated by W67 remainder)')
    print(f'[RECONCILIATION] Total reconciled roots: {len(hkeys) + extra_roots}')
    return survivors


def load_covers():
    cases = defaultdict(list)
    for line in SMALL_LOG.read_text().splitlines():
        if line.startswith('cover '):
            parts = line.split()
            q, m, a, b, c, d = map(int, parts[1:7])
            mA, mB, mC, mD = map(int, parts[7:11])
            A = mask_to_set(mA, q)
            B = mask_to_set(mB, q)
            C = mask_to_set(mC, q)
            D = mask_to_set(mD, q)
            if not ((len(A), len(B), len(C), len(D)) == (a, b, c, d)):
                raise RuntimeError('Verification check failed')
            if not (all(sum(S) % q == 0 for S in (A, B, C, D))):
                raise RuntimeError('Verification check failed')
            if not (check_cover(A, B, C, D, q, m)):
                raise RuntimeError('Verification check failed')
            cases[((a, b, c, d), q, m)].append((A, B, C, D))
    total = sum(len(v) for v in cases.values())
    if not (total == 552):
        raise RuntimeError(f'Expected 552 covers, got {total}')
    return cases


def rref_consistent(rows, nvars, q):
    """Exact Gaussian elimination over F_q. Each row is (coeffs_list, rhs).
    Returns (is_consistent, rank, nullity).
    """
    mat = [list(r) + [rhs % q] for r, rhs in rows]
    r = 0
    for j in range(nvars):
        p = next((i for i in range(r, len(mat)) if mat[i][j] % q != 0), None)
        if p is None:
            continue
        mat[r], mat[p] = mat[p], mat[r]
        inv = pow(mat[r][j] % q, -1, q)
        mat[r] = [(x * inv) % q for x in mat[r]]
        for i in range(len(mat)):
            if i != r and mat[i][j] % q != 0:
                v = mat[i][j]
                mat[i] = [(x - v * y) % q for x, y in zip(mat[i], mat[r])]
        r += 1
    inconsistent = any(mat[i][-1] % q != 0 for i in range(r, len(mat)))
    return (not inconsistent), r, nvars - r


def check_mod_q2_lift_obstruction(A, B, C, D, q, m, allow_delta_m=True):
    """Check whether the strictly-covered pairs (x, y) in A x B have a consistent
    mod-q^2 lift linear system over F_q.

    Represent each lifted element z' in Z/q^2 Z as z + q * delta_z with z in [0, q-1], delta_z in F_q.
    If x+y in C and x+my not in D:
        delta_x + delta_y - delta_c = -((x+y) // q) mod q
    If x+my in D and x+y not in C:
        delta_x + m*delta_y - delta_d + y*delta_m = -((x+m*y) // q) mod q

    If this linear subsystem is inconsistent, NO mod-q^2 lift exists!
    """
    A_list = sorted(A)
    B_list = sorted(B)
    C_list = sorted(C)
    D_list = sorted(D)
    idxA = {x: i for i, x in enumerate(A_list)}
    idxB = {y: len(A_list) + i for i, y in enumerate(B_list)}
    offC = len(A_list) + len(B_list)
    idxC = {c: offC + i for i, c in enumerate(C_list)}
    offD = offC + len(C_list)
    idxD = {d: offD + i for i, d in enumerate(D_list)}
    nvars = offD + len(D_list) + (1 if allow_delta_m else 0)
    idx_m = nvars - 1 if allow_delta_m else None

    rows = []
    strict_c = 0
    strict_d = 0
    both = 0
    for x in A_list:
        for y in B_list:
            s_raw = x + y
            s = s_raw % q
            t_raw = x + m * y
            t = t_raw % q
            inC = s in C
            inD = t in D
            if not (inC or inD):
                raise RuntimeError('Verification check failed')
            if inC and not inD:
                strict_c += 1
                row = [0] * nvars
                row[idxA[x]] = 1
                row[idxB[y]] = 1
                row[idxC[s]] = q - 1
                rhs = (-(s_raw // q)) % q
                rows.append((row, rhs))
            elif inD and not inC:
                strict_d += 1
                row = [0] * nvars
                row[idxA[x]] = 1
                row[idxB[y]] = m % q
                row[idxD[t]] = q - 1
                if allow_delta_m:
                    row[idx_m] = y % q
                rhs = (-(t_raw // q)) % q
                rows.append((row, rhs))
            else:
                both += 1

    ok, rank, nullity = rref_consistent(rows, nvars, q)
    return ok, rank, nullity, len(rows), strict_c, strict_d, both


def analyze_covers(cases):
    print('\n=== GEOMETRIC EQUIVALENCE & SYMMETRY ANALYSIS ===')
    all_orbits = {}
    for key in sorted(cases.keys()):
        tup, q, m = key
        covers = cases[key]
        unseen = set(covers)
        orbits = []
        while unseen:
            rep = min(unseen, key=lambda r: tuple(set_to_mask(S) for S in r))
            orb = set()
            stabs = []
            for lam in range(1, q):
                img = tuple(dilate_set(S, lam, q) for S in rep)
                orb.add(img)
                if img == rep:
                    stabs.append(lam)
            orbits.append((rep, orb, stabs))
            unseen -= orb
        orbits.sort(key=lambda x: (len(x[1]), tuple(set_to_mask(S) for S in x[0])))
        all_orbits[key] = orbits
        size_dist = Counter(len(o[1]) for o in orbits)
        stab_desc = Counter(tuple(o[2]) for o in orbits)
        print(f'\nCase {tup} q={q} m={m}: {len(covers)} centered covers -> {len(orbits)} dilation orbits')
        print(f'  Orbit size distribution: {dict(sorted(size_dist.items()))}')
        print(f'  Stabilizers in F_q*: {dict(sorted(stab_desc.items()))}')
        print(f'  2*m mod q = {(2 * m) % q} (self-complementary slope iff 1)')

        # Check within-case overlap counts and mod-q^2 lift obstruction per orbit
        overlap_counts = Counter()
        lift_free_ok = 0
        lift_zero_ok = 0
        for idx, (rep, orb, stabs) in enumerate(orbits):
            A, B, C, D = rep
            ok_free, r_free, n_free, eqs, sc, sd, both = check_mod_q2_lift_obstruction(
                A, B, C, D, q, m, allow_delta_m=True
            )
            ok_zero, r_zero, n_zero, _, _, _, _ = check_mod_q2_lift_obstruction(
                A, B, C, D, q, m, allow_delta_m=False
            )
            if ok_free:
                # Fix affine gauge: delta_A[0]=0, delta_A[1]=0, delta_B[0]=0
                A_l, B_l, C_l, D_l = sorted(A), sorted(B), sorted(C), sorted(D)
                idxA = {x: i for i, x in enumerate(A_l)}
                idxB = {y: len(A_l) + i for i, y in enumerate(B_l)}
                offC = len(A_l) + len(B_l)
                idxC = {c: offC + i for i, c in enumerate(C_l)}
                offD = offC + len(C_l)
                idxD = {d: offD + i for i, d in enumerate(D_l)}
                nvars = offD + len(D_l) + 1
                idx_m = nvars - 1
                grows = []
                both_pairs = []
                for x in A_l:
                    for y in B_l:
                        sr, tr = x + y, x + m * y
                        s, t = sr % q, tr % q
                        inC, inD = s in C, t in D
                        if inC and not inD:
                            rr = [0] * nvars
                            rr[idxA[x]], rr[idxB[y]], rr[idxC[s]] = 1, 1, q - 1
                            grows.append((rr, (-(sr // q)) % q))
                        elif inD and not inC:
                            rr = [0] * nvars
                            rr[idxA[x]], rr[idxB[y]], rr[idxD[t]], rr[idx_m] = 1, m % q, q - 1, y % q
                            grows.append((rr, (-(tr // q)) % q))
                        else:
                            both_pairs.append((x, y, sr, s, tr, t))
                for gi in (0, 1, len(A_l)):
                    rr = [0] * nvars
                    rr[gi] = 1
                    grows.append((rr, 0))
                mat = [list(r) + [rhs % q] for r, rhs in grows]
                rr_i = 0
                for j in range(nvars):
                    p = next((i for i in range(rr_i, len(mat)) if mat[i][j] % q != 0), None)
                    if p is None:
                        continue
                    mat[rr_i], mat[p] = mat[p], mat[rr_i]
                    inv = pow(mat[rr_i][j] % q, -1, q)
                    mat[rr_i] = [(z * inv) % q for z in mat[rr_i]]
                    for i in range(len(mat)):
                        if i != rr_i and mat[i][j] % q != 0:
                            v = mat[i][j]
                            mat[i] = [(z - v * w) % q for z, w in zip(mat[i], mat[rr_i])]
                    rr_i += 1
                if not (rr_i == nvars and not any(mat[i][-1] % q != 0 for i in range(rr_i, len(mat)))):
                    raise RuntimeError('Verification check failed')
                sol = [mat[i][-1] for i in range(nvars)]
                dm = sol[idx_m]
                failed = sum(
                    1 for x, y, sr, s, tr, t in both_pairs
                    if not (
                        (sol[idxA[x]] + sol[idxB[y]] - sol[idxC[s]] + (sr // q)) % q == 0
                        or (sol[idxA[x]] + m * sol[idxB[y]] - sol[idxD[t]] + y * dm + (tr // q)) % q == 0
                    )
                )
                print(f'      -> gauge-fixed full-rank ({rr_i}/{nvars}), forced delta_m={dm}, '
                      f'doubly-covered failed={failed}/{len(both_pairs)} '
                      f'({"OBSTRUCTED" if failed else "LIFTS"})')
            overlap_counts[both] += 1
            if ok_free:
                lift_free_ok += 1
            if ok_zero:
                lift_zero_ok += 1
        print(f'  Overlap count |{{x+y in C & x+my in D}}| across orbits: {dict(sorted(overlap_counts.items()))}')
        print(f'  mod-q^2 linear subsystem consistent (delta_m free): {lift_free_ok}/{len(orbits)} orbits')
        print(f'  mod-q^2 linear subsystem consistent (delta_m = 0):  {lift_zero_ok}/{len(orbits)} orbits')

        # Detailed print for first few orbits of small cases
        for idx, (rep, orb, stabs) in enumerate(orbits):
            A, B, C, D = rep
            ok_free, r_free, n_free, eqs, sc, sd, both = check_mod_q2_lift_obstruction(
                A, B, C, D, q, m, allow_delta_m=True
            )
            if len(orbits) <= 12:
                print(f'    orb[{idx:2d}] |orb|={len(orb):2d} stab={stabs} '
                      f'strictC={sc} strictD={sd} both={both} eqs={eqs} '
                      f'rank={r_free} null={n_free} lift_free={ok_free}')

    # Check exact complement involution (A, B, C, D) -> (F_q \ C, -B, F_q \ A, D)
    # Preserves m iff 2*m == 1 mod q
    print('\n=== CROSS-CASE COMPLEMENT SYMMETRY: (A, B, C, D) -> (F_q \\ C, -B, F_q \\ A, D) ===')
    for (a, b, c, d), q, m in sorted(cases.keys()):
        if (2 * m) % q != 1:
            continue
        src_key = ((a, b, c, d), q, m)
        dst_key = ((q - c, b, q - a, d), q, m)
        if dst_key not in cases or src_key >= dst_key:
            continue
        dst_set = set(cases[dst_key])
        matched = 0
        for (A, B, C, D) in cases[src_key]:
            img = (comp_set(C, q), dilate_set(B, q - 1, q), comp_set(A, q), D)
            if img in dst_set:
                matched += 1
        print(f'  {src_key} <-> {dst_key}: {matched}/{len(cases[src_key])} covers mapped bijectively!')

    total_dil_orbits = sum(len(v) for v in all_orbits.values())
    # Deduplicate across complement pairs:
    # Row 4 (1) + Row 13 <-> Row 24 (10) + Row 26 <-> Row 39 (11) = 22
    print(f'\nTotal dilation/affine orbits across 5 cases: {total_dil_orbits}')
    print(f'Total inequivalent families modulo affine + complement involution: '
          f'{len(all_orbits[((4, 11, 7, 6), 13, 2)]) + len(all_orbits[((6, 11, 9, 6), 17, 9)]) + len(all_orbits[((8, 11, 9, 8), 19, 10)])}')


def main():
    verify_reconciliation()
    cases = load_covers()
    analyze_covers(cases)


if __name__ == '__main__':
    main()
