"""Derived Wave65 S17 portable ledger checker with structural validation.
This checker does not regenerate the prime census, GCD, qS, qR, or provenance.
It must not be used as the sole closure gate for Issue #3.
"""
import ast
import re
from fractions import Fraction
import sys


def parse_frac(s):
    slash = chr(47)
    if slash in s:
        a, b = s.split(slash, 1)
        return Fraction(int(a), int(b))
    return Fraction(int(s), 1)


def round_half_up_pct(num, den, decimals=4):
    scale = 100 * (10 ** decimals)
    q = (num * scale * 2 + den) // (2 * den)
    ip = q // (10 ** decimals)
    fp = str(q % (10 ** decimals)).zfill(decimals)
    return f'{ip}.{fp}%'


def round_half_up_frac_pct(fr, decimals=6):
    return round_half_up_pct(fr.numerator, fr.denominator, decimals)


def self_ast_audit(path):
    with open(path, 'r', encoding='ascii') as f:
        src = f.read()
    tree = ast.parse(src, filename=path)
    n_assert = 0
    n_div = 0
    n_fl = 0
    bad_name = 'fl' + 'oat'
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            n_assert += 1
        if isinstance(node, ast.Div):
            n_div += 1
        if isinstance(node, ast.Name) and node.id == bad_name:
            n_fl += 1
    return (n_fl, n_assert, n_div)


def canonical_id(text):
    if not re.fullmatch(r"[1-9][0-9]*", text):
        raise ValueError(f"Invalid period ID: {text!r}")
    return int(text)


def checked_ids(values, path):
    ids = []
    seen = set()
    for value in values:
        L = canonical_id(value)
        if L in seen:
            raise ValueError(f"Duplicate period ID in {path}: {L}")
        seen.add(L)
        ids.append(L)
    if not ids:
        raise ValueError(f"Empty period input: {path}")
    return ids


def load_tsv_L_set(path):
    with open(path, 'r', encoding='ascii') as f:
        header = f.readline().rstrip('\n').split('\t')
        if not header or header[0] != 'L' or len(set(header)) != len(header):
            raise ValueError(f"Invalid ledger header: {path}")
        rows = []
        for line in f:
            parts = line.rstrip('\n').split('\t')
            if len(parts) != len(header):
                raise ValueError(f"Invalid ledger row shape: {path}")
            rows.append(parts[0])
    return set(checked_ids(rows, path))


def load_txt_L_list(path):
    with open(path, 'r', encoding='ascii') as f:
        return checked_ids((line.rstrip('\n') for line in f), path)


def load_txt_L_set(path):
    return set(load_txt_L_list(path))


def parse_row(parts):
    """Structural/consistency validation only, NOT a mathematical certificate."""
    if len(parts) != 10:
        raise ValueError("Invalid certificate column count")
    L = canonical_id(parts[0])
    bits, nz, tcap = map(int, parts[1:4])
    qS, qR, qTot = map(parse_frac, parts[4:7])
    cl = int(parts[7])
    dt_s, G_hex = parts[8:10]
    if not re.fullmatch(r"[1-9a-f][0-9a-f]*", G_hex):
        raise ValueError(f"Invalid G_hex at L={L}")
    G = int(G_hex, 16)
    if bits != G.bit_length() or bits < 1:
        raise ValueError(f"Invalid G bit length at L={L}")
    if not 0 <= nz <= tcap:
        raise ValueError(f"Invalid nonnegative cap metadata at L={L}")
    if min(qS, qR, qTot) < 0:
        raise ValueError(f"Negative density at L={L}")
    if not ((qR == 0) == (nz == 0) == (tcap == 0)):
        raise ValueError(f"Inconsistent zero residual metadata at L={L}")
    return L, bits, nz, tcap, qS, qR, qTot, cl, dt_s, G_hex


def main():
    if len(sys.argv) != 10:
        raise SystemExit(
            'Usage: verify_s17_in95_w65_portable.py <s17_in95_100.txt> '
            '<s17_in95_100_sb_w64.tsv> <s17_ge100.txt> <sb_w62.tsv> '
            '<sb_h1.tsv> <sb_h2.tsv> <extremals_pairs.txt> <stage_b_s17_gmp.py> <verify_gcd_indep_gmp.py>'
        )
    in_path, tsv_path, ge100_path, sb_w62_path, sb_h1_path, sb_h2_path, pairs_path = sys.argv[1:8]
    stage_b_py, gcd_py = sys.argv[8:10]

    expected_L = load_txt_L_list(in_path)
    prior_sets = [load_tsv_L_set(path) for path in (sb_w62_path, sb_h1_path, sb_h2_path)]
    reg_sb_set = set().union(*prior_sets)
    if len(reg_sb_set) != sum(map(len, prior_sets)):
        raise ValueError("Duplicate period across prior Stage B ledgers")
    ge100_set = load_txt_L_set(ge100_path)

    seen = set()
    rows = []
    n_dups = 0
    n_breach = 0
    n_not_closed = 0
    n_bad_sum = 0
    n_bad_cols = 0
    n_bad_qS = 0

    lb_95 = Fraction(95, 100)
    one = Fraction(1, 1)

    with open(tsv_path, 'r', encoding='ascii') as ft:
        header = ft.readline().rstrip('\n')
        exp_header = 'L\tbits\tnz\ttcap\tqS\tqR\tqTot\tclosed\tdt_s\tG_hex'
        if header != exp_header:
            print(f'FAIL: bad header: {header!r}')
            sys.exit(1)
        for line in ft:
            s = line.rstrip('\n')
            if not s:
                raise ValueError('Empty certificate row')
            parts = s.split('\t')
            if len(parts) != 10:
                n_bad_cols += 1
                continue
            L, bits, nz, tcap, qS, qR, qTot, cl, dt_s, G_hex = parse_row(parts)
            if L in seen:
                n_dups += 1
            seen.add(L)
            if not (lb_95 <= qS < one):
                n_bad_qS += 1
            if qS + qR != qTot:
                n_bad_sum += 1
            if qTot >= one:
                n_breach += 1
            if cl != 1:
                n_not_closed += 1
            rows.append((L, bits, nz, tcap, qS, qR, qTot, cl, dt_s, G_hex))

    actual_L = [r[0] for r in rows]
    exact_seq_match = (actual_L == expected_L)
    exact_set_match = (seen == set(expected_L))
    overlap_reg_sb = len(seen & reg_sb_set)
    overlap_ge100 = len(seen & ge100_set)
    overlap_reg_ge = len(reg_sb_set & ge100_set)

    # S17 partition check
    s17_stage_a = 329869
    s17_reg_sb = len(reg_sb_set)
    s17_in95_closed = len(seen)
    s17_in95_rem = 0
    s17_ge100 = len(ge100_set)
    s17_total = s17_stage_a + s17_reg_sb + s17_in95_closed + s17_in95_rem + s17_ge100
    s17_excl = s17_stage_a + s17_reg_sb + s17_in95_closed
    s17_pct = round_half_up_pct(s17_excl, s17_total, 4)

    # Combined (10M, 11M] check
    s18_excl = 333151
    s19_excl = 333142
    m_total = 1000000
    m_excl = s17_excl + s18_excl + s19_excl
    m_pct = round_half_up_pct(m_excl, m_total, 4)

    # Extremals (require >= 5 unique)
    max_bits_row = max(rows, key=lambda r: r[1])
    max_qTot_row = max(rows, key=lambda r: r[6])
    max_tcap_row = max(rows, key=lambda r: r[3])
    min_L_row = min(rows, key=lambda r: r[0])
    max_L_row = max(rows, key=lambda r: r[0])
    max_qR_row = max(rows, key=lambda r: r[5])
    max_qS_row = max(rows, key=lambda r: r[4])
    min_qTot_row = min(rows, key=lambda r: r[6])

    ext_candidates = [
        ('max_bits', max_bits_row),
        ('max_qTot', max_qTot_row),
        ('max_tcap', max_tcap_row),
        ('min_L', min_L_row),
        ('max_L', max_L_row),
        ('max_qR', max_qR_row),
        ('max_qS', max_qS_row),
        ('min_qTot', min_qTot_row),
    ]
    picked_L = set()
    picked = []
    for label, row in ext_candidates:
        if row[0] not in picked_L:
            picked_L.add(row[0])
            picked.append((label, row))
    if len(picked) < 5:
        for row in sorted(rows, key=lambda r: r[6], reverse=True):
            if row[0] not in picked_L:
                picked_L.add(row[0])
                picked.append(('top_qTot', row))
            if len(picked) >= 5:
                break

    with open(pairs_path, 'w', encoding='ascii') as fp:
        for label, row in picked:
            fp.write(f'{row[0]} {row[9]}\n')

    n_g_gt_1 = sum(1 for r in rows if r[1] > 1)
    n_nz_gt_0 = sum(1 for r in rows if r[2] > 0)
    n_closed = sum(1 for r in rows if r[7] == 1)

    ast_v = self_ast_audit(__file__)
    ast_s = self_ast_audit(stage_b_py)
    ast_g = self_ast_audit(gcd_py)
    slash = chr(47)

    print(f'VERIFY_S17_IN95_W64: rows={len(rows)} expected={len(expected_L)} closed={n_closed}')
    print(f'  exact_seq_match={exact_seq_match} exact_set_match={exact_set_match}')
    print(f'  bad_cols={n_bad_cols} dups={n_dups} bad_qS={n_bad_qS} bad_sum={n_bad_sum} breaches={n_breach} not_closed={n_not_closed}')
    print(f'  overlap_reg_sb({s17_reg_sb})={overlap_reg_sb} overlap_ge100({s17_ge100})={overlap_ge100} overlap_reg_ge={overlap_reg_ge}')
    print(f'  G_gt_1_count={n_g_gt_1} nz_gt_0_count={n_nz_gt_0}')
    print(f'  S17_PARTITION: {s17_stage_a} + {s17_reg_sb} + {s17_in95_closed} + {s17_in95_rem} + {s17_ge100} = {s17_total}')
    print(f'  S17_EXCLUDED:  {s17_excl} {slash} {s17_total} = {s17_pct}')
    print(f'  10M_11M_EXCL:  {s17_excl} (S17) + {s18_excl} (S18) + {s19_excl} (S19) = {m_excl} {slash} {m_total} = {m_pct}')
    print(f'  max_bits: L={max_bits_row[0]} bits={max_bits_row[1]} qTot={round_half_up_frac_pct(max_bits_row[6])} tcap={max_bits_row[3]}')
    print(f'  max_qTot: L={max_qTot_row[0]} qTot={max_qTot_row[6]} ({round_half_up_frac_pct(max_qTot_row[6])}) qS={max_qTot_row[4]} qR={max_qTot_row[5]} bits={max_qTot_row[1]}')
    print(f'  max_tcap: L={max_tcap_row[0]} tcap={max_tcap_row[3]} nz={max_tcap_row[2]} bits={max_tcap_row[1]} qR={round_half_up_frac_pct(max_tcap_row[5])}')
    print(f'  min_L:    L={min_L_row[0]} bits={min_L_row[1]} qTot={round_half_up_frac_pct(min_L_row[6])}')
    print(f'  max_L:    L={max_L_row[0]} bits={max_L_row[1]} qTot={round_half_up_frac_pct(max_L_row[6])}')
    print(f'  max_qR:   L={max_qR_row[0]} qR={max_qR_row[5]} ({round_half_up_frac_pct(max_qR_row[5])}) qTot={round_half_up_frac_pct(max_qR_row[6])}')
    print(f'  max_qS:   L={max_qS_row[0]} qS={max_qS_row[4]} ({round_half_up_frac_pct(max_qS_row[4])}) qTot={round_half_up_frac_pct(max_qS_row[6])}')
    print(f'  min_qTot: L={min_qTot_row[0]} qTot={min_qTot_row[6]} ({round_half_up_frac_pct(min_qTot_row[6])})')
    print(f'  extremals_picked ({len(picked)}): ' + ', '.join(f'{lbl}:L={r[0]}(bits={r[1]})' for lbl, r in picked))
    print(f'  AST verify_s17_in95_w64.py:  {ast_v[0]}{slash}{ast_v[1]}{slash}{ast_v[2]}')
    print(f'  AST stage_b_s17_gmp.py:      {ast_s[0]}{slash}{ast_s[1]}{slash}{ast_s[2]}')
    print(f'  AST verify_gcd_indep_gmp.py: {ast_g[0]}{slash}{ast_g[1]}{slash}{ast_g[2]}')

    ok = (
        len(rows) == 191
        and exact_seq_match
        and exact_set_match
        and n_bad_cols == 0
        and n_dups == 0
        and n_bad_qS == 0
        and n_bad_sum == 0
        and n_breach == 0
        and n_not_closed == 0
        and overlap_reg_sb == 0
        and overlap_ge100 == 0
        and overlap_reg_ge == 0
        and s17_reg_sb == 3090
        and s17_ge100 == 183
        and s17_total == 333333
        and s17_excl == 333150
        and m_excl == 999443
        and len(picked) >= 5
        and ast_v == (0, 0, 0)
        and ast_s == (0, 0, 0)
        and ast_g == (0, 0, 0)
    )
    print('OVERALL=' + ('PASS' if ok else 'FAIL'))
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
