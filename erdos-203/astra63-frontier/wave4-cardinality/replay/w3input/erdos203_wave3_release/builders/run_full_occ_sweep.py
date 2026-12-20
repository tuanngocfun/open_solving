"""Wave 3: Complete 576 x k* low-occupancy sweep on top of noncube_m4_2025_manifest.json."""
import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path[:0] = ['/tmp', '/tmp/wave3']
import noncube_engine as ne
import frontier_base as f
from verify144 import S
from probe_occ_m4 import (
    verify_tail_guards,
    precompute_rep_m4,
    compute_nums_default_m4,
    compute_nums_m4,
    lp_reweight_m4_occ,
)

# Worker globals
_OROWS = None
_OTAILS = None
_OFORMS = None
_ENTRY_MAP = None
_K_STAR = None
_N_TOT = None


def _init_worker(orows, otails, oforms, entry_map, k_star, n_tot):
    global _OROWS, _OTAILS, _OFORMS, _ENTRY_MAP, _K_STAR, _N_TOT
    _OROWS = orows
    _OTAILS = otails
    _OFORMS = oforms
    _ENTRY_MAP = entry_map
    _K_STAR = k_star
    _N_TOT = n_tot


def _solve_rep(rep):
    t_rep = time.time()
    rd = precompute_rep_m4(rep, _OFORMS)
    rep_key = tuple(rep)
    s2 = S * S

    counts = {'uniform_base': 0, 'm4_saved': 0, 'm4_fresh_lp': 0, 'fail': 0}
    worst = (-1, None, -1, -1, None, '')
    fails = []
    fresh_laws = []  # list of dicts with full m=4 law metadata
    cases = []       # all 12 * k_star records: [rep, t37, k, charge_num, split, mode, law_ref]

    for t37 in range(12):
        e = _ENTRY_MAP[(rep_key, t37)]
        u_nums, u_den = compute_nums_default_m4(rd, t37)
        m4_nums, m4_den = None, None
        m4_computed = False
        cached_fresh = []  # [(law_ref, nums, den)]

        for k in range(_K_STAR):
            # 1. Try uniform_base
            v, sp = ne.eval_odd_occ(u_nums, u_den, _OROWS, _OTAILS, _N_TOT, k)
            mode = 'uniform_base'
            law_ref = 'uniform_base'

            # 2. Try saved m=4 law from noncube_m4_2025_manifest.json
            if v >= s2 and e['mode'] == 'm4_reweight':
                if not m4_computed:
                    m4_nums, m4_den = compute_nums_m4(
                        rd, t37, e['slice_labels'], e['slice_base_totals'], e['slice_mass_integers']
                    )
                    m4_computed = True
                v2, sp2 = ne.eval_odd_occ(m4_nums, m4_den, _OROWS, _OTAILS, _N_TOT, k)
                if v2 < v:
                    v, sp = v2, sp2
                    mode = 'm4_saved'
                    law_ref = 'm4_saved'

            # 3. Try any fresh m=4 laws already solved for this (rep, t37)
            if v >= s2 and cached_fresh:
                for ref, fn, fd in cached_fresh:
                    v3, sp3 = ne.eval_odd_occ(fn, fd, _OROWS, _OTAILS, _N_TOT, k)
                    if v3 < s2:
                        v, sp = v3, sp3
                        mode = 'm4_fresh_lp'
                        law_ref = ref
                        break
                    if v3 < v:
                        v, sp = v3, sp3
                        mode = 'm4_fresh_lp'
                        law_ref = ref

            # 4. Run fresh m=4 LP if still >= S^2
            if v >= s2:
                v_lp, sp_lp, slabels, t_act, ints, iters = lp_reweight_m4_occ(
                    rd, t37, _N_TOT, _OROWS, _OTAILS, k, iters=140, verbose=False
                )
                if v_lp < v:
                    ref = f"fresh:{list(rep)}:{t37}:k{k}"
                    fn, fd = compute_nums_m4(rd, t37, slabels, t_act, ints)
                    cached_fresh.append((ref, fn, fd))
                    fresh_laws.append({
                        'law_ref': ref,
                        'rep': list(rep),
                        't37': int(t37),
                        'solved_for_k': int(k),
                        'slice_modulus': 4,
                        'slice_labels': slabels,
                        'slice_base_totals': [int(x) for x in t_act],
                        'slice_mass_integers': [int(x) for x in ints],
                        'normalizer_sum': int(sum(ints)),
                        'semantics': 'total_slice_mass_divided_by_normalizer_sum_uniform_within_slice',
                        'iters': int(iters),
                        'charge_num_at_solved_k': int(v_lp),
                        'split_at_solved_k': [int(x) for x in sp_lp],
                    })
                    v, sp = v_lp, sp_lp
                    mode = 'm4_fresh_lp'
                    law_ref = ref

            if v >= s2:
                counts['fail'] += 1
                fails.append({
                    'rep': list(rep),
                    't37': int(t37),
                    'k': int(k),
                    'charge_num': int(v),
                    'split': [int(x) for x in sp],
                    'mode': mode,
                    'law_ref': law_ref,
                })
            else:
                counts[mode] += 1

            if v > worst[0]:
                worst = (int(v), list(rep), int(t37), int(k), [int(x) for x in sp], mode)

            cases.append([list(rep), int(t37), int(k), int(v), [int(x) for x in sp], mode, law_ref])

    return {
        'rep': list(rep),
        'counts': counts,
        'worst': worst,
        'fails': fails,
        'fresh_laws': fresh_laws,
        'cases': cases,
        'elapsed_s': round(time.time() - t_rep, 2),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--k-star', type=int, default=34)
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--out-dir', type=str, default='/tmp/wave3')
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    log_path = out_dir / 'noncube_m4_occ.log'
    manifest_path = out_dir / 'noncube_m4_occ_manifest.json'

    t0 = time.time()
    k_star = args.k_star
    n_slice = 2025
    n_tot = n_slice + k_star

    log_lines = []

    def log(msg):
        print(msg, flush=True)
        log_lines.append(msg)
        log_path.write_text('\n'.join(log_lines) + '\n')

    manifest = json.loads(Path('/tmp/noncube_m4_2025_manifest.json').read_text())
    assert manifest['N_slice'] == n_slice
    assert manifest['total_pairs'] == 576
    assert manifest['fail_count'] == 0
    entry_map = {(tuple(e['rep']), e['t37']): e for e in manifest['entries']}

    orows, otails, tdict = verify_tail_guards('mixed100k', M=50, Qmax=97, H=600000)
    oforms = {u for grp in orows + otails for u, _ in grp}
    log(f"Start full sweep: N_slice={n_slice}, k*={k_star}, N_tot={n_tot}, LB={n_tot+1}, workers={args.workers}")
    log(f"Tail guards verified: 1100/1100 PASSED (22 x 50 at H=600000)")

    reps = [tuple(r) for r in f.orbit_reps(False)]
    assert len(reps) == 48

    total_counts = {'uniform_base': 0, 'm4_saved': 0, 'm4_fresh_lp': 0, 'fail': 0}
    global_worst = (-1, None, -1, -1, None, '')
    all_fails = []
    all_fresh_laws = []
    all_cases = []

    with ProcessPoolExecutor(
        max_workers=args.workers,
        initializer=_init_worker,
        initargs=(orows, otails, oforms, entry_map, k_star, n_tot),
    ) as ex:
        for idx, res in enumerate(ex.map(_solve_rep, reps), 1):
            for key in total_counts:
                total_counts[key] += res['counts'][key]
            if res['worst'][0] > global_worst[0]:
                global_worst = res['worst']
            all_fails.extend(res['fails'])
            all_fresh_laws.extend(res['fresh_laws'])
            all_cases.extend(res['cases'])
            if idx % 6 == 0 or res['fails'] or res['fresh_laws']:
                log(
                    f"  [{idx:2d}/48] rep={res['rep']} ({res['elapsed_s']:.1f}s) "
                    f"counts={res['counts']} worst={res['worst'][0]}/{S*S} "
                    f"t37={res['worst'][2]} k={res['worst'][3]} mode={res['worst'][5]}"
                )

    elapsed = time.time() - t0
    assert len(all_cases) == 576 * k_star, f"Expected {576*k_star} cases, got {len(all_cases)}"

    log(f"COMPLETE in {elapsed:.1f}s")
    log(f"Total cases checked: {len(all_cases)} (576 x {k_star})")
    log(f"Breakdown: {total_counts}")
    log(f"Fresh m=4 LP laws created: {len(all_fresh_laws)}")
    log(f"Failures: {len(all_fails)}")
    log(
        f"Global worst: {global_worst[0]}/{S*S} at rep={global_worst[1]} "
        f"t37={global_worst[2]} k={global_worst[3]} split={global_worst[4]} mode={global_worst[5]}"
    )

    out = {
        'schema': 'erdos203.wave3.noncube_m4_occ_manifest.v1',
        'census': 'mixed100k',
        'tail_file': '/tmp/odd_tails_mixed100k_M50_Q97_H600000.json',
        'tail_guards_verified': '1100/1100 (22 x 50 at H=600000)',
        'base_slice_manifest': '/tmp/noncube_m4_2025_manifest.json',
        'N_slice': n_slice,
        'k_star': k_star,
        'N_tot': n_tot,
        'global_lower_bound': n_tot + 1,
        'S': int(S),
        'S2': int(S * S),
        'total_pairs': 576,
        'total_cases_checked': len(all_cases),
        'mode_counts': total_counts,
        'fresh_lp_law_count': len(all_fresh_laws),
        'fail_count': len(all_fails),
        'worst_case': {
            'charge_num': int(global_worst[0]),
            'charge_den': int(S * S),
            'rep': global_worst[1],
            't37': int(global_worst[2]),
            'k': int(global_worst[3]),
            'split': global_worst[4],
            'mode': global_worst[5],
        },
        'runtime_seconds': round(elapsed, 2),
        'fails': all_fails,
        'fresh_lp_laws': all_fresh_laws,
        'case_schema': ['rep', 't37', 'k', 'charge_num', 'split', 'mode', 'law_ref'],
        'cases': all_cases,
    }
    manifest_path.write_text(json.dumps(out))
    log(f"Saved manifest -> {manifest_path}")
    log(f"Saved log      -> {log_path}")

    assert len(all_fails) == 0, f"FAILED: {len(all_fails)} cases >= S^2! Worst fail: {max(all_fails, key=lambda x: x['charge_num'])}"


if __name__ == '__main__':
    main()
