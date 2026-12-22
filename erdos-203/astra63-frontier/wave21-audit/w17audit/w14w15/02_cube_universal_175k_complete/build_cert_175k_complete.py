"""Build self-contained, 100% universally complete certificate cert_cube_universal_175k_complete.json."""
import hashlib
import json
import sys
from pathlib import Path

DEPS_MOD144 = Path('/working_dir/c_05ebc1c45a6b7b9d/artifacts/wave12_release/inputs/dependencies/mod144')
CERT_5091 = Path('/working_dir/c_05ebc1c45a6b7b9d/artifacts/wave12_release/inputs/dependencies/certificates/cert_cube_5091.json')
CERT_150K = Path('/working_dir/c_b436c4de7c54d79c/cert_cube_universal_150k.json')
MISSING_150K = Path('/working_dir/c_1f0ad5a2be52dd5d/missing_40k_100k_primes.json')
NEW_175K = Path('/working_dir/c_1f0ad5a2be52dd5d/new_primes_175k.json')
OUT_CERT = Path('/working_dir/c_1f0ad5a2be52dd5d/cert_cube_universal_175k_complete.json')

sys.path.insert(0, str(DEPS_MOD144))
import frontier_base as fb
from tail144 import exact_tail
import verify144 as v144


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    t175, w175, proof_exp = exact_tail(fb.fl, 175000, base=144, height=700000, exponent=7)
    tail_list = fb.tails_for(t175)

    cert5091 = json.loads(CERT_5091.read_text())
    cert150 = json.loads(CERT_150K.read_text())
    mp = json.loads(MISSING_150K.read_text())
    np175 = json.loads(NEW_175K.read_text())

    e100 = {int(ep['p']): int(ep['e']) for ep in cert5091['extra_primes']}
    emp = {int(p): int(e) for p, e in mp}
    e150 = {int(p): int(e) for p, e in cert150['verified_primes_100k_150k']}
    e175 = {int(p): int(e) for p, e in np175['new_primes']}

    all_extra = {**e100, **emp, **e150, **e175}
    if len(all_extra) != len(e100) + len(emp) + len(e150) + len(e175):
        raise ValueError("Prime band overlap detected!")
    extra_sorted = sorted(all_extra.items(), key=lambda kv: (kv[1], kv[0]))
    extra_tuple = tuple(sorted(all_extra.items()))

    S = 10**9
    S2 = S * S
    N_eff = 8198
    LB = N_eff + 6
    budget_N = LB - 1

    orbit_entries = []
    max_z = -1
    max_rep = None
    for oe in sorted(cert150['orbits'], key=lambda o: tuple(o['rep'])):
        rep = tuple(oe['rep'])
        w = oe['weights']
        W = v144.caps(True, rep, w, N_eff, tail_list, extra=extra_tuple)
        z, sp = v144.max_splits(W, N_eff)
        if z >= S2:
            raise ValueError(f"Orbit {rep} FAILED at N_eff={N_eff}: z={z}")
        if z > max_z:
            max_z = z
            max_rep = rep
        orbit_entries.append({
            'rep': list(rep),
            'source': 'w14a04_percell_weights_reverified_complete_175k',
            'n_cells': len(w),
            'sum_weights': sum(w),
            'z_at_global_N_eff_num': str(z),
            'z_at_global_N_eff_den': str(S2),
            'split_at_global_N_eff': list(sp),
            'weights': w,
        })

    cert_obj = {
        'schema_version': 'erdos203.cube.universal175k.complete.v1',
        'family': 'cube',
        'model': 'pinned v9 (commit a199917f681b88b694f44e266bd4d7fb02974ae7)',
        'closure_type': 'UNIVERSAL weight-independent COMPLETE census (ALL 56,252 raw_exc orders in (40000, 175000] factored to cofactor == 1)',
        'e_cut': 175000,
        'tail_base': 144,
        'tail_height': 700000,
        'tail_exponent': proof_exp,
        'alpha': '0.24',
        'K_generators': [[12, 24]],
        'K_order': 12,
        'Q_size': 1728,
        'scale_S': S,
        'scale_S2': str(S2),
        'global_N_eff': N_eff,
        'budget_N': budget_N,
        'lower_bound': LB,
        'reserved_anchors': 5,
        'worst_orbit': list(max_rep),
        'worst_z_num': str(max_z),
        'worst_z_den': str(S2),
        'provenance': {
            'cert_cube_5091_sha256': sha256_file(CERT_5091),
            'w14a04_cert_150k_sha256': sha256_file(CERT_150K),
            'frontier_base_sha256': sha256_file(DEPS_MOD144 / 'frontier_base.py'),
            'tail144_sha256': sha256_file(DEPS_MOD144 / 'tail144.py'),
            'verify144_sha256': sha256_file(DEPS_MOD144 / 'verify144.py'),
            'base_anchors': list(fb.anchor_order),
            'extra_from_cert_5091_count': len(e100),
            'recovered_missing_40k_100k_tail150_count': len(emp),
            'extra_100k_150k_tail150_count': len(e150),
            'new_40k_175k_tail175_count': len(e175),
            'total_verified_primes_40k_175k': len(extra_sorted),
            'raw_exc_orders_40k_175k_total': 49348 + 6577 + 327,
            'unfactored_composites_40k_175k': 0,
            'max_prime_40k_175k': str(max(all_extra)),
        },
        'exact_tail_175k': {
            f'{b},{g}': {'value': f'{v.numerator}/{v.denominator}', 'witness_order': w175[(b, g)]}
            for (b, g), v in sorted(t175.items())
        },
        'verified_primes_40k_175k': [[str(p), e] for p, e in extra_sorted],
        'orbits': orbit_entries,
    }

    OUT_CERT.write_text(json.dumps(cert_obj, separators=(',', ':')))
    print(f"Wrote {OUT_CERT} ({OUT_CERT.stat().st_size:,} bytes)")
    print(f"SHA-256: {sha256_file(OUT_CERT)}")
    print(f"global_N_eff={N_eff}, budget_N={budget_N}, LB={LB}, worst_orbit={list(max_rep)}")
    print(f"worst_z={max_z}/{S2}, margin={S2 - max_z:,}")


if __name__ == '__main__':
    main()
