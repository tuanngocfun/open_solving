import ctypes
import ctypes.util
from fractions import Fraction
import math
from multiprocessing import Pool
import sys
import time

PMAX = 22000000
LMAX = 10333333
CNT_E_PATH = '/working_dir/c_23a8344048deedeb/w58_s1/s17_cnt_e.txt'


class MPZ(ctypes.Structure):
    _fields_ = [
        ('_mp_alloc', ctypes.c_int),
        ('_mp_size', ctypes.c_int),
        ('_mp_d', ctypes.c_void_p),
    ]


_mpz_ptr = ctypes.POINTER(MPZ)
_libgmp = ctypes.CDLL(ctypes.util.find_library('gmp'))
_libc = ctypes.CDLL(ctypes.util.find_library('c'))

_libgmp.__gmpz_init.argtypes = [_mpz_ptr]
_libgmp.__gmpz_clear.argtypes = [_mpz_ptr]
_libgmp.__gmpz_set_ui.argtypes = [_mpz_ptr, ctypes.c_ulong]
_libgmp.__gmpz_set.argtypes = [_mpz_ptr, _mpz_ptr]
_libgmp.__gmpz_setbit.argtypes = [_mpz_ptr, ctypes.c_ulong]
_libgmp.__gmpz_add.argtypes = [_mpz_ptr, _mpz_ptr, _mpz_ptr]
_libgmp.__gmpz_sub.argtypes = [_mpz_ptr, _mpz_ptr, _mpz_ptr]
_libgmp.__gmpz_add_ui.argtypes = [_mpz_ptr, _mpz_ptr, ctypes.c_ulong]
_libgmp.__gmpz_sub_ui.argtypes = [_mpz_ptr, _mpz_ptr, ctypes.c_ulong]
_libgmp.__gmpz_mul.argtypes = [_mpz_ptr, _mpz_ptr, _mpz_ptr]
_libgmp.__gmpz_tdiv_q.argtypes = [_mpz_ptr, _mpz_ptr, _mpz_ptr]
_libgmp.__gmpz_tdiv_q_ui.argtypes = [_mpz_ptr, _mpz_ptr, ctypes.c_ulong]
_libgmp.__gmpz_tdiv_q_2exp.argtypes = [_mpz_ptr, _mpz_ptr, ctypes.c_ulong]
_libgmp.__gmpz_tdiv_r_2exp.argtypes = [_mpz_ptr, _mpz_ptr, ctypes.c_ulong]
_libgmp.__gmpz_cmp.argtypes = [_mpz_ptr, _mpz_ptr]
_libgmp.__gmpz_cmp.restype = ctypes.c_int
_libgmp.__gmpz_cmp_ui.argtypes = [_mpz_ptr, ctypes.c_ulong]
_libgmp.__gmpz_cmp_ui.restype = ctypes.c_int
_libgmp.__gmpz_gcd.argtypes = [_mpz_ptr, _mpz_ptr, _mpz_ptr]
_libgmp.__gmpz_gcd_ui.argtypes = [_mpz_ptr, _mpz_ptr, ctypes.c_ulong]
_libgmp.__gmpz_gcd_ui.restype = ctypes.c_ulong
_libgmp.__gmpz_powm_ui.argtypes = [_mpz_ptr, _mpz_ptr, ctypes.c_ulong, _mpz_ptr]
_libgmp.__gmpz_sizeinbase.argtypes = [_mpz_ptr, ctypes.c_int]
_libgmp.__gmpz_sizeinbase.restype = ctypes.c_size_t
_libgmp.__gmpz_get_str.argtypes = [ctypes.c_char_p, ctypes.c_int, _mpz_ptr]
_libgmp.__gmpz_get_str.restype = ctypes.c_void_p
_libc.free.argtypes = [ctypes.c_void_p]


def new_mpz(val=0):
    z = MPZ()
    _libgmp.__gmpz_init(ctypes.byref(z))
    if val:
        _libgmp.__gmpz_set_ui(ctypes.byref(z), val)
    return z


def clear_mpz(z):
    _libgmp.__gmpz_clear(ctypes.byref(z))


def mpz_to_hex(z):
    p = _libgmp.__gmpz_get_str(None, 16, ctypes.byref(z))
    s = ctypes.cast(p, ctypes.c_char_p).value.decode('ascii')
    _libc.free(p)
    return s


def mpz_bits(z):
    return int(_libgmp.__gmpz_sizeinbase(ctypes.byref(z), 2))


def pow3_mod_mersenne(e, m, mod, hi, lo):
    res = new_mpz(1)
    base = new_mpz(3)
    while e:
        if e & 1:
            _libgmp.__gmpz_mul(ctypes.byref(res), ctypes.byref(res), ctypes.byref(base))
            while _libgmp.__gmpz_cmp(ctypes.byref(res), ctypes.byref(mod)) >= 0:
                _libgmp.__gmpz_tdiv_q_2exp(ctypes.byref(hi), ctypes.byref(res), m)
                _libgmp.__gmpz_tdiv_r_2exp(ctypes.byref(lo), ctypes.byref(res), m)
                _libgmp.__gmpz_add(ctypes.byref(res), ctypes.byref(hi), ctypes.byref(lo))
                if _libgmp.__gmpz_cmp(ctypes.byref(res), ctypes.byref(mod)) == 0:
                    _libgmp.__gmpz_set_ui(ctypes.byref(res), 0)
                    break
        e >>= 1
        if e:
            _libgmp.__gmpz_mul(ctypes.byref(base), ctypes.byref(base), ctypes.byref(base))
            while _libgmp.__gmpz_cmp(ctypes.byref(base), ctypes.byref(mod)) >= 0:
                _libgmp.__gmpz_tdiv_q_2exp(ctypes.byref(hi), ctypes.byref(base), m)
                _libgmp.__gmpz_tdiv_r_2exp(ctypes.byref(lo), ctypes.byref(base), m)
                _libgmp.__gmpz_add(ctypes.byref(base), ctypes.byref(hi), ctypes.byref(lo))
                if _libgmp.__gmpz_cmp(ctypes.byref(base), ctypes.byref(mod)) == 0:
                    _libgmp.__gmpz_set_ui(ctypes.byref(base), 0)
                    break
    clear_mpz(base)
    return res


def pow3_mod_fermat(e, m, mod, hi, lo):
    res = new_mpz(1)
    base = new_mpz(3)
    while e:
        if e & 1:
            _libgmp.__gmpz_mul(ctypes.byref(res), ctypes.byref(res), ctypes.byref(base))
            while _libgmp.__gmpz_cmp(ctypes.byref(res), ctypes.byref(mod)) >= 0:
                _libgmp.__gmpz_tdiv_q_2exp(ctypes.byref(hi), ctypes.byref(res), m)
                _libgmp.__gmpz_tdiv_r_2exp(ctypes.byref(lo), ctypes.byref(res), m)
                _libgmp.__gmpz_sub(ctypes.byref(res), ctypes.byref(lo), ctypes.byref(hi))
                while _libgmp.__gmpz_cmp_ui(ctypes.byref(res), 0) < 0:
                    _libgmp.__gmpz_add(ctypes.byref(res), ctypes.byref(res), ctypes.byref(mod))
        e >>= 1
        if e:
            _libgmp.__gmpz_mul(ctypes.byref(base), ctypes.byref(base), ctypes.byref(base))
            while _libgmp.__gmpz_cmp(ctypes.byref(base), ctypes.byref(mod)) >= 0:
                _libgmp.__gmpz_tdiv_q_2exp(ctypes.byref(hi), ctypes.byref(base), m)
                _libgmp.__gmpz_tdiv_r_2exp(ctypes.byref(lo), ctypes.byref(base), m)
                _libgmp.__gmpz_sub(ctypes.byref(base), ctypes.byref(lo), ctypes.byref(hi))
                while _libgmp.__gmpz_cmp_ui(ctypes.byref(base), 0) < 0:
                    _libgmp.__gmpz_add(ctypes.byref(base), ctypes.byref(base), ctypes.byref(mod))
    clear_mpz(base)
    return res


def fast_split_gcd_2_3(e):
    m = e
    while (m & 1) == 0:
        m >>= 1
    result = new_mpz(1)
    hi = new_mpz(0)
    lo = new_mpz(0)
    g = new_mpz(0)
    a = new_mpz(0)
    _libgmp.__gmpz_setbit(ctypes.byref(a), m)
    _libgmp.__gmpz_sub_ui(ctypes.byref(a), ctypes.byref(a), 1)
    if _libgmp.__gmpz_cmp_ui(ctypes.byref(a), 1) > 0:
        rem = pow3_mod_mersenne(e, m, a, hi, lo)
        _libgmp.__gmpz_sub_ui(ctypes.byref(rem), ctypes.byref(rem), 1)
        if _libgmp.__gmpz_cmp_ui(ctypes.byref(rem), 0) < 0:
            _libgmp.__gmpz_add(ctypes.byref(rem), ctypes.byref(rem), ctypes.byref(a))
        _libgmp.__gmpz_gcd(ctypes.byref(g), ctypes.byref(a), ctypes.byref(rem))
        clear_mpz(rem)
        if _libgmp.__gmpz_cmp_ui(ctypes.byref(g), 1) > 0:
            _libgmp.__gmpz_mul(ctypes.byref(result), ctypes.byref(result), ctypes.byref(g))
    clear_mpz(a)
    while m < e:
        a = new_mpz(0)
        _libgmp.__gmpz_setbit(ctypes.byref(a), m)
        _libgmp.__gmpz_add_ui(ctypes.byref(a), ctypes.byref(a), 1)
        rem = pow3_mod_fermat(e, m, a, hi, lo)
        _libgmp.__gmpz_sub_ui(ctypes.byref(rem), ctypes.byref(rem), 1)
        if _libgmp.__gmpz_cmp_ui(ctypes.byref(rem), 0) < 0:
            _libgmp.__gmpz_add(ctypes.byref(rem), ctypes.byref(rem), ctypes.byref(a))
        _libgmp.__gmpz_gcd(ctypes.byref(g), ctypes.byref(a), ctypes.byref(rem))
        clear_mpz(rem)
        if _libgmp.__gmpz_cmp_ui(ctypes.byref(g), 1) > 0:
            _libgmp.__gmpz_mul(ctypes.byref(result), ctypes.byref(result), ctypes.byref(g))
        clear_mpz(a)
        m <<= 1
    clear_mpz(hi)
    clear_mpz(lo)
    clear_mpz(g)
    return result


def strip_mpz(n, b, g):
    while True:
        _libgmp.__gmpz_gcd(ctypes.byref(g), ctypes.byref(n), ctypes.byref(b))
        if _libgmp.__gmpz_cmp_ui(ctypes.byref(g), 1) <= 0:
            break
        _libgmp.__gmpz_tdiv_q(ctypes.byref(n), ctypes.byref(n), ctypes.byref(g))


def strip_ui(n, p):
    while _libgmp.__gmpz_gcd_ui(None, ctypes.byref(n), p) > 1:
        _libgmp.__gmpz_tdiv_q_ui(ctypes.byref(n), ctypes.byref(n), p)


def is_prime_small(n):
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


def cap_mpz(n_src, e, cut):
    n = new_mpz(0)
    _libgmp.__gmpz_set(ctypes.byref(n), ctypes.byref(n_src))
    s = e if (e % 2 == 0) else (2 * e)
    j0 = ((cut - 1) // s) + 1
    p = 1 + s * j0
    k = 0
    while _libgmp.__gmpz_cmp_ui(ctypes.byref(n), p) >= 0:
        _libgmp.__gmpz_tdiv_q_ui(ctypes.byref(n), ctypes.byref(n), p)
        k += 1
        p += s
    clear_mpz(n)
    return k


def factor_distinct_primes(n):
    primes = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            primes.append(d)
            while n % d == 0:
                n //= d
        d = 3 if d == 2 else d + 2
    if n > 1:
        primes.append(n)
    return primes


def divisors_sorted(n):
    facs = []
    d = 2
    tmp = n
    while d * d <= tmp:
        if tmp % d == 0:
            c = 0
            while tmp % d == 0:
                tmp //= d
                c += 1
            facs.append((d, c))
        d = 3 if d == 2 else d + 2
    if tmp > 1:
        facs.append((tmp, 1))
    ds = [1]
    for p, c in facs:
        sz = len(ds)
        mul = 1
        for _ in range(c):
            mul *= p
            for j in range(sz):
                ds.append(ds[j] * mul)
    ds.sort()
    return ds


def fmt_frac(q):
    if q.denominator == 1:
        return str(q.numerator)
    return f'{q.numerator}{chr(47)}{q.denominator}'


def fmt_ms(ms):
    sec = ms // 1000
    rem = ms % 1000
    tenths = rem * 10 // 1000
    rem_ms = str(rem).zfill(3)
    return f'{sec}.{rem_ms}0'


_G_CNT_E = None


def init_worker(cnt_e_dict):
    global _G_CNT_E
    _G_CNT_E = cnt_e_dict


def process_one(L):
    t0 = time.monotonic_ns()
    G = fast_split_gcd_2_3(L)
    bits = mpz_bits(G)
    G_hex = mpz_to_hex(G)
    g_gt_1 = (_libgmp.__gmpz_cmp_ui(ctypes.byref(G), 1) > 0)

    ds = divisors_sorted(L)
    gs = {}
    two = new_mpz(2)
    three = new_mpz(3)
    t2 = new_mpz(0)
    t3 = new_mpz(0)
    g1 = new_mpz(0)
    g2 = new_mpz(0)
    if g_gt_1:
        for e in ds:
            _libgmp.__gmpz_powm_ui(ctypes.byref(t2), ctypes.byref(two), e, ctypes.byref(G))
            _libgmp.__gmpz_sub_ui(ctypes.byref(t2), ctypes.byref(t2), 1)
            _libgmp.__gmpz_powm_ui(ctypes.byref(t3), ctypes.byref(three), e, ctypes.byref(G))
            _libgmp.__gmpz_sub_ui(ctypes.byref(t3), ctypes.byref(t3), 1)
            _libgmp.__gmpz_gcd(ctypes.byref(g1), ctypes.byref(G), ctypes.byref(t2))
            _libgmp.__gmpz_gcd(ctypes.byref(g2), ctypes.byref(g1), ctypes.byref(t3))
            z = new_mpz(0)
            _libgmp.__gmpz_set(ctypes.byref(z), ctypes.byref(g2))
            gs[e] = z

    qS = Fraction(0)
    qR = Fraction(0)
    nz = 0
    tcap = 0
    pe = new_mpz(0)
    for e in ds:
        ce = _G_CNT_E.get(e, 0)
        if ce:
            qS += Fraction(ce, e)
        if not g_gt_1:
            continue
        _libgmp.__gmpz_set(ctypes.byref(pe), ctypes.byref(gs[e]))
        if _libgmp.__gmpz_cmp_ui(ctypes.byref(pe), 1) <= 0:
            continue
        for q in factor_distinct_primes(e):
            strip_mpz(pe, gs[e // q], g1)
            if _libgmp.__gmpz_cmp_ui(ctypes.byref(pe), 1) <= 0:
                break
        if _libgmp.__gmpz_cmp_ui(ctypes.byref(pe), 1) > 0:
            s = e if (e % 2 == 0) else (2 * e)
            # First strip any prime <= PMAX that divides pe (only feasible cleanly if s >= 10000 or first test upper bound)
            c_up = cap_mpz(pe, e, PMAX)
            if c_up > 0:
                p = 1 + s
                while p <= PMAX and _libgmp.__gmpz_cmp_ui(ctypes.byref(pe), 1) > 0:
                    if is_prime_small(p):
                        strip_ui(pe, p)
                    p += s
                c = cap_mpz(pe, e, PMAX) if _libgmp.__gmpz_cmp_ui(ctypes.byref(pe), 1) > 0 else 0
            else:
                c = c_up
            if c > 0:
                nz += 1
                tcap += c
                qR += Fraction(c, e)

    for z in gs.values():
        clear_mpz(z)
    clear_mpz(pe)
    clear_mpz(two)
    clear_mpz(three)
    clear_mpz(t2)
    clear_mpz(t3)
    clear_mpz(g1)
    clear_mpz(g2)
    clear_mpz(G)

    qTot = qS + qR
    cl = 1 if (qTot < Fraction(1)) else 0
    dt_ms = (time.monotonic_ns() - t0) // 1000000
    return (L, bits, nz, tcap, fmt_frac(qS), fmt_frac(qR), fmt_frac(qTot), cl, fmt_ms(dt_ms), G_hex)


def load_cnt_e(path):
    cnt_e = {}
    with open(path, 'r', encoding='ascii') as f:
        for line in f:
            parts = line.split()
            if len(parts) >= 2:
                d = int(parts[0])
                v = int(parts[1])
                if 0 <= d <= LMAX and v > 0:
                    cnt_e[d] = v
    return cnt_e


def main():
    if len(sys.argv) < 3:
        sys.stderr.write('Usage: stage_b_s17_gmp.py <in_list.txt> <out_tsv> [start_idx] [count] [n_workers]\n')
        sys.exit(1)
    in_file = sys.argv[1]
    out_tsv = sys.argv[2]
    start_idx = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    count_arg = int(sys.argv[4]) if len(sys.argv) > 4 else -1
    n_workers = int(sys.argv[5]) if len(sys.argv) > 5 else 2

    t0 = time.monotonic_ns()
    with open(in_file, 'r', encoding='ascii') as f:
        all_L = [int(line.strip()) for line in f if line.strip()]
    end_idx = len(all_L) if count_arg < 0 else min(len(all_L), start_idx + count_arg)
    targets = all_L[start_idx:end_idx]
    N = len(targets)

    cnt_e = load_cnt_e(CNT_E_PATH)
    prep_ms = (time.monotonic_ns() - t0) // 1000000
    print(f'STAGE_B_S17_GMP prep done in {prep_ms // 1000}.{str(prep_ms % 1000).zfill(3)}s | '
          f'PMAX={PMAX} range=[{start_idx}, {end_idx}) N={N} workers={n_workers} cnt_e_nonzero={len(cnt_e)}', flush=True)

    t_run = time.monotonic_ns()
    rows = []
    n_closed = 0
    n_open = 0
    with Pool(processes=n_workers, initializer=init_worker, initargs=(cnt_e,)) as pool:
        for i, row in enumerate(pool.imap(process_one, targets), 1):
            rows.append(row)
            if row[7] == 1:
                n_closed += 1
            else:
                n_open += 1
            if i % 25 == 0 or i == N:
                el_ms = (time.monotonic_ns() - t_run) // 1000000
                avg_ms = el_ms // i
                print(f'  [{i}/{N}] closed={n_closed} open={n_open} '
                      f'el={el_ms // 1000}.{str(el_ms % 1000).zfill(3)}s '
                      f'avg={avg_ms // 1000}.{str(avg_ms % 1000).zfill(3)}s/L', flush=True)

    with open(out_tsv, 'w', encoding='ascii') as fo:
        fo.write('L\tbits\tnz\ttcap\tqS\tqR\tqTot\tclosed\tdt_s\tG_hex\n')
        for r in rows:
            fo.write('\t'.join(str(x) for x in r) + '\n')

    total_ms = (time.monotonic_ns() - t_run) // 1000000
    print(f'STAGE_B_S17_GMP CHUNK COMPLETE: [{start_idx}, {end_idx}) '
          f'closed={n_closed} open={n_open} '
          f'total_t={total_ms // 1000}.{str(total_ms % 1000).zfill(3)}s', flush=True)


if __name__ == '__main__':
    main()
