import ctypes
import ctypes.util
import sys

class MPZ(ctypes.Structure):
    _fields_ = [
        ('_mp_alloc', ctypes.c_int),
        ('_mp_size', ctypes.c_int),
        ('_mp_d', ctypes.c_void_p),
    ]

_mpz_ptr = ctypes.POINTER(MPZ)
_libgmp = ctypes.CDLL(ctypes.util.find_library('gmp'))
_libgmp.__gmpz_init.argtypes = [_mpz_ptr]
_libgmp.__gmpz_clear.argtypes = [_mpz_ptr]
_libgmp.__gmpz_set_ui.argtypes = [_mpz_ptr, ctypes.c_ulong]
_libgmp.__gmpz_set_str.argtypes = [_mpz_ptr, ctypes.c_char_p, ctypes.c_int]
_libgmp.__gmpz_set_str.restype = ctypes.c_int
_libgmp.__gmpz_setbit.argtypes = [_mpz_ptr, ctypes.c_ulong]
_libgmp.__gmpz_add_ui.argtypes = [_mpz_ptr, _mpz_ptr, ctypes.c_ulong]
_libgmp.__gmpz_sub_ui.argtypes = [_mpz_ptr, _mpz_ptr, ctypes.c_ulong]
_libgmp.__gmpz_mul.argtypes = [_mpz_ptr, _mpz_ptr, _mpz_ptr]
_libgmp.__gmpz_cmp.argtypes = [_mpz_ptr, _mpz_ptr]
_libgmp.__gmpz_cmp.restype = ctypes.c_int
_libgmp.__gmpz_cmp_ui.argtypes = [_mpz_ptr, ctypes.c_ulong]
_libgmp.__gmpz_cmp_ui.restype = ctypes.c_int
_libgmp.__gmpz_gcd.argtypes = [_mpz_ptr, _mpz_ptr, _mpz_ptr]
_libgmp.__gmpz_powm_ui.argtypes = [_mpz_ptr, _mpz_ptr, ctypes.c_ulong, _mpz_ptr]
_libgmp.__gmpz_sizeinbase.argtypes = [_mpz_ptr, ctypes.c_int]
_libgmp.__gmpz_sizeinbase.restype = ctypes.c_size_t


def new_mpz(val=0):
    z = MPZ()
    _libgmp.__gmpz_init(ctypes.byref(z))
    if val:
        _libgmp.__gmpz_set_ui(ctypes.byref(z), val)
    return z


def clear_mpz(z):
    _libgmp.__gmpz_clear(ctypes.byref(z))


def split_gcd_std(e):
    m = e
    while (m & 1) == 0:
        m >>= 1
    result = new_mpz(1)
    three = new_mpz(3)
    rem = new_mpz(0)
    g = new_mpz(0)

    def consume(a):
        if _libgmp.__gmpz_cmp_ui(ctypes.byref(a), 1) <= 0:
            return
        _libgmp.__gmpz_powm_ui(ctypes.byref(rem), ctypes.byref(three), e, ctypes.byref(a))
        _libgmp.__gmpz_sub_ui(ctypes.byref(rem), ctypes.byref(rem), 1)
        _libgmp.__gmpz_gcd(ctypes.byref(g), ctypes.byref(a), ctypes.byref(rem))
        if _libgmp.__gmpz_cmp_ui(ctypes.byref(g), 1) > 0:
            _libgmp.__gmpz_mul(ctypes.byref(result), ctypes.byref(result), ctypes.byref(g))

    a0 = new_mpz(0)
    _libgmp.__gmpz_setbit(ctypes.byref(a0), m)
    _libgmp.__gmpz_sub_ui(ctypes.byref(a0), ctypes.byref(a0), 1)
    consume(a0)
    clear_mpz(a0)

    while m < e:
        ak = new_mpz(0)
        _libgmp.__gmpz_setbit(ctypes.byref(ak), m)
        _libgmp.__gmpz_add_ui(ctypes.byref(ak), ctypes.byref(ak), 1)
        consume(ak)
        clear_mpz(ak)
        m <<= 1

    clear_mpz(three)
    clear_mpz(rem)
    clear_mpz(g)
    return result


def main():
    if len(sys.argv) < 2:
        sys.stderr.write('Usage: verify_gcd_indep_gmp.py <pairs.txt>\n')
        sys.exit(1)
    n_pass = 0
    n_fail = 0
    with open(sys.argv[1], 'r', encoding='ascii') as fi:
        for line in fi:
            parts = line.split()
            if len(parts) < 2:
                continue
            L = int(parts[0])
            g_hex = parts[1]
            G_given = new_mpz(0)
            _libgmp.__gmpz_set_str(ctypes.byref(G_given), g_hex.encode('ascii'), 16)
            G_std = split_gcd_std(L)
            ok = (_libgmp.__gmpz_cmp(ctypes.byref(G_given), ctypes.byref(G_std)) == 0)
            bits = int(_libgmp.__gmpz_sizeinbase(ctypes.byref(G_std), 2))
            if ok:
                n_pass += 1
            else:
                n_fail += 1
            tag = '[PASS]' if ok else '[FAIL]'
            yn = 'YES' if ok else 'NO'
            print(f'{tag} L={L} bits={bits} exact_match={yn}')
            clear_mpz(G_given)
            clear_mpz(G_std)
    print(f'INDEPENDENT verify_gcd_indep_gmp split: {n_pass}{chr(47)}{n_pass + n_fail} PASS')
    sys.exit(1 if n_fail else 0)


if __name__ == '__main__':
    main()
