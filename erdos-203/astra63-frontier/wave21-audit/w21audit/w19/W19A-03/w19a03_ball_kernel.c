/* Pure-integer 384-bit complex ball dot-product kernel for Wave 19A-03.
 *
 * ZERO float, ZERO double, ZERO complex128, ZERO math.h.
 * Uses only exact uint64_t limbs and unsigned __int128 intermediates.
 *
 * Each input ball at scale B = 10^40 is stored as:
 *   re: 3 limbs (192-bit signed two's complement, little-endian uint64_t[3])
 *   im: 3 limbs (192-bit signed two's complement, little-endian uint64_t[3])
 *   rad: 3 limbs (192-bit unsigned, little-endian uint64_t[3])
 *   abs_sum: 3 limbs (192-bit unsigned = |re| + |im|, little-endian uint64_t[3])
 *
 * Accumulates exact 384-bit (6-limb) sums across c = 0..M-1:
 *   re_sum  += r1 * r2 - i1 * i2
 *   rad_sum += e1 * m2 + e2 * m1 + e1 * e2
 * where m1 = |r1| + |i1|, m2 = |r2| + |i2|.
 */
#include <stdint.h>
#include <stddef.h>

typedef unsigned __int128 u128;

static inline void abs3(const uint64_t a[3], uint64_t out[3], int *neg) {
    if ((a[2] >> 63) != 0) {
        *neg = 1;
        u128 c = 1;
        c += (u128)(~a[0]); out[0] = (uint64_t)c; c >>= 64;
        c += (u128)(~a[1]); out[1] = (uint64_t)c; c >>= 64;
        c += (u128)(~a[2]); out[2] = (uint64_t)c;
    } else {
        *neg = 0;
        out[0] = a[0]; out[1] = a[1]; out[2] = a[2];
    }
}

static inline void mul3x3_u6(const uint64_t a[3], const uint64_t b[3], uint64_t out[6]) {
    u128 c, cur;
    cur = (u128)a[0] * b[0];
    out[0] = (uint64_t)cur; c = cur >> 64;
    cur = (u128)a[0] * b[1] + c;
    uint64_t t1 = (uint64_t)cur; c = cur >> 64;
    cur = (u128)a[0] * b[2] + c;
    uint64_t t2 = (uint64_t)cur;
    uint64_t t3 = (uint64_t)(cur >> 64);

    cur = (u128)a[1] * b[0] + t1;
    out[1] = (uint64_t)cur; c = cur >> 64;
    cur = (u128)a[1] * b[1] + t2 + c;
    t2 = (uint64_t)cur; c = cur >> 64;
    cur = (u128)a[1] * b[2] + t3 + c;
    t3 = (uint64_t)cur;
    uint64_t t4 = (uint64_t)(cur >> 64);

    cur = (u128)a[2] * b[0] + t2;
    out[2] = (uint64_t)cur; c = cur >> 64;
    cur = (u128)a[2] * b[1] + t3 + c;
    out[3] = (uint64_t)cur; c = cur >> 64;
    cur = (u128)a[2] * b[2] + t4 + c;
    out[4] = (uint64_t)cur;
    out[5] = (uint64_t)(cur >> 64);
}

static inline void add6(uint64_t acc[6], const uint64_t x[6]) {
    u128 c = (u128)acc[0] + x[0]; acc[0] = (uint64_t)c; c >>= 64;
    c += (u128)acc[1] + x[1]; acc[1] = (uint64_t)c; c >>= 64;
    c += (u128)acc[2] + x[2]; acc[2] = (uint64_t)c; c >>= 64;
    c += (u128)acc[3] + x[3]; acc[3] = (uint64_t)c; c >>= 64;
    c += (u128)acc[4] + x[4]; acc[4] = (uint64_t)c; c >>= 64;
    acc[5] += x[5] + (uint64_t)c;
}

static inline void sub6(uint64_t acc[6], const uint64_t x[6]) {
    u128 c = (u128)acc[0] - x[0]; acc[0] = (uint64_t)c; u128 b = (c >> 127) & 1;
    c = (u128)acc[1] - x[1] - b; acc[1] = (uint64_t)c; b = (c >> 127) & 1;
    c = (u128)acc[2] - x[2] - b; acc[2] = (uint64_t)c; b = (c >> 127) & 1;
    c = (u128)acc[3] - x[3] - b; acc[3] = (uint64_t)c; b = (c >> 127) & 1;
    c = (u128)acc[4] - x[4] - b; acc[4] = (uint64_t)c; b = (c >> 127) & 1;
    acc[5] -= x[5] + (uint64_t)b;
}

static inline void mul1x3_acc6(uint64_t acc[6], uint64_t s, const uint64_t b[3]) {
    if (s == 0) return;
    u128 c = (u128)acc[0] + (u128)s * b[0]; acc[0] = (uint64_t)c; c >>= 64;
    c += (u128)acc[1] + (u128)s * b[1]; acc[1] = (uint64_t)c; c >>= 64;
    c += (u128)acc[2] + (u128)s * b[2]; acc[2] = (uint64_t)c; c >>= 64;
    c += (u128)acc[3]; acc[3] = (uint64_t)c; c >>= 64;
    c += (u128)acc[4]; acc[4] = (uint64_t)c; c >>= 64;
    acc[5] += (uint64_t)c;
}

static inline void mul3x3_s_acc(uint64_t acc[6], const uint64_t a[3], const uint64_t b[3], int flip_sign) {
    uint64_t aa[3], bb[3], prod[6];
    int na, nb;
    abs3(a, aa, &na);
    abs3(b, bb, &nb);
    mul3x3_u6(aa, bb, prod);
    if (na ^ nb ^ flip_sign) {
        sub6(acc, prod);
    } else {
        add6(acc, prod);
    }
}

void ball_re_dot_batch(
    int M,
    const uint64_t *pref_data,
    const uint64_t *tab_data,
    int n_query,
    const int32_t *st_idxs,
    uint64_t *out_re,
    uint64_t *out_rad
) {
    int stride = M * 12;
    for (int qi = 0; qi < n_query; qi++) {
        int sidx = st_idxs[qi];
        const uint64_t *p = pref_data + (size_t)sidx * stride;
        const uint64_t *t = tab_data;
        uint64_t re_acc[6] = {0, 0, 0, 0, 0, 0};
        uint64_t rad_acc[6] = {0, 0, 0, 0, 0, 0};
        for (int c = 0; c < M; c++) {
            /* re_acc += pr*tr - pi*ti */
            mul3x3_s_acc(re_acc, p, t, 0);
            mul3x3_s_acc(re_acc, p + 3, t + 3, 1);

            /* rad_acc += pe*tm + te*pm + pe*te (fast 1-limb path when high limbs zero) */
            const uint64_t *pe = p + 6;
            const uint64_t *te = t + 6;
            if (((pe[1] | pe[2] | te[1] | te[2]) == 0)) {
                mul1x3_acc6(rad_acc, pe[0], t + 9);
                mul1x3_acc6(rad_acc, te[0], p + 9);
                u128 eprod = (u128)pe[0] * te[0];
                u128 cc = (u128)rad_acc[0] + (uint64_t)eprod; rad_acc[0] = (uint64_t)cc; cc >>= 64;
                cc += (u128)rad_acc[1] + (uint64_t)(eprod >> 64); rad_acc[1] = (uint64_t)cc; cc >>= 64;
                for (int k = 2; k < 6 && cc; k++) {
                    cc += rad_acc[k]; rad_acc[k] = (uint64_t)cc; cc >>= 64;
                }
            } else {
                uint64_t tmp[6];
                mul3x3_u6(pe, t + 9, tmp); add6(rad_acc, tmp);
                mul3x3_u6(te, p + 9, tmp); add6(rad_acc, tmp);
                mul3x3_u6(pe, te, tmp); add6(rad_acc, tmp);
            }
            p += 12;
            t += 12;
        }
        uint64_t *ore = out_re + (size_t)qi * 6;
        uint64_t *orad = out_rad + (size_t)qi * 6;
        for (int k = 0; k < 6; k++) {
            ore[k] = re_acc[k];
            orad[k] = rad_acc[k];
        }
    }
}
