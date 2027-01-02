#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <gmp.h>

typedef struct { mpz_t x, z; } Pt;

static void xdbl(Pt *R, const Pt *P, const mpz_t a24, const mpz_t n,
                 mpz_t u, mpz_t v, mpz_t t) {
    mpz_add(u, P->x, P->z);
    mpz_mul(u, u, u); mpz_mod(u, u, n);
    mpz_sub(v, P->x, P->z);
    mpz_mul(v, v, v); mpz_mod(v, v, n);
    mpz_sub(t, u, v);
    mpz_mul(R->x, u, v); mpz_mod(R->x, R->x, n);
    mpz_mul(R->z, a24, t); mpz_mod(R->z, R->z, n);
    mpz_add(R->z, R->z, v);
    mpz_mul(R->z, R->z, t); mpz_mod(R->z, R->z, n);
}

static void xadd(Pt *R, const Pt *P, const Pt *Q, const Pt *D, const mpz_t n,
                 mpz_t u, mpz_t v, mpz_t t1, mpz_t t2) {
    mpz_sub(u, P->x, P->z);
    mpz_add(v, Q->x, Q->z);
    mpz_mul(u, u, v); mpz_mod(u, u, n);
    mpz_add(v, P->x, P->z);
    mpz_sub(t1, Q->x, Q->z);
    mpz_mul(v, v, t1); mpz_mod(v, v, n);
    mpz_add(t1, u, v);
    mpz_sub(t2, u, v);
    mpz_mul(t1, t1, t1); mpz_mod(t1, t1, n);
    mpz_mul(t2, t2, t2); mpz_mod(t2, t2, n);
    mpz_mul(R->x, D->z, t1); mpz_mod(R->x, R->x, n);
    mpz_mul(R->z, D->x, t2); mpz_mod(R->z, R->z, n);
}

static void ladder(Pt *out, const Pt *P, unsigned long k, const mpz_t a24, const mpz_t n) {
    if (k == 1) { mpz_set(out->x, P->x); mpz_set(out->z, P->z); return; }
    Pt R0, R1, T;
    mpz_inits(R0.x, R0.z, R1.x, R1.z, T.x, T.z, NULL);
    mpz_t u, v, t1, t2;
    mpz_inits(u, v, t1, t2, NULL);
    mpz_set(R0.x, P->x); mpz_set(R0.z, P->z);
    xdbl(&R1, P, a24, n, u, v, t1);
    int top = 63 - __builtin_clzl(k);
    for (int i = top - 1; i >= 0; i--) {
        if ((k >> i) & 1UL) {
            xadd(&T, &R0, &R1, P, n, u, v, t1, t2);
            mpz_set(R0.x, T.x); mpz_set(R0.z, T.z);
            xdbl(&T, &R1, a24, n, u, v, t1);
            mpz_set(R1.x, T.x); mpz_set(R1.z, T.z);
        } else {
            xadd(&T, &R0, &R1, P, n, u, v, t1, t2);
            mpz_set(R1.x, T.x); mpz_set(R1.z, T.z);
            xdbl(&T, &R0, a24, n, u, v, t1);
            mpz_set(R0.x, T.x); mpz_set(R0.z, T.z);
        }
    }
    mpz_set(out->x, R0.x); mpz_set(out->z, R0.z);
    mpz_clears(R0.x, R0.z, R1.x, R1.z, T.x, T.z, u, v, t1, t2, NULL);
}

static int ecm_curve(mpz_t out, const mpz_t n, unsigned long sigma, unsigned long B1,
                     unsigned long *primes, size_t nprimes) {
    mpz_t u, v, t, t2, a24, g, num, den;
    mpz_inits(u, v, t, t2, a24, g, num, den, NULL);
    Pt P, Q;
    mpz_inits(P.x, P.z, Q.x, Q.z, NULL);

    /* Suyama parameterization */
    mpz_set_ui(u, sigma);
    mpz_mul(u, u, u); mpz_sub_ui(u, u, 5); mpz_mod(u, u, n);
    mpz_set_ui(v, 4 * sigma); mpz_mod(v, v, n);

    mpz_mul(P.x, u, u); mpz_mod(P.x, P.x, n);
    mpz_mul(P.x, P.x, u); mpz_mod(P.x, P.x, n);
    mpz_mul(P.z, v, v); mpz_mod(P.z, P.z, n);
    mpz_mul(P.z, P.z, v); mpz_mod(P.z, P.z, n);

    mpz_sub(t, v, u);
    mpz_mul(num, t, t); mpz_mod(num, num, n);
    mpz_mul(num, num, t); mpz_mod(num, num, n);
    mpz_mul_ui(t2, u, 3); mpz_add(t2, t2, v); mpz_mod(t2, t2, n);
    mpz_mul(num, num, t2); mpz_mod(num, num, n);

    mpz_mul_ui(den, P.x, 16); mpz_mod(den, den, n);
    mpz_mul(den, den, v); mpz_mod(den, den, n);

    mpz_gcd(g, den, n);
    if (mpz_cmp_ui(g, 1) > 0) {
        int ok = (mpz_cmp(g, n) < 0);
        if (ok) mpz_set(out, g);
        mpz_clears(u, v, t, t2, a24, g, num, den, P.x, P.z, Q.x, Q.z, NULL);
        return ok;
    }
    mpz_invert(den, den, n);
    mpz_mul(a24, num, den); mpz_mod(a24, a24, n);

    for (size_t i = 0; i < nprimes; i++) {
        unsigned long p = primes[i];
        if (p > B1) break;
        unsigned long pk = p;
        while (pk <= B1 / p) pk *= p;
        ladder(&Q, &P, pk, a24, n);
        mpz_set(P.x, Q.x); mpz_set(P.z, Q.z);
        if ((i & 127) == 127) {
            mpz_gcd(g, P.z, n);
            if (mpz_cmp_ui(g, 1) > 0) {
                int ok = (mpz_cmp(g, n) < 0);
                if (ok) mpz_set(out, g);
                mpz_clears(u, v, t, t2, a24, g, num, den, P.x, P.z, Q.x, Q.z, NULL);
                return ok;
            }
        }
    }
    mpz_gcd(g, P.z, n);
    int ok = (mpz_cmp_ui(g, 1) > 0 && mpz_cmp(g, n) < 0);
    if (ok) mpz_set(out, g);
    mpz_clears(u, v, t, t2, a24, g, num, den, P.x, P.z, Q.x, Q.z, NULL);
    return ok;
}

int main(int argc, char **argv) {
    if (argc < 2) return 1;
    mpz_t n, f;
    mpz_inits(n, f, NULL);
    mpz_set_str(n, argv[1], 10);
    unsigned long B1 = (argc >= 3) ? strtoul(argv[2], NULL, 10) : 50000;
    unsigned long max_curves = (argc >= 4) ? strtoul(argv[3], NULL, 10) : 200;
    unsigned long s_start = (argc >= 5) ? strtoul(argv[4], NULL, 10) : 6;

    /* Sieve primes up to B1 */
    char *sieve = calloc(B1 + 1, 1);
    unsigned long *primes = malloc((B1 / 2 + 16) * sizeof(unsigned long));
    size_t nprimes = 0;
    for (unsigned long i = 2; i <= B1; i++) {
        if (!sieve[i]) {
            primes[nprimes++] = i;
            if (i <= B1 / i)
                for (unsigned long j = i * i; j <= B1; j += i) sieve[j] = 1;
        }
    }
    free(sieve);

    for (unsigned long c = 0; c < max_curves; c++) {
        unsigned long sig = s_start + c;
        if (ecm_curve(f, n, sig, B1, primes, nprimes)) {
            gmp_printf("FOUND sigma=%lu %Zd\n", sig, f);
            free(primes);
            mpz_clears(n, f, NULL);
            return 0;
        }
    }
    puts("NOT_FOUND");
    free(primes);
    mpz_clears(n, f, NULL);
    return 0;
}
