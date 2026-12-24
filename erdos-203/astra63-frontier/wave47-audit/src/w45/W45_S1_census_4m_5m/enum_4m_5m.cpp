#include <iostream>
#include <vector>
#include <cmath>
#include <cstdint>
#include <algorithm>
#include <fstream>
#include <iomanip>

static uint64_t mod_mul(uint64_t a, uint64_t b, uint64_t m) {
    return (uint64_t)((__uint128_t)a * b % m);
}

static uint64_t mod_pow(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1;
    a %= m;
    while (e > 0) {
        if (e & 1) r = mod_mul(r, a, m);
        a = mod_mul(a, a, m);
        e >>= 1;
    }
    return r;
}

int main() {
    const int PMAX = 10000000;
    const int LMIN = 4000001;
    const int LMAX = 5000000;

    std::vector<int> spf(PMAX + 1, 0);
    std::vector<int> primes;
    primes.reserve(700000);
    for (int i = 2; i <= PMAX; ++i) {
        if (spf[i] == 0) {
            spf[i] = i;
            if (i >= 5) primes.push_back(i);
            if ((int64_t)i * i <= PMAX) {
                for (int j = i * i; j <= PMAX; j += i) {
                    if (spf[j] == 0) spf[j] = i;
                }
            }
        }
    }

    std::vector<int> count_e(LMAX + 1, 0);
    int used_primes = 0;
    for (int p : primes) {
        int e = p - 1;
        int tmp = e;
        std::vector<int> qs;
        while (tmp > 1) {
            int q = spf[tmp];
            qs.push_back(q);
            while (tmp % q == 0) tmp /= q;
        }
        for (int q : qs) {
            while (e % q == 0 && mod_pow(2, e / q, p) == 1 && mod_pow(3, e / q, p) == 1) {
                e /= q;
            }
        }
        if (e <= LMAX) {
            count_e[e]++;
            used_primes++;
        }
    }

    std::cerr << "Total primes 5..10M: " << primes.size()
              << ", primes with e <= 5M: " << used_primes << "\n";

    std::ofstream fe("count_e_5m_10m.txt");
    for (int e = 1; e <= LMAX; ++e) {
        if (count_e[e] > 0) fe << e << " " << count_e[e] << "\n";
    }
    fe.close();

    std::vector<long double> S(LMAX + 1, 0.0L);
    for (int e = 1; e <= LMAX; ++e) {
        if (count_e[e] == 0) continue;
        long double add = (long double)count_e[e] / (long double)e;
        for (int L = e; L <= LMAX; L += e) {
            S[L] += add;
        }
    }

    struct SliceStats {
        int ge100 = 0;
        int b95_100 = 0;
        int lt095 = 0;
        int total() const { return ge100 + b95_100 + lt095; }
    } sl[3];

    int near_1e4 = 0;
    std::ofstream fcand("candidates_4m_5m_ge0949.txt");
    std::ofstream fnear("near_boundary_4m_5m.txt");

    for (int L = LMIN; L <= LMAX; ++L) {
        long double s = S[L];
        int idx = (L <= 4333333) ? 0 : (L <= 4666666 ? 1 : 2);
        if (s >= 0.949L) fcand << L << "\n";
        if (s >= 1.0L) sl[idx].ge100++;
        else if (s >= 0.95L) sl[idx].b95_100++;
        else sl[idx].lt095++;

        for (long double b : {0.95L, 1.0L}) {
            if (std::fabs(s - b) < 1e-4L) {
                fnear << L << " " << std::setprecision(18) << (double)s << " " << (double)b << "\n";
                near_1e4++;
                break;
            }
        }
    }

    int t_ge100 = sl[0].ge100 + sl[1].ge100 + sl[2].ge100;
    int t_b95 = sl[0].b95_100 + sl[1].b95_100 + sl[2].b95_100;
    int t_lt95 = sl[0].lt095 + sl[1].lt095 + sl[2].lt095;

    std::cout << "L in (4,000,000, 5,000,000] at P = 10,000,000 (long double preview):\n";
    const char* names[3] = {"(4,000,000, 4,333,333]", "(4,333,333, 4,666,666]", "(4,666,666, 5,000,000]"};
    for (int i = 0; i < 3; ++i) {
        std::cout << "  Slice " << (i+1) << " " << names[i]
                  << ": >=1.0=" << sl[i].ge100
                  << ", [0.95,1.0)=" << sl[i].b95_100
                  << ", <0.95=" << sl[i].lt095
                  << ", sum=" << sl[i].total() << "\n";
    }
    std::cout << "  TOTAL: >=1.0=" << t_ge100
              << ", [0.95,1.0)=" << t_b95
              << ", >=0.95=" << (t_ge100 + t_b95)
              << ", <0.95=" << t_lt95
              << ", sum=" << (t_ge100 + t_b95 + t_lt95) << "\n";
    std::cout << "  Near 0.95 or 1.0 (<1e-4): " << near_1e4 << "\n";
    return 0;
}
