#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
#include <thread>
#include <vector>
#include <gmp.h>
#include <gmpxx.h>

using namespace std;
using U = uint64_t;

static inline U powmod(U a, U e, U p) {
    U r = 1;
    while (e) {
        if (e & 1) r = (U)((__uint128_t)r * a % p);
        a = (U)((__uint128_t)a * a % p);
        e >>= 1;
    }
    return r;
}

static inline U ord_mod(U a, U p, const vector<int>& pr) {
    U d = p - 1;
    for (int q : pr) {
        while (d % q == 0 && powmod(a, d / q, p) == 1) d /= q;
    }
    return d;
}

static inline mpz_class pow2_mpz(unsigned long n) {
    mpz_class a = 0;
    mpz_setbit(a.get_mpz_t(), n);
    return a;
}

// Division-free exact 3^e mod (2^m - 1) using shift+add reduction (m >= 2).
static void pow3_mod_mersenne(unsigned long e, unsigned long m, const mpz_class& mod,
                              mpz_class& res, mpz_class& base, mpz_class& hi, mpz_class& lo) {
    mpz_set_ui(res.get_mpz_t(), 1);
    mpz_set_ui(base.get_mpz_t(), 3);
    auto reduce = [&](mpz_class& x) {
        while (mpz_sizeinbase(x.get_mpz_t(), 2) > m) {
            mpz_tdiv_q_2exp(hi.get_mpz_t(), x.get_mpz_t(), m);
            mpz_tdiv_r_2exp(lo.get_mpz_t(), x.get_mpz_t(), m);
            mpz_add(x.get_mpz_t(), hi.get_mpz_t(), lo.get_mpz_t());
            if (mpz_cmp(x.get_mpz_t(), mod.get_mpz_t()) == 0) {
                mpz_set_ui(x.get_mpz_t(), 0);
                break;
            }
        }
        if (mpz_cmp(x.get_mpz_t(), mod.get_mpz_t()) >= 0) {
            mpz_sub(x.get_mpz_t(), x.get_mpz_t(), mod.get_mpz_t());
        }
    };
    while (e) {
        if (e & 1) {
            mpz_mul(res.get_mpz_t(), res.get_mpz_t(), base.get_mpz_t());
            reduce(res);
        }
        e >>= 1;
        if (e) {
            mpz_mul(base.get_mpz_t(), base.get_mpz_t(), base.get_mpz_t());
            reduce(base);
        }
    }
}

// Division-free exact 3^e mod (2^m + 1) using shift-sub reduction (m >= 1).
static void pow3_mod_fermat(unsigned long e, unsigned long m, const mpz_class& mod,
                            mpz_class& res, mpz_class& base, mpz_class& hi, mpz_class& lo) {
    mpz_set_ui(res.get_mpz_t(), 1);
    mpz_set_ui(base.get_mpz_t(), 3);
    auto reduce = [&](mpz_class& x) {
        while (mpz_cmp(x.get_mpz_t(), mod.get_mpz_t()) >= 0) {
            mpz_tdiv_q_2exp(hi.get_mpz_t(), x.get_mpz_t(), m);
            mpz_tdiv_r_2exp(lo.get_mpz_t(), x.get_mpz_t(), m);
            mpz_sub(x.get_mpz_t(), lo.get_mpz_t(), hi.get_mpz_t());
            while (mpz_sgn(x.get_mpz_t()) < 0) {
                mpz_add(x.get_mpz_t(), x.get_mpz_t(), mod.get_mpz_t());
            }
        }
    };
    while (e) {
        if (e & 1) {
            mpz_mul(res.get_mpz_t(), res.get_mpz_t(), base.get_mpz_t());
            reduce(res);
        }
        e >>= 1;
        if (e) {
            mpz_mul(base.get_mpz_t(), base.get_mpz_t(), base.get_mpz_t());
            reduce(base);
        }
    }
}

struct Task {
    int L;
    U ksum, ubest, sav;
};

struct Result {
    int L;
    U ksum, sav;
    int status; // 0 = G_free == 1 (CLOSED), 1 = G_free > 1 (needs factoring)
    string gfree_str;
    int gfree_bits;
    int n_stripped;
};

struct Workspace {
    mpz_class a, res, base, hi, lo, g;
    vector<int> divs;
};

// Exact odd(G_L) = odd(gcd(2^L - 1, 3^L - 1)) via pairwise-coprime dyadic split
// and division-free Mersenne/Fermat pow3_mod, then stripped of all primes p <= P with e_p | L.
static void compute_gl_free(
    int L,
    const vector<int>& spf,
    const vector<vector<int>>& primes_by_e,
    mpz_class& gfree,
    int& n_stripped,
    Workspace& ws
) {
    unsigned long ulL = (unsigned long)L;
    unsigned long m = ulL;
    while ((m & 1) == 0) m >>= 1;

    mpz_set_ui(gfree.get_mpz_t(), 1);

    // 1. Factor A_0 = 2^m - 1 (Mersenne-type)
    if (m >= 2) {
        ws.a = pow2_mpz(m) - 1;
        pow3_mod_mersenne(ulL, m, ws.a, ws.res, ws.base, ws.hi, ws.lo);
        if (mpz_sgn(ws.res.get_mpz_t()) == 0) ws.res = ws.a;
        mpz_sub_ui(ws.res.get_mpz_t(), ws.res.get_mpz_t(), 1);
        mpz_gcd(ws.g.get_mpz_t(), ws.a.get_mpz_t(), ws.res.get_mpz_t());
        mp_bitcnt_t z = mpz_scan1(ws.g.get_mpz_t(), 0);
        if (z > 0) mpz_fdiv_q_2exp(ws.g.get_mpz_t(), ws.g.get_mpz_t(), z);
        if (mpz_cmp_ui(ws.g.get_mpz_t(), 1) > 0) {
            mpz_mul(gfree.get_mpz_t(), gfree.get_mpz_t(), ws.g.get_mpz_t());
        }
    }

    // 2. Factors A_j = 2^(2^j * m) + 1 (Fermat-type) for 2^j * m < L
    unsigned long k = m;
    while (k < ulL) {
        ws.a = pow2_mpz(k) + 1;
        pow3_mod_fermat(ulL, k, ws.a, ws.res, ws.base, ws.hi, ws.lo);
        if (mpz_sgn(ws.res.get_mpz_t()) == 0) ws.res = ws.a;
        mpz_sub_ui(ws.res.get_mpz_t(), ws.res.get_mpz_t(), 1);
        mpz_gcd(ws.g.get_mpz_t(), ws.a.get_mpz_t(), ws.res.get_mpz_t());
        mp_bitcnt_t z = mpz_scan1(ws.g.get_mpz_t(), 0);
        if (z > 0) mpz_fdiv_q_2exp(ws.g.get_mpz_t(), ws.g.get_mpz_t(), z);
        if (mpz_cmp_ui(ws.g.get_mpz_t(), 1) > 0) {
            mpz_mul(gfree.get_mpz_t(), gfree.get_mpz_t(), ws.g.get_mpz_t());
        }
        k <<= 1;
    }

    // Extra safety: ensure odd
    mp_bitcnt_t z0 = mpz_scan1(gfree.get_mpz_t(), 0);
    if (z0 > 0) mpz_fdiv_q_2exp(gfree.get_mpz_t(), gfree.get_mpz_t(), z0);

    // 3. Collect all divisors d | L and strip known primes p <= P with e_p == d
    n_stripped = 0;
    if (mpz_cmp_ui(gfree.get_mpz_t(), 1) == 0) return;

    auto& divs = ws.divs;
    divs.clear();
    divs.push_back(1);
    int t = L;
    while (t > 1) {
        int p = spf[t], pw = 1;
        size_t sz = divs.size();
        while (t % p == 0) {
            t /= p;
            pw *= p;
            for (size_t i = 0; i < sz; i++) divs.push_back(divs[i] * pw);
        }
    }

    for (int d : divs) {
        if (d >= (int)primes_by_e.size()) continue;
        for (int p : primes_by_e[d]) {
            if (mpz_cmp_ui(gfree.get_mpz_t(), 1) == 0) return;
            if (mpz_divisible_ui_p(gfree.get_mpz_t(), (unsigned long)p)) {
                n_stripped++;
                while (mpz_divisible_ui_p(gfree.get_mpz_t(), (unsigned long)p)) {
                    mpz_divexact_ui(gfree.get_mpz_t(), gfree.get_mpz_t(), (unsigned long)p);
                }
            }
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 5) {
        cerr << "Usage: " << argv[0] << " <P_cutoff> <maxL> <threads> <in1:out1> [in2:out2 ...]\n";
        return 2;
    }
    int P = atoi(argv[1]);
    int maxL = atoi(argv[2]);
    int n_threads = atoi(argv[3]);

    // Explicit CLI invocation header logging (closes W57-C1 audit note)
    cout << "CLI_HEADER binary=" << argv[0]
         << " P_cutoff=" << P
         << " maxL=" << maxL
         << " threads=" << n_threads
         << " specs=" << (argc - 4) << "\n";
    cerr << "CLI_HEADER binary=" << argv[0]
         << " P_cutoff=" << P
         << " maxL=" << maxL
         << " threads=" << n_threads
         << " specs=" << (argc - 4) << "\n";
    for (int ai = 4; ai < argc; ai++) {
        string spec = argv[ai];
        size_t colon = spec.find(':');
        string in_name = (colon == string::npos) ? spec : spec.substr(0, colon);
        string out_name = (colon == string::npos) ? "" : spec.substr(colon + 1);
        cout << "CLI_SPEC idx=" << (ai - 4) << " input=" << in_name << " output=" << out_name << "\n";
        cerr << "CLI_SPEC idx=" << (ai - 4) << " input=" << in_name << " output=" << out_name << "\n";
    }
    cout << flush;
    cerr << flush;

    auto t0 = chrono::steady_clock::now();

    // Sieve SPF up to P
    vector<int> spf(P + 1, 0);
    vector<int> primes;
    primes.reserve(P / 12);
    for (int p = 2; p <= P; p++) {
        if (!spf[p]) { spf[p] = p; primes.push_back(p); }
        for (int q : primes) {
            if (q > spf[p] || 1LL * q * p > P) break;
            spf[q * p] = q;
        }
    }

    // Bucket primes p >= 5 (p <= P) by e_p <= maxL
    vector<vector<int>> primes_by_e(maxL + 1);
    int total_bucketed = 0;
    vector<int> f;
    f.reserve(16);
    for (int p : primes) {
        if (p < 5) continue;
        int x = p - 1;
        f.clear();
        while (x > 1) {
            int q = spf[x];
            f.push_back(q);
            while (x % q == 0) x /= q;
        }
        U d = ord_mod(2, p, f);
        if (d > (U)maxL) continue;
        U b = ord_mod(3, p, f);
        if (b > (U)maxL) continue;
        U e = lcm(d, b);
        if (e <= (U)maxL) {
            primes_by_e[e].push_back(p);
            total_bucketed++;
        }
    }
    auto t1 = chrono::steady_clock::now();
    cerr << "Sieve done in " << fixed << setprecision(1)
         << chrono::duration<double>(t1 - t0).count() << "s: "
         << primes.size() << " primes <= " << P
         << ", bucketed " << total_bucketed << " with e_p <= " << maxL << "\n" << flush;

    for (int ai = 4; ai < argc; ai++) {
        string spec = argv[ai];
        size_t colon = spec.find(':');
        if (colon == string::npos) {
            cerr << "Bad in:out spec: " << spec << "\n";
            return 2;
        }
        string in_path = spec.substr(0, colon);
        string out_path = spec.substr(colon + 1);

        vector<Task> tasks;
        {
            ifstream fin(in_path);
            if (!fin) { cerr << "FATAL: Cannot open input file " << in_path << "\n"; return 2; }
            string hdr;
            if (!getline(fin, hdr)) {
                cerr << "FATAL: Input file is empty: " << in_path << "\n";
                return 2;
            }
            Task tk;
            while (fin >> tk.L >> tk.ksum >> tk.ubest >> tk.sav) {
                if (tk.L <= 0 || tk.L > maxL) {
                    cerr << "FATAL: L=" << tk.L << " out of bounds [1, " << maxL << "]\n";
                    return 2;
                }
                tasks.push_back(tk);
            }
            if (!fin.eof()) {
                cerr << "FATAL: Malformed row in input file " << in_path << "\n";
                return 2;
            }
            if (tasks.empty()) {
                cerr << "FATAL: Input file has 0 valid rows: " << in_path << "\n";
                return 2;
            }
        }

        auto tc0 = chrono::steady_clock::now();
        vector<Result> results(tasks.size());
        atomic<size_t> next_idx{0};
        vector<thread> pool;
        for (int tid = 0; tid < n_threads; tid++) {
            pool.emplace_back([&]() {
                mpz_class gfree;
                Workspace ws;
                ws.divs.reserve(1024);
                while (true) {
                    size_t i = next_idx.fetch_add(1, memory_order_relaxed);
                    if (i >= tasks.size()) break;
                    int ns = 0;
                    compute_gl_free(tasks[i].L, spf, primes_by_e, gfree, ns, ws);
                    Result& r = results[i];
                    r.L = tasks[i].L;
                    r.ksum = tasks[i].ksum;
                    r.sav = tasks[i].sav;
                    r.n_stripped = ns;
                    if (mpz_cmp_ui(gfree.get_mpz_t(), 1) == 0) {
                        r.status = 0;
                        r.gfree_str = "1";
                        r.gfree_bits = 1;
                    } else {
                        r.status = 1;
                        char* s = mpz_get_str(nullptr, 10, gfree.get_mpz_t());
                        r.gfree_str = s;
                        free(s);
                        r.gfree_bits = (int)mpz_sizeinbase(gfree.get_mpz_t(), 2);
                    }
                }
            });
        }
        for (auto& th : pool) th.join();
        auto tc1 = chrono::steady_clock::now();

        ofstream fout(out_path);
        if (!fout) { cerr << "FATAL: Cannot open output file " << out_path << "\n"; return 2; }
        fout << "L\tknown_sum_ceil\tsaving\tstatus\tn_stripped\tgfree_bits\tG_L_free\n";
        size_t c0 = 0, c1 = 0;
        for (const auto& r : results) {
            if (r.status == 0) c0++; else c1++;
            fout << r.L << '\t' << r.ksum << '\t' << r.sav << '\t'
                 << (r.status == 0 ? "FREE_EQ_1" : "FREE_GT_1") << '\t'
                 << r.n_stripped << '\t' << r.gfree_bits << '\t' << r.gfree_str << '\n';
        }
        fout.close();

        cout << "CHUNK " << in_path << " -> " << out_path
             << " P_cutoff=" << P
             << " maxL=" << maxL
             << " threads=" << n_threads
             << " total=" << results.size()
             << " G_L_free_eq_1=" << c0
             << " G_L_free_gt_1=" << c1
             << " L=[" << (tasks.empty() ? 0 : tasks.front().L) << ".." << (tasks.empty() ? 0 : tasks.back().L) << "]"
             << " time=" << fixed << setprecision(1) << chrono::duration<double>(tc1 - tc0).count() << "s\n" << flush;
    }
    return 0;
}
