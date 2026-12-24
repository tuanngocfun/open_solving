#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;

static constexpr int LMAX = 5666666;
static constexpr int PMAX = 12000000;
static constexpr int D_FF = 60000;
static const string OUT_DIR = "/working_dir/c_b19a2b5edac8ea1a/";

static inline uint64_t mulmod(uint64_t a, uint64_t b, uint64_t m) {
    return (uint64_t)((__uint128_t)a * b % m);
}
static inline uint64_t powmod(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1 % m; a %= m;
    while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; }
    return r;
}
static uint64_t mult_order(uint64_t base, uint64_t p, const vector<pair<uint64_t,int>>& fac) {
    uint64_t e = p - 1;
    for (auto [q, c] : fac) while (e % q == 0 && powmod(base, e / q, p) == 1) e /= q;
    return e;
}
static void strip_mpz(mpz_class& n, const mpz_class& b) {
    mpz_class g;
    while (true) {
        mpz_gcd(g.get_mpz_t(), n.get_mpz_t(), b.get_mpz_t());
        if (g <= 1) break;
        n /= g;
    }
}
static int cap_mpz(mpz_class n, int e, int cut) {
    unsigned long d = (e % 2 == 0) ? (unsigned long)e : 2UL * (unsigned long)e;
    unsigned long j0 = (unsigned long)(cut - 1) / d + 1;
    unsigned long p = 1UL + d * j0;
    int k = 0;
    while (n >= p) { n /= p; k++; p += d; }
    return k;
}
static int cap_ap_ub(int d, double rhs) {
    if (rhs <= 0) return 0;
    long long s = (d % 2 == 0) ? d : 2LL * d;
    long long j0 = (PMAX - 1) / s + 1;
    long long p0 = 1 + s * j0;
    if (log((double)p0) > rhs + 1e-7) return 0;
    double a = (double)p0 / (double)s;
    double lns = log((double)s);
    double lg_a = lgamma(a);
    double rhs_safe = rhs + 1e-7;
    int lo = 1, hi = (int)(rhs_safe / log((double)p0)) + 2;
    while (lo < hi) {
        int mid = lo + (hi - lo + 1) / 2;
        double lhs = mid * lns + lgamma(a + mid) - lg_a;
        if (lhs <= rhs_safe) lo = mid;
        else hi = mid - 1;
    }
    return lo;
}

int main(int argc, char** argv) {
    if (argc < 5) {
        cerr << "Usage: " << argv[0] << " <infile> <D_PHI> <outfile> <borderfile>\n";
        return 1;
    }
    string INFILE = argv[1];
    int D_PHI = atoi(argv[2]);
    string OUTFILE = argv[3];
    string BORDERFILE = argv[4];

    auto t0 = chrono::steady_clock::now();
    vector<int> spf(PMAX + 1, 0);
    for (int i = 2; i <= PMAX; ++i) {
        if (!spf[i]) {
            spf[i] = i;
            if ((long long)i * i <= PMAX)
                for (int j = i * i; j <= PMAX; j += i) if (!spf[j]) spf[j] = i;
        }
    }
    vector<int> phi(LMAX + 1);
    iota(phi.begin(), phi.end(), 0);
    for (int i = 2; i <= LMAX; ++i)
        if (phi[i] == i)
            for (int j = i; j <= LMAX; j += i) phi[j] -= phi[j] / i;

    vector<int> mu(LMAX + 1, 1);
    vector<uint8_t> is_comp(LMAX + 1, 0);
    for (int i = 2; i <= LMAX; ++i) {
        if (!is_comp[i]) {
            for (int j = i; j <= LMAX; j += i) { is_comp[j] = 1; mu[j] = -mu[j]; }
            if ((long long)i * i <= LMAX)
                for (int j = i * i; j <= LMAX; j += i * i) mu[j] = 0;
        }
    }

    vector<int> cnt_e(LMAX + 1, 0);
    vector<double> ln_o2_d(LMAX + 1, 0.0);
    vector<vector<int>> o2_primes(D_PHI + 1);
    for (int p = 3; p <= PMAX; ++p) {
        if (spf[p] != p) continue;
        int x = p - 1;
        vector<pair<uint64_t,int>> fac;
        while (x > 1) {
            int q = spf[x], c = 0;
            while (x % q == 0) { x /= q; ++c; }
            fac.push_back({(uint64_t)q, c});
        }
        uint64_t o2 = mult_order(2, p, fac);
        if (o2 <= LMAX) ln_o2_d[o2] += log((double)p);
        if ((int)o2 <= D_PHI) o2_primes[o2].push_back(p);
        if (p >= 5) {
            uint64_t o3 = mult_order(3, p, fac);
            uint64_t e = (o2 / std::gcd(o2, o3)) * o3;
            if (e <= LMAX) cnt_e[e]++;
        }
    }

    const double LN2 = log(2.0);
    vector<int> cap_ap(LMAX + 1, 0);
    for (int d = 1; d <= LMAX; ++d)
        cap_ap[d] = cap_ap_ub(d, ((double)phi[d] + 2.0) * LN2 - ln_o2_d[d]);

    vector<int> cap_ff_e(D_FF + 1, 0);
    { ifstream fcf(OUT_DIR + "w46_s3_nz_caps_60k.txt"); int e, c; while (fcf >> e >> c) cap_ff_e[e] = c; }

    ifstream fin(INFILE);
    vector<int> rem; int x;
    while (fin >> x) rem.push_back(x);
    int N = (int)rem.size();

    auto compute_Md = [&](int d) -> mpz_class {
        mpz_class num(1), den(1), tmp;
        for (int k = 1; (long long)k * k <= d; ++k) {
            if (d % k == 0) {
                if (mu[k] == 1) { tmp = 1; tmp <<= (d / k); tmp -= 1; num *= tmp; }
                else if (mu[k] == -1) { tmp = 1; tmp <<= (d / k); tmp -= 1; den *= tmp; }
                int k2 = d / k;
                if (k2 != k) {
                    if (mu[k2] == 1) { tmp = 1; tmp <<= (d / k2); tmp -= 1; num *= tmp; }
                    else if (mu[k2] == -1) { tmp = 1; tmp <<= (d / k2); tmp -= 1; den *= tmp; }
                }
            }
        }
        mpz_class M = num / den;
        for (int p : o2_primes[d]) { mpz_class mp_p(p); strip_mpz(M, mp_p); }
        return M;
    };

    const int CACHE_LIM = min(D_PHI, 20000);
    unordered_map<int, mpz_class> M_cache;
    unordered_set<int> need_cache;
    for (int L : rem) {
        for (int a = 1; (long long)a * a <= L; ++a) {
            if (L % a != 0) continue;
            if (a <= CACHE_LIM && cap_ap[a] > 0) need_cache.insert(a);
            int d2 = L / a;
            if (d2 <= CACHE_LIM && cap_ap[d2] > 0) need_cache.insert(d2);
        }
    }
    for (int d : need_cache) M_cache[d] = compute_Md(d);
    auto t1 = chrono::steady_clock::now();
    cerr << "Cached " << M_cache.size() << " M_d (d<=" << CACHE_LIM << ") in "
         << fixed << setprecision(1) << chrono::duration<double>(t1 - t0).count() << "s\n";

    atomic<int> next_i(0), closed_cnt(0), rem_cnt(0), exact_ok(0), exact_bad(0);
    vector<char> is_closed(N, 0);
    vector<double> final_tot(N, 0.0), final_s(N, 0.0), final_rs(N, 0.0), final_rt(N, 0.0);
    mutex worst_mtx;
    mpq_class worst_q = 0, worst_qS = 0, worst_qRs = 0, worst_qRt = 0;
    int worst_qL = 0;

    auto worker = [&]() {
        mpz_class three(3), r, g;
        while (true) {
            int i = next_i.fetch_add(1);
            if (i >= N) break;
            int L = rem[i];
            double s = 0.0, r_small = 0.0, r_tail = 0.0;
            vector<pair<int, int>> used_caps;
            vector<pair<double, int>> cands;
            for (int a = 1; (long long)a * a <= L; ++a) {
                if (L % a != 0) continue;
                for (int k = 0; k < 2; ++k) {
                    int d = (k == 0) ? a : (L / a);
                    if (k == 1 && d == a) continue;
                    if (cnt_e[d]) s += (double)cnt_e[d] / (double)d;
                    if (d <= D_FF && cap_ff_e[d]) r_small += (double)cap_ff_e[d] / (double)d;
                    if (cap_ap[d] > 0) {
                        double c = (double)cap_ap[d] / (double)max(d, D_FF);
                        r_tail += c;
                        if (d <= D_PHI) cands.push_back({c, d});
                    }
                }
            }
            double upper = s + r_small + r_tail;
            sort(cands.begin(), cands.end(), [](auto& A, auto& B){
                int bA = A.second / 5000, bB = B.second / 5000;
                if (bA != bB) return bA < bB;
                return A.first > B.first;
            });
            for (auto [c_ub, d] : cands) {
                if (upper < 1.0 - 1e-9) break;
                mpz_class M_loc;
                const mpz_class* Mp = nullptr;
                auto it = M_cache.find(d);
                if (it != M_cache.end()) Mp = &it->second;
                else { M_loc = compute_Md(d); Mp = &M_loc; }
                const mpz_class& M = *Mp;
                int c_num = 0;
                if (M > 1) {
                    mpz_powm_ui(r.get_mpz_t(), three.get_mpz_t(), (unsigned long)L, M.get_mpz_t());
                    r -= 1;
                    mpz_gcd(g.get_mpz_t(), M.get_mpz_t(), r.get_mpz_t());
                    if (g > 1) c_num = cap_mpz(g, d, PMAX);
                }
                used_caps.push_back({d, c_num});
                double c_ex = (double)c_num / (double)max(d, D_FF);
                r_tail -= (c_ub - c_ex);
                upper = s + r_small + r_tail;
            }
            final_s[i] = s; final_rs[i] = r_small; final_rt[i] = r_tail; final_tot[i] = upper;
            if (upper < 1.0 - 1e-9) {
                if (upper >= 0.99) {
                    unordered_map<int, int> override_cap;
                    for (auto [d, c] : used_caps) override_cap[d] = c;
                    mpq_class qS = 0, qRs = 0, qRt = 0;
                    for (int a = 1; (long long)a * a <= L; ++a) {
                        if (L % a != 0) continue;
                        for (int k = 0; k < 2; ++k) {
                            int d = (k == 0) ? a : (L / a);
                            if (k == 1 && d == a) continue;
                            if (cnt_e[d]) qS += mpq_class(cnt_e[d], d);
                            if (d <= D_FF && cap_ff_e[d]) qRs += mpq_class(cap_ff_e[d], d);
                            auto it = override_cap.find(d);
                            int c_tail = (it != override_cap.end()) ? it->second : cap_ap[d];
                            if (c_tail > 0) qRt += mpq_class(c_tail, max(d, D_FF));
                        }
                    }
                    mpq_class q_tot = qS + qRs + qRt;
                    if (q_tot < 1) {
                        exact_ok.fetch_add(1); is_closed[i] = 1; closed_cnt.fetch_add(1);
                        lock_guard<mutex> lk(worst_mtx);
                        if (q_tot > worst_q) {
                            worst_q = q_tot; worst_qL = L; worst_qS = qS; worst_qRs = qRs; worst_qRt = qRt;
                        }
                    } else {
                        exact_bad.fetch_add(1); rem_cnt.fetch_add(1);
                    }
                } else {
                    is_closed[i] = 1; closed_cnt.fetch_add(1);
                }
            } else {
                rem_cnt.fetch_add(1);
            }
        }
    };

    thread th1(worker), th2(worker);
    th1.join(); th2.join();
    auto t2 = chrono::steady_clock::now();

    double max_cl = 0; int max_cl_L = 0, b_cnt = 0;
    ofstream fo(OUTFILE);
    ofstream fb(BORDERFILE);
    for (int i = 0; i < N; ++i) {
        if (is_closed[i]) {
            if (final_tot[i] > max_cl) { max_cl = final_tot[i]; max_cl_L = rem[i]; }
            if (final_tot[i] >= 0.99) {
                b_cnt++;
                fb << rem[i] << " " << setprecision(15) << final_s[i] << " "
                   << final_rs[i] << " " << final_rt[i] << " " << final_tot[i] << "\n";
            }
        } else {
            fo << rem[i] << "\n";
        }
    }
    fo.close(); fb.close();

    cout << "Stage-A2b-Phi (D_FF=" << D_FF << ", D_PHI=" << D_PHI << ", 2 threads) on " << N
         << " items in " << fixed << setprecision(1) << chrono::duration<double>(t2 - t1).count() << "s:\n";
    cout << "  Closed (<1-1e-9): " << closed_cnt.load() << " (borderline >=0.99 exact mpq_class verified ok="
         << exact_ok.load() << ", bad=" << exact_bad.load() << ")\n";
    cout << "  Still remaining:  " << rem_cnt.load() << "\n";
    cout << "  Worst closed (double): L=" << max_cl_L << " tot=" << fixed << setprecision(8) << max_cl << "\n";
    if (worst_qL > 0) {
        mpq_class qdef = mpq_class(1) - worst_q;
        cout << "  Worst closed (exact mpq_class): L=" << worst_qL
             << " S=" << worst_qS.get_str() << " (" << fixed << setprecision(10) << worst_qS.get_d() << ")"
             << " R_sm=" << worst_qRs.get_str()
             << " R_tl=" << worst_qRt.get_str() << " (" << worst_qRt.get_d() << ")"
             << " upper=" << worst_q.get_str() << " (" << worst_q.get_d() << ")"
             << " deficit=" << qdef.get_str() << " (" << qdef.get_d() << ")\n";
    }
    return 0;
}
