// Wave 75 Track 8: Upgraded strict 66-row 50M census (exact __int128 10^18 -> 10^9 brackets).
// Outputs:
//   - 54 rows: q in {5,7,11,13,17,19} x pool in {A,B,C} x mode in {W73_EXACT,W73_STRONGER,W74_T2}
//   - 12 rows: q in {5,7,11,13,17,19} x pool in {ALL_D2} x mode in {W73_STRONGER,W74_T2}
// Rules:
//   mode 0 (W73_EXACT):    n < r  ||  (n == r && t1 < r)
//   mode 1 (W73_STRONGER): n < r  ||  (t1 < r && n < r + t1)
//   mode 2 (W74_T2):       W73_STRONGER  ||  (t1 < r && n == r + t1 && t2 >= 2 && (int64_t)t1*(t1-1) + t2 < r)
// Pools:
//   0 (A):      G1/G2 d2 only
//   1 (B):      A + all d1
//   2 (C):      B + all d0
//   3 (ALL_D2): all d2 (q^2 | e, no G1/G2 restriction)
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <vector>

using U = uint64_t;
#ifndef CENSUS_P
#define CENSUS_P 50000000
#endif
static constexpr int P = CENSUS_P;

static U power(U a, U e, U p) {
    U z = 1;
    for (; e; e >>= 1) {
        if (e & 1) z = z * a % p;
        a = a * a % p;
    }
    return z;
}

struct Record { int p, e; };
struct Group {
    int s = 0, n = 0;
    int t1 = 0, t2 = 0;
    bool remove = false;
    int reason = 0; // 1=count(<r), 2=w73_stronger, 3=w74_t2
    std::vector<int> members;
};

static int slope(int p, int e, int r) {
    U a = power(2, e / r, p), b = power(3, e / r, p);
    if (a == 1) {
        if (b == 1) throw std::runtime_error("nonprimitive");
        return -1;
    }
    if (r < 100) {
        U v = 1;
        for (int j = 0; j < r; ++j) {
            if (v == b) return j;
            v = v * a % p;
        }
    } else {
        int k = 1;
        while ((int64_t)k * k < r) ++k;
        std::unordered_map<U, int> table;
        table.reserve(k * 2);
        U v = 1;
        for (int j = 0; j < k; ++j) {
            table.emplace(v, j);
            v = v * a % p;
        }
        U jump = power(a, r - (k % r), p);
        for (int j = 0; j < k; ++j) {
            auto f = table.find(b);
            if (f != table.end()) return (j * k + f->second) % r;
            b = b * jump % p;
        }
    }
    throw std::runtime_error("slope not found");
}

template <typename Fn>
static void each_factor(int n, const std::vector<int>& spf, Fn f) {
    for (; n > 1;) {
        int r = spf[n], s = 0;
        do { n /= r; ++s; } while (n % r == 0);
        f(r, s);
    }
}

static bool g12(int p, int e, int q) {
    int Q = q * q;
    if (e % Q) return false;
    U a = power(2, e / q, p), b = power(3, e / q, p);
    return a != 1 && (b == 1 || b == a);
}

static void run_peel(const std::vector<Record>& records, const std::vector<int>& spf, int q, int pool, int mode) {
    std::vector<Record> active;
    active.reserve(pool == 0 ? 50000 : (pool == 3 ? 160000 : records.size()));
    int ng = 0;
    for (auto row : records) {
        int d = (row.e % q ? 0 : row.e % (q * q) ? 1 : 2);
        if (pool == 3) {
            if (d == 2) { active.push_back(row); ++ng; }
        } else {
            bool hit = (d == 2 && g12(row.p, row.e, q));
            if (hit) { active.push_back(row); ++ng; }
            else if (d < 2 && (pool == 2 || (pool == 1 && d == 1))) active.push_back(row);
        }
    }
    int init_sz = (int)active.size();
    int rd = 0;
    int total_c1 = 0, total_c2 = 0, total_c3 = 0;
    while (!active.empty()) {
        std::unordered_map<int, Group> gs;
        gs.reserve(active.size() / 4 + 16);
        for (int idx = 0; idx < (int)active.size(); ++idx) {
            auto row = active[idx];
            each_factor(row.e, spf, [&](int r, int s) {
                auto& g = gs[r];
                if (s > g.s) { g.s = s; g.n = 1; }
                else if (s == g.s) ++g.n;
            });
        }
        int c1 = 0, c2 = 0, c3 = 0;
        for (auto& [r, g] : gs) {
            if (g.n < r) {
                g.remove = true;
                g.reason = 1;
                ++c1;
            }
        }
        bool need_dir = false;
        for (auto& [r, g] : gs) {
            if (!g.remove) {
                if ((mode == 0 && g.n == r) || (mode >= 1 && g.n >= r && g.n < 2 * r - 1)) {
                    need_dir = true;
                    g.members.reserve(g.n);
                }
            }
        }
        if (need_dir) {
            for (int idx = 0; idx < (int)active.size(); ++idx) {
                auto row = active[idx];
                each_factor(row.e, spf, [&](int r, int s) {
                    auto& g = gs.at(r);
                    if (s == g.s && !g.remove) {
                        if ((mode == 0 && g.n == r) || (mode >= 1 && g.n >= r && g.n < 2 * r - 1)) {
                            g.members.push_back(idx);
                        }
                    }
                });
            }
            for (auto& [r, g] : gs) {
                if (g.members.empty()) continue;
                std::unordered_map<int, int> cnt;
                cnt.reserve(g.n * 2);
                for (int idx : g.members) {
                    int d = slope(active[idx].p, active[idx].e, r);
                    ++cnt[d];
                }
                int t1 = 0, t2 = 0;
                for (auto& [d, c] : cnt) {
                    if (c >= t1) { t2 = t1; t1 = c; }
                    else if (c > t2) { t2 = c; }
                }
                g.t1 = t1;
                g.t2 = t2;
                if (mode == 0) {
                    if (g.n == r && t1 < r) {
                        g.remove = true;
                        g.reason = 2;
                        ++c2;
                    }
                } else {
                    if (t1 < r && g.n < r + t1) {
                        g.remove = true;
                        g.reason = 2;
                        ++c2;
                    } else if (mode == 2 && t1 < r && g.n == r + t1 && t2 >= 2 &&
                               (int64_t)t1 * (t1 - 1) + t2 < r) {
                        g.remove = true;
                        g.reason = 3;
                        ++c3;
                    }
                }
                g.members.clear();
            }
        }
        if (c1 == 0 && c2 == 0 && c3 == 0) break;
        total_c1 += c1;
        total_c2 += c2;
        total_c3 += c3;
        auto end = std::remove_if(active.begin(), active.end(), [&](Record row) {
            bool bad = false;
            each_factor(row.e, spf, [&](int r, int s) {
                auto& g = gs.at(r);
                if (s == g.s && g.remove) bad = true;
            });
            return bad;
        });
        active.erase(end, active.end());
        ++rd;
    }
    std::array<int, 3> ct{};
    std::array<__int128, 3> lo{}, hi{};
    constexpr U S = 1000000000000000000ULL;
    for (auto row : active) {
        int d = (row.e % q ? 0 : row.e % (q * q) ? 1 : 2);
        ++ct[d];
        __int128 num = (__int128)(d == 0 ? 1 : d == 1 ? q : q * q) * S;
        lo[d] += num / row.e;
        hi[d] += (num + row.e - 1) / row.e;
    }
    const char* pname = (pool == 0 ? "A" : pool == 1 ? "B" : pool == 2 ? "C" : "ALL_D2");
    const char* mname = (mode == 0 ? "W73_EXACT" : mode == 1 ? "W73_STRONGER" : "W74_T2");
    std::cout << "RES q=" << q << " pool=" << pname << " mode=" << mname
              << " init=" << init_sz << " ng=" << ng
              << " rounds=" << rd
              << " grp_c1=" << total_c1 << " grp_c2=" << total_c2 << " grp_c3=" << total_c3
              << " surv=" << active.size()
              << " d0=" << ct[0] << " d1=" << ct[1] << " d2=" << ct[2];
    for (int d = 0; d < 3; ++d) {
        auto l = lo[d] / 1000000000ULL, h = hi[d] / 1000000000ULL;
        if (l != h) throw std::runtime_error("indeterminate floor");
        std::cout << " ch" << d << "=" << (U)l;
    }
    std::cout << "\n" << std::flush;
}

int main() {
    std::vector<int> spf(P + 1), primes;
    primes.reserve(P / 10 + 100);
    for (int i = 2; i <= P; ++i) {
        if (!spf[i]) { spf[i] = i; primes.push_back(i); }
        for (int p : primes) {
            if (p > spf[i] || 1LL * p * i > P) break;
            spf[p * i] = p;
        }
    }
    std::vector<Record> records;
    records.reserve(primes.size());
    for (int p : primes) {
        if (p > 3) {
            int e = p - 1;
            each_factor(e, spf, [&](int r, int) {
                while (e % r == 0 && power(2, e / r, p) == 1 && power(3, e / r, p) == 1) e /= r;
            });
            records.push_back({p, e});
        }
    }
    std::cout << "CENSUS " << records.size() << "\n" << std::flush;
    for (int q : {5, 7, 11, 13, 17, 19}) {
        for (int pool : {0, 1, 2}) {
            for (int mode : {0, 1, 2}) {
                run_peel(records, spf, q, pool, mode);
            }
        }
        for (int mode : {1, 2}) {
            run_peel(records, spf, q, 3, mode);
        }
    }
    return 0;
}
