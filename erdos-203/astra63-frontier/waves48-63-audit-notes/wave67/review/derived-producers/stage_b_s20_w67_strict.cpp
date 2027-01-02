#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;
#include <charconv>

template<class T> static bool parse_decimal(const string& s, T& value) {
    if (s.empty()) return false;
    auto r = from_chars(s.data(), s.data() + s.size(), value, 10);
    return r.ec == errc() && r.ptr == s.data() + s.size();
}


static constexpr int LMAX = 11333333;
#ifndef PMAX_VAL
#define PMAX_VAL 22000000
#endif
static constexpr int PMAX = PMAX_VAL;

static inline long long elapsed_ms(chrono::steady_clock::time_point a, chrono::steady_clock::time_point b) {
    return chrono::duration_cast<chrono::milliseconds>(b - a).count();
}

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
    unsigned long s = (e % 2 == 0) ? (unsigned long)e : 2UL * (unsigned long)e;
    unsigned long j0 = (unsigned long)(cut - 1) / s + 1;
    unsigned long p = 1UL + s * j0;
    int k = 0;
    while (n >= p) { n /= p; k++; p += s; }
    return k;
}

static inline mpz_class pow2_mpz(unsigned long n) {
    mpz_class a = 0; mpz_setbit(a.get_mpz_t(), n); return a;
}

static mpz_class pow3_mod_mersenne(unsigned long e, unsigned long m, const mpz_class& mod) {
    mpz_class res = 1, base = 3, hi, lo;
    auto reduce = [&](mpz_class& x) {
        while (x >= mod) {
            mpz_tdiv_q_2exp(hi.get_mpz_t(), x.get_mpz_t(), m);
            mpz_tdiv_r_2exp(lo.get_mpz_t(), x.get_mpz_t(), m);
            x = hi + lo;
            if (x == mod) { x = 0; break; }
        }
    };
    while (e) {
        if (e & 1) { res *= base; reduce(res); }
        e >>= 1;
        if (e) { base *= base; reduce(base); }
    }
    return res;
}

static mpz_class pow3_mod_fermat(unsigned long e, unsigned long m, const mpz_class& mod) {
    mpz_class res = 1, base = 3, hi, lo;
    auto reduce = [&](mpz_class& x) {
        while (x >= mod) {
            mpz_tdiv_q_2exp(hi.get_mpz_t(), x.get_mpz_t(), m);
            mpz_tdiv_r_2exp(lo.get_mpz_t(), x.get_mpz_t(), m);
            x = lo - hi;
            while (x < 0) x += mod;
        }
    };
    while (e) {
        if (e & 1) { res *= base; reduce(res); }
        e >>= 1;
        if (e) { base *= base; reduce(base); }
    }
    return res;
}

static mpz_class fast_split_gcd_2_3(unsigned long e) {
    unsigned long m = e;
    while ((m & 1) == 0) m >>= 1;
    mpz_class result = 1, rem, g;
    {
        mpz_class a = pow2_mpz(m) - 1;
        if (a > 1) {
            rem = pow3_mod_mersenne(e, m, a) - 1;
            if (rem < 0) rem += a;
            mpz_gcd(g.get_mpz_t(), a.get_mpz_t(), rem.get_mpz_t());
            if (g > 1) result *= g;
        }
    }
    while (m < e) {
        mpz_class a = pow2_mpz(m) + 1;
        rem = pow3_mod_fermat(e, m, a) - 1;
        if (rem < 0) rem += a;
        mpz_gcd(g.get_mpz_t(), a.get_mpz_t(), rem.get_mpz_t());
        if (g > 1) result *= g;
        m <<= 1;
    }
    return result;
}

int main(int argc, char** argv) {
    if (PMAX < LMAX) { cerr << "FATAL: PMAX must cover SPF domain\n"; return 2; }
    if (argc < 3) {
        cerr << "Usage: " << argv[0] << " <in_list.txt> <out_tsv> [start_idx=0] [count=ALL] [cnt_e_path]\n";
        return 1;
    }
    string in_file = argv[1];
    string out_tsv = argv[2];
    int start_idx = 0, count_arg = -1;
    if (argc > 6 || (argc > 3 && !parse_decimal(string(argv[3]), start_idx)) ||
        (argc > 4 && !parse_decimal(string(argv[4]), count_arg)) || count_arg < -1) {
        cerr << "FATAL: invalid start/count arguments\n";
        return 2;
    }
    string ref_path = (argc > 5) ? argv[5] : "w64_s5/s20_cnt_e.txt";

    if (count_arg == 0) {
        cerr << "FATAL: count=0 is not allowed\n";
        return 2;
    }
    if (start_idx < 0) {
        cerr << "FATAL: start_idx < 0\n";
        return 2;
    }

    auto t0 = chrono::steady_clock::now();
    vector<int> all_L;
    {
        ifstream fi(in_file);
        if (!fi) {
            cerr << "FATAL: could not open input file " << in_file << "\n";
            return 2;
        }
        string tok;
        unordered_set<int> seen;
        while (fi >> tok) {
            int L;
            if (!parse_decimal(tok, L)) { cerr << "FATAL: invalid L token\n"; return 2; }
            if (L <= 0 || L > LMAX) {
                cerr << "FATAL: L out of bounds in " << in_file << ": " << L << "\n";
                return 2;
            }
            if (!seen.insert(L).second) { cerr << "FATAL: duplicate L\n"; return 2; }
            all_L.push_back(L);
        }
        if (!fi.eof() || fi.bad()) {
            cerr << "FATAL: malformed integer token in input file " << in_file << "\n";
            return 2;
        }
    }
    if (all_L.empty()) {
        cerr << "FATAL: input file has 0 valid rows: " << in_file << "\n";
        return 2;
    }
    if (start_idx >= (int)all_L.size()) {
        cerr << "FATAL: start_idx=" << start_idx << " out of range [0, " << all_L.size() << ")\n";
        return 2;
    }
    vector<int> ref_cnt(LMAX+1, 0);
    {
        ifstream ref(ref_path);
        if (!ref) { cerr << "FATAL: missing cnt_e file\n"; return 2; }
        string row;
        size_t valid=0;
        while (getline(ref, row)) {
            istringstream line(row);
            string d_token, v_token, extra;
            int d, v;
            if (!(line >> d_token >> v_token) || line >> extra ||
                !parse_decimal(d_token,d) || !parse_decimal(v_token,v) ||
                d < 1 || d > LMAX || v <= 0 || ref_cnt[d] != 0) {
                cerr << "FATAL: malformed or duplicate cnt_e row\n";
                return 2;
            }
            ref_cnt[d]=v;
            ++valid;
        }
        if (ref.bad() || valid==0) { cerr << "FATAL: empty/incomplete cnt_e file\n"; return 2; }
    }
    if (count_arg > (int)all_L.size() - start_idx) {
        cerr << "FATAL: requested count exceeds available rows\n";
        return 2;
    }
    int end_idx = count_arg < 0 ? (int)all_L.size() : start_idx + count_arg;
    if (end_idx <= start_idx) {
        cerr << "FATAL: empty target slice\n";
        return 2;
    }
    vector<int> targets(all_L.begin() + start_idx, all_L.begin() + end_idx);
    int N = (int)targets.size();

    vector<int> spf(PMAX + 1, 0);
    for (int i = 2; i <= PMAX; ++i) {
        if (!spf[i]) {
            spf[i] = i;
            if ((long long)i * i <= PMAX)
                for (int j = i * i; j <= PMAX; j += i) if (!spf[j]) spf[j] = i;
        }
    }

    vector<int> cnt_e(LMAX + 1, 0);
    vector<int> e_head(LMAX + 1, -1);
    vector<int> e_p, e_next;
    e_p.reserve(1500000); e_next.reserve(1500000);

    for (int p = 5; p <= PMAX; ++p) {
        if (spf[p] != p) continue;
        int x = p - 1;
        vector<pair<uint64_t,int>> fac;
        while (x > 1) {
            int q = spf[x], c = 0;
            while (x % q == 0) { x /= q; ++c; }
            fac.push_back({(uint64_t)q, c});
        }
        uint64_t o2 = mult_order(2, p, fac);
        uint64_t o3 = mult_order(3, p, fac);
        uint64_t e = (o2 / std::gcd(o2, o3)) * o3;
        if (e <= (uint64_t)LMAX) {
            cnt_e[e]++;
            int idx = (int)e_p.size();
            e_p.push_back(p); e_next.push_back(e_head[e]); e_head[e] = idx;
        }
    }

    // The reference census must match exactly; validate every row.
    int cnt_mismatch = 0;
    for (int d = 0; d <= LMAX; ++d) {
        if (ref_cnt[d] != cnt_e[d]) {
            ++cnt_mismatch;
            if (cnt_mismatch <= 5)
                cerr << "[CNT_MISMATCH] e=" << d << " ref=" << ref_cnt[d] << " got=" << cnt_e[d] << "\n";
        }
    }
    cout << "CNT_E cross-check vs " << ref_path << ": mismatches=" << cnt_mismatch << "\n" << flush;
    if (cnt_mismatch > 0) return 2;

    auto t_prep = chrono::steady_clock::now();
    cout << "STAGE_B_S20 prep done in " << elapsed_ms(t0, t_prep)
         << " ms | PMAX=" << PMAX << " range=[" << start_idx << ", " << end_idx << ") N=" << N << "\n" << flush;

    struct Row {
        int L, bits, nz, tcap, closed;
        long long dt_ms;
        string qS_str, qR_str, qTot_str, G_hex;
    };
    vector<Row> rows(N);
    atomic<int> aidx(0), n_done(0), n_closed(0), n_open(0);
    auto t_run0 = chrono::steady_clock::now();

    auto worker = [&]() {
        mpz_class two(2), three(3), t2, t3, g1, g2, pe, mp_p;
        mpq_class one(1);
        vector<int> ds; ds.reserve(2048);
        while (true) {
            int i = aidx.fetch_add(1);
            if (i >= N) break;
            int L = targets[i];
            auto ts = chrono::steady_clock::now();

            mpz_class G = fast_split_gcd_2_3((unsigned long)L);
            ds.clear(); ds.push_back(1);
            int x = L;
            while (x > 1) {
                int p = spf[x], c = 0;
                while (x % p == 0) { x /= p; ++c; }
                int sz = (int)ds.size(), mul = 1;
                for (int k = 0; k < c; ++k) {
                    mul *= p;
                    for (int j = 0; j < sz; ++j) ds.push_back(ds[j] * mul);
                }
            }
            sort(ds.begin(), ds.end());

            unordered_map<int, mpz_class> gs;
            gs.reserve(ds.size() * 2);
            if (G > 1) {
                for (int e : ds) {
                    mpz_powm_ui(t2.get_mpz_t(), two.get_mpz_t(), (unsigned long)e, G.get_mpz_t()); t2 -= 1;
                    mpz_powm_ui(t3.get_mpz_t(), three.get_mpz_t(), (unsigned long)e, G.get_mpz_t()); t3 -= 1;
                    mpz_gcd(g1.get_mpz_t(), G.get_mpz_t(), t2.get_mpz_t());
                    mpz_gcd(g2.get_mpz_t(), g1.get_mpz_t(), t3.get_mpz_t());
                    gs[e] = g2;
                }
            }

            mpq_class qS(0), qR(0);
            int nz = 0, tcap = 0;
            for (int e : ds) {
                if (cnt_e[e]) qS += mpq_class(cnt_e[e], e);
                if (G <= 1) continue;
                pe = gs[e];
                if (pe <= 1) continue;
                int y = e;
                while (y > 1) {
                    int q = spf[y];
                    strip_mpz(pe, gs[e / q]);
                    if (pe <= 1) break;
                    while (y % q == 0) y /= q;
                }
                if (pe > 1) {
                    for (int p_idx = e_head[e]; p_idx != -1; p_idx = e_next[p_idx]) {
                        mp_p = (unsigned long)e_p[p_idx];
                        strip_mpz(pe, mp_p);
                        if (pe <= 1) break;
                    }
                }
                if (pe > 1) {
                    int c = cap_mpz(pe, e, PMAX);
                    if (c > 0) { nz++; tcap += c; qR += mpq_class(c, e); }
                }
            }
            qS.canonicalize(); qR.canonicalize();
            mpq_class qTot = qS + qR; qTot.canonicalize();
            int cl = (qTot < one) ? 1 : 0;
            long long dt_ms = elapsed_ms(ts, chrono::steady_clock::now());

            rows[i] = {L, (int)mpz_sizeinbase(G.get_mpz_t(), 2), nz, tcap, cl, dt_ms,
                       qS.get_str(), qR.get_str(), qTot.get_str(), G.get_str(16)};
            if (cl) n_closed.fetch_add(1);
            else n_open.fetch_add(1);

            int d = n_done.fetch_add(1) + 1;
            if (d % 50 == 0 || d == N) {
                cout << "  [" << d << "/" << N << "] closed=" << n_closed.load()
                     << " open=" << n_open.load()
                     << " el_ms=" << elapsed_ms(t_run0, chrono::steady_clock::now()) << "\n" << flush;
            }
        }
    };

    thread th1(worker), th2(worker);
    th1.join(); th2.join();

    ofstream fo(out_tsv);
    if (!fo) { cerr << "FATAL: could not open output " << out_tsv << "\n"; return 2; }
    fo << "L\tbits\tnz\ttcap\tqS\tqR\tqTot\tclosed\tdt_ms\tG_hex\n";
    for (const auto& r : rows) {
        fo << r.L << "\t" << r.bits << "\t" << r.nz << "\t" << r.tcap << "\t"
           << r.qS_str << "\t" << r.qR_str << "\t" << r.qTot_str << "\t"
           << r.closed << "\t" << r.dt_ms << "\t" << r.G_hex << "\n";
    }
    fo.close();
    if (!fo) { cerr << "FATAL: output write failed\n"; return 2; }

    cout << "STAGE_B_S20 COMPLETE: [" << start_idx << ", " << end_idx << ") "
         << "closed=" << n_closed.load() << " open=" << n_open.load()
         << " total_ms=" << elapsed_ms(t_run0, chrono::steady_clock::now()) << "\n" << flush;
    return 0;
}
