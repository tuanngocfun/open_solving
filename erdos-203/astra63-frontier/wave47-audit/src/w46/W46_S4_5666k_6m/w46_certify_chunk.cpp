#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;

static constexpr int LMAX = 6000000;
static constexpr int PMAX = 12000000;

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

int main(int argc, char** argv) {
    if (argc < 5) {
        cerr << "Usage: " << argv[0] << " <infile> <start> <end> <out_prefix>\n";
        return 1;
    }
    string INFILE = argv[1];
    int START = atoi(argv[2]);
    int END = atoi(argv[3]);
    string PREFIX = argv[4];

    vector<int> spf(PMAX + 1, 0);
    for (int i = 2; i <= PMAX; ++i) {
        if (!spf[i]) {
            spf[i] = i;
            if ((long long)i * i <= PMAX)
                for (int j = i * i; j <= PMAX; j += i) if (!spf[j]) spf[j] = i;
        }
    }
    vector<int> cnt_e(LMAX + 1, 0);
    vector<vector<int>> primes_of_e(LMAX + 1);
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
        if (e <= LMAX) { cnt_e[e]++; primes_of_e[e].push_back(p); }
    }

    ifstream fin(INFILE);
    vector<int> all_L; int x;
    while (fin >> x) all_L.push_back(x);
    END = min(END, (int)all_L.size());
    int N = max(0, END - START);

    auto t0 = chrono::steady_clock::now();
    struct Rec { int L; mpq_class qS; mpq_class qR; mpq_class qTot; double S; double R; int bits; int nz; int cap; };
    vector<Rec> recs(N);
    vector<pair<int,string>> special;
    mpz_class a, b, G, t2, t3, g1, g2, pe, mp_p, two(2), three(3);

    for (int i = 0; i < N; ++i) {
        int L = all_L[START + i];
        a = 1; a <<= L; a -= 1;
        mpz_ui_pow_ui(b.get_mpz_t(), 3, (unsigned long)L); b -= 1;
        mpz_gcd(G.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());

        vector<int> ds;
        for (int d = 1; d * d <= L; ++d) {
            if (L % d == 0) {
                ds.push_back(d);
                if (d != L / d) ds.push_back(L / d);
            }
        }
        sort(ds.begin(), ds.end());

        unordered_map<int, mpz_class> gs;
        gs.reserve(ds.size() * 2);
        for (int e : ds) {
            mpz_powm_ui(t2.get_mpz_t(), two.get_mpz_t(), (unsigned long)e, G.get_mpz_t()); t2 -= 1;
            mpz_powm_ui(t3.get_mpz_t(), three.get_mpz_t(), (unsigned long)e, G.get_mpz_t()); t3 -= 1;
            mpz_gcd(g1.get_mpz_t(), G.get_mpz_t(), t2.get_mpz_t());
            mpz_gcd(g2.get_mpz_t(), g1.get_mpz_t(), t3.get_mpz_t());
            gs[e] = g2;
        }

        mpq_class qS = 0, qR = 0;
        int nz = 0, tcap = 0;
        for (int e : ds) {
            if (cnt_e[e]) qS += mpq_class(cnt_e[e], e);
            pe = gs[e];
            if (pe <= 1) continue;
            int y = e;
            while (y > 1) {
                int q = spf[y];
                strip_mpz(pe, gs[e / q]);
                while (y % q == 0) y /= q;
            }
            for (int p : primes_of_e[e]) { mp_p = p; strip_mpz(pe, mp_p); }
            if (pe > 1) {
                int c = cap_mpz(pe, e, PMAX);
                if (c > 0) { nz++; tcap += c; qR += mpq_class(c, e); }
            }
        }
        qS.canonicalize(); qR.canonicalize();
        mpq_class qTot = qS + qR; qTot.canonicalize();
        double S_known = qS.get_d(), R_ff = qR.get_d();
        recs[i] = {L, qS, qR, qTot, S_known, R_ff, (int)mpz_sizeinbase(G.get_mpz_t(), 2), nz, tcap};
        if (qTot >= mpq_class(949, 1000) || qR >= mpq_class(5, 1000)) special.push_back({L, G.get_str(16)});
    }
    auto t1 = chrono::steady_clock::now();

    int closed = 0, border = 0, failed = 0, has_r = 0;
    int bi_sum = 0, bi_r = 0, bi_s = 0;
    mpq_class q_9999(9999, 10000), q_one(1, 1);
    for (int i = 0; i < N; ++i) {
        if (recs[i].qTot < q_9999) closed++;
        else if (recs[i].qTot < q_one) border++;
        else failed++;
        if (recs[i].qR > 0) has_r++;
        if (recs[i].qTot > recs[bi_sum].qTot) bi_sum = i;
        if (recs[i].qR > recs[bi_r].qR) bi_r = i;
        if (recs[i].qS > recs[bi_s].qS) bi_s = i;
    }

    ofstream fo(PREFIX + "_summary.txt");
    fo << "chunk [" << START << ", " << END << ") n=" << N
       << " time=" << fixed << setprecision(1) << chrono::duration<double>(t1 - t0).count() << "s\n";
    fo << "closed(<0.9999)=" << closed << " border=" << border << " failed(>=1)=" << failed << " has_r=" << has_r << "\n";
    if (N > 0) {
        fo << "max_sum: L=" << recs[bi_sum].L << " S=" << fixed << setprecision(10) << recs[bi_sum].S
           << " R=" << recs[bi_sum].R << " sum=" << (recs[bi_sum].S + recs[bi_sum].R)
           << " exact_q=" << recs[bi_sum].qTot.get_str()
           << " bits=" << recs[bi_sum].bits << " nz=" << recs[bi_sum].nz << " cap=" << recs[bi_sum].cap << "\n";
        fo << "max_R:   L=" << recs[bi_r].L << " S=" << fixed << setprecision(10) << recs[bi_r].S
           << " R=" << recs[bi_r].R << " sum=" << (recs[bi_r].S + recs[bi_r].R)
           << " exact_qR=" << recs[bi_r].qR.get_str()
           << " exact_q=" << recs[bi_r].qTot.get_str()
           << " bits=" << recs[bi_r].bits << " nz=" << recs[bi_r].nz << " cap=" << recs[bi_r].cap << "\n";
        fo << "max_S:   L=" << recs[bi_s].L << " S=" << fixed << setprecision(10) << recs[bi_s].S
           << " R=" << recs[bi_s].R << " sum=" << (recs[bi_s].S + recs[bi_s].R)
           << " exact_qS=" << recs[bi_s].qS.get_str()
           << " bits=" << recs[bi_s].bits << " nz=" << recs[bi_s].nz << " cap=" << recs[bi_s].cap << "\n";
    }
    fo.close();

    ofstream fs(PREFIX + "_special.txt");
    for (auto& [L, hx] : special) fs << L << " " << hx << "\n";
    fs.close();

    cout << "chunk [" << START << ", " << END << ") n=" << N
         << " closed=" << closed << " border=" << border
         << " failed=" << failed << " has_r=" << has_r
         << " special=" << special.size()
         << " max_sum=" << fixed << setprecision(8) << (N ? recs[bi_sum].S + recs[bi_sum].R : 0.0)
         << " (L=" << (N ? recs[bi_sum].L : 0) << ") max_R=" << (N ? recs[bi_r].R : 0.0)
         << " (L=" << (N ? recs[bi_r].L : 0) << ") time=" << setprecision(1)
         << chrono::duration<double>(t1 - t0).count() << "s\n";
    return 0;
}
