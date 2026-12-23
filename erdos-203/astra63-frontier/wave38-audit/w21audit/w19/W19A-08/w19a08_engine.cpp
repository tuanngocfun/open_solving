#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using u64 = uint64_t;
using u128 = unsigned __int128;

static void need(bool ok, const std::string& msg) {
    if (!ok) {
        throw std::runtime_error(msg);
    }
}

static inline u128 ceil_div_u128(u128 a, u128 b) {
    need(b > 0, "ceil_div_u128 denominator must be positive");
    return (a == 0) ? u128(0) : ((a - 1) / b + 1);
}

static u128 parse_u128(const std::string& s) {
    u128 v = 0;
    for (char c : s) {
        need(c >= '0' && c <= '9', "invalid digit in u128: " + s);
        v = v * 10 + u128(c - '0');
    }
    return v;
}

static std::string to_string_u128(u128 v) {
    if (v == 0) return "0";
    std::string s;
    while (v > 0) {
        s.push_back(char('0' + int(v % 10)));
        v /= 10;
    }
    std::reverse(s.begin(), s.end());
    return s;
}

// Fixed 320-bit unsigned integer (5 x 64-bit limbs, little-endian) for exact 5-prime CRT.
struct u320 {
    std::array<u64, 5> w{};

    void add_u64(u64 x) {
        u128 carry = x;
        for (int i = 0; i < 5 && carry; ++i) {
            u128 cur = u128(w[i]) + carry;
            w[i] = u64(cur);
            carry = cur >> 64;
        }
        need(carry == 0, "u320 overflow in add_u64");
    }

    void mul_u64(u64 m) {
        u128 carry = 0;
        for (int i = 0; i < 5; ++i) {
            u128 cur = u128(w[i]) * m + carry;
            w[i] = u64(cur);
            carry = cur >> 64;
        }
        need(carry == 0, "u320 overflow in mul_u64");
    }

    void add_scaled(const u320& other, u64 m) {
        u128 carry = 0;
        for (int i = 0; i < 5; ++i) {
            u128 cur = u128(w[i]) + u128(other.w[i]) * m + carry;
            w[i] = u64(cur);
            carry = cur >> 64;
        }
        need(carry == 0, "u320 overflow in add_scaled");
    }

    u128 to_u128_exact() const {
        need(w[2] == 0 && w[3] == 0 && w[4] == 0, "u320 exceeds u128");
        return (u128(w[1]) << 64) | u128(w[0]);
    }

    bool greater_than(const u320& o) const {
        for (int i = 4; i >= 0; --i) {
            if (w[i] != o.w[i]) return w[i] > o.w[i];
        }
        return false;
    }

    std::string to_string() const {
        u320 tmp = *this;
        auto is_zero = [&]() {
            return (tmp.w[0] | tmp.w[1] | tmp.w[2] | tmp.w[3] | tmp.w[4]) == 0;
        };
        if (is_zero()) return "0";
        static constexpr u64 BASE = 1000000000ULL; // 10^9
        std::vector<u64> chunks;
        while (!is_zero()) {
            u128 rem = 0;
            for (int i = 4; i >= 0; --i) {
                u128 cur = (rem << 64) | u128(tmp.w[i]);
                tmp.w[i] = u64(cur / BASE);
                rem = cur % BASE;
            }
            chunks.push_back(u64(rem));
        }
        std::string s = std::to_string(chunks.back());
        for (int i = int(chunks.size()) - 2; i >= 0; --i) {
            std::string part = std::to_string(chunks[i]);
            s += std::string(9 - part.size(), '0') + part;
        }
        return s;
    }

    // Divide by a u128 value (scale_sq = 10^48) with exact ceiling, returning u128.
    u128 ceil_div_scale_sq(u128 d) const {
        // Compute (this + d - 1) / d using binary long division or limb division.
        // We can simply do bit-by-bit division over 320 bits — or fast 64-bit chunks?
        // Actually divide by 10^24 TWICE using u128 chunking!
        // Since d = 10^48 = 10^24 * 10^24, and 10^24 < 2^80,
        // wait: (rem << 64) + limb fits in u128 if rem < 2^64.
        // Instead divide by 10^12 FOUR times! 10^12 < 2^40, so rem * 2^64 + limb < 2^104 < 2^128!
        static constexpr u64 CHUNK = 1000000000000ULL; // 10^12
        u320 q = *this;
        u64 any_rem = 0;
        for (int step = 0; step < 4; ++step) {
            u128 rem = 0;
            for (int i = 4; i >= 0; --i) {
                u128 cur = (rem << 64) | u128(q.w[i]);
                q.w[i] = u64(cur / CHUNK);
                rem = cur % CHUNK;
            }
            if (rem != 0) any_rem = 1;
        }
        if (any_rem) q.add_u64(1);
        return q.to_u128_exact();
    }
};

// Exact overflow-free ceil(a * b / 10^24) for arbitrary u128 a, b with a*b < 2^320.
static u128 mul_ceil_div_scale(u128 a, u128 b) {
    if (a == 0 || b == 0) return 0;
    u64 a0 = u64(a), a1 = u64(a >> 64);
    u64 b0 = u64(b), b1 = u64(b >> 64);
    u320 p{};
    // 2x2 limb multiplication into 4 limbs
    u128 c00 = u128(a0) * b0;
    p.w[0] = u64(c00);
    u128 carry = c00 >> 64;

    u128 c01 = u128(a0) * b1;
    u128 c10 = u128(a1) * b0;
    u128 mid = carry + u64(c01) + u64(c10);
    p.w[1] = u64(mid);
    carry = (mid >> 64) + (c01 >> 64) + (c10 >> 64);

    u128 c11 = u128(a1) * b1;
    u128 hi = carry + c11;
    p.w[2] = u64(hi);
    p.w[3] = u64(hi >> 64);

    // Divide by 10^24 = 10^12 * 10^12 with exact ceiling
    static constexpr u64 CHUNK = 1000000000000ULL; // 10^12
    u64 any_rem = 0;
    for (int step = 0; step < 2; ++step) {
        u128 rem = 0;
        for (int i = 3; i >= 0; --i) {
            u128 cur = (rem << 64) | u128(p.w[i]);
            p.w[i] = u64(cur / CHUNK);
            rem = cur % CHUNK;
        }
        if (rem != 0) any_rem = 1;
    }
    if (any_rem) p.add_u64(1);
    return p.to_u128_exact();
}

static u64 mod_mul(u64 a, u64 b, u64 mod) {
    return u64((u128(a) * u128(b)) % mod);
}

static u64 mod_pow(u64 a, u64 e, u64 mod) {
    u64 r = 1 % mod;
    u64 x = a % mod;
    while (e > 0) {
        if (e & 1) r = mod_mul(r, x, mod);
        x = mod_mul(x, x, mod);
        e >>= 1;
    }
    return r;
}

static u64 mod_inv(u64 a, u64 mod) {
    return mod_pow(a, mod - 2, mod);
}

struct NTTPrime {
    u64 p;
    u64 wL;
    u64 L;
    u64 inv_N;
    // Small DFT matrices for each distinct dimension d <= 24
    std::array<std::vector<u64>, 25> fwd;
    std::array<std::vector<u64>, 25> inv;

    void init(const std::vector<int>& dims_nd) {
        int N = 1;
        for (int d : dims_nd) N *= d;
        inv_N = mod_inv(u64(N), p);
        for (int d : dims_nd) {
            if (!fwd[d].empty()) continue;
            need(L % d == 0 && d < 25, "bad DFT dimension");
            u64 rd = mod_pow(wL, L / u64(d), p);
            need(mod_pow(rd, u64(d), p) == 1, "bad root of unity");
            fwd[d].assign(d * d, 0);
            inv[d].assign(d * d, 0);
            for (int i = 0; i < d; ++i) {
                for (int j = 0; j < d; ++j) {
                    int e_fwd = (i * j) % d;
                    int e_inv = (d - e_fwd) % d;
                    fwd[d][i * d + j] = mod_pow(rd, u64(e_fwd), p);
                    inv[d][i * d + j] = mod_pow(rd, u64(e_inv), p);
                }
            }
            // Verify orthogonality: fwd * inv == d * I (mod p)
            for (int i = 0; i < d; ++i) {
                for (int j = 0; j < d; ++j) {
                    u128 s = 0;
                    for (int k = 0; k < d; ++k) {
                        s += u128(fwd[d][i * d + k]) * inv[d][k * d + j];
                    }
                    u64 got = u64(s % p);
                    u64 exp = (i == j) ? u64(d) : 0;
                    need(got == exp, "DFT orthogonality check failed");
                }
            }
        }
    }

    void transform(std::vector<u64>& arr, const std::vector<int>& dims_nd, bool inverse) const {
        const int N = int(arr.size());
        std::vector<u64> nxt(N);
        std::array<u64, 25> vals{};
        int stride = 1;
        for (int ax = int(dims_nd.size()) - 1; ax >= 0; --ax) {
            const int d = dims_nd[ax];
            const auto& mat = inverse ? inv[d] : fwd[d];
            const int block = stride * d;
            for (int base = 0; base < N; base += block) {
                for (int off = 0; off < stride; ++off) {
                    const int idx0 = base + off;
                    for (int j = 0; j < d; ++j) {
                        vals[j] = arr[idx0 + j * stride];
                    }
                    for (int i = 0; i < d; ++i) {
                        u128 acc = 0;
                        const int row = i * d;
                        for (int j = 0; j < d; ++j) {
                            acc += u128(mat[row + j]) * vals[j];
                        }
                        nxt[idx0 + i * stride] = u64(acc % p);
                    }
                }
            }
            arr.swap(nxt);
            stride = block;
        }
    }
};

struct GarnerCRT {
    std::vector<u64> mods;
    std::vector<std::vector<u64>> inv_ij; // inv(mods[i], mods[j]) for i < j
    std::vector<u320> basis;              // basis[k] = prod_{i < k} mods[i]

    void init(const std::vector<u64>& m) {
        mods = m;
        int K = int(m.size());
        inv_ij.assign(K, std::vector<u64>(K, 0));
        for (int i = 0; i < K; ++i) {
            for (int j = i + 1; j < K; ++j) {
                inv_ij[i][j] = mod_inv(mods[i] % mods[j], mods[j]);
            }
        }
        basis.resize(K);
        u320 cur;
        cur.w[0] = 1;
        for (int k = 0; k < K; ++k) {
            basis[k] = cur;
            if (k + 1 < K) cur.mul_u64(mods[k]);
        }
    }

    u320 reconstruct(const u64* r) const {
        const int K = int(mods.size());
        u64 x[8]{};
        for (int i = 0; i < K; ++i) {
            u64 v = r[i];
            for (int j = 0; j < i; ++j) {
                u64 diff = (v >= (x[j] % mods[i])) ? (v - (x[j] % mods[i])) : (v + mods[i] - (x[j] % mods[i]));
                v = mod_mul(diff, inv_ij[j][i], mods[i]);
            }
            x[i] = v;
        }
        u320 out;
        for (int i = 0; i < K; ++i) {
            out.add_scaled(basis[i], x[i]);
        }
        return out;
    }
};

static std::vector<std::vector<int>> make_coset_cycles(int G, int r_idx, const std::vector<int>& mul_tab) {
    std::vector<uint8_t> seen(G, 0);
    std::vector<std::vector<int>> cycles;
    for (int s = 0; s < G; ++s) {
        if (seen[s]) continue;
        std::vector<int> cyc;
        int cur = s;
        while (!seen[cur]) {
            seen[cur] = 1;
            cyc.push_back(cur);
            cur = mul_tab[cur * G + r_idx];
        }
        cycles.push_back(std::move(cyc));
    }
    return cycles;
}

// Certified exact periodic tail recurrence on a cycle of length d using ONLY u128!
// Returns y[0..d-1] with y[j] >= sum_{k>=1} r^{-k} a[j-k] strictly for all j mod d.
static void periodic_tail_cycle(const u128* a, int d, u64 r, u128* y) {
    if (d == 1) {
        y[0] = ceil_div_u128(a[0], u128(r - 1));
        return;
    }
    u128 max_a = 0;
    for (int j = 0; j < d; ++j) {
        if (a[j] > max_a) max_a = a[j];
    }
    if (max_a == 0) {
        for (int j = 0; j < d; ++j) y[j] = 0;
        return;
    }
    // Start from rigorous upper bound y0 = ceil(max_a / (r - 1))
    u128 y0 = ceil_div_u128(max_a, u128(r - 1));
    const u128 r128 = u128(r);
    while (true) {
        u128 prev = y0;
        for (int j = 1; j <= d; ++j) {
            prev = ceil_div_u128(a[j - 1] + prev, r128);
        }
        if (prev >= y0) {
            // Fixed point reached: prev == y0 (since T(y0) <= y0 by monotonicity).
            break;
        }
        y0 = prev;
    }
    y[0] = y0;
    for (int j = 1; j < d; ++j) {
        y[j] = ceil_div_u128(a[j - 1] + y[j - 1], r128);
    }
}

static u128 propagate_coprime_prime(
    std::vector<u128>& A,
    std::vector<u128>& T_row,
    std::vector<u128>& T_col,
    std::vector<u128>& B,
    std::vector<u128>& T_diag,
    int G,
    u64 r,
    int r_idx,
    const std::vector<int>& mul_tab,
    u64 D_NUM,
    u64 D_DEN
) {
    const int GG = G * G;
    auto cycles = make_coset_cycles(G, r_idx, mul_tab);
    const int d = int(cycles[0].size());

    std::vector<u128> a_buf(d), y_buf(d);
    for (const auto& cyc : cycles) {
        if (d == 1) {
            int u = cyc[0];
            int base_u = u * G;
            u128 rm1 = u128(r - 1);
            for (int v = 0; v < G; ++v) {
                T_row[base_u + v] = ceil_div_u128(A[base_u + v], rm1);
                T_col[v * G + u] = ceil_div_u128(A[v * G + u], rm1);
            }
        } else {
            for (int v = 0; v < G; ++v) {
                for (int j = 0; j < d; ++j) a_buf[j] = A[cyc[j] * G + v];
                periodic_tail_cycle(a_buf.data(), d, r, y_buf.data());
                for (int j = 0; j < d; ++j) T_row[cyc[j] * G + v] = y_buf[j];
            }
            for (int u = 0; u < G; ++u) {
                int base_u = u * G;
                for (int j = 0; j < d; ++j) a_buf[j] = A[base_u + cyc[j]];
                periodic_tail_cycle(a_buf.data(), d, r, y_buf.data());
                for (int j = 0; j < d; ++j) T_col[base_u + cyc[j]] = y_buf[j];
            }
        }
    }

    for (int idx = 0; idx < GG; ++idx) {
        B[idx] = A[idx] + T_row[idx] + T_col[idx];
    }

    if (d == 1) {
        u128 rm1 = u128(r - 1);
        for (int idx = 0; idx < GG; ++idx) {
            T_diag[idx] = ceil_div_u128(B[idx], rm1);
        }
    } else {
        std::vector<uint8_t> seen_d(GG, 0);
        std::vector<int> diag_idx(d);
        for (int start = 0; start < GG; ++start) {
            if (seen_d[start]) continue;
            int u = start / G;
            int v = start % G;
            for (int j = 0; j < d; ++j) {
                int idx = u * G + v;
                seen_d[idx] = 1;
                diag_idx[j] = idx;
                u = mul_tab[u * G + r_idx];
                v = mul_tab[v * G + r_idx];
            }
            for (int j = 0; j < d; ++j) a_buf[j] = B[diag_idx[j]];
            periodic_tail_cycle(a_buf.data(), d, r, y_buf.data());
            for (int j = 0; j < d; ++j) T_diag[diag_idx[j]] = y_buf[j];
        }
    }

    const u128 rm1_sq = u128(r - 1) * u128(r - 1);
    const u128 e_num = u128(D_DEN) * rm1_sq + u128(D_NUM) * u128(3 * r - 1);
    u128 tot = 0;
    for (int idx = 0; idx < GG; ++idx) {
        u128 raw = u128(D_DEN) * A[idx] + u128(D_NUM) * (T_row[idx] + T_col[idx] + T_diag[idx]);
        // Exact ceiling of raw * rm1_sq / e_num without overflow:
        // raw <= ~2 * 10^25, rm1_sq <= 10^6 -> raw * rm1_sq <= 2 * 10^31 < 2^105 < 2^128!
        u128 val = ceil_div_u128(raw * rm1_sq, e_num);
        A[idx] = val;
        tot += val;
    }
    return tot;
}

static int rev_index(int idx, const std::vector<int>& dims, const std::vector<int>& strides) {
    int ridx = 0;
    for (size_t k = 0; k < dims.size(); ++k) {
        int d = dims[k];
        int c = (idx / strides[k]) % d;
        ridx = ridx * d + ((d - c) % d);
    }
    return ridx;
}

int main(int argc, char** argv) {
    need(argc == 3, "Usage: w19a08_engine <in.txt> <out.txt>");
    auto t0 = std::chrono::steady_clock::now();

    std::ifstream in(argv[1]);
    need(bool(in), "Failed to open input file");

    int M, G, k_p, n_primes_ntt;
    std::string s_scale, s_D_num, s_D_den;
    in >> M >> G >> k_p >> n_primes_ntt >> s_scale >> s_D_num >> s_D_den;
    const u128 SCALE = parse_u128(s_scale);
    const u64 D_NUM = u64(parse_u128(s_D_num));
    const u64 D_DEN = u64(parse_u128(s_D_den));
    const int GG = G * G;

    std::vector<int> ps_M(k_p), dims(k_p), p_bar_idx(k_p);
    std::vector<std::string> s_q0(k_p), s_d_over_e(k_p);
    std::vector<u128> q0_p(k_p), d_over_e_p(k_p);
    for (int i = 0; i < k_p; ++i) in >> ps_M[i];
    for (int i = 0; i < k_p; ++i) in >> dims[i];
    for (int i = 0; i < k_p; ++i) in >> p_bar_idx[i];
    for (int i = 0; i < k_p; ++i) { in >> s_q0[i]; q0_p[i] = parse_u128(s_q0[i]); }
    for (int i = 0; i < k_p; ++i) { in >> s_d_over_e[i]; d_over_e_p[i] = parse_u128(s_d_over_e[i]); }

    std::vector<int> units(G);
    for (int i = 0; i < G; ++i) in >> units[i];
    std::vector<int> idx_of(M);
    for (int i = 0; i < M; ++i) in >> idx_of[i];

    // Precompute strides and group mul_tab (in exponent coordinates)
    std::vector<int> dims_nd = dims;
    dims_nd.insert(dims_nd.end(), dims.begin(), dims.end());
    std::vector<int> strides_k(k_p), strides_nd(2 * k_p);
    {
        int st = 1;
        for (int i = k_p - 1; i >= 0; --i) { strides_k[i] = st; st *= dims[i]; }
        st = 1;
        for (int i = 2 * k_p - 1; i >= 0; --i) { strides_nd[i] = st; st *= dims_nd[i]; }
    }
    std::vector<int> rev_idx_nd(GG);
    for (int idx = 0; idx < GG; ++idx) {
        rev_idx_nd[idx] = rev_index(idx, dims_nd, strides_nd);
    }

    std::vector<int> mul_tab(GG);
    for (int u = 0; u < G; ++u) {
        for (int v = 0; v < G; ++v) {
            int idx = 0;
            for (int k = 0; k < k_p; ++k) {
                int a = (u / strides_k[k]) % dims[k];
                int b = (v / strides_k[k]) % dims[k];
                idx = idx * dims[k] + ((a + b) % dims[k]);
            }
            mul_tab[u * G + v] = idx;
        }
    }

    // Read NTT primes
    std::vector<NTTPrime> ntt(n_primes_ntt);
    std::vector<u64> mods(n_primes_ntt);
    for (int k = 0; k < n_primes_ntt; ++k) {
        u64 p, wL, L;
        in >> p >> wL >> L;
        ntt[k].p = p;
        ntt[k].wL = wL;
        ntt[k].L = L;
        ntt[k].init(dims_nd);
        mods[k] = p;
    }
    GarnerCRT crt_all;
    crt_all.init(mods);
    // 3-prime CRT for final max-unit correlation (prod ~ 1.8e53 > 2e48)
    need(n_primes_ntt >= 3, "need at least 3 NTT primes");
    GarnerCRT crt3;
    crt3.init({mods[0], mods[1], mods[2]});

    // Read l2 and l3 bucketed entries
    int n_l2_bkt, n_l3_bkt;
    in >> n_l2_bkt;
    struct Bucket {
        int a, b;
        std::vector<u128> arr;
    };
    std::vector<Bucket> l2(n_l2_bkt);
    for (int bi = 0; bi < n_l2_bkt; ++bi) {
        int cnt;
        in >> l2[bi].a >> l2[bi].b >> cnt;
        l2[bi].arr.assign(GG, 0);
        for (int e = 0; e < cnt; ++e) {
            int ui, vi;
            std::string sv;
            in >> ui >> vi >> sv;
            l2[bi].arr[ui * G + vi] += parse_u128(sv);
        }
    }
    in >> n_l3_bkt;
    std::vector<Bucket> l3(n_l3_bkt);
    for (int bi = 0; bi < n_l3_bkt; ++bi) {
        int cnt;
        in >> l3[bi].a >> l3[bi].b >> cnt;
        l3[bi].arr.assign(GG, 0);
        for (int e = 0; e < cnt; ++e) {
            int ui, vi;
            std::string sv;
            in >> ui >> vi >> sv;
            l3[bi].arr[ui * G + vi] += parse_u128(sv);
        }
    }

    // Read 4 branches: bw_int, rho_int for allowed (l2, l3) pairs
    struct BranchSpec {
        int i, j;
        u128 bw_int;
        std::vector<std::tuple<int, int, u128>> pairs;
    };
    std::vector<BranchSpec> branches(4);
    for (int br = 0; br < 4; ++br) {
        std::string sbw;
        int np;
        in >> branches[br].i >> branches[br].j >> sbw >> np;
        branches[br].bw_int = parse_u128(sbw);
        branches[br].pairs.reserve(np);
        for (int t = 0; t < np; ++t) {
            int b2, b3;
            std::string sr;
            in >> b2 >> b3 >> sr;
            branches[br].pairs.emplace_back(b2, b3, parse_u128(sr));
        }
    }

    // Read q0_list and coprime primes list
    int n_q0, n_cp;
    in >> n_q0;
    std::vector<int> q0_list(n_q0);
    for (int i = 0; i < n_q0; ++i) in >> q0_list[i];
    in >> n_cp;
    std::vector<int> coprime_ps(n_cp);
    for (int i = 0; i < n_cp; ++i) in >> coprime_ps[i];

    // Precompute forward NTTs of l2 and l3 buckets for all NTT primes
    std::vector<std::vector<std::vector<u64>>> fl2(n_primes_ntt, std::vector<std::vector<u64>>(n_l2_bkt));
    std::vector<std::vector<std::vector<u64>>> fl3(n_primes_ntt, std::vector<std::vector<u64>>(n_l3_bkt));
    for (int pk = 0; pk < n_primes_ntt; ++pk) {
        u64 mod = ntt[pk].p;
        for (int bi = 0; bi < n_l2_bkt; ++bi) {
            fl2[pk][bi].resize(GG);
            for (int idx = 0; idx < GG; ++idx) fl2[pk][bi][idx] = u64(l2[bi].arr[idx] % mod);
            ntt[pk].transform(fl2[pk][bi], dims_nd, false);
        }
        for (int bi = 0; bi < n_l3_bkt; ++bi) {
            fl3[pk][bi].resize(GG);
            for (int idx = 0; idx < GG; ++idx) fl3[pk][bi][idx] = u64(l3[bi].arr[idx] % mod);
            ntt[pk].transform(fl3[pk][bi], dims_nd, false);
        }
    }

    // Precompute proj[m_idx][u]
    std::vector<std::vector<int>> proj(k_p, std::vector<int>(G));
    for (int m = 0; m < k_p; ++m) {
        for (int u = 0; u < G; ++u) {
            int idx = 0;
            for (int k = 0; k < k_p; ++k) {
                int c = (u / strides_k[k]) % dims[k];
                if (k == m) c = 0;
                idx = idx * dims[k] + c;
            }
            proj[m][u] = idx;
        }
    }

    // Build W_tables for all 4 branches (pre-transformed under the 3 NTT primes for fast correlation!)
    const int n_masks = 1 << k_p;
    std::vector<std::vector<std::vector<u64>>> W_ntt(4, std::vector<std::vector<u64>>(3, std::vector<u64>(GG)));
    std::vector<u128> W_max(4, 0);
    u128 max_w_all = 0;

    for (int br = 0; br < 4; ++br) {
        const auto& spec = branches[br];
        // 1. Compute base_G via 5-prime CRT NTT
        std::vector<std::vector<u64>> raw_b(n_primes_ntt, std::vector<u64>(GG, 0));
        for (int pk = 0; pk < n_primes_ntt; ++pk) {
            u64 mod = ntt[pk].p;
            auto& F_acc = raw_b[pk];
            for (const auto& [b2, b3, r_int] : spec.pairs) {
                u64 rm = u64(r_int % mod);
                const auto& f2 = fl2[pk][b2];
                const auto& f3 = fl3[pk][b3];
                for (int idx = 0; idx < GG; ++idx) {
                    u64 prod = mod_mul(f2[idx], f3[idx], mod);
                    u64 term = mod_mul(rm, prod, mod);
                    F_acc[idx] += term;
                    if (F_acc[idx] >= mod) F_acc[idx] -= mod;
                }
            }
            ntt[pk].transform(F_acc, dims_nd, true);
            u64 invN = ntt[pk].inv_N;
            for (int idx = 0; idx < GG; ++idx) {
                F_acc[idx] = mod_mul(F_acc[idx], invN, mod);
            }
        }

        std::vector<u128> base_G(GG);
        u64 rbuf[8]{};
        for (int idx = 0; idx < GG; ++idx) {
            for (int pk = 0; pk < n_primes_ntt; ++pk) rbuf[pk] = raw_b[pk][idx];
            u320 val = crt_all.reconstruct(rbuf);
            base_G[idx] = val.ceil_div_scale_sq(SCALE * SCALE);
        }

        // 2. Fold divisible primes p | M via exact mask tracking
        std::vector<std::vector<u128>> S_div(n_masks * n_masks);
        S_div[0] = std::move(base_G);

        for (int m = 0; m < k_p; ++m) {
            const int bit = 1 << m;
            const u64 p_val = u64(ps_M[m]);
            const int pb = p_bar_idx[m];
            const u128 q0 = q0_p[m];
            const u128 d_over_e = d_over_e_p[m];
            const auto& prj = proj[m];
            auto cycles = make_coset_cycles(G, pb, mul_tab);
            const int d_p = int(cycles[0].size());

            std::vector<std::vector<u128>> new_S(n_masks * n_masks);
            auto ensure = [&](int mu, int mv) -> std::vector<u128>& {
                auto& vec = new_S[mu * n_masks + mv];
                if (vec.empty()) vec.assign(GG, 0);
                return vec;
            };

            std::vector<u128> pr(GG), tr(GG), tc(GG), B_both(GG);
            std::vector<u128> a_buf(d_p), y_buf(d_p);
            std::vector<uint8_t> seen_d(GG);
            std::vector<int> diag_idx(d_p);

            for (int mu = 0; mu < n_masks; ++mu) {
                for (int mv = 0; mv < n_masks; ++mv) {
                    const auto& arr = S_div[mu * n_masks + mv];
                    if (arr.empty()) continue;

                    // (a=0, b=0)
                    {
                        auto& dst = ensure(mu, mv);
                        for (int idx = 0; idx < GG; ++idx) {
                            if (arr[idx]) dst[idx] += mul_ceil_div_scale(arr[idx], q0);
                        }
                    }

                    // Row pass (a>=1, b=0)
                    std::fill(pr.begin(), pr.end(), 0);
                    for (int u = 0; u < G; ++u) {
                        int pu_off = prj[u] * G;
                        int u_off = u * G;
                        for (int v = 0; v < G; ++v) pr[pu_off + v] += arr[u_off + v];
                    }
                    std::fill(tr.begin(), tr.end(), 0);
                    for (const auto& cyc : cycles) {
                        if (prj[cyc[0]] != cyc[0]) continue;
                        for (int v = 0; v < G; ++v) {
                            for (int jj = 0; jj < d_p; ++jj) a_buf[jj] = pr[cyc[jj] * G + v];
                            periodic_tail_cycle(a_buf.data(), d_p, p_val, y_buf.data());
                            for (int jj = 0; jj < d_p; ++jj) tr[cyc[jj] * G + v] = y_buf[jj];
                        }
                    }
                    {
                        auto& dst = ensure(mu | bit, mv);
                        for (int idx = 0; idx < GG; ++idx) {
                            if (tr[idx]) dst[idx] += mul_ceil_div_scale(tr[idx], d_over_e);
                        }
                    }

                    // Col pass (a=0, b>=1)
                    std::fill(pr.begin(), pr.end(), 0);
                    for (int u = 0; u < G; ++u) {
                        int u_off = u * G;
                        for (int v = 0; v < G; ++v) pr[u_off + prj[v]] += arr[u_off + v];
                    }
                    std::fill(tc.begin(), tc.end(), 0);
                    for (const auto& cyc : cycles) {
                        if (prj[cyc[0]] != cyc[0]) continue;
                        for (int u = 0; u < G; ++u) {
                            int u_off = u * G;
                            for (int jj = 0; jj < d_p; ++jj) a_buf[jj] = pr[u_off + cyc[jj]];
                            periodic_tail_cycle(a_buf.data(), d_p, p_val, y_buf.data());
                            for (int jj = 0; jj < d_p; ++jj) tc[u_off + cyc[jj]] = y_buf[jj];
                        }
                    }
                    {
                        auto& dst = ensure(mu, mv | bit);
                        for (int idx = 0; idx < GG; ++idx) {
                            if (tc[idx]) dst[idx] += mul_ceil_div_scale(tc[idx], d_over_e);
                        }
                    }

                    // Diag pass (a>=1, b>=1)
                    std::fill(B_both.begin(), B_both.end(), 0);
                    for (int u = 0; u < G; ++u) {
                        int pu_off = prj[u] * G;
                        int u_off = u * G;
                        for (int v = 0; v < G; ++v) {
                            B_both[pu_off + prj[v]] += arr[u_off + v] + tr[u_off + v] + tc[u_off + v];
                        }
                    }
                    std::fill(seen_d.begin(), seen_d.end(), 0);
                    auto& dst11 = ensure(mu | bit, mv | bit);
                    for (int u0 = 0; u0 < G; ++u0) {
                        if (prj[u0] != u0) continue;
                        for (int v0 = 0; v0 < G; ++v0) {
                            if (prj[v0] != v0) continue;
                            int start = u0 * G + v0;
                            if (seen_d[start]) continue;
                            int u = u0, v = v0;
                            for (int jj = 0; jj < d_p; ++jj) {
                                int idx = u * G + v;
                                seen_d[idx] = 1;
                                diag_idx[jj] = idx;
                                u = mul_tab[u * G + pb];
                                v = mul_tab[v * G + pb];
                            }
                            for (int jj = 0; jj < d_p; ++jj) a_buf[jj] = B_both[diag_idx[jj]];
                            periodic_tail_cycle(a_buf.data(), d_p, p_val, y_buf.data());
                            for (int jj = 0; jj < d_p; ++jj) {
                                if (y_buf[jj]) {
                                    dst11[diag_idx[jj]] += mul_ceil_div_scale(y_buf[jj], d_over_e);
                                }
                            }
                        }
                    }
                }
            }
            S_div.swap(new_S);
        }

        // 3. Filter and build W_ij via 3-prime CRT NTT (since W_ij <= ~2*S < 2^81, 3 primes ~ 1.8e53)
        std::vector<std::vector<u64>> raw_W(3, std::vector<u64>(GG, 0));
        for (int pk = 0; pk < 3; ++pk) {
            u64 mod = ntt[pk].p;
            std::vector<std::vector<u64>> Fi(n_masks, std::vector<u64>(G, 0));
            std::vector<std::vector<u64>> Fj(n_masks, std::vector<u64>(G, 0));
            for (int mask = 0; mask < n_masks; ++mask) {
                for (int zi = 0; zi < G; ++zi) {
                    int z = units[zi];
                    bool ok_i = true, ok_j = true;
                    for (int m = 0; m < k_p; ++m) {
                        if ((mask >> m) & 1) continue;
                        if ((spec.i * z + 1) % ps_M[m] == 0) ok_i = false;
                        if ((spec.j * z + 1) % ps_M[m] == 0) ok_j = false;
                    }
                    Fi[mask][zi] = ok_i ? 1 : 0;
                    Fj[mask][zi] = ok_j ? 1 : 0;
                }
                ntt[pk].transform(Fi[mask], dims, false);
                ntt[pk].transform(Fj[mask], dims, false);
            }
            auto& F_W_acc = raw_W[pk];
            std::vector<u64> arr_rev(GG);
            for (int mu = 0; mu < n_masks; ++mu) {
                for (int mv = 0; mv < n_masks; ++mv) {
                    const auto& arr = S_div[mu * n_masks + mv];
                    if (arr.empty()) continue;
                    for (int idx = 0; idx < GG; ++idx) {
                        arr_rev[rev_idx_nd[idx]] = u64(arr[idx] % mod);
                    }
                    ntt[pk].transform(arr_rev, dims_nd, false);
                    const auto& fu = Fi[mu];
                    const auto& fv = Fj[mv];
                    for (int u = 0; u < G; ++u) {
                        u64 fu_u = fu[u];
                        int u_off = u * G;
                        for (int v = 0; v < G; ++v) {
                            u64 t1 = mod_mul(arr_rev[u_off + v], fu_u, mod);
                            u64 t2 = mod_mul(t1, fv[v], mod);
                            F_W_acc[u_off + v] += t2;
                            if (F_W_acc[u_off + v] >= mod) F_W_acc[u_off + v] -= mod;
                        }
                    }
                }
            }
            // Keep F_W_acc? We need exact W_ij first to verify max_w, OR just invert to get exact W_ij
            std::vector<u64> W_copy = F_W_acc;
            ntt[pk].transform(W_copy, dims_nd, true);
            u64 invN = ntt[pk].inv_N;
            for (int idx = 0; idx < GG; ++idx) raw_W[pk][idx] = mod_mul(W_copy[idx], invN, mod);
        }

        std::vector<u128> W_ij(GG);
        u128 mw = 0;
        for (int idx = 0; idx < GG; ++idx) {
            u64 r3[3] = {raw_W[0][idx], raw_W[1][idx], raw_W[2][idx]};
            W_ij[idx] = crt3.reconstruct(r3).to_u128_exact();
            if (W_ij[idx] > mw) mw = W_ij[idx];
        }
        W_max[br] = mw;
        if (mw > max_w_all) max_w_all = mw;

        // Pre-transform W_ij under the 3 NTT primes for correlation
        for (int pk = 0; pk < 3; ++pk) {
            u64 mod = ntt[pk].p;
            for (int idx = 0; idx < GG; ++idx) W_ntt[br][pk][idx] = u64(W_ij[idx] % mod);
            ntt[pk].transform(W_ntt[br][pk], dims_nd, false);
        }
    }

    auto t_prep = std::chrono::duration_cast<std::chrono::milliseconds>(
        std::chrono::steady_clock::now() - t0
    ).count();

    std::ofstream out(argv[2]);
    need(bool(out), "Failed to open output file");
    out << t_prep << " " << to_string_u128(max_w_all) << "\n";

    // Propagate coprime primes and evaluate exact max-unit correlation at each q0
    int id_idx = idx_of[1];
    std::vector<u128> A(GG, 0), T_row(GG), T_col(GG), B(GG), T_diag(GG);
    A[id_idx * G + id_idx] = SCALE;
    u128 A_sum = SCALE;

    std::vector<std::vector<u64>> F_A_rev(3, std::vector<u64>(GG));
    std::vector<std::vector<u64>> H_pk(3, std::vector<u64>(GG));

    int p_ptr = 0;
    for (int qi = 0; qi < n_q0; ++qi) {
        auto t_q0 = std::chrono::steady_clock::now();
        int q0 = q0_list[qi];
        while (p_ptr < n_cp && coprime_ps[p_ptr] < q0) {
            int r = coprime_ps[p_ptr];
            A_sum = propagate_coprime_prime(
                A, T_row, T_col, B, T_diag, G, u64(r), idx_of[r % M], mul_tab, D_NUM, D_DEN
            );
            ++p_ptr;
        }

        // Transform A_rev under the 3 NTT primes
        for (int pk = 0; pk < 3; ++pk) {
            u64 mod = ntt[pk].p;
            for (int idx = 0; idx < GG; ++idx) {
                F_A_rev[pk][rev_idx_nd[idx]] = u64(A[idx] % mod);
            }
            ntt[pk].transform(F_A_rev[pk], dims_nd, false);
        }

        std::array<u320, 4> best_br{};
        for (int br = 0; br < 4; ++br) {
            for (int pk = 0; pk < 3; ++pk) {
                u64 mod = ntt[pk].p;
                for (int idx = 0; idx < GG; ++idx) {
                    H_pk[pk][idx] = mod_mul(F_A_rev[pk][idx], W_ntt[br][pk][idx], mod);
                }
                ntt[pk].transform(H_pk[pk], dims_nd, true);
                u64 invN = ntt[pk].inv_N;
                for (int idx = 0; idx < GG; ++idx) {
                    H_pk[pk][idx] = mod_mul(H_pk[pk][idx], invN, mod);
                }
            }
            u320 best{};
            for (int idx = 0; idx < GG; ++idx) {
                u64 r3[3] = {H_pk[0][idx], H_pk[1][idx], H_pk[2][idx]};
                u320 v = crt3.reconstruct(r3);
                if (v.greater_than(best)) best = v;
            }
            best_br[br] = best;
        }

        auto dt_q_ms = std::chrono::duration_cast<std::chrono::milliseconds>(
            std::chrono::steady_clock::now() - t_q0
        ).count();

        out << q0 << " " << p_ptr << " " << dt_q_ms << " " << to_string_u128(A_sum);
        for (int br = 0; br < 4; ++br) {
            out << " " << best_br[br].to_string();
        }
        out << "\n";
    }
    return 0;
}
