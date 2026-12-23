#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
#include <algorithm>
#include <array>

using u64 = unsigned long long;
using u128 = unsigned __int128;

// Exact unsigned 256-bit integer (little-endian 4 x 64-bit limbs)
struct u256 {
    u64 w[4];

    static u256 zero() { return {{0, 0, 0, 0}}; }
    static u256 bit_and(const u256& a, const u256& b) {
        return {{a.w[0] & b.w[0], a.w[1] & b.w[1], a.w[2] & b.w[2], a.w[3] & b.w[3]}};
    }
    bool test_bit(u64 bit) const {
        if (bit >= 256) return false;
        return ((w[bit >> 6] >> (bit & 63)) & 1ULL) != 0;
    }
    static u256 from_u64(u64 x) { return {{x, 0, 0, 0}}; }
    static u256 from_u128(u128 x) { return {{(u64)x, (u64)(x >> 64), 0, 0}}; }

    bool is_zero() const { return (w[0] | w[1] | w[2] | w[3]) == 0; }

    static int cmp(const u256& a, const u256& b) {
        for (int i = 3; i >= 0; --i) {
            if (a.w[i] != b.w[i]) return a.w[i] < b.w[i] ? -1 : 1;
        }
        return 0;
    }

    static u256 add(const u256& a, const u256& b) {
        u256 r;
        u128 carry = 0;
        for (int i = 0; i < 4; ++i) {
            u128 s = (u128)a.w[i] + b.w[i] + carry;
            r.w[i] = (u64)s;
            carry = s >> 64;
        }
        return r;
    }

    static u256 sub(const u256& a, const u256& b) {
        u256 r;
        u128 borrow = 0;
        for (int i = 0; i < 4; ++i) {
            u128 x = a.w[i];
            u128 y = (u128)b.w[i] + borrow;
            if (x >= y) {
                r.w[i] = (u64)(x - y);
                borrow = 0;
            } else {
                r.w[i] = (u64)((((u128)1) << 64) + x - y);
                borrow = 1;
            }
        }
        return r;
    }

    static u256 mul_u64(const u256& a, u64 m) {
        u256 r;
        u128 carry = 0;
        for (int i = 0; i < 4; ++i) {
            u128 p = (u128)a.w[i] * m + carry;
            r.w[i] = (u64)p;
            carry = p >> 64;
        }
        return r;
    }

    static u256 mul(const u256& a, const u256& b) {
        u256 r = zero();
        for (int i = 0; i < 4; ++i) {
            if (a.w[i] == 0) continue;
            u128 carry = 0;
            for (int j = 0; j + i < 4; ++j) {
                u128 cur = (u128)r.w[i + j] + (u128)a.w[i] * b.w[j] + carry;
                r.w[i + j] = (u64)cur;
                carry = cur >> 64;
            }
        }
        return r;
    }

    // Divide u256 by u64, returning quotient and remainder
    static u256 div_u64(const u256& a, u64 d, u64& rem_out) {
        u256 q = zero();
        u128 rem = 0;
        for (int i = 3; i >= 0; --i) {
            u128 cur = (rem << 64) | a.w[i];
            q.w[i] = (u64)(cur / d);
            rem = cur % d;
        }
        rem_out = (u64)rem;
        return q;
    }

    static u256 div_u128(const u256& a, u128 d, u128& rem_out) {
        // Fast path if fits in u128
        if (a.w[2] == 0 && a.w[3] == 0) {
            u128 v = ((u128)a.w[1] << 64) | a.w[0];
            rem_out = v % d;
            return from_u128(v / d);
        }
        if ((d >> 64) == 0) {
            u64 r64 = 0;
            u256 q = div_u64(a, (u64)d, r64);
            rem_out = r64;
            return q;
        }
        // Binary long division (only used when d > 2^64 and a >= 2^128)
        u256 q = zero();
        u256 rem = zero();
        u256 dv = from_u128(d);
        int top = 3;
        while (top > 0 && a.w[top] == 0) --top;
        for (int i = top; i >= 0; --i) {
            for (int b = 63; b >= 0; --b) {
                // rem = (rem << 1) | bit
                rem.w[3] = (rem.w[3] << 1) | (rem.w[2] >> 63);
                rem.w[2] = (rem.w[2] << 1) | (rem.w[1] >> 63);
                rem.w[1] = (rem.w[1] << 1) | (rem.w[0] >> 63);
                rem.w[0] = (rem.w[0] << 1) | ((a.w[i] >> b) & 1ULL);
                if (cmp(rem, dv) >= 0) {
                    rem = sub(rem, dv);
                    q.w[i] |= (1ULL << b);
                }
            }
        }
        rem_out = ((u128)rem.w[1] << 64) | rem.w[0];
        return q;
    }

    static u256 div_u256(const u256& a, const u256& d, u256& rem_out) {
        if (d.w[2] == 0 && d.w[3] == 0) {
            u128 r128 = 0;
            u256 q = div_u128(a, ((u128)d.w[1] << 64) | d.w[0], r128);
            rem_out = from_u128(r128);
            return q;
        }
        if (cmp(a, d) < 0) {
            rem_out = a;
            return zero();
        }
        u256 q = zero();
        u256 rem = zero();
        int top = 3;
        while (top > 0 && a.w[top] == 0) --top;
        for (int i = top; i >= 0; --i) {
            for (int b = 63; b >= 0; --b) {
                rem.w[3] = (rem.w[3] << 1) | (rem.w[2] >> 63);
                rem.w[2] = (rem.w[2] << 1) | (rem.w[1] >> 63);
                rem.w[1] = (rem.w[1] << 1) | (rem.w[0] >> 63);
                rem.w[0] = (rem.w[0] << 1) | ((a.w[i] >> b) & 1ULL);
                if (cmp(rem, d) >= 0) {
                    rem = sub(rem, d);
                    q.w[i] |= (1ULL << b);
                }
            }
        }
        rem_out = rem;
        return q;
    }

    static u256 from_dec(const std::string& s) {
        u256 r = zero();
        for (char c : s) {
            if (c >= '0' && c <= '9') {
                r = mul_u64(r, 10);
                r = add(r, from_u64((u64)(c - '0')));
            }
        }
        return r;
    }

    std::string to_dec() const {
        if (is_zero()) return "0";
        u256 tmp = *this;
        std::string s;
        while (!tmp.is_zero()) {
            u64 rem = 0;
            tmp = div_u64(tmp, 1000000000ULL, rem);
            char buf[16];
            if (tmp.is_zero()) {
                std::snprintf(buf, sizeof(buf), "%llu", rem);
            } else {
                std::snprintf(buf, sizeof(buf), "%09llu", rem);
            }
            std::string part(buf);
            std::reverse(part.begin(), part.end());
            s += part;
        }
        std::reverse(s.begin(), s.end());
        return s;
    }
};

static inline u64 gcd_u64(u64 a, u64 b) {
    while (b) {
        u64 t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static inline u128 ceil_div_u128(u128 num, u128 den) {
    return (num + den - 1) / den;
}

struct OddEnt {
    u64 r;
    int rv;
    u64 rp;
    u64 g_a;
    u64 g_b;
    u64 m_a;
};

struct Item {
    int a, b;
    int has_57;
    int n_ge11;
    int vq;
    u64 dodd;
    u64 u_q; // direction at q^1 if vq==1
    u64 v_q;
    u256 mask;
    int odd_start;
    int odd_len;
};

struct Group {
    int start;
    int len;
};

struct GroupPair {
    int g1, g2;
    u256 an_num_n;
    u256 aff_base_den;
};

struct ABEntry {
    u64 rn;
    u128 rd_den23;
    u64 tail_den;
};

static u256 parse_u256() {
    std::string s;
    std::cin >> s;
    return u256::from_dec(s);
}

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);

    u64 q;
    int n_items, n_groups, n_gpairs, max_a, max_b;
    std::string s_str;
    if (!(std::cin >> q >> n_items >> n_groups >> n_gpairs >> max_a >> max_b >> s_str)) {
        std::cerr << "bad header\n";
        return 1;
    }
    u256 S_val = u256::from_dec(s_str);
    u128 S_u128 = ((u128)S_val.w[1] << 64) | S_val.w[0];
    u256 TWO_S = u256::mul_u64(S_val, 2);

    // Precompute S * 20^k, 2*S * 20^k, 17^k
    constexpr int MAXK = 24;
    std::array<u256, MAXK> mb_num_off;
    std::array<u128, MAXK> dp_den;
    mb_num_off[0] = TWO_S;
    dp_den[0] = 1;
    for (int k = 1; k < MAXK; ++k) {
        mb_num_off[k] = u256::mul_u64(mb_num_off[k - 1], 20);
        dp_den[k] = dp_den[k - 1] * 17;
    }
    std::array<u128, 32> q_pows;
    q_pows[0] = 1;
    for (int k = 1; k < 32; ++k) q_pows[k] = q_pows[k - 1] * q;

    int stride_b = max_b + 1;
    std::vector<ABEntry> ab_tab((max_a + 1) * stride_b);
    for (int i = 0; i < (max_a + 1) * stride_b; ++i) {
        u64 rn, tail_den;
        std::string rd_s;
        std::cin >> rn >> rd_s >> tail_den;
        u256 rdv = u256::from_dec(rd_s);
        ab_tab[i] = {rn, ((u128)rdv.w[1] << 64) | rdv.w[0], tail_den};
    }

    std::vector<Item> items(n_items);
    std::vector<OddEnt> odds;
    odds.reserve(n_items * 3);
    for (int i = 0; i < n_items; ++i) {
        Item& it = items[i];
        std::string mask_s;
        std::cin >> it.a >> it.b >> it.has_57 >> it.n_ge11 >> it.vq >> it.dodd >> it.u_q >> it.v_q >> mask_s >> it.odd_len;
        if (it.a < 0 || it.a > max_a || it.b < 0 || it.b > max_b || it.vq < 0 || it.vq >= 16 || it.odd_len < 0) {
            std::cerr << "invalid item bounds\n"; return 2;
        }
        it.mask = u256::from_dec(mask_s);
        it.odd_start = (int)odds.size();
        for (int j = 0; j < it.odd_len; ++j) {
            OddEnt oe;
            if (!(std::cin >> oe.r >> oe.rv >> oe.rp >> oe.g_a >> oe.g_b >> oe.m_a) || oe.r >= 256 || oe.m_a == 0 || oe.rp == 0) {
                std::cerr << "invalid odd entry (r must be < 256)\n"; return 2;
            }
            odds.push_back(oe);
        }
    }

    std::vector<Group> groups(n_groups);
    for (int i = 0; i < n_groups; ++i) {
        if (!(std::cin >> groups[i].start >> groups[i].len) || groups[i].start < 0 || groups[i].len < 0 || groups[i].start + groups[i].len > n_items) {
            std::cerr << "invalid group bounds\n"; return 2;
        }
    }
    if (n_groups < 0 || n_gpairs != n_groups * (n_groups + 1) / 2) {
        std::cerr << "incomplete gpair table (omitted gpair rejected)\n"; return 2;
    }
    std::vector<uint8_t> seen_gp((size_t)n_groups * (size_t)n_groups, 0);
    std::vector<GroupPair> gpairs(n_gpairs);
    for (int i = 0; i < n_gpairs; ++i) {
        if (!(std::cin >> gpairs[i].g1 >> gpairs[i].g2)) { std::cerr << "bad gpair\n"; return 2; }
        int g1 = gpairs[i].g1, g2 = gpairs[i].g2;
        if (g1 < 0 || g1 >= n_groups || g2 < 0 || g2 >= n_groups || g1 > g2) {
            std::cerr << "invalid gpair indices\n"; return 2;
        }
        if (seen_gp[(size_t)g1 * (size_t)n_groups + (size_t)g2]) {
            std::cerr << "duplicate gpair\n"; return 2;
        }
        seen_gp[(size_t)g1 * (size_t)n_groups + (size_t)g2] = 1;
        gpairs[i].an_num_n = parse_u256();
        gpairs[i].aff_base_den = parse_u256();
    }

    u256 tot_off_mb_hi = u256::zero();
    u256 tot_cross_unit_hi = u256::zero();
    u64 tot_cross_count_ordered = 0;
    u256 mixed=u256::zero(), mixed_cross=u256::zero(), deep=u256::zero();

    // For fast r matching when common != 0
    for (const auto& gp : gpairs) {
        const Group& G1 = groups[gp.g1];
        const Group& G2 = groups[gp.g2];
        bool same_grp = (gp.g1 == gp.g2);
        const bool an_fits_u64 = (gp.an_num_n.w[1] == 0 && gp.an_num_n.w[2] == 0 && gp.an_num_n.w[3] == 0);
        const u64 an_u64 = gp.an_num_n.w[0];
        const bool abd_fits_u64 = (gp.aff_base_den.w[1] == 0 && gp.aff_base_den.w[2] == 0 && gp.aff_base_den.w[3] == 0);
        const u64 abd_u64 = gp.aff_base_den.w[0];

        for (int ii = 0; ii < G1.len; ++ii) {
            const Item& it1 = items[G1.start + ii];
            int j_start = same_grp ? (ii + 1) : 0;
            for (int jj = j_start; jj < G2.len; ++jj) {
                const Item& it2 = items[G2.start + jj];
                // Only off-diagonal pairs (same_grp ensures jj > ii)
                int A = it1.a >= it2.a ? it1.a : it2.a;
                int B = it1.b >= it2.b ? it1.b : it2.b;
                const ABEntry& ab = ab_tab[A * stride_b + B];

                u128 den_odd = q_pows[it1.vq + it2.vq];
                u128 rat_num = 1;
                u128 rat_den = 1;
                int n_mb_d = 0;

                if (it1.mask.is_zero() && it2.mask.is_zero()) {
                    n_mb_d = 0;
                } else {
                    den_odd = den_odd * (u128)it1.dodd * (u128)it2.dodd;
                    n_mb_d = ((it1.has_57 || it2.has_57) ? 1 : 0) + it1.n_ge11 + it2.n_ge11;
                    u256 common = u256::bit_and(it1.mask, it2.mask);
                    if (!common.is_zero()) {
                        for (int k1 = 0; k1 < it1.odd_len; ++k1) {
                            const OddEnt& o1 = odds[it1.odd_start + k1];
                            if (common.test_bit(o1.r)) {
                                // Find o1.r in it2
                                for (int k2 = 0; k2 < it2.odd_len; ++k2) {
                                    const OddEnt& o2 = odds[it2.odd_start + k2];
                                    if (o2.r == o1.r) {
                                        den_odd /= (u128)(o1.rv <= o2.rv ? o1.rp : o2.rp);
                                        if (o1.r != 5 && o1.r != 7) --n_mb_d;
                                        u64 mt = o1.m_a <= o2.m_a ? o1.m_a : o2.m_a;
                                        u64 det = (u64)(((u128)o1.g_a * o2.g_b + mt - ((u128)o2.g_a * o1.g_b) % mt) % mt);
                                        u64 g_det = gcd_u64(det, mt);
                                        rat_num *= g_det;
                                        rat_den *= mt;
                                        break;
                                    }
                                }
                            }
                        }
                    }
                }

                // Compute mb_lo and mb_hi (fits in u128 because S=10^24 and mult=2, n_mb_d <= 15)
                u128 mb_lo, mb_hi;
                if (n_mb_d == 0) {
                    u128 s_div = S_u128 / den_odd;
                    u128 s_cdiv = (S_u128 + den_odd - 1) / den_odd;
                    mb_lo = 2 * s_div;
                    mb_hi = 2 * s_cdiv;
                } else {
                    const u256& mnum = mb_num_off[n_mb_d];
                    // mb_den = dp_den[n_mb_d] * den_odd
                    u256 mden = u256::mul(u256::from_u128(dp_den[n_mb_d]), u256::from_u128(den_odd));
                    u256 rem;
                    u256 q_mb = u256::div_u256(mnum, mden, rem);
                    mb_lo = ((u128)q_mb.w[1] << 64) | q_mb.w[0];
                    mb_hi = rem.is_zero() ? mb_lo : (mb_lo + 1);
                }

                // gen_mb_lo = (mb_lo * rn) // rd_den23
                // gen_mb_hi = ceil((mb_hi * rn) / rd_den23)
                u256 gen_lo_num = u256::mul_u64(u256::from_u128(mb_lo), ab.rn);
                u128 r_gl = 0;
                u256 gen_mb_lo_256 = u256::div_u128(gen_lo_num, ab.rd_den23, r_gl);
                u128 gen_mb_lo = ((u128)gen_mb_lo_256.w[1] << 64) | gen_mb_lo_256.w[0];

                u256 gen_hi_num = u256::mul_u64(u256::from_u128(mb_hi), ab.rn);
                u128 r_gh = 0;
                u256 gen_mb_hi_256 = u256::div_u128(gen_hi_num, ab.rd_den23, r_gh);
                u128 gen_mb_hi = ((u128)gen_mb_hi_256.w[1] << 64) | gen_mb_hi_256.w[0];
                if (r_gh != 0) ++gen_mb_hi;

                // aff_mb_hi = ceil((mb_hi * an_num_n) / (aff_base_den * tail_den))
                u256 aff_num = an_fits_u64
                    ? u256::mul_u64(u256::from_u128(mb_hi), an_u64)
                    : u256::mul(u256::from_u128(mb_hi), gp.an_num_n);
                u256 aff_den = abd_fits_u64
                    ? u256::mul_u64(u256::from_u64(abd_u64), ab.tail_den)
                    : u256::mul_u64(gp.aff_base_den, ab.tail_den);
                u256 r_aff;
                u256 aff_q = u256::div_u256(aff_num, aff_den, r_aff);
                u128 aff_mb_hi = ((u128)aff_q.w[1] << 64) | aff_q.w[0];
                if (!r_aff.is_zero()) ++aff_mb_hi;

                u128 aff_used_mb_hi = (aff_mb_hi < gen_mb_lo) ? aff_mb_hi : gen_mb_hi;
                u128 comb_mb_hi = aff_used_mb_hi;
                if (rat_num < rat_den) {
                    // ceil(aff_used_mb_hi * rat_num / rat_den)
                    u256 cnum = u256::mul(u256::from_u128(aff_used_mb_hi), u256::from_u128(rat_num));
                    u128 r_c = 0;
                    u256 cq = u256::div_u128(cnum, rat_den, r_c);
                    comb_mb_hi = ((u128)cq.w[1] << 64) | cq.w[0];
                    if (r_c != 0) ++comb_mb_hi;
                }

                tot_off_mb_hi = u256::add(tot_off_mb_hi, u256::from_u128(comb_mb_hi));
                if ((it1.vq == 1) != (it2.vq == 1)) {
                    mixed = u256::add(mixed, u256::from_u128(comb_mb_hi));
                    u64 dq=(u64)(((u128)it1.u_q*it2.v_q+q-((u128)it1.v_q*it2.u_q)%q)%q);
                    if(dq) mixed_cross=u256::add(mixed_cross,u256::from_u128(comb_mb_hi));
                } else if(it1.vq>1 && it2.vq>1) deep=u256::add(deep,u256::from_u128(comb_mb_hi));
                if (it1.vq == 1 && it2.vq == 1) {
                    u64 det_q = (u64)(((u128)it1.u_q * it2.v_q + q - ((u128)it1.v_q * it2.u_q) % q) % q);
                    if (det_q != 0) {
                        tot_cross_unit_hi = u256::add(tot_cross_unit_hi, u256::from_u128(comb_mb_hi));
                        tot_cross_count_ordered += 2;
                    }
                }
            }
        }
    }

    std::cout << tot_off_mb_hi.to_dec() << " "
              << tot_cross_unit_hi.to_dec() << " "
              << tot_cross_count_ordered << " " << mixed.to_dec() << " " << mixed_cross.to_dec() << " " << deep.to_dec() << "\n";
    return 0;
}
