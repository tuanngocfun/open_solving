// Hardened v2 portable, zero-warning C++17 exact-integer (__int128) multi-certificate verifier
// for Erdos-203 Tier-1 cube certificates (uniform v1 and weighted 8-slice v2).
//
// Features:
//   - Zero external dependencies (built-in strict JSON parser).
//   - Exact __int128 arithmetic with overflow-safe gcd-reduced / checked ceil division.
//   - Deterministic 64-bit Miller-Rabin + exact joint-order verification for all extra primes.
//   - Full 144x144 (20,736-point) torus grid rebuild from scratch for every orbit.
//   - Supports both uniform (v1) and weighted-slice (v2: totalw = sum(w), D = lcm(*totals)) certs.
//   - Miso's exact O(N) linear-time split maximizer (ported from wave2_audit/split_linear.py).
//   - Optional --brute-check flag to cross-check binding orbits against O(N^2) brute force.
//
// Compile: g++ -O3 -std=c++17 -Wall -Wextra -o /tmp/wave3/verify_cert /tmp/wave3/verify_cert.cpp
// Run:     /tmp/wave3/verify_cert /tmp/cert_3776.json [--brute-check]
//          /tmp/wave3/verify_cert /tmp/wave3/cert_cube_5091.json [--brute-check]

#include <algorithm>
#include <array>
#include <cassert>
#include <cctype>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

using i128 = __int128_t;
using u128 = __uint128_t;
using i64  = int64_t;
using u64  = uint64_t;

// ============================================================================
// Exact integer formatting, parsing, gcd/lcm, and overflow-safe ceil division
// ============================================================================
static std::string i128_to_string(i128 x) {
    if (x == 0) return "0";
    bool neg = x < 0;
    u128 v = neg ? (static_cast<u128>(-(x + 1)) + 1) : static_cast<u128>(x);
    std::string s;
    while (v > 0) {
        s.push_back(static_cast<char>('0' + static_cast<int>(v % 10)));
        v /= 10;
    }
    if (neg) s.push_back('-');
    std::reverse(s.begin(), s.end());
    return s;
}

static i128 parse_i128(const std::string& s) {
    if (s.empty()) throw std::runtime_error("empty integer string");
    size_t i = 0;
    bool neg = false;
    if (s[i] == '-') { neg = true; ++i; }
    i128 v = 0;
    for (; i < s.size(); ++i) {
        if (!std::isdigit(static_cast<unsigned char>(s[i])))
            throw std::runtime_error("invalid integer string: " + s);
        v = v * 10 + (s[i] - '0');
    }
    return neg ? -v : v;
}

static u64 parse_u64(const std::string& s) {
    i128 v = parse_i128(s);
    if (v < 0 || static_cast<u128>(v) > UINT64_MAX)
        throw std::runtime_error("u64 out of range: " + s);
    return static_cast<u64>(v);
}

static u128 gcd_u128(u128 a, u128 b) {
    while (b != 0) {
        u128 t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static u128 lcm_u128(u128 a, u128 b) {
    if (a == 0 || b == 0) return 0;
    u128 g = gcd_u128(a, b);
    u128 q = a / g;
    if (q > static_cast<u128>(-1) / b) {
        throw std::runtime_error("lcm_u128 overflow");
    }
    return q * b;
}

// Compute ceil((a * b * c) / (d * e)) exactly without overflow for u128 inputs.
// First performs pairwise gcd cancellations, then falls back to exact 256-bit
// arithmetic if the numerator or denominator exceeds 127 bits.
struct u256 {
    u128 hi = 0;
    u128 lo = 0;
};

static inline u256 mul_u128_u128(u128 a, u128 b) {
    u64 a_lo = static_cast<u64>(a);
    u64 a_hi = static_cast<u64>(a >> 64);
    u64 b_lo = static_cast<u64>(b);
    u64 b_hi = static_cast<u64>(b >> 64);

    u128 p0 = static_cast<u128>(a_lo) * b_lo;
    u128 p1 = static_cast<u128>(a_lo) * b_hi;
    u128 p2 = static_cast<u128>(a_hi) * b_lo;
    u128 p3 = static_cast<u128>(a_hi) * b_hi;

    u128 mid = (p0 >> 64) + static_cast<u64>(p1) + static_cast<u64>(p2);
    u128 lo = (mid << 64) | static_cast<u64>(p0);
    u128 hi = p3 + (p1 >> 64) + (p2 >> 64) + (mid >> 64);
    return {hi, lo};
}

static inline i128 ceil_div_prod3(u128 a, u128 b, u128 c, u128 d, u128 e) {
    if (d == 0 || e == 0) throw std::runtime_error("division by zero in ceil_div_prod3");
    if (a == 0 || b == 0 || c == 0) return 0;

    const u128 max_i128 = (static_cast<u128>(1) << 127) - 1;
    // Ultra-fast path: no overflow in u128 without gcd reduction
    if (a <= static_cast<u128>(-1) / b) {
        u128 ab = a * b;
        if (ab <= static_cast<u128>(-1) / c && d <= static_cast<u128>(-1) / e) {
            u128 num = ab * c;
            u128 den = d * e;
            u128 q = num / den;
            if (num % den != 0) ++q;
            if (q > max_i128) throw std::runtime_error("ceil_div_prod3 result exceeds i128");
            return static_cast<i128>(q);
        }
    }

    // Cancel common factors between {a,b,c} and {d,e}
    auto cancel = [](u128& x, u128& y) {
        u128 g = gcd_u128(x, y);
        if (g > 1) { x /= g; y /= g; }
    };
    cancel(a, d); cancel(a, e);
    cancel(b, d); cancel(b, e);
    cancel(c, d); cancel(c, e);

    // Fast path after gcd cancellation
    if (a <= static_cast<u128>(-1) / b &&
        a * b <= static_cast<u128>(-1) / c &&
        d <= static_cast<u128>(-1) / e) {
        u128 num = a * b * c;
        u128 den = d * e;
        u128 q = num / den;
        if (num % den != 0) ++q;
        if (q > max_i128) throw std::runtime_error("ceil_div_prod3 result exceeds i128");
        return static_cast<i128>(q);
    }

    // Exact fallback using binary long division on u256 / u128 (requires d*e <= max u128)
    if (d > static_cast<u128>(-1) / e) {
        throw std::runtime_error("denominator exceeds u128 in ceil_div_prod3");
    }
    u128 den = d * e;
    u128 ab = (a <= static_cast<u128>(-1) / b) ? (a * b) : 0;
    u256 num{};
    if (ab != 0) {
        num = mul_u128_u128(ab, c);
    } else {
        throw std::runtime_error("a*b exceeds u128 in ceil_div_prod3");
    }
    // Check quotient fits in u128: require num.hi < den
    if (num.hi >= den) {
        throw std::runtime_error("quotient exceeds u128 in ceil_div_prod3");
    }
    u128 q = 0;
    u128 rem = num.hi;
    for (int bit = 127; bit >= 0; --bit) {
        u128 carry = rem >> 127;
        rem = (rem << 1) | ((num.lo >> bit) & 1);
        if (carry || rem >= den) {
            rem -= den;
            q |= (static_cast<u128>(1) << bit);
        }
    }
    if (rem != 0) ++q;
    if (q > max_i128) throw std::runtime_error("ceil_div_prod3 result exceeds i128");
    return static_cast<i128>(q);
}

// ============================================================================
// Minimal strict JSON parser (supports null, bool, number, string, array, object)
// ============================================================================
struct Json {
    enum Type { Null, Bool, Number, String, Array, Object };
    Type type = Null;
    bool b = false;
    std::string s;
    std::vector<Json> arr;
    std::unordered_map<std::string, Json> obj;

    bool has(const std::string& k) const {
        return obj.find(k) != obj.end();
    }
    const Json& at(const std::string& k) const {
        auto it = obj.find(k);
        if (it == obj.end()) throw std::runtime_error("missing JSON key: " + k);
        return it->second;
    }
    i64 as_i64() const { return std::stoll(s); }
    i128 as_i128() const { return parse_i128(s); }
    u64 as_u64() const { return parse_u64(s); }
};

struct JsonParser {
    const std::string& src;
    size_t pos = 0;

    void skip_ws() {
        while (pos < src.size() && std::isspace(static_cast<unsigned char>(src[pos]))) ++pos;
    }
    char peek() {
        skip_ws();
        if (pos >= src.size()) throw std::runtime_error("unexpected EOF in JSON");
        return src[pos];
    }
    void expect(char c) {
        if (peek() != c) throw std::runtime_error(std::string("expected '") + c + "' in JSON");
        ++pos;
    }
    std::string parse_string() {
        expect('"');
        std::string out;
        while (pos < src.size()) {
            char c = src[pos++];
            if (c == '"') return out;
            if (c == '\\') {
                if (pos >= src.size()) throw std::runtime_error("bad escape");
                char e = src[pos++];
                if (e == '"' || e == '\\' || e == '/') out.push_back(e);
                else if (e == 'b') out.push_back('\b');
                else if (e == 'f') out.push_back('\f');
                else if (e == 'n') out.push_back('\n');
                else if (e == 'r') out.push_back('\r');
                else if (e == 't') out.push_back('\t');
                else throw std::runtime_error("unsupported escape");
            } else {
                out.push_back(c);
            }
        }
        throw std::runtime_error("unterminated string");
    }
    std::string parse_number() {
        skip_ws();
        size_t start = pos;
        if (pos < src.size() && src[pos] == '-') ++pos;
        while (pos < src.size() && (std::isdigit(static_cast<unsigned char>(src[pos])) ||
               src[pos] == '.' || src[pos] == 'e' || src[pos] == 'E' ||
               src[pos] == '+' || src[pos] == '-')) {
            ++pos;
        }
        return src.substr(start, pos - start);
    }
    Json parse_value() {
        char c = peek();
        Json j;
        if (c == '"') {
            j.type = Json::String;
            j.s = parse_string();
        } else if (c == '[') {
            j.type = Json::Array;
            ++pos;
            if (peek() == ']') { ++pos; return j; }
            while (true) {
                j.arr.push_back(parse_value());
                char d = peek();
                if (d == ',') { ++pos; continue; }
                if (d == ']') { ++pos; break; }
                throw std::runtime_error("expected ',' or ']'");
            }
        } else if (c == '{') {
            j.type = Json::Object;
            ++pos;
            if (peek() == '}') { ++pos; return j; }
            while (true) {
                std::string k = parse_string();
                expect(':');
                auto [it_ins, inserted] = j.obj.emplace(std::move(k), parse_value());
                if (!inserted) {
                    throw std::runtime_error("duplicate JSON key: " + it_ins->first);
                }
                char d = peek();
                if (d == ',') { ++pos; continue; }
                if (d == '}') { ++pos; break; }
                throw std::runtime_error("expected ',' or '}'");
            }
        } else if (c == 't') {
            if (src.compare(pos, 4, "true") != 0) throw std::runtime_error("bad token");
            pos += 4; j.type = Json::Bool; j.b = true;
        } else if (c == 'f') {
            if (src.compare(pos, 5, "false") != 0) throw std::runtime_error("bad token");
            pos += 5; j.type = Json::Bool; j.b = false;
        } else if (c == 'n') {
            if (src.compare(pos, 4, "null") != 0) throw std::runtime_error("bad token");
            pos += 4; j.type = Json::Null;
        } else {
            j.type = Json::Number;
            j.s = parse_number();
        }
        return j;
    }
};

// ============================================================================
// Deterministic 64-bit Miller-Rabin & exact joint-order verification
// ============================================================================
static inline u64 mulmod(u64 a, u64 b, u64 mod) {
    return static_cast<u64>((static_cast<u128>(a) * b) % mod);
}

static u64 powmod(u64 base, u64 exp, u64 mod) {
    u64 res = 1 % mod;
    base %= mod;
    while (exp > 0) {
        if (exp & 1) res = mulmod(res, base, mod);
        base = mulmod(base, base, mod);
        exp >>= 1;
    }
    return res;
}

// Deterministic for all u64 < 2^64 (Sorenson-Webster / Jaeschke bases).
static bool is_prime_u64(u64 n) {
    if (n < 2) return false;
    static const u64 small[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (u64 p : small) {
        if (n == p) return true;
        if (n % p == 0) return false;
    }
    u64 d = n - 1;
    int s = 0;
    while ((d & 1) == 0) { d >>= 1; ++s; }
    for (u64 a : small) {
        if (a >= n) break;
        u64 x = powmod(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool composite = true;
        for (int r = 1; r < s; ++r) {
            x = mulmod(x, x, n);
            if (x == n - 1) { composite = false; break; }
        }
        if (composite) return false;
    }
    return true;
}

static std::vector<u64> distinct_prime_factors(u64 e) {
    std::vector<u64> pf;
    for (u64 q = 2; q * q <= e; ++q) {
        if (e % q == 0) {
            pf.push_back(q);
            while (e % q == 0) e /= q;
        }
    }
    if (e > 1) pf.push_back(e);
    return pf;
}

static bool verify_joint_order(u64 p, u64 e) {
    if (e == 0 || p <= 3) return false;
    if (powmod(2, e, p) != 1 || powmod(3, e, p) != 1) return false;
    for (u64 q : distinct_prime_factors(e)) {
        if (powmod(2, e / q, p) == 1 && powmod(3, e / q, p) == 1) return false;
    }
    return true;
}

// ============================================================================
// Certificate structs
// ============================================================================
struct Anchor {
    int p;
    int g, a, b;
};

struct RealRow {
    u64 p;
    u64 e;
    int group;
    int g, a, d;
    i128 c_num, c_den;
    bool locked;
    bool is_extra;
};

struct SynthRow {
    int group;
    int g, a, d;
    i128 c_num, c_den;
};

struct OrbitWeights {
    std::array<int, 5> rep{};
    std::vector<int> slices;       // each s in 1..8 representing (s/3, s%3)
    std::vector<u128> weights;     // nonnegative integer weights
    u128 normalizer_sum = 0;       // sum(weights)
    bool has_totals_q = false;
    std::vector<u128> totals_q;    // optional sanity check against rebuilt torus / 12
};

struct SplitResult {
    i128 score = -1;
    int i = 0, j = 0, k = 0;
};

static inline bool better_split(const SplitResult& a, const SplitResult& b) {
    if (a.score != b.score) return a.score > b.score;
    if (a.i != b.i) return a.i > b.i;
    if (a.j != b.j) return a.j > b.j;
    return a.k > b.k;
}

// Exact O(n) linear-time split maximizer ported from wave2_audit/split_linear.py.
// Objective numerator: scale * (a_i + b_j + c_k) - a_i * b_j, with a_i, b_j clipped to scale.
// Tie-break: lexicographically greatest (i, j, k).
static SplitResult max_split_linear(const std::array<std::vector<i128>, 3>& pref, int n, i128 scale) {
    if (n < 0 || scale <= 0) throw std::runtime_error("invalid budget or scale");
    for (int g = 0; g < 3; ++g) {
        if (static_cast<int>(pref[g].size()) < n + 1)
            throw std::runtime_error("prefix vector too short");
        if (pref[g][0] != 0)
            throw std::runtime_error("prefix must start at zero");
    }

    SplitResult best;
    int j = n;
    for (int i = 0; i <= n; ++i) {
        const i128 ai = (pref[0][i] < scale) ? pref[0][i] : scale;
        const int r = n - i;
        if (j > r) j = r;
        // F_i(j) - F_i(j-1), keeping j rightmost on a tie.
        while (j > 0) {
            const i128 bj    = (pref[1][j]     < scale) ? pref[1][j]     : scale;
            const i128 bj_m1 = (pref[1][j - 1] < scale) ? pref[1][j - 1] : scale;
            const i128 db = bj - bj_m1;
            const i128 dc = pref[2][r - j + 1] - pref[2][r - j];
            if ((scale - ai) * db < scale * dc) {
                --j;
            } else {
                break;
            }
        }
        const int k = r - j;
        const i128 bj = (pref[1][j] < scale) ? pref[1][j] : scale;
        const i128 ck = pref[2][k];
        const i128 val = scale * (ai + bj + ck) - ai * bj;
        SplitResult cand{val, i, j, k};
        if (better_split(cand, best)) best = cand;
    }
    return best;
}

// Quadratic O(n^2) brute-force split maximizer (for --brute-check cross-verification).
static SplitResult max_split_brute(const std::array<std::vector<i128>, 3>& pref, int n, i128 scale) {
    SplitResult best;
    for (int j = 0; j <= n; ++j) {
        const i128 bj = (pref[1][j] < scale) ? pref[1][j] : scale;
        const i128 kb = scale - bj;
        const i128 bK = bj * scale;
        const int r = n - j;
        for (int i = 0; i <= r; ++i) {
            const i128 ai = (pref[0][i] < scale) ? pref[0][i] : scale;
            const i128 ck = pref[2][r - i];
            const i128 val = bK + kb * ai + scale * ck;
            SplitResult cand{val, i, j, r - i};
            if (better_split(cand, best)) best = cand;
        }
    }
    return best;
}

static void assert_descending_nonneg_prefix(const std::vector<i128>& pref, int n) {
    if (static_cast<int>(pref.size()) < n + 1 || pref[0] != 0)
        throw std::runtime_error("invalid prefix length or nonzero start");
    i128 prev = -1;
    for (int t = 0; t < n; ++t) {
        i128 step = pref[t + 1] - pref[t];
        if (step < 0 || (prev >= 0 && step > prev))
            throw std::runtime_error("prefix increments not nonnegative descending");
        prev = step;
    }
}

struct HitKey {
    int g, a, d;
    bool operator==(const HitKey& o) const {
        return g == o.g && a == o.a && d == o.d;
    }
};

struct HitKeyHash {
    size_t operator()(const HitKey& k) const noexcept {
        return (static_cast<size_t>(k.g) << 20) ^ (static_cast<size_t>(k.a) << 10) ^ static_cast<size_t>(k.d);
    }
};

static int compute_group(u64 e) {
    u64 d = e;
    while (d > 0 && d % 2 == 0) d /= 2;
    while (d > 0 && d % 3 == 0) d /= 3;
    if (d == 1) return 0;
    if (d == e) return 1;
    return 2;
}

struct Arr5Hash {
    size_t operator()(const std::array<int, 5>& a) const noexcept {
        size_t h = 0;
        for (int v : a) {
            h = h * 131 + static_cast<size_t>(v + 1);
        }
        return h;
    }
};


int main(int argc, char** argv) {
    using clk = std::chrono::steady_clock;
    auto sec = [](auto a, auto b) {
        return std::chrono::duration<double>(b - a).count();
    };

    std::string cert_path;
    bool brute_check = false;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--brute-check") {
            brute_check = true;
        } else if (arg == "-h" || arg == "--help") {
            std::cout << "Usage: " << argv[0] << " <cert.json> [--brute-check]\n";
            return 0;
        } else if (cert_path.empty()) {
            cert_path = arg;
        } else {
            std::cerr << "Unexpected argument: " << arg << "\n";
            return 1;
        }
    }
    if (cert_path.empty()) {
        std::cerr << "Usage: " << argv[0] << " <cert.json> [--brute-check]\n";
        return 1;
    }

    auto t_start = clk::now();

    // 1. Read & parse JSON
    std::ifstream ifs(cert_path);
    if (!ifs) {
        std::cerr << "Failed to open " << cert_path << "\n";
        return 1;
    }
    std::ostringstream oss;
    oss << ifs.rdbuf();
    std::string raw = oss.str();

    JsonParser parser{raw, 0};
    Json root = parser.parse_value();
    parser.skip_ws();
    if (parser.pos != raw.size()) {
        std::cerr << "Trailing non-whitespace data after root JSON at offset " << parser.pos << "\n";
        return 1;
    }
    auto t_parsed = clk::now();

    const std::string schema = root.has("schema_version") ? root.at("schema_version").s : "unknown";
    const int M = static_cast<int>(root.at("grid_modulus").as_i64());
    const i128 K = root.at("K").as_i128();
    const int N = static_cast<int>(root.at("budget_N").as_i64());
    const i128 expected_charge = parse_i128(root.at("expected_worst_charge_num").s);
    const auto& exp_split_j = root.at("expected_worst_split").arr;
    const int exp_i = static_cast<int>(exp_split_j[0].as_i64());
    const int exp_j = static_cast<int>(exp_split_j[1].as_i64());
    const int exp_k = static_cast<int>(exp_split_j[2].as_i64());
    const int exp_mask = static_cast<int>(root.at("expected_worst_mask").as_i64());
    std::vector<int> exp_phase;
    if (root.has("expected_worst_phase")) {
        for (const auto& pj : root.at("expected_worst_phase").arr)
            exp_phase.push_back(static_cast<int>(pj.as_i64()));
    }

    if (M != 144 || K <= 0 || N < 5) {
        std::cerr << "Invalid parameters: M=" << M << " K=" << i128_to_string(K) << " N=" << N << "\n";
        return 1;
    }

    std::array<Anchor, 5> anchors{};
    const auto& anc_arr = root.at("anchors_base").arr;
    if (anc_arr.size() != 5) {
        std::cerr << "Expected 5 base anchors\n";
        return 1;
    }
    static constexpr std::array<Anchor, 5> CANONICAL_ANCHORS = {{
        {5, 4, 1, 3},
        {7, 6, 2, 1},
        {13, 12, 1, 4},
        {19, 18, 1, 13},
        {17, 16, 14, 1}
    }};
    for (size_t i = 0; i < 5; ++i) {
        anchors[i] = {
            static_cast<int>(anc_arr[i].at("p").as_i64()),
            static_cast<int>(anc_arr[i].at("g").as_i64()),
            static_cast<int>(anc_arr[i].at("a").as_i64()),
            static_cast<int>(anc_arr[i].at("b").as_i64())
        };
        const auto& c = CANONICAL_ANCHORS[i];
        if (anchors[i].p != c.p || anchors[i].g != c.g || anchors[i].a != c.a || anchors[i].b != c.b) {
            std::cerr << "Non-canonical anchor at index " << i << ": ("
                      << anchors[i].p << "," << anchors[i].g << "," << anchors[i].a << "," << anchors[i].b
                      << ") expected (" << c.p << "," << c.g << "," << c.a << "," << c.b << ")\n";
            return 1;
        }
    }

    std::vector<std::array<int, 5>> orbit_reps;
    for (const auto& rj : root.at("orbit_reps").arr) {
        std::array<int, 5> r{};
        for (size_t i = 0; i < 5; ++i) r[i] = static_cast<int>(rj.arr[i].as_i64());
        orbit_reps.push_back(r);
    }
    if (orbit_reps.size() != 16) {
        std::cerr << "Expected 16 orbit reps, got " << orbit_reps.size() << "\n";
        return 1;
    }

    std::vector<std::array<int, 5>> H_offsets;
    std::unordered_set<std::array<int, 5>, Arr5Hash> h_seen;
    for (const auto& hj : root.at("h_offsets").arr) {
        if (hj.type != Json::Array || hj.arr.size() != 5) {
            std::cerr << "Invalid h_offsets entry shape\n";
            return 1;
        }
        std::array<int, 5> h{};
        for (size_t i = 0; i < 5; ++i) h[i] = static_cast<int>(hj.arr[i].as_i64());
        if (!h_seen.insert(h).second) {
            std::cerr << "Duplicate h_offsets entry: ("
                      << h[0] << "," << h[1] << "," << h[2] << "," << h[3] << "," << h[4] << ")\n";
            return 1;
        }
        H_offsets.push_back(h);
    }

    std::unordered_set<std::array<int, 5>, Arr5Hash> valid_H;
    for (int x = 0; x < M; x += 3) {
        for (int y = 0; y < M; y += 3) {
            std::array<int, 5> hv{};
            for (int i = 0; i < 5; ++i) {
                hv[static_cast<size_t>(i)] = (anchors[static_cast<size_t>(i)].a * x +
                                              anchors[static_cast<size_t>(i)].b * y) %
                                             anchors[static_cast<size_t>(i)].g;
            }
            valid_H.insert(hv);
        }
    }
    if (H_offsets.size() != valid_H.size() || h_seen != valid_H) {
        std::cerr << "h_offsets does not match canonical translation subgroup H (got="
                  << H_offsets.size() << ", unique=" << h_seen.size()
                  << ", expected=" << valid_H.size() << ")\n";
        return 1;
    }

    auto is_legal_phase = [&](const std::array<int, 5>& ph) -> bool {
        for (int i = 0; i < 5; ++i) {
            int g = anchors[static_cast<size_t>(i)].g;
            int v = ph[static_cast<size_t>(i)];
            if (v < 0 || v >= g) return false;
            if (g % 3 == 0 && v % 3 != 0) return false;
        }
        return true;
    };
    size_t expected_legal_count = 1;
    for (int i = 0; i < 5; ++i) {
        int g = anchors[static_cast<size_t>(i)].g;
        expected_legal_count *= static_cast<size_t>((g % 3 == 0) ? (g / 3) : g);
    }
    std::unordered_set<std::array<int, 5>, Arr5Hash> covered_phases;
    covered_phases.reserve(expected_legal_count * 2);
    for (const auto& rep : orbit_reps) {
        if (!is_legal_phase(rep)) {
            std::cerr << "Illegal orbit_rep phase\n";
            return 1;
        }
        for (const auto& h : H_offsets) {
            std::array<int, 5> ph{};
            for (int i = 0; i < 5; ++i) {
                ph[static_cast<size_t>(i)] = (rep[static_cast<size_t>(i)] + h[static_cast<size_t>(i)]) %
                                             anchors[static_cast<size_t>(i)].g;
            }
            if (!is_legal_phase(ph)) {
                std::cerr << "Generated illegal phase in orbit_reps + H_offsets\n";
                return 1;
            }
            if (!covered_phases.insert(ph).second) {
                std::cerr << "Duplicate phase generated in orbit_reps + H_offsets\n";
                return 1;
            }
        }
    }
    if (covered_phases.size() != expected_legal_count) {
        std::cerr << "Phase partition mismatch: covered=" << covered_phases.size()
                  << " expected=" << expected_legal_count << "\n";
        return 1;
    }

    // Optional per-orbit slice weights (erdos203.tier1.cube.v2)
    const bool is_weighted = root.has("orbit_weights");
    int slice_modulus = 3;
    if (root.has("slice_modulus")) {
        slice_modulus = static_cast<int>(root.at("slice_modulus").as_i64());
        if (slice_modulus != 3 && slice_modulus != 4 && slice_modulus != 12) {
            std::cerr << "Unsupported slice_modulus=" << slice_modulus << " (must be 3, 4, or 12)\n";
            return 1;
        }
    }
    const int max_slice_id = slice_modulus * slice_modulus;
    std::vector<OrbitWeights> orbit_weights;
    if (is_weighted) {
        const auto& ow_arr = root.at("orbit_weights").arr;
        if (ow_arr.size() != orbit_reps.size()) {
            std::cerr << "orbit_weights size mismatch\n";
            return 1;
        }
        orbit_weights.reserve(ow_arr.size());
        for (size_t oi = 0; oi < ow_arr.size(); ++oi) {
            const auto& owj = ow_arr[oi];
            OrbitWeights ow;
            const auto& rj = owj.at("rep").arr;
            for (size_t k = 0; k < 5; ++k) ow.rep[k] = static_cast<int>(rj[k].as_i64());
            if (ow.rep != orbit_reps[oi]) {
                std::cerr << "orbit_weights rep mismatch at index " << oi << "\n";
                return 1;
            }
            std::unordered_set<int> slice_seen;
            for (const auto& sj : owj.at("slices").arr) {
                int s = static_cast<int>(sj.as_i64());
                const int min_s = (slice_modulus == 3) ? 1 : 0;
                if (s < min_s || s >= max_slice_id) {
                    std::cerr << "Invalid slice id " << s << " for slice_modulus=" << slice_modulus << "\n";
                    return 1;
                }
                if (slice_modulus % 3 == 0 && ((s / slice_modulus) % 3 == 0) && ((s % slice_modulus) % 3 == 0)) {
                    std::cerr << "Forbidden (0,0) mod 3 slice id " << s << " for slice_modulus=" << slice_modulus << "\n";
                    return 1;
                }
                if (!slice_seen.insert(s).second) {
                    std::cerr << "Duplicate slice id " << s << " at orbit " << oi << "\n";
                    return 1;
                }
                ow.slices.push_back(s);
            }
            u128 wsum = 0;
            for (const auto& wj : owj.at("weights").arr) {
                i128 w = wj.as_i128();
                if (w < 0) {
                    std::cerr << "Negative slice weight at orbit " << oi << "\n";
                    return 1;
                }
                ow.weights.push_back(static_cast<u128>(w));
                wsum += static_cast<u128>(w);
            }
            if (ow.slices.empty() || ow.slices.size() != ow.weights.size()) {
                std::cerr << "slices/weights length mismatch at orbit " << oi << "\n";
                return 1;
            }
            ow.normalizer_sum = static_cast<u128>(owj.at("normalizer_sum").as_i128());
            if (wsum == 0 || wsum != ow.normalizer_sum) {
                std::cerr << "normalizer_sum mismatch at orbit " << oi
                          << ": sum=" << i128_to_string(static_cast<i128>(wsum))
                          << " expected=" << i128_to_string(static_cast<i128>(ow.normalizer_sum)) << "\n";
                return 1;
            }
            if (owj.has("slice_totals_q")) {
                ow.has_totals_q = true;
                for (const auto& tj : owj.at("slice_totals_q").arr) {
                    i128 tv = tj.as_i128();
                    if (tv < 0) {
                        std::cerr << "Negative slice_totals_q at orbit " << oi << "\n";
                        return 1;
                    }
                    ow.totals_q.push_back(static_cast<u128>(tv));
                }
                if (ow.totals_q.size() != ow.slices.size()) {
                    std::cerr << "slice_totals_q length mismatch at orbit " << oi
                              << ": got=" << ow.totals_q.size() << " expected=" << ow.slices.size() << "\n";
                    return 1;
                }
            }
            orbit_weights.push_back(std::move(ow));
        }
    }

    // 2. Independently verify primality + exact joint order for ALL extra primes
    const auto& extra_arr = root.at("extra_primes").arr;
    std::unordered_map<u64, u64> extra_orders;
    extra_orders.reserve(extra_arr.size() * 2 + 16);
    for (const auto& ej : extra_arr) {
        u64 p = ej.at("p").as_u64();
        u64 e = ej.at("e").as_u64();
        if (!extra_orders.emplace(p, e).second) {
            std::cerr << "Duplicate extra prime: " << p << "\n";
            return 1;
        }
        if (!is_prime_u64(p)) {
            std::cerr << "FAILED primality test on extra p=" << p << "\n";
            return 1;
        }
        if (!verify_joint_order(p, e)) {
            std::cerr << "FAILED exact joint order test on extra (p=" << p << ", e=" << e << ")\n";
            return 1;
        }
    }

    // Load real_rows and validate EVERY row + exact (p, e) bijection with extra_primes
    std::vector<RealRow> real_rows;
    real_rows.reserve(root.at("real_rows").arr.size());
    std::unordered_set<u64> real_seen_p;
    real_seen_p.reserve(root.at("real_rows").arr.size() * 2 + 16);
    std::unordered_set<u64> extra_matched;
    extra_matched.reserve(extra_orders.size() * 2 + 16);
    for (const auto& rj : root.at("real_rows").arr) {
        if (rj.at("locked").type != Json::Bool || rj.at("is_extra").type != Json::Bool) {
            std::cerr << "Non-boolean locked/is_extra flag in real_rows\n";
            return 1;
        }
        RealRow r{
            rj.at("p").as_u64(),
            rj.at("e").as_u64(),
            static_cast<int>(rj.at("group").as_i64()),
            static_cast<int>(rj.at("g").as_i64()),
            static_cast<int>(rj.at("a").as_i64()),
            static_cast<int>(rj.at("d").as_i64()),
            rj.at("c_num").as_i128(),
            rj.at("c_den").as_i128(),
            rj.at("locked").b,
            rj.at("is_extra").b
        };
        if (!real_seen_p.insert(r.p).second) {
            std::cerr << "Duplicate real prime in real_rows: " << r.p << "\n";
            return 1;
        }
        if (r.p <= 3 || r.e == 0 || r.e >= r.p || (r.p - 1) % r.e != 0) {
            std::cerr << "Invalid (p, e) in real_rows: p=" << r.p << " e=" << r.e << "\n";
            return 1;
        }
        if (r.g <= 0 || 144 % r.g != 0 || gcd_u128(r.e, 144) % static_cast<u128>(r.g) != 0) {
            std::cerr << "Invalid modulus g=" << r.g << " for (p=" << r.p << ", e=" << r.e << ")\n";
            return 1;
        }
        if (r.a < 0 || r.a >= r.g || r.d < 0 || r.d >= r.g ||
            gcd_u128(static_cast<u128>(r.g), gcd_u128(static_cast<u128>(r.a), static_cast<u128>(r.d))) != 1) {
            std::cerr << "Invalid affine form (g=" << r.g << ", a=" << r.a << ", d=" << r.d << ") for p=" << r.p << "\n";
            return 1;
        }
        const int exp_grp = compute_group(r.e);
        const bool exp_lock = (r.e % 3 == 0) && (((r.p - 1) / r.e) % 3 != 0);
        if (r.group != exp_grp || r.locked != exp_lock || r.c_num <= 0 || r.c_den <= 0) {
            std::cerr << "Row invariant mismatch for p=" << r.p << " e=" << r.e
                      << " group=" << r.group << "/" << exp_grp
                      << " locked=" << r.locked << "/" << exp_lock
                      << " c=" << i128_to_string(r.c_num) << "/" << i128_to_string(r.c_den) << "\n";
            return 1;
        }
        if (!is_prime_u64(r.p)) {
            std::cerr << "FAILED primality test on real row p=" << r.p << "\n";
            return 1;
        }
        if (!verify_joint_order(r.p, r.e)) {
            std::cerr << "FAILED exact joint order test on real row (p=" << r.p << ", e=" << r.e << ")\n";
            return 1;
        }
        if (r.is_extra) {
            auto it = extra_orders.find(r.p);
            if (it == extra_orders.end() || it->second != r.e) {
                std::cerr << "Extra prime/order mismatch in real_rows: (p=" << r.p << ", e=" << r.e << ")"
                          << (it == extra_orders.end() ? " [missing in extra_primes]"
                                                       : (" [expected e=" + std::to_string(it->second) + "]")) << "\n";
                return 1;
            }
            extra_matched.insert(r.p);
        }
        real_rows.push_back(r);
    }
    if (extra_matched.size() != extra_orders.size()) {
        std::cerr << "extra_matched=" << extra_matched.size() << " != extra_primes=" << extra_orders.size() << "\n";
        return 1;
    }
    auto t_primes = clk::now();

    std::vector<SynthRow> synth_rows;
    synth_rows.reserve(root.at("synthetic_rows").arr.size());
    for (const auto& sj : root.at("synthetic_rows").arr) {
        SynthRow s{
            static_cast<int>(sj.at("group").as_i64()),
            static_cast<int>(sj.at("g").as_i64()),
            static_cast<int>(sj.at("a").as_i64()),
            static_cast<int>(sj.at("d").as_i64()),
            sj.at("c_num").as_i128(),
            sj.at("c_den").as_i128()
        };
        if (s.group < 0 || s.group > 2 || s.g <= 0 || s.c_num < 0 || s.c_den <= 0) {
            std::cerr << "Invalid synthetic row\n";
            return 1;
        }
        synth_rows.push_back(s);
    }

    std::cout << "schema=" << schema
              << " mode=" << (is_weighted ? ("weighted_slice_m" + std::to_string(slice_modulus)) : "uniform")
              << " split_oracle=linear_O(N)" << (brute_check ? "+brute_check" : "") << "\n";
    std::cout << "Loaded cert: real_rows=" << real_rows.size()
              << " synthetic_rows=" << synth_rows.size()
              << " extra_primes=" << extra_orders.size() << " (all real+extra Miller-Rabin + exact joint order + (p,e) bijection OK)\n";
    std::cout << "orbits=" << orbit_reps.size() << " H_offsets=" << H_offsets.size()
              << " K=" << i128_to_string(K) << " N=" << N << " (LB=" << (N + 1) << ")\n";

    // 3. Sweep all 16 orbits: rebuild 144x144 grid from scratch, compute caps, run O(N) linear split
    std::vector<std::array<SplitResult, 6>> phase(orbit_reps.size());
    std::vector<std::array<std::vector<i128>, 3>> saved_prefs;
    if (brute_check) saved_prefs.resize(orbit_reps.size());

    std::vector<int> pts_x, pts_y;
    std::vector<int> pts_slice; // index 0..n_slices-1, or -1 if unused
    pts_x.reserve(M * M);
    pts_y.reserve(M * M);
    pts_slice.reserve(M * M);

    std::vector<int> bins;
    bins.reserve(144 * 8);

    std::array<std::vector<i128>, 3> R;
    std::array<std::vector<i128>, 3> pref;
    for (int b = 0; b < 3; ++b) {
        R[b].reserve(real_rows.size() + static_cast<size_t>(N));
        pref[b].resize(static_cast<size_t>(N) + 1);
    }

    std::unordered_map<HitKey, std::pair<u128, u128>, HitKeyHash> mass_cache;
    mass_cache.reserve(1024);

    for (size_t oi = 0; oi < orbit_reps.size(); ++oi) {
        const auto& rep = orbit_reps[oi];
        pts_x.clear();
        pts_y.clear();
        pts_slice.clear();

        std::vector<int> slice_map(static_cast<size_t>(max_slice_id), -1);
        size_t n_slices = 1;
        if (is_weighted) {
            n_slices = orbit_weights[oi].slices.size();
            for (size_t si = 0; si < n_slices; ++si) {
                slice_map[orbit_weights[oi].slices[si]] = static_cast<int>(si);
            }
        }
        std::vector<u128> slice_totals(n_slices, 0);

        for (int x = 0; x < M; ++x) {
            for (int y = 0; y < M; ++y) {
                if ((x % 3 == 0) && (y % 3 == 0)) continue;
                bool ok = true;
                for (int ai = 0; ai < 5; ++ai) {
                    const auto& anc = anchors[ai];
                    if ((anc.a * x + anc.b * y) % anc.g == rep[ai]) {
                        ok = false;
                        break;
                    }
                }
                if (ok) {
                    pts_x.push_back(x);
                    pts_y.push_back(y);
                    if (is_weighted) {
                        int s_id = (x % slice_modulus) * slice_modulus + (y % slice_modulus);
                        int si = slice_map[s_id];
                        pts_slice.push_back(si);
                        if (si >= 0) ++slice_totals[static_cast<size_t>(si)];
                    }
                }
            }
        }

        u128 den_scale = 0;
        std::vector<u128> prim;
        u128 D = 1;
        u128 totalw = 1;
        if (is_weighted) {
            const auto& ow = orbit_weights[oi];
            for (size_t si = 0; si < n_slices; ++si) {
                if (slice_totals[si] == 0) {
                    std::cerr << "Empty slice in orbit " << oi << "\n";
                    return 1;
                }
                const u128 tq_mult = (slice_modulus == 3) ? 12 : 1;
                if (ow.has_totals_q && slice_totals[si] != tq_mult * ow.totals_q[si]) {
                    std::cerr << "Slice total mismatch at orbit " << oi << " slice " << si << "\n";
                    return 1;
                }
            }
            D = 1;
            for (u128 t : slice_totals) D = lcm_u128(D, t);
            totalw = ow.normalizer_sum;
            prim.resize(n_slices);
            for (size_t si = 0; si < n_slices; ++si) {
                prim[si] = (D / slice_totals[si]) * ow.weights[si];
            }
            den_scale = 0; // unused in weighted path
        } else {
            den_scale = static_cast<u128>(pts_x.size());
        }

        mass_cache.clear();
        int ax_mod[144], dy_mod[144];
        auto get_mass = [&](int g, int a, int d, bool locked) -> u128 {
            HitKey key{g, a, d};
            auto it = mass_cache.find(key);
            if (it != mass_cache.end()) {
                return (locked && (g % 3 == 0)) ? it->second.second : it->second.first;
            }
            for (int v = 0; v < M; ++v) {
                ax_mod[v] = (a * v) % g;
                dy_mod[v] = (d * v) % g;
            }
            const size_t npts = pts_x.size();
            u128 mx_all = 0;
            u128 mx_mod3 = 0;
            if (!is_weighted) {
                bins.assign(static_cast<size_t>(g), 0);
                for (size_t p_i = 0; p_i < npts; ++p_i) {
                    int r = ax_mod[pts_x[p_i]] + dy_mod[pts_y[p_i]];
                    if (r >= g) r -= g;
                    bins[static_cast<size_t>(r)] += 1;
                }
                for (int r = 0; r < g; ++r) {
                    u128 v = static_cast<u128>(bins[static_cast<size_t>(r)]);
                    if (v > mx_all) mx_all = v;
                    if (r % 3 == 0 && v > mx_mod3) mx_mod3 = v;
                }
            } else {
                bins.assign(static_cast<size_t>(g) * n_slices, 0);
                for (size_t p_i = 0; p_i < npts; ++p_i) {
                    int si = pts_slice[p_i];
                    if (si >= 0) {
                        int r = ax_mod[pts_x[p_i]] + dy_mod[pts_y[p_i]];
                        if (r >= g) r -= g;
                        bins[static_cast<size_t>(r) * n_slices + static_cast<size_t>(si)] += 1;
                    }
                }
                for (int r = 0; r < g; ++r) {
                    u128 acc = 0;
                    const size_t base_idx = static_cast<size_t>(r) * n_slices;
                    for (size_t si = 0; si < n_slices; ++si) {
                        acc += static_cast<u128>(bins[base_idx + si]) * prim[si];
                    }
                    if (acc > mx_all) mx_all = acc;
                    if (r % 3 == 0 && acc > mx_mod3) mx_mod3 = acc;
                }
            }
            mass_cache.emplace(key, std::make_pair(mx_all, mx_mod3));
            return (locked && (g % 3 == 0)) ? mx_mod3 : mx_all;
        };

        auto row_cap = [&](u128 mass, i128 c_num, i128 c_den) -> i128 {
            if (!is_weighted) {
                return ceil_div_prod3(mass, static_cast<u128>(c_num), static_cast<u128>(K),
                                      den_scale, static_cast<u128>(c_den));
            } else {
                return ceil_div_prod3(mass, static_cast<u128>(c_num), static_cast<u128>(K),
                                      D, static_cast<u128>(c_den) * totalw);
            }
        };

        for (int b = 0; b < 3; ++b) R[b].clear();
        i128 tail[3] = {0, 0, 0};

        for (const auto& row : real_rows) {
            u128 m = get_mass(row.g, row.a, row.d, row.locked);
            R[row.group].push_back(row_cap(m, row.c_num, row.c_den));
        }
        for (const auto& srow : synth_rows) {
            u128 m = get_mass(srow.g, srow.a, srow.d, false);
            i128 v = row_cap(m, srow.c_num, srow.c_den);
            if (v > tail[srow.group]) tail[srow.group] = v;
        }
        for (int b = 0; b < 3; ++b) {
            R[b].insert(R[b].end(), static_cast<size_t>(N), tail[b]);
            std::nth_element(R[b].begin(), R[b].begin() + N, R[b].end(), std::greater<i128>());
            std::sort(R[b].begin(), R[b].begin() + N, std::greater<i128>());
            pref[b][0] = 0;
            for (int t = 0; t < N; ++t) {
                pref[b][static_cast<size_t>(t) + 1] = pref[b][static_cast<size_t>(t)] + R[b][static_cast<size_t>(t)];
            }
            assert_descending_nonneg_prefix(pref[b], N);
        }

        for (int k = 0; k <= 5; ++k) {
            phase[oi][k] = max_split_linear(pref, N - k, K);
        }
        if (brute_check) {
            saved_prefs[oi] = pref;
        }

        const auto& fm = phase[oi][5];
        std::cout << "phase (" << rep[0] << ", " << rep[1] << ", " << rep[2] << ", "
                  << rep[3] << ", " << rep[4] << ") pts=" << pts_x.size()
                  << " full-mask (" << i128_to_string(fm.score)
                  << ", (" << fm.i << ", " << fm.j << ", " << fm.k << "))\n";
    }
    auto t_orbits = clk::now();

    // 4. Sweep all 32 anchor masks
    const i128 K2 = K * K;
    i128 worst_score = -1;
    int worst_mask = -1;
    SplitResult worst_split;
    std::vector<int> worst_phase;

    for (int mask = 0; mask < 32; ++mask) {
        std::vector<int> ids;
        for (int i = 0; i < 5; ++i) {
            if ((mask >> i) & 1) ids.push_back(i);
        }
        int slots = static_cast<int>(ids.size());

        std::map<std::vector<int>, SplitResult> best_part;
        std::vector<int> part(static_cast<size_t>(slots));
        for (size_t oi = 0; oi < orbit_reps.size(); ++oi) {
            const auto& rep = orbit_reps[oi];
            const auto& cand = phase[oi][static_cast<size_t>(slots)];
            for (const auto& h : H_offsets) {
                for (int t = 0; t < slots; ++t) {
                    int idx = ids[static_cast<size_t>(t)];
                    part[static_cast<size_t>(t)] = (rep[static_cast<size_t>(idx)] + h[static_cast<size_t>(idx)]) % anchors[static_cast<size_t>(idx)].g;
                }
                auto it = best_part.find(part);
                if (it == best_part.end()) {
                    best_part.emplace(part, cand);
                } else {
                    if (cand.score < it->second.score ||
                        (cand.score == it->second.score && cand.i < it->second.i)) {
                        it->second = cand;
                    }
                }
            }
        }

        size_t expected_part_count = 1;
        for (int idx : ids) {
            int g = anchors[static_cast<size_t>(idx)].g;
            expected_part_count *= static_cast<size_t>((g % 3 == 0) ? (g / 3) : g);
        }
        if (best_part.size() != expected_part_count) {
            std::cerr << "Partial phase coverage mismatch at mask=" << mask
                      << ": got=" << best_part.size() << " expected=" << expected_part_count << "\n";
            return 1;
        }

        SplitResult mask_worst;
        std::vector<int> mask_phase;
        for (const auto& kv : best_part) {
            if (better_split(kv.second, mask_worst) ||
                (kv.second.score == mask_worst.score && kv.first > mask_phase)) {
                mask_worst = kv.second;
                mask_phase = kv.first;
            }
        }

        if (mask_worst.score >= K2) {
            std::cerr << "FAILED covering bound at mask=" << mask << "\n";
            return 1;
        }
        if (mask_worst.score > worst_score) {
            worst_score = mask_worst.score;
            worst_mask = mask;
            worst_split = mask_worst;
            worst_phase = mask_phase;
        }
    }
    auto t_masks = clk::now();

    // 5. Optional --brute-check: cross-check binding orbit(s) against quadratic brute force
    bool brute_ok = true;
    int brute_checked = 0;
    if (brute_check) {
        int worst_slots = 0;
        for (int i = 0; i < 5; ++i) worst_slots += (worst_mask >> i) & 1;
        for (size_t oi = 0; oi < orbit_reps.size(); ++oi) {
            if (phase[oi][static_cast<size_t>(worst_slots)].score == worst_score) {
                SplitResult bf = max_split_brute(saved_prefs[oi], N - worst_slots, K);
                const auto& lin = phase[oi][static_cast<size_t>(worst_slots)];
                bool eq = (bf.score == lin.score && bf.i == lin.i && bf.j == lin.j && bf.k == lin.k);
                std::cout << "BRUTE_CHECK orbit (" << orbit_reps[oi][0] << ", " << orbit_reps[oi][1] << ", "
                          << orbit_reps[oi][2] << ", " << orbit_reps[oi][3] << ", " << orbit_reps[oi][4]
                          << ") k=" << worst_slots << " linear=(" << i128_to_string(lin.score)
                          << ",(" << lin.i << "," << lin.j << "," << lin.k << ")) brute=("
                          << i128_to_string(bf.score) << ",(" << bf.i << "," << bf.j << "," << bf.k << ")) "
                          << (eq ? "PASS" : "FAIL") << "\n";
                brute_ok = brute_ok && eq;
                ++brute_checked;
            }
        }
    }
    auto t_end = clk::now();

    std::cout << "\n=== VERIFICATION SUMMARY ===\n";
    std::cout << "worst_charge = " << i128_to_string(worst_score) << " / " << i128_to_string(K2) << "\n";
    std::cout << "margin       = " << i128_to_string(K2 - worst_score) << " / " << i128_to_string(K2) << "\n";
    std::cout << "worst_mask   = " << worst_mask << "\n";
    std::cout << "worst_split  = (" << worst_split.i << ", " << worst_split.j << ", " << worst_split.k << ")\n";
    std::cout << "worst_phase  = (";
    for (size_t i = 0; i < worst_phase.size(); ++i) {
        if (i) std::cout << ", ";
        std::cout << worst_phase[i];
    }
    std::cout << ")\n";

    bool phase_match = exp_phase.empty() || (worst_phase == exp_phase);
    bool ok = (worst_score == expected_charge)
           && (worst_mask == exp_mask)
           && (worst_split.i == exp_i && worst_split.j == exp_j && worst_split.k == exp_k)
           && phase_match
           && (worst_score < K2)
           && brute_ok;
    std::cout << "EXACT_MATCH  = " << (ok ? "PASS" : "FAIL") << "\n";
    if (brute_check) {
        std::cout << "BRUTE_CHECK  = " << (brute_ok ? "PASS" : "FAIL") << " (" << brute_checked << " binding orbit(s))\n";
    }

    std::cout << "\n=== TIMING (wall-clock seconds) ===\n";
    std::cout << "parse_json     = " << sec(t_start, t_parsed) << "s\n";
    std::cout << "verify_primes  = " << sec(t_parsed, t_primes) << "s\n";
    std::cout << "orbits_16_lin  = " << sec(t_primes, t_orbits) << "s\n";
    std::cout << "masks_32_proj  = " << sec(t_orbits, t_masks) << "s\n";
    if (brute_check) {
        std::cout << "brute_check    = " << sec(t_masks, t_end) << "s\n";
    }
    std::cout << "TOTAL          = " << sec(t_start, t_end) << "s\n";

    return ok ? 0 : 2;
}
