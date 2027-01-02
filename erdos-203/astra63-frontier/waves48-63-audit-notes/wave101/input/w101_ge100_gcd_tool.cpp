// Wave 101 GE100 Exact GCD & Prime-Valuation Product Verifier
// Build: g++ -O3 -std=c++17 -Wall -Wextra -Werror w101_ge100_gcd_tool.cpp -o w101_ge100_gcd_tool -lgmp

#include <gmp.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

class Sha256 {
public:
    Sha256() { reset(); }

    void reset() {
        h_ = {0x6a09e667u, 0xbb67ae85u, 0x3c6ef372u, 0xa54ff53au,
              0x510e527fu, 0x9b05688cu, 0x1f83d9abu, 0x5be0cd19u};
        buffer_len_ = 0;
        total_bits_ = 0;
    }

    void update(const uint8_t* data, size_t len) {
        total_bits_ += static_cast<uint64_t>(len) * 8ULL;
        while (len > 0) {
            size_t take = std::min(len, 64 - buffer_len_);
            std::memcpy(buffer_.data() + buffer_len_, data, take);
            buffer_len_ += take;
            data += take;
            len -= take;
            if (buffer_len_ == 64) {
                compress(buffer_.data());
                buffer_len_ = 0;
            }
        }
    }

    void update(const std::string& s) {
        update(reinterpret_cast<const uint8_t*>(s.data()), s.size());
    }

    std::string digest_hex() {
        buffer_[buffer_len_++] = 0x80u;
        if (buffer_len_ > 56) {
            while (buffer_len_ < 64) buffer_[buffer_len_++] = 0x00u;
            compress(buffer_.data());
            buffer_len_ = 0;
        }
        while (buffer_len_ < 56) buffer_[buffer_len_++] = 0x00u;
        for (int i = 7; i >= 0; --i) {
            buffer_[buffer_len_++] = static_cast<uint8_t>((total_bits_ >> (i * 8)) & 0xffu);
        }
        compress(buffer_.data());

        std::ostringstream oss;
        oss << std::hex << std::setfill('0');
        for (uint32_t word : h_) {
            oss << std::setw(8) << word;
        }
        return oss.str();
    }

private:
    static inline uint32_t rotr(uint32_t x, uint32_t n) {
        return (x >> n) | (x << (32u - n));
    }

    void compress(const uint8_t* block) {
        static constexpr std::array<uint32_t, 64> K = {
            0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u,
            0x3956c25bu, 0x59f111f1u, 0x923f82a4u, 0xab1c5ed5u,
            0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u,
            0x72be5d74u, 0x80deb1feu, 0x9bdc06a7u, 0xc19bf174u,
            0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu,
            0x2de92c6fu, 0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau,
            0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u,
            0xc6e00bf3u, 0xd5a79147u, 0x06ca6351u, 0x14292967u,
            0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu, 0x53380d13u,
            0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u,
            0xa2bfe8a1u, 0xa81a664bu, 0xc24b8b70u, 0xc76c51a3u,
            0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u,
            0x19a4c116u, 0x1e376c08u, 0x2748774cu, 0x34b0bcb5u,
            0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu, 0x682e6ff3u,
            0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u,
            0x90befffau, 0xa4506cebu, 0xbef9a3f7u, 0xc67178f2u
        };

        std::array<uint32_t, 64> w{};
        for (size_t i = 0; i < 16; ++i) {
            w[i] = (static_cast<uint32_t>(block[i * 4]) << 24) |
                   (static_cast<uint32_t>(block[i * 4 + 1]) << 16) |
                   (static_cast<uint32_t>(block[i * 4 + 2]) << 8) |
                   static_cast<uint32_t>(block[i * 4 + 3]);
        }
        for (size_t i = 16; i < 64; ++i) {
            uint32_t s0 = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
            uint32_t s1 = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16] + s0 + w[i - 7] + s1;
        }

        uint32_t a = h_[0], b = h_[1], c = h_[2], d = h_[3];
        uint32_t e = h_[4], f = h_[5], g = h_[6], h = h_[7];

        for (size_t i = 0; i < 64; ++i) {
            uint32_t S1 = rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25);
            uint32_t ch = (e & f) ^ ((~e) & g);
            uint32_t temp1 = h + S1 + ch + K[i] + w[i];
            uint32_t S0 = rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22);
            uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
            uint32_t temp2 = S0 + maj;

            h = g;
            g = f;
            f = e;
            e = d + temp1;
            d = c;
            c = b;
            b = a;
            a = temp1 + temp2;
        }

        h_[0] += a; h_[1] += b; h_[2] += c; h_[3] += d;
        h_[4] += e; h_[5] += f; h_[6] += g; h_[7] += h;
    }

    std::array<uint32_t, 8> h_{};
    std::array<uint8_t, 64> buffer_{};
    size_t buffer_len_ = 0;
    uint64_t total_bits_ = 0;
};

std::string mpz_to_lower_hex(const mpz_t x) {
    char* raw = mpz_get_str(nullptr, 16, x);
    std::string out(raw);
    std::free(raw);
    return out;
}

std::string sha256_of_string(const std::string& s) {
    Sha256 h;
    h.update(s);
    return h.digest_hex();
}

void compute_product_range(mpz_t out,
                           const std::vector<std::pair<std::string, unsigned long>>& factors,
                           size_t lo, size_t hi) {
    if (lo == hi) {
        mpz_set_ui(out, 1);
        return;
    }
    if (lo + 1 == hi) {
        mpz_t base;
        mpz_init(base);
        if (mpz_set_str(base, factors[lo].first.c_str(), 10) != 0) {
            std::cerr << "Error: invalid decimal prime: " << factors[lo].first << "\n";
            mpz_clear(base);
            std::exit(2);
        }
        mpz_pow_ui(out, base, factors[lo].second);
        mpz_clear(base);
        return;
    }
    size_t mid = lo + (hi - lo) / 2;
    mpz_t left, right;
    mpz_init(left);
    mpz_init(right);
    compute_product_range(left, factors, lo, mid);
    compute_product_range(right, factors, mid, hi);
    mpz_mul(out, left, right);
    mpz_clear(left);
    mpz_clear(right);
}

void print_usage(const char* prog) {
    std::cerr << "Usage: " << prog << " <L> [--verify <factors_file>] [--dump-hex <file>] [--print-hex]\n"
              << "  factors_file format: one '<prime_dec> <exponent>' per line (comments start with #)\n";
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        print_usage(argv[0]);
        return 1;
    }

    unsigned long L = 0;
    try {
        size_t pos = 0;
        std::string arg1(argv[1]);
        L = std::stoul(arg1, &pos);
        if (pos != arg1.size() || L == 0) {
            throw std::invalid_argument("L must be positive integer");
        }
    } catch (const std::exception& e) {
        std::cerr << "Error parsing L: " << e.what() << "\n";
        return 1;
    }

    std::string verify_file;
    std::string dump_hex_file;
    bool print_hex = false;

    for (int i = 2; i < argc; ++i) {
        std::string flag(argv[i]);
        if (flag == "--verify" && i + 1 < argc) {
            verify_file = argv[++i];
        } else if (flag == "--dump-hex" && i + 1 < argc) {
            dump_hex_file = argv[++i];
        } else if (flag == "--print-hex") {
            print_hex = true;
        } else {
            print_usage(argv[0]);
            return 1;
        }
    }

    auto t0 = std::chrono::steady_clock::now();

    mpz_t a, b, g;
    mpz_init(a);
    mpz_init(b);
    mpz_init(g);

    // a = 2^L - 1
    mpz_set_ui(a, 1);
    mpz_mul_2exp(a, a, L);
    mpz_sub_ui(a, a, 1);

    // b = 3^L - 1
    mpz_ui_pow_ui(b, 3, L);
    mpz_sub_ui(b, b, 1);

    // g = gcd(2^L - 1, 3^L - 1)
    mpz_gcd(g, a, b);

    auto t1 = std::chrono::steady_clock::now();
    double gcd_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

    size_t bit_len = mpz_sizeinbase(g, 2);
    std::string g_hex = mpz_to_lower_hex(g);
    std::string g_sha256 = sha256_of_string(g_hex);

    if (!dump_hex_file.empty()) {
        std::ofstream out(dump_hex_file);
        if (!out) {
            std::cerr << "Error opening dump file: " << dump_hex_file << "\n";
            mpz_clear(a); mpz_clear(b); mpz_clear(g);
            return 2;
        }
        out << g_hex << "\n";
    }

    std::cout << "{\n";
    std::cout << "  \"L\": " << L << ",\n";
    std::cout << "  \"gcd_bit_length\": " << bit_len << ",\n";
    std::cout << "  \"g_hex_length\": " << g_hex.size() << ",\n";
    std::cout << "  \"g_sha256\": \"" << g_sha256 << "\",\n";
    std::cout << "  \"gcd_elapsed_ms\": " << std::fixed << std::setprecision(3) << gcd_ms;
    if (print_hex) {
        std::cout << ",\n  \"g_hex\": \"" << g_hex << "\"";
    }

    int exit_code = 0;
    if (!verify_file.empty()) {
        std::ifstream fin(verify_file);
        if (!fin) {
            std::cerr << "Error opening verify file: " << verify_file << "\n";
            mpz_clear(a); mpz_clear(b); mpz_clear(g);
            return 2;
        }

        std::vector<std::pair<std::string, unsigned long>> factors;
        std::string line;
        while (std::getline(fin, line)) {
            size_t hash_pos = line.find('#');
            if (hash_pos != std::string::npos) line.resize(hash_pos);
            std::istringstream iss(line);
            std::string p_str;
            unsigned long exp_val = 0;
            if (!(iss >> p_str)) continue;
            if (!(iss >> exp_val) || exp_val == 0) {
                std::cerr << "Error: invalid factor line: " << line << "\n";
                mpz_clear(a); mpz_clear(b); mpz_clear(g);
                return 2;
            }
            factors.emplace_back(std::move(p_str), exp_val);
        }

        mpz_t prod;
        mpz_init(prod);
        compute_product_range(prod, factors, 0, factors.size());

        std::string prod_hex = mpz_to_lower_hex(prod);
        std::string prod_sha256 = sha256_of_string(prod_hex);
        bool matches = (mpz_cmp(prod, g) == 0);
        bool divides = (mpz_divisible_p(g, prod) != 0);

        std::cout << ",\n  \"verify\": {\n";
        std::cout << "    \"num_factors\": " << factors.size() << ",\n";
        std::cout << "    \"prod_bit_length\": " << mpz_sizeinbase(prod, 2) << ",\n";
        std::cout << "    \"prod_sha256\": \"" << prod_sha256 << "\",\n";
        std::cout << "    \"product_divides_gcd\": " << (divides ? "true" : "false") << ",\n";
        std::cout << "    \"product_matches_gcd\": " << (matches ? "true" : "false");
        if (!matches && divides) {
            mpz_t cof;
            mpz_init(cof);
            mpz_divexact(cof, g, prod);
            std::string cof_hex = mpz_to_lower_hex(cof);
            std::cout << ",\n    \"cofactor_bit_length\": " << mpz_sizeinbase(cof, 2);
            std::cout << ",\n    \"cofactor_sha256\": \"" << sha256_of_string(cof_hex) << "\"";
            mpz_clear(cof);
        }
        std::cout << "\n  }";

        mpz_clear(prod);
        if (!matches) exit_code = 3;
    }

    std::cout << "\n}\n";

    mpz_clear(a);
    mpz_clear(b);
    mpz_clear(g);
    return exit_code;
}
