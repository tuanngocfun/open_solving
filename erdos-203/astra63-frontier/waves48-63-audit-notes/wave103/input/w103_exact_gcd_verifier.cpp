// Wave 103 Exact Full-Integer GCD Verifier (C++17 + GMP).
// Zero warnings under: g++ -O3 -std=c++17 -Wall -Wextra -Werror ... -lgmp
// Checks exact GMP equality prod(p^v) == gcd(2^L - 1, 3^L - 1) and claimed gcd_bit_length.

#include <gmp.h>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>

// Exact Mersenne-modulus reduction: computes x mod (2^L - 1) in place for x >= 0.
static void mod_mersenne(mpz_t x, const mpz_t m, unsigned long L, mpz_t hi, mpz_t lo) {
    while (mpz_sizeinbase(x, 2) > L) {
        mpz_fdiv_q_2exp(hi, x, L);
        mpz_fdiv_r_2exp(lo, x, L);
        mpz_add(x, lo, hi);
    }
    if (mpz_cmp(x, m) >= 0) {
        mpz_sub(x, x, m);
    }
}

// Computes exact 3^L mod (2^L - 1) using binary exponentiation with Mersenne reduction.
static void pow3_mod_mersenne(mpz_t res, unsigned long L, const mpz_t m) {
    mpz_set_ui(res, 1);
    mpz_t base, hi, lo;
    mpz_init_set_ui(base, 3);
    mpz_init(hi);
    mpz_init(lo);

    if (L > 0) {
        unsigned long e = L;
        while (e > 0) {
            if (e & 1UL) {
                mpz_mul(res, res, base);
                mod_mersenne(res, m, L, hi, lo);
            }
            e >>= 1;
            if (e > 0) {
                mpz_mul(base, base, base);
                mod_mersenne(base, m, L, hi, lo);
            }
        }
    }

    mpz_clear(base);
    mpz_clear(hi);
    mpz_clear(lo);
}

// Computes exact G(L) = gcd(2^L - 1, 3^L - 1) using GMP.
static void compute_exact_gcd(mpz_t g, unsigned long L) {
    if (L == 0) {
        mpz_set_ui(g, 0);
        return;
    }
    mpz_t m, r;
    mpz_init(m);
    mpz_set_ui(m, 0);
    mpz_setbit(m, L);
    mpz_sub_ui(m, m, 1); // m = 2^L - 1

    mpz_init(r);
    pow3_mod_mersenne(r, L, m); // r = 3^L mod (2^L - 1)
    if (mpz_cmp_ui(r, 0) == 0) {
        mpz_set(r, m);
    }
    mpz_sub_ui(r, r, 1); // r = (3^L - 1) mod (2^L - 1)

    mpz_gcd(g, m, r);

    mpz_clear(m);
    mpz_clear(r);
}

static bool parse_u64(const std::string& s, unsigned long& out) {
    if (s.empty()) return false;
    for (char c : s) {
        if (c < '0' || c > '9') return false;
    }
    char* end = nullptr;
    unsigned long long val = std::strtoull(s.c_str(), &end, 10);
    if (!end || *end != '\0') return false;
    out = static_cast<unsigned long>(val);
    return true;
}

static void print_json_string(const std::string& s) {
    std::cout << '"';
    for (char c : s) {
        if (c == '"' || c == '\\') std::cout << '\\' << c;
        else if (c == '\n') std::cout << "\\n";
        else std::cout << c;
    }
    std::cout << '"';
}

int verify_record(unsigned long L, long long claimed_bitlen,
                  const std::vector<std::pair<std::string, unsigned long>>& factors) {
    mpz_t g, prod, p, pv, q, rem;
    mpz_init(g);
    mpz_init_set_ui(prod, 1);
    mpz_init(p);
    mpz_init(pv);
    mpz_init(q);
    mpz_init(rem);

    bool parse_ok = true;
    bool dup_prime = false;
    std::unordered_set<std::string> seen_p;
    for (const auto& kv : factors) {
        if (!seen_p.insert(kv.first).second) {
            dup_prime = true;
            break;
        }
        if (mpz_set_str(p, kv.first.c_str(), 10) != 0 || mpz_cmp_ui(p, 2) < 0) {
            parse_ok = false;
            break;
        }
        mpz_pow_ui(pv, p, kv.second);
        mpz_mul(prod, prod, pv);
    }

    if (dup_prime) {
        std::cout << "{\"ok\":false,\"code\":\"W103_GATE_ERR_DUPLICATE_PRIME_IN_ROW\",\"L\":" << L << "}\n";
        mpz_clear(g); mpz_clear(prod); mpz_clear(p); mpz_clear(pv); mpz_clear(q); mpz_clear(rem);
        return 1;
    }
    if (!parse_ok) {
        std::cout << "{\"ok\":false,\"code\":\"W103_GATE_ERR_GCD_FACTOR_PARSE\",\"L\":" << L << "}\n";
        mpz_clear(g); mpz_clear(prod); mpz_clear(p); mpz_clear(pv); mpz_clear(q); mpz_clear(rem);
        return 1;
    }

    compute_exact_gcd(g, L);
    size_t exact_bits = mpz_sizeinbase(g, 2);
    size_t prod_bits = mpz_sizeinbase(prod, 2);
    int cmp = mpz_cmp(prod, g);

    std::string code = "OK";
    bool ok = true;
    std::string cofactor_str = "1";

    if (cmp != 0) {
        ok = false;
        mpz_tdiv_qr(q, rem, g, prod);
        if (mpz_cmp_ui(rem, 0) == 0 && mpz_cmp_ui(q, 1) > 0) {
            code = "W103_GATE_ERR_GCD_OMITTED_PRIME";
            char* cbuf = mpz_get_str(nullptr, 10, q);
            cofactor_str = cbuf;
            std::free(cbuf);
        } else {
            mpz_tdiv_qr(q, rem, prod, g);
            if (mpz_cmp_ui(rem, 0) == 0 && mpz_cmp_ui(q, 1) > 0) {
                code = "W103_GATE_ERR_GCD_EXTRA_FACTOR";
                char* cbuf = mpz_get_str(nullptr, 10, q);
                cofactor_str = cbuf;
                std::free(cbuf);
            } else {
                code = "W103_GATE_ERR_GCD_PRODUCT_MISMATCH";
                cofactor_str = "non_divisible";
            }
        }
    } else if (claimed_bitlen >= 0 && static_cast<size_t>(claimed_bitlen) != exact_bits) {
        ok = false;
        code = "W103_GATE_ERR_GCD_BITLEN_MISMATCH";
    }

    char* gbuf = mpz_get_str(nullptr, 10, g);
    std::cout << "{\"ok\":" << (ok ? "true" : "false")
              << ",\"code\":";
    print_json_string(code);
    std::cout << ",\"L\":" << L
              << ",\"exact_bit_length\":" << exact_bits
              << ",\"product_bit_length\":" << prod_bits
              << ",\"claimed_bit_length\":" << claimed_bitlen
              << ",\"full_integer_equal\":" << (cmp == 0 ? "true" : "false")
              << ",\"cofactor\":";
    print_json_string(cofactor_str);
    std::cout << ",\"gcd_decimal\":";
    print_json_string(gbuf);
    std::cout << "}\n";
    std::free(gbuf);

    mpz_clear(g); mpz_clear(prod); mpz_clear(p); mpz_clear(pv); mpz_clear(q); mpz_clear(rem);
    return ok ? 0 : 1;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " --compute <L> | --verify <L> <claimed_bitlen> <p:v>... | --verify-stdin\n";
        return 2;
    }
    std::string mode = argv[1];
    if (mode == "--compute" && argc == 3) {
        unsigned long L = 0;
        if (!parse_u64(argv[2], L)) {
            std::cerr << "Invalid L\n";
            return 2;
        }
        mpz_t g;
        mpz_init(g);
        compute_exact_gcd(g, L);
        size_t bits = mpz_sizeinbase(g, 2);
        char* gbuf = mpz_get_str(nullptr, 10, g);
        std::cout << "{\"L\":" << L << ",\"exact_bit_length\":" << bits << ",\"gcd_decimal\":\"" << gbuf << "\"}\n";
        std::free(gbuf);
        mpz_clear(g);
        return 0;
    } else if (mode == "--verify" && argc >= 4) {
        unsigned long L = 0;
        if (!parse_u64(argv[2], L)) {
            std::cerr << "Invalid L\n";
            return 2;
        }
        long long claimed_bitlen = std::strtoll(argv[3], nullptr, 10);
        std::vector<std::pair<std::string, unsigned long>> factors;
        for (int i = 4; i < argc; ++i) {
            std::string tok = argv[i];
            size_t colon = tok.find(':');
            if (colon == std::string::npos) {
                std::cerr << "Invalid factor token: " << tok << "\n";
                return 2;
            }
            std::string ps = tok.substr(0, colon);
            std::string vs = tok.substr(colon + 1);
            unsigned long v = 0;
            if (!parse_u64(vs, v) || v == 0) {
                std::cerr << "Invalid exponent: " << vs << "\n";
                return 2;
            }
            factors.emplace_back(ps, v);
        }
        return verify_record(L, claimed_bitlen, factors);
    } else if (mode == "--verify-stdin") {
        std::string line;
        int rc = 0;
        while (std::getline(std::cin, line)) {
            if (line.empty()) continue;
            std::istringstream iss(line);
            unsigned long L = 0;
            long long claimed = -1;
            if (!(iss >> L >> claimed)) {
                std::cout << "{\"ok\":false,\"code\":\"W103_GATE_ERR_GCD_INPUT_PARSE\"}\n";
                rc = 1;
                continue;
            }
            std::vector<std::pair<std::string, unsigned long>> factors;
            std::string tok;
            bool bad = false;
            while (iss >> tok) {
                size_t colon = tok.find(':');
                if (colon == std::string::npos) {
                    bad = true;
                    break;
                }
                unsigned long v = 0;
                if (!parse_u64(tok.substr(colon + 1), v) || v == 0) {
                    bad = true;
                    break;
                }
                factors.emplace_back(tok.substr(0, colon), v);
            }
            if (bad) {
                std::cout << "{\"ok\":false,\"code\":\"W103_GATE_ERR_GCD_INPUT_PARSE\",\"L\":" << L << "}\n";
                rc = 1;
                continue;
            }
            if (verify_record(L, claimed, factors) != 0) rc = 1;
        }
        return rc;
    }
    std::cerr << "Invalid arguments\n";
    return 2;
}
