#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>

static bool is_prime(int n) {
    if (n < 2) return false;
    if (n == 2 || n == 3) return true;
    if (n % 2 == 0 || n % 3 == 0) return false;
    for (int i = 5; i * i <= n; i += 6) {
        if (n % i == 0 || n % (i + 2) == 0) return false;
    }
    return true;
}

static int64_t mod_pow(int64_t base, int64_t exp, int64_t mod) {
    int64_t res = 1 % mod;
    base %= mod;
    if (base < 0) base += mod;
    while (exp > 0) {
        if (exp & 1) res = (res * base) % mod;
        base = (base * base) % mod;
        exp >>= 1;
    }
    return res;
}

static int mod_inv(int a, int q) {
    return static_cast<int>(mod_pow(a, q - 2, q));
}

static std::vector<int> quad_roots_interior(int q, int u) {
    // (1-u)^2 c^2 - (1-u)(1+3u) c + 2u^2 == 0 (mod q)
    int64_t one_minus_u = (1 - u + q) % q;
    int64_t A = (one_minus_u * one_minus_u) % q;
    int64_t B = (q - (one_minus_u * ((1 + 3LL * u) % q)) % q) % q;
    int64_t C = (2LL * u % q) * u % q;
    std::vector<int> roots;
    for (int c = 2; c <= q - 3; ++c) {
        int64_t val = (A * c % q * c + B * c + C) % q;
        if (val == 0) roots.push_back(c);
    }
    return roots;
}

struct AOrbit {
    int a0;
    int a1;
    int a2;
};

static std::vector<AOrbit> build_canonical_A_orbits(int q) {
    // Canonical 3-element subsets of F_q under translation and reflection a -> -a.
    // Every orbit contains a representative (0, x, y) with 1 <= x < y <= q-1.
    // Total count for prime q >= 5 is (q-1)(q+1)/12.
    std::vector<AOrbit> orbits;
    orbits.reserve(static_cast<size_t>((q - 1LL) * (q + 1LL) / 12 + 4));

    auto canon = [q](int u, int v, int w) -> std::tuple<int, int, int> {
        std::tuple<int, int, int> best{q, q, q};
        for (int sgn : {1, -1}) {
            int b[3] = {(sgn * u + q) % q, (sgn * v + q) % q, (sgn * w + q) % q};
            for (int k = 0; k < 3; ++k) {
                int s = b[k];
                int c0 = (b[0] - s + q) % q;
                int c1 = (b[1] - s + q) % q;
                int c2 = (b[2] - s + q) % q;
                if (c0 > c1) std::swap(c0, c1);
                if (c1 > c2) std::swap(c1, c2);
                if (c0 > c1) std::swap(c0, c1);
                auto tup = std::make_tuple(c0, c1, c2);
                if (tup < best) best = tup;
            }
        }
        return best;
    };

    for (int x = 1; x < q; ++x) {
        for (int y = x + 1; y < q; ++y) {
            auto rep = canon(0, x, y);
            if (rep == std::make_tuple(0, x, y)) {
                orbits.push_back({0, x, y});
            }
        }
    }
    return orbits;
}

class HopcroftKarp3 {
public:
    explicit HopcroftKarp3(int q_)
        : q(q_),
          deg(static_cast<size_t>(q_)),
          adj(static_cast<size_t>(q_) * 3),
          matchL(static_cast<size_t>(q_)),
          matchR(static_cast<size_t>(q_)),
          dist(static_cast<size_t>(q_)),
          queue(static_cast<size_t>(q_)),
          vis(static_cast<size_t>(q_), 0),
          vis_stamp(0) {}

    bool has_perfect_matching(int t0, int t1, int t2, int a0, int a1, int a2) {
        // Build adjacency list directly into flat ASan-safe buffers.
        // Edges: for c in [0, q-1], for j in {0,1,2}:
        //   if (c - a_j) mod q not in {0, 1}, connect c -> (c + t_j) mod q.
        std::fill(matchL.begin(), matchL.end(), -1);
        std::fill(matchR.begin(), matchR.end(), -1);

        int matching = 0;
        for (int c = 0; c < q; ++c) {
            int d = 0;
            size_t base = static_cast<size_t>(c) * 3;
            int b0 = c - a0; if (b0 < 0) b0 += q;
            if (b0 != 0 && b0 != 1) {
                int r = c + t0; if (r >= q) r -= q;
                adj[base + d++] = r;
            }
            int b1 = c - a1; if (b1 < 0) b1 += q;
            if (b1 != 0 && b1 != 1) {
                int r = c + t1; if (r >= q) r -= q;
                adj[base + d++] = r;
            }
            int b2 = c - a2; if (b2 < 0) b2 += q;
            if (b2 != 0 && b2 != 1) {
                int r = c + t2; if (r >= q) r -= q;
                adj[base + d++] = r;
            }
            deg[static_cast<size_t>(c)] = d;
            // Greedy initial matching pass
            for (int k = 0; k < d; ++k) {
                int r = adj[base + k];
                if (matchR[static_cast<size_t>(r)] == -1) {
                    matchL[static_cast<size_t>(c)] = r;
                    matchR[static_cast<size_t>(r)] = c;
                    ++matching;
                    break;
                }
            }
        }
        if (matching == q) return true;

        // Hopcroft-Karp augmentation
        while (bfs()) {
            ++vis_stamp;
            for (int c = 0; c < q; ++c) {
                if (matchL[static_cast<size_t>(c)] == -1) {
                    if (dfs(c)) {
                        ++matching;
                        if (matching == q) return true;
                    }
                }
            }
        }
        return matching == q;
    }

private:
    bool bfs() {
        int head = 0, tail = 0;
        bool found = false;
        for (int c = 0; c < q; ++c) {
            if (matchL[static_cast<size_t>(c)] == -1) {
                dist[static_cast<size_t>(c)] = 0;
                queue[static_cast<size_t>(tail++)] = c;
            } else {
                dist[static_cast<size_t>(c)] = -1;
            }
        }
        while (head < tail) {
            int c = queue[static_cast<size_t>(head++)];
            int dc = dist[static_cast<size_t>(c)];
            size_t base = static_cast<size_t>(c) * 3;
            int d = deg[static_cast<size_t>(c)];
            for (int k = 0; k < d; ++k) {
                int r = adj[base + k];
                int c2 = matchR[static_cast<size_t>(r)];
                if (c2 == -1) {
                    found = true;
                } else if (dist[static_cast<size_t>(c2)] == -1) {
                    dist[static_cast<size_t>(c2)] = dc + 1;
                    queue[static_cast<size_t>(tail++)] = c2;
                }
            }
        }
        return found;
    }

    bool dfs(int c) {
        size_t base = static_cast<size_t>(c) * 3;
        int d = deg[static_cast<size_t>(c)];
        int dc = dist[static_cast<size_t>(c)];
        for (int k = 0; k < d; ++k) {
            int r = adj[base + k];
            int c2 = matchR[static_cast<size_t>(r)];
            if (c2 == -1 || (dist[static_cast<size_t>(c2)] == dc + 1 &&
                             vis[static_cast<size_t>(c2)] != vis_stamp &&
                             dfs(c2))) {
                matchL[static_cast<size_t>(c)] = r;
                matchR[static_cast<size_t>(r)] = c;
                return true;
            }
        }
        vis[static_cast<size_t>(c)] = vis_stamp;
        return false;
    }

    int q;
    std::vector<int> deg;
    std::vector<int> adj;
    std::vector<int> matchL;
    std::vector<int> matchR;
    std::vector<int> dist;
    std::vector<int> queue;
    std::vector<int> vis;
    int vis_stamp;
};

static bool parse_positive_int(const char* s, int& out) {
    if (!s || *s == '\0') return false;
    char* end = nullptr;
    long v = std::strtol(s, &end, 10);
    if (*end != '\0' || v < 5 || v > 100000) return false;
    out = static_cast<int>(v);
    return true;
}

int main(int argc, char** argv) {
    int q_lo = 5, q_hi = 19;
    if (argc == 1) {
        // Safe default (fixes Wave 106 empty-CLI-arg bug)
    } else if (argc == 2) {
        if (!parse_positive_int(argv[1], q_lo)) {
            std::cerr << "Invalid prime bound: '" << argv[1] << "'\n";
            return 2;
        }
        q_hi = q_lo;
    } else if (argc == 3) {
        if (!parse_positive_int(argv[1], q_lo) || !parse_positive_int(argv[2], q_hi) || q_lo > q_hi) {
            std::cerr << "Usage: " << argv[0] << " [q_lo] [q_hi]  (5 <= q_lo <= q_hi)\n";
            return 2;
        }
    } else {
        std::cerr << "Usage: " << argv[0] << " [q_lo] [q_hi]\n";
        return 2;
    }

    auto t_start = std::chrono::steady_clock::now();
    int total_primes = 0;
    int64_t total_slope_orbits = 0;
    int64_t total_passing_slopes = 0;
    int64_t total_graphs = 0;
    int64_t hits_23_32 = 0;
    int64_t hits_other = 0;

    for (int q = q_lo; q <= q_hi; ++q) {
        if (!is_prime(q)) continue;
        ++total_primes;
        auto orbits = build_canonical_A_orbits(q);
        int64_t expected_orbits = (static_cast<int64_t>(q - 1) * (q + 1)) / 12;
        if (static_cast<int64_t>(orbits.size()) != expected_orbits) {
            std::cerr << "Orbit count mismatch at q=" << q
                      << ": got " << orbits.size() << " expected " << expected_orbits << "\n";
            return 3;
        }

        int m_23 = static_cast<int>((2LL * mod_inv(3, q)) % q);
        int m_32 = static_cast<int>((3LL * mod_inv(2, q)) % q);
        HopcroftKarp3 hk(q);

        int passing_slopes_q = 0;
        int slope_orbits_q = 0;
        int hits_q_23_32 = 0;
        int hits_q_other = 0;

        for (int m = 2; m <= q - 2; ++m) {
            int u = mod_inv(m, q);
            if (m > u) continue; // balanced slope orbit {m, m^-1}
            ++slope_orbits_q;
            auto roots = quad_roots_interior(q, u);
            if (roots.empty()) continue;
            ++passing_slopes_q;

            int alpha = (u - 1 + q) % q;
            bool is_known = (m == m_23 || m == m_32);
            for (const auto& A : orbits) {
                int t0 = static_cast<int>((static_cast<int64_t>(alpha) * A.a0) % q);
                int t1 = static_cast<int>((static_cast<int64_t>(alpha) * A.a1) % q);
                int t2 = static_cast<int>((static_cast<int64_t>(alpha) * A.a2) % q);
                ++total_graphs;
                if (!hk.has_perfect_matching(t0, t1, t2, A.a0, A.a1, A.a2)) {
                    if (is_known) {
                        ++hits_q_23_32;
                    } else {
                        ++hits_q_other;
                        std::cout << "NON_TRIVIAL_HIT q=" << q << " m=" << m
                                  << " A={" << A.a0 << "," << A.a1 << "," << A.a2 << "}\n";
                    }
                }
            }
        }
        total_slope_orbits += slope_orbits_q;
        total_passing_slopes += passing_slopes_q;
        hits_23_32 += hits_q_23_32;
        hits_other += hits_q_other;

        std::cout << "q=" << q
                  << " orbits=" << orbits.size()
                  << " slope_orbits=" << slope_orbits_q
                  << " passing=" << passing_slopes_q
                  << " graphs=" << (static_cast<int64_t>(passing_slopes_q) * static_cast<int64_t>(orbits.size()))
                  << " hits_23_32=" << hits_q_23_32
                  << " hits_other=" << hits_q_other
                  << "\n";
    }

    auto t_end = std::chrono::steady_clock::now();
    double elapsed = std::chrono::duration<double>(t_end - t_start).count();
    std::cout << std::fixed << std::setprecision(2)
              << "SUMMARY primes=" << total_primes
              << " range=" << q_lo << ".." << q_hi
              << " slope_orbits=" << total_slope_orbits
              << " passing_slopes=" << total_passing_slopes
              << " graphs=" << total_graphs
              << " hits_23_32=" << hits_23_32
              << " hits_other=" << hits_other
              << " elapsed_s=" << elapsed << "\n";
    return hits_other == 0 ? 0 : 1;
}
