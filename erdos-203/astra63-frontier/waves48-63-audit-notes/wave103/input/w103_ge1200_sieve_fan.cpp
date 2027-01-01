#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <gmp.h>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

using u64 = uint64_t;
using u128 = __uint128_t;

struct PrimeEntry {
  u64 p;
  u64 ord2;
  u64 ord3;
  u64 joint_ord;
};

struct Bitset {
  std::vector<u64> w;
  size_t nbits = 0;

  Bitset() = default;
  explicit Bitset(size_t n) : w((n + 63) / 64, 0), nbits(n) {}

  void set(size_t idx) { w[idx >> 6] |= (u64{1} << (idx & 63)); }

  size_t popcount() const {
    size_t s = 0;
    for (u64 x : w) s += static_cast<size_t>(__builtin_popcountll(x));
    return s;
  }

  size_t and_popcount(const Bitset& other) const {
    size_t s = 0;
    for (size_t i = 0; i < w.size(); ++i) {
      s += static_cast<size_t>(__builtin_popcountll(w[i] & other.w[i]));
    }
    return s;
  }

  void or_assign(const Bitset& other) {
    for (size_t i = 0; i < w.size(); ++i) w[i] |= other.w[i];
  }

  void reset() { std::fill(w.begin(), w.end(), 0ULL); }
};

static inline u64 mul_mod(u64 a, u64 b, u64 mod) {
  return static_cast<u64>((static_cast<u128>(a) * static_cast<u128>(b)) % mod);
}

static inline u64 pow_mod(u64 base, u64 exp, u64 mod) {
  u64 res = 1 % mod;
  u64 b = base % mod;
  while (exp > 0) {
    if (exp & 1ULL) res = mul_mod(res, b, mod);
    b = mul_mod(b, b, mod);
    exp >>= 1;
  }
  return res;
}

static inline u64 gcd_u64(u64 a, u64 b) {
  while (b != 0) {
    u64 t = a % b;
    a = b;
    b = t;
  }
  return a;
}

static inline u64 lcm_u64(u64 a, u64 b) {
  return (a / gcd_u64(a, b)) * b;
}

static bool is_prime_deterministic(u64 n) {
  if (n < 2) return false;
  if (n == 2 || n == 3) return true;
  if (n % 2 == 0 || n % 3 == 0) return false;
  for (u64 i = 5; i * i <= n; i += 6) {
    if (n % i == 0 || n % (i + 2) == 0) return false;
  }
  return true;
}

static std::vector<u64> build_spf(u64 max_q) {
  std::vector<u64> spf(max_q + 1, 0);
  for (u64 i = 2; i <= max_q; ++i) {
    if (spf[i] == 0) {
      spf[i] = i;
      if (i <= max_q / i) {
        for (u64 j = i * i; j <= max_q; j += i) {
          if (spf[j] == 0) spf[j] = i;
        }
      }
    }
  }
  return spf;
}

static u64 mult_order(u64 a, u64 p, const std::vector<u64>& spf) {
  u64 ord = p - 1;
  u64 x = ord;
  while (x > 1) {
    u64 q = spf[x];
    while (x % q == 0) x /= q;
    while (ord % q == 0 && pow_mod(a, ord / q, p) == 1) {
      ord /= q;
    }
  }
  return ord;
}

static bool gmp_verify_member(u64 p, const mpz_t L) {
  mpz_t base2, base3, modp, r2, r3;
  mpz_init_set_ui(base2, 2);
  mpz_init_set_ui(base3, 3);
  mpz_init_set_ui(modp, p);
  mpz_init(r2);
  mpz_init(r3);
  mpz_powm(r2, base2, L, modp);
  mpz_powm(r3, base3, L, modp);
  bool ok = (mpz_cmp_ui(r2, 1) == 0 && mpz_cmp_ui(r3, 1) == 0);
  mpz_clears(base2, base3, modp, r2, r3, nullptr);
  return ok;
}

static std::vector<std::pair<u64, u64>> load_tsv(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("Cannot open TSV: " + path);
  std::string line;
  if (!std::getline(in, line)) throw std::runtime_error("Empty TSV: " + path);
  std::vector<std::pair<u64, u64>> rows;
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    std::istringstream iss(line);
    u64 p = 0, ord = 0;
    if (!(iss >> p >> ord)) throw std::runtime_error("Bad TSV row: " + line);
    rows.emplace_back(p, ord);
  }
  return rows;
}

struct Fibre {
  size_t size;
  Bitset mask;
};

struct PrimeFibres {
  u64 p;
  u64 joint_ord;
  size_t max_size;
  std::vector<Fibre> fibres;  // sorted descending by size
};

struct Grid {
  std::string name;
  size_t n;
  std::vector<std::pair<u64, u64>> pts;
};

static Grid make_grid_2d(size_t n) {
  u64 side = static_cast<u64>(std::floor(std::sqrt(static_cast<long double>(n)))) + 1;
  while (side * side <= n) ++side;
  while ((side - 1) * (side - 1) > n) --side;
  Grid g;
  g.name = "grid_1x1";
  g.n = n;
  g.pts.reserve(n);
  for (size_t i = 0; i < n; ++i) {
    g.pts.emplace_back(static_cast<u64>(i) / side, static_cast<u64>(i) % side);
  }
  return g;
}

static Grid make_grid_1d_diag(size_t n) {
  Grid g;
  g.name = "diag_1d";
  g.n = n;
  g.pts.reserve(n);
  for (size_t i = 0; i < n; ++i) {
    g.pts.emplace_back(static_cast<u64>(i), static_cast<u64>(i));
  }
  return g;
}

static PrimeFibres build_fibres(const Grid& g, const PrimeEntry& pe) {
  u64 p = pe.p;
  u64 max_a = 0, max_b = 0;
  for (const auto& pt : g.pts) {
    if (pt.first > max_a) max_a = pt.first;
    if (pt.second > max_b) max_b = pt.second;
  }
  std::vector<u64> pow2(max_a + 1, 1);
  std::vector<u64> pow3(max_b + 1, 1);
  for (u64 i = 1; i <= max_a; ++i) pow2[i] = mul_mod(pow2[i - 1], 2, p);
  for (u64 i = 1; i <= max_b; ++i) pow3[i] = mul_mod(pow3[i - 1], 3, p);

  std::unordered_map<u64, Bitset> groups;
  groups.reserve(std::min<size_t>(g.n, static_cast<size_t>(p)));
  for (size_t i = 0; i < g.n; ++i) {
    u64 r = mul_mod(pow2[g.pts[i].first], pow3[g.pts[i].second], p);
    auto it = groups.find(r);
    if (it == groups.end()) {
      Bitset b(g.n);
      b.set(i);
      groups.emplace(r, std::move(b));
    } else {
      it->second.set(i);
    }
  }

  PrimeFibres pf;
  pf.p = p;
  pf.joint_ord = pe.joint_ord;
  pf.fibres.reserve(groups.size());
  size_t total = 0;
  for (auto& kv : groups) {
    size_t sz = kv.second.popcount();
    total += sz;
    pf.fibres.push_back(Fibre{sz, std::move(kv.second)});
  }
  if (total != g.n) throw std::runtime_error("Fibre partition failed");
  std::sort(pf.fibres.begin(), pf.fibres.end(),
            [](const Fibre& a, const Fibre& b) { return a.size > b.size; });
  pf.max_size = pf.fibres[0].size;
  return pf;
}

struct FanResult {
  size_t n;
  size_t pool_size;
  u64 H;
  u64 B_direct;
  int64_t margin;
  double B_over_n;
  u64 center_states;
  u64 maximizing_states;
  size_t singleton_only_count;
  size_t non_singleton_leaf_count;
  size_t worst_U_size;
  u64 worst_leaf_non_singleton_sum;
  u64 worst_singleton_contrib;
  size_t worst_primes_contrib_ge2;
  size_t worst_primes_contrib_1;
  size_t worst_primes_contrib_0;
  double elapsed_s;
  std::vector<std::pair<u64, u64>> top_leaf_primes;  // (contrib, p)
  std::vector<std::pair<std::string, u64>> order_bucket_contrib;
};

static std::string order_bucket(u64 e) {
  if (e <= 100) return "<=100";
  if (e <= 500) return "101..500";
  if (e <= 2000) return "501..2000";
  if (e <= 10000) return "2001..10000";
  if (e <= 100000) return "10001..100000";
  return ">100000";
}

static FanResult run_fan(const Grid& g,
                         const std::vector<PrimeFibres>& all_pf,
                         const std::vector<u64>& centers) {
  auto t0 = std::chrono::steady_clock::now();
  const size_t n = g.n;
  const size_t words = (n + 63) / 64;
  Bitset full(n);
  for (size_t i = 0; i < n; ++i) full.set(i);

  auto is_center = [&](u64 p) {
    return std::find(centers.begin(), centers.end(), p) != centers.end();
  };

  std::vector<const PrimeFibres*> center_pfs;
  center_pfs.reserve(centers.size());
  for (u64 cp : centers) {
    bool found = false;
    for (const auto& pf : all_pf) {
      if (pf.p == cp) {
        center_pfs.push_back(&pf);
        found = true;
        break;
      }
    }
    if (!found) throw std::runtime_error("Center prime not in pool");
  }

  std::vector<const PrimeFibres*> leaf_pfs;
  u64 H = 0;
  size_t singleton_only = 0;
  for (const auto& pf : all_pf) {
    H += pf.max_size;
    if (is_center(pf.p)) continue;
    if (pf.max_size == 1) {
      ++singleton_only;
    } else {
      leaf_pfs.push_back(&pf);
    }
  }

  // Sort non-singleton leaves by max_size descending for cleaner inspection
  std::sort(leaf_pfs.begin(), leaf_pfs.end(),
            [](const PrimeFibres* a, const PrimeFibres* b) {
              if (a->max_size != b->max_size) return a->max_size > b->max_size;
              return a->p < b->p;
            });

  const size_t k = center_pfs.size();
  std::vector<Bitset> union_stack(k + 1, Bitset(n));
  Bitset outside(n);
  u64 B = 0;
  bool B_init = false;
  u64 states = 0;
  u64 worst_states = 0;
  Bitset best_U(n);
  bool have_best_U = false;

  auto dfs = [&](auto&& self, size_t depth) -> void {
    if (depth == k) {
      ++states;
      const Bitset& U = union_stack[k];
      size_t u_sz = 0;
      for (size_t i = 0; i < words; ++i) {
        u64 out_w = full.w[i] & ~U.w[i];
        outside.w[i] = out_w;
        u_sz += static_cast<size_t>(__builtin_popcountll(U.w[i]));
      }
      bool has_out = (u_sz < n);
      u64 val = static_cast<u64>(u_sz) + (has_out ? static_cast<u64>(singleton_only) : 0ULL);
      if (has_out) {
        for (const PrimeFibres* pf : leaf_pfs) {
          size_t best = 0;
          for (const auto& f : pf->fibres) {
            if (f.size <= best) break;
            size_t cnt = f.mask.and_popcount(outside);
            if (cnt > best) best = cnt;
          }
          val += static_cast<u64>(best);
        }
      }
      if (!B_init || val > B) {
        B = val;
        B_init = true;
        worst_states = 1;
        best_U = U;
        have_best_U = true;
      } else if (val == B) {
        ++worst_states;
      }
      return;
    }

    // Choice 0: empty fibre
    union_stack[depth + 1] = union_stack[depth];
    self(self, depth + 1);

    // Non-empty fibres
    for (const auto& f : center_pfs[depth]->fibres) {
      for (size_t i = 0; i < words; ++i) {
        union_stack[depth + 1].w[i] = union_stack[depth].w[i] | f.mask.w[i];
      }
      self(self, depth + 1);
    }
  };

  dfs(dfs, 0);

  // Decompose maximizing state
  FanResult res{};
  res.n = n;
  res.pool_size = all_pf.size();
  res.H = H;
  res.B_direct = B;
  res.margin = static_cast<int64_t>(n) - static_cast<int64_t>(B);
  res.B_over_n = static_cast<double>(B) / static_cast<double>(n);
  res.center_states = states;
  res.maximizing_states = worst_states;
  res.singleton_only_count = singleton_only;
  res.non_singleton_leaf_count = leaf_pfs.size();

  if (have_best_U) {
    for (size_t i = 0; i < words; ++i) outside.w[i] = full.w[i] & ~best_U.w[i];
    res.worst_U_size = best_U.popcount();
    bool has_out = (res.worst_U_size < n);
    res.worst_singleton_contrib = has_out ? static_cast<u64>(singleton_only) : 0ULL;

    std::unordered_map<std::string, u64> bucket_sum;
    bucket_sum["<=100"] = 0;
    bucket_sum["101..500"] = 0;
    bucket_sum["501..2000"] = 0;
    bucket_sum["2001..10000"] = 0;
    bucket_sum["10001..100000"] = 0;
    bucket_sum[">100000"] = 0;

    std::vector<std::pair<u64, u64>> leaf_contribs;
    leaf_contribs.reserve(leaf_pfs.size());

    u64 ns_sum = 0;
    size_t c_ge2 = 0, c_1 = 0, c_0 = 0;
    if (has_out) {
      for (const auto& pf : all_pf) {
        if (is_center(pf.p)) continue;
        if (pf.max_size == 1) {
          ++c_1;
          bucket_sum[order_bucket(pf.joint_ord)] += 1;
        }
      }
      for (const PrimeFibres* pf : leaf_pfs) {
        size_t best = 0;
        for (const auto& f : pf->fibres) {
          if (f.size <= best) break;
          size_t cnt = f.mask.and_popcount(outside);
          if (cnt > best) best = cnt;
        }
        ns_sum += static_cast<u64>(best);
        bucket_sum[order_bucket(pf->joint_ord)] += static_cast<u64>(best);
        leaf_contribs.emplace_back(static_cast<u64>(best), pf->p);
        if (best >= 2) ++c_ge2;
        else if (best == 1) ++c_1;
        else ++c_0;
      }
    } else {
      c_0 = all_pf.size() - centers.size();
    }
    res.worst_leaf_non_singleton_sum = ns_sum;
    res.worst_primes_contrib_ge2 = c_ge2;
    res.worst_primes_contrib_1 = c_1;
    res.worst_primes_contrib_0 = c_0;

    std::sort(leaf_contribs.begin(), leaf_contribs.end(),
              [](const auto& a, const auto& b) {
                if (a.first != b.first) return a.first > b.first;
                return a.second < b.second;
              });
    size_t take = std::min<size_t>(10, leaf_contribs.size());
    res.top_leaf_primes.assign(leaf_contribs.begin(), leaf_contribs.begin() + take);

    for (const char* bk :
         {"<=100", "101..500", "501..2000", "2001..10000", "10001..100000", ">100000"}) {
      res.order_bucket_contrib.emplace_back(bk, bucket_sum[bk]);
    }
  }

  auto t1 = std::chrono::steady_clock::now();
  res.elapsed_s = std::chrono::duration<double>(t1 - t0).count();
  return res;
}

static void print_json_centers(std::ostream& out, const std::vector<u64>& centers) {
  out << "[";
  for (size_t i = 0; i < centers.size(); ++i) {
    if (i > 0) out << ", ";
    out << centers[i];
  }
  out << "]";
}

struct GrowthStats {
  u64 Q;
  size_t count;
  long double sum_inv_pm1;
  long double sum_inv_ep;
  u64 max_p;
};

static std::vector<GrowthStats> compute_growth(const std::vector<PrimeEntry>& pool,
                                               const std::vector<u64>& cutoffs) {
  std::vector<GrowthStats> out;
  out.reserve(cutoffs.size());
  size_t idx = 0;
  long double s_pm1 = 0.0L;
  long double s_ep = 0.0L;
  u64 max_p = 0;
  for (u64 Q : cutoffs) {
    while (idx < pool.size() && pool[idx].p <= Q) {
      s_pm1 += 1.0L / static_cast<long double>(pool[idx].p - 1);
      s_ep += 1.0L / static_cast<long double>(pool[idx].joint_ord);
      max_p = pool[idx].p;
      ++idx;
    }
    out.push_back(GrowthStats{Q, idx, s_pm1, s_ep, max_p});
  }
  return out;
}

}  // namespace

int main() {
  auto global_t0 = std::chrono::steady_clock::now();

  constexpr u64 L_ULTRA = 1057002999212160000ULL;
  constexpr u64 L_LCM31 = 72201776446800ULL;
  constexpr u64 MAX_Q = 5000000ULL;

  // Verify L_LCM31 equals exact lcm(1..31) via GMP
  mpz_t z_lcm31, z_ultra;
  mpz_init_set_ui(z_lcm31, 1);
  for (unsigned long k = 2; k <= 31; ++k) {
    mpz_lcm_ui(z_lcm31, z_lcm31, k);
  }
  if (mpz_cmp_ui(z_lcm31, static_cast<unsigned long>(L_LCM31)) != 0) {
    throw std::runtime_error("L_LCM31 mismatch");
  }
  mpz_init_set_ui(z_ultra, static_cast<unsigned long>(L_ULTRA));

  // Task 1a: Verify /tmp/w103_refs/ultra_hp19_pool.tsv
  auto t_v0 = std::chrono::steady_clock::now();
  auto ref_rows = load_tsv("/tmp/w103_refs/ultra_hp19_pool.tsv");
  auto spf = build_spf(MAX_Q);
  for (const auto& row : ref_rows) {
    u64 p = row.first;
    u64 reported_ord = row.second;
    if (p < 5 || !is_prime_deterministic(p)) {
      throw std::runtime_error("Non-prime in TSV: " + std::to_string(p));
    }
    if (pow_mod(2, L_ULTRA, p) != 1 || pow_mod(3, L_ULTRA, p) != 1) {
      throw std::runtime_error("Period membership failed in TSV: " + std::to_string(p));
    }
    if (!gmp_verify_member(p, z_ultra)) {
      throw std::runtime_error("GMP period membership failed in TSV: " + std::to_string(p));
    }
    u64 o2 = mult_order(2, p, spf);
    u64 o3 = mult_order(3, p, spf);
    u64 ep = lcm_u64(o2, o3);
    if (ep != reported_ord) {
      throw std::runtime_error("Joint order mismatch for p=" + std::to_string(p));
    }
  }
  auto t_v1 = std::chrono::steady_clock::now();
  double verify_tsv_s = std::chrono::duration<double>(t_v1 - t_v0).count();
  std::cerr << "Verified TSV: " << ref_rows.size() << " primes in " << verify_tsv_s << "s\n";

  // Task 1b: Sieve up to 5,000,000 for both L_ULTRA and L_LCM31
  auto t_s0 = std::chrono::steady_clock::now();
  std::vector<PrimeEntry> pool_ultra;
  std::vector<PrimeEntry> pool_lcm31;
  u64 total_primes_ge5 = 0;
  for (u64 p = 5; p <= MAX_Q; p += 2) {
    if (spf[p] != p) continue;
    ++total_primes_ge5;
    bool in_ultra = (pow_mod(2, L_ULTRA, p) == 1 && pow_mod(3, L_ULTRA, p) == 1);
    bool in_lcm31 = (pow_mod(2, L_LCM31, p) == 1 && pow_mod(3, L_LCM31, p) == 1);
    if (in_ultra || in_lcm31) {
      u64 o2 = mult_order(2, p, spf);
      u64 o3 = mult_order(3, p, spf);
      u64 ep = lcm_u64(o2, o3);
      if (in_ultra) pool_ultra.push_back(PrimeEntry{p, o2, o3, ep});
      if (in_lcm31) pool_lcm31.push_back(PrimeEntry{p, o2, o3, ep});
    }
  }
  auto t_s1 = std::chrono::steady_clock::now();
  double sieve_s = std::chrono::duration<double>(t_s1 - t_s0).count();
  std::cerr << "Sieve <= 5M complete in " << sieve_s << "s: total_ge5=" << total_primes_ge5
            << ", ultra=" << pool_ultra.size() << ", lcm31=" << pool_lcm31.size() << "\n";

  // Cross-check <= 1M prefix of pool_ultra against ref_rows
  std::vector<PrimeEntry> pool_ultra_1m;
  for (const auto& pe : pool_ultra) {
    if (pe.p <= 1000000ULL) pool_ultra_1m.push_back(pe);
  }
  if (pool_ultra_1m.size() != ref_rows.size()) {
    throw std::runtime_error("ultra <= 1M count mismatch!");
  }
  for (size_t i = 0; i < ref_rows.size(); ++i) {
    if (pool_ultra_1m[i].p != ref_rows[i].first ||
        pool_ultra_1m[i].joint_ord != ref_rows[i].second) {
      throw std::runtime_error("ultra <= 1M content mismatch at index " + std::to_string(i));
    }
  }

  // Save extended pool TSV
  {
    std::ofstream tsv("/tmp/w103_subagent1/ultra_hp19_pool_5m.tsv");
    tsv << "prime\tord2\tord3\tjoint_order\n";
    for (const auto& pe : pool_ultra) {
      tsv << pe.p << "\t" << pe.ord2 << "\t" << pe.ord3 << "\t" << pe.joint_ord << "\n";
    }
  }

  std::vector<u64> cutoffs = {100000ULL, 500000ULL, 1000000ULL, 2000000ULL, 5000000ULL};
  auto growth_ultra = compute_growth(pool_ultra, cutoffs);
  auto growth_lcm31 = compute_growth(pool_lcm31, cutoffs);

  // Order-class histogram of pool_ultra_1m and pool_ultra (<= 5M)
  auto make_ord_hist = [](const std::vector<PrimeEntry>& pool) {
    std::vector<std::pair<std::string, size_t>> hist = {
        {"<=100", 0}, {"101..500", 0}, {"501..2000", 0},
        {"2001..10000", 0}, {"10001..100000", 0}, {">100000", 0}};
    for (const auto& pe : pool) {
      std::string b = order_bucket(pe.joint_ord);
      for (auto& kv : hist) {
        if (kv.first == b) {
          ++kv.second;
          break;
        }
      }
    }
    return hist;
  };
  auto hist_1m = make_ord_hist(pool_ultra_1m);
  auto hist_5m = make_ord_hist(pool_ultra);

  // Task 2: Exact fan upper-bound evaluations on ultra_hp19 <= 1M (#P = 1,424)
  std::vector<size_t> ns = {420, 840, 1200, 1600, 2000};
  std::vector<std::vector<u64>> center_sets = {
      {5, 7},
      {5, 7, 11},
      {5, 7, 11, 13},
      {5, 7, 31, 43},
  };

  std::ofstream json("/tmp/w103_subagent1/track1_ge1200_pool_analysis.json");
  json << std::setprecision(15);
  json << "{\n";
  json << "  \"meta\": {\n";
  json << "    \"L_ultra_hp19\": \"" << L_ULTRA << "\",\n";
  json << "    \"L_lcm_1_to_31\": \"" << L_LCM31 << "\",\n";
  json << "    \"max_sieve_Q\": " << MAX_Q << ",\n";
  json << "    \"total_primes_5_to_Q\": " << total_primes_ge5 << ",\n";
  json << "    \"tsv_verified_count\": " << ref_rows.size() << ",\n";
  json << "    \"tsv_all_deterministic_prime\": true,\n";
  json << "    \"tsv_all_gmp_powm_verified\": true,\n";
  json << "    \"tsv_all_joint_orders_match\": true,\n";
  json << "    \"verify_tsv_s\": " << verify_tsv_s << ",\n";
  json << "    \"sieve_5m_s\": " << sieve_s << ",\n";
  json << "    \"interpretation_note\": \"#P_L(<=Q) >= 1200 only exceeds the v9 necessary cardinality screen (>=1200 distinct primes above 3). It does NOT refute v9. Truncated sieves p <= Q are strict lower-bound subsets of the full support P_L, NOT the complete pool.\"\n";
  json << "  },\n";

  auto write_growth = [&](const std::string& key, const std::vector<GrowthStats>& gs) {
    json << "  \"" << key << "\": [\n";
    for (size_t i = 0; i < gs.size(); ++i) {
      json << "    {\"Q\": " << gs[i].Q << ", \"count\": " << gs[i].count
           << ", \"max_p\": " << gs[i].max_p
           << ", \"sum_inv_p_minus_1\": " << static_cast<double>(gs[i].sum_inv_pm1)
           << ", \"sum_inv_joint_ord\": " << static_cast<double>(gs[i].sum_inv_ep) << "}";
      if (i + 1 < gs.size()) json << ",";
      json << "\n";
    }
    json << "  ],\n";
  };

  write_growth("growth_ultra_hp19", growth_ultra);
  write_growth("growth_lcm31", growth_lcm31);

  auto write_hist = [&](const std::string& key,
                        const std::vector<std::pair<std::string, size_t>>& h) {
    json << "  \"" << key << "\": {";
    for (size_t i = 0; i < h.size(); ++i) {
      if (i > 0) json << ", ";
      json << "\"" << h[i].first << "\": " << h[i].second;
    }
    json << "},\n";
  };
  write_hist("ultra_1m_order_hist", hist_1m);
  write_hist("ultra_5m_order_hist", hist_5m);

  // Fan runs on ultra_hp19 <= 1M (1,424 primes)
  json << "  \"fan_results_ultra_1m\": [\n";
  bool first_row = true;
  for (int geom = 0; geom < 2; ++geom) {
    for (size_t n : ns) {
      Grid g = (geom == 0) ? make_grid_2d(n) : make_grid_1d_diag(n);
      auto tf0 = std::chrono::steady_clock::now();
      std::vector<PrimeFibres> all_pf;
      all_pf.reserve(pool_ultra_1m.size());
      for (const auto& pe : pool_ultra_1m) {
        all_pf.push_back(build_fibres(g, pe));
      }
      auto tf1 = std::chrono::steady_clock::now();
      std::cerr << "Built fibres for " << g.name << " n=" << n << " in "
                << std::chrono::duration<double>(tf1 - tf0).count() << "s\n";

      for (const auto& centers : center_sets) {
        FanResult r = run_fan(g, all_pf, centers);
        if (!first_row) json << ",\n";
        first_row = false;
        json << "    {\n";
        json << "      \"geometry\": \"" << g.name << "\",\n";
        json << "      \"n\": " << r.n << ",\n";
        json << "      \"pool_size\": " << r.pool_size << ",\n";
        json << "      \"centers\": ";
        print_json_centers(json, centers);
        json << ",\n";
        json << "      \"width\": " << centers.size() << ",\n";
        json << "      \"H\": " << r.H << ",\n";
        json << "      \"B_direct\": " << r.B_direct << ",\n";
        json << "      \"B_over_n\": " << r.B_over_n << ",\n";
        json << "      \"margin\": " << r.margin << ",\n";
        json << "      \"center_states\": " << r.center_states << ",\n";
        json << "      \"maximizing_states\": " << r.maximizing_states << ",\n";
        json << "      \"singleton_only_primes\": " << r.singleton_only_count << ",\n";
        json << "      \"non_singleton_leaf_primes\": " << r.non_singleton_leaf_count << ",\n";
        json << "      \"worst_U_size\": " << r.worst_U_size << ",\n";
        json << "      \"worst_singleton_contrib\": " << r.worst_singleton_contrib << ",\n";
        json << "      \"worst_non_singleton_leaf_contrib\": " << r.worst_leaf_non_singleton_sum << ",\n";
        json << "      \"worst_primes_contrib_ge2\": " << r.worst_primes_contrib_ge2 << ",\n";
        json << "      \"worst_primes_contrib_1\": " << r.worst_primes_contrib_1 << ",\n";
        json << "      \"worst_primes_contrib_0\": " << r.worst_primes_contrib_0 << ",\n";
        json << "      \"elapsed_s\": " << r.elapsed_s << ",\n";
        json << "      \"top_leaf_primes\": [";
        for (size_t i = 0; i < r.top_leaf_primes.size(); ++i) {
          if (i > 0) json << ", ";
          json << "{\"p\": " << r.top_leaf_primes[i].second
               << ", \"contrib\": " << r.top_leaf_primes[i].first << "}";
        }
        json << "],\n";
        json << "      \"order_bucket_contrib\": {";
        for (size_t i = 0; i < r.order_bucket_contrib.size(); ++i) {
          if (i > 0) json << ", ";
          json << "\"" << r.order_bucket_contrib[i].first << "\": "
               << r.order_bucket_contrib[i].second;
        }
        json << "}\n";
        json << "    }";

        std::cerr << g.name << " n=" << n << " width=" << centers.size()
                  << " centers=" << centers[0] << ".." << centers.back()
                  << " H=" << r.H << " B=" << r.B_direct
                  << " B/n=" << std::fixed << std::setprecision(4) << r.B_over_n
                  << " margin=" << r.margin
                  << " sing=" << r.singleton_only_count
                  << " ns_leaf=" << r.non_singleton_leaf_count
                  << " t=" << r.elapsed_s << "s\n";
      }
    }
  }
  json << "\n  ],\n";

  // Also run order-thinning sweep on grid_1x1(2000) and diag_1d(2000) with {5,7,11,13}
  // keeping only primes with joint_order <= E_max (to measure how much thinning is needed for B/n < 1)
  std::vector<u64> e_caps = {100, 200, 300, 500, 750, 1000, 1500, 2000, 5000, 10000};
  json << "  \"order_thinning_sweep_n2000_centers_5_7_11_13\": [\n";
  bool first_th = true;
  for (int geom = 0; geom < 2; ++geom) {
    Grid g = (geom == 0) ? make_grid_2d(2000) : make_grid_1d_diag(2000);
    for (u64 ecap : e_caps) {
      std::vector<PrimeFibres> sub_pf;
      for (const auto& pe : pool_ultra_1m) {
        if (pe.joint_ord <= ecap || pe.p == 5 || pe.p == 7 || pe.p == 11 || pe.p == 13) {
          sub_pf.push_back(build_fibres(g, pe));
        }
      }
      FanResult r = run_fan(g, sub_pf, {5, 7, 11, 13});
      if (!first_th) json << ",\n";
      first_th = false;
      json << "    {\"geometry\": \"" << g.name << "\", \"e_cap\": " << ecap
           << ", \"pool_size\": " << r.pool_size << ", \"H\": " << r.H
           << ", \"B_direct\": " << r.B_direct << ", \"B_over_n\": " << r.B_over_n
           << ", \"margin\": " << r.margin
           << ", \"singleton_only_primes\": " << r.singleton_only_count
           << ", \"non_singleton_leaf_primes\": " << r.non_singleton_leaf_count
           << ", \"elapsed_s\": " << r.elapsed_s << "}";
      std::cerr << "THIN " << g.name << " e_cap=" << ecap << " #P=" << r.pool_size
                << " B=" << r.B_direct << " B/n=" << r.B_over_n
                << " margin=" << r.margin << "\n";
    }
  }
  json << "\n  ],\n";

  auto global_t1 = std::chrono::steady_clock::now();
  double total_s = std::chrono::duration<double>(global_t1 - global_t0).count();
  json << "  \"total_elapsed_s\": " << total_s << "\n";
  json << "}\n";

  mpz_clears(z_lcm31, z_ultra, nullptr);
  std::cerr << "Done in " << total_s << "s\n";
  return 0;
}
