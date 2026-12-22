#include <gmpxx.h>
#include <atomic>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

struct Job {
  unsigned long e;
  std::vector<mpz_class> ps;
};

struct CheckResult {
  bool ok;
  bool has_prime_square;
  unsigned long e;
  size_t rem_bits;
};

static inline CheckResult check_one(Job const& j) {
  unsigned long e = j.e;
  mpz_class m, u, v, r, t;
  mpz_class two = 2, three = 3;

  // m = 2^e - 1
  mpz_set_ui(m.get_mpz_t(), 1);
  mpz_mul_2exp(m.get_mpz_t(), m.get_mpz_t(), e);
  mpz_sub_ui(m.get_mpz_t(), m.get_mpz_t(), 1);

  // u = 3^e - 1; r = gcd(2^e - 1, 3^e - 1)
  mpz_ui_pow_ui(u.get_mpz_t(), 3, e);
  mpz_sub_ui(u.get_mpz_t(), u.get_mpz_t(), 1);
  mpz_gcd(r.get_mpz_t(), m.get_mpz_t(), u.get_mpz_t());

  // Distinct prime divisors of e
  unsigned long n = e;
  std::vector<unsigned long> divisors;
  for (unsigned long q = 2; q * q <= n; ++q) {
    if (n % q) continue;
    divisors.push_back(q);
    while (n % q == 0) n /= q;
  }
  if (n > 1) divisors.push_back(n);

  // Exact removal of all prime factors of strictly smaller joint order:
  // gcd(r, 2^(e/q)-1) == gcd(r, (2^(e/q) mod r)-1)
  for (unsigned long q : divisors) {
    if (r == 1) break;
    unsigned long d = e / q;
    while (r > 1) {
      mpz_powm_ui(u.get_mpz_t(), two.get_mpz_t(), d, r.get_mpz_t());
      mpz_sub_ui(u.get_mpz_t(), u.get_mpz_t(), 1);
      mpz_gcd(t.get_mpz_t(), r.get_mpz_t(), u.get_mpz_t());
      if (t == 1) break;
      mpz_powm_ui(v.get_mpz_t(), three.get_mpz_t(), d, t.get_mpz_t());
      mpz_sub_ui(v.get_mpz_t(), v.get_mpz_t(), 1);
      mpz_gcd(t.get_mpz_t(), t.get_mpz_t(), v.get_mpz_t());
      if (t == 1) break;
      mpz_divexact(r.get_mpz_t(), r.get_mpz_t(), t.get_mpz_t());
    }
  }

  bool has_sq = false;
  for (auto const& p : j.ps) {
    if (!mpz_divisible_p(r.get_mpz_t(), p.get_mpz_t())) {
      return {false, has_sq, e, mpz_sizeinbase(r.get_mpz_t(), 2)};
    }
    mpz_divexact(r.get_mpz_t(), r.get_mpz_t(), p.get_mpz_t());
    while (mpz_divisible_p(r.get_mpz_t(), p.get_mpz_t())) {
      has_sq = true;
      mpz_divexact(r.get_mpz_t(), r.get_mpz_t(), p.get_mpz_t());
    }
  }
  if (r != 1) {
    return {false, has_sq, e, mpz_sizeinbase(r.get_mpz_t(), 2)};
  }
  return {true, has_sq, e, 0};
}

int main(int argc, char** argv) {
  if (argc < 2 || argc > 3) return 2;
  int nthreads = 2;
  if (argc == 3) nthreads = std::atoi(argv[2]);
  if (nthreads < 1) nthreads = 1;

  std::ifstream in(argv[1]);
  if (!in) return 2;
  std::vector<Job> jobs;
  unsigned long e;
  int k;
  while (in >> e >> k) {
    if (e < 1 || k < 0) return 2;
    Job j;
    j.e = e;
    j.ps.reserve(k);
    for (int i = 0; i < k; ++i) {
      std::string s;
      if (!(in >> s)) return 2;
      mpz_class p(s, 10);
      if (p < 2) return 2;
      j.ps.push_back(std::move(p));
    }
    jobs.push_back(std::move(j));
  }
  if (!in.eof()) return 2;

  std::atomic<size_t> count{0};
  std::atomic<size_t> failures{0};
  std::atomic<size_t> sq_orders{0};
  #pragma omp parallel for schedule(dynamic, 32) num_threads(nthreads)
  for (long long i = 0; i < (long long)jobs.size(); ++i) {
    CheckResult res = check_one(jobs[i]);
    if (!res.ok) {
      ++failures;
      #pragma omp critical
      std::cerr << "FAIL cofactor e=" << res.e << " rem_bits=" << res.rem_bits << "\n";
    }
    if (res.has_prime_square) ++sq_orders;
    size_t c = ++count;
    if (c % 5000 == 0) {
      #pragma omp critical
      std::cout << "cofactors " << c << std::endl;
    }
  }
  std::cout << "prime_square_orders " << sq_orders << "\n";
  if (failures) {
    std::cout << "FAIL " << failures << " / " << count << " primitive gcd cofactors\n";
    return 1;
  }
  std::cout << "PASS " << count << " primitive gcd cofactors\n";
  return 0;
}
