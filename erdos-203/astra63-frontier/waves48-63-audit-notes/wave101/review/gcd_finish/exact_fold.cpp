#include <gmp.h>
#include <iostream>
#include <string>
#include <chrono>
int main() {
  unsigned long L;
  std::string product;
  mpz_t M,B,hi,lo,r,g,expected;
  mpz_inits(M,B,hi,lo,r,g,expected,nullptr);
  while (std::cin >> L >> product) {
    auto t=std::chrono::steady_clock::now();
    if (L==0 || mpz_set_str(expected,product.c_str(),10)!=0) return 2;
    mpz_set_ui(M,1);
    mpz_mul_2exp(M,M,L);
    mpz_sub_ui(M,M,1);
    mpz_ui_pow_ui(B,3,L);
    mpz_sub_ui(B,B,1);
    // 2^L = 1 mod M. Fold upper bits into lower L bits.
    mpz_fdiv_q_2exp(hi,B,L);
    mpz_fdiv_r_2exp(lo,B,L);
    mpz_add(r,hi,lo);
    if (mpz_cmp(r,M)>=0) mpz_sub(r,r,M);
    if (mpz_sgn(r)<0 || mpz_cmp(r,M)>=0) return 3;
    mpz_gcd(g,M,r);
    bool same = mpz_cmp(g,expected)==0;
    double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
    std::cout << "{\"L\":" << L << ",\"matches\":" << (same?"true":"false") << ",\"gcd_bits\":" << mpz_sizeinbase(g,2) << ",\"expected_bits\":" << mpz_sizeinbase(expected,2) << ",\"elapsed_s\":" << elapsed << "}" << std::endl;
    if(!same) { gmp_fprintf(stderr,"Mismatch L=%lu G=%Zd expected=%Zd\n",L,g,expected); return 1; }
  }
  mpz_clears(M,B,hi,lo,r,g,expected,nullptr);
  return 0;
}
