#include <gmp.h>
#include <iostream>
#include <string>
#include <chrono>
int main() {
  unsigned long L=0; std::string p10;
  if (!(std::cin>>L>>p10)) return 2;
  mpz_t a,b,g,prod; mpz_inits(a,b,g,prod,nullptr);
  if(mpz_set_str(prod,p10.c_str(),10)!=0) return 2;
  auto start=std::chrono::steady_clock::now();
  mpz_ui_pow_ui(a,2,L); mpz_sub_ui(a,a,1);
  mpz_ui_pow_ui(b,3,L); mpz_sub_ui(b,b,1);
  mpz_gcd(g,a,b);
  bool equal=mpz_cmp(g,prod)==0;
  auto end=std::chrono::steady_clock::now();
  std::cout<<"{\"L\":"<<L<<",\"equal\":"<<(equal?"true":"false")<<",\"actual_bits\":"<<mpz_sizeinbase(g,2)<<",\"elapsed_s\":"<<std::chrono::duration<double>(end-start).count()<<"}\n";
  mpz_clears(a,b,g,prod,nullptr);
  return equal?0:1;
}
