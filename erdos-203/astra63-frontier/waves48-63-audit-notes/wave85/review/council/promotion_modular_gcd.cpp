#include <gmpxx.h>
#include <iostream>
int main(int argc,char**argv){
 for(int i=1;i<argc;i++){
  unsigned long L=std::stoul(argv[i]);mpz_class m=1,b=3,r,g;
  mpz_mul_2exp(m.get_mpz_t(),m.get_mpz_t(),L);--m;
  mpz_powm_ui(r.get_mpz_t(),b.get_mpz_t(),L,m.get_mpz_t());--r;
  mpz_gcd(g.get_mpz_t(),m.get_mpz_t(),r.get_mpz_t());
  std::cout << L << '\t' << g.get_str(16) << std::endl;
 }
}
