#include <gmpxx.h>
#include <iostream>
#include <string>
int main(int argc,char**argv) {
 for(int i=1;i<argc;++i) {
 unsigned long L=std::stoul(argv[i]); mpz_class a=0,b=3,z,g;mpz_setbit(a.get_mpz_t(),L);a-=1;
 mpz_powm_ui(z.get_mpz_t(),b.get_mpz_t(),L,a.get_mpz_t());z-=1;
 mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),z.get_mpz_t());
 std::cout<<L<<"\t"<<g.get_str(16)<<"\n";
 }
}
