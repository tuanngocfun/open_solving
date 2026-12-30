#include <gmpxx.h>
#include <iostream>
int main(){unsigned long L;while(std::cin>>L) {
 mpz_class x,y,z,g,h,base(3);
 mpz_ui_pow_ui(x.get_mpz_t(),2,L);--x;
 mpz_ui_pow_ui(y.get_mpz_t(),3,L);--y;
 mpz_gcd(g.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());
 mpz_powm_ui(z.get_mpz_t(),base.get_mpz_t(),L,x.get_mpz_t());--z;
 mpz_gcd(h.get_mpz_t(),x.get_mpz_t(),z.get_mpz_t());
 std::cout<<L<<" "<<g.get_str(16)<<" "<<h.get_str(16)<<std::endl;
}}
