#include <gmpxx.h>
#include <iostream>
int main(){unsigned long L;while(std::cin>>L){mpz_class x,y,g;mpz_ui_pow_ui(x.get_mpz_t(),2,L);mpz_ui_pow_ui(y.get_mpz_t(),3,L);x-=1;y-=1;mpz_gcd(g.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());std::cout<<L<<" "<<g.get_str(16)<<std::endl;}}
