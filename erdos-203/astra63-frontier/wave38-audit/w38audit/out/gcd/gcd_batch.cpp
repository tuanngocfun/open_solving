// Generate exact gcd(2^e-1,3^e-1) in hex. GMP only accelerates integer arithmetic.
#include <gmpxx.h>
#include <iostream>
int main(){unsigned long e;while(std::cin>>e){if(e==0)return 1;mpz_class x,y,g;mpz_ui_pow_ui(x.get_mpz_t(),2,e);mpz_ui_pow_ui(y.get_mpz_t(),3,e);--x;--y;mpz_gcd(g.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());std::cout<<e<<" "<<g.get_str(16)<<"\n";}}
