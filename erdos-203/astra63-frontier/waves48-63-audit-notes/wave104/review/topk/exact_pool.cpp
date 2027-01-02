#include <gmp.h>
#include <iostream>
int main(){ unsigned long L,p; int n; while(std::cin>>L>>n){mpz_t a,b,g,r; mpz_inits(a,b,g,r,nullptr); mpz_ui_pow_ui(a,2,L);mpz_ui_pow_ui(b,3,L);mpz_sub_ui(a,a,1);mpz_sub_ui(b,b,1);mpz_gcd(g,a,b);std::cout<<L<<" "<<mpz_sizeinbase(g,2);for(int i=0;i<n;i++){std::cin>>p;mpz_set_ui(a,p);auto v=mpz_remove(r,g,a);mpz_set(g,r);std::cout<<" "<<p<<":"<<v;} std::cout<<" residual="<<mpz_get_str(nullptr,10,g)<<std::endl;mpz_clears(a,b,g,r,nullptr);}}
