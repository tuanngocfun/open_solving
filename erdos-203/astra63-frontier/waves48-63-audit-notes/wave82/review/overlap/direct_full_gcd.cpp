#include <gmpxx.h>
#include <iostream>
#include <string>
#include <stdexcept>
int main(int argc,char** argv) {
    if(argc!=2) return 2;
    unsigned long L=std::stoul(argv[1]);
    if(!L) return 2;
    mpz_class a,b,g;
    mpz_ui_pow_ui(a.get_mpz_t(),2,L); --a;
    mpz_ui_pow_ui(b.get_mpz_t(),3,L); --b;
    mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
    std::cout<<L<<" "<<g.get_str(16)<<"\n";
}
