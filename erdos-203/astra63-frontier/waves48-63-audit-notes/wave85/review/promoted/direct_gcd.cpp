#include <gmpxx.h>
#include <iostream>
int main(int argc,char**argv){for(int i=1;i<argc;i++){unsigned long l=std::stoul(argv[i]);mpz_class a,b,g;mpz_ui_pow_ui(a.get_mpz_t(),2,l);--a;mpz_ui_pow_ui(b.get_mpz_t(),3,l);--b;mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());std::cout<<l<<'\t'<<g.get_str(16)<<std::endl;}}
