#include <gmpxx.h>
#include <fstream>
#include <iostream>
#include <string>
int main(int argc,char**argv) {
if(argc!=2)return 2;
std::ifstream in(argv[1]); unsigned long l; std::string s;
std::cout << "GMP " << gmp_version << '\n';
int n=0;
while(in>>l>>s) {
 mpz_class a,b,g,f,three(3),expected(s,16);
 mpz_ui_pow_ui(a.get_mpz_t(),2,l); a-=1;
 mpz_ui_pow_ui(b.get_mpz_t(),3,l); b-=1;
 mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
 mpz_powm_ui(b.get_mpz_t(),three.get_mpz_t(),l,a.get_mpz_t()); b-=1;
 mpz_gcd(f.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
 if(g!=expected || g!=f)return 1;
 std::cout<<l<<'\t'<<mpz_sizeinbase(g.get_mpz_t(),2)<<'\t'<<"PASS"<<std::endl; ++n;
}
return n==8?0:3;
}
