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
 // Exponentiation using a Mersenne folding identity instead of GMP powm.
 b=1;
 unsigned long h=1;
 while(h<=l/2)h*=2;
 for(;h;h>>=1) {
   b*=b;
   if(l&h)b*=3;
   while(b>a) {
     mpz_class lo=b&a, hi=b>>l;
     b=lo+hi;
   }
 }
 b-=1;
 mpz_gcd(f.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
 if(g!=expected || g!=f)return 1;
 std::cout<<l<<'\t'<<mpz_sizeinbase(g.get_mpz_t(),2)<<'\t'<<"PASS"<<std::endl; ++n;
}
return n==8?0:3;
}
