#include <gmpxx.h>
#include <vector>
#include <fstream>
#include <iostream>
#include <stdexcept>
int main(int argc,char**argv){
 if(argc!=2)return 2;
 const int cap=60000;
 std::vector<std::vector<unsigned long>> per(cap+1);
 std::ifstream s(argv[1]); unsigned long p; int e; size_t n=0;
 while(s>>p>>e){if(e<1||e>cap)throw std::runtime_error("bad e"); for(int d=e;d<=cap;d+=e)per[d].push_back(p);++n;}
 if(!s.eof()||n!=9299)return 2;
 mpz_class x=1,y=1,g,z;
 size_t vals=0;
 for(int d=1;d<=cap;++d){
   x*=2;y*=3;
   mpz_class a=x-1,b=y-1;
   mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
   for(auto p:per[d]){if(!mpz_divisible_ui_p(g.get_mpz_t(),p)){std::cerr<<"nondivisor "<<d<<" "<<p<<"\n";return 3;}
      ++vals;while(mpz_divisible_ui_p(g.get_mpz_t(),p))mpz_divexact_ui(g.get_mpz_t(),g.get_mpz_t(),p);}
   if(g!=1){std::cerr<<"residual "<<d<<" "<<g<<"\n";return 4;}
 }
 std::cout<<"PASS "<<cap<<" complete GCD residuals; "<<n<<" primes; "<<vals<<" distinct (d,p) valuations\n";
}
