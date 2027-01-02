#include <gmpxx.h>
#include <vector>
#include <fstream>
#include <iostream>
#include <algorithm>
int main(){
 constexpr int N=35000;
 std::vector<std::vector<unsigned long>> divs(N+1);
 std::ifstream in("pool.tsv");
 unsigned long p; int e,rows=0;
 while(in>>p>>e){if(e<1||e>N)return 2;rows++;for(int d=e;d<=N;d+=e)divs[d].push_back(p);}
 if(rows!=5713)return 3;
 mpz_class a=1,b=1,g; size_t maxbits=0;unsigned long factors=0;
 for(int d=1;d<=N;d++){
  a*=2;b*=3;
  mpz_class aa=a-1,bb=b-1;
  mpz_gcd(g.get_mpz_t(),aa.get_mpz_t(),bb.get_mpz_t());
  maxbits=std::max(maxbits,mpz_sizeinbase(g.get_mpz_t(),2));
  for(auto r:divs[d]){
   if(!mpz_divisible_ui_p(g.get_mpz_t(),r)){std::cerr<<"missing factor "<<d<<" "<<r<<"\n";return 4;}
   do{mpz_divexact_ui(g.get_mpz_t(),g.get_mpz_t(),r);factors++;}while(mpz_divisible_ui_p(g.get_mpz_t(),r));
  }
  if(g!=1){std::cerr<<"residual "<<d<<" "<<g<<"\n";return 5;}
 }
 std::cout<<"{\"gcds\":"<<N<<",\"max_g_bits\":"<<maxbits<<",\"unit_residuals\":"<<N<<",\"prime_factor_valuations\":"<<factors<<"}\n";
}
