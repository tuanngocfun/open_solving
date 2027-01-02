#include <gmpxx.h>
#include <vector>
#include <iostream>
#include <map>
#include <cstdint>
#include <algorithm>
int main(){
 const int M=60000;
 std::vector<std::vector<unsigned long>> old(M+1);
 std::map<unsigned long,int> found;
 mpz_class a=1,b=1,g;
 unsigned long valuations=0;
 size_t maxRaw=0,maxPre=0; int dRaw=0,dPre=0;
 for(int d=1;d<=M;d++){
   a*=2;b*=3;mpz_class aa=a-1,bb=b-1;
   mpz_gcd(g.get_mpz_t(),aa.get_mpz_t(),bb.get_mpz_t());
   size_t len=mpz_sizeinbase(g.get_mpz_t(),2); if(len>maxRaw){maxRaw=len;dRaw=d;}
   for(unsigned long p:old[d]){if(!mpz_divisible_ui_p(g.get_mpz_t(),p)){std::cerr<<"known divisor missing "<<d<<' '<<p<<'\n';return 1;} while(mpz_divisible_ui_p(g.get_mpz_t(),p)){mpz_divexact_ui(g.get_mpz_t(),g.get_mpz_t(),p);valuations++;}}
   len=mpz_sizeinbase(g.get_mpz_t(),2);if(len>maxPre){maxPre=len;dPre=d;}
   // Trial division, every divisor p is prime because smaller already removed.
   if(!g.fits_ulong_p()){std::cerr<<"large residual "<<d<<' '<<g<<'\n';return 2;}
   unsigned long n=g.get_ui();
   for(unsigned long p=2;p<=n/p;p+=(p==2?1:2)) if(n%p==0){
      if(found.count(p)){std::cerr<<"duplicate "<<p<<'\n';return 3;}
      found[p]=d; for(int k=d+d;k<=M;k+=d)old[k].push_back(p);
      while(n%p==0){n/=p;valuations++;}
      std::cout<<p<<' '<<d<<'\n';
   }
   if(n>1){if(found.count(n)){std::cerr<<"duplicate "<<n<<'\n';return 3;}found[n]=d;for(int k=d+d;k<=M;k+=d)old[k].push_back(n);valuations++;std::cout<<n<<' '<<d<<'\n';}
   if(d%5000==0)std::cerr<<"d="<<d<<" count="<<found.size()<<" maxP="<<found.rbegin()->first<<" maxRaw="<<maxRaw<<" at="<<dRaw<<" maxPre="<<maxPre<<" at="<<dPre<<" valuations="<<valuations<<std::endl;
 }
}
