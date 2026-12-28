// Exact full-power GMP census, independent of the Python modular-power method.
// Outputs one integer capacity per (q,k), using all distinct proper-order
// prime divisors stripped by a prime-divisor quotient criterion.
#include <gmpxx.h>
#include <array>
#include <iostream>
#include <cstdint>
#include <cstdlib>
#include <numeric>
#include <stdexcept>
#include <vector>
using U=unsigned long;
static mpz_class gcdz(const mpz_class&a,const mpz_class&b){mpz_class g; mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());return g;}
static mpz_class G(U e){mpz_class a,b;mpz_ui_pow_ui(a.get_mpz_t(),2,e);mpz_ui_pow_ui(b.get_mpz_t(),3,e);return gcdz(a-1,b-1);}
static std::vector<U> pf(U e){std::vector<U> r;for(U p=2;p<=e/p;++p)if(e%p==0){r.push_back(p);while(e%p==0)e/=p;}if(e>1)r.push_back(e);return r;}
static bool prime(U p){if(p<2)return false; if(p%2==0)return p==2;for(U d=3;d<=p/d;d+=2)if(p%d==0)return false;return true;}
static mpz_class primitive(U e){auto g=G(e);for(U r:pf(e)){if(g==1)break;auto h=gcdz(g,G(e/r));while(h>1){g/=h;h=gcdz(g,h);}}return g;}
static U capacity(U e,const mpz_class&g){
  U step=std::lcm(e,U(2)), j=1,c=0;
  mpz_class prod=1;
  while(prod*(1+step*j)<=g){
    if(prime(1+step*j)){prod*=1+step*j;++c;}
    ++j;
  }
  if(!(prod<=g && g<prod*(1+step*j)))throw std::runtime_error("bad cap bracket");
  return c;
}
int main(int argc,char**argv){
  if(argc!=2)return 2;
  U w=std::strtoul(argv[1],nullptr,10);if(w==0||w>4096)return 2;
  std::array<U,6> qs{5,7,11,13,17,19}, ts{13,18,25,59,42,41};
  for(size_t i=0;i<qs.size();++i){
    U q=qs[i],t=ts[i];
    for(U k=t;k<t+w;++k){
      U e=q*q*k;auto g=primitive(e);
      std::cout<<q<<" "<<k<<" "<<capacity(e,g)<<" "<<(g>1?1:0)<<"\n";
    }
    std::cout.flush();
  }
}
