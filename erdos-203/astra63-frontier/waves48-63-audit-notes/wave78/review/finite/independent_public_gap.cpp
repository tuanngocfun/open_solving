#include <gmpxx.h>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using U=unsigned long;
const U cutoff=22000000;
std::vector<U> primes() {
  std::vector<bool> sieve(cutoff+1,true);
  sieve[0]=sieve[1]=false;
  for(U d=2;d*d<=cutoff;++d) if(sieve[d])
    for(U k=d*d;k<=cutoff;k+=d) sieve[k]=false;
  std::vector<U> p;
  for(U d=5;d<=cutoff;d+=2) if(sieve[d]) p.push_back(d);
  return p;
}
std::vector<U> prime_factors(U n) {
  std::vector<U> p;
  for(U d=2;d<=n/d;++d) if(n%d==0) {
    p.push_back(d); do {n/=d;} while(n%d==0);
  }
  if(n>1) p.push_back(n);
  return p;
}
U powm(U a,U n,U p) {
  U r=1;
  for(;n;n>>=1,a=(a*a)%p) if(n&1) r=(r*a)%p;
  return r;
}
U joint(U p,U L) {
  U e=std::gcd(p-1,L);
  if(powm(2,e,p)!=1||powm(3,e,p)!=1) throw std::runtime_error("joint order not dividing gcd");
  for(U d:prime_factors(e)) while(e%d==0&&powm(2,e/d,p)==1&&powm(3,e/d,p)==1) e/=d;
  if(L%e) throw std::runtime_error("e not dividing period");
  return e;
}
mpz_class full_gcd(U L){
  mpz_class a,b,g;
  mpz_ui_pow_ui(a.get_mpz_t(),2,L);
  mpz_ui_pow_ui(b.get_mpz_t(),3,L);
  --a;--b;
  mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
  return g;
}
int main(int argc,char**argv){
  auto ps=primes();
  if(argc<2) return 2;
  for(int i=1;i<argc;++i) {
    U L=std::stoul(argv[i]); auto G=full_gcd(L); auto H=G;
    U count=0,bins=0; mpq_class charge(0);
    for(U p:ps) {
      if(H==1) break;
      if(!mpz_divisible_ui_p(H.get_mpz_t(),p)) continue;
      charge+=mpq_class(1,joint(p,L)); ++count;
      do{ H/=p; }while(mpz_divisible_ui_p(H.get_mpz_t(),p));
    }
    for(U d=1;d<=L/d;++d) if(L%d==0) bins+=d*d==L?1:2;
    charge.canonicalize(); mpq_class margin=1-charge; margin.canonicalize();
    std::cout<<L<<"\t"<<mpz_sizeinbase(G.get_mpz_t(),2)<<"\t"<<bins<<"\t"<<count<<"\t"<<H<<"\t"<<charge<<"\t"<<margin<<"\t"<<(H==1&&charge<1?"CLOSED":"UNRESOLVED")<<std::endl;
  }
}
