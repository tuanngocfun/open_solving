#include <gmpxx.h>
#include <iostream>
#include <vector>
#include <cstdint>
#include <stdexcept>
int main(int argc,char** argv){
  const unsigned upper=22000000;
  std::vector<bool> sieve(upper+1,true);
  sieve[0]=sieve[1]=false;
  std::vector<unsigned> primes;
  for(unsigned n=2;n<=upper;++n) if(sieve[n]){
    primes.push_back(n);
    if(uint64_t(n)*n<=upper) for(unsigned j=n*n;j<=upper;j+=n) sieve[j]=false;
  }
  for(int i=1;i<argc;++i){
    const unsigned long L=std::stoul(argv[i]);
    mpz_class a,b,g,r;
    mpz_ui_pow_ui(a.get_mpz_t(),2,L); --a;
    mpz_ui_pow_ui(b.get_mpz_t(),3,L); --b;
    mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
    r=g;
    std::cout<<"G\t"<<L<<'\t'<<g.get_str(16)<<'\n';
    for(unsigned p:primes){
      unsigned v=0;
      while(mpz_divisible_ui_p(r.get_mpz_t(),p)){
        mpz_divexact_ui(r.get_mpz_t(),r.get_mpz_t(),p); ++v;
      }
      if(v) std::cout<<"P\t"<<L<<'\t'<<p<<'\t'<<v<<'\n';
      if(r==1)break;
    }
    std::cout<<"R\t"<<L<<'\t'<<r.get_str(16)<<std::endl;
  }
}
