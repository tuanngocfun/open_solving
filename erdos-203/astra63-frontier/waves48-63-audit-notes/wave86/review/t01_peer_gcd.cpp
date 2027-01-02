#include <gmpxx.h>
#include <iostream>
#include <vector>
#include <cstdint>
int main(int argc,char**argv){
    const unsigned limit=22000000;
    std::vector<bool> composite(limit+1);
    std::vector<unsigned> ps;
    for(unsigned p=2;p<=limit;++p) if(!composite[p]){
      ps.push_back(p);
      if(uint64_t(p)*p<=limit) for(unsigned k=p*p;k<=limit;k+=p) composite[k]=true;
    }
    for(int i=1;i<argc;++i){
      unsigned long L=std::stoul(argv[i]);mpz_class a=1,b=1,g,r;
      // Direct powering, then exact Euclidean GCD; no census input.
      mpz_mul_2exp(a.get_mpz_t(),a.get_mpz_t(),L); --a;
      mpz_ui_pow_ui(b.get_mpz_t(),3,L); --b;
      mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
      r=g;
      std::cout<<"G\t"<<L<<"\t"<<g.get_str(16)<<'\n';
      for(unsigned p:ps){
        unsigned v=0;
        while(mpz_divisible_ui_p(r.get_mpz_t(),p)){
          mpz_divexact_ui(r.get_mpz_t(),r.get_mpz_t(),p); ++v;
        }
        if(v) std::cout<<"P\t"<<L<<"\t"<<p<<"\t"<<v<<'\n';
        if(r==1) break;
      }
      std::cout<<"R\t"<<L<<"\t"<<r.get_str(16)<<std::endl;
    }
}
