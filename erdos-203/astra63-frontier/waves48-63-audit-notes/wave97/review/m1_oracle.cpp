// Exact independent arithmetic oracle for the three public W97 periods.
#include <gmpxx.h>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using ull = unsigned long long;
unsigned order(unsigned a, unsigned p) {
    ull x=1;
    for (unsigned k=1;k<p;++k) {
        x=x*a%p;
        if(x==1) return k;
    }
    throw std::runtime_error("no order");
}
int main() {
    const unsigned N=1000000;
    std::vector<bool> sieve(N+1,true); sieve[0]=sieve[1]=false;
    std::vector<unsigned> primes;
    for(unsigned p=2;p<=N;++p) if(sieve[p]) {
        primes.push_back(p);
        if(p<=N/p) for(unsigned long long d=1ull*p*p;d<=N;d+=p) sieve[d]=false;
    }
    for(unsigned L: {12u,55440u,65520u}) {
        mpz_class A=(mpz_class(1)<<L)-1, B, g1, g2, R, rem;
        mpz_ui_pow_ui(B.get_mpz_t(),3,L); B-=1;
        mpz_gcd(g1.get_mpz_t(),A.get_mpz_t(),B.get_mpz_t());
        mpz_class base=3, exponent=L;
        mpz_powm(R.get_mpz_t(),base.get_mpz_t(),exponent.get_mpz_t(),A.get_mpz_t()); R-=1;
        mpz_gcd(g2.get_mpz_t(),A.get_mpz_t(),R.get_mpz_t());
        if(g1!=g2) throw std::runtime_error("dual route mismatch");
        rem=g1;
        std::cout<<"G "<<L<<" "<<g1<<"\n";
        for(unsigned p:primes) {
            if(rem==1) break;
            unsigned v=0;
            while(mpz_divisible_ui_p(rem.get_mpz_t(),p)) { rem/=p; ++v; }
            if(!v) continue;
            unsigned o2=order(2,p),o3=order(3,p),j=std::lcm(o2,o3);
            if(L%j) throw std::runtime_error("incorrect joint order");
            std::cout<<"P "<<L<<" "<<p<<" "<<v<<" "<<o2<<" "<<o3<<" "<<j<<"\n";
        }
        if(rem!=1) throw std::runtime_error("incomplete factorization");
    }
}
