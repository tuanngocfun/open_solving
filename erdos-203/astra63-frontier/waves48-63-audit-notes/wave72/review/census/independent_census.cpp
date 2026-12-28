#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using U = uint64_t;
static U power(U a, U e, U p) {
    U r=1;
    for (; e; e>>=1) { if(e&1) r=r*a%p; a=a*a%p; }
    return r;
}
int main() {
    constexpr int P=50000000;
    std::vector<int> spf(P+1), primes;
    for(int i=2;i<=P;++i) {
        if(!spf[i]) { spf[i]=i; primes.push_back(i); }
        for(int p:primes) { if(p>spf[i] || 1LL*p*i>P) break; spf[p*i]=p; }
    }
    constexpr std::array<int,6> qs={5,7,11,13,17,19};
    struct Counts { U d1=0,d2=0,o2=0; };
    std::array<Counts,6> ct{};
    U total=0,odd=0;
    for(int p:primes) {
        if(p<=3) continue;
        ++total;
        int e=p-1,n=e;
        while(n>1) {
            int t=spf[n];
            while(n%t==0) n/=t;
            while(e%t==0 && power(2,e/t,p)==1 && power(3,e/t,p)==1) e/=t;
        }
        odd+=e%2;
        for(size_t k=0;k<qs.size();++k) {
            int q=qs[k],Q=q*q;
            if(e%q) continue;
            if(e%Q) { ++ct[k].d1; continue; }
            ++ct[k].d2; ct[k].o2+=e%2;
            U a=power(2,e/Q,p), b=power(3,e/Q,p);
            if(power(a,q,p)==1) continue; // first normal not a unit
            // Check mod-q slope first by raising to q, only then find the full ratio.
            U aq=power(a,q,p), bq=power(b,q,p);
            if(bq!=1 && bq!=aq) continue;
            int ratio=-1;
            for(int j=0;j<q;j++) {
                int r=(bq==1 ? 0 : 1)+q*j;
                if(power(a,r,p)==b) { ratio=r; break; }
            }
            if(ratio<0) throw std::runtime_error("ratio not found");
            std::cout<<"H "<<q<<" "<<p<<" "<<e<<" "<<ratio<<"\n";
        }
    }
    std::cout<<"C "<<total<<" "<<odd<<"\n";
    for(size_t k=0;k<qs.size();++k) std::cout<<"Q "<<qs[k]<<" "<<ct[k].d1<<" "<<ct[k].d2<<" "<<ct[k].o2<<"\n";
}
