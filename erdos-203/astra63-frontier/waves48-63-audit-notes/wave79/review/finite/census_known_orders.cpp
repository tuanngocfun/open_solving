#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>
#include <string>
// Independent finite census: factor each p-1, compute the full joint order,
// then distribute p to public periods divisible by that order.
static uint64_t modpow(uint64_t a,uint64_t e,uint64_t p){
    uint64_t x=1;
    for(;e;e>>=1,a=a*a%p) if(e&1)x=x*a%p;
    return x;
}
int main(int argc,char**argv){
    if(argc<3)return 2;
    uint32_t N=std::stoul(argv[1]);
    if(N<5||N>22000000)return 2;
    std::vector<uint32_t> ls;
    for(int i=2;i<argc;++i){uint32_t l=std::stoul(argv[i]);if(!l)return 2;ls.push_back(l);}
    if(!std::is_sorted(ls.begin(),ls.end()) || std::adjacent_find(ls.begin(),ls.end())!=ls.end())return 2;
    std::vector<uint32_t> spf(N+1), ps;
    for(uint32_t i=2;i<=N;++i){
        if(!spf[i]) {spf[i]=i;ps.push_back(i);}
        for(auto p:ps){
            if(p>spf[i]||uint64_t(p)*i>N)break;
            spf[p*i]=p;
        }
    }
    for(auto p:ps){
        if(p<5)continue;
        uint32_t e=p-1,n=e;
        for(;n>1;){
            auto d=spf[n];
            while(n%d==0)n/=d;
            while(e%d==0 && modpow(2,e/d,p)==1 && modpow(3,e/d,p)==1)e/=d;
        }
        for(auto l:ls) if(l%e==0) std::cout<<l<<'\t'<<p<<'\t'<<e<<'\n';
    }
    return 0;
}
