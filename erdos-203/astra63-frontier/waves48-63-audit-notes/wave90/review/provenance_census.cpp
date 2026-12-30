#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
// independent Eratosthenes least-factor sieve and two separate multiplicative orders
using U=uint64_t;
static U power(U a,U n,U p) {
    U t=1;
    while(n) {
        if(n%2) t=t*a%p;
        n/=2;
        a=a*a%p;
    }
    return t;
}
int main() {
    constexpr uint32_t N=22000000;
    std::vector<uint32_t> lp(N+1);
    for(uint32_t q=2;U(q)*q<=N;++q) if(!lp[q])
        for(U m=U(q)*q;m<=N;m+=q) if(!lp[m]) lp[m]=q;
    std::vector<uint32_t> periods;
    uint32_t L;
    while(std::cin>>L) periods.push_back(L);
    if(periods.size()!=557 || !std::is_sorted(periods.begin(),periods.end()) ||
      std::adjacent_find(periods.begin(),periods.end())!=periods.end()) return 1;
    for(uint32_t p=5;p<=N;++p) {
        if(lp[p]) continue;
        uint32_t a=p-1,b=a,n=a;
        while(n>1) {
            uint32_t q=lp[n]?lp[n]:n;
            while(n%q==0) n/=q;
            while(a%q==0 && power(2,a/q,p)==1) a/=q;
            while(b%q==0 && power(3,b/q,p)==1) b/=q;
        }
        auto e=std::lcm(a,b);
        for(auto l:periods) if(l%e==0) std::cout<<l<<'\t'<<p<<'\t'<<e<<'\n';
    }
}
