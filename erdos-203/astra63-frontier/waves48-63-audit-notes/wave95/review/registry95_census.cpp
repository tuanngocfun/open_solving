// W95 council fresh independent joint-order census.
// Uses a linear SPF sieve, combined order reduction and preindexed period divisors.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
using U=uint64_t;
static U powmod(U a,U e,U p){
  U r=1;
  while(e){if(e&1)r=r*a%p;a=a*a%p;e>>=1;}
  return r;
}
int main(){
  constexpr uint32_t N=22000000;
  std::vector<uint32_t> lp(N+1),pr;
  for(uint32_t i=2;i<=N;++i){
    if(!lp[i]){lp[i]=i;pr.push_back(i);}
    for(auto p:pr){if(p>lp[i]||U(i)*p>N)break;lp[U(i)*p]=p;}
  }
  std::vector<uint32_t> ids;
  for(uint32_t l;std::cin>>l;)ids.push_back(l);
  if(ids.size()!=557||!std::is_sorted(ids.begin(),ids.end())||std::adjacent_find(ids.begin(),ids.end())!=ids.end())return 1;
  std::map<uint32_t,std::vector<uint32_t>> periods;
  for(auto l:ids){
    for(uint32_t d=1;U(d)*d<=l;++d)if(l%d==0){
      periods[d].push_back(l);
      if(d!=l/d)periods[l/d].push_back(l);
    }
  }
  for(auto p:pr){
    if(p<5)continue;
    uint32_t n=p-1,e=n;
    for(uint32_t q;n>1;){
      q=lp[n];
      while(n%q==0)n/=q;
      while(e%q==0&&powmod(2,e/q,p)==1&&powmod(3,e/q,p)==1)e/=q;
    }
    const auto it=periods.find(e);
    if(it!=periods.end())for(auto l:it->second)std::cout<<l<<'\t'<<p<<'\t'<<e<<'\n';
  }
}
