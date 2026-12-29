#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using U=uint64_t;
U powmod(U a,U e,U p){U r=1;while(e){if(e&1)r=r*a%p;a=a*a%p;e>>=1;}return r;}
int main(int argc,char **argv){
 if(argc<3)return 2;
 const U N=std::stoul(argv[1]);
 if(N>22000000||N<5)return 2;
 std::vector<U> L;for(int i=2;i<argc;++i)L.push_back(std::stoul(argv[i]));
 if(!std::is_sorted(L.begin(),L.end())||std::adjacent_find(L.begin(),L.end())!=L.end())return 2;
 std::vector<uint32_t> spf(N+1);
 for(U p=2;p*p<=N;++p)if(!spf[p])for(U x=p*p;x<=N;x+=p)if(!spf[x])spf[x]=p;
 for(U p=5;p<=N;++p)if(!spf[p]){
   U n=p-1,o2=n,o3=n;
   while(n>1){
     U q=spf[n]?spf[n]:n;
     while(n%q==0)n/=q;
     while(o2%q==0&&powmod(2,o2/q,p)==1)o2/=q;
     while(o3%q==0&&powmod(3,o3/q,p)==1)o3/=q;
   }
   U e=std::lcm(o2,o3);
   for(auto l:L)if(l%e==0)std::cout<<l<<'\t'<<p<<'\t'<<e<<'\n';
 }
}
