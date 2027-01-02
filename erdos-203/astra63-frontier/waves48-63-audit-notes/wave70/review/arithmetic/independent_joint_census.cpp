#include <array>
#include <algorithm>
#include <iostream>
#include <numeric>
#include <vector>
#include <cstdint>
#include <limits>
using ll=long long;
static int expmod(ll base,int exponent,int p){
 ll out=1;
 while(exponent){if(exponent&1)out=out*base%p;exponent>>=1;base=base*base%p;}
 return out;
}
int main(){
 constexpr int N=5000000;
 const std::array<int,6> QS{5,7,11,13,17,19};
 std::vector<bool> prime(N+1,true);prime[0]=prime[1]=false;
 for(int d=2;d*d<=N;++d)if(prime[d])for(int n=d*d;n<=N;n+=d)prime[n]=false;
 std::vector<int> small;for(int p=2;p*p<=N;++p)if(prime[p])small.push_back(p);
 std::array<int,6> d1{},d2{},d2odd{},min_e{},min_p{};
 std::array<std::vector<std::pair<int,int>>,6> best;
 for(size_t k=0;k<QS.size();++k){min_e[k]=std::numeric_limits<int>::max();min_p[k]=-1;best[k].resize(2*QS[k],{std::numeric_limits<int>::max(),-1});}
 int count=0,odd=0;
 for(int p=5;p<=N;p+=2)if(prime[p]){
  ++count;int cofactor=p-1;std::vector<int> divisors;
  for(int d:small){if(1LL*d*d>cofactor)break;if(cofactor%d==0){divisors.push_back(d);do{cofactor/=d;}while(cofactor%d==0);}}
  if(cofactor>1)divisors.push_back(cofactor);
  // Reduce the common order directly, not separate ord2/ord3.
  int e=p-1;
  for(int d:divisors)while(e%d==0&&expmod(2,e/d,p)==1&&expmod(3,e/d,p)==1)e/=d;
  if(e&1)++odd;
  for(size_t k=0;k<QS.size();++k){
   const int q=QS[k];if(e%q!=0)continue;
   if(e%(q*q)!=0){++d1[k];continue;}++d2[k];if(e&1)++d2odd[k];
   if(e<min_e[k]){min_e[k]=e;min_p[k]=p;}
   int u=expmod(2,e/(q*q),p),v=expmod(3,e/(q*q),p);if(expmod(u,q,p)==1)continue;
   // Test only the 2q prescribed covectors by powering u^q through the q-cycle.
   ll step=expmod(u,q,p),curr=1;
   for(int b=0;b<q;++b){
    for(int g=0;g<2;++g)if((g?curr*u%p:curr)==v&&e<best[k][g*q+b].first)best[k][g*q+b]={e,p};
    curr=curr*step%p;
   }
  }
 }
 std::cout<<"primes "<<count<<" odd_order "<<odd<<"\n";
 for(size_t k=0;k<QS.size();++k){
   int q=QS[k];
   std::cout<<"q "<<q<<" d1 "<<d1[k]<<" d2 "<<d2[k]<<" d2odd "<<d2odd[k]<<" min_e "<<min_e[k]<<" min_p "<<min_p[k]<<" min_a "<<min_e[k]/q/q<<"\n";
   for(int g=0;g<2;++g){std::cout<<(g?"G2":"G1");for(int b=0;b<q;++b)std::cout<<" "<<best[k][g*q+b].first<<":"<<best[k][g*q+b].second;std::cout<<"\n";}
 }
}
