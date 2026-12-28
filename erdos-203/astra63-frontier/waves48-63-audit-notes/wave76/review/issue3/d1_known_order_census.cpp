// Independent 5M prime/order census for public D1 known-charge arithmetic.
#include <algorithm>
#include <iostream>
#include <vector>
#include <cstdint>
using namespace std;
uint64_t mpow(uint64_t a,int n,int p){uint64_t v=1;while(n){if(n&1)v=v*a%p;a=a*a%p;n>>=1;}return v;}
int main(){const int P=5000000;vector<int> spf(P+1),primes,cnt(P+1);for(int i=2;i<=P;++i){if(!spf[i]){spf[i]=i;primes.push_back(i);}for(int p:primes){if(p>spf[i]||1LL*i*p>P)break;spf[i*p]=p;}}
int n=0;for(int p:primes){if(p<=3)continue;int u=p-1,e=u;while(u>1){int q=spf[u];while(u%q==0)u/=q;while(e%q==0&&mpow(2,e/q,p)==1&&mpow(3,e/q,p)==1)e/=q;}if(mpow(2,e,p)!=1||mpow(3,e,p)!=1)return 1;++cnt[e];++n;}cerr<<"primes="<<n<<'\n';for(int e=1;e<=P;++e)if(cnt[e])cout<<e<<' '<<cnt[e]<<'\n';}
