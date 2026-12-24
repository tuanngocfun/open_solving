#include <bits/stdc++.h>
using namespace std;
using u64=uint64_t; using u128=__uint128_t;
u64 mpow(u64 x,u64 n,u64 p){u64 r=1;while(n){if(n&1)r=(u128)r*x%p;x=(u128)x*x%p;n>>=1;}return r;}
int main(){
 const int U=2000000,P=4000000; const u64 D=1ULL<<48;
 vector<int> spf(P+1),cnt(U+1);
 for(int p=2;p<=P;++p) if(!spf[p]){spf[p]=p;if(1LL*p*p<=P)for(int x=p*p;x<=P;x+=p)if(!spf[x])spf[x]=p;}
 int prime=0,used=0;
 for(int p=5;p<=P;++p)if(spf[p]==p){++prime;int e=p-1,t=e;
 while(t>1){int q=spf[t];while(t%q==0)t/=q;while(e%q==0 && mpow(2,e/q,p)==1 && mpow(3,e/q,p)==1)e/=q;}
 if(e<=U){++cnt[e];++used;}
 }
 vector<u64> lo(U+1),hi(U+1);
 for(int e=1;e<=U;++e)if(cnt[e]){
 u64 n=(u64)cnt[e]*D,l=n/e,h=(n+e-1)/e;
 for(int L=e;L<=U;L+=e){lo[L]+=l;hi[L]+=h;}
 }
 int n_ge100[3]={},n_95_100[3]={},n_lt95[3]={},amb=0;
 for(int L=1000001;L<=U;++L){int i=L<=1333333?0:L<=1666666?1:2;
 if(lo[L]>=D){++n_ge100[i];cout<<L<<"\n";}
 else if(hi[L]<D && (u128)lo[L]*20>=19*(u128)D){++n_95_100[i];cout<<L<<"\n";}
 else if((u128)hi[L]*20<19*(u128)D)++n_lt95[i];
 else {++amb;cerr<<"ambiguous "<<L<<"\n";}
 }
 cerr<<"prime="<<prime<<" used="<<used<<" ambiguous="<<amb<<"\n";
 for(int i=0;i<3;++i)cerr<<i<<" ge100="<<n_ge100[i]<<" ge95_lt100="<<n_95_100[i]<<" lt95="<<n_lt95[i]<<"\n";
 return amb!=0;
}
