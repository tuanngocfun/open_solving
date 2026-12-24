#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
U mul(U a,U b,U p){return (__uint128_t)a*b%p;}
U power(U a,U b,U p){U r=1; for(;b;b>>=1,a=mul(a,a,p))if(b&1)r=mul(r,a,p);return r;}
int main(){const int P=10000000,L=5000000;const U S=1000000000000ULL;vector<int> spf(P+1),cnt(L+1);int np=0,used=0;
for(int p=2;p<=P;p++){
 if(!spf[p]){spf[p]=p;if((U)p*p<=P)for(int j=p*p;j<=P;j+=p)if(!spf[j])spf[j]=p;}
 if(spf[p]!=p||p<5)continue;
 ++np; int f=p-1,e2=f,e3=f;while(f>1){int q=spf[f];while(f%q==0)f/=q;while(e2%q==0&&power(2,e2/q,p)==1)e2/=q;while(e3%q==0&&power(3,e3/q,p)==1)e3/=q;}
 U e=lcm((U)e2,(U)e3); if(e<=L){++cnt[e];++used;}
}
vector<U> lo(L+1),hi(L+1); for(int e=1;e<=L;e++)if(cnt[e]){U n=(U)cnt[e]*S,a=n/e,b=(n+e-1)/e;for(int d=e;d<=L;d+=e){lo[d]+=a;hi[d]+=b;}}
int amb95=0,amb100=0,n95=0,n100=0;cerr<<"primes="<<np<<" used="<<used<<endl;
for(int d=4000001;d<=L;d++){ U a=lo[d],b=hi[d],Q=95*S/100; if(a<Q&&b>=Q)++amb95; if(a<S&&b>=S)++amb100; if(a>=Q){++n95;cout<<d<<" "<<(a>=S)<<" "<<a<<" "<<b<<"\n";}if(a>=S)++n100;}
cerr<<"n95="<<n95<<" n100="<<n100<<" ambiguous95="<<amb95<<" ambiguous100="<<amb100<<endl;
}
