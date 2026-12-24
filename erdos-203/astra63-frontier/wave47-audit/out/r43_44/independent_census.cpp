#include <bits/stdc++.h>
using namespace std;
using u64=uint64_t;
using u128=__uint128_t;
static u64 pw(u64 a,u64 e,u64 m){u64 r=1; while(e){if(e&1)r=u128(r)*a%m; a=u128(a)*a%m;e>>=1;} return r;}
int main(int argc,char**argv){
 if(argc!=2)return 2; const int hi=atoi(argv[1]),lo=hi-1000000, P=2*hi;
 vector<int> spf(P+1),counts(hi+1);
 for(int i=2;i<=P;i++)if(!spf[i]){spf[i]=i;if((long long)i*i<=P)for(int j=i*i;j<=P;j+=i)if(!spf[j])spf[j]=i;}
 long long np=0,used=0;
 for(int p=5;p<=P;p++)if(spf[p]==p){
  np++;int n=p-1,e=n;
  while(n>1){int q=spf[n]; while(n%q==0)n/=q; while(e%q==0&&pw(2,e/q,p)==1&&pw(3,e/q,p)==1)e/=q;}
  if(e<=hi){counts[e]++;used++;}
 }
 constexpr u64 SCALE=1ULL<<44; vector<u64> lower(hi+1),delta(hi+1);
 for(int e=1;e<=hi;e++)if(counts[e]){u64 v=SCALE*counts[e]/e, d=(SCALE*counts[e]%e!=0);
 for(int L=e;L<=hi;L+=e){lower[L]+=v;delta[L]+=d;}}
 cerr<<"hi="<<hi<<" primes="<<np<<" used="<<used<<" scale="<<SCALE<<"\n";
 long counts_by[3]={};long ambiguous=0;
 for(int L=lo+1;L<=hi;L++){
  u64 a=lower[L],b=a+delta[L];
  bool below95=20*b<19*SCALE,above95=20*a>=19*SCALE;
  bool below100=b<SCALE,above100=a>=SCALE;
  if(below95)counts_by[0]++;
  else if(above95&&below100){counts_by[1]++; cout<<L<<" 95\n";}
  else if(above100){counts_by[2]++;cout<<L<<" 100\n";}
  else {ambiguous++;cout<<L<<" ambiguous "<<a<<" "<<b<<"\n";}
 }
 cerr<<"below95="<<counts_by[0]<<" in95_100="<<counts_by[1]<<" ge100="<<counts_by[2]<<" ambiguous="<<ambiguous<<"\n";
}
