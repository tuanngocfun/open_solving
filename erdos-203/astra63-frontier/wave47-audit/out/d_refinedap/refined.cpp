#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>
#include "log2_table.h"
using namespace std;
using U=uint64_t;
constexpr U Q=256, S=1000000000000ULL;
U loglb(U x) {
  unsigned b=63-__builtin_clzll(x);
  U n=b>=8?x>>(b-8):x<<(8-b);
  return b*Q+fraclog[n-256];
}
U powmod(U a,U e,U p){U r=1; while(e){if(e&1)r=r*a%p;a=a*a%p;e>>=1;}return r;}
U ord(U a, U p,const vector<int>&pr){U d=p-1;for(int q:pr)while(d%q==0&&powmod(a,d/q,p)==1)d/=q;return d;}
U ceildiv(U n,U d){return n/d+(n%d!=0);}
U cap(int d,int phi,U known,int P,unsigned subdivisions){
  U total=Q*(U(phi)+2); if(known>=total)return 0;
  // K * product p_j < 2^(phi+2); each integer log lower bound.
  U rem=total-known-1, step=d%2?2ULL*d:d, p0=1+step*((P-1)/step+1);
  U j=0, len=1;
  while(rem){
    U block=min<U>(subdivisions,len), sublen=len/block;
    for(U i=0;i<block;i++){
       U charge=loglb(p0+step*j),take=min(sublen,rem/charge);
       rem-=take*charge; j+=take;
       if(take<sublen)return j;
    }
    if(j>=2)len*=2;
  }
  return j;
}
int main(int argc,char**argv){
 int N=argc>1?atoi(argv[1]):7000000,P=2*N;if(N<1||N>10000000)return 2;
 vector<int> spf(P+1),phi(N+1),cnt(N+1);vector<int> primes;
 iota(phi.begin(),phi.end(),0);
 for(int p=2;p<=P;p++){if(!spf[p]){spf[p]=p;primes.push_back(p);if(p<=N) for(int j=p;j<=N;j+=p)phi[j]-=phi[j]/p;}
  for(int q:primes){if(q>spf[p]||1LL*q*p>P)break;spf[q*p]=q;}}
 vector<U> klb(N+1), upper(N+1), baseline(N+1);
 U used=0;
 for(int p:primes){if(p==2)continue;int x=p-1;vector<int> f;while(x>1){int q=spf[x];f.push_back(q);while(x%q==0)x/=q;}
  U d=ord(2,p,f);if(d<=U(N))klb[d]+=loglb(p);
  if(p>=5){U e=lcm(d,ord(3,p,f));if(e<=U(N)){cnt[e]++;used++;}}}
 unsigned subdivisions=argc>2?atoi(argv[2]):8;
 if(subdivisions==0 || subdivisions>64 || (subdivisions&(subdivisions-1)))return 2;
 U strict=0,cap_reduction=0;
 for(int d=1;d<=N;d++){
   U oldc=cap(d,phi[d],klb[d],P,1),newc=cap(d,phi[d],klb[d],P,subdivisions);
   if(newc>oldc){cerr<<"CAP MONOTONICITY FAIL "<<d<<"\n";return 3;}
   strict+=newc<oldc;cap_reduction+=oldc-newc;
   U a=ceildiv(U(cnt[d])*S,d),b=ceildiv(oldc*S,d),c=ceildiv(newc*S,d);
   if(a||b)for(int L=d;L<=N;L+=d){upper[L]+=a+c;baseline[L]+=a+b;}
 }
 vector<U> passed((N+999999)/1000000),failed(passed.size()),maxPass(passed.size()),oldfailed(passed.size()),gain(passed.size());
 vector<int> bind(passed.size());
 ofstream out("unclosed.tsv"),newout("new_exclusions.tsv");out<<"L\told_upper_ceil\tnew_upper_ceil\n";newout<<"L\told_upper_ceil\tnew_upper_ceil\n";
 for(int L=1;L<=N;L++){
   int i=(L-1)/1000000;
   if(upper[L]>baseline[L]){cerr<<"BOUND MONOTONICITY FAIL "<<L<<"\n";return 3;}
   oldfailed[i]+=baseline[L]>=S;
   if(upper[L]<S){passed[i]++;gain[i]+=baseline[L]>=S;if(baseline[L]>=S)newout<<L<<'\t'<<baseline[L]<<'\t'<<upper[L]<<'\n';
      if(upper[L]>maxPass[i]){maxPass[i]=upper[L];bind[i]=L;}
   }else{failed[i]++;out<<L<<'\t'<<baseline[L]<<'\t'<<upper[L]<<'\n';}
 }
 cout<<"N="<<N<<" P="<<P<<" primes="<<primes.size()<<" joint_used="<<used<<" SCALE="<<S<<" subdivisions="<<subdivisions<<" strict_caps="<<strict<<" total_cap_reduction="<<cap_reduction<<"\n";
 for(size_t i=0;i<passed.size();i++)cout<<"interval "<<i*1000000+1<<".."<<min<U>(N,(i+1)*1000000)<<" excluded="<<passed[i]<<" old_unresolved="<<oldfailed[i]<<" unresolved="<<failed[i]<<" new_exclusions="<<gain[i]<<" max_pass="<<maxPass[i]<<" at L="<<bind[i]<<"\n";
}
