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
U cap(int d,int phi,U known,int P,unsigned subdivisions,unsigned base){
  U total=base==2?Q*(U(phi)+2):406*U(phi)+Q; if(known>=total)return 0;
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
 vector<U> klb(N+1), klb3(N+1), upper(N+1), baseline(N+1);
 U used=0;
 for(int p:primes){if(p==2){klb3[1]+=loglb(2);continue;}int x=p-1;vector<int> f;while(x>1){int q=spf[x];f.push_back(q);while(x%q==0)x/=q;}
  U d=ord(2,p,f);if(d<=U(N))klb[d]+=loglb(p);
  if(p>=5){U b=ord(3,p,f);if(b<=U(N))klb3[b]+=loglb(p);U e=lcm(d,b);if(e<=U(N)){cnt[e]++;used++;}}}
 unsigned subdivisions=argc>2?atoi(argv[2]):8;
 if(subdivisions==0 || subdivisions>64 || (subdivisions&(subdivisions-1)))return 2;
 vector<U> caps2(N+1),caps3(N+1);
 for(int d=1;d<=N;d++){
   U c2=cap(d,phi[d],klb[d],P,subdivisions,2),c3=cap(d,phi[d],klb3[d],P,subdivisions,3);
   caps2[d]=c2;caps3[d]=c3;
   U a=ceildiv(U(cnt[d])*S,d),b=ceildiv(c2*S,d),c=ceildiv(c3*S,d);
   if(a||b||c)for(int L=d;L<=N;L+=d){upper[L]+=a+c;baseline[L]+=a+b;}
 }
 U oldfailed=0,failed=0,bet=0,strictUB=0,sameUB=0,layer_excluded=0,layer_better=0;
 ofstream detail("detail.tsv"); ofstream out("new_exclusions.tsv"),layerout("layer_exclusions.tsv");out<<"L\tbase2_upper\tbase3_upper\n";layerout<<"L\tbase2_upper\tbase3_upper\tlayer_upper\n";
 for(int L=1;L<=N;L++){
   oldfailed+=baseline[L]>=S;
   failed+=min(baseline[L],upper[L])>=S;strictUB+=upper[L]<baseline[L];sameUB+=upper[L]==baseline[L];
   if(baseline[L]>=S && upper[L]<S){bet++;out<<L<<'\t'<<baseline[L]<<'\t'<<upper[L]<<'\n';}
   if(min(baseline[L],upper[L])>=S){
     vector<int> div={1};int n=L;
     while(n>1){int p=spf[n],pow=1;size_t m=div.size();while(n%p==0){n/=p;pow*=p;for(size_t i=0;i<m;i++)div.push_back(div[i]*pow);}}
     sort(div.begin(),div.end());
     U sum2=0,sum3=0,prev=0,layer=0;
     for(int d:div){sum2+=caps2[d];sum3+=caps3[d];U k=min(sum2,sum3);layer+=ceildiv(U(cnt[d])*S,d)+ceildiv((k-prev)*S,d);prev=k;}
     layer_better+=layer<min(baseline[L],upper[L]);
     layer_excluded+=layer<S;if(layer<S){layerout<<L<<'\t'<<baseline[L]<<'\t'<<upper[L]<<'\t'<<layer<<'\n';for(int d:div)detail<<L<<'\t'<<d<<'\t'<<cnt[d]<<'\t'<<caps2[d]<<'\t'<<caps3[d]<<'\n';}
   }
 }
 cout<<"N="<<N<<" P="<<P<<" primes="<<primes.size()<<" joint_used="<<used<<" SCALE="<<S<<" subdivisions="<<subdivisions<<"\n";
 cout<<"base2_unresolved="<<oldfailed<<" dual_unresolved="<<failed<<" new_exclusions="<<bet<<" base3_strictly_better="<<strictUB<<" equal="<<sameUB<<"\n";
 cout<<"layer_improved_residual_bound="<<layer_better<<" layer_new_excluded="<<layer_excluded<<"\n";
}
