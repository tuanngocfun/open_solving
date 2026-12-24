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
bool admissible(U p,U d){
  // Euler criterion for the Legendre symbol of 2; if ord(2)=d, 2^((p-1)/2) is +1 iff (p-1)/d even.
  bool sq=(p%8==1||p%8==7);
  return sq==(((p-1)/d)%2==0);
}
U cap(int d,int phi,U known,int P){
  U total=Q*(U(phi)+2); if(known>=total)return 0;
  // K * product p_j < 2^(phi+2); each integer log lower bound.
  U rem=total-known-1, step=d%2?2ULL*d:d, p0=1+step*((P-1)/step+1);
  // All admissibility patterns repeat every 8 candidates (p mod 8 and quotient parity).
  U offs[8], n=0;for(U k=0;k<8;k++)if(admissible(p0+step*k,d))offs[n++]=k;
  if(n==0)return 0;
  auto candidate=[&](U j){return p0+step*(8*(j/n)+offs[j%n]);};
  U j=0, len=1;
  while(rem){U blocks=min<U>(8,len),sub=len/blocks;for(U i=0;i<blocks;i++){U charge=loglb(candidate(j)),take=min(sub,rem/charge);rem-=take*charge;j+=take;if(take<sub)return j;}if(j>=2)len*=2;}
  return j;
}
int main(int argc,char**argv){
 int N=argc>1?atoi(argv[1]):7000000,P=2*N;if(N<1||N>10000000)return 2;
 vector<int> spf(P+1),phi(N+1),cnt(N+1),ind5(N+1);vector<int> primes;
 iota(phi.begin(),phi.end(),0);
 for(int p=2;p<=P;p++){if(!spf[p]){spf[p]=p;primes.push_back(p);if(p<=N) for(int j=p;j<=N;j+=p)phi[j]-=phi[j]/p;}
  for(int q:primes){if(q>spf[p]||1LL*q*p>P)break;spf[q*p]=q;}}
 vector<U> klb(N+1), upper(N+1), knownS(N+1), star(N+1);
 U used=0;
 for(int p:primes){if(p==2)continue;int x=p-1;vector<int> f;while(x>1){int q=spf[x];f.push_back(q);while(x%q==0)x/=q;}
  U d=ord(2,p,f);if(d<=U(N))klb[d]+=loglb(p);
  if(p>=5){U e=lcm(d,ord(3,p,f));if(e<=U(N)){cnt[e]++;used++;if(p!=5&&lcm(d/gcd(d,4ULL),ord(6,p,f))==e)ind5[e]++;}}}
 for(int d=1;d<=N;d++){
  U a=ceildiv(U(cnt[d])*S,d),b=ceildiv(cap(d,phi[d],klb[d],P)*S,d), w=U(ind5[d])*S/(4ULL*d);
  if(a||b)for(int L=d;L<=N;L+=d){upper[L]+=a+b;knownS[L]+=a;star[L]+=w;}
 }
 vector<U> passed((N+999999)/1000000),failed(passed.size()),maxPass(passed.size());vector<int> bind(passed.size());
 ofstream out("unclosed.tsv");out<<"L\tknown_ceil\tupper_ceil\n";
 for(int L=1;L<=N;L++){int i=(L-1)/1000000;// Exact maximal union of subsets of {5,7,11,13}, exhaustively rebuilt by anchors.py.
 U saving=0;if(L%12==0)saving=max(saving,5*S/72);if(L%20==0)saving=max(saving,S/40);if(L%30==0)saving=max(saving,S/60);if(L%60==0)saving=max(saving,79*S/720);if(L%4==0)saving=max(saving,star[L]);
 upper[L]-=saving;if(upper[L]<S){passed[i]++;if(upper[L]>maxPass[i]){maxPass[i]=upper[L];bind[i]=L;}}else{failed[i]++;out<<L<<'\t'<<knownS[L]<<'\t'<<upper[L]<<'\n';}}
 cout<<"N="<<N<<" P="<<P<<" primes="<<primes.size()<<" joint_used="<<used<<" SCALE="<<S<<"\n";
 for(size_t i=0;i<passed.size();i++)cout<<"interval "<<i*1000000+1<<".."<<min<U>(N,(i+1)*1000000)<<" excluded="<<passed[i]<<" unresolved="<<failed[i]<<" max_pass="<<maxPass[i]<<" at L="<<bind[i]<<"\n";
}
