#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
using u64=uint64_t;
u64 pw(u64 b,int e,int p){
 u64 x=1;
 for(;e;e>>=1,b=b*b%p)if(e&1)x=x*b%p;
 return x;
}
int main(int argc,char**argv){
 const int lim=22000000,H=11333333;
 vector<int> least(lim+1),ps;vector<int> c(H+1),ref(H+1,-1);
 // linear sieve, independent from Eratosthenes implementation
 for(int n=2;n<=lim;n++){
  if(!least[n]){least[n]=n;ps.push_back(n);}
  for(int p:ps){if(p>least[n]||1LL*p*n>lim)break;least[p*n]=p;}
 }
 for(int p:ps){
  if(p<5)continue;
  int e=p-1,m=p-1;
  while(m>1){
   int q=least[m];
   while(e%q==0&&pw(2,e/q,p)==1&&pw(3,e/q,p)==1)e/=q;
   do{m/=q;}while(m%q==0);
  }
  if(e<=H)++c[e];
 }
 ifstream f(argv[1]);int d,v,mismatch=0,entries=0;
 if(!f) return 2;
 while(f>>d>>v){if(d<1||d>H||v<=0||ref[d]!=-1)return 3;ref[d]=v;entries++;}
 if(!f.eof())return 4;
 for(int i=1;i<=H;++i)if(c[i]!=max(ref[i],0))++mismatch;
 cout<<"primes p>=5: "<<ps.size()-2<<"; ref entries: "<<entries<<"; mismatches: "<<mismatch<<"\n";return mismatch!=0;
}
