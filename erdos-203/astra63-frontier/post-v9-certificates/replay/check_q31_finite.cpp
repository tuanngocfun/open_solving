#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <functional>
#include <iostream>
#include <fstream>
#include <numeric>
#include <vector>
using namespace std;
using U=uint64_t; using W=__uint128_t;
constexpr int N=64000000,K=31,SZ=11;
const array<int,SZ> ps={2,3,5,7,11,13,17,19,23,29,31};
int ds[32];
U mp(U a,U e,U p){U t=1;for(;e;e>>=1,a=a*a%p)if(e&1)t=t*a%p;return t;}
struct Row{int e,p; array<int,SZ> v,d;};
W mt(W a,U b){ assert(b&&a<=~W(0)/b);return a*b; }
void rat(W&n,W&d,U a,U b){U c=gcd(a,b);a/=c;b/=c; U x=gcd(U(d%a),a),y=gcd(U(n%b),b); n=mt(n/y,a/x);d=mt(d/x,b/y);}
U charge(const Row&a,const Row&b,int pairmult){
 W n=W(2500)*pairmult*10000000000000000ULL,d=(U)ds[31]*(100-ds[31]);
 auto slab=[&](int i){return a.v[i]>1||b.v[i]>1;};
 bool t3=a.v[1]>1 && b.v[1]>1 && a.d[1]!=b.d[1];
 if(t3)return 0;
 d=mt(d,U(a.v.back())*b.v.back());
 for(int i=0;i<SZ-1;++i){
    if(!slab(i))continue;
    int r=ps[i];
    bool tr=a.v[i]>1&&b.v[i]>1&&a.d[i]!=b.d[i];
    U v=tr?U(a.v[i])*b.v[i]:max(a.v[i],b.v[i]);
    d=mt(d,v);
    if(i==0&&!tr)rat(n,d,(a.d[i]==1||b.d[i]==1)?15:3,(a.d[i]==1||b.d[i]==1)?16:4);
    if(i==1)rat(n,d,3,4);
    if(r>=5){rat(n,d,100,100-ds[r]);if(r==11||r==23)rat(n,d,r,r-1);}
 }
 assert(slab(0)&&slab(1));
 if(slab(3))rat(n,d,slab(2)?7:25,slab(2)?6:24);
 return U(n/d+(n%d!=0));
}
int main(){
 fill(ds,ds+32,30);
 ifstream f("schedule.tsv"); assert(f.good()); int r,d;
 while(f>>r>>d)if(r<32)ds[r]=d;
 assert(mp(2,54835404,109670809)==1);
 vector<bool> primes(2*N+2,true);
 primes[0]=primes[1]=false;
 for(int p=2;p<=2*N/p;++p)if(primes[p])for(int k=p*p;k<(int)primes.size();k+=p)primes[k]=false;
 assert(primes[109670809]);
 vector<Row> old,ex;
 array<int,SZ> v; v.fill(1);
 bool sentinel=false;
 auto classify=[&](int e,int p,vector<Row>& out){
    if(!primes[p]||mp(2,e,p)!=1||mp(3,e,p)!=1)return;
    Row row{e,p,v,{}};
    for(int i=0;i<SZ;++i){
       if(v[i]==1){row.d[i]=-1;continue;}
       auto x=mp(2,e/ps[i],p),y=mp(3,e/ps[i],p);
       if(x==1&&y==1)return;
       if(x==1)row.d[i]=ps[i];
       else {U z=1;int j=0;for(;j<ps[i]&&z!=y;++j)z=z*x%p;assert(j<ps[i]);row.d[i]=j;}
    }
    if(p==109670809)sentinel=true;
    out.push_back(row);
 };
 function<void(int,int)> gen=[&](int i,int e){
    if(i==SZ-1){
      if(e%2==0)classify(e,e+1,old);
      else if(e%12==11)classify(e,2*e+1,old);
      if(e%12==0)classify(e,2*e+1,ex);
      return;
    }
    for(v[i]=1;;v[i]*=ps[i]){
       gen(i+1,e*v[i]); if(U(e)*v[i]*ps[i]>N)break;
    }
 };
 for(v.back()=31;v.back()<=N;v.back()*=31)gen(0,v.back());
 assert(sentinel);
 U total=0, pairs=U(ex.size())*ex.size()+2*U(old.size())*ex.size();
 for(size_t i=0;i<ex.size();++i){
  for(auto&b:old)total+=charge(ex[i],b,2);
  for(size_t j=0;j<=i;++j)total+=charge(ex[i],ex[j],i==j?1:2);
 }
 cout<<"q="<<K<<" old="<<old.size()<<" new="<<ex.size()<<" ordered_pairs="<<pairs<<" finite_upper_scaled="<<total<<"\n";
 assert(pairs==5800968&&total==5056113406113ULL);
}
