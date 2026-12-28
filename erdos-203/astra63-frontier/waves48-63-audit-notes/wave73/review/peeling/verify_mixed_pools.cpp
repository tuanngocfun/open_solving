// Independent mixed-depth cofactor count and projective-normal peeling.
// Uses a full sieve and joint order reduction by each prime factor of p-1.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <vector>
#include <cmath>
#include <iomanip>
using U=uint64_t;
static constexpr int P=50000000;
static U power(U a,U e,U p){U z=1;for(;e;e>>=1){if(e&1)z=z*a%p;a=a*a%p;}return z;}
struct Record{int p,e;};
struct Group{int s=0,n=0,direction=-2;bool remove=false;};
static int slope(int p,int e,int r){
 U a=power(2,e/r,p),b=power(3,e/r,p);
 if(a==1){if(b==1)throw std::runtime_error("nonprimitive");return -1;}
 // Baby-step giant-step for large r; linear scan for small.
 int k=1; while(k*k<r)++k;
 if(r<100){U v=1;for(int j=0;j<r;++j){if(v==b)return j;v=v*a%p;}}
 else {std::unordered_map<U,int> table; U v=1;
 for(int j=0;j<k;++j){table.emplace(v,j);v=v*a%p;}
 U jump=power(a,r-(k%r),p);
 for(int j=0;j<k;++j){auto f=table.find(b);if(f!=table.end())return (j*k+f->second)%r;b=b*jump%p;}}
 throw std::runtime_error("slope");
}
template<typename Fn>void each_factor(int n,const std::vector<int>&spf,Fn f){
 for(;n>1;){int r=spf[n],s=0;do{n/=r;++s;}while(n%r==0);f(r,s);}
}
static bool g12(int p,int e,int q){int Q=q*q;if(e%Q)return false;U a=power(2,e/q,p),b=power(3,e/q,p);return a!=1&&(b==1||b==a);}
static void peel(const std::vector<Record>&records,const std::vector<int>&spf,int q,int pool){
 std::vector<Record> active;active.reserve(records.size());
 int ng=0;
 for(auto row:records){
   int d=(row.e%q?0:row.e%(q*q)?1:2);bool hit=d==2&&g12(row.p,row.e,q);
   if(hit){active.push_back(row);++ng;}
   else if(d<2 && (pool==2|| (pool==1&&d==1)))active.push_back(row);
 }
 int start=(int)active.size();std::cout<<"INIT "<<q<<" "<<pool<<" "<<ng<<" ALL "<<start<<"\n"<<std::flush;
 int rd=0;
 while(!active.empty()){
   std::unordered_map<int,Group> gs;
   for(auto row:active)each_factor(row.e,spf,[&](int r,int s){auto &g=gs[r];if(s>g.s){g.s=s;g.n=1;}else if(s==g.s)++g.n;});
   int under=0,eq=0;
   for(auto &[r,g]:gs)if(g.n<r){g.remove=true;++under;}
   for(auto row:active)each_factor(row.e,spf,[&](int r,int s){auto &g=gs.at(r);if(s==g.s&&g.n==r&&!g.remove){int d=slope(row.p,row.e,r);if(g.direction==-2)g.direction=d;else if(g.direction!=d){g.remove=true;++eq;}}});
   if(under==0&&eq==0)break;
   auto end=std::remove_if(active.begin(),active.end(),[&](Record row){bool bad=false;each_factor(row.e,spf,[&](int r,int s){auto &g=gs.at(r);if(s==g.s&&g.remove)bad=true;});return bad;});
   active.erase(end,active.end());++rd;
   std::cout<<"ROUND "<<q<<" "<<pool<<" "<<rd<<" "<<under<<" "<<eq<<" "<<active.size()<<"\n"<<std::flush;
 }
 std::array<int,3> ct{};std::array<__int128,3> lo{},hi{};
 constexpr U S=1000000000000000000ULL;
 for(auto row:active){int d=(row.e%q?0:row.e%(q*q)?1:2);++ct[d];__int128 n=(__int128)(d==0?1:d==1?q:q*q)*S;lo[d]+=n/row.e;hi[d]+=(n+row.e-1)/row.e;}
 std::cout<<"FINAL "<<q<<" "<<pool<<" "<<ct[0]<<" "<<ct[1]<<" "<<ct[2]; for(int d=0;d<3;++d){auto l=lo[d]/1000000000ULL,h=hi[d]/1000000000ULL;if(l!=h)throw std::runtime_error("indeterminate floor");std::cout<<" "<<(U)l;}std::cout<<"\n"<<std::flush;
}
int main(int argc,char**argv){
 std::vector<int> spf(P+1),primes;
 for(int i=2;i<=P;++i){if(!spf[i]){spf[i]=i;primes.push_back(i);}for(int p:primes){if(p>spf[i]||1LL*p*i>P)break;spf[p*i]=p;}}
 std::vector<Record> records;
 for(int p:primes)if(p>3){int e=p-1;each_factor(e,spf,[&](int r,int){while(e%r==0&&power(2,e/r,p)==1&&power(3,e/r,p)==1)e/=r;});records.push_back({p,e});}
 std::cout<<"CENSUS "<<records.size()<<"\n"<<std::flush;
 for(int q:{5,7,11,13,17,19})for(int pool:{1,2})peel(records,spf,q,pool);
}
