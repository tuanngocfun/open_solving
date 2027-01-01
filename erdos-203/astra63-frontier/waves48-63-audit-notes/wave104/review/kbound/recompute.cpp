#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <tuple>
#include <vector>
using namespace std;
using u64=uint64_t;
constexpr int N=2000,Q=5000000,W=(N+63)/64;
constexpr u64 L=1057002999212160000ULL;
using Bits=array<u64,W>;
struct F{Bits b{};int z=0;};
struct P{int p,o2,o3,o;vector<F> f;int mx=0;};
int power(int a,u64 n,int p){u64 b=a,r=1;for(;n;n>>=1,b=b*b%p)if(n&1)r=r*b%p;return r;}
int order(int a,int p,const vector<int>&spf){int q=p-1,o=q;while(q>1){int d=spf[q];while(q%d==0)q/=d;while(o%d==0&&power(a,o/d,p)==1)o/=d;}return o;}
int intersection(const Bits&a,const Bits&b){int z=0;for(int i=0;i<W;i++)z+=__builtin_popcountll(a[i]&b[i]);return z;}
int pop(const Bits&a){int z=0;for(auto x:a)z+=__builtin_popcountll(x);return z;}
int residual(const P&p,const Bits&r){
 if(p.mx==1)return 1;
 int best=1;
 for(const auto &f:p.f){if(f.z<=best)break;best=max(best,intersection(f.b,r));}
 return best;
}
int main(int argc,char**argv){
 if(argc!=2)return 1;
 vector<int>spf(Q+1);for(int i=2;i<=Q;i++)if(!spf[i]){spf[i]=i;if(i<=Q/i)for(int j=i*i;j<=Q;j+=i)if(!spf[j])spf[j]=i;}
 vector<P> pools;vector<tuple<int,int,int,int>> got;
 for(int p=5;p<=Q;p++)if(spf[p]==p && power(2,L,p)==1 && power(3,L,p)==1){
  int o2=order(2,p,spf),o3=order(3,p,spf),o=lcm(o2,o3);
  got.emplace_back(p,o2,o3,o);
  P a{p,o2,o3,o,{},0};map<int,F> fibres;
  vector<int>v2(45,1),v3(45,1);for(int j=1;j<45;j++){v2[j]=2LL*v2[j-1]%p;v3[j]=3LL*v3[j-1]%p;}
  for(int i=0;i<N;i++){int r=(u64)v2[i/45]*v3[i%45]%p;auto &f=fibres[r];f.b[i/64]|=1ULL<<(i%64);f.z++;}
  for(auto &[r,f]:fibres){a.mx=max(a.mx,f.z);if(f.z>1||p<=13)a.f.push_back(f);}
  sort(a.f.begin(),a.f.end(),[](auto &x,auto &y){return x.z>y.z;});
  pools.push_back(move(a));
 }
 ifstream file(argv[1]);string hdr;getline(file,hdr);
 vector<tuple<int,int,int,int>> expected;int p,a,b,c;while(file>>p>>a>>b>>c)expected.emplace_back(p,a,b,c);
 cout<<"population "<<got.size()<<" expected "<<expected.size()<<" exact "<<(got==expected)<<"\n";if(got!=expected)return 2;
 vector<Bits> unions(1);
 for(int j=0;j<4;j++){vector<Bits> out;for(auto&u:unions){out.push_back(u);for(auto&f:pools[j].f){Bits w{};for(int i=0;i<W;i++)w[i]=u[i]|f.b[i];out.push_back(w);}}unions.swap(out);}
 vector<int> cutoffs={100000,500000,1000000,2000000,5000000};array<int,7> H{},B{},SZ{},SING{},MAXST{};B.fill(-1);array<int,251> curve{};curve.fill(-1);
 for(auto &p:pools){for(int j=0;j<7;j++)if(j<5?p.p<=cutoffs[j]:p.o<=(j==5?100:200)){H[j]+=p.mx;SZ[j]++;SING[j]+=(p.mx==1);}}
 for(auto &u:unions){
  Bits rem{};for(int i=0;i<W;i++)rem[i]=~u[i];rem[W-1]&=(1ULL<<(N%64))-1;
  int us=pop(u);array<int,7> val{};val.fill(us);vector<int>ext;
  for(int i=4;i<(int)pools.size();i++){
   auto &p=pools[i];int r=residual(p,rem);
   for(int j=0;j<7;j++)if(j<5?p.p<=cutoffs[j]:p.o<=(j==5?100:200))val[j]+=r;
   if(p.o>100&&r>1)ext.push_back(r-1);
  }
  for(int j=0;j<7;j++){if(val[j]>B[j]){B[j]=val[j];MAXST[j]=1;}else if(val[j]==B[j])MAXST[j]++;}
  sort(ext.begin(),ext.end(),greater<int>());int pref=0;
  for(int k=0;k<=250;k++){if(k>0&&k<=(int)ext.size())pref+=ext[k-1];curve[k]=max(curve[k],val[5]+k+pref);}
 }
 cout<<"center states "<<unions.size()<<"\n";
 for(int j=0;j<7;j++)cout<<"case "<<(j<5?cutoffs[j]:(j==5?100:200))<<" sz "<<SZ[j]<<" singleton "<<SING[j]<<" H "<<H[j]<<" B "<<B[j]<<" maximizers "<<MAXST[j]<<"\n";
 for(int k=0;k<=250;k++)cout<<"curve "<<k<<" "<<curve[k]<<"\n";
 for(auto &p:pools)if(p.p>1000000&&p.mx>1)cout<<"new heavy "<<p.p<<" ord "<<p.o<<" mx "<<p.mx<<"\n";
}
