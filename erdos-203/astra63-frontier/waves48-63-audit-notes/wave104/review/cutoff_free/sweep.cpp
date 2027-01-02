#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
#include <limits>
using namespace std;
struct Prime {
 string q;
 int cap,gt500,gt1000,w;
 vector<vector<uint16_t>> groups;
};
struct Case {
 int L,qmin;
 vector<int> base;
 vector<uint8_t> member;
 array<vector<int>,2> best;
 array<vector<vector<int>>,2> witnesses;
 array<vector<array<int,3>>,2> parts;
};
int n,P,C,T,Kmax;
vector<int> center;
vector<Prime> prime;
vector<Case> cases;
vector<uint16_t> covered;
vector<int> choice,weights;
int U=0;
uint64_t states=0;
int weight(const Prime& pp) {
 if(U==n)return 0;
 int best=1;
 for(auto& g: pp.groups){
  if(int(g.size())<=best)break;
  int s=0;
  for(uint16_t j:g)s+=(covered[j]==0);
  best=max(best,s);
 }
 return best;
}
void step(int j) {
 if(j!=C){
  auto& groups=prime[center[j]].groups;
  for(int r=-1;r<int(groups.size());r++){
   choice[j]=r;
   if(r>=0) for(auto i:groups[r])if(covered[i]++==0)U++;
   step(j+1);
   if(r>=0) for(auto i:groups[r])if(--covered[i]==0)U--;
  }
  return;
 }
 states++;
 for(int p=0;p<P;p++) weights[p]=weight(prime[p]);
 for(auto& c:cases){
  int base=U;
  for(int p:c.base)if(find(center.begin(),center.end(),p)==center.end())base+=weights[p];
  array<array<int,500>,2> hist{};
  int maxE=0;
  if(U<n)for(int p=0;p<P;p++){
   if(c.member[p] || !(c.qmin==500?prime[p].gt500:prime[p].gt1000) || weights[p]<=1)continue;
   int e=weights[p]-1;
   if(e>=500)abort();
   hist[1][e]++;
   if(prime[p].cap)hist[0][e]++;
   maxE=max(maxE,e);
  }
  for(int u=0;u<2;u++){
   int ext=0,e=maxE;
   for(int k=0;k<=Kmax;k++){
    if(k>0 && U<n){
     ext++;
     while(e>0 && hist[u][e]==0)e--;
     if(e>0){ext+=e;hist[u][e]--;}
    }
    if(base+ext>c.best[u][k]){
     c.best[u][k]=base+ext;c.witnesses[u][k]=choice;
     c.parts[u][k]={U,base-U,ext};
    }
   }
  }
 }
}
int main(){
 cin>>n>>P>>C>>T>>Kmax;
 center.resize(C);for(auto &i:center)cin>>i;
 cases.resize(T);
 for(auto& c:cases){
  int k;cin>>c.L>>c.qmin>>k;
  c.base.resize(k);c.member.resize(P);
  for(auto& p:c.base){cin>>p;c.member[p]=1;}
  for(int u=0;u<2;u++){
   c.best[u].assign(Kmax+1,-1);
   c.witnesses[u].resize(Kmax+1);
   c.parts[u].resize(Kmax+1);
  }
 }
 prime.resize(P);
 for(auto& p:prime){
  int ng;cin>>p.q>>p.cap>>p.gt500>>p.gt1000>>p.w>>ng;
  p.groups.resize(ng);
  for(auto& g:p.groups){int sz;cin>>sz;g.resize(sz);for(auto& i:g)cin>>i;}
 }
 if(!cin)return 2;
 covered.resize(n);weights.resize(P);choice.resize(C);
 step(0);
 cout<<"states "<<states<<"\n";
 for(auto& c:cases){
  for(int u=0;u<2;u++){
   cout<<c.L<<" "<<c.qmin<<" "<<(u?"all":"200k")<<"\n";
   for(int k=0;k<=Kmax;k++){
    cout<<"K "<<k<<" B "<<c.best[u][k]<<" parts ";
    for(int x:c.parts[u][k])cout<<x<<" ";
    cout<<"state ";for(int x:c.witnesses[u][k])cout<<x<<" ";cout<<"\n";
   }
  }
 }
}
