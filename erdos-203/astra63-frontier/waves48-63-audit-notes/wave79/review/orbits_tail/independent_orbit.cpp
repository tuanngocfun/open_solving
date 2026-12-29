// Independent necessary-relaxation verification: D-first exhaustive MVC enumeration,
// extra-slot support saturation, anchor-difference equations, forward modular elimination.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
#include <stdexcept>
using namespace std;
using Mask=uint64_t;
struct Pair{int c,d,a,b,sumc,sumd;};
using Row=array<int,24>;
int q,m,K,nA,nB,n;
vector<int>A,B;
vector<Pair>edges;
int mod(int x){x%=q;return x<0?x+q:x;}
int inv(int x){for(int i=1;i<q;i++)if(x*i%q==1)return i;throw runtime_error("noninvertible");}
int cnt(Mask z){return __builtin_popcountll(z);}
bool check(Mask baseC,Mask baseD,Mask ext){
 // Mandatory, exclusive incidences from base graph. Relax every repeated
 // base slot and every pair that gains new coverage, irrespective of heights.
 array<Row,24>basis{};
 array<bool,24>piv{};
 array<Row,40>anchors{};
 array<bool,40>seen{};
 for(auto &e:edges){
  bool hc=(baseC>>e.c)&1,hd=(baseD>>e.d)&1;
  if(hc==hd)continue;
  int selected=hc?e.c:q+e.d,other=hc?q+e.d:e.c;
  if(((ext>>selected)&1)||((ext>>other)&1))continue;
  Row row{};
  row[e.a]=1;row[nA+e.b]=hc?1:m;
  if(!hc)row[n-1]=B[e.b];
  row[n]=mod(-(hc?e.sumc:e.sumd)/q);
  if(!seen[selected]){seen[selected]=true;anchors[selected]=row;continue;}
  for(int j=0;j<=n;j++)row[j]=mod(row[j]-anchors[selected][j]);
  for(int j=0;j<n;j++)if(row[j]){
   if(piv[j]){
    int v=row[j];
    for(int k=j;k<=n;k++)row[k]=mod(row[k]-v*basis[j][k]);
   }else{
    int v=inv(row[j]);
    for(int k=j;k<=n;k++)row[k]=mod(row[k]*v);
    basis[j]=row;piv[j]=true;break;
   }
  }
  bool zero=true;for(int j=0;j<n;j++)if(row[j])zero=false;
  if(zero&&row[n])return false;
 }
 return true;
}
int main(){
 while(cin>>q>>m>>K>>nA>>nB){
  A.resize(nA);B.resize(nB);for(auto&x:A)cin>>x;for(auto&x:B)cin>>x;
  n=nA+nB+1;if(n>=23||q>=20)throw runtime_error("range");
  edges.clear();vector<Mask> neighD(q),neighC(q);
  for(int i=0;i<nA;i++)for(int j=0;j<nB;j++){
   int x=A[i]+B[j],y=A[i]+m*B[j];int c=x%q,d=y%q;
   edges.push_back({c,d,i,j,x,y});neighD[d]|=1ull<<c;neighC[c]|=1ull<<d;
  }
  vector<int> mvc(K),checks(K),surv(K);Mask all=(1ull<<q)-1;
  for(Mask D=0;D<=all;D++){
   Mask C=0;for(int d=0;d<q;d++)if(!((D>>d)&1))C|=neighD[d];
   int sz=cnt(C)+cnt(D);if(sz>=K)continue;
   bool min=true;for(int d=0;d<q;d++)if(((D>>d)&1)&&!(neighD[d]&~C)){min=false;break;}
   if(!min)continue;
   mvc[sz]++;
   // Distinct extra support can be padded to exactly K-1-sz. Duplicates
   // are subsumed by fully relaxing that base slot, with no other assumptions.
   int r=K-1-sz;
   auto rec=[&](auto&& self,int k,int left,Mask ext)->void{
    if(left==0){checks[sz]++;if(check(C,D,ext))surv[sz]++;return;}
    for(int i=k;i<=2*q-left;i++)self(self,i+1,left-1,ext|(1ull<<i));
   };rec(rec,0,r,0);
  }
  int M=0,N=0,S=0;for(int i=0;i<K;i++)if(mvc[i]){cout<<"q="<<q<<" k="<<i<<" mvc="<<mvc[i]<<" tests="<<checks[i]<<" survivors="<<surv[i]<<"\n";M+=mvc[i];N+=checks[i];S+=surv[i];}
  cout<<"TOTAL "<<q<<" "<<M<<" "<<N<<" "<<S<<"\n";
  if(S)throw runtime_error("nonzero relaxation survivor");
 }
}
