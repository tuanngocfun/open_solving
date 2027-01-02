#include <array>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>
#include <stdexcept>
using namespace std;
struct R{int p,e,base; vector<vector<int>> groups;};
int main(){
 int n,cap;if(!(cin>>n>>cap)||n<=0||cap!=1100)throw runtime_error("input");
 vector<R> rec(n);for(auto &r:rec){int m;cin>>r.p>>r.e>>r.base>>m; if(r.p<5||r.e<0||r.e>cap||r.base<0||r.base>7||m<1)throw runtime_error("row");r.groups.resize(m);for(auto& g:r.groups){int k;cin>>k;if(k<1||k>2000)throw runtime_error("group");g.resize(k);for(int &i:g){cin>>i;if(i<0||i>=2000)throw runtime_error("index");}}sort(r.groups.begin(),r.groups.end(),[](auto&a,auto&b){return a.size()>b.size();});}if(!cin)throw runtime_error("read");
 array<int,4> ps{5,7,11,13};array<vector<int>,4> vals;for(int j=0;j<4;j++){for(int a=0,x=1;a<40;a++,x=x*2%ps[j])for(int b=0,y=1;b<50;b++,y=y*3%ps[j])vals[j].push_back(x*y%ps[j]);}
 const array<int,4> base={0,1,2,2},q={1000,1000,500,1000}; array<vector<int>,4> best; array<vector<array<int,4>>,4> witness;for(int j=0;j<4;j++){best[j].assign(cap+1,-1);witness[j].resize(cap+1);}
 int states=0;array<uint8_t,2000> t{};for(int a=0;a<5;a++)for(int b=0;b<7;b++)for(int c=0;c<11;c++)for(int d=0;d<13;d++){
   states++;int U=0;for(int i=0;i<2000;i++){t[i]=vals[0][i]!=a&&vals[1][i]!=b&&vals[2][i]!=c&&vals[3][i]!=d;U+=!t[i];}
   array<int,3> bsum{U,U,U};array<array<int,1101>,4> ex{};
   for(const auto& r:rec){ if(r.p==5||r.p==7||r.p==11||r.p==13)continue;int w=U==2000?0:1;
     if(U<2000)for(const auto& g:r.groups){if((int)g.size()<=w)break;int v=0;for(int i:g)v+=t[i];w=max(w,v);}
     for(int j=0;j<3;j++)if(r.base&(1<<j))bsum[j]+=w;
     if(r.e)for(int j=0;j<4;j++)if(!(r.base&(1<<base[j]))&&r.p>q[j])ex[j][r.e]+=w;
   }
   for(int j=0;j<4;j++){int val=bsum[base[j]];for(int k=0;k<=cap;k++){val+=ex[j][k];if(val>best[j][k]){best[j][k]=val;witness[j][k]={a,b,c,d};}}}
 }
 cout<<"states "<<states<<"\n";for(int j=0;j<4;j++)for(int k=0;k<=cap;k++){cout<<j<<" "<<k<<" "<<best[j][k];for(int r:witness[j][k])cout<<" "<<r;cout<<"\n";}
}
