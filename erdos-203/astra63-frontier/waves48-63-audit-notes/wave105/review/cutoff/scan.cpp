#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <stdexcept>
#include <numeric>
using namespace std;
struct Record{uint32_t base, flags; vector<vector<uint16_t>> groups;};
template<typename T> void get(ifstream& f,T& x){f.read(reinterpret_cast<char*>(&x),sizeof x); if(!f)throw runtime_error("short read");}
int main(){
 ifstream f("groups.bin",ios::binary);uint32_t n;get(f,n);vector<Record> v(n);
 for(auto& r:v){uint32_t m;get(f,r.base);get(f,r.flags);get(f,m);r.groups.resize(m);for(auto &g:r.groups){uint16_t k;get(f,k);g.resize(k);for(auto& x:g)get(f,x);}sort(r.groups.begin(),r.groups.end(),[](const auto& a,const auto& b){return a.size()>b.size();});}
 array<int,4> p{5,7,11,13};
 array<vector<int>,4> vals;for(int j=0;j<4;j++){for(int a=0,x=1;a<40;a++,x=x*2%p[j])for(int b=0,y=1;b<50;b++,y=y*3%p[j])vals[j].push_back(x*y%p[j]);}
 struct Case{int base,q,cap,k;int b=-1,bnext=-1;array<int,4> r{},rn{};};
 array<Case,8> cs{{{0,1000,1,46},{0,1000,0,46},{1,1000,1,74},{1,1000,0,74},{2,500,1,62},{2,500,0,62},{2,1000,1,75},{2,1000,0,74}}};
 int N=0;array<uint8_t,2000> t{};array<int,3> singleton{28,11,11}; 
 for(int a=0;a<5;a++)for(int b=0;b<7;b++)for(int c=0;c<11;c++)for(int d=0;d<13;d++){
 array<int,4> rr{a,b,c,d};N++;int U=0;for(int s=0;s<2000;s++){t[s]=(vals[0][s]!=a&&vals[1][s]!=b&&vals[2][s]!=c&&vals[3][s]!=d);U+=!t[s];}
 array<int,3> tail=singleton; array<array<int,2001>,8> hist{};
 if(U==2000)tail.fill(0);
 else for(const auto& r:v){if(r.flags&8)continue;int best=1;for(const auto& g:r.groups){if((int)g.size()<=best)break;int w=0;for(auto s:g)w+=t[s];best=max(best,w);}
 for(int j=0;j<3;j++)if(r.base&(1u<<j))tail[j]+=best;
 for(int j=0;j<8;j++){const auto& z=cs[j];if((r.base&(1u<<z.base))||(z.cap&&(r.flags&4)))continue;if(z.q==1000?!(r.flags&2):!(r.flags&1))continue;hist[j][best-1]++;}}
 for(int j=0;j<8;j++){auto& z=cs[j];int ext=0;int need=z.k+1;int at=0,ff=0;for(int e=2000;e>=0&&need;e--){int m=min(need,hist[j][e]);for(int k=0;k<m;k++){ext+=e+1;if(--need==1)at=ext;if(need==0)ff=ext;}}if(U<2000&&need)throw runtime_error("too few heavy");int bb=U+tail[z.base]+at,bn=U+tail[z.base]+ff;if(bb>z.b){z.b=bb;z.r=rr;}if(bn>z.bnext){z.bnext=bn;z.rn=rr;}}
 }
 cout<<"states "<<N<<"\n";
 for(auto z:cs){cout<<z.base<<" "<<z.q<<" "<<z.cap<<" "<<z.k<<" "<<z.b<<" "<<z.bnext;for(int x:z.r)cout<<" "<<x;for(int x:z.rn)cout<<" "<<x;cout<<"\n";}
}
