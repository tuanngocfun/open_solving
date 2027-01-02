#include <vector>
#include <array>
#include <iostream>
#include <algorithm>
#include <string>
#include <cstdint>
using namespace std;
using U=unsigned __int128;
static constexpr int N=57;
using Mask=array<uint64_t,N>;
static Mask readm(){int n,i;cin>>n;Mask a{};while(n--){cin>>i;a[i/64]|=uint64_t(1)<<(i%64);}return a;}
static Mask uni(const Mask&a,const Mask&b){Mask c;for(int i=0;i<N;i++)c[i]=a[i]|b[i];return c;}
static unsigned cnt(const Mask&a){unsigned n=0;for(auto w:a)n+=__builtin_popcountll(w);return n;}
static unsigned disjoint(const Mask&a,const Mask&b){unsigned n=0;for(int i=0;i<N;i++)n+=__builtin_popcountll(a[i]&~b[i]);return n;}
static U parse(string s){U n=0;for(char c:s)n=n*10+c-'0';return n;}
static string dec(U n){if(!n)return"0";string s;while(n){s+='0'+unsigned(n%10);n/=10;}reverse(s.begin(),s.end());return s;}
int main(){string str;int c,g,p,d;cin>>str>>c>>g;U P=parse(str);vector<vector<Mask>> centers;for(int j=0;j<c;j++){cin>>p>>d;vector<Mask> parts(1);for(int k=0;k<d;k++){Mask x=readm();if(j||k==0)parts.push_back(x);}centers.push_back(parts);}vector<pair<U,vector<Mask>>> groups;for(int j=0;j<g;j++){cin>>str>>d;vector<Mask> v;for(int k=0;k<d;k++)v.push_back(readm());groups.emplace_back(parse(str),v);}
U best=0;unsigned long states=0;for(auto &a:centers[0])for(auto &b:centers[1])for(auto &c0:centers[2])for(auto &d0:centers[3])for(auto &e:centers[4]){Mask u=uni(uni(uni(uni(a,b),c0),d0),e);U s=P*cnt(u);for(auto& grp:groups){unsigned mx=0;for(auto& f:grp.second)mx=max(mx,disjoint(f,u));s+=grp.first*mx;}best=max(best,s);states++;}
cout<<"{\"states\":"<<states<<",\"max_num\":\""<<dec(best)<<"\",\"den\":\""<<dec(P*3600)<<"\",\"strict\":"<<(best<P*3600?"true":"false")<<"}\n";
}
