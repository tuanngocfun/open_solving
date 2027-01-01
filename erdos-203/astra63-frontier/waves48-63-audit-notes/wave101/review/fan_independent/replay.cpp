#include <algorithm>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
#include <functional>
using namespace std;
using ull=uint64_t;
using Groups=vector<vector<int>>;
int main(){
 int rows; if(!(cin>>rows) || rows<1) return 2;
 for(int t=0;t<rows;t++){
  ull L; int n,nc,np; if(!(cin>>L>>n>>nc>>np)||n<1||nc<1||nc>np) return 2;
  vector<ull> center(nc),primes(np); for(auto &p:center)cin>>p; for(auto &p:primes)cin>>p;
  int side=1; while(side*side<=n)++side;
  vector<Groups> C(nc),leaf;
  int H=0;
  for(auto p:primes){
   map<ull,vector<int>> classes;
   ull a=1,b=1;
   for(int i=0;i<n;++i){
    if(i%side==0){if(i>0)a=a*2%p;b=1;}
    classes[(static_cast<__uint128_t>(a)*b)%p].push_back(i);b=b*3%p;
   }
   Groups g; for(auto &kv:classes)g.push_back(move(kv.second));
   sort(g.begin(),g.end(),[](const auto&x,const auto&y){return x.size()>y.size();});
   H+=int(g.front().size());
   auto it=find(center.begin(),center.end(),p);
   if(it==center.end())leaf.push_back(move(g));else{g.push_back({});C[it-center.begin()]=move(g);}
  }
  for(auto &g:C)if(g.empty())return 2;
  vector<int> cover(n,0); int B=-1; long long assignments=0;
  function<void(int,int)> dfs=[&](int d,int u){
    if(d==nc){
      ++assignments; int bound=u;
      for(auto &g:leaf){int best=0;for(auto &v:g){if(int(v.size())<=best)break;int res=0;for(int j:v)res+=cover[j]==0;best=max(best,res);}bound+=best;}
      B=max(B,bound);return;
    }
    for(auto &g:C[d]){int nu=u;for(int j:g){if(cover[j]++==0)++nu;}dfs(d+1,nu);for(int j:g)--cover[j];}
  };dfs(0,0);
  cout<<L<<' '<<n<<' '<<H<<' '<<B<<' '<<H-B<<' '<<n-B<<' '<<assignments<<'\n';
 }
}
