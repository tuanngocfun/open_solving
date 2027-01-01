#include <algorithm>
#include <bitset>
#include <cstdint>
#include <iostream>
#include <queue>
#include <vector>
#include <unordered_map>
#include <set>
#include <array>
constexpr int N=2000;
using B=std::bitset<N>;
using u64=uint64_t;
using F=std::vector<std::pair<int,B>>;
F fibres(u64 q){
 std::unordered_map<u64,B> m;u64 a=1;
 for(int i=0;i<40;i++,a=a*2%q){u64 b=a;for(int j=0;j<50;j++,b=b*3%q)m[b].set(i*50+j);}
 F f;for(auto &kv:m)f.push_back({(int)kv.second.count(),kv.second});
 std::sort(f.begin(),f.end(),[](auto &x,auto &y){return x.first>y.first;});return f;
}
int wt(F const& f,B const& T){
 if(T.none())return 0;
 int w=1;for(auto &kv:f){if(kv.first<=w)break;w=std::max(w,(int)(kv.second&T).count());}return w;
}
int main(){
 std::vector<bool> prime(200001,true); prime[0]=prime[1]=false;
 for(int p=2;p*p<=200000;p++)if(prime[p])for(int j=p*p;j<=200000;j+=p)prime[j]=false;
 std::unordered_map<u64,F> cache; // Retain only heavy fibres, singleton as empty.
 for(int q=501;q<=200000;q++)if(prime[q]){
   auto f=fibres(q);if(f[0].first>1){while(f.back().first==1)f.pop_back();cache.emplace(q,std::move(f));}
 }
 auto fetch=[&](u64 q)->F {auto it=cache.find(q);if(it!=cache.end())return it->second; auto f=fibres(q);while(!f.empty()&&f.back().first==1)f.pop_back();return f;};
 std::cerr<<"heavy count "<<cache.size()<<std::endl;
 u64 L; int qmin,size,fullsize,Kprev,fixedsize;
 while(std::cin>>L>>qmin>>size>>fullsize>>Kprev>>fixedsize){
  std::vector<u64>P(fullsize),Q(fixedsize);for(auto &p:P)std::cin>>p;for(auto &q:Q)std::cin>>q;
  std::set<u64> full(P.begin(),P.end());std::vector<std::pair<int,F const*>> cand;
  for(auto& kv:cache)if(kv.first>(u64)qmin&&!full.count(kv.first))cand.push_back({kv.second[0].first,&kv.second});
  std::sort(cand.begin(),cand.end(),[](auto&a,auto&b){return a.first>b.first;});
  std::vector<F> tail;for(int i=4;i<fullsize;i++)tail.push_back(fetch(P[i]));
  std::vector<F> extfixed;for(auto q:Q)extfixed.push_back(fetch(q));
  std::array<F,4> core;for(int i=0;i<4;i++)core[i]=fibres(P[i]);
  std::vector<int> bt(Kprev+6,-1),bf(Kprev+6,-1);
  int fixt=-1,fixf=-1,assign=0;
  for(auto &a:core[0])for(auto &b:core[1])for(auto &c:core[2])for(auto &d:core[3]){
    B U=a.second|b.second|c.second|d.second; B T=~U;int w=U.count(),base_t=w,base_f=w;assign++;
    for(int i=0;i<(int)tail.size();i++){int x=wt(tail[i],T);if(i<size-4)base_t+=x;base_f+=x;}
    int ext=0;for(auto &f:extfixed)ext+=wt(f,T);
    fixt=std::max(fixt,base_t+ext);fixf=std::max(fixf,base_f+ext);
    std::priority_queue<int,std::vector<int>,std::greater<int>> heap;size_t rank=bt.size()-1;
    if(T.any())for(auto &kv:cand){if(heap.size()==rank&&kv.first-1<=heap.top())break;int x=wt(*kv.second,T)-1;if(heap.size()<rank)heap.push(x);else if(x>heap.top()){heap.pop();heap.push(x);}}
    std::vector<int> ex;while(!heap.empty()){ex.push_back(heap.top());heap.pop();}std::reverse(ex.begin(),ex.end());
    int sum=0;for(int k=0;k<(int)bt.size();k++){if(k>0&&T.any())sum+=1+(k<=(int)ex.size()?ex[k-1]:0);bt[k]=std::max(bt[k],base_t+sum);bf[k]=std::max(bf[k],base_f+sum);}
  }
  std::cout<<L<<" "<<qmin<<" "<<cand.size()<<" "<<assign<<" "<<fixt<<" "<<fixf;
  for(auto const*vec:{&bt,&bf}){int k=-1; for(int j=0;j<(int)vec->size();j++)if((*vec)[j]<N)k=j;std::cout<<" "<<k<<" "<<(*vec)[k]<<" "<<(*vec)[k+1];}
  std::cout<<std::endl;
 }
}
