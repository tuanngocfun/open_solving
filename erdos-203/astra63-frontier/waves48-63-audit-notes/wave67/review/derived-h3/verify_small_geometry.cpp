#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <set>
#include <vector>
using namespace std;
using U=uint32_t;
int q,m,a,b,c,d;
U full;
vector<U> image[20];
vector<U> nsets[20];
vector<int> sums;
using Cover=array<U,4>;
set<Cover> covers;

int pop(U x){return __builtin_popcount(x);}
int at(U x){return __builtin_ctz(x);}
U dilate(U x,int l){U out=0;while(x){int i=at(x);x&=x-1;out|=1u<<((l*i)%q);}return out;}
bool direct(const Cover &v){for(int x=0;x<q;x++)if((v[0]>>x)&1)for(int y=0;y<q;y++)if((v[1]>>y)&1)if(!((v[2]>>((x+y)%q))&1)&&!((v[3]>>((x+m*y)%q))&1))return false;return true;}
struct Neigh{U bits;int s;};
Neigh neigh[20];
void expand_D(U used,U pool,int left,U C,U A,U B){
 if(left<0||pop(pool)<left)return;
 if(!left){if(sums[used]==0){Cover r={A,B,C,used};if(!direct(r))throw 1;covers.insert(r);}return;}
 while(pop(pool)>=left){U bit=pool&(-pool);pool-=bit;expand_D(used|bit,pool,left-1,C,A,B);}
}
void dfs(int i,int left,U picked,U used,U A,U B){
 if(!left){if(sums[picked]==0)expand_D(used,full^used,d-pop(used),full^picked,A,B);return;}
 for(int j=i;j+left<=q;j++){
  U next=used|neigh[j].bits;
  if(pop(next)<=d)dfs(j+1,left-1,picked|(1u<<neigh[j].s),next,A,B);
 }
}
void run(int aa,int bb,int cc,int dd,int qq,int mm){
 a=aa;b=bb;c=cc;d=dd;q=qq;m=mm;full=(1u<<q)-1;covers.clear();
 sums.assign(full+1,0);
 for(int k=0;k<20;k++)nsets[k].clear();
 for(U x=1;x<=full;x++){sums[x]=(sums[x&(x-1)]+at(x))%q;if(!sums[x])nsets[pop(x)].push_back(x);}
 for(int s=0;s<q;s++){image[s].assign(full+1,0);for(U x=1;x<=full;x++)image[s][x]=image[s][x&(x-1)]|(1u<<((s+(m-1)*at(x))%q));}
 // Dilation acts freely or with stabilizers on each A. Enumerate a canonical A,
 // B raw, and all C,D; then expand each A representative by all Fq*.
 uint64_t pair_count=0, reps=0;
 for(U A:nsets[a]){
  bool canonical=true;
  for(int l=2;l<q;l++)if(dilate(A,l)<A){canonical=false;break;}
  if(!canonical)continue;
  reps++;
  U invA[20]={0};
  for(int s=0;s<q;s++)for(int y=0;y<q;y++)if((A>>((s+q-y)%q))&1)invA[s]|=1u<<y;
  for(U B:nsets[b]){
   pair_count++;
   int good=0;
   for(int s=0;s<q;s++){
    U bits=image[s][invA[s]&B];
    if(pop(bits)<=d)neigh[good++]={bits,s};
   }
   if(good<q-c)continue;
   // pad with an impossible sentinel, permitting DFS to retain its q bound.
   for(int j=good;j<q;j++)neigh[j]={full,0};
   sort(neigh,neigh+good,[](const auto &x,const auto &y){return pop(x.bits)<pop(y.bits);});
   dfs(0,q-c,0,0,A,B);
  }
 }
 set<Cover> expanded;
 for(const auto &r:covers)for(int l=1;l<q;l++){Cover v={dilate(r[0],l),dilate(r[1],l),dilate(r[2],l),dilate(r[3],l)};if(!direct(v))throw 2;expanded.insert(v);}
 vector<int> orbits;
 auto unseen=expanded;
 while(!unseen.empty()){auto r=*unseen.begin();set<Cover> o;for(int l=1;l<q;l++)o.insert({dilate(r[0],l),dilate(r[1],l),dilate(r[2],l),dilate(r[3],l)});orbits.push_back(o.size());for(const auto &v:o)if(!unseen.erase(v))throw 3;}
 sort(orbits.begin(),orbits.end());
 cout<<"case "<<a<<","<<b<<","<<c<<","<<d<<" q="<<q<<" m="<<m<<" A_reps="<<reps<<" AB_pairs="<<pair_count<<" covers="<<expanded.size()<<" orbits=";for(int v:orbits)cout<<v<<",";cout<<endl;
 // All reconstructed normalized sets, exact bitmasks.
 for(const auto &v:expanded)cout<<"cover "<<q<<" "<<m<<" "<<a<<" "<<b<<" "<<c<<" "<<d<<" "<<v[0]<<" "<<v[1]<<" "<<v[2]<<" "<<v[3]<<"\n";
 cout<<flush;
}
int main(){run(4,11,7,6,13,2);run(6,11,9,6,17,9);run(8,11,14,3,17,9);run(8,11,14,3,17,15);run(8,11,11,6,17,9);run(8,11,9,8,19,10);run(10,11,11,8,19,10);}
