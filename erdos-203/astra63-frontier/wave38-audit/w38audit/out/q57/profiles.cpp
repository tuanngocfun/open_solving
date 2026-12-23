#include <iostream>
#include <vector>
#include <unordered_set>
#include <algorithm>
#include <cstdint>
using namespace std;
using U=uint64_t;
int q,g;
vector<vector<U>> lines;
vector<int> dirs;
vector<unordered_set<U>> out;
void visit(const vector<int>& a,int i,U mask,int i2) {
 if(i==(int)a.size()){
  U code=__builtin_popcountll(mask);
  for(int j=0;j<=q;j++){
   int b=0;
   for(U l:lines[j])b=max(b,__builtin_popcountll(l&~mask));
   code|=((U)b)<<(6+3*j);
  }
  out[a.size()].insert(code);return;
 }
 int n=(i==0||i==i2)?1:q;
 for(int c=0;c<n;c++) visit(a,i+1,mask|lines[dirs[a[i]]][c],i2);
}
int main(){
 cin>>q>>g;dirs.resize(g);for(int &x:dirs)cin>>x;
 lines.assign(q+1,vector<U>(q));
 for(int x=0;x<q;x++)for(int y=0;y<q;y++)for(int j=0;j<=q;j++){
   int c=j==q?y:(x+j*y)%q;lines[j][c]|=U(1)<<(q*x+y);
 }
 out.resize(g+1);
 for(int s=0;s<(1<<g);s++){
  vector<int>a;for(int i=0;i<g;i++)if(s>>i&1)a.push_back(i);
  int i2=-1;for(int i=1;i<(int)a.size();i++)if(dirs[a[i]]!=dirs[a[0]]){i2=i;break;}
  visit(a,0,0,i2);
 }
 for(int k=0;k<=g;k++){cout<<k<<" "<<out[k].size()<<"\n";for(U c:out[k]){cout<<(c&63);for(int j=0;j<=q;j++)cout<<" "<<((c>>(6+3*j))&7);cout<<"\n";}}
}
