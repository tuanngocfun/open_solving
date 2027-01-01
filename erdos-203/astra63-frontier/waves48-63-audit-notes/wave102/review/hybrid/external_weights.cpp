#include <iostream>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <cstdlib>
int main(int argc,char**argv){
 int cap=argc>1?std::atoi(argv[1]):200000;
 std::vector<bool> isprime(cap+1,true); isprime[0]=isprime[1]=false;
 for(int p=2;p<=cap/p;++p)if(isprime[p])for(int j=p*p;j<=cap;j+=p)isprime[j]=false;
 for(int q=5;q<=cap;++q)if(isprime[q]){
  std::vector<int> p2(40,1),p3(50,1);
  for(int i=1;i<40;++i)p2[i]=(2*p2[i-1])%q;
  for(int j=1;j<50;++j)p3[j]=(3*p3[j-1])%q;
  std::unordered_map<int,int> counts; counts.reserve(2048);
  int w=0;
  for(int a:p2)for(int b:p3){int r=(1LL*a*b)%q;w=std::max(w,++counts[r]);}
  std::cout<<q<<' '<<w<<'\n';
 }
}
