#include <fstream>
#include <algorithm>
#include <iostream>
#include <numeric>
#include <vector>
#include <stdexcept>
using I=long long;
int power(I a,int e,int p){I t=1;while(e){if(e&1)t=t*a%p;a=a*a%p;e>>=1;}return t;}
int main(int argc, char** argv){
  if(argc!=3)throw std::runtime_error("usage: census FULL_TSV ODD_TSV");
  std::ofstream full(argv[1]), idx2(argv[2]);
  if(!full||!idx2)throw std::runtime_error("cannot write temporary census");
  const int E=16000000, M=2*E+1;
  std::vector<int> least(M+1,0),ps;
  for(int i=2;i<=M;++i){
    if(!least[i]){least[i]=i;ps.push_back(i);}
    for(int r:ps){if(r>least[i]||r>M/i)break;least[r*i]=r;}
  }
  long long counts[2][2]{};
  for(int p:ps){
    if(p<=3||p%24==1)continue;
    const bool odd=p%24==23;
    const int e=(p-1)/(1+odd);
    if(e>E)continue;
    int n=e;std::vector<int> f;
    while(n>1){int q=least[n];f.push_back(q);while(n%q==0)n/=q;}
    const int q=f.back();
    if(q<5 || q>499 || (q>127&&e>4000000))continue;
    if(power(2,e,p)!=1||power(3,e,p)!=1)continue;
    auto ord=[&](int a){int d=e;for(int r:f)while(d%r==0&&power(a,d/r,p)==1)d/=r;return d;};
    if(std::lcm(ord(2),ord(3))!=e)continue;
    const int d=e%24;
    if(odd?(e%12!=11||e%5==2||e%7==3):
           ((d!=4&&d!=6&&d!=10&&d!=12&&d!=16&&d!=18)||e%5==4||e%7==6))
      throw std::runtime_error("wheel omits genuine row");
    counts[odd][q>127]++;
    (odd ? idx2 : full) << p << '\t' << e << '\n';
  }
  full.close(); idx2.close();
  if(!full||!idx2)throw std::runtime_error("incomplete temporary census");
  if(counts[0][0]!=35749||counts[0][1]!=29589||counts[1][0]!=4422||counts[1][1]!=6282)
    throw std::runtime_error("prime-first census regression");
  std::cout<<counts[0][0]<<" "<<counts[0][1]<<" "<<counts[1][0]<<" "<<counts[1][1]<<"\n";
}
