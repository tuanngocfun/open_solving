#include <iostream>
#include <vector>
#include <algorithm>
#include <string>
using I=__int128_t;
std::string str(I v){std::string s;do{s+=char('0'+v%10);v/=10;}while(v); std::reverse(s.begin(),s.end());return s;}
int main(){int n; while(std::cin>>n){std::vector<std::vector<long long>> p(3,std::vector<long long>(n+1));for(auto& a:p)for(auto& x:a)if(!(std::cin>>x))return 2; const I S=1000000000000LL;I mx=0;int aa=0,bb=0,cc=0;for(int k=0;k<=n;k++)for(int j=0;j<=n-k;j++){int i=n-k-j;I a=std::min<I>(S,p[0][i]),b=std::min<I>(S,p[1][j]),c=p[2][k];I v=S*S-(S-a)*(S-b)+S*c;if(v>mx){mx=v;aa=i;bb=j;cc=k;}}std::cout<<str(mx)<<" "<<aa<<" "<<bb<<" "<<cc<<"\n";}}
