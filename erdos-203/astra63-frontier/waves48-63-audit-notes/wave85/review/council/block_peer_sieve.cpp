#include <iostream>
#include <vector>
#include <cstdint>
#include <numeric>
using namespace std;
int64_t mpow(int64_t a,int64_t n,int64_t m){int64_t r=1;while(n){if(n&1)r=r*a%m;a=a*a%m;n/=2;}return r;}
int main(){constexpr int N=22000000,L=10137600;vector<bool> composite(N+1);for(int p=2;p*p<=N;p++)if(!composite[p])for(int j=p*p;j<=N;j+=p)composite[j]=true;
vector<int> divs;for(int d=1;d*d<=L;++d)if(L%d==0){divs.push_back(d);if(d*d!=L)divs.push_back(L/d);}
for(int p=5;p<=N;p++)if(!composite[p]){int e=gcd(L,p-1);if(mpow(2,e,p)!=1||mpow(3,e,p)!=1)continue;int rem=e;for(int z=2;z*z<=rem;z++)if(rem%z==0){while(rem%z==0)rem/=z;while(e%z==0&&mpow(2,e/z,p)==1&&mpow(3,e/z,p)==1)e/=z;}if(rem>1)while(e%rem==0&&mpow(2,e/rem,p)==1&&mpow(3,e/rem,p)==1)e/=rem;cout<<p<<" "<<e<<"\n";}
}
