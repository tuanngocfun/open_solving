#include <iostream>
#include <vector>
#include <cstdint>
#include <array>
using namespace std;
uint64_t pm(uint64_t a,uint64_t n,uint64_t p){uint64_t x=1;for(;n;n>>=1,a=a*a%p)if(n&1)x=x*a%p;return x;}
struct Stats{int p1=0,p2=0,e1=0,e2=0,one=0,delay=0,exact=0,firstone=0;};
int main(int argc,char**argv){const int N=argc>1?stoi(argv[1]):50000000;vector<bool> cmp(N+1);for(int p=2;p*(int64_t)p<=N;p++)if(!cmp[p])for(int j=p*p;j<=N;j+=p)cmp[j]=true;int pcount=0;array<int,5> qs{23,29,31,47,53};Stats stats[5];for(int p=5;p<=N;p+=2)if(!cmp[p]){++pcount;for(int i=0;i<5;i++){int q=qs[i];if((p-1)%q)continue;int n=p-1,Q=1;while(n%q==0)n/=q,Q*=q;Stats &s=stats[i];++s.p1;if(Q>q)++s.p2;uint64_t A=pm(2,n,p),B=pm(3,n,p);while(Q>1 && pm(A,Q/q,p)==1 && pm(B,Q/q,p)==1)Q/=q;if(Q==1)continue;++s.e1;if(Q>q)++s.e2;auto a=pm(A,Q/q,p),b=pm(B,Q/q,p);if(a==1 || a*b%p!=1)continue;if(Q==q){++s.one;if(!s.firstone)s.firstone=p;continue;}int m=0;for(uint64_t x=1;x!=B;x=x*A%p)++m;bool exact=A*B%p==1;if(exact)++s.exact;else ++s.delay;cout<<"W "<<q<<" "<<p<<" "<<Q<<" "<<m<<" "<<exact<<"\n";}}cout<<"N "<<N<<" "<<pcount<<"\n";for(int i=0;i<5;i++){auto s=stats[i];cout<<"S "<<qs[i]<<" "<<s.p1<<" "<<s.p2<<" "<<s.e1<<" "<<s.e2<<" "<<s.one<<" "<<s.firstone<<" "<<s.delay<<" "<<s.exact<<"\n";}}
