// Independent mathematical census for original model m*2^k*3^ell + 1, arbitrary m coprime to 6.
// Standard Eratosthenes + trial-division p-1 using sieve smallest factors.
#include <algorithm>
#include <array>
#include <cstdint>
#include <climits>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using U=uint64_t;
U modpow(U a,U n,U p){ U y=1; for(;n;n>>=1,a=a*a%p)if(n&1)y=y*a%p; return y; }
struct Bucket { int e=INT_MAX,p=-1,firstp=-1,firste=INT_MAX; void set(int n,int prime){ if(firstp<0){firstp=prime;firste=n;} if(n<e){e=n;p=prime;} } };
struct Stat { int q,d1=0,d2=0,d2odd=0; vector<Bucket> normal0,normal1; Bucket min_e,min_e_odd; Stat(int q):q(q),normal0(q),normal1(q){} };
int main(){ constexpr int M=50000000; vector<int> spf(M+1); for(int i=2;i<=M;++i)if(!spf[i]){spf[i]=i;if(1LL*i*i<=M)for(int j=i*i;j<=M;j+=i)if(!spf[j])spf[j]=i;}
 vector<Stat> out;for(int q:{5,7,11,13,17,19})out.emplace_back(q);size_t primecnt=0,oddordercnt=0; vector<int> limits={5000000,10000000,20000000,30000000,50000000}; size_t t=0;
 auto report=[&](int cap){ cout<<"cutoff "<<cap<<" primes "<<primecnt<<" odd_order "<<oddordercnt<<'\n';for(auto&s:out){cout<<"q "<<s.q<<" d1 "<<s.d1<<" d2 "<<s.d2<<" d2odd "<<s.d2odd<<" min_e "<<s.min_e.e<<" min_p "<<s.min_e.p<<" min_e_odd "<<s.min_e_odd.e<<" min_odd_p "<<s.min_e_odd.p<<'\n';
 for(auto*group:{&s.normal0,&s.normal1}){cout<<(group==&s.normal0?"G1":"G2");for(auto&b:*group)cout<<' '<<b.e<<':'<<b.p<<':'<<b.firste<<':'<<b.firstp;cout<<'\n';}}cout.flush();};
 for(int p=5;p<=M;p+=2)if(spf[p]==p){ while(t<limits.size()&&p>limits[t]){report(limits[t]);++t;} ++primecnt;
 int d=p-1, rem=d;vector<int> fac;while(rem>1){int f=spf[rem];fac.push_back(f);do rem/=f;while(rem%f==0);} 
 auto order=[&](int a){int n=d;for(int f:fac)while(n%f==0&&modpow(a,n/f,p)==1)n/=f;return n;};
 int e=lcm(order(2),order(3));if(e%2)++oddordercnt;
 for(auto&s:out){int q=s.q,q2=q*q;if(e%q)continue;if(e%q2){++s.d1;continue;}++s.d2;if(e%2)++s.d2odd;s.min_e.set(e,p);if(e%2)s.min_e_odd.set(e,p);
 U u=modpow(2,e/q2,p),v=modpow(3,e/q2,p);if(modpow(u,q,p)==1)continue; // G1,G2 covectors need A a unit.
 int b=-1;U w=1;for(int k=0;k<q2;++k,w=w*u%p)if(w==v){b=k;break;}
 if(b<0){cerr<<"log failure";return 2;} // original model plus sign: k + b*ell = c
 if(b%q==0)s.normal0[b/q].set(e,p);
 if(b%q==1)s.normal1[(b-1)/q].set(e,p);
 }
 }
 while(t<limits.size()){report(limits[t]);++t;}
}

