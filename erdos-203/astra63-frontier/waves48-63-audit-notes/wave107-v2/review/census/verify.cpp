#include <gmpxx.h>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <set>
#include <map>
#include <stdexcept>
using namespace std;
void need(bool cond,const char* msg){if(!cond)throw runtime_error(msg);}
int main(int argc,char** argv) {
 if(argc!=2) return 2;
 constexpr int M=100000;
 vector<mpz_class> prod(M+1,1),newprod(M+1,1);
 vector<int> freq(M+1,0),vsum(M+1,0),cnt(M+1,0);
 vector<unsigned long> maxp(M+1,0);
 vector<pair<unsigned long,int>> pool;
 set<unsigned long> seen;
 ifstream f(argv[1]); string line; getline(f,line); need(line=="d\tp\tmultiplicity","header");
 vector<int> primes; vector<bool> sieve(60001,true);
 for(int i=2;i<=60000;++i)if(sieve[i]){primes.push_back(i);if(i<=60000/i)for(int j=i*i;j<=60000;j+=i)sieve[j]=false;}
 int e,m,prev=0; unsigned long p,prevp=0;
 while(getline(f,line)){
  istringstream ss(line); string trailing; need(bool(ss>>e>>p>>m)&&!(ss>>trailing),"row");
  need(e>0&&e<=M&&m>0&&m<=100&&p>3&&p<3600000000UL,"range");
  need((e>prev)||(e==prev&&p>prevp),"sort");
  need(seen.insert(p).second,"duplicate prime");prev=e;prevp=p;
  for(auto q:primes){if((unsigned long)q>p/(unsigned long)q)break;need(p%q!=0,"composite");}
  need((p-1)%e==0,"order divides p-1");
  mpz_class pm=p,x=2,y=3,a,b;
  mpz_powm_ui(a.get_mpz_t(),x.get_mpz_t(),e,pm.get_mpz_t());
  mpz_powm_ui(b.get_mpz_t(),y.get_mpz_t(),e,pm.get_mpz_t());
  need(a==1&&b==1,"not joint order");
  int r=e; for(int q:primes){if(q>r/q)break;if(r%q==0){
   mpz_powm_ui(a.get_mpz_t(),x.get_mpz_t(),e/q,pm.get_mpz_t());
   mpz_powm_ui(b.get_mpz_t(),y.get_mpz_t(),e/q,pm.get_mpz_t());
   need(a!=1||b!=1,"nonminimum order");while(r%q==0)r/=q;
  }}
  if(r>1){mpz_powm_ui(a.get_mpz_t(),x.get_mpz_t(),e/r,pm.get_mpz_t());mpz_powm_ui(b.get_mpz_t(),y.get_mpz_t(),e/r,pm.get_mpz_t());need(a!=1||b!=1,"nonminimum final");}
  for(int d=e;d<=M;d+=e){unsigned long k=d/e;int t=m;while(k%p==0){++t;k/=p;}mpz_class pp;mpz_ui_pow_ui(pp.get_mpz_t(),p,t);prod[d]*=pp;freq[d]++;vsum[d]+=t;if(d==e)newprod[d]*=pp;}
  cnt[e]++;maxp[e]=max(maxp[e],p);pool.emplace_back(p,e);
 }
 cout<<"verified primality and minimum order "<<seen.size()<<"\n"<<flush;
 sort(pool.begin(),pool.end());for(auto [pp,ee]:pool)if(ee<=60000)cerr<<pp<<" "<<ee<<"\n";
 mpz_class a=1,b=1,g,am,bm; int maxraw=0,maxnew=0,rawd=0,newd=0;long long v=0,dp=0,np=0;unsigned long largest=0;
 for(int d=1;d<=M;++d){
  a*=2;b*=3;am=a-1;bm=b-1;mpz_gcd(g.get_mpz_t(),am.get_mpz_t(),bm.get_mpz_t());
  if(g!=prod[d]){cout<<"MISMATCH "<<d<<endl;return 1;}
  auto raw=mpz_sizeinbase(g.get_mpz_t(),2);auto nb=newprod[d]==1?0:mpz_sizeinbase(newprod[d].get_mpz_t(),2);
  if(raw>(size_t)maxraw){maxraw=raw;rawd=d;}if(nb>(size_t)maxnew){maxnew=nb;newd=d;}
  v+=vsum[d];dp+=freq[d];np+=cnt[d];largest=max(largest,maxp[d]);
  if(d==35000||d==50000||d==60000||d==80000||d==100000)cout<<d<<" "<<np<<" "<<largest<<" "<<dp<<" "<<v<<" "<<maxraw<<"@"<<rawd<<" "<<maxnew<<"@"<<newd<<endl;
 }
 cout<<"PASS exact products 100000/100000"<<endl;
}
