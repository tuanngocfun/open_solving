#include <gmpxx.h>
#include <array>
#include <numeric>
#include <iostream>
#include <vector>
// Build primitive common-order support by stripping gcd with the
// product of maximal-proper-divisor gcds, removing full valuations.
mpz_class power(unsigned b,unsigned e) {mpz_class a;mpz_ui_pow_ui(a.get_mpz_t(),b,e);return a;}
mpz_class gcd(const mpz_class& a,const mpz_class& b) {mpz_class c;mpz_gcd(c.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());return c;}
std::vector<unsigned> divisors(unsigned n) {std::vector<unsigned> out;for(unsigned d=2; d*d<=n; ++d)if(n%d==0){out.push_back(d);do{n/=d;}while(n%d==0);}if(n>1)out.push_back(n);return out;}
mpz_class primitive(unsigned e){
  mpz_class g=gcd(power(2,e)-1,power(3,e)-1);
  if(g==1)return g;
  mpz_class bad=1;
  for(auto d:divisors(e))bad*=gcd(gcd(g,power(2,e/d)-1),power(3,e/d)-1);
  for(mpz_class h=gcd(g,bad);h>1;h=gcd(g,bad))g/=h;
  return g;
}
unsigned cap(const mpz_class& f,unsigned e) {
 unsigned s=std::lcm(e,2u),n=0;mpz_class prod=1;
 while(prod*(1+s*(n+1))<=f) {++n;prod*=1+s*n;}
 return n;
}
int main(){for(unsigned q:{17u,19u,23u,29u})for(unsigned k=1;k<=1000;++k){
 unsigned e=q*k;mpz_class g=primitive(e);
 std::array<mpz_class,4> constraints{power(3,k)-1,power(2,k)-1,power(3,k)-power(2,k),power(6,k)-1};
 std::cout<<q<<" "<<k;
 for(auto const& c:constraints)std::cout<<" "<<cap(gcd(g,c),e);
 std::cout<<"\n";
}}
