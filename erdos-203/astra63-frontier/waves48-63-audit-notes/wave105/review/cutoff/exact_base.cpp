#include <gmpxx.h>
#include <iostream>
#include <fstream>
#include <set>
#include <string>
bool prime(unsigned long x){if(x<2)return false; for(unsigned long d=2;d<=x/d;d++)if(x%d==0)return false;return true;}
int main(){
std::ifstream in("basepool_prior.txt"); unsigned long L,p,n;
while(in>>L>>n){std::set<unsigned long> s;mpz_class a,b,g; mpz_ui_pow_ui(a.get_mpz_t(),2,L); a-=1;mpz_ui_pow_ui(b.get_mpz_t(),3,L);b-=1;mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());std::cout<<"L "<<L<<" gcd bits "<<mpz_sizeinbase(g.get_mpz_t(),2)<<"\n";
for(unsigned long i=0;i<n;i++){if(!(in>>p)||!prime(p)||!s.insert(p).second)return 1;unsigned v=0;while(mpz_divisible_ui_p(g.get_mpz_t(),p)){g/=p;v++;}if(!v)return 2;std::cout<<L<<" "<<p<<" "<<v<<"\n";}
if(g!=1){return 3;}std::cout<<"complete "<<s.size()<<" remainder "<<g<<"\n";}}
