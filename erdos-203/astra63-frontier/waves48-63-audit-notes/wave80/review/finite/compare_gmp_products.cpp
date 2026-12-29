#include <gmpxx.h>
#include <iostream>
#include <set>
int main(){
 unsigned long L; mpz_class product; std::set<unsigned long> seen;
 while(std::cin>>L>>product){
   if(!seen.insert(L).second || L==0 || product<=0) return 2;
   mpz_class a,b,g;
   mpz_ui_pow_ui(a.get_mpz_t(),2,L); mpz_ui_pow_ui(b.get_mpz_t(),3,L);
   --a; --b; mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
   bool eq=(g==product);
   std::cout<<L<<"\t"<<mpz_sizeinbase(g.get_mpz_t(),2)<<"\t"<<(eq?"EXACT_MATCH":"MISMATCH")<<std::endl;
   if(!eq) return 1;
 }
 return seen.size()==85?0:2;
}
