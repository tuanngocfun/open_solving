#include <gmp.h>
#include <iostream>
#include <vector>
#include <string>
int main(){
 unsigned long L;
 mpz_t a,b,d1,d2,rem; mpz_inits(a,b,d1,d2,rem,nullptr);
 while(std::cin>>L){
   mpz_ui_pow_ui(a,2,L);mpz_sub_ui(a,a,1);
   mpz_ui_pow_ui(b,3,L);mpz_sub_ui(b,b,1);
   mpz_gcd(d1,a,b);
   mpz_set_ui(b,3);mpz_powm_ui(rem,b,L,a);mpz_sub_ui(rem,rem,1);
   mpz_gcd(d2,a,rem);
   std::cout<<L<<"\t";mpz_out_str(stdout,16,d1);std::cout<<"\t";mpz_out_str(stdout,16,d2);std::cout<<"\n"<<std::flush;
 }
 mpz_clears(a,b,d1,d2,rem,nullptr);
}
