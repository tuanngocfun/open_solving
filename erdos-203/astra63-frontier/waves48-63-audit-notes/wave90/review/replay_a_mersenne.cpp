#include <gmp.h>
#include <iostream>
// two independent routes: direct full-power GCD, low/high bit fold modular binary exponent.
void reduce(mpz_t x, mpz_srcptr m, mpz_t lo,mpz_t hi,unsigned long L){
 while(mpz_sizeinbase(x,2)>L){
   mpz_tdiv_r_2exp(lo,x,L);
   mpz_tdiv_q_2exp(hi,x,L);
   mpz_add(x,lo,hi);
 }
 if(mpz_cmp(x,m)==0)mpz_set_ui(x,0);
}
int main(){
 unsigned long L;
 mpz_t a,b,d1,d2,r,lo,hi;
 mpz_inits(a,b,d1,d2,r,lo,hi,nullptr);
 while(std::cin>>L){
   mpz_set_ui(a,1);mpz_mul_2exp(a,a,L);mpz_sub_ui(a,a,1);
   mpz_ui_pow_ui(b,3,L);mpz_sub_ui(b,b,1);mpz_gcd(d1,a,b);
   mpz_set_ui(r,1);
   for(int bit=8*sizeof(L)-1;bit>=0;--bit){
     mpz_mul(r,r,r);reduce(r,a,lo,hi,L);
     if((L>>bit)&1UL){mpz_mul_ui(r,r,3);reduce(r,a,lo,hi,L);}
   }
   mpz_sub_ui(r,r,1);mpz_gcd(d2,a,r);
   std::cout<<L<<"\t";mpz_out_str(stdout,16,d1);std::cout<<"\t";mpz_out_str(stdout,16,d2);std::cout<<"\n"<<std::flush;
 }
 mpz_clears(a,b,d1,d2,r,lo,hi,nullptr);
}
