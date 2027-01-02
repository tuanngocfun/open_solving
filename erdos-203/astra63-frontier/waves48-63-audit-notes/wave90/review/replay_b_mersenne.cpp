#include <gmpxx.h>
#include <iostream>
static void fold(mpz_class& x,const mpz_class& m,unsigned long L) {
  mpz_class lo,hi;
  while(mpz_sizeinbase(x.get_mpz_t(),2)>L) {
    mpz_tdiv_r_2exp(lo.get_mpz_t(),x.get_mpz_t(),L);
    mpz_tdiv_q_2exp(hi.get_mpz_t(),x.get_mpz_t(),L);
    x=lo+hi;
  }
  if(x==m)x=0;
}
int main(){unsigned long L;while(std::cin>>L){
  mpz_class x=1,y,g,h,r=1,b=3;
  mpz_mul_2exp(x.get_mpz_t(),x.get_mpz_t(),L);--x;
  mpz_ui_pow_ui(y.get_mpz_t(),3,L);--y;
  mpz_gcd(g.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());
  // LSB-first repeated squaring; reduce by repeated folding modulo 2^L-1.
  auto j=L;
  while(j){if(j&1){r*=b;fold(r,x,L);}j>>=1;if(j){b*=b;fold(b,x,L);}}
  --r;mpz_gcd(h.get_mpz_t(),x.get_mpz_t(),r.get_mpz_t());
  std::cout<<L<<" "<<g.get_str(16)<<" "<<h.get_str(16)<<std::endl;
}}
