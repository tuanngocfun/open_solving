#include <gmp.h>
#include <cstdio>
int main(){
 unsigned long L; mpz_t x,y,z,g; mpz_inits(x,y,z,g,NULL);
 while(scanf("%lu",&L)==1) {
  if(L==0)return 1;
  mpz_set_ui(x,1);mpz_mul_2exp(x,x,L);mpz_sub_ui(x,x,1);
  mpz_ui_pow_ui(y,3,L);mpz_sub_ui(y,y,1);mpz_mod(z,y,x);mpz_gcd(g,x,z);
  gmp_printf("%lu %Zx\n",L,g);
 }
 mpz_clears(x,y,z,g,NULL);
}
