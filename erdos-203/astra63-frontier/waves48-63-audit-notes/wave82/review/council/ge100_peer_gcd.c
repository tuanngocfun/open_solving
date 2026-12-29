#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
int main(void){
  const unsigned long periods[]={10057320,10515600,10932480};
  mpz_t a,b,remainder,g;
  mpz_inits(a,b,remainder,g,NULL);
  for(int i=0;i<3;i++){
    unsigned long n=periods[i];
    mpz_set_ui(a,1);
    mpz_mul_2exp(a,a,n);
    mpz_sub_ui(a,a,1);
    mpz_ui_pow_ui(b,3,n);
    mpz_sub_ui(b,b,1);
    mpz_mod(remainder,b,a);
    mpz_gcd(g,remainder,a);
    gmp_printf("%lu %Zx\n",n,g);
    fflush(stdout);
  }
  mpz_clears(a,b,remainder,g,NULL);
}
