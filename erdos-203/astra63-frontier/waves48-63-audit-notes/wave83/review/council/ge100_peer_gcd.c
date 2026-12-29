#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
int main(int argc,char **argv){
 mpz_t a,b,r,g;mpz_inits(a,b,r,g,NULL);
 for(int i=1;i<argc;i++){
  unsigned long L=strtoul(argv[i],NULL,10);
  if(!L) return 2;
  mpz_ui_pow_ui(a,2,L);mpz_sub_ui(a,a,1);
  mpz_ui_pow_ui(b,3,L);mpz_sub_ui(b,b,1);
  mpz_mod(r,b,a);mpz_gcd(g,a,r);gmp_printf("%lu %Zx\n",L,g);fflush(stdout);
 }
 mpz_clears(a,b,r,g,NULL);
 return 0;
}
