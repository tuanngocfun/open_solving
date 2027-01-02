#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
int main(int argc,char **argv){
 if(argc<2)return 2;
 mpz_t a,b,g;
 mpz_inits(a,b,g,NULL);
 for(int j=1;j<argc;j++){
   unsigned long L=strtoul(argv[j],NULL,10);
   if(!L)return 2;
   mpz_ui_pow_ui(a,2,L); mpz_sub_ui(a,a,1);
   mpz_ui_pow_ui(b,3,L); mpz_sub_ui(b,b,1);
   mpz_gcd(g,a,b); gmp_printf("%lu %Zx\n",L,g); fflush(stdout);
 }
 mpz_clears(a,b,g,NULL);
}
