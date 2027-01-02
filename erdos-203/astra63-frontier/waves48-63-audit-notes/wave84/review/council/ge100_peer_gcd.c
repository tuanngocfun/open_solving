#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
int main(int argc, char **argv) {
 mpz_t M, rem, G, b; mpz_inits(M,rem,G,b,NULL); mpz_set_ui(b,3);
 for(int i=1;i<argc;i++){
  unsigned long L=strtoul(argv[i],NULL,10);
  mpz_set_ui(M,1); mpz_mul_2exp(M,M,L); mpz_sub_ui(M,M,1);
  mpz_ui_pow_ui(rem,3,L); mpz_sub_ui(rem,rem,1); mpz_mod(rem,rem,M);
  mpz_gcd(G,M,rem); gmp_printf("%lu %Zx\n",L,G); fflush(stdout);
 }
 mpz_clears(M,rem,G,b,NULL);
}
