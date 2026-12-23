#include <gmp.h>
#include <cstdio>
int main(){unsigned long L;mpz_t a,b,g;mpz_inits(a,b,g,NULL);while(scanf("%lu",&L)==1){mpz_set_ui(a,1);mpz_mul_2exp(a,a,L);mpz_sub_ui(a,a,1);mpz_ui_pow_ui(b,3,L);mpz_sub_ui(b,b,1);mpz_gcd(g,a,b);printf("%lu ",L);mpz_out_str(stdout,16,g);puts("");}mpz_clears(a,b,g,NULL);}
