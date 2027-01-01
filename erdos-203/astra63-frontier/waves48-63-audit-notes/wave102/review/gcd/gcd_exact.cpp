// Independent GMP proof: use 2^L-1 modulus and Mersenne folding of 3^L-1.
#include <gmp.h>
#include <cstdio>
#include <cstdlib>
#include <ctime>
int main(){
    unsigned long L;
    mpz_t expected,M,N,high,low,G;
    mpz_inits(expected,M,N,high,low,G,nullptr);
    if(std::scanf("%lu",&L)!=1 || gmp_scanf("%Zd",expected)!=1 || L<1 || mpz_sgn(expected)<1){std::fprintf(stderr,"input error\n");return 2;}
    const std::clock_t start=std::clock();
    mpz_ui_pow_ui(M,2,L);
    mpz_sub_ui(M,M,1);
    mpz_ui_pow_ui(N,3,L);
    mpz_sub_ui(N,N,1);
    // N < 2^(2L). Folding by 2^L ≡ 1 mod M produces a residue congruent to N.
    mpz_tdiv_q_2exp(high,N,L);
    mpz_tdiv_r_2exp(low,N,L);
    mpz_add(N,high,low);
    mpz_gcd(G,M,N);
    const int match=mpz_cmp(G,expected)==0;
    std::printf("{\"L\":%lu,\"bit_length\":%zu,\"full_equality\":%s,\"cpu_seconds\":%.6f}\n",L,mpz_sizeinbase(G,2),match?"true":"false",double(std::clock()-start)/CLOCKS_PER_SEC);
    mpz_clears(expected,M,N,high,low,G,nullptr);
    return match?0:3;
}
