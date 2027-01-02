#include <gmpxx.h>
#include <iostream>
#include <chrono>
int main() {
  unsigned long L,n,p,v;
  unsigned count=0, bad=0;
  while (std::cin>>L>>n) {
    auto start=std::chrono::steady_clock::now();
    mpz_class prod=1,t,G,A,B;
    for(unsigned long i=0;i<n;i++) {
      if(!(std::cin>>p>>v)) return 2;
      mpz_ui_pow_ui(t.get_mpz_t(),p,v);
      prod*=t;
    }
    mpz_ui_pow_ui(A.get_mpz_t(),2,L);
    A-=1;
    mpz_ui_pow_ui(B.get_mpz_t(),3,L);
    B-=1;
    mpz_gcd(G.get_mpz_t(),A.get_mpz_t(),B.get_mpz_t());
    bool ok=G==prod;
    count++; bad+=!ok;
    auto d=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    std::cout << L << '\t' << n << '\t' << mpz_sizeinbase(G.get_mpz_t(),2) << '\t' << ok << '\t' << d << '\n' << std::flush;
  }
  std::cerr<<"rows="<<count<<" mismatches="<<bad<<"\n";
  return count!=97 || bad;
}
