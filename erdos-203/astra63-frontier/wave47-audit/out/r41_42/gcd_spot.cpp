#include <gmpxx.h>
#include <fstream>
#include <iostream>
#include <set>
int main(int argc,char**argv){
 if(argc!=2)return 1;
 std::set<unsigned long> wanted={1001520,1001880,1965600,1999200,1275120,1441440};
 std::ifstream f(argv[1]); unsigned long L; std::string hx;int n=0;
 while(f>>L>>hx) if(wanted.count(L)){
  mpz_class G(hx,16),N=1,r,got,b=3;
  N<<=L; --N;
  mpz_powm_ui(r.get_mpz_t(),b.get_mpz_t(),L,N.get_mpz_t()); --r;
  mpz_gcd(got.get_mpz_t(),N.get_mpz_t(),r.get_mpz_t());
  if(got!=G){std::cerr<<"Mismatch "<<L<<"\n";return 2;}
  std::cout<<"PASS "<<L<<" bits="<<mpz_sizeinbase(got.get_mpz_t(),2)<<"\n";++n;
 }
 return n==wanted.size()?0:3;
}
