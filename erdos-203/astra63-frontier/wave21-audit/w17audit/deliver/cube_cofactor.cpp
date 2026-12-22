#include <gmpxx.h>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <atomic>
#ifdef _OPENMP
#include <omp.h>
#endif
struct job { unsigned long e; std::vector<unsigned long> ps; };
bool check(job const& j) {
  unsigned long e=j.e;
  mpz_class m=(mpz_class(1)<<e)-1,r,u,v,t,three=3;
  mpz_ui_pow_ui(u.get_mpz_t(),3,e);u-=1;
  mpz_gcd(r.get_mpz_t(),m.get_mpz_t(),u.get_mpz_t());
  unsigned long n=e;std::vector<unsigned long> divisors;
  for(unsigned long q=2;q*q<=n;++q){if(n%q)continue;divisors.push_back(q);while(n%q==0)n/=q;}
  if(n>1)divisors.push_back(n);
  for(unsigned long q:divisors){
   if(r==1)break;
   while(r>1){
    mpz_ui_pow_ui(u.get_mpz_t(),2,e/q);u-=1;
    mpz_powm_ui(v.get_mpz_t(),three.get_mpz_t(),e/q,r.get_mpz_t());v-=1;
    mpz_gcd(t.get_mpz_t(),r.get_mpz_t(),u.get_mpz_t());
    mpz_gcd(t.get_mpz_t(),t.get_mpz_t(),v.get_mpz_t());
    if(t==1)break;r/=t;
   }
  }
  for(auto p:j.ps){if(!mpz_divisible_ui_p(r.get_mpz_t(),p))return false;while(mpz_divisible_ui_p(r.get_mpz_t(),p))r/=p;}
  return r==1;
}
int main(int argc,char**argv){
 if(argc!=2)return 2;
 std::ifstream in(argv[1]);if(!in)return 2;
 std::vector<job> jobs;
 unsigned long e;int k;
 while(in>>e>>k){if(e<40001 || k<0)return 2;job j{e,std::vector<unsigned long>(k)};for(auto& p:j.ps)if(!(in>>p)||p<2)return 2;jobs.push_back(j);}
 if(!in.eof())return 2;
 std::atomic<size_t> count{0};std::atomic<size_t> failures{0};
 #pragma omp parallel for schedule(dynamic,16) num_threads(4)
 for(long long i=0;i<(long long)jobs.size();++i){
  if(!check(jobs[i])){
   ++failures;
   #pragma omp critical
   std::cerr<<"FAIL cofactor e="<<jobs[i].e<<"\n";
  }
  size_t c=++count;if(c%5000==0){
   #pragma omp critical
   std::cout<<"cofactors "<<c<<std::endl;
  }
 }
 if(failures)return 1;
 std::cout<<"PASS "<<count<<" primitive gcd cofactors\n";
}
