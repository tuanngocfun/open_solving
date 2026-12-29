#include <gmpxx.h>
#include <iostream>
#include <vector>
#include <array>
#include <numeric>
#include <string>
#include <cstdlib>

mpz_class power(unsigned b, unsigned e) { mpz_class out; mpz_ui_pow_ui(out.get_mpz_t(),b,e); return out; }
mpz_class gcd(const mpz_class &a, const mpz_class &b) {mpz_class out;mpz_gcd(out.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());return out;}
std::vector<unsigned> pf(unsigned a){std::vector<unsigned> out; for(unsigned d=2;d*d<=a;++d){if(a%d==0){out.push_back(d);while(a%d==0)a/=d;}} if(a>1)out.push_back(a);return out;}
mpz_class primitive(unsigned e){
  mpz_class G=gcd(power(2,e)-1,power(3,e)-1);
  for(unsigned d:pf(e)){
    mpz_class H=gcd(gcd(G,power(2,e/d)-1),power(3,e/d)-1);
    while(H>1){G/=H; H=gcd(G,H);}
    if(G==1)break;
  }
  return G;
}
std::array<mpz_class,4> slopes(const mpz_class &G,unsigned h){
  mpz_class a=power(2,h),b=power(3,h);
  return {gcd(G,b-1),gcd(G,a-1),gcd(G,b-a),gcd(G,a*b-1)};
}
int main(int argc,char**argv){
 if(argc!=4){std::cerr<<"usage: q1 q2 K\n";return 2;}
 unsigned q1=std::stoul(argv[1]),q2=std::stoul(argv[2]),K=std::stoul(argv[3]); 
 std::array<std::string,4> d{"0","inf","1","-1"};
 for(unsigned k=1;k<=K;k++){
  unsigned e=q1*q2*k; mpz_class G=primitive(e); if(G==1)continue;
  auto a=slopes(G,q2*k), b=slopes(G,q1*k);
  for(int i=0;i<4;i++)for(int j=0;j<4;j++){
    auto R=gcd(a[i],b[j]); if(R>1)std::cout<<q1<<" "<<q2<<" "<<k<<" "<<d[i]<<" "<<d[j]<<" "<<R<<"\n";
  }
 }
}
