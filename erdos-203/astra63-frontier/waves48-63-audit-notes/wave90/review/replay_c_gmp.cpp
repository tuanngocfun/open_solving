#include <gmpxx.h>
#include <iostream>
#include <vector>
#include <stdexcept>
#include <string>
void fold(mpz_class& x,const mpz_class& m,unsigned long L){ mpz_class lo,hi; while(mpz_sizeinbase(x.get_mpz_t(),2)>L){ mpz_tdiv_r_2exp(lo.get_mpz_t(),x.get_mpz_t(),L);mpz_tdiv_q_2exp(hi.get_mpz_t(),x.get_mpz_t(),L);x=lo+hi; } if(x==m)x=0; }
int main(int argc,char**argv){
 constexpr unsigned B=22000000;
 std::vector<bool> composite(B+1,false);
 std::vector<unsigned long>P;
 for(unsigned long p=2;p<=B;p++){
   if(composite[p])continue;
   P.push_back(p);
   if(p*p<=B)for(unsigned long q=p*p;q<=B;q+=p)composite[q]=true;
 }
 for(int i=1;i<argc;i++){
   unsigned long L=std::stoul(argv[i]);
   mpz_class a=1,b,g,gm,h,r;
   mpz_mul_2exp(a.get_mpz_t(),a.get_mpz_t(),L);--a;
   mpz_ui_pow_ui(b.get_mpz_t(),3,L);--b;
   mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
   h=1;for(int bit=8*sizeof(L)-1;bit>=0;--bit){h*=h;fold(h,a,L);if((L>>bit)&1UL){h*=3;fold(h,a,L);}}--h;
   mpz_gcd(gm.get_mpz_t(),a.get_mpz_t(),h.get_mpz_t());
   if(g!=gm)throw std::runtime_error("independent routes mismatch");
   r=g;std::cout<<"G "<<L<<" "<<g.get_str(16)<<" "<<gm.get_str(16)<<"\n";
   for(auto p:P){
     unsigned long v=0;
     while(mpz_divisible_ui_p(r.get_mpz_t(),p)){mpz_divexact_ui(r.get_mpz_t(),r.get_mpz_t(),p);v++;}
     if(v)std::cout<<"P "<<L<<" "<<p<<" "<<v<<"\n";
     if(r==1)break;
   }
   std::cout<<"R "<<L<<" "<<r.get_str(16)<<std::endl;
 }
}
