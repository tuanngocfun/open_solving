#include <gmpxx.h>
#include <fstream>
#include <sstream>
#include <iostream>
#include <vector>
#include <stdexcept>
using U=unsigned long;
bool prime(U p){
    if(p<2 || p>=2147483648UL) return false;
    for(U d=2;d<=p/d;++d) if(p%d==0) return false;
    return true;
}
std::vector<U> factors(U n){
    std::vector<U> out;
    for(U q=2;q<=n/q;++q) if(n%q==0){out.push_back(q);do{n/=q;}while(n%q==0);}
    if(n>1)out.push_back(n);
    return out;
}
int main(int argc,char**argv) {
    if(argc!=2) return 2;
    std::ifstream in(argv[1]); if(!in) return 2;
    std::string line; U n=0, pn=0;
    mpz_class two=2,three=3;
    while(std::getline(in,line)){
        std::istringstream s(line);U e,p;
        if(!(s>>e)||e<=40000||e>600000) return 2;
        auto qs=factors(e);
        mpz_class m=(mpz_class(1)<<e)-1,r,v,z,a;
        mpz_ui_pow_ui(v.get_mpz_t(),3,e);v-=1;
        mpz_gcd(r.get_mpz_t(),m.get_mpz_t(),v.get_mpz_t());
        while(s>>p){
            if(!prime(p)||!mpz_divisible_ui_p(r.get_mpz_t(),p)) {
                std::cerr << "bad listed divisor " << e << " " << p << "\n";return 1;
            }
            mpz_class pp=p;
            for(U q:qs){
                mpz_powm_ui(a.get_mpz_t(),two.get_mpz_t(),e/q,pp.get_mpz_t());
                mpz_powm_ui(z.get_mpz_t(),three.get_mpz_t(),e/q,pp.get_mpz_t());
                if(a==1&&z==1) {std::cerr << "bad exact order " << e << " " << p << "\n";return 1;}
            }
            do{mpz_divexact_ui(r.get_mpz_t(),r.get_mpz_t(),p);}while(mpz_divisible_ui_p(r.get_mpz_t(),p));
            ++pn;
        }
        if(!s.eof()) return 2;
        // Every remaining listed-order-ineligible prime must have a proper joint order.
        for(U q:qs){
            while(r>1){
                mpz_powm_ui(a.get_mpz_t(),two.get_mpz_t(),e/q,r.get_mpz_t());
                mpz_powm_ui(z.get_mpz_t(),three.get_mpz_t(),e/q,r.get_mpz_t());
                a-=1;z-=1;
                mpz_gcd(a.get_mpz_t(),a.get_mpz_t(),z.get_mpz_t());
                mpz_gcd(a.get_mpz_t(),a.get_mpz_t(),r.get_mpz_t());
                if(a==1)break;
                mpz_divexact(r.get_mpz_t(),r.get_mpz_t(),a.get_mpz_t());
            }
        }
        if(r!=1){std::cerr<<"unresolved primitive residual "<<e<<" bits "<<mpz_sizeinbase(r.get_mpz_t(),2)<<"\n";return 1;}
        ++n;
    }
    std::cout << "PASS exact residuals " << n << ", prime/order rows " << pn << "\n";
}
