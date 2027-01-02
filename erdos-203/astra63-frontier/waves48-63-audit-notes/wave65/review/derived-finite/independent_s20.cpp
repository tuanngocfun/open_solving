#include <gmpxx.h>
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using std::string;
constexpr int PMAX=22000000;
void check(bool x, const char* why) {if (!x) throw std::runtime_error(why);}
unsigned long power(unsigned long b, unsigned int n, unsigned long p) {
    unsigned long z=1;
    while(n) {if(n&1) z=z*b%p; b=b*b%p; n>>=1;}
    return z;
}
void subtract_factors(mpz_class& a, const mpz_class& b) {
    mpz_class g;
    while(a>1){mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t()); if(g==1)break; a/=g;}
}
int main(int argc, char** argv) {
    if(argc!=2) return 2;
    std::vector<bool> composite(PMAX+1);
    std::vector<unsigned long> primes;
    for (int p=2;p<=PMAX;++p) if(!composite[p]){
        if(p>=5)primes.push_back(p);
        if(p<=PMAX/p)for(int i=p*p;i<=PMAX;i+=p)composite[i]=true;
    }
    std::ifstream f(argv[1]);
    string hdr, qs_str,qr_str,qt_str,dt,ghex;
    std::getline(f,hdr);
    check(hdr=="L\tbits\tnz\ttcap\tqS\tqR\tqTot\tclosed\tdt_ms\tG_hex","header");
    int L,bits,nz,tcap,closed,count=0,gcd_count=0;
    const int naive[]={11009952,11010384};
    while(f>>L>>bits>>nz>>tcap>>qs_str>>qr_str>>qt_str>>closed>>dt>>ghex){
        mpz_class G(ghex,16),rem(G);
        check(G>0 && mpz_sizeinbase(G.get_mpz_t(),2)==static_cast<size_t>(bits),"bits");
        if(std::find(std::begin(naive),std::end(naive),L)!=std::end(naive)) {
            mpz_class a,b,g;
            mpz_ui_pow_ui(a.get_mpz_t(),2,L); --a;
            mpz_ui_pow_ui(b.get_mpz_t(),3,L); --b;
            mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
            check(g==G,"direct full GCD");
            ++gcd_count;
        }
        std::vector<int> factors,divs{1};
        for(int d=2, n=L;n>1;++d) if(n%d==0) {
            factors.push_back(d); int k=1,sz=divs.size();
            while(n%d==0){n/=d;k*=d;for(int j=0;j<sz;++j)divs.push_back(k*divs[j]);}
        }
        std::sort(divs.begin(),divs.end());
        mpq_class qS(0),qR(0);
        for (auto p:primes) if(rem>1 && mpz_divisible_ui_p(rem.get_mpz_t(),p)){
            // Confirm exact joint order of each known prime by reduction from L.
            int e=L;
            check(power(2,e,p)==1 && power(3,e,p)==1,"known prime not in GCD support");
            for (int d:factors) while(e%d==0 && power(2,e/d,p)==1 && power(3,e/d,p)==1)e/=d;
            qS+=mpq_class(1,e);
            mpz_class pp(p); subtract_factors(rem,pp);
        }
        int nzc=0,tcc=0;
        for(int d:divs) {
            if(rem==1)break;
            // As smaller divisors have already been stripped, common factors here have exact joint order d.
            mpz_class a,b,g;
            mpz_ui_pow_ui(a.get_mpz_t(),2,0); // initialize
            mpz_class two(2),three(3);
            mpz_powm_ui(a.get_mpz_t(),two.get_mpz_t(),d,rem.get_mpz_t()); --a;
            mpz_powm_ui(b.get_mpz_t(),three.get_mpz_t(),d,rem.get_mpz_t()); --b;
            mpz_gcd(g.get_mpz_t(),rem.get_mpz_t(),a.get_mpz_t());
            mpz_gcd(g.get_mpz_t(),g.get_mpz_t(),b.get_mpz_t());
            if(g<=1)continue;
            // Recover full prime powers of all exact-order support from rem, not just gcd multiplicities.
            mpz_class next=rem;
            subtract_factors(next,g);
            mpz_class full=rem/next;
            const unsigned long step=(d%2==0)?d:2UL*d;
            const unsigned long first=1+step*((PMAX-1)/step+1);
            mpz_class prod(1);
            int c=0;
            while(true){prod*=first+step*c;if(prod>full)break;++c;}
            check(c>0,"invalid AP cap; unexpected residual factor below cutoff");
            ++nzc; tcc+=c;
            qR+=mpq_class(c,d);
            rem=next;
        }
        qS.canonicalize();qR.canonicalize();
        check(rem==1,"incomplete exact-order decomposition");
        check(qS==mpq_class(qs_str) && qR==mpq_class(qr_str),"qS/qR mismatch");
        check(qS+qR==mpq_class(qt_str) && qS+qR<1 && closed==1,"closure");
        check(nzc==nz && tcc==tcap,"cap metadata");
        ++count;
    }
    check(f.eof() && count==100 && gcd_count==2,"row count");
    std::cout<<"PASS: "<<count<<" stored-G conditional rows; "<<gcd_count<<" direct naive full-GCD checks; prime census "<<primes.size()<<"\n";
}
