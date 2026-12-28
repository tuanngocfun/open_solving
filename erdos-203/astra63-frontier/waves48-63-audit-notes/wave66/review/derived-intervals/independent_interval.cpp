#include <gmpxx.h>
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#include <set>
#include <sstream>
#include <cctype>
using namespace std;
constexpr int PMAX=22000000;
constexpr int H=11333333;
void need(bool x,const string& what){if(!x)throw runtime_error(what);}
uint64_t pw(uint64_t b,int e,int p) {
    uint64_t x=1;
    for(;e;e>>=1,b=b*b%p) if(e&1)x=x*b%p;
    return x;
}
void strip(mpz_class& a,const mpz_class& b){
    for(mpz_class g;a>1;){mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());if(g<=1)break;a/=g;}
}
vector<int> ds(int n,const vector<int>& least){
    vector<int> out{1};
    while(n>1){int p=least[n],a=1,sz=out.size();do{a*=p;n/=p;for(int j=0;j<sz;++j)out.push_back(a*out[j]);}while(n%p==0);}
    sort(out.begin(),out.end());return out;
}
int run(int argc,char**argv){
    need(argc>=5,"usage: program S18_cnt S20_cnt ledger expected_n [direct L...]");
    vector<int> least(PMAX+1),ps,counts(H+1),head(H+1,-1),pvec,next;
    for(int n=2;n<=PMAX;n++){
        if(!least[n]){least[n]=n;ps.push_back(n);}
        for(int p:ps){if(p>least[n]||1LL*p*n>PMAX)break;least[p*n]=p;}
    }
    for(int p:ps){if(p<5)continue;int e=p-1,m=p-1;
        while(m>1){int q=least[m];while(e%q==0&&pw(2,e/q,p)==1&&pw(3,e/q,p)==1)e/=q;do{m/=q;}while(m%q==0);}
        if(e<=H){counts[e]++;next.push_back(head[e]);head[e]=pvec.size();pvec.push_back(p);}
    }
    int ref_idx=0;
    for(auto [path,h]: vector<pair<string,int>>{{argv[1],10666666},{argv[2],H}}){
        ifstream f(path);need(bool(f),"missing census");int d,v,entries=0;vector<int> ref(h+1,-1);
        string line,extra;while(getline(f,line)){istringstream row(line);need(bool(row>>d>>v)&&!(row>>extra),"bad census row");need(1<=d&&d<=h&&v>0&&ref[d]==-1,"bad census");ref[d]=v;entries++;}
        need(f.eof(),"malformed census");
        for(int i=1;i<=h;++i)need(counts[i]==max(ref[i],0),"census mismatch at "+to_string(i));
        cout<<"census "<<++ref_idx<<" entries "<<entries<<", mismatches 0\n";
    }
    set<int> direct;for(int i=5;i<argc;++i)direct.insert(stoi(argv[i]));
    ifstream f(argv[3]);need(bool(f),"missing ledger");string hdr;getline(f,hdr);
    need(hdr=="L\tbits\tnz\ttcap\tqS\tqR\tqTot\tclosed\tdt_ms\tG_hex"||hdr=="L\tbits\tnz\ttcap\tqS\tqR\tqTot\tclosed\tdt_s\tG_hex","header");
    set<int> seen;int L,bits,nz,tcap,closed,count=0,gcd_count=0,worstL=0;mpq_class worst(0);string qss,qrs,qts,dt,ghex;
    string line,extra;while(getline(f,line)){
        istringstream row(line);need(bool(row>>L>>bits>>nz>>tcap>>qss>>qrs>>qts>>closed>>dt>>ghex)&&!(row>>extra),"malformed ledger row");
        need(!ghex.empty()&&all_of(ghex.begin(),ghex.end(),[](char c){return (c>='0'&&c<='9')||(c>='a'&&c<='f');}),"bad hex");
        need(0<L&&L<=H&&seen.insert(L).second,"range/duplicate ID");
        mpz_class G(ghex,16),rem(G),two(2),three(3),a,b,g;
        need(G>0&&bits>0&&mpz_sizeinbase(G.get_mpz_t(),2)==(size_t)bits,"bits");
        mpz_powm_ui(a.get_mpz_t(),two.get_mpz_t(),L,G.get_mpz_t());mpz_powm_ui(b.get_mpz_t(),three.get_mpz_t(),L,G.get_mpz_t());
        need(G==1||(a==1&&b==1),"G divisibility");
        if(direct.count(L)){
            mpz_ui_pow_ui(a.get_mpz_t(),2,L);--a;mpz_ui_pow_ui(b.get_mpz_t(),3,L);--b;
            mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());need(g==G,"full naive gcd mismatch at "+to_string(L));gcd_count++;
            cout<<"direct full GCD equal at L="<<L<<", bits="<<bits<<"\n"<<flush;
        }
        mpq_class qS(0),qR(0);int nzc=0,tcc=0;auto divs=ds(L,least);
        for(int e:divs){
            qS+=mpq_class(counts[e],e);
            for(int i=head[e];i!=-1;i=next[i]){int p=pvec[i];need(mpz_divisible_ui_p(rem.get_mpz_t(),p),"claimed G omits known prime");strip(rem,mpz_class(p));}
        }
        for(int e:divs){
            if(rem==1)break;
            mpz_powm_ui(a.get_mpz_t(),two.get_mpz_t(),e,rem.get_mpz_t());--a;mpz_powm_ui(b.get_mpz_t(),three.get_mpz_t(),e,rem.get_mpz_t());--b;
            mpz_gcd(g.get_mpz_t(),rem.get_mpz_t(),a.get_mpz_t());mpz_gcd(g.get_mpz_t(),g.get_mpz_t(),b.get_mpz_t());
            if(g<=1)continue;
            // Only exact-order support survives after ascending divisors; restore prime powers.
            mpz_class rest=rem;strip(rest,g);mpz_class full=rem/rest;
            const unsigned long step=e%2?2UL*e:e;
            const unsigned long first=1+step*((PMAX-1)/step+1);
            mpz_class prod(1);int c=0;
            while(true){prod*=first+step*c;if(prod>full)break;++c;}
            need(c>0,"residual support unexpectedly below cutoff");nzc++;tcc+=c;qR+=mpq_class(c,e);rem=rest;
        }
        qS.canonicalize();qR.canonicalize();mpq_class total=qS+qR;
        need(rem==1&&qS==mpq_class(qss)&&qR==mpq_class(qrs)&&total==mpq_class(qts)&&total<1&&closed==1,"density mismatch L="+to_string(L));
        need(nzc==nz&&tcc==tcap,"metadata mismatch");
        if(total>worst){worst=total;worstL=L;}++count;
    }
    need(f.eof()&&count==stoi(argv[4])&&gcd_count==(int)direct.size(),"row count");
    cout<<"PASS "<<count<<" exact rational rows conditional on complete G; "<<gcd_count<<" full GCD equalities; worst "<<worst<<" at L="<<worstL<<"\n";
    return 0;
}
int main(int argc,char**argv){try{return run(argc,argv);}catch(const exception& e){cerr<<"REJECT: "<<e.what()<<"\n";return 1;}}
