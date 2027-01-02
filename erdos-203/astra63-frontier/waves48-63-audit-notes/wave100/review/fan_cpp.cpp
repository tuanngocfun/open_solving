#include <gmpxx.h>
#include <algorithm>
#include <cstdint>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>

using cpp_int = mpz_class;
using u64 = std::uint64_t;

static cpp_int intpow(cpp_int a, unsigned e) {
    cpp_int r = 1;
    while (e) {
        if (e & 1u) r *= a;
        e >>= 1u;
        if (e) a *= a;
    }
    return r;
}

static cpp_int exact_gcd(cpp_int a, cpp_int b) {
    while (b != 0) { cpp_int r = a % b; a = std::move(b); b = std::move(r); }
    return a;
}
static u64 modpow(u64 a,unsigned e,u64 p) {
    u64 r=1; while(e){if(e&1u) r=r*a%p; e>>=1u; a=a*a%p;} return r;
}

struct Factor { unsigned p,v; };
static std::vector<Factor> regenerate(unsigned L) {
    constexpr unsigned limit=1000000;
    std::vector<bool> prime(limit+1,true);
    prime[0]=prime[1]=false;
    for(unsigned p=2;p*p<=limit;++p) if(prime[p]) for(unsigned j=p*p;j<=limit;j+=p) prime[j]=false;
    cpp_int g=exact_gcd((cpp_int(1)<<L)-1,intpow(3,L)-1);
    const cpp_int original=g;
    std::vector<Factor> fs;
    for(unsigned p=2; p<=limit && g!=1; ++p) {
        if(!prime[p] || g%p!=0) continue;
        unsigned v=0;
        while(g%p==0){g/=p;++v;}
        if(modpow(2,L,p)!=1 || modpow(3,L,p)!=1) throw std::runtime_error("inconsistent prime period");
        fs.push_back({p,v});
    }
    if(g!=1) throw std::runtime_error("incomplete deterministic factorization");
    cpp_int reconstructed=1;
    for(auto f:fs) reconstructed*=intpow(f.p,f.v);
    if(reconstructed!=original) throw std::runtime_error("factor product mismatch");
    return fs;
}

struct BinTable {
    unsigned prime;
    std::vector<unsigned> labels; // value 2^a*3^b mod p, or sentinel 0 for empty
    std::vector<std::vector<unsigned>> bins; // disjoint point indices
    std::vector<unsigned> by_point;
    unsigned largest;
};

static BinTable make_bins(unsigned p,unsigned L,unsigned n) {
    unsigned side=0;
    while ((side+1)*(side+1)<=n) ++side;
    // point index i represents (floor(i/(side+1)) mod L, (i mod (side+1)) mod L).
    std::map<unsigned,std::vector<unsigned>> buckets;
    for(unsigned i=0;i<n;++i) {
        unsigned a=(i/(side+1))%L,b=(i%(side+1))%L;
        unsigned product=unsigned(modpow(2,a,p)*modpow(3,b,p)%p);
        if(product==0) throw std::runtime_error("non-unit");
        buckets[product].push_back(i);
    }
    BinTable t{p,{}, {},std::vector<unsigned>(n),0};
    // Add empty class (m=0) even when all nonzero labels occur.
    buckets[0]={};
    for(auto& kv:buckets) {
        unsigned idx=unsigned(t.bins.size());
        for(auto i:kv.second) t.by_point[i]=idx;
        t.labels.push_back(kv.first);
        t.largest=std::max(t.largest,unsigned(kv.second.size()));
        t.bins.push_back(std::move(kv.second));
    }
    return t;
}
struct Result {
    unsigned L,n,k,H,U,number_centers,actual_union;
    std::vector<unsigned> center_primes, best_residues;
    bool strict;
};
static Result run(unsigned L,unsigned n,const std::vector<unsigned>& centers,const std::vector<Factor>& pool) {
    std::vector<BinTable> ts;
    for(auto f:pool) ts.push_back(make_bins(f.p,L,n));
    std::vector<unsigned> cidx,oidx;
    for(unsigned i=0;i<ts.size();++i) {
        if(std::find(centers.begin(),centers.end(),ts[i].prime)!=centers.end()) cidx.push_back(i);
        else oidx.push_back(i);
    }
    if(cidx.size()!=centers.size()) throw std::runtime_error("unknown center");
    std::vector<unsigned> mul(n,0),cur(ts.size(),0),winner(ts.size(),0);
    unsigned H=0,mx=0,assigns=0;
    for(auto& t:ts) H+=t.largest;
    std::vector<unsigned> hist(n+1);
    std::function<void(unsigned,unsigned)> dfs=[&](unsigned depth,unsigned covered) {
        if(depth==cidx.size()) {
            ++assigns;
            unsigned upper=covered;
            for(auto j:oidx) {
                auto& t=ts[j];
                // Exact histogram of uncovered indices in each outside bin.
                std::fill(hist.begin(),hist.begin()+t.bins.size(),0);
                for(unsigned i=0;i<n;++i) if(!mul[i]) ++hist[t.by_point[i]];
                auto h=std::max_element(hist.begin(),hist.begin()+t.bins.size());
                upper+=*h;
                cur[j]=unsigned(h-hist.begin());
            }
            if(upper>mx){mx=upper; winner=cur;}
            return;
        }
        auto j=cidx[depth];
        for(unsigned b=0;b<ts[j].bins.size();++b) {
            cur[j]=b;
            unsigned extra=0;
            for(auto i:ts[j].bins[b]) if(mul[i]++==0) ++extra;
            dfs(depth+1,covered+extra);
            for(auto i:ts[j].bins[b]) --mul[i];
        }
    };
    dfs(0,0);
    unsigned expected_combinations=1;
    for(auto j:cidx) expected_combinations*=unsigned(ts[j].bins.size());
    if(assigns!=expected_combinations) throw std::runtime_error("enumeration mismatch");
    std::vector<bool> hit(n,false);
    std::vector<unsigned> m_residues;
    for(unsigned j=0;j<ts.size();++j){
        auto& t=ts[j];
        unsigned label=t.labels[winner[j]];
        unsigned m=(label ? t.prime-unsigned(modpow(label,t.prime-2,t.prime)) : 0);
        m_residues.push_back(m);
        for(auto i:t.bins[winner[j]]) hit[i]=true;
        // Direct check all point memberships against saved m residue.
        unsigned side=0; while((side+1)*(side+1)<=n) ++side;
        unsigned direct=0;
        for(unsigned i=0;i<n;++i) {
            unsigned a=(i/(side+1))%L,b=(i%(side+1))%L;
            bool yes=(u64(m)*modpow(2,a,t.prime)%t.prime*modpow(3,b,t.prime)+1)%t.prime==0;
            if(yes) ++direct;
            if(yes!=(winner[j]==t.by_point[i])) throw std::runtime_error("point membership parity");
        }
        if(direct!=t.bins[winner[j]].size()) throw std::runtime_error("bin parity");
    }
    unsigned actual=std::count(hit.begin(),hit.end(),true);
    if(actual>mx) throw std::runtime_error("invalid union upper");
    return {L,n,unsigned(centers.size()),H,mx,assigns,actual,centers,m_residues,mx<n};
}
static void vector_json(const std::vector<unsigned>& x) {
    std::cout<<"[";for(unsigned i=0;i<x.size();++i){if(i)std::cout<<",";std::cout<<x[i];}std::cout<<"]";
}
int main() {
    bool firstpool=true;
    std::cout<<"{\"method\":\"exact native GMP gcd, deterministic sieve division, independent uncovered-point histograms over all center assignments\",\"pools\":[";
    for(unsigned L:{55440u,65520u}) {
        auto pool=regenerate(L);
        if(!firstpool) std::cout<<",";
        firstpool=false;
        std::cout<<"{\"period\":"<<L<<",\"factor_count\":"<<pool.size()<<",\"factors\":[";
        for(unsigned j=0;j<pool.size();++j){if(j)std::cout<<",";std::cout<<"["<<pool[j].p<<","<<pool[j].v<<"]";}
        std::cout<<"],\"cases\":[";
        std::vector<unsigned> sizes=(L==55440?std::vector<unsigned>{1600,1000,800}:std::vector<unsigned>{1200,800,600});
        for(unsigned i=0;i<sizes.size();++i) {
            std::vector<unsigned> C={5,7,11,13}; C.resize(i+2);
            auto r=run(L,sizes[i],C,pool);
            if(i)std::cout<<",";
            std::cout<<"{\"n\":"<<r.n<<",\"centers\":"; vector_json(r.center_primes);
            std::cout<<",\"assignments\":"<<r.number_centers<<",\"H\":"<<r.H<<",\"max_upper\":"<<r.U
                     <<",\"min_cost\":"<<(r.H-r.U)<<",\"gap\":"<<(int(r.U)-int(r.n))<<",\"strict\":"<<(r.strict?"true":"false")
                     <<",\"witness_actual_union\":"<<r.actual_union<<",\"witness_m_residues\":";
            vector_json(r.best_residues);std::cout<<"}";
        }
        std::cout<<"]}";
    }
    std::cout<<"]}\n";
}
