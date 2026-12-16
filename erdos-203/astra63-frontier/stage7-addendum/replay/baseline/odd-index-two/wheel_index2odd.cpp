// Numerical diagnostic for the unrestricted-support moment, through a finite
// stage cutoff. Fixed-point intervals enclose the infinite exponent sums.
// The omitted 2,3-base sums are bounded in the companion note.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <string>
#include <map>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

using I=std::int64_t;
void require(bool ok,const char *why){if(!ok)throw std::runtime_error(why);}
using W=__int128_t;
constexpr I S=10'000'000'000'000'000LL;
I floor_scaled(W n,I d){require(d>0&&n>=0,"invalid fixed-point division");
    require(n/d<=std::numeric_limits<I>::max(),"fixed-point overflow");
    return I(n/d);}
I ceil_scaled(W n,I d){return floor_scaled(n+d-1,d);}
struct F {
    I lo=0,hi=0;
    F()=default;
    F(int x):lo(I(x)*S),hi(lo){}
    F(I a,I b):lo(a),hi(b){}
    explicit operator bool()const{return hi!=0;}
    F &operator+=(F b){lo=floor_scaled(W(lo)+b.lo,1);hi=floor_scaled(W(hi)+b.hi,1);return *this;}
};
F rat(I n,I d){return {floor_scaled(W(n)*S,d),ceil_scaled(W(n)*S,d)};}
F operator+(F a,F b){return a+=b;}
F operator*(F a,F b){return {floor_scaled(W(a.lo)*b.lo,S),ceil_scaled(W(a.hi)*b.hi,S)};}
F operator/(F a,I b){return {floor_scaled(a.lo,b),ceil_scaled(a.hi,b)};}
F difference(F a,F b){
    require(a.hi>=b.lo,"inconsistent nonnegative difference");
    return {std::max<I>(0,a.lo-b.hi),a.hi-b.lo};
}
std::ostream &operator<<(std::ostream &o,F a){return o<<'['<<a.lo<<','<<a.hi<<']';}
// Optional exact schedule, in percentage units. Default 50 preserves
// the original half-threshold certificate and regression outputs.
int early_pct=50, mid_pct=50, early_last=7, gap_top=0, census_end=0, late_pct=50;
std::vector<int> schedule;
bool conditional71=false, ban_three=false;
std::array<F,4> at7, after7;  // Bit 0: support at 5; bit 1: support at 7.
int support57(int n){return (n%5==0?1:0)|(n%7==0?2:0);}
F conditional_factor(int q,int support){
    if(!conditional71||q<7)return F(1);
    return q==7?at7[support]:after7[support];
}
int threshold(int q){
    if(q<int(schedule.size()) && schedule[q]>=0)return schedule[q];
    if(q>census_end)return q<=gap_top?0:late_pct;
    return q<=early_last?early_pct:mid_pct;
}
F lambda(int q){
    auto x=rat(100,100-threshold(q));
    return ban_three&&(q==11||q==23)?x*rat(q,q-1):x;
}
F charge_multiplier(int q){
    I d=threshold(q);auto x=d?rat(2500,d*(100-d)):F(0);
    return ban_three&&(q==11||q==23)?x*rat(q*q,(q-1)*(q-1)):x;
}
int slope2(int e){
    switch(e%24){
        case 4:case 18:return 1;
        case 6:case 16:return 2;
        case 10:case 12:return 0;
        default:return -1;
    }
}
int powm(I x,int n,int p){I s=1;for(;n;n>>=1,x=x*x%p)if(n&1)s=s*x%p;return int(s);}
int direction(int e,int p,int r){
    const int a=powm(2,e/r,p),b=powm(3,e/r,p);
    if(a==1)return r;
    I x=1;for(int j=0;j<r;++j,x=x*a%p)if(x==b)return j;
    throw std::runtime_error("missing logarithm");
}
using Dist=std::vector<F>;
using Matrix=std::vector<Dist>;
using Sparse=std::vector<std::pair<int,F>>;

struct Mono {
    int m;
    std::vector<int> residue,index;
    std::vector<std::vector<int>> multiply;
    explicit Mono(int m):m(m),index(m,-1){
        for(int i=1;i<m;i+=2)if(i%3!=0){
            index[i]=int(residue.size());residue.push_back(i);
        }
        multiply.assign(residue.size(),std::vector<int>(residue.size()));
        for(int i=0;i<size();++i)for(int j=0;j<size();++j)
            multiply[i][j]=index[(residue[i]*residue[j])%m];
    }
    int size()const{return int(residue.size());}
    Matrix zero()const{return Matrix(size(),Dist(size()));}
    bool passes(int e)const{
        if(e%2) return e%12==11 && e%5!=2 && e%7!=3;
        return slope2(e)>=0 && e%5!=4 && e%7!=6;
    }
    Sparse sparse(const Dist &d)const{
        Sparse out;
        for(int i=0;i<size();++i)if(d[i])out.emplace_back(i,d[i]);
        return out;
    }
    Dist convolution(const Dist &a,const Sparse &b)const{
        Dist out(size());
        for(int i=0;i<size();++i)if(a[i])
            for(auto [j,x]:b)out[multiply[i][j]]+=a[i]*x;
        return out;
    }
    Matrix convolution(const Matrix &a,const Matrix &b)const{
        std::vector<std::array<int,2>> support;
        for(int i=0;i<size();++i)for(int j=0;j<size();++j)
            if(b[i][j])support.push_back({i,j});
        auto out=zero();
        for(int i=0;i<size();++i)for(int j=0;j<size();++j)if(a[i][j])
            for(auto s:support)
                out[multiply[i][s[0]]][multiply[j][s[1]]]+=a[i][j]*b[s[0]][s[1]];
        return out;
    }
};
struct Local {
    int r;
    const Mono &m;
    const int period;
    int rpow[13]{};
    F t[13]{};
    Sparse current,single;
    Matrix both,uu;
    std::map<int,Sparse> memo;
    Local(int r,const Mono &m):r(r),m(m),period(m.m==840?12:4),both(m.zero()),uu(m.zero()){
        rpow[0]=1;
        for(int i=1;i<=period;++i)rpow[i]=rpow[i-1]*r%m.m;
        require(rpow[period]*r%m.m==r%m.m,"invalid positive-power period");
        if(period==4){
            I powers[5]={1};
            for(int i=1;i<=period;++i)powers[i]=powers[i-1]*r;
            for(int i=1;i<=period;++i)t[i]=rat(powers[period-i],powers[period]-1);
        }else{
            F inverse[13]={1};
            for(int i=1;i<=period;++i)inverse[i]=inverse[i-1]/r;
            I low=S-inverse[period].hi, high=S-inverse[period].lo;
            for(int i=1;i<=period;++i)
                t[i]={floor_scaled(W(inverse[i].lo)*S,high),
                      ceil_scaled(W(inverse[i].hi)*S,low)};
        }
        const F l=lambda(r);
        Dist c(m.size()),s(m.size());
        s[0]=1;
        both[0][0]=1;
        for(int i=1;i<=period;++i){
            auto x=at(i);
            c[x]+=t[i];
            s[x]+=l*t[i];
            both[0][x]+=l*t[i];
            both[x][0]+=l*t[i];
            both[x][x]+=l*t[i];
            for(int j=1;j<=period;++j){
                auto y=at(i+j);
                both[x][y]+=l*t[i]*t[j];
                both[y][x]+=l*t[i]*t[j];
            }
        }
        for(int i=0;i<m.size();++i)for(int j=0;j<m.size();++j)uu[i][j]=c[i]*c[j];
        current=m.sparse(c);
        single=m.sparse(s);
    }
    int at(int e)const{return e?m.index[rpow[1+(e-1)%period]]:0;}
    const Sparse &fixed(int d,int v){
        auto [it,made]=memo.try_emplace(d);
        if(made){
            const F l=lambda(r);
            Dist f(m.size());
            for(int i=0;i<=d;++i)f[at(i)]+=l/v;
            for(int i=1;i<=period;++i)f[at(d+i)]+=(l*t[i])/v;
            it->second=m.sparse(f);
        }
        return it->second;
    }
};
F two[65],three[43];
void inverse_powers(){
    two[0]=three[0]=1;
    for(int i=1;i<=64;++i)two[i]=two[i-1]/2;
    for(int i=1;i<=42;++i)three[i]=three[i-1]/3;
}
struct G {
    int a,b;
    std::vector<int> s2;
};
struct BaseTerms {
    std::vector<G> gs;
    std::map<std::array<int,3>,Dist> cache;
    const Mono &m;
    Matrix full;
    bool geometry;
    BaseTerms(const Mono &m,bool geometry):m(m),full(m.zero()),geometry(geometry){
        int pa=2;
        for(int a=1;a<=64;++a,pa=pa*2%m.m){
            int pb=1;
            for(int b=0;b<=(a<=2?42:0);++b,pb=pb*3%m.m){
                G g{a,b,{}};
                for(int s:m.residue){
                    int e=pa*pb*s%m.m;
                    g.s2.push_back(m.passes(e)?slope2(e):-1);
                }
                gs.push_back(g);
            }
        }
        G odd{0,0,{}};
        for(int s:m.residue)odd.s2.push_back(m.passes(s)?3:-1);
        gs.push_back(odd);
        for(const auto &g:gs)for(const auto &h:gs){
            F w=two[std::max(g.a,h.a)]*three[std::max(g.b,h.b)];
            F other=geometry?w*two[std::min(g.a,h.a)]:w;
            for(int i=0;i<m.size();++i)if(g.s2[i]>=0)
                for(int j=0;j<m.size();++j)if(h.s2[j]>=0)
                    full[i][j]+=g.s2[i]==h.s2[j]?w:other;
        }
        for(auto &r:full)for(auto &entry:r)++entry.hi;
    }
    const Dist &row(int a,int b,int d){
        std::array<int,3> key={a,b,geometry?d:-1};
        auto [it,made]=cache.try_emplace(key,Dist(m.size()));
        if(made)for(const auto &g:gs){
            F w=two[std::max(g.a,a)]*three[std::max(g.b,b)];
            F other=geometry?w*two[std::min(g.a,a)]:w;
            for(int i=0;i<m.size();++i)if(g.s2[i]>=0)
                it->second[i]+=g.s2[i]==d?w:other;
        }
        if(made)for(auto &entry:it->second)++entry.hi;
        return it->second;
    }
};
struct Odd{int r,d,v,dir=-1;};
struct Row{
    int g,u,a,b,s2,s3=-1;
    std::vector<Odd> prev;
    int support=0;
};
F pair(int q,const Row &a,const Row &b,bool base_geometry,bool all_geometry){
    I n=1,d=std::lcm<I>(a.g,b.g)*a.u*b.u;
    F w=1;
    const bool legacy=early_pct==50&&mid_pct==50&&schedule.empty()&&gap_top==0&&late_pct==50;
    if((base_geometry||all_geometry)&&a.s2!=b.s2)
        d*=I(1)<<std::min(a.a,b.a);
    if(all_geometry&&a.s3>=0&&b.s3>=0&&a.s3!=b.s3)
        for(int h=0;h<std::min(a.b,b.b);++h)d*=3;
    std::size_t i=0,j=0;
    while(i<a.prev.size()||j<b.prev.size()){
        if(i==a.prev.size()||(j<b.prev.size()&&b.prev[j].r<a.prev[i].r))
            {if(legacy)n*=2;else w=w*lambda(b.prev[j].r);d*=b.prev[j++].v;}
        else if(j==b.prev.size()||a.prev[i].r<b.prev[j].r)
            {if(legacy)n*=2;else w=w*lambda(a.prev[i].r);d*=a.prev[i++].v;}
        else{
            auto x=a.prev[i++],y=b.prev[j++];
            if(legacy)n*=2;else w=w*lambda(x.r);
            d*=all_geometry&&x.dir>=0&&y.dir>=0&&x.dir!=y.dir
                ?I(x.v)*y.v:std::max(x.v,y.v);
        }
    }
    auto raw=legacy?rat(n,d):w/d;
    return conditional71&&q>=7?raw*conditional_factor(q,a.support|b.support):raw;
}
int main(int argc,char **argv){
    const int T=argc>1?std::atoi(argv[1]):16'000'000;
    const int Q=argc>2?std::atoi(argv[2]):127;
    const int mode=argc>3?std::atoi(argv[3]):3;
    if(argc>4)early_pct=std::atoi(argv[4]);
    if(argc>5)mid_pct=std::atoi(argv[5]);
    if(argc>6)early_last=std::atoi(argv[6]);
    census_end=argc>8?std::atoi(argv[8]):Q;
    const int extra_cut=argc>9?std::atoi(argv[9]):T;
    gap_top=argc>10?std::atoi(argv[10]):0;
    late_pct=argc>11?std::atoi(argv[11]):mid_pct;
    require(1<=late_pct&&late_pct<=50&&5<=census_end&&census_end<=Q&&extra_cut>=10&&extra_cut<=T,"invalid tail/census parameters");
    if(argc>7&&std::string(argv[7])!="-"){
        std::ifstream in(argv[7]);
        require(in.good(),"unable to open schedule");
        int r,k,previous=3;
        schedule.assign(Q+1,-1);
        while(in>>r>>k){
            require(previous<r&&r<=Q&&r%2==1&&k>=1&&k<=50,"invalid schedule entry");
            schedule[r]=k;previous=r;
        }
        require(in.eof(),"invalid schedule text");
    }
    require(1<=early_pct&&early_pct<=50&&1<=mid_pct&&mid_pct<=50,"invalid percent threshold");
    const bool legacy=early_pct==50&&mid_pct==50&&schedule.empty()&&gap_top==0&&late_pct==50;
    constexpr I base_hi=5'694'449'847'790'960LL;  // earlier exact base proof, rescaled
    std::cout<<"interval scale "<<S<<"; base upper "<<base_hi<<std::endl;
    Mono monoid(mode==4?840:mode==3?120:24);
    const bool geom=mode>=2;
    require(mode==4 && !schedule.empty(),"typed audit requires fixed mod-840 schedule");
    require(T>=10&&T<=50'000'000&&Q>=5&&Q<=24000&&mode>=1&&mode<=4,"invalid argument");
    std::vector<int> spf(std::max(2*T+1,Q)+1);
    for(int p=2;p<int(spf.size());++p)if(!spf[p]){
        spf[p]=p;
        if(p<=(int(spf.size())-1)/p)
            for(int j=p*p;j<int(spf.size());j+=p)if(!spf[j])spf[j]=p;
    }
    ban_three=argc>13&&std::string(argv[13])=="ban-three";
    std::vector<std::vector<Row>> raw(Q+1),live(Q+1);
    std::size_t oddlive=0;
    for(int e=4;e<=T;++e){
        if(!monoid.passes(e))continue;
        int a=__builtin_ctz(unsigned(e)),b=0,n=e>>a;
        while(n%3==0)n/=3,++b;
        int g=e/n;if(n==1)continue;
        Row row{g,1,a,b,e%2?3:slope2(e),-1,{},support57(n)};
        while(n>1){
            Odd f{spf[n],0,1};
            do{n/=f.r;f.v*=f.r;++f.d;}while(n%f.r==0);
            row.prev.push_back(f);
        }
        const auto q=row.prev.back().r;
        if(q>census_end||(q>127&&e>extra_cut))continue;
        row.u=row.prev.back().v;row.prev.pop_back();
        raw[q].push_back(row);
        const int p=(e%2?2:1)*e+1;
        if(spf[p]!=p||powm(2,e,p)!=1||powm(3,e,p)!=1)continue;
        auto drops=[&](int r){return powm(2,e/r,p)==1&&powm(3,e/r,p)==1;};
        if((a&&drops(2))||(b&&drops(3))||drops(q))continue;
        bool full=true;
        for(const auto &f:row.prev)if(drops(f.r)){full=false;break;}
        if(!full)continue;
        if(a)require(row.s2==direction(e,p,2),"mod-24 direction mismatch");
        else ++oddlive;
        if(b)row.s3=direction(e,p,3);
        for(auto &f:row.prev)if(f.r<=53)f.dir=direction(e,p,f.r);
        if(!ban_three||(p!=23&&p!=47&&p!=71))live[q].push_back(row);
    }
    conditional71=ban_three||(argc>13&&std::string(argv[13])=="conditional71");
    if(conditional71){
        require(mode==4&&Q>=7&&argc>12&&std::string(argv[12])=="unit-shifts",
                "conditional 71 requires the mod-840 unit-shift verifier");
        const F b=lambda(5)/5;
        for(int s=0;s<4;++s){
            const F rho=s&1?F(1):b;
            at7[s]=F(1)+rat(13,36)*rho;
            after7[s]=s&2?F(1)+rho/6:F(1);
        }
    }
    std::cout<<"exact odd-index2 finite rows "<<oddlive<<std::endl;
    inverse_powers();
    BaseTerms base_terms(monoid,geom);
    I beta_hi=0;
    for(const auto &row:base_terms.full)for(F b:row)beta_hi=std::max(beta_hi,b.hi);
    std::cout<<"base-filter maximum "<<beta_hi<<" / "<<S<<std::endl;
    auto op=monoid.zero();op[0][0]=1;
    std::vector<Local> earlier;
    F mass=0,known=0,cross=0,both=0;
    std::size_t nr=0,na=0,wide=0;
    std::vector<int> flags;
    for(int s:monoid.residue)flags.push_back(support57(s));
    for(int q=5;q<=Q;q+=2)if(spf[q]==q){
        Local qr(q,monoid);
        auto mp=monoid.convolution(op,qr.uu);
        F full=0;
        for(int i=0;i<monoid.size();++i)for(int j=0;j<monoid.size();++j)
            full+=mp[i][j]*base_terms.full[i][j]*
                  conditional_factor(q,flags[i]|flags[j]);
        auto row_total=[&](const Row &r){
            const auto &t=base_terms.row(r.a,r.b,r.s2);
            Dist v(monoid.size());v[0]=1;
            std::size_t j=0;
            for(auto &f:earlier){
                if(j<r.prev.size()&&r.prev[j].r==f.r){
                    v=monoid.convolution(v,f.fixed(r.prev[j].d,r.prev[j].v));
                    ++j;
                } else v=monoid.convolution(v,f.single);
            }
            require(j==r.prev.size(),"unprocessed factor");
            v=monoid.convolution(v,qr.current);
            if(conditional71&&q>=7)
                for(int i=0;i<monoid.size();++i)v[i]=v[i]*conditional_factor(q,r.support|flags[i]);
            return std::inner_product(v.begin(),v.end(),t.begin(),F{})/r.u;
        };
        const auto &p=raw[q],&a=live[q];
        nr+=p.size();na+=a.size();
        for(const auto &r:a)if(r.prev.size()>=3)++wide;
        F pa=0,pp=0,ap=0,aa=0,la=0;
        for(std::size_t i=0;i<p.size();++i){
            pa+=row_total(p[i]);
            for(std::size_t j=0;j<=i;++j)pp+=(i==j?1:2)*pair(q,p[i],p[j],geom,false);
        }
        for(std::size_t i=0;i<a.size();++i){
            la+=row_total(a[i]);
            for(const auto &r:p)ap+=pair(q,a[i],r,geom,false);
            for(std::size_t j=0;j<=i;++j)aa+=(i==j?1:2)*pair(q,a[i],a[j],geom,true);
        }
        F z=charge_multiplier(q);
        known+=z*aa;cross+=z*2*difference(la,ap);both+=z*difference(full+pp,2*pa);mass+=full;
        if(q<=23||q==31||(q>=61&&q<=499)||q>=Q-5||q==997||q==4093)
            std::cout<<"q "<<q<<" known "<<known
                     <<" cross "<<cross<<" both "<<both<<" head "<<(known+cross+both)
                     <<" raw "<<nr<<" live "<<na<<" above_three "<<wide<<" Euler "<<mass<<std::endl;
        op=monoid.convolution(op,qr.both);
        if(q<census_end)earlier.push_back(std::move(qr));
    }
    if(conditional71){
        // Every subsequent residue shift preserves both support flags.
        for(int i=0;i<monoid.size();++i)for(int j=0;j<monoid.size();++j)
            op[i][j]=op[i][j]*conditional_factor(Q+1,flags[i]|flags[j]);
    }
    if(mode==4 && Q>=7) {
        // Future primes are units modulo 840 and preserve the two gcd
        // flags with 35. Rearrangement bounds every such shifted pairing.
        std::map<std::pair<int,int>,std::pair<std::vector<I>,std::vector<I>>> blocks;
        for(int i=0;i<monoid.size();++i)for(int j=0;j<monoid.size();++j){
            auto &block=blocks[{std::gcd(monoid.residue[i],35),std::gcd(monoid.residue[j],35)}];
            block.first.push_back(base_terms.full[i][j].hi);
            block.second.push_back(op[i][j].hi);
        }
        I envelope=0;
        for(auto &entry:blocks){
            auto &[a,b]=entry.second;
            std::sort(a.begin(),a.end());std::sort(b.begin(),b.end());
            for(std::size_t i=0;i<a.size();++i)
                envelope=floor_scaled(W(envelope)+ceil_scaled(W(a[i])*b[i],S),1);
        }
        std::cout<<"orbit envelope "<<envelope<<" / "<<S<<'\n';
        if (argc>12 && std::string(argv[12])=="unit-shifts") {
            std::vector<int> units;
            for(int s=0;s<monoid.size();++s)
                if(std::gcd(monoid.residue[s],840)==1)units.push_back(s);
            require(units.size()==192,"wrong mod-840 unit count");
            // Nonnegative partial sums are bounded by envelope*S, which
            // fits W (both factors are nonnegative signed 64-bit integers).
            W mx=0;
            int best_u=0,best_v=0;
            for(int u:units)for(int v:units){
                W total=0;
                const auto &shift_v=monoid.multiply[v];
                for(int i=0;i<monoid.size();++i){
                    const auto &src=op[i];
                    const auto &dst=base_terms.full[monoid.multiply[u][i]];
                    for(int j=0;j<monoid.size();++j)
                        total+=W(src[j].hi)*dst[shift_v[j]].hi;
                }
                require(total<=W(envelope)*S,"unit shift exceeded rearrangement");
                if(total>mx)mx=total,best_u=monoid.residue[u],best_v=monoid.residue[v];
            }
            std::cout<<"unit shift envelope "<<ceil_scaled(mx,S)<<" / "<<S
                     <<" at "<<best_u<<" "<<best_v<<'\n';
        }
    }
    auto head=known+cross+both;
    I total_hi=base_hi+head.hi;
    std::cout<<"total upper through "<<Q<<' '<<total_hi<<'/'<<S<<'\n';
    if(!conditional71 && legacy && census_end==Q && extra_cut==T && T==16'000'000 && Q==127 && mode==4) {
        require(nr==125'048 && na==35'749 && wide==15'759 && total_hi==9'664'118'319'554'161LL,
                "mod-840 exact regression mismatch");
        require(total_hi<S,"no strict bound for 127-smooth family");
    }
    if(!conditional71 && legacy && census_end==Q && extra_cut==T && T==16'000'000 && Q==127 && mode==3) {
        require(nr==141'326 && na==35'749 && wide==15'759 && total_hi==9'953'488'237'522'825LL,
                "127-smooth exact regression mismatch");
        require(total_hi<S,"no strict bound for the claimed family");
    }
    if(!conditional71 && legacy && census_end==Q && extra_cut==T && T==4'000'000 && Q==97 && mode==3) {
        require(nr==45'954 && na==12'798 && total_hi==9'883'029'899'111'682LL,
                "97-smooth exact regression mismatch");
        require(total_hi<S,"no strict bound for the claimed family");
    }
}
