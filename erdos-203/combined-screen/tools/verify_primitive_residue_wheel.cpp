// Numerical diagnostic for the unrestricted-support moment, through a finite
// stage cutoff. Fixed-point intervals enclose the infinite exponent sums.
// The omitted 2,3-base sums are bounded in the companion note.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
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
F operator/(F a,int b){return {floor_scaled(a.lo,b),ceil_scaled(a.hi,b)};}
F difference(F a,F b){
    require(a.hi>=b.lo,"inconsistent nonnegative difference");
    return {std::max<I>(0,a.lo-b.hi),a.hi-b.lo};
}
std::ostream &operator<<(std::ostream &o,F a){return o<<'['<<a.lo<<','<<a.hi<<']';}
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
    bool passes(int e)const{return slope2(e)>=0&&(m==24||e%5!=4)&&(m!=840||e%7!=6);}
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
        Dist c(m.size()),s(m.size());
        s[0]=1;
        both[0][0]=1;
        for(int i=1;i<=period;++i){
            auto x=at(i);
            c[x]+=t[i];
            s[x]+=2*t[i];
            both[0][x]+=2*t[i];
            both[x][0]+=2*t[i];
            both[x][x]+=2*t[i];
            for(int j=1;j<=period;++j){
                auto y=at(i+j);
                both[x][y]+=2*t[i]*t[j];
                both[y][x]+=2*t[i]*t[j];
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
            Dist f(m.size());
            for(int i=0;i<=d;++i)f[at(i)]+=rat(2,v);
            for(int i=1;i<=period;++i)f[at(d+i)]+=(2*t[i])/v;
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
};
F pair(const Row &a,const Row &b,bool base_geometry,bool all_geometry){
    I n=1,d=std::lcm<I>(a.g,b.g)*a.u*b.u;
    if((base_geometry||all_geometry)&&a.s2!=b.s2)
        d*=I(1)<<std::min(a.a,b.a);
    if(all_geometry&&a.s3>=0&&b.s3>=0&&a.s3!=b.s3)
        for(int h=0;h<std::min(a.b,b.b);++h)d*=3;
    std::size_t i=0,j=0;
    while(i<a.prev.size()||j<b.prev.size()){
        if(i==a.prev.size()||(j<b.prev.size()&&b.prev[j].r<a.prev[i].r))
            {n*=2;d*=b.prev[j++].v;}
        else if(j==b.prev.size()||a.prev[i].r<b.prev[j].r)
            {n*=2;d*=a.prev[i++].v;}
        else{
            auto x=a.prev[i++],y=b.prev[j++];
            n*=2;
            d*=all_geometry&&x.dir>=0&&y.dir>=0&&x.dir!=y.dir
                ?I(x.v)*y.v:std::max(x.v,y.v);
        }
    }
    return rat(n,d);
}
int main(int argc,char **argv){
    const int T=argc>1?std::atoi(argv[1]):16'000'000;
    const int Q=argc>2?std::atoi(argv[2]):127;
    const int mode=argc>3?std::atoi(argv[3]):3;
    constexpr I base_hi=5'694'449'847'790'960LL;  // earlier exact base proof, rescaled
    std::cout<<"interval scale "<<S<<"; base upper "<<base_hi<<std::endl;
    Mono monoid(mode==4?840:mode==3?120:24);
    const bool geom=mode>=2;
    require(T>=10&&T<=50'000'000&&Q>=5&&Q<=127&&mode>=1&&mode<=4,"invalid argument");
    std::vector<int> spf(std::max(T+1,Q)+1);
    for(int p=2;p<int(spf.size());++p)if(!spf[p]){
        spf[p]=p;
        if(p<=(int(spf.size())-1)/p)
            for(int j=p*p;j<int(spf.size());j+=p)if(!spf[j])spf[j]=p;
    }
    std::vector<std::vector<Row>> raw(Q+1),live(Q+1);
    for(int e=4;e<=T;e+=2){
        if(!monoid.passes(e))continue;
        int a=__builtin_ctz(unsigned(e)),b=0,n=e>>a;
        while(n%3==0)n/=3,++b;
        int g=e/n;if(n==1)continue;
        Row row{g,1,a,b,slope2(e),-1,{}};
        while(n>1){
            Odd f{spf[n],0,1};
            do{n/=f.r;f.v*=f.r;++f.d;}while(n%f.r==0);
            row.prev.push_back(f);
        }
        const auto q=row.prev.back().r;
        if(q>Q)continue;
        row.u=row.prev.back().v;row.prev.pop_back();
        raw[q].push_back(row);
        const int p=e+1;
        if(spf[p]!=p)continue;
        auto drops=[&](int r){return powm(2,e/r,p)==1&&powm(3,e/r,p)==1;};
        if(drops(2)||(b&&drops(3))||drops(q))continue;
        bool full=true;
        for(const auto &f:row.prev)if(drops(f.r)){full=false;break;}
        if(!full)continue;
        require(row.s2==direction(e,p,2),"mod-24 direction mismatch");
        if(b)row.s3=direction(e,p,3);
        for(auto &f:row.prev)if(f.r<=53)f.dir=direction(e,p,f.r);
        live[q].push_back(row);
    }
    inverse_powers();
    BaseTerms base_terms(monoid,geom);
    auto op=monoid.zero();op[0][0]=1;
    std::vector<Local> earlier;
    F mass=0,known=0,cross=0,both=0;
    std::size_t nr=0,na=0,wide=0;
    for(int q=5;q<=Q;q+=2)if(spf[q]==q){
        Local qr(q,monoid);
        auto mp=monoid.convolution(op,qr.uu);
        F full=0;
        for(int i=0;i<monoid.size();++i)for(int j=0;j<monoid.size();++j)
            full+=mp[i][j]*base_terms.full[i][j];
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
            return std::inner_product(v.begin(),v.end(),t.begin(),F{})/r.u;
        };
        const auto &p=raw[q],&a=live[q];
        nr+=p.size();na+=a.size();
        for(const auto &r:a)if(r.prev.size()>=3)++wide;
        F pa=0,pp=0,ap=0,aa=0,la=0;
        for(std::size_t i=0;i<p.size();++i){
            pa+=row_total(p[i]);
            for(std::size_t j=0;j<=i;++j)pp+=(i==j?1:2)*pair(p[i],p[j],geom,false);
        }
        for(std::size_t i=0;i<a.size();++i){
            la+=row_total(a[i]);
            for(const auto &r:p)ap+=pair(a[i],r,geom,false);
            for(std::size_t j=0;j<=i;++j)aa+=(i==j?1:2)*pair(a[i],a[j],geom,true);
        }
        known+=aa;cross+=2*difference(la,ap);both+=difference(full+pp,2*pa);mass+=full;
        if(q==11||q==31||q>=61)
            std::cout<<"q "<<q<<" known "<<known
                     <<" cross "<<cross<<" both "<<both<<" head "<<(known+cross+both)
                     <<" raw "<<nr<<" live "<<na<<" above_three "<<wide<<" Euler "<<mass<<std::endl;
        op=monoid.convolution(op,qr.both);
        earlier.push_back(std::move(qr));
    }
    auto head=known+cross+both;
    I total_hi=base_hi+head.hi;
    std::cout<<"total upper through "<<Q<<' '<<total_hi<<'/'<<S<<'\n';
    if(T==16'000'000 && Q==127 && mode==4) {
        require(nr==125'048 && na==35'749 && wide==15'759 && total_hi==9'664'118'319'554'161LL,
                "mod-840 exact regression mismatch");
        require(total_hi<S,"no strict bound for 127-smooth family");
    }
    if(T==16'000'000 && Q==127 && mode==3) {
        require(nr==141'326 && na==35'749 && wide==15'759 && total_hi==9'953'488'237'522'825LL,
                "127-smooth exact regression mismatch");
        require(total_hi<S,"no strict bound for the claimed family");
    }
    if(T==4'000'000 && Q==97 && mode==3) {
        require(nr==45'954 && na==12'798 && total_hi==9'883'029'899'111'682LL,
                "97-smooth exact regression mismatch");
        require(total_hi<S,"no strict bound for the claimed family");
    }
}
