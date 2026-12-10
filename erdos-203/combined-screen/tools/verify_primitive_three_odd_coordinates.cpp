// Fixed-point certificate. No floating-point value is used in a bound.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <limits>
#include <stdexcept>
#include <vector>

using I = std::int64_t;
using W = __int128_t;
#ifndef ORDER_CUTOFF
constexpr int T = 4'000'000;
#else
constexpr int T = ORDER_CUTOFF;
#endif
constexpr int HEAD = 32767, K = 20, END = (1 << (K+1))-1;
#ifndef UNIT_SCALE
constexpr I SCALE = 1'000'000'000'000'000LL;
#else
constexpr I SCALE = UNIT_SCALE;
#endif

void require(bool ok, const char *msg) { if (!ok) throw std::runtime_error(msg); }
I floorq(W n, I d) {
    require(n >= 0 && d > 0, "invalid fixed-point division");
    require(n/d <= std::numeric_limits<I>::max(), "fixed-point overflow");
    return I(n/d);
}
I ceilq(W n, I d) { return floorq(n+d-1,d); }
struct Bound { I lo, hi; };
Bound rat(I n,I d) { return {floorq(W(n)*SCALE,d),ceilq(W(n)*SCALE,d)}; }
Bound exact(I n) { return {n*SCALE,n*SCALE}; }
Bound add(Bound a,Bound b) { return {floorq(W(a.lo)+b.lo,1),floorq(W(a.hi)+b.hi,1)}; }
Bound sub(Bound a,Bound b) {
    require(a.hi>=b.lo,"negative geometric residue");
    return {std::max<I>(0,a.lo-b.hi),a.hi-b.lo};
}
Bound mul(Bound a,Bound b) {
    return {floorq(W(a.lo)*b.lo,SCALE),ceilq(W(a.hi)*b.hi,SCALE)};
}
Bound div(Bound a,I d) { return {floorq(a.lo,d),ceilq(a.hi,d)}; }

struct Factor { int p=1,v=1,k=0,dir=-1; };
struct Row {
    int g=1,u=1;
    Factor two,three;
    std::array<Factor,2> prev{};
    int used=0;
};
int power(I a,int n,int p) {
    I x=1;
    for(;n;n>>=1,a=a*a%p) if(n&1) x=x*a%p;
    return int(x);
}
int direction(int e,int p,int r) {
    const int a=power(2,e/r,p), b=power(3,e/r,p);
    require(a!=1 || b!=1,"direction requested for a non-surjective primary character");
    if(a==1) return r;
    I v=1;
    for(int k=0;k<r;++k,v=v*a%p) if(v==b) return k;
    throw std::runtime_error("discrete log missing");
}
void add_dirs(Row &r,int e,int p) {
    r.two.dir=direction(e,p,2);
    if(r.three.k) r.three.dir=direction(e,p,3);
    for(int j=0;j<r.used;++j)
        if(r.prev[j].p<=53) r.prev[j].dir=direction(e,p,r.prev[j].p);
}
bool transverse(Factor a,Factor b) {
    return a.dir>=0 && b.dir>=0 && a.dir!=b.dir;
}
struct Pair { I num, den; };
Pair pair_bound(const Row &a,const Row &b,bool geometry) {
    I n=1,d=std::lcm<I>(a.g,b.g)*I(a.u)*b.u;
    if(geometry && transverse(a.two,b.two)) d*=std::min(a.two.v,b.two.v);
    if(geometry && transverse(a.three,b.three)) d*=std::min(a.three.v,b.three.v);
    int i=0,j=0;
    while(i<a.used || j<b.used) {
        n*=2;
        if(i==a.used || (j<b.used && b.prev[j].p<a.prev[i].p)) d*=b.prev[j++].v;
        else if(j==b.used || a.prev[i].p<b.prev[j].p) d*=a.prev[i++].v;
        else {
            const auto x=a.prev[i++],y=b.prev[j++];
            d*=geometry && transverse(x,y) ? I(x.v)*y.v : std::max(x.v,y.v);
        }
    }
    return {n,d};
}

using Poly = std::array<std::array<Bound,3>,3>;
Bound sum(const Poly &a) {
    Bound z{};
    for(auto row:a) for(auto v:row) z=add(z,v);
    return z;
}
Poly mult(const Poly &a,const Poly &b) {
    Poly out{};
    for(int i=0;i<=2;++i) for(int j=0;j<=2;++j)
        for(int h=0;h<=2-i;++h) for(int k=0;k<=2-j;++k)
            out[i+h][j+k]=add(out[i+h][j+k],mul(a[i][j],b[h][k]));
    return out;
}
Bound wprime(int r) { return rat(2,r-1); }
Bound zprime(int r) { return rat(2LL*(r+1),I(r-1)*(r-1)); }
void append(Poly &a,int r) {
    auto w=wprime(r),z=zprime(r);
    for(int i=2;i>=0;--i) for(int j=2;j>=0;--j) {
        if(i) a[i][j]=add(a[i][j],mul(w,a[i-1][j]));
        if(j) a[i][j]=add(a[i][j],mul(w,a[i][j-1]));
        if(i&&j) a[i][j]=add(a[i][j],mul(z,a[i-1][j-1]));
    }
}
Bound row_total(const Row &r,int q,Bound w,Bound z) {
    // w,z are the first two elementary symmetric sums of 2/(s-1).
    I num=4*(r.two.k+1)+(r.two.k>=2?4:3)*(2*r.three.k+1);
    I den=4LL*r.g*r.u*(q-1);
    Bound c[2]{};
    for(int j=0;j<r.used;++j) {
        auto f=r.prev[j];auto local=wprime(f.p);
        w=sub(w,local);
        z=sub(z,mul(local,w));
        c[j]=add(exact(f.k),rat(1,f.p-1));
        den*=f.v;num*=2;
    }
    auto acc=add(add(exact(1),w),z);
    acc=add(acc,mul(add(c[0],c[1]),add(exact(1),w)));
    acc=add(acc,mul(c[0],c[1]));
    return {floorq(W(acc.lo)*num,den),ceilq(W(acc.hi)*num,den)};
}
Bound large_tail(const Poly &prefix) {
    Poly exponential{}, term{}, linear{};
    term[0][0]=exact(1);
    linear[1][0]=linear[0][1]=exact(1);
    linear[1][1]=exact(2);
    const I moment[]={2,4,12,52,300};
    I factorial=1;
    for(int k=0;k<=4;++k) {
        if(k) { term=mult(term,linear);factorial*=k; }
        for(int i=0;i<=2;++i) for(int j=0;j<=2;++j)
            exponential[i][j]=add(exponential[i][j],mul(term[i][j],rat(moment[k],factorial*(I(2)<<K))));
    }
    return mul(exact(3),sum(mult(prefix,exponential)));
}

int main() {
    std::vector<int> spf(std::max(T+1,END)+1);
    for(int i=2;i<int(spf.size());++i) if(!spf[i]) {
        spf[i]=i;
        if(i<=(int(spf.size())-1)/i)
            for(int j=i*i;j<int(spf.size());j+=i) if(!spf[j]) spf[j]=i;
    }
    std::vector<std::vector<Row>> raw(HEAD+1),live(HEAD+1);
    std::vector<Row> base;
    I raw_count=0,live_count=0,unrestricted_count=0,raw_unrestricted=0;
    for(int e=4;e<=T;e+=2) {
        if(e%24==0) continue;  // both 2 and 3 would be squares
        Row r;
        int n=e, q=1, len=0;
        Factor tmp[12];
        while(n>1) {
            int p=spf[n];Factor f{p,1,0,-1};
            do { n/=p;f.v*=p;++f.k; } while(n%p==0);
            if(p==2) r.two=f;
            else if(p==3) r.three=f;
            else tmp[len++]=f;
        }
        if(len) { q=tmp[len-1].p;r.u=tmp[len-1].v; }
        if(q>HEAD) continue;
        if(len) ++raw_unrestricted;
        r.g=r.two.v*r.three.v;r.used=std::max(0,len-1);
        if(r.used<=2) {
            for(int j=0;j<r.used;++j) r.prev[j]=tmp[j];
            if(len) { raw[q].push_back(r);++raw_count; }
        }
        if(spf[e+1]!=e+1) continue;
        int p=e+1;
        auto drops=[&](int l){return power(2,e/l,p)==1 && power(3,e/l,p)==1;};
        if(drops(2) || (r.three.k && drops(3))) continue;
        bool full=true;
        for(int j=0;j<len;++j) if(drops(tmp[j].p)) {full=false;break;}
        if(!full) continue;
        ++unrestricted_count;
        if(r.used>2)continue;
        add_dirs(r,e,p);
        if(len){live[q].push_back(r);++live_count;}
        else base.push_back(r);
    }
    // Sum all 2,3-only geometric orders, excluding known failures.
    // The cut includes e=2 (p=3, outside our prime family).
    I base_hi=rat(3,2).hi;
    for(int x=2;x<=T;x*=2) for(int e=x;e<=T;e*=3)
        base_hi-=rat(1,e).lo;
    for(const auto &r:base) base_hi+=rat(1,r.g).hi;
    // Maximum spanning forest of guaranteed pairwise overlaps. Each tree can
    // be rooted and added parent-first, so only one overlap is charged per row.
    struct Edge { I overlap;int i,j; };
    std::vector<Edge> edges;
    for(int i=0;i<int(base.size());++i) for(int j=0;j<i;++j) {
        auto a=base[i],b=base[j];
        if(transverse(a.two,b.two) && (!a.three.k || !b.three.k || transverse(a.three,b.three)))
            edges.push_back({rat(1,I(a.g)*b.g).lo,i,j});
    }
    std::sort(edges.begin(),edges.end(),[](Edge a,Edge b){return a.overlap>b.overlap;});
    std::vector<int> component(base.size());std::iota(component.begin(),component.end(),0);
    int kept=0;
    for(auto e:edges) if(component[e.i]!=component[e.j]) {
        int a=component[e.i],b=component[e.j];
        for(int &i:component) if(i==a)i=b;
        base_hi-=e.overlap;++kept;
    }
    require(base_hi>0 && int(base.size())==kept+1,"base overlap forest incomplete");

    I known=0,old_known=0,missing=0,old_missing=0,late=0;
    Poly dp{};dp[0][0]=exact(1);
    Bound w{},z{};
    for(int q=5;q<=END;q+=2)if(spf[q]==q) {
        Bound full=div(mul(exact(6),sum(dp)),I(q-1)*(q-1));
        if(q>HEAD) late+=full.hi;
        else {
            const auto &p=raw[q], &a=live[q];
            I row_raw_lo=0,row_actual_hi=0,pair_raw_hi=0,actual_raw_lo=0;
            for(std::size_t i=0;i<p.size();++i) {
                row_raw_lo+=row_total(p[i],q,w,z).lo;
                for(std::size_t j=0;j<=i;++j) {
                    auto v=pair_bound(p[i],p[j],false);
                    pair_raw_hi+=ceilq(W(v.num)*SCALE*(i==j?1:2),v.den);
                }
            }
            for(std::size_t i=0;i<a.size();++i) {
                row_actual_hi+=row_total(a[i],q,w,z).hi;
                for(const Row &r:p) {
                    auto v=pair_bound(a[i],r,false);
                    actual_raw_lo+=floorq(W(v.num)*SCALE,v.den);
                }
                for(std::size_t j=0;j<=i;++j) {
                    auto v=pair_bound(a[i],a[j],true);
                    known+=ceilq(W(v.num)*SCALE*(i==j?1:2),v.den);
                    v=pair_bound(a[i],a[j],false);
                    old_known+=ceilq(W(v.num)*SCALE*(i==j?1:2),v.den);
                }
            }
            I cross=row_actual_hi-actual_raw_lo;
            I both=full.hi-2*row_raw_lo+pair_raw_hi;
            require(cross>=0 && both>=0,"invalid pair complement");
            missing+=2*cross+both;
            old_missing+=2*(full.hi-row_raw_lo);
        }
        append(dp,q);
        auto wr=wprime(q);
        z=add(z,mul(w,wr));w=add(w,wr);
    }
    late+=large_tail(dp).hi;
    I total=base_hi+known+missing+late;
    if(T==4'000'000)
        require(raw_count==1'173'256 && live_count==134'969 &&
                raw_unrestricted==1'248'933 && unrestricted_count==144'170+I(base.size()),
                "primary census count mismatch");
    std::cout<<"scale "<<SCALE<<"\nbase count "<<base.size()
             <<" edges "<<kept<<"\nraw "<<raw_count<<" live "<<live_count
             <<"\nbase "<<base_hi<<"\nknown "<<known<<"\nmissing "<<missing
             <<"\nlarge stages "<<late<<"\ntotal "<<total
             <<"\nwithout geometry "<<(base_hi+old_known+missing+late)
             <<"\nwithout exact complement "<<(base_hi+known+old_missing+late)<<"\n";
    require(total<SCALE,"no strict obstruction certified");
    require(base_hi+old_known+missing+late>=SCALE,"geometry control not distinguished");
    require(base_hi+known+old_missing+late>=SCALE,"complement control not distinguished");
}
