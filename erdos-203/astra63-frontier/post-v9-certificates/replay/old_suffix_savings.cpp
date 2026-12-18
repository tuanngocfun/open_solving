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
    bool cube;
    BaseTerms(const Mono &m,bool geometry,bool cube):m(m),full(m.zero()),geometry(geometry),cube(cube){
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
                    {
                    F z=g.s2[i]==h.s2[j]?w:other;
                    if(cube){
                       if(g.b||h.b)z=z*rat(3,4);
                       if(!(g.a&&h.a&&g.s2[i]!=h.s2[j])){
                          int d=g.a?g.s2[i]:h.s2[j];
                          z=z*(d==1?rat(15,16):rat(3,4));
                       }
                    }
                    full[i][j]+=z;
                }
        }
        for(auto &r:full)for(auto &entry:r)++entry.hi;
    }
};
int main(int argc,char **argv){
  if(argc!=2)throw std::runtime_error("Give schedule.tsv");
  const int Q=997; census_end=499;late_pct=30;
  std::ifstream in(argv[1]); require(in.good(),"schedule");
  int p,d; schedule.assign(Q+1,-1); while(in>>p>>d){require(p<=Q&&p>=5,"schedule prime");schedule[p]=d;} require(in.eof(),"schedule text");
  conditional71=ban_three=true;
  for(int k=0;k<4;++k){ F t=k&1?F(1):lambda(5)/5;at7[k]=F(1)+rat(13,36)*t;after7[k]=k&2?F(1)+t/6:F(1);}
  auto prime=[](int n){for(int r=2;r*r<=n;r++)if(n%r==0)return false;return true;};
  Mono m(840); inverse_powers();
  BaseTerms old(m,true,false), cube(m,true,true);
  for(int i=0;i<m.size();++i)for(int j=0;j<m.size();++j)require(old.full[i][j].hi>=cube.full[i][j].hi,"not monotone");
  std::vector<int> flags;for(int s:m.residue)flags.push_back(support57(s));
  auto op=m.zero();op[0][0]=1;
  F h1=0,h2=0;
  for(int q=5;q<=Q;q+=2)if(prime(q)){
    Local qr(q,m);
    if(q>census_end){
      auto mp=m.convolution(op,qr.uu);F c1=0,c2=0;
      for(int i=0;i<m.size();++i)for(int j=0;j<m.size();++j){
         auto cf=conditional_factor(q,flags[i]|flags[j]);
         c1+=mp[i][j]*old.full[i][j]*cf;
         c2+=mp[i][j]*cube.full[i][j]*cf;
      }
      h1+=charge_multiplier(q)*c1;h2+=charge_multiplier(q)*c2;
    }
    op=m.convolution(op,qr.both);
  }
  for(int i=0;i<m.size();++i)for(int j=0;j<m.size();++j)
       op[i][j]=op[i][j]*conditional_factor(998,flags[i]|flags[j]);
  W mx1=0,mx2=0;
  for(int u=0;u<m.size();++u)if(std::gcd(m.residue[u],840)==1)
    for(int v=0;v<m.size();++v)if(std::gcd(m.residue[v],840)==1){
       W a=0,b=0;
       auto &vmap=m.multiply[v];
       for(int i=0;i<m.size();++i){
         const int idx=m.multiply[u][i];
         for(int j=0;j<m.size();++j){
           const I x=op[i][j].hi;
           a+=W(x)*old.full[idx][vmap[j]].hi;
           b+=W(x)*cube.full[idx][vmap[j]].hi;
         }
       }
       mx1=std::max(mx1,a);mx2=std::max(mx2,b);
    }
  require(ceil_scaled(mx1,S)==2320848530164370775LL,"old exact envelope mismatch");
  std::cout<<h1.hi<<" "<<h2.hi<<" "<<ceil_scaled(mx1,S)<<" "<<ceil_scaled(mx2,S)<<"\n";
}

