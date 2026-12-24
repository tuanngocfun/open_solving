#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
#include <set>
using U=uint32_t; constexpr int q=29; constexpr U FULL=(1u<<q)-1;
int pc(U u){return __builtin_popcount(u);}
U rot(U u,int k){k=(k+q)%q;return ((u<<k)|(u>>(q-k)))&FULL;}
int inv(int x){x=(x+q)%q; for(int v=1;v<q;v++)if(v*x%q==1)return v;return 0;}
int norm(int x){return (x%q+q)%q;}
int tcanon(int t){int res=t; int a[]={0,1,t};for(int i:a)for(int j:a)for(int k:a)if(i!=j&&i!=k&&j!=k)res=std::min(res,norm((k-i)*inv(j-i)));return res;}
std::vector<U> subsets(int n,bool zero){std::vector<U> r;U x=(1u<<n)-1;while(x<=FULL){if(!zero||(x&1))r.push_back(x);U c=x&-x,y=x+c;x=(((x^y)>>2)/c)|y;}return r;}
void show(U x){std::cout<<"[";for(int i=0;i<q;i++)if((x>>i)&1)std::cout<<i<<",";std::cout<<"]";}
int main(int argc,char**argv){
if(argc!=5)return 1;
int beta=atoi(argv[1]),c=atoi(argv[2]),d=atoi(argv[3]),m=atoi(argv[4]);
if(beta!=c+d-1||c<1||d<1||m<2||m>=q)return 1;
// D translation normalized to contain zero. Work in y-coordinates D'=D/m.
auto ds=subsets(d,true);int mi=inv(m);long long candidates=0,nd=0; int nt=0; 
for(int t=2;t<q;t++)if(tcanon(t)==t){nt++;
 for(U D:ds){bool canonical=true;for(int x=1;x<q;x++)if(((D>>x)&1)&&rot(D,-x)<D){canonical=false;break;}if(!canonical)continue;nd++;U D1=rot(D,-mi),Dt=rot(D,-(t*mi%q));
// Enumerate C memberships in natural cyclic order; row 0 and row 1
// union disagreement has at most one each direction, since each has <=beta+1 and common beta.
// For each y, U0=C[y] or D[y]; U1=C[y+1] or D1[y].
 auto step=[&](auto&&self,int pos,U C,int k,int p,int n,int first,int prev,int e0,int e1,int et)->bool{
 if(k>c||k+(q-pos)<c)return false;
 if(pos==q){if(k!=c)return false;int a=prev||((D>>(q-1))&1),b=first||((D1>>(q-1))&1);
 if(p+(a&&!b)>1||n+(!a&&b)>1)return false; 
 candidates++;U B=(C|D)&(rot(C,-1)|D1)&(rot(C,-t)|Dt);
 if(pc(B)>=beta){while(pc(B)>beta)B&=B-1;std::cout<<"WITNESS A=[0,1,"<<t<<"] B=";show(B);std::cout<<" C=";show(C);std::cout<<" D=";U dd=0;for(int i=0;i<q;i++)if((D>>i)&1)dd|=1u<<(i*m%q);show(dd);std::cout<<"\n";return true;}return false;
 }
 for(int bit=0;bit<2;bit++){int a=prev||((D>>(pos-1))&1), b=bit||((D1>>(pos-1))&1);int pp=p+(a&&!b),nn=n+(!a&&b);U next=C|(U(bit)<<pos);int z0=e0,z1=e1,zt=et;
 if(pos>=t){int y=pos-t;bool u0=((next|D)>>y)&1,u1=((next>>(y+1))&1)||((D1>>y)&1),ut=bit||((Dt>>y)&1);if(!(u0&&u1&&ut)){z0+=u0;z1+=u1;zt+=ut;}}
 if(pp<=1&&nn<=1&&z0<=1&&z1<=1&&zt<=1&&self(self,pos+1,next,k+bit,pp,nn,first,bit,z0,z1,zt))return true;}return false;
 };
 if(step(step,1,0,0,0,0,0,0,0,0,0)||step(step,1,1,1,0,0,1,1,0,0,0)){std::cout<<"candidates="<<candidates<<" partial\n";return 0;}
 }
}
std::cout<<"EXHAUSTED t="<<nt<<" D="<<ds.size()<<" canonical-D across all t="<<nd<<" C/candidate="<<candidates<<"\n";
}
