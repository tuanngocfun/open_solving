#include <bits/stdc++.h>
using namespace std;
int main(){
const int P=12000000, M=6000000, A=5000001;
const uint64_t U=1000000000000ULL;
vector<int> spf(P+1),cnt(M+1); vector<int> ps;
for(int i=2;i<=P;i++){ if(!spf[i]){spf[i]=i;ps.push_back(i);}for(int p:ps){if(p>spf[i]||1LL*i*p>P)break;spf[i*p]=p;}}
auto pw=[](uint64_t x,int n,int p){uint64_t a=1;while(n){if(n&1)a=a*x%p;x=x*x%p;n>>=1;}return a;};
size_t n=0;for(int p:ps){if(p<5)continue;int x=p-1,e=x;while(x>1){int q=spf[x];while(x%q==0)x/=q;while(e%q==0&&pw(2,e/q,p)==1&&pw(3,e/q,p)==1)e/=q;}if(e<=M){cnt[e]++;n++;}}
cerr<<"prime_count="<<ps.size()-2<<" used="<<n<<"\n";
vector<uint64_t> lb(M+1),ub(M+1);
for(int e=1;e<=M;e++){if(!cnt[e])continue;uint64_t a=uint64_t(cnt[e])*U/e,b=(uint64_t(cnt[e])*U+e-1)/e;int start=((A+e-1)/e)*e;for(int L=start; L<=M;L+=e){lb[L]+=a;ub[L]+=b;}}
ofstream ge("census_ge95.tsv"), counts("count_e.tsv");
for(int e=1;e<=M;e++)if(cnt[e])counts<<e<<"\t"<<cnt[e]<<"\n";
int tab[3][4]={};int amb=0;uint64_t max_gap=0;
for(int L=A;L<=M;L++){int j=L<=5333333?0:L<=5666666?1:2;max_gap=max(max_gap,ub[L]-lb[L]);if(lb[L]<95*U/100&&ub[L]>=95*U/100){amb++;cerr<<"amb95 "<<L<<"\n";}if(lb[L]<U&&ub[L]>=U){amb++;cerr<<"amb100 "<<L<<"\n";}int k=lb[L]>=U?2:lb[L]>=95*U/100?1:0;tab[j][k]++;if(ub[L]>=95*U/100)ge<<L<<"\t"<<lb[L]<<"\t"<<ub[L]<<"\n";}
for(int j=0;j<3;j++)cout<<j<<" lt95="<<tab[j][0]<<" b95_100="<<tab[j][1]<<" ge100="<<tab[j][2]<<"\n";cout<<"ambig="<<amb<<" max_gap="<<max_gap<<"\n";
}
