#include <bits/stdc++.h>
using namespace std;
bool prime(int q){for(int d=2;d*d<=q;d++)if(q%d==0)return false;return q>=2;}
bool aug(int l,const vector<vector<int>>& g, vector<int>& match,vector<bool>& seen){for(auto r:g[l])if(!seen[r]){seen[r]=true;if(match[r]<0||aug(match[r],g,match,seen)){match[r]=l;return true;}}return false;}
bool perfect(vector<vector<int>>&g){int q=g.size();vector<int>M(q,-1);for(int c=0;c<q;c++){vector<bool>S(q);if(!aug(c,g,M,S))return false;}return true;}
vector<vector<int>> graph(int q,int u,array<int,3>A){vector<vector<int>>g(q);for(int c=0;c<q;c++)for(int a:A){int b=(c-a+q)%q;if(b>1)g[c].push_back((b+u*a)%q);}return g;}
bool canon(int q,int a,int b){vector<int> gaps={a,b-a,q-b}; auto orig=make_pair(a,b);sort(gaps.begin(),gaps.end());do{if(make_pair(gaps[0],gaps[0]+gaps[1])<orig)return false;}while(next_permutation(gaps.begin(),gaps.end()));return true;}
int main(){
long long graphs=0,hits=0;for(int q=211;q<=353;q++)if(prime(q)){int roots=0;for(int c=2;c<=q-3;c++)if((4*c*c+4*c+2)%q==0)roots++;if(!roots)continue;int count=0,bad=0;for(int a=1;a<q;a++)for(int b=a+1;b<q;b++)if(canon(q,a,b)){auto g=graph(q,q-1,{0,a,b}); count++;if(!perfect(g)){bad++;cout<<"HIT q="<<q<<" a="<<a<<" b="<<b<<"\n";}}graphs+=count;hits+=bad;cout<<"q="<<q<<" m=-1 roots="<<roots<<" orbits="<<count<<" deficient="<<bad<<endl;}
cout<<"M_MINUS_ONE graphs="<<graphs<<" hits="<<hits<<endl;
// exhaustive small-prime independent search for minimal Hall subsets X size 4, all slopes; use bitmasks and connected candidates.
long long tested=0, min4=0, ngraph=0;for(int q=7;q<=31;q++)if(prime(q)){for(int u=2;u<q;u++)for(int a=1;a<q;a++)for(int b=a+1;b<q;b++)if(canon(q,a,b)){auto g=graph(q,u,{0,a,b});ngraph++;vector<uint64_t>N(q);for(int i=0;i<q;i++)for(int c:g[i])N[i]|=1ULL<<c;for(int i=0;i<q;i++)for(int j=i+1;j<q;j++)for(int k=j+1;k<q;k++){uint64_t n=N[i]|N[j]|N[k]; if(__builtin_popcountll(n)>3)continue;for(int l=k+1;l<q;l++){uint64_t reach=n|N[l];if(__builtin_popcountll(reach)!=3)continue;tested++;int xs[]={i,j,k,l};bool minimal=true;for(int mask=1;mask<15;mask++){uint64_t rn=0;for(int s=0;s<4;s++)if(mask>>s&1)rn|=N[xs[s]];if(__builtin_popcountll(rn)<__builtin_popcount(unsigned(mask))){minimal=false;break;}}if(minimal){min4++;cout<<"MIN4 q="<<q<<" u="<<u<<" A="<<a<<","<<b<<" X="<<i<<","<<j<<","<<k<<","<<l<<endl;}}}}cout<<"SMALL q="<<q<<" cumulative_graphs="<<ngraph<<" candidate="<<tested<<" minimal4="<<min4<<endl;}
}
