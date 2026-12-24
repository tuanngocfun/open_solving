#include <gmpxx.h>
#include <cctype>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
bool dec(const string& s){if(s.empty()||s[0]=='0')return false;for(char c:s)if(c<'0'||c>'9')return false;return true;}
bool hexcanon(const string& s){if(s.empty()||s[0]=='0')return false;for(char c:s)if(!((c>='0'&&c<='9')||(c>='a'&&c<='f')))return false;return true;}
mpz_class pow2(unsigned long n){mpz_class a;mpz_setbit(a.get_mpz_t(),n);return a;}
mpz_class gcd2(const mpz_class&a,const mpz_class&b){mpz_class g;mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());return g;}
// Pairwise-coprime dyadic factors of 2^L-1. Compute each gcd by modexp.
mpz_class split_modular(unsigned long L){
 unsigned long m=L;
 while(m%2==0)m/=2;
 mpz_class result=1;
 auto consume=[&](const mpz_class&a){if(a==1)return;mpz_class rem;mpz_ui_pow_ui(rem.get_mpz_t(),3,1);
   mpz_powm_ui(rem.get_mpz_t(),rem.get_mpz_t(),L,a.get_mpz_t());rem-=1;result*=gcd2(a,rem);};
 consume(pow2(m)-1);
 while(m<L){consume(pow2(m)+1);m*=2;}
 return result;
}
mpz_class direct(unsigned long L){
 mpz_class a=pow2(L)-1,b;
 mpz_ui_pow_ui(b.get_mpz_t(),3,L);b-=1;return gcd2(a,b);
}
int main(int argc,char**argv){
 if(argc!=4){cerr<<"usage: verify_gcd target_decimal_list gcd_rows_decimal_hex direct|split\n";return 2;}
 string method=argv[3];if(method!="direct"&&method!="split")return 2;
 ifstream targets(argv[1]),rows(argv[2]);if(!targets||!rows)return 2;
 set<unsigned long> expected,seen;string line,st,g,extra;
 auto period=[](const string&s)->unsigned long {if(!dec(s)||s.size()>8)return 0;unsigned long k=stoul(s);return k<=10000000?k:0;};
 while(getline(targets,line)){
   istringstream in(line);if(!(in>>st)||in>>extra){cerr<<"invalid target row\n";return 2;}
   unsigned long L=period(st);if(!L||!expected.insert(L).second){cerr<<"invalid/duplicate target\n";return 2;}
 }
 if(expected.empty())return 2;
 // Parse and validate registry completely before expensive replay.
 vector<pair<unsigned long,mpz_class>> data;
 while(getline(rows,line)){
   istringstream in(line);if(!(in>>st>>g)||in>>extra||!hexcanon(g)){cerr<<"invalid gcd row\n";return 2;}
   unsigned long L=period(st);if(!L||!expected.count(L)||!seen.insert(L).second){cerr<<"unexpected/duplicate gcd row\n";return 2;}
   mpz_class z(g,16);data.emplace_back(L,z);
 }
 if(seen!=expected){cerr<<"missing gcd row\n";return 2;}
 for(auto&x:data){auto L=x.first;mpz_class got=method=="direct"?direct(L):split_modular(L);
   if(got!=x.second){cerr<<"GCD EQUALITY FAIL "<<L<<"\n";return 3;}
   cout<<"PASS "<<L<<" bits="<<mpz_sizeinbase(got.get_mpz_t(),2)<<"\n";
 }
 cout<<"all "<<seen.size()<<" gcd equalities verified\n";
}
