#include <array>
#include <cstdint>
#include <iostream>
#include <algorithm>
#include <stdexcept>
using namespace std;
int main(){
 constexpr int q=11, mask=(1<<q)-1;
 // We may independently translate coordinates to place 0 in both uncovered sets A and B.
 uint64_t rectangles=0, examined=0, valid=0;
 int best=q;
 array<int,4> exemplar{};
 for(int A=1; A<=mask; A+=2){
  if(__builtin_popcount((unsigned)A)!=4) continue;
  for(int B=1;B<=mask;B+=2){
   if(__builtin_popcount((unsigned)B)!=6) continue;
   ++rectangles;
   array<int,q> vmasks{};
   for(int x=0;x<q;++x) if((A>>x)&1)
    for(int y=0;y<q;++y) if((B>>y)&1)
     vmasks[(x+8*y)%q] |= 1<<((x+y)%q);
   // Choose the three offsets D of the X+8Y lines explicitly. All remaining
   // x+y values are forced among the five X+Y offsets.
   for(int D=0;D<=mask;++D){
    if(__builtin_popcount((unsigned)D)!=3) continue;
    ++examined;
    int forced=0;
    for(int v=0;v<q;++v) if(!((D>>v)&1)) forced |= vmasks[v];
    int n=__builtin_popcount((unsigned)forced);
    if(n<best){best=n;exemplar={A,B,D,forced};}
    if(n<=5) ++valid;
   }
  }
 }
 // Independent expected count: choose(10,3)*choose(10,5)*choose(11,3).
 if(rectangles!=30240 || examined!=4989600 || valid!=0 || best<6)
  {cerr<<rectangles<<" "<<examined<<" "<<valid<<" "<<best<<"\n";throw runtime_error("Unexpected enumeration result");}
 cout << "rectangles="<<rectangles<<" choices="<<examined<<" valid="<<valid<<" minimum_forced="<<best<<" exemplar_masks=";
 for(auto s:exemplar) cout << s << " ";
 cout<<"\nPASS\n";
}
