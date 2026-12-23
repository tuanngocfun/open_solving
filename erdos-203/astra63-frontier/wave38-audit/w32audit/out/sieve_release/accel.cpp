#include <cstdint>
#include <vector>
#include <array>
using U=unsigned __int128;
using Big=std::array<uint64_t,4>;
// Schoolbook multiplication of two unsigned 128-bit operands followed by
// checked addition to an unsigned 256-bit accumulator.
bool acc(Big &z, const uint64_t *a,const uint64_t *b){
  Big p{};
  for(unsigned i=0;i<2;i++){
    U c=0;
    for(unsigned j=0;j<2;j++){ U v=U(a[i])*b[j]+p[i+j]+c; p[i+j]=uint64_t(v);c=v>>64; }
    // p[i+2] is untouched in this iteration except prior carry when i=1,
    // but that carry resides at p[2], already included in the j=1 sum.
    p[i+2]=uint64_t(c);
  }
  U c=0;
  for(unsigned i=0;i<4;i++){U v=U(z[i])+p[i]+c;z[i]=uint64_t(v);c=v>>64;}
  return c==0;
}
extern "C" int residue_conv(uint64_t M,const uint64_t* A, uint64_t na, const uint64_t* B,uint64_t nb,uint64_t* C) {
  if(!M||M>10000000)return 6;
  std::vector<Big> lo(M),hi(M);
  for(uint64_t j=0;j<na;j++){auto a=A+5*j;if(a[0]>=M)return 1;if(a[2]>a[4]||(a[2]==a[4]&&a[1]>a[3]))return 2;}
  for(uint64_t j=0;j<nb;j++){auto b=B+5*j;if(b[0]>=M)return 3;if(b[2]>b[4]||(b[2]==b[4]&&b[1]>b[3]))return 4;}
  for(uint64_t j=0;j<na;j++)for(uint64_t k=0;k<nb;k++){auto a=A+5*j,b=B+5*k,t=a;auto r=t[0]*b[0]%M;if(!acc(lo[r],a+1,b+1)||!acc(hi[r],a+3,b+3))return 5;}
  for(uint64_t j=0;j<M;j++){for(unsigned k=0;k<4;k++){C[8*j+k]=lo[j][k];C[8*j+k+4]=hi[j][k];}}
  return 0;
}
