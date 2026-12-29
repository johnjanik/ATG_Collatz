// Uniform rejection sampler for H at m=126. Unrank the first 126 bits in
// blocks of 14, with exact integer weights. Store the original shell label.
#include <cstdint>
#include <cstdio>
#include <cassert>
#include <random>
#include <vector>
#include <algorithm>
#include <cstdlib>
#include <string>
#include "build/floors.hpp"
using namespace std;
using U=__uint128_t;
using V=uint64_t;
const int B=14, M=(1<<B)-1;
struct W{
  V a,b,c,d;
  inline W shr() const {return {(a>>B)|(b<<(64-B)),(b>>B)|(c<<(64-B)),(c>>B)|(d<<(64-B)),d>>B};}
  inline W scale(V k,V add) const {
    U t=U(a)*k+add; V x=t;
    t=U(b)*k+(t>>64); V y=t;
    t=U(c)*k+(t>>64); V z=t;
    return {x,y,z,d*k+V(t>>64)};
  }
};
unsigned wt[M+1],endpt[M+1],minprior[36][M+1];
unsigned pow3[15];
U inverse3[127], Lifts[M+1];
struct Choice{unsigned v; U lo,hi,suffix; double recip; vector<unsigned> r;};
struct Node{U ways;int shift;unsigned char bucket[1025];vector<Choice> list;};
Node tree[10][127];
void setup(){
 pow3[0]=1;for(int i=1;i<=B;i++)pow3[i]=3*pow3[i-1];
 inverse3[0]=1;for(int i=1;i<=126;i++)inverse3[i]=inverse3[i-1]*((U(-1)/3)*2+1);
 assert(inverse3[1]*3==1);
 for(unsigned r=0;r<=M;r++){
  unsigned x=r,v=0;
  for(int j=1;j<=B;j++){
   v+=x&1;x=(x&1)?(3*x+1)/2:x/2;
   for(int block=0;block<36;block++){
     auto s=low[B*block+j];
     if(s>v)minprior[block][r]=max(minprior[block][r],s-v);
   }
  }
  wt[r]=v;endpt[r]=x;
  // Minus the affine offset divided by 3^v, modulo 2^128.
  Lifts[r]=r-(U(x)*inverse3[v]<<B);
 }
 for(unsigned w=low[126];w<=126;++w)tree[9][w].ways=1;
 for(int t=8;t>=0;--t)for(unsigned w=low[t*B];w<=unsigned(t*B);++w){
   auto& a=tree[t][w];
   vector<unsigned> rs[15];
   for(unsigned r=0;r<=M;r++)if(w>=minprior[t][r])rs[wt[r]].push_back(r);
   for(unsigned v=0;v<=B;v++)if(rs[v].size()){
      U b=tree[t+1][w+v].ways;assert(b);
      auto end=a.ways+b*rs[v].size();
      a.list.push_back({v,a.ways,end,b,1./double(b),move(rs[v])});a.ways=end;
   }
   a.shift=0;while((a.ways>>a.shift)>=1024)a.shift++;
   unsigned pos=0;
   for(unsigned k=0;k<=1024;k++){
     while(pos+1<a.list.size() && a.list[pos].hi<=(U(k)<<a.shift))pos++;
     a.bucket[k]=pos;
   }
 }
}
inline U unrank(U rank){
 U n=0;unsigned w=0;
 for(int t=0;t<9;t++){
   const auto& node=tree[t][w];
   unsigned j=node.bucket[unsigned(rank>>node.shift)];
   while(rank>=node.list[j].hi)j++;
   const auto& g=node.list[j];
   rank-=g.lo;
   // Fast division estimate with exact quotient and remainder correction.
   unsigned index=unsigned(double(rank)*g.recip);
   U used=g.suffix*index;
   if(used>rank){--index;used-=g.suffix;}
   rank-=used;
   if(rank>=g.suffix){++index;rank-=g.suffix;}
   assert(rank<g.suffix && index<g.r.size());
   unsigned r=g.r[index];
   n+=(Lifts[r]*inverse3[w])<<(B*t);
   w+=g.v;
 }
 return (n&((U(1)<<126)-1))|(U(1)<<126);
}
int main(int argc,char**argv){
 if(argc!=3)return 1;
 setup();
 const U total=tree[0][0].ways;
 fprintf(stderr,"rank space %llu %llu\n",(unsigned long long)(total>>64),(unsigned long long)total);
 U mask=1;while(mask<total-1)mask=mask*2+1;
 size_t target=stoull(argv[1]);
 mt19937_64 gen(stoull(argv[2]));
 size_t trials=0,s=0,g=0,h=0;
 puts("proposal,n_hi,n_lo");
 while(h<target){
  U rank;
  do{U top=gen();rank=((top<<64)|gen())&mask;}while(rank>=total);
  ++trials;
  U n=unrank(rank);W y={V(n),V(n>>64),0,0};
  unsigned w=0;
  for(int j=0;j<9;j++){
    unsigned a=y.a&M;
    assert(w>=minprior[j][a]);w+=wt[a];
    y=y.shr().scale(pow3[wt[a]],endpt[a]);
  }
  bool ok=true;
  for(int j=9;j<18;j++){
    unsigned a=y.a&M;
    if(w<minprior[j][a]||w+wt[a]>=177){ok=false;break;}
    w+=wt[a];y=y.shr().scale(pow3[wt[a]],endpt[a]);
  }
  if(!ok)continue;
  ++s;
  unsigned past=w;
  // After 252 steps we only need the next 252 parity bits. Arithmetic
  // modulo 2^256 consumes 14 bits of precision per subsequent block.
  for(int j=18;j<36;j++){
    unsigned a=y.a&M;
    if(w<minprior[j][a]){ok=false;break;}
    w+=wt[a];y=y.shr().scale(pow3[wt[a]],endpt[a]);
  }
  if(!ok)continue;
  ++g;
  if(w-past>=142){
   ++h;
   printf("%zu,%llu,%llu\n",trials,(unsigned long long)(n>>64),(unsigned long long)n);
   if(h%4096==0||h==target){fflush(stdout);fprintf(stderr,"%zu %zu %zu %zu\n",trials,s,g,h);}
  }
 }
}
