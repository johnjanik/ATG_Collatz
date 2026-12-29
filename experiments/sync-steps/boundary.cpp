// Exact two-row distribution in one window with the first a parities
// and the final residue mod 3^b prescribed on EACH row.
#include <array>
#include <iostream>
#include <algorithm>
#include <cassert>
#include <string>
#include <vector>
using namespace std;
using U=__uint128_t;
constexpr int M=9,N=35*M;
using Bucket=array<U,19>;
int pc(int z){return (z&1)+(z>>1);}
int step(int r,int w){
 for(int i=0;i<2;i++){r=(((w>>i)&1)?3*r+1:r)*5%9;}
 return r;
}
string dec(U v){
 string s;do{s+=char('0'+v%10);v/=10;}while(v);
 reverse(s.begin(),s.end());return s;
}
int main(){
 // For the last 17 letters start with residue zero. The omitted input
 // contribution is restored below using the two actual suffix weights.
 vector<Bucket> x(N*N),y(N*N);
 x[0][0]=1;
 int nxt[N][4];
 for(int i=0;i<N;i++)for(int w=0;w<4;w++)nxt[i][w]=(i/M+pc(w))*M+step(i%M,w);
 for(int j=0;j<17;j++){
  fill(y.begin(),y.end(),Bucket{});
  int size=(2*j+1)*M;
  for(int a=0;a<size;a++)for(int b=0;b<size;b++){
   const auto& in=x[a*N+b];

   for(int u=0;u<4;u++)for(int v=0;v<4;v++){
    auto& z=y[nxt[a][u]*N+nxt[b][v]];
    for(int d=0;d<=j;d++)z[d+(u!=v)]+=in[d];
   }
  }
  x.swap(y);
 }
 int inv=1;for(int i=0;i<34;i++)inv=inv*5%9;
 for(int a=0;a<=2;a++)for(int b=0;b<=2;b++){
  int m=b==0?1:b==1?3:9;
  for(int p=0;p<(1<<a);p++)for(int w=0;w<=36;w++)for(int w2=w;w2<=36;w2++)for(int r=0;r<m;r++){
    Bucket counts{};
    vector<pair<int,int>> terms[2];
    for(int side=0;side<2;side++)
    for(int h=0;h<4;h++)if((h&((1<<a)-1))==p){
      int k=(side?w2:w)-pc(h);if(k<0||k>34)continue;
      int start=step(0,h)*inv*(k==0?1:k==1?3:0)%9;
      for(int s=0;s<9;s++)if((start+s)%m==r)terms[side].emplace_back(h,k*9+s);
    }
    for(auto [u,i]:terms[0])for(auto [v,j]:terms[1]){
      for(int d=0;d<18;d++)counts[d+(u!=v)]+=x[i*N+j][d];
    }
    U sum=0;for(auto n:counts)sum+=n;
    if(!sum)continue;
    cout<<a<<" "<<b<<" "<<p<<" "<<w<<" "<<w2<<" "<<r;
    for(auto n:counts)cout<<" "<<dec(n);
    cout<<"\n";
  }
 }
}
