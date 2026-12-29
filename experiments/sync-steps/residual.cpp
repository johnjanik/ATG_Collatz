// Pair-weighted incident totals for the corrected distribution at each d.
#include "pairs.hpp"
#include <cmath>
using Dist=array<double,19>;
Dist table[3][3][4][37][37][9];
struct Cell {
 Dist seen,expected;
 double n;
 void add(double mass,int d,const Dist& p){
   n+=mass;seen[d]+=mass;
   for(int i=0;i<=18;i++)expected[i]+=mass*p[i];
 }
};
int main(int argc,char**argv){
 assert(argc==2);string s=argv[1];auto A=load(s,true);
 ifstream input("build/boundary.txt");
 int a,b,p,u,v,r;
 while(input>>a>>b>>p>>u>>v>>r){
   auto& V=table[a][b][p][u][v][r];double n=0;
   for(auto& z:V){input>>z;n+=z;}assert(n>0);
   for(auto& z:V)z/=n;
 }
 double mass[109];
 for(int f=0;f<=108;f++){
   V z=1;for(int l=1;l<=7;l++)z=z*(127-l-f)/l;
   mass[f]=z;
 }
 ofstream out("build/"+s+".residual");out.precision(17);
 for(int m:{2,3,4,6,9}){
   if(s=="F" && m!=2)continue;
   int a=0,b=0,k=m;
   while(k%2==0){a++;k/=2;}
   int radix=k;while(k%3==0){b++;k/=3;}
   map<V,vector<unsigned>> groups;
   for(unsigned i=0;i<A.size();i++){
      V sig=0;for(int t=7;t<=14;t++)sig=sig*m+A[i].mod[t]%m;
      groups[sig].push_back(i);
   }
   Cell stats[65][7]={};
   for(const auto& [sig,rows]:groups)for(unsigned i=1;i<rows.size();i++){
     const auto& x=A[rows[i]];
     for(unsigned l=0;l<i;l++){
       const auto& y=A[rows[l]];int f=0;
       for(int j=0;j<7;j++){
          int w=x.wt[j],v=y.wt[j];if(w>v)swap(w,v);
          int p=x.x[j]&((1<<a)-1),r=x.mod[8+j]%radix;
          int d=misses(x.x[j]^y.x[j]);
          const auto& dist=table[a][b][p][w][v][r];
          stats[64][j].add(mass[f],d,dist);
          stats[x.batch][j].add(mass[f],d,dist);
          if(x.batch!=y.batch)stats[y.batch][j].add(mass[f],d,dist);
          f+=d;
       }
     }
   }
   for(int j=0;j<7;j++)for(int i=0;i<=64;i++){
     auto& h=stats[i][j];
     out<<"P"<<a<<b<<" "<<j<<" "<<i<<" "<<h.n;
     for(auto v:h.seen)out<<" "<<v;
     for(auto v:h.expected)out<<" "<<v;
     out<<"\n";
   }
 }
}
