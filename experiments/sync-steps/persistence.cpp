// Entry-weighted consecutive successes and unweighted position profiles
// for pairs that synchronize at all eight continuation boundaries.
#include "pairs.hpp"
struct Pred{double fixed,cut;};
Pred prob[37][37][4][9];
struct Cell {
 double value[13];
 void add(double* x){for(int j=0;j<13;j++)value[j]+=x[j];}
};
int main(int argc,char**argv){
 assert(argc>=2);string s=argv[1];auto A=load(s,true);
 V mass[109];for(int f=0;f<=108;f++){
  V z=1;for(int k=1;k<=7;k++)z=z*(127-k-f)/k;mass[f]=z;
 }
 ofstream out("build/"+s+".profile"),ser("build/"+s+".serie");
 ser.precision(17);
 for(int m:{2,3,4,6,9,36}){
   if(s=="F" && m!=6)continue;
   int a=0,b=0,k=m;while(k%2==0){a++;k/=2;}
   int radix=k;while(k%3==0){b++;k/=3;}
   string key="P"+to_string(a)+to_string(b);
   ifstream fp("build/"+key+".ref");assert(fp);
   int v,u,p,r;double x,y;
   while(fp>>v>>u>>p>>r>>x>>y)prob[v][u][p][r]={x,y};
   map<V,vector<unsigned>> groups;
   for(unsigned i=0;i<A.size();i++){
      V sig=0;for(int t=7;t<=14;t++)sig=sig*m+A[i].mod[t]%m;
      groups[sig].push_back(i);
   }
   V pos[7][18]={}; Cell z[65][7]={};
   V count=0;
   for(const auto& [sig,rows]:groups)for(unsigned i=1;i<rows.size();i++){
     auto& a1=A[rows[i]];
     for(unsigned l=0;l<i;l++){
        auto& a2=A[rows[l]];int f=0;++count;
        Pred pr[7];int d[7];V masks[7];
        for(int j=0;j<7;j++){
          masks[j]=a1.x[j]^a2.x[j];d[j]=misses(masks[j]);
          int w=a1.wt[j],v=a2.wt[j];if(w>v)swap(w,v);
          pr[j]=prob[w][v][a1.x[j]&((1<<a)-1)][a1.mod[7+j+1]%radix];
        }
        for(int j=0;j<7;j++){
          V mm=(masks[j]|(masks[j]>>1))&ALT;
          for(int h=0;h<18;h++)pos[j][h]+=1-((mm>>(2*h))&1);
          double wt=mass[f],a=(d[j]<=12),px=pr[j].fixed,py=pr[j].cut;
          double h=(j<6 && d[j+1]<=12),sx=(j<6?pr[j+1].fixed:0),sy=(j<6?pr[j+1].cut:0);
          double rec[13]={wt,wt*a,wt*px,wt*py,wt*a*h,wt*px*sx,wt*py*sy,wt*(a-py)*(h-sy),
              wt*a*sy,wt*(a-px)*(h-sx),wt*a*sx,wt*(a-py),wt*(a-px)};
          z[64][j].add(rec);z[a1.batch][j].add(rec);
          if(a1.batch!=a2.batch)z[a2.batch][j].add(rec);
          f+=d[j];
        }
     }
   }
   if(!count)continue;
   for(int j=0;j<7;j++){
     out<<key<<" "<<j+1<<" "<<count;
     for(auto k:pos[j])out<<" "<<k;
     out<<"\n";
     for(int i=0;i<=64;i++){
        ser<<key<<" "<<j+1<<" "<<i;
        for(auto x:z[i][j].value)ser<<" "<<x;
        ser<<"\n";
     }
   }
 }
}
