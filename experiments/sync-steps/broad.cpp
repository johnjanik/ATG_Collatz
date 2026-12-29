// Primary H population and same-pair adjacent transitions. The H samples are
// independent. The primary G analysis uses the earlier within-batch counts.
#include "pairs.hpp"
V joint[6][91][19][19]={};
Ledger whole,weights,batches[64];
struct Stats {uint32_t hist[7][109][19]; V adj[6][19][19];};
Stats inc[64],tmp;
V mass[109];
void collect(int b) {
 auto& obj=inc[b];
 for(int j=0;j<7;j++){
    for(int f=0;f<=18*j;f++)for(int d=0;d<19;d++)obj.hist[j][f][d]+=tmp.hist[j][f][d];
    if(j<6)for(int d=0;d<19;d++)for(int e=0;e<19;e++)obj.adj[j][d][e]+=tmp.adj[j][d][e];
 }
}
struct Word{V y[7];int w,idx;};
int main(int argc,char**argv){
 assert(argc==2);string s=argv[1];
 auto xs=load(s,true);
 // Reorder by batch. Assign disjoint batches for a replication diagnostic.
 vector<Word> rows;
 for(const auto& x:xs){
    Word q{};q.w=x.w;q.idx=x.batch;
    copy(x.x,x.x+7,q.y);rows.push_back(q);
 }
 sort(rows.begin(),rows.end(),[](const Word&a,const Word&b){return a.idx<b.idx;});
 int lo[65]={};
 for(auto& x:rows)lo[x.idx+1]++;
 for(int i=1;i<=64;i++)lo[i]+=lo[i-1];
 for(int f=0;f<=108;f++){
    V v=1;for(int i=1;i<=7;i++)v=v*(127-i-f)/i;mass[f]=v;
 }
 for(int a=0;a<64;a++)for(int b=0;b<=a;b++){
   tmp={};
 for(int i=lo[a];i<lo[a+1];i++){
   auto &x=rows[i];
   for(int k=lo[b];k<min(i,lo[b+1]);k++){
     auto &y=rows[k];
     int f[8]={},d[7];
     for(int j=0;j<7;++j){
       d[j]=misses(x.y[j]^y.y[j]);
       f[j+1]=f[j]+d[j];
     }
     for(int j=0;j<7;j++)++tmp.hist[j][f[j]][d[j]];
     for(int j=0;j<6;j++)tmp.adj[j][d[j]][d[j+1]]+=mass[f[j]];
     for(int j=0;j<6;++j)++joint[j][f[j]][d[j]][d[j+1]];
     if(x.w==y.w)weights.pair(f,d);

   }
 }
 collect(a);if(b!=a)collect(b);
 for(int j=0;j<7;j++)for(int f=0;f<=18*j;f++)for(int d=0;d<=18;d++){
   auto cnt=tmp.hist[j][f][d];whole.counts[j][f][d]+=cnt;if(a==b)batches[a].counts[j][f][d]+=cnt;
 }
 }
 ofstream ib("build/"+s+".inc",ios::binary),ab("build/"+s+".adj",ios::binary);
 for(auto& obj:inc){
    ib.write((char*)obj.hist,sizeof(obj.hist));
    ab.write((char*)obj.adj,sizeof(obj.adj));
 }
 ofstream out("build/"+s+".broad"),js("build/"+s+".joint");
 whole.write(out,"all");weights.write(out,"W");
 for(int b=0;b<64;b++)batches[b].write(out,"b"+to_string(b));
 for(int j=0;j<6;j++)for(int f=0;f<=18*j;f++)
   for(int d=0;d<=18;d++)for(int e=0;e<=18;e++)
    if(auto v=joint[j][f][d][e])js<<j+1<<" "<<f<<" "<<d<<" "<<e<<" "<<v<<"\n";
}
