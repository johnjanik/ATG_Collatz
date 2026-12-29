// Nested equal-weight tests with genuine state residues at every specified cut.
#include "pairs.hpp"
using Hist=unordered_map<unsigned,unsigned>;
struct Local{
 Ledger data;Hist hist;
 void add(const Row& r,int j,int f,int d,int a,int b){
  data.add(j,f,d);int v=r.wt[j];
  // Only store prefix bits and terminal trits used by the conditioned reference.
  unsigned key=((((j*109+f)*37+v)*4+(r.x[j]&((1<<a)-1)))*9+r.mod[j+8]%(b==0?1:b==1?3:9));
  ++hist[key];
 }
 void write(ostream& out,ostream& meta,string id){
   data.write(out,id);
   vector<pair<unsigned,unsigned>> items(hist.begin(),hist.end());sort(items.begin(),items.end());
   for(auto [key,n]:items){
    unsigned k=key;unsigned end=k%9;k/=9;unsigned pre=k%4;k/=4;
    unsigned v=k%37;k/=37;
    meta<<id<<" "<<k/109+1<<" "<<k%109<<" "<<v<<" "<<pre<<" "<<end<<" "<<n<<"\n";
   }
 }
};
Ledger depth[7][7],both[7],distant;
Local loc[2][6];
int moduli[7]={1,2,3,6,36,216,1296};
int lowbits[6]={0,1,0,1,2,2},trits[6]={0,0,1,1,0,2};
int main(int argc,char**argv){
 assert(argc==3);
 string samples=argv[1];bool H=string(argv[2])=="H",pooled=samples.size()>1;
 auto A=load(samples,H);
 sort(A.begin(),A.end(),[](const Row&a,const Row&b){
    if(a.w!=b.w)return a.w<b.w;
    if(a.u!=b.u)return a.u<b.u;
    return lexicographical_compare(a.wt,a.wt+7,b.wt,b.wt+7);
 });
 string stem="build/"+samples+(H?"H":"G");
 ofstream log(stem+".counts"),meta(stem+".meta"),groups(stem+".groups");
 const int lo=pooled?4:0;
 // Count group sizes including the final weight. For k cuts, k individual
 // weights are fixed and the remaining windows form one block.
 int N=int(A.size());
 auto same=[](const Row&a,const Row&b,int k){
    return a.w==b.w && a.u==b.u && equal(a.wt,a.wt+k,b.wt);
 };
 for(int k=lo;k<=6;k++)for(int i=0,l=0;i<N;i++){
    if(i==0||!same(A[i],A[i-1],k))l=i;
    if(i>l && (i+1==N||!same(A[i],A[i+1],k))){
      auto& x=A[i];
      groups<<k<<" "<<int(x.u)<<" "<<i+1-l;
      for(int j=0;j<k;j++)groups<<" "<<int(x.wt[j]);
      groups<<"\n";
    }
 }
 // 2^93.240504 is the separation threshold at m=126. Pass its ceiling.
 U sep=0; for(char c:string(SEP))sep=sep*10+(c-'0');
 for(int i=0,l=0;i<N;++i){
   const auto& x=A[i];
   if(!i||!same(x,A[i-1],lo))l=i;
   for(int h=l;h<i;++h){
    const auto& y=A[h];
    int d[7],f[8]={},k=lo;
    while(k<6&&x.wt[k]==y.wt[k])++k;
    int diff[8];
    int delta=0;
    for(int j=0;j<7;++j){
        d[j]=misses(x.x[j]^y.x[j]);f[j+1]=f[j]+d[j];
        diff[j]=int(x.mod[7+j])-y.mod[7+j];
        delta+=x.wt[j]-y.wt[j];
        if(!pooled&&H&&x.wt[j]==y.wt[j]){
          int tail=int(x.mod[8+j])-y.mod[8+j];
          for(int e=0;e<6;e++){
             int m=(1<<lowbits[e])*(trits[e]?trits[e]==1?3:9:1);
             if(diff[j]%m||tail%m)continue;
             loc[0][e].add(x,j,f[j],d[j],lowbits[e],trits[e]);
             if(delta==0)loc[1][e].add(x,j,f[j],d[j],lowbits[e],trits[e]);
          }
        }
    }
    diff[7]=int(x.mod[14])-y.mod[14];
    int start=int(x.mod[0])-y.mod[0];
    for(int e=0;e<7;e++){
       int m=moduli[e];
       if(start%m||diff[0]%m||diff[7]%m)continue;
       for(int j=0;j<=k;j++){
           if(j&&diff[j]%m)break;
           if(j>=lo)depth[e][j].pair(f,d);
       }
    }
    if(!pooled&&k==6){
        both[0].pair(f,d);
        for(int j=1;j<=6;j++){
           if(x.past[j-1]!=y.past[j-1])break;
           both[j].pair(f,d);
        }
    }
    if(!pooled&&((x.n>y.n?x.n-y.n:y.n-x.n)>=sep))distant.pair(f,d);
   }
 }
 for(int k=lo;k<=6;k++)for(int e=0;e<7;e++)
  depth[e][k].write(log,"M"+to_string(moduli[e])+"k"+to_string(k));
 if(!pooled){
    distant.write(log,"separated");
    for(int j=0;j<=6;j++)both[j].write(log,"past"+to_string(j));
    for(int t=0;t<2;t++)for(int e=0;e<6;e++)
      loc[t][e].write(log,meta,string(t?"C":"L")+to_string(lowbits[e])+to_string(trits[e]));
 }
 cerr<<stem<<" "<<N<<"\n";
}
