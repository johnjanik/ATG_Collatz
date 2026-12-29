// Test the same H pairs at all eight continuation boundaries.
// The local reference uses both observed row weights, the common low
// entry bits and the common outgoing ternary class.
#include "pairs.hpp"
struct Path {
 Ledger obs;
 unordered_map<V,V> meta;
};
int main(int argc,char**argv){
 assert(argc==2);
 string s=argv[1];
 auto A=load(s,true);
 ofstream stats("build/"+s+".path"),types("build/"+s+".conditions");
 for(int m:{2,3,4,6,9,36}){
   int a=0,b=0,k=m;
   while(k%2==0){a++;k/=2;}
   int radix=k;
   while(k%3==0){b++;k/=3;}
   assert(k==1);
   unordered_map<V,vector<unsigned>> groups;
   for(unsigned i=0;i<A.size();i++){
      V sig=0;for(int t=7;t<=14;t++)sig=sig*m+A[i].mod[t]%m;
      groups[sig].push_back(i);
   }
   Path path;
   V npairs=0,active=0,maxsize=0;
   for(const auto& [sig,rows]:groups){
    if(rows.size()<2)continue;
    active+=rows.size();
    maxsize=max(maxsize,V(rows.size()));
    for(unsigned i=0;i<rows.size();i++){
     auto& x=A[rows[i]];
     for(unsigned l=0;l<i;l++){
        auto& y=A[rows[l]];int f=0;++npairs;
        for(int j=0;j<7;j++){
          int d=misses(x.x[j]^y.x[j]);
          path.obs.add(j,f,d);
          int w=x.wt[j],v=y.wt[j];if(w>v)swap(w,v);
          assert(w>=b);
          int p=x.x[j]&((1<<a)-1),r=x.mod[j+8]%radix;
          assert(unsigned(p)==(y.x[j]&((1U<<a)-1)));
          V key=((((j*109+f)*37+w)*37+v)*4+p)*9+r;
          path.meta[key]++;
          f+=d;
        }
     }
    }
   }
   string key="P"+to_string(a)+to_string(b);
   path.obs.write(stats,key);
   vector<pair<V,V>> sorted(path.meta.begin(),path.meta.end());sort(sorted.begin(),sorted.end());
   for(auto [idx,n]:sorted){
     auto h=idx;auto r=h%9;h/=9;auto p=h%4;h/=4;
     auto v=h%37;h/=37;auto w=h%37;h/=37;
     types<<key<<" "<<1+h/109<<" "<<h%109<<" "<<w<<" "<<v<<" "<<p<<" "<<r<<" "<<n<<"\n";
   }
   cerr<<s<<" "<<m<<" "<<npairs<<" "<<active<<" "<<maxsize<<"\n";
 }
}
