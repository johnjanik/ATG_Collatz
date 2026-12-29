// Independently reconstruct the earlier G histograms from their raw labels.
#include "pairs.hpp"
int main(int argc,char** argv){
    assert(argc==2);
    string s=argv[1];
    auto A=load(s,false);
    array<vector<Row>,64> by;
    for(const auto& r:A)by[r.batch].push_back(r);
    Ledger out;
    for(const auto& vec:by)for(unsigned a=0;a<vec.size();++a){
        for(unsigned b=0;b<a;++b){
            int f=0;
            for(int j=0;j<7;++j){
                int d=misses(vec[a].x[j]^vec[b].x[j]);
                out.add(j,f,d);
                f+=d;
            }
        }
    }
    ofstream dst("build/"+s+".Gcheck");
    out.write(dst,"G");
}
