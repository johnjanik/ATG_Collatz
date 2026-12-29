// Propagate each pair's starting distribution through all seven windows.
// No observed previous discrepancy enters either reference after time zero.
#include "pairs.hpp"
#include <cmath>
#include <numeric>
using Dist=array<double,19>;
Dist tab[2][2][37][37][3],delta[19];
double choose(int n,int k){
    if(n<k)return 0;
    V x=1;
    for(int h=1;h<=k;++h)x=x*(n+1-h)/h;
    return double(x);
}
struct Metric{
    double live=0,exit=0,due=0,passed=0,hit=0,band=0,atom=0;
    void add(const Metric& m){
        live+=m.live;exit+=m.exit;due+=m.due;passed+=m.passed;
        hit+=m.hit;band+=m.band;atom+=m.atom;
    }
};
Metric accum[65][3][7];
double grid[3][7][109][19],live[127],due[109];
vector<pair<int,int>> bands,atoms;
void setup(){
    ifstream in("build/boundary.txt");assert(in);
    int a,b,p,u,v,r;
    while(in>>a>>b>>p>>u>>v>>r){
        Dist z;double n=0;
        for(auto& x:z){in>>x;n+=x;}
        if(a!=b || a>1)continue;
        for(auto& x:z)x/=n;
        tab[a][p][u][v][r]=z;
    }
    for(int d=0;d<=18;d++)delta[d][d]=1;
    for(int f=0;f<=126;++f)live[f]=choose(126-f,7);
    for(int f=0;f<=108;++f){
        due[f]=choose(108-f,6);
        for(int d=0;d<=18;d++){
            if(live[f+d]==0)continue;
            double loss=log2(live[f]/live[f+d]);
            if(loss>=4.10 && loss<=4.12)bands.emplace_back(f,d);
            if(V(live[f])*2697==V(live[f+d])*46483)atoms.emplace_back(f,d);
        }
    }
}
void pair_law(const Row& x,const Row& y,int model){
    array<double,127> prev{};prev[0]=1;
    for(int j=0;j<7;j++){
        int u=x.wt[j],v=y.wt[j];if(u>v)swap(u,v);
        assert(u>=1);
        int p=x.x[j]&1,r=x.mod[8+j]%3;
        const Dist& mass=model==0?delta[misses(x.x[j]^y.x[j])]:
                         model==1?tab[0][0][u][v][0]:tab[1][p][u][v][r];
        Metric m;
        array<double,127> next{};
        double hit=0,z=0;
        for(int d=0;d<=18;d++){if(d<=12)hit+=mass[d];z+=(18-d)*mass[d];}
        for(int f=0;f<=18*j;f++){
            if(prev[f]==0)continue;
            m.live+=prev[f]*live[f];
            m.due+=prev[f]*due[f];
            auto g=grid[model][j][f];
            for(int d=0;d<=18;d++){
                auto w=prev[f]*mass[d];g[d]+=w;next[f+d]+=w;
            }
        }
        m.hit=m.live*hit;m.passed=m.due*z;m.due*=18;
        for(int f=0;f<=18*(j+1);f++)m.exit+=next[f]*live[f];
        if(j==6){
            for(auto [f,d]:bands)m.band+=prev[f]*live[f]*mass[d];
            for(auto [f,d]:atoms)m.atom+=prev[f]*live[f]*mass[d];
            assert(abs(accumulate(next.begin(),next.end(),0.)-1)<1e-10);
        }
        accum[64][model][j].add(m);
        accum[x.batch][model][j].add(m);
        if(x.batch!=y.batch)accum[y.batch][model][j].add(m);
        prev=next;
    }
}
int main(int argc,char** argv){
    assert(argc==2);string s=argv[1];setup();auto A=load(s,true);
    map<V,vector<unsigned>> groups;
    for(unsigned i=0;i<A.size();i++){
        V key=0;for(int j=7;j<=14;j++)key=key*6+A[i].mod[j]%6;
        groups[key].push_back(i);
    }
    V n=0;
    for(const auto& [key,rows]:groups)for(unsigned i=1;i<rows.size();i++)for(unsigned h=0;h<i;h++){
        n++;
        for(int m=0;m<3;m++)pair_law(A[rows[i]],A[rows[h]],m);
    }
    cerr<<s<<" mod 6 path pairs "<<n<<"\n";
    ofstream out("build/"+s+".flow");out.precision(17);
    for(auto& batch:accum)for(auto& model:batch)for(auto& x:model){
        out<<x.live<<" "<<x.exit<<" "<<x.due<<" "<<x.passed<<" "<<x.hit<<" "<<x.band<<" "<<x.atom<<"\n";
    }
    ofstream bin("build/"+s+".grid",ios::binary);
    bin.write(reinterpret_cast<char*>(grid),sizeof(grid));
}
