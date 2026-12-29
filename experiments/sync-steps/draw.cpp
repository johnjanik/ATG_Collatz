// Independent samples at m=126. Uniform ranks in the prefix tree, then
// the prescribed high bit, then exact rejection on the remaining 126 steps.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
using U=__uint128_t;
using V=std::uint64_t;
constexpr int m=126;
struct Wide {
    U lo,hi;
    Wide plus(Wide q)const {U a=lo+q.lo;return {a,hi+q.hi+(a<lo)};}
    Wide triple()const{return plus(*this).plus(*this);}
    Wide half()const{return {(lo>>1)|(hi<<127),hi>>1};}
    Wide step(bool odd)const {
        auto y=half();
        return odd?y.triple().plus({2,0}):y;
    }
    bool lt(Wide q)const{return hi==q.hi?lo<q.lo:hi<q.hi;}
};
static U ways[m+1][m+2];
int main(int argc,char**argv){
    if(argc!=4)return 2;
    const int batches=std::stoi(argv[1]), size=std::stoi(argv[2]);
    const V seed=std::stoull(argv[3]);
    int low[2*m+1],w=0;
    Wide power={1,0};
    for(int i=0;i<=2*m;++i){
        Wide target=i<128?Wide{U(1)<<i,0}:Wide{0,U(1)<<(i-128)};
        while(power.lt(target)){power=power.triple();++w;}
        low[i]=w;
    }
    for(int j=low[m];j<=m;++j)ways[m][j]=1;
    for(int i=m-1;i>=0;--i)for(int j=low[i];j<=i;++j)
        ways[i][j]=ways[i+1][j]+ways[i+1][j+1];
    const U total=ways[0][0];
    U mask=1;
    while(mask<total-1)mask=mask*2+1;
    std::cerr<<"total "<<V(total>>64)<<" "<<V(total)<<"\n";
    std::cout<<"batch,trial,n_hi,n_lo\n";
    for(int batch=0;batch<batches;++batch){
        std::mt19937_64 rng(seed+batch);
        int done=0,trials=0;
        while(done<size){
            U rank;
            do {U top=rng();rank=((top<<64)|rng())&mask;}while(rank>=total);
            ++trials;
            w=0;
            U n=U(1)<<m;
            Wide y={0,0}, q={1,0};
            for(int t=0;t<m;++t){
                U boundary=ways[t+1][w];
                bool odd=rank>=boundary;
                if(odd)rank-=boundary;
                if((y.lo&1)!=odd){n|=U(1)<<t;y=y.plus(q);}
                y=y.step(odd);
                if(odd){++w;q=q.triple();}
            }
            // For t <= m the state and q fit in 201 bits.
            // In the second part reject as soon as w>=177. Before
            // rejection the state is < 2^233 (see README).
            assert(!rank);
            y=y.plus(q);
            bool accept=true;
            for(int t=m+1;t<=2*m;++t){
                bool odd=y.lo&1;
                w+=odd;
                if(w<low[t]||5*w>=7*m){accept=false;break;}
                y=y.step(odd);
            }
            if(accept){
                std::cout<<batch<<','<<trials<<','<<V(n>>64)<<','<<V(n)<<'\n';
                ++done;
            }
        }
        std::cout<<std::flush;
        std::cerr<<batch<<" "<<trials<<"\n"<<std::flush;
    }
}
