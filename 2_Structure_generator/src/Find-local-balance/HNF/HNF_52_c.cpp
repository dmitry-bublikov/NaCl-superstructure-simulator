// CELL 52 (20+20 sites), cation-centered local valence balance.
// Row HNF [1 0 3; 0 1 12; 0 0 20]; r=n3-3*n1-12*n2 mod 20.
// Specialized cyclic stencil, CRT mod-6 strict table, bounded-memory interval search.
#include "HNF.h"
#include <algorithm>
#include <array>
#include <cstdint>
#include <numeric>
#include <vector>
namespace {
constexpr int N=20, MAXQ=3, MAXC=7;
using Charges=std::array<int,N>;
using Counts=std::array<int,8>;
using Key=std::uint64_t;
template<std::size_t K> bool expand(const std::array<int,K>& h,Charges& q){
    int i=0;for(int z=0;z<int(K);++z){if(h[z]<0||h[z]>N-i)return false;for(int j=0;j<h[z];++j)q[i++]=z;}return i==N;
}
int total(const Charges& q){return std::accumulate(q.begin(),q.end(),0);}
// M^T is a row shift of M, since f(-j)=f(j+8).
int sum_at(const Charges& q,int i){return q[i]+q[(i+8)%N]+q[(i+9)%N]+q[(i+12)%N]+q[(i+16)%N]+q[(i+19)%N];}
int weight(int i,int j){int k=(j-i+N)%N;return int(k==0||k==8||k==9||k==12||k==16||k==19);}
Key key(const Charges& q,const Charges& c){
    Key k=0;for(int z:q)k+=Key(1)<<(5*z);for(int z:c)k+=Key(1)<<(5*(MAXQ+1+z));return k;
}
// The mod-2 kernel is constant on each parity class. The mod-3
// kernel has period 10, with the following five independent basis vectors
// (each row is repeated twice). CRT gives exactly 4*3^5 residue vectors.
constexpr int basis[5][10]={{1,2,2,2,2,1,0,0,0,0},{1,0,1,1,1,0,1,0,0,0},{2,2,1,2,2,0,0,1,0,0},{1,1,1,0,1,0,0,0,1,0},{2,2,2,2,1,0,0,0,0,1}};
std::vector<Key> build_strict(){
    std::vector<Key> keys;Charges q{},c{},r{};
    for(int code=0;code<243;++code){int v=code,b[5]{};for(int& x:b){x=v%3;v/=3;}
        for(int p=0;p<4;++p){
            for(int i=0;i<N;++i){int z=0;for(int j=0;j<5;++j)z+=b[j]*basis[j][i%10];z%=3;r[i]=z+3*((((p>>(i%2))&1)+z)%2);}
            auto rec=[&](auto&& self,int i,int Q)->void{
                if(Q>3*N)return;
                if(i==N){for(int j=0;j<N;++j){int v=sum_at(q,j);if(v%6||v/6>MAXC)return;c[j]=v/6;}keys.push_back(key(q,c));return;}
                for(int z=r[i];z<=MAXQ;z+=6){q[i]=z;self(self,i+1,Q+z);}
            };rec(rec,0,0);
        }
    }
    std::sort(keys.begin(),keys.end());keys.erase(std::unique(keys.begin(),keys.end()),keys.end());return keys;
}
bool strict_neutral(const Charges& q,const Charges& c){
    int odd=0,h[6]{};for(int z:q){odd+=z%2;++h[z%6];}
    if(odd%10)return false;
    for(int n:h)if(n%2)return false;
    static const auto keys=build_strict();return std::binary_search(keys.begin(),keys.end(),key(q,c));
}
// For each incomplete octahedron, use exact extrema over the remaining
// multiset, ignoring competition between rows (a necessary relaxation).
// Greedy earliest-upper-end matching of occupied centers to these intervals
// is exact for the relaxed interval problem; it cannot reject a real solution.
struct Search {
    Charges q{},targets{},partial{};
    Counts counts{};
    int D;
    std::array<Charges,N+1> remaining{};
    bool feasible(int pos)const{
        int prefix[N+1]{},k=0;
        for(int z=0;z<=MAXQ;++z)for(int j=0;j<counts[z];++j){++k;prefix[k]=prefix[k-1]+z;}
        Charges lo{},hi{};
        for(int i=0;i<N;++i){int m=remaining[pos][i];
            lo[i]=partial[i]+prefix[m]-D;
            hi[i]=partial[i]+prefix[k]-prefix[k-m]+D;
        }
        unsigned used=0;
        for(int t:targets)if(t){int best=-1;for(int i=0;i<N;++i)if(!(used&(1u<<i))&&lo[i]<=t&&t<=hi[i]&&(best<0||hi[i]<hi[best]))best=i;
            if(best<0)return false;used|=1u<<best;}
        return true;
    }
    void put(int pos,int z,int sign){for(int i=0;i<N;++i)partial[i]+=sign*weight(i,pos)*z;}
    bool dfs(int pos){
        if(pos==N)return feasible(pos);
        // Bound before expensive tails; exact at leaf. Rotation fixes a minimum
        // at 0; reflection preserves sorted sums and permits q[1]<=q[N-1].
        if((pos>=4)&&!feasible(pos))return false;
        for(int z=0;z<=MAXQ;++z)if(counts[z]&&(pos!=N-1||q[1]<=z)){
            q[pos]=z;--counts[z];put(pos,z,1);bool ok=dfs(pos+1);put(pos,z,-1);++counts[z];if(ok)return true;
        }return false;
    }
    bool run(const Charges& n,const Charges& c){
        for(int pos=N-1;pos>=0;--pos)for(int i=0;i<N;++i)remaining[pos][i]=remaining[pos+1][i]+weight(i,pos);
        for(int z:n)++counts[z];for(int i=0;i<N;++i)targets[i]=6*c[i];
        q[0]=n.front();--counts[q[0]];put(0,q[0],1);return dfs(1);
    }
};
bool solve(const Stoichiometry& st,RunContext& ctx){
    Charges q{},c{};if(!expand(st.anion,q)||!expand(st.cation,c)||ctx.delta<0)return false;
    if(c.back()==0){++ctx.path_all_center_vacancy;return true;}
    const int Q=total(q),D=ctx.delta;
    if(c.front()==c.back()){
        if(D==0){++ctx.path_uniform_d0;return Q==N*c.front()&&q.front()==q.back();}
        ++ctx.path_uniform_dpos;
    }else if(D>0&&std::all_of(c.begin(),c.end(),[&](int z){return z==0||z==c.back();}))++ctx.path_single_center_vacancy;
    else ++ctx.path_general_mixed;
    if(D>=42)return true;
    if(D==0&&Q==total(c))return strict_neutral(q,c);
    // Six distinct neighbors in every octahedron.
    int lo=std::accumulate(q.begin(),q.begin()+6,0);
    int hi=std::accumulate(q.end()-6,q.end(),0),occupied=0,ts=0;
    for(int z:c)if(z){int t=6*z;++occupied;ts+=t;if(t-D>hi||t+D<lo)return false;}
    if(ts-occupied*D>6*Q||ts+occupied*D+(N-occupied)*hi<6*Q)return false;
    bool result=false;if(ctx.lookup(st,result))return result;++ctx.solver_calls;
    Search search{};search.D=D;result=search.run(q,c);ctx.store(st,result);return result;
}
} // namespace
const SolverDescriptor HNF_52_c{52,N,{{{1,0,3},{0,1,12},{0,0,20}}},solve,BalanceCenter::Cation};
