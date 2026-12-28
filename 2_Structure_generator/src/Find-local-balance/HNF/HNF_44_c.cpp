// CELL 44 (12+12 sites), cation-centered local valence balance.
// Row HNF [1 0 7; 0 1 4; 0 0 12]; r=n3-7*n1-4*n2 mod 12.
// Specialized cyclic stencil, mod-3 strict table, bounded-memory interval search.
#include "HNF.h"
#include <algorithm>
#include <array>
#include <cstdint>
#include <numeric>
#include <vector>
namespace {
constexpr int N=12, MAXQ=3, MAXC=7;
using Charges=std::array<int,N>;
using Counts=std::array<int,8>;
using Key=std::uint64_t;
template<std::size_t K> bool expand(const std::array<int,K>& h,Charges& q){
    int i=0;for(int z=0;z<int(K);++z){if(h[z]<0||h[z]>N-i)return false;for(int j=0;j<h[z];++j)q[i++]=z;}return i==N;
}
int total(const Charges& q){return std::accumulate(q.begin(),q.end(),0);}
// M^T is a row shift of M, since f(-j)=f(j+8).
int sum_at(const Charges& q,int i){return q[i]+2*q[(i+4)%N]+q[(i+8)%N]+q[(i+9)%N]+q[(i+11)%N];}
int weight(int i,int j){int k=(j-i+N)%N;return k==4?2:int(k==0||k==8||k==9||k==11);}
Key key(const Charges& q,const Charges& c){
    Key k=0;for(int z:q)k+=Key(1)<<(4*z);for(int z:c)k+=Key(1)<<(4*(MAXQ+1+z));return k;
}
// GF(3): q[i]=q[i+3] and q[0]+q[1]+q[2]=0 (mod 3).
// Enumerating these nine residue motifs covers every neutral exact solution.
// Explicitly check ALL local sums, including vacancy centers. The immutable
// table stores only feasible pairs; no full Cartesian histogram table.
std::vector<Key> build_strict(){
    std::vector<Key> keys;Charges q{},c{};
    for(int r=0;r<3;++r)for(int t=0;t<3;++t){
        const int residues[3]={r,t,(6-r-t)%3};
        auto rec=[&](auto&& self,int i,int Q)->void{
            if(Q>3*N)return;
            if(i==N){for(int j=0;j<N;++j){int s=sum_at(q,j);if(s%6||s/6>MAXC)return;c[j]=s/6;}keys.push_back(key(q,c));return;}
            for(int z=residues[i%3];z<=MAXQ;z+=3){q[i]=z;self(self,i+1,Q+z);}
        };rec(rec,0,0);
    }
    std::sort(keys.begin(),keys.end());keys.erase(std::unique(keys.begin(),keys.end()),keys.end());return keys;
}
bool strict_neutral(const Charges& q,const Charges& c){
    std::array<int,3> h{};for(int z:q)++h[z%3];for(int n:h)if(n%4)return false;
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
    bool feasible(int pos)const{
        int prefix[N+1]{},k=0;
        for(int z=0;z<=MAXQ;++z)for(int j=0;j<counts[z];++j){++k;prefix[k]=prefix[k-1]+z;}
        Charges lo{},hi{};
        for(int i=0;i<N;++i){int single=0,doubled=0;for(int j=pos;j<N;++j){int w=weight(i,j);single+=w==1;doubled+=w==2;}
            int m=single+doubled;
            lo[i]=partial[i]+prefix[m]+(doubled?prefix[1]:0)-D;
            hi[i]=partial[i]+prefix[k]-prefix[k-m]+(doubled?prefix[k]-prefix[k-1]:0)+D;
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
        // at 0; reflection preserves sorted sums and permits q[1]<=q[11].
        if((pos==5||pos==8||pos==10)&&!feasible(pos))return false;
        for(int z=0;z<=MAXQ;++z)if(counts[z]&&(pos!=N-1||q[1]<=z)){
            q[pos]=z;--counts[z];put(pos,z,1);bool ok=dfs(pos+1);put(pos,z,-1);++counts[z];if(ok)return true;
        }return false;
    }
    bool run(const Charges& n,const Charges& c){
        for(int z:n)++counts[z];for(int i=0;i<N;++i)targets[i]=6*c[i];
        q[0]=n.front();--counts[q[0]];put(0,q[0],1);return dfs(1);
    }
};
bool solve(const Stoichiometry& st,RunContext& ctx){
    Charges q{},c{};if(!expand(st.anion,q)||!expand(st.cation,c)||ctx.delta<0)return false;
    if(c.back()==0){++ctx.path_all_center_vacancy;return true;}
    const int Q=total(q),D=ctx.delta;
    if(c.front()==c.back()){
        if(D==0){++ctx.path_uniform_d0;if(Q!=N*c.front())return false;Counts h{};for(int z:q)++h[z];for(int n:h)if(n%4)return false;return true;}
        ++ctx.path_uniform_dpos;
    }else if(D>0&&std::all_of(c.begin(),c.end(),[&](int z){return z==0||z==c.back();}))++ctx.path_single_center_vacancy;
    else ++ctx.path_general_mixed;
    if(D>=42)return true;
    if(D==0&&Q==total(c))return strict_neutral(q,c);
    // One doubled and four single neighbors in every octahedron.
    int lo=std::accumulate(q.begin(),q.begin()+5,q.front());
    int hi=std::accumulate(q.end()-5,q.end(),q.back()),occupied=0,ts=0;
    for(int z:c)if(z){int t=6*z;++occupied;ts+=t;if(t-D>hi||t+D<lo)return false;}
    if(ts-occupied*D>6*Q||ts+occupied*D+(N-occupied)*hi<6*Q)return false;
    bool result=false;if(ctx.lookup(st,result))return result;++ctx.solver_calls;
    Search search{};search.D=D;result=search.run(q,c);ctx.store(st,result);return result;
}
} // namespace
const SolverDescriptor HNF_44_c{44,N,{{{1,0,7},{0,1,4},{0,0,12}}},solve,BalanceCenter::Cation};
