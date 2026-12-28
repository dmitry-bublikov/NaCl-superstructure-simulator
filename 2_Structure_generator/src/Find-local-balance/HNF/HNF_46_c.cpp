// CELL 46 (12+12 sites), cation-centered local valence balance.
// Row HNF [1 3 1; 0 4 1; 0 0 3]; r=n1+n2+8*n3 mod 12.
// Specialized cyclic stencil, CRT mod-6 strict table, bounded-memory interval search.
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
// M^T is a row shift of M, since f(-j)=f(j+4).
int sum_at(const Charges& q,int i){return 2*q[i]+2*q[(i+4)%N]+q[(i+5)%N]+q[(i+11)%N];}
int weight(int i,int j){int k=(j-i+N)%N;return (k==0||k==4)?2:int(k==5||k==11);}
Key key(const Charges& q,const Charges& c){
    Key k=0;for(int z:q)k+=Key(1)<<(4*z);for(int z:c)k+=Key(1)<<(4*(MAXQ+1+z));return k;
}
// GF(2): period six; GF(3): period three, motif sum zero.
// CRT: 576 residue motifs of length six, each repeated twice.
// Exhaustive restricted enumeration covers all strict neutral solutions.
std::vector<Key> build_strict(){
    std::vector<Key> keys;Charges q{},c{};
    for(unsigned mask=0;mask<64;++mask)
    for(int r=0;r<3;++r)for(int t=0;t<3;++t){
        const int ternary[3]={r,t,(6-r-t)%3};
        int residues[6]{};
        for(int i=0;i<6;++i){int z=ternary[i%3];if(z%2!=int((mask>>i)&1u))z+=3;residues[i]=z;}
        auto rec=[&](auto&& self,int i,int Q)->void{
            if(Q>3*N)return;
            if(i==N){for(int j=0;j<N;++j){int s=sum_at(q,j);if(s%6||s/6>MAXC)return;c[j]=s/6;}keys.push_back(key(q,c));return;}
            for(int z=residues[i%6];z<=MAXQ;z+=6){q[i]=z;self(self,i+1,Q+z);}
        };rec(rec,0,0);
    }
    std::sort(keys.begin(),keys.end());keys.erase(std::unique(keys.begin(),keys.end()),keys.end());return keys;
}
bool strict_neutral(const Charges& q,const Charges& c){
    int odd=0;std::array<int,3> h3{};std::array<int,6> h6{};
    for(int z:q){odd+=z%2;++h3[z%3];++h6[z%6];}
    if(odd%2)return false;for(int n:h3)if(n%4)return false;for(int n:h6)if(n%2)return false;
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
            lo[i]=partial[i]+prefix[m]+prefix[doubled]-D;
            hi[i]=partial[i]+prefix[k]-prefix[k-m]+(prefix[k]-prefix[k-doubled])+D;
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
    // Two doubled and two single neighbors in every octahedron.
    int lo=std::accumulate(q.begin(),q.begin()+4,q[0]+q[1]);
    int hi=std::accumulate(q.end()-4,q.end(),q[N-1]+q[N-2]),occupied=0,ts=0;
    for(int z:c)if(z){int t=6*z;++occupied;ts+=t;if(t-D>hi||t+D<lo)return false;}
    if(ts-occupied*D>6*Q||ts+occupied*D+(N-occupied)*hi<6*Q)return false;
    bool result=false;if(ctx.lookup(st,result))return result;++ctx.solver_calls;
    Search search{};search.D=D;result=search.run(q,c);ctx.store(st,result);return result;
}
} // namespace
const SolverDescriptor HNF_46_c{46,N,{{{1,3,1},{0,4,1},{0,0,3}}},solve,BalanceCenter::Cation};
