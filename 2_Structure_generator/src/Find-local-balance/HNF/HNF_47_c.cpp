// CELL 47 (13+13 sites), cation-centered local valence balance.
// Row HNF [1 0 3; 0 1 5; 0 0 13]; r=n3-3*n1-5*n2 mod 13.
// Specialized cyclic stencil, CRT mod-6 strict table, bounded-memory interval search.
#include "HNF.h"
#include <algorithm>
#include <array>
#include <cstdint>
#include <numeric>
#include <vector>
namespace {
constexpr int N=13, MAXQ=3, MAXC=7;
using Charges=std::array<int,N>;
using Counts=std::array<int,8>;
using Key=std::uint64_t;
template<std::size_t K> bool expand(const std::array<int,K>& h,Charges& q){
    int i=0;for(int z=0;z<int(K);++z){if(h[z]<0||h[z]>N-i)return false;for(int j=0;j<h[z];++j)q[i++]=z;}return i==N;
}
int total(const Charges& q){return std::accumulate(q.begin(),q.end(),0);}
// M^T is a row shift of M, since f(-j)=f(j+1).
int sum_at(const Charges& q,int i){return q[i]+q[(i+1)%N]+q[(i+2)%N]+q[(i+5)%N]+q[(i+9)%N]+q[(i+12)%N];}
int weight(int i,int j){int k=(j-i+N)%N;return int(k==0||k==1||k==2||k==5||k==9||k==12);}
Key key(const Charges& q,const Charges& c){
    Key k=0;for(int z:q)k+=Key(1)<<(4*z);for(int z:c)k+=Key(1)<<(4*(MAXQ+1+z));return k;
}
// GF(2): constant parity. GF(3): seven free residues, six pivots.
// Reduced row echelon form [I_6 | R] of the fixed stencil over GF(3).
constexpr int R[6][7]={{2,0,2,2,1,1,0},{0,2,0,2,2,1,1},{1,0,0,1,1,1,1},{1,1,1,1,0,0,1},{1,1,2,2,0,2,0},{0,1,1,2,2,0,2}};
std::vector<Key> build_strict(){
    std::vector<Key> keys;Charges q{},c{};
    for(int code=0;code<2187;++code){
        int n=code,residues[N]{};for(int i=6;i<N;++i){residues[i]=n%3;n/=3;}
        for(int i=0;i<6;++i){int v=0;for(int j=0;j<7;++j)v+=R[i][j]*residues[j+6];residues[i]=(3-v%3)%3;}
        for(int parity=0;parity<2;++parity){
            int r[N]{};for(int i=0;i<N;++i){r[i]=residues[i];if(r[i]%2!=parity)r[i]+=3;}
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
    for(int z:q)if(z%2!=q.front()%2)return false;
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
        if((pos==4||pos==6||pos==8||pos==10||pos==12)&&!feasible(pos))return false;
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
        if(D==0){++ctx.path_uniform_d0;return q.front()==c.front()&&q.back()==c.front();}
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
const SolverDescriptor HNF_47_c{47,N,{{{1,0,3},{0,1,5},{0,0,13}}},solve,BalanceCenter::Cation};
