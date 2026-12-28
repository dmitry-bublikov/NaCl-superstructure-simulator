// CELL 43 (12+12 sites), cation-centered local valence balance.
// Row HNF [1 0 1; 0 2 3; 0 0 6]; r=-2*n1+3*n2+2*n3 mod 12.
// Exact reduction to six opposite-site differences. No general HNF fallback.
#include "HNF.h"
#include <algorithm>
#include <array>
#include <cstdlib>
#include <numeric>
#include <set>
namespace {
constexpr int N=12, K=6;
using Charges=std::array<int,N>;
using Diff=std::array<int,K>;
using Counts=std::array<int,8>;
// A = M[0:6,0:6]-M[0:6,6:12]. M^T is a row shift of M.
constexpr int A[K][K]={{1,-1,-1,-1,-1,1},{-1,1,-1,-1,-1,-1},{1,-1,1,-1,-1,-1},{1,1,-1,1,-1,-1},{1,1,1,-1,1,-1},{1,1,1,1,-1,1}};
// B=4*A^{-1}. The strict inverse is d=(3/2)*B*(c_i-c_{i+6}).
constexpr int B[K][K]={{1,-1,0,1,1,0},{0,1,-1,0,1,1},{-1,0,1,-1,0,1},{-1,-1,0,1,-1,0},{0,-1,-1,0,1,-1},{1,0,-1,-1,0,1}};
template<std::size_t M> bool expand(const std::array<int,M>& h,Charges& q) {
    int i=0;for(int z=0;z<int(M);++z){if(h[z]<0||h[z]>N-i)return false;for(int j=0;j<h[z];++j)q[i++]=z;}return i==N;
}
int total(const Charges& q){return std::accumulate(q.begin(),q.end(),0);}
Counts histogram(const Charges& q){Counts h{};for(int z:q)++h[z];return h;}
// Check whether the charges admit exactly the six absolute pair differences.
bool pair_match(Counts& h,const Diff& d,int k=K-1){
    if(k<0)return true;
    int v=d[k];
    for(int z=0;z+v<8;++z){if(!h[z])continue;--h[z];if(h[z+v]){--h[z+v];bool ok=pair_match(h,d,k-1);++h[z+v];++h[z];if(ok)return true;}else ++h[z];}
    return false;
}
// Cyclic translation can bring a largest |d| to index 0 with positive sign.
template<class F> bool signed_patterns(Diff d,F&& f){
    std::sort(d.begin(),d.end());std::swap(d[0],d[K-1]);std::sort(d.begin()+1,d.end());
    do{for(unsigned mask=0;mask<(1u<<(K-1));++mask){Diff x=d;bool duplicate=false;for(int j=1;j<K;++j)if(mask&(1u<<(j-1))){if(x[j]==0){duplicate=true;break;}x[j]=-x[j];}if(!duplicate&&f(x))return true;}}while(std::next_permutation(d.begin()+1,d.end()));return false;
}
// Every opposite center pair sums to Q/6 in the strict neutral case.
bool strict_neutral(const Charges& q,const Charges& c,int Q){
    if(Q%6)return false;
    Diff e{};for(int i=0;i<K;++i){if(c[i]+c[N-1-i]!=Q/6)return false;e[i]=c[N-1-i]-c[i];}
    auto h=histogram(q);
    // GF(3): q_i=q_{i+6} modulo 3. Necessary even multiplicities.
    std::array<int,3> residues{};for(int z:q)++residues[z%3];for(int n:residues)if(n%2)return false;
    return signed_patterns(e,[&](const Diff& x){Diff d{};for(int i=0;i<K;++i){int t=0;for(int j=0;j<K;++j)t+=B[i][j]*x[j];if(t%2)return false;d[i]=std::abs(3*t/2);if(d[i]>q.back()-q.front())return false;}std::sort(d.begin(),d.end());return pair_match(h,d);});
}
// Enumerate distinct absolute difference multisets by pairing histogram entries.
void pair_patterns(Counts& h,Diff& d,int k,std::set<Diff>& out){
    if(k==K){Diff v=d;std::sort(v.begin(),v.end());out.insert(v);return;}
    int z=0;while(!h[z])++z;--h[z];for(int w=z;w<8;++w)if(h[w]){--h[w];d[k]=w-z;pair_patterns(h,d,k+1,out);++h[w];}++h[z];
}
bool matches(const Diff& d,int Q,const Charges& c,int D){
    Charges s{};for(int i=0;i<K;++i){int t=0;for(int j=0;j<K;++j)t+=A[i][j]*d[j];s[i]=(Q+t)/2;s[i+K]=(Q-t)/2;}std::sort(s.begin(),s.end());
    int i=0;for(int z:c){if(!z)continue;int t=6*z;while(i<N&&s[i]<t-D)++i;if(i==N||s[i]>t+D)return false;++i;}return true;
}
bool solve(const Stoichiometry& st,RunContext& ctx){
    Charges q{},c{};if(!expand(st.anion,q)||!expand(st.cation,c)||ctx.delta<0)return false;
    if(c.back()==0){++ctx.path_all_center_vacancy;return true;}
    int Q=total(q),D=ctx.delta;
    if(c.front()==c.back()){
        if(D==0){++ctx.path_uniform_d0;if(Q!=N*c.front())return false;for(int n:histogram(q))if(n%2)return false;return true;}
        ++ctx.path_uniform_dpos;
    }else if(D>0&&std::all_of(c.begin(),c.end(),[&](int z){return z==0||z==c.back();}))++ctx.path_single_center_vacancy;
    else ++ctx.path_general_mixed;
    if(D>=42)return true;
    if(D==0&&Q==total(c))return strict_neutral(q,c,Q);
    int lo=std::accumulate(q.begin(),q.begin()+6,0),hi=std::accumulate(q.end()-6,q.end(),0),occupied=0,ts=0;
    for(int z:c)if(z){int t=6*z;++occupied;ts+=t;if(t-D>hi||t+D<lo)return false;}
    if(ts-occupied*D>6*Q||ts+occupied*D+(N-occupied)*hi<6*Q)return false;
    bool result=false;if(ctx.lookup(st,result))return result;++ctx.solver_calls;
    // Bounded per-call difference sets: at most 11!!=10395 elements.
    auto h=histogram(q);Diff d{};std::set<Diff> patterns;pair_patterns(h,d,0,patterns);
    for(const auto& v:patterns)if(signed_patterns(v,[&](const Diff& x){return matches(x,Q,c,D);})){result=true;break;}
    ctx.store(st,result);return result;
}
} // namespace
const SolverDescriptor HNF_43_c{43,N,{{{1,0,1},{0,2,3},{0,0,6}}},solve,BalanceCenter::Cation};
