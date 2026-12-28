// CELL 21 (6+6 sites), cation-centered local valence balance.
// Row HNF [1 0 2; 0 1 0; 0 0 6], quotient n3-2*n1 mod 6.
// Exact minimum tolerance for every charge histogram pair, computed once.
// The two directions have their own immutable tables; no mutable shared search state.
#include "HNF.h"
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <vector>

namespace {
constexpr int N=6, NC=4, CC=8;
using Charges=std::array<int,N>;
constexpr int choose(int n,int k) {
    if(k<0 || k>n) return 0;
    int v=1;
    for(int i=1;i<=k;++i) v=v*(n-i+1)/i;
    return v;
}
constexpr int NH=choose(NC+N-1,N), CH=choose(CC+N-1,N);
// Combinatorial number system: sorted x -> strictly increasing x[i]+i.
int rank(const Charges& x) {
    int r=0;
    for(int i=0;i<N;++i) r+=choose(x[i]+i,i+1);
    return r;
}
// Returns -1 for an invalid histogram, otherwise the exact dense index.
template<std::size_t K>
int rank_counts(const std::array<int,K>& counts) {
    int pos=0,r=0;
    for(int q=0;q<static_cast<int>(K);++q) {
        if(counts[q]<0 || counts[q]>N-pos) return -1;
        for(int j=0;j<counts[q];++j,++pos) r+=choose(q+pos,pos+1);
    }
    return pos==N ? r : -1;
}
void generate(int pos,int low,int classes,Charges& x,std::vector<Charges>& out) {
    if(pos==N) { out[rank(x)]=x; return; }
    for(int q=low;q<classes;++q) { x[pos]=q; generate(pos+1,q,classes,x,out); }
}
std::vector<Charges> histograms(int classes) {
    std::vector<Charges> out(choose(classes+N-1,N));
    Charges x{}; generate(0,0,classes,x,out); return out;
}
std::vector<Charges> local_patterns(Charges q) {
    // M^T is a shift of the rows of M by three; reversal of q also
    // preserves the multiset of sums. Fix a minimum by translation,
    // then retain one orientation of each cycle (at most 60 patterns).
    std::vector<Charges> patterns;
    do {
        if(q[1]>q[5]) continue;
        // HNF 21: opposite sites contribute twice, two other sites once.
        // Repeated sums are retained with their exact multiplicities.
        Charges s{};
        for(int i=0;i<N;++i)
            s[i]=2*(q[i]+q[(i+3)%N])+q[(i+4)%N]+q[(i+5)%N];
        std::sort(s.begin(),s.end());
        patterns.push_back(s);
    } while(std::next_permutation(q.begin()+1,q.end()));
    std::sort(patterns.begin(),patterns.end());
    patterns.erase(std::unique(patterns.begin(),patterns.end()),patterns.end());
    return patterns;
}
int minimum_delta(const Charges& s,const Charges& c) {
    // Nonzero centers must be matched to distinct sums, with the remaining
    // sums allocated to vacancy centers. Ordered matching is sufficient:
    // uncrossing two pairs cannot increase their maximum absolute deviation.
    int first=0;
    while(first<N && c[first]==0) ++first;
    if(first==N) return 0;
    if(first==0) {
        int d=0;
        for(int i=0;i<N;++i) d=std::max(d,std::abs(s[i]-6*c[i]));
        return d;
    }
    const int k=N-first;
    std::array<int,N+1> dp{};
    dp.fill(100); dp[0]=0;
    for(int sum:s) {
        for(int j=k;j>=1;--j) {
            // Skip this sum (vacancy), or match the next occupied center.
            const int d=std::max(dp[j-1],std::abs(sum-6*c[first+j-1]));
            dp[j]=std::min(dp[j],d);
        }
    }
    return dp[k];
}
std::vector<std::uint8_t> build_table() {
    const auto neighbors=histograms(NC), centers=histograms(CC);
    std::vector<std::uint8_t> table(NH*CH,42);
    for(int i=0;i<NH;++i) {
        const auto patterns=local_patterns(neighbors[i]);
        for(int j=0;j<CH;++j) {
            int best=42;
            for(const auto& sums:patterns) {
                best=std::min(best,minimum_delta(sums,centers[j]));
                if(best==0) break;
            }
            table[i*CH+j]=static_cast<std::uint8_t>(best);
        }
    }
    return table;
}
bool solve(const Stoichiometry& c,RunContext& ctx) {
    const int i=rank_counts(c.anion),j=rank_counts(c.cation);
    if(i<0 || j<0 || ctx.delta<0) return false;
    // Keep the existing run statistics consistent with the center direction.
    const auto& counts=c.cation;
    int classes=0;
    for(int z=1;z<CC;++z) classes+=(counts[z]>0);
    if(counts[0]==N) { ++ctx.path_all_center_vacancy; return true; }
    if(classes==1 && counts[0]==0) {
        if(ctx.delta==0) {
            ++ctx.path_uniform_d0;
            // Kernel spans (1,-1,1,-1,1,-1). All solutions are
            // a constant center charge plus an alternating integer t.
            int a=1; while(counts[a]==0) ++a;
            const auto& neighbors=c.anion;
            for(int t=0;t<=a && a+t<NC;++t) {
                if(t==0 ? neighbors[a-t]==N :
                   (neighbors[a-t]==N/2 && neighbors[a+t]==N/2)) return true;
            }
            return false;
        } else ++ctx.path_uniform_dpos;
    } else if(classes==1 && ctx.delta>0) ++ctx.path_single_center_vacancy;
    else ++ctx.path_general_mixed;
    // C++11+ guarantees thread-safe initialization; immutable afterwards.
    static const auto table=build_table();
    return ctx.delta>=table[i*CH+j];
}
} // namespace
const SolverDescriptor HNF_21_c{21,N,{{{1,0,2},{0,1,0},{0,0,6}}},solve,BalanceCenter::Cation};
