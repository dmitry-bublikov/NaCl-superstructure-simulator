// CELL 25 (7+7 sites), cation-centered local valence balance.
// Row HNF [1 0 2; 0 1 1; 0 0 7], quotient n3-2*n1-n2 mod 7.
// Exact minimum tolerance for every charge histogram pair, computed once.
// The two directions have their own immutable tables; no mutable shared search state.
#include "HNF.h"
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <vector>

namespace {
constexpr int N=7, NC=4, CC=8;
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
    // M is circulant: offsets 0,1,4,5 have weight 1, offset 6 weight 2.
    // M^T equals a cyclic row shift since f(k)=f(5-k).
    // Translation fixes a minimum at site 0. Reflection preserves the
    // multiset of local sums; q[1]<=q[N-1] keeps at least one orientation.
    std::vector<Charges> patterns;
    int Q=0; for(int z:q) Q+=z;
    do {
        if(q[1]>q[N-1]) continue;
        Charges s{};
        for(int i=0;i<N;++i)
            s[i]=Q+q[(i+6)%N]-q[(i+2)%N]-q[(i+3)%N];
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
            // M is invertible: the unique solution is the constant charge a.
            int a=1; while(counts[a]==0) ++a;
            return a<NC && c.anion[a]==N;
        } else ++ctx.path_uniform_dpos;
    } else if(classes==1 && ctx.delta>0) ++ctx.path_single_center_vacancy;
    else ++ctx.path_general_mixed;
    // For globally neutral D=0, vacancy rows also have zero sums:
    // sum of all rows = 6*total neighbors, all sums are nonnegative.
    // Kernels of M over GF(2) and GF(3) both consist of constants.
    // Hence all neighbor charges must agree modulo 6. In range 0..7
    // this leaves at most two classes; in range 0..3 only one.
    if(ctx.delta==0) {
        const auto& neighbors=c.anion;
        int qtotal=0,ctotal=0;
        for(int z=0;z<NC;++z) qtotal+=z*neighbors[z];
        for(int z=0;z<CC;++z) ctotal+=z*counts[z];
        if(qtotal==ctotal) {
            Charges q{}, targets{};
            int k=0, residue=-1;
            for(int z=0;z<NC;++z) if(neighbors[z]) {
                if(residue>=0 && residue!=z%6) return false;
                residue=z%6;
                for(int j=0;j<neighbors[z];++j) q[k++]=z;
            }
            k=0;
            for(int z=0;z<CC;++z)
                for(int j=0;j<counts[z];++j) targets[k++]=6*z;
            for(const auto& sums:local_patterns(q))
                if(sums==targets) return true;
            return false;
        }
    }
    // C++11+ guarantees thread-safe initialization; immutable afterwards.
    static const auto table=build_table();
    return ctx.delta>=table[i*CH+j];
}
} // namespace
const SolverDescriptor HNF_25_c{25,N,{{{1,0,2},{0,1,1},{0,0,7}}},solve,BalanceCenter::Cation};
