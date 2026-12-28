// CELL 31 (8+8 sites), cation-centered local valence balance.
// Row HNF [1 1 0; 0 2 2; 0 0 4]. Two four-cycles of omitted neighbors.
// Exact minimum tolerance for requested histogram pairs; local patterns reused per neighbor histogram.
// Thread-safe lazy pattern generation and atomic threshold publication.
#include "HNF.h"
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <vector>
#include <mutex>

namespace {
constexpr int N=8, NC=4, CC=8;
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
// Each row omits one edge in the opposite block. Both M and M^T
// produce the same multiset of sums: two independent four-cycles.
// 35 unordered partitions of labeled sites, 3 undirected cycles per block.
constexpr int cycles[3][4]={{0,1,2,3},{0,1,3,2},{0,2,1,3}};
std::vector<Charges> local_patterns(const Charges& q) {
    int Q=0; for(int z:q) Q+=z;
    std::vector<Charges> patterns;
    patterns.reserve(315);
    for(int i=1;i<6;++i) for(int j=i+1;j<7;++j) for(int k=j+1;k<8;++k) {
        const std::array<int,4> a={q[0],q[i],q[j],q[k]};
        std::array<int,4> b{}; int n=0;
        for(int p=1;p<8;++p) if(p!=i && p!=j && p!=k) b[n++]=q[p];
        for(const auto& ca:cycles) for(const auto& cb:cycles) {
            Charges sums{};
            for(int p=0;p<4;++p) {
                sums[p]=Q-a[ca[p]]-a[ca[(p+1)%4]];
                sums[p+4]=Q-b[cb[p]]-b[cb[(p+1)%4]];
            }
            std::sort(sums.begin(),sums.end());
            patterns.push_back(sums);
        }
    }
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
// Cache only requested pairs, not all CH thresholds when the first pair
// of a row is requested. Pattern generation is once per neighbor histogram;
// each threshold is published atomically (concurrent duplicate work is safe).
struct ThresholdRow {
    std::once_flag once;
    std::vector<Charges> patterns;
    std::array<std::atomic<std::uint8_t>,CH> values;
    ThresholdRow() {
        for(auto& v:values) v.store(255,std::memory_order_relaxed);
    }
};
int threshold(int i,int j) {
    static const auto neighbors=histograms(NC), centers=histograms(CC);
    static std::array<ThresholdRow,NH> rows;
    auto& row=rows[i];
    const auto cached=row.values[j].load(std::memory_order_relaxed);
    if(cached!=255) return cached;
    std::call_once(row.once,[&] {row.patterns=local_patterns(neighbors[i]);});
    int best=42;
    for(const auto& sums:row.patterns) {
        best=std::min(best,minimum_delta(sums,centers[j]));
        if(best==0) break;
    }
    row.values[j].store(static_cast<std::uint8_t>(best),std::memory_order_relaxed);
    return best;
}
bool solve(const Stoichiometry& c,RunContext& ctx) {
    const auto& neighbors=c.anion;
    const auto& counts=c.cation;
    const int i=rank_counts(neighbors),j=rank_counts(counts);
    if(i<0 || j<0 || ctx.delta<0) return false;
    int classes=0;
    for(int z=1;z<CC;++z) classes+=(counts[z]>0);
    if(counts[0]==N) { ++ctx.path_all_center_vacancy; return true; }
    if(classes==1 && counts[0]==0) {
        if(ctx.delta==0) {
            ++ctx.path_uniform_d0;
            // Kernel: independent alternating deviations within each block.
            int a=1; while(counts[a]==0) ++a;
            if(a>=NC) return false;
            const int limit=std::min(a,NC-1-a);
            for(int t=0;t<=limit;++t) for(int u=t;u<=limit;++u) {
                std::array<int,NC> h{};
                h[a-t]+=2; h[a+t]+=2; h[a-u]+=2; h[a+u]+=2;
                if(h==neighbors) return true;
            }
            return false;
        } else ++ctx.path_uniform_dpos;
    } else if(classes==1 && ctx.delta>0) ++ctx.path_single_center_vacancy;
    else ++ctx.path_general_mixed;
    if(ctx.delta>=42) return true;
    if(ctx.delta==0) {
        int qtotal=0,ctotal=0;
        for(int z=0;z<NC;++z) qtotal+=z*neighbors[z];
        for(int z=0;z<CC;++z) ctotal+=z*counts[z];
        if(qtotal==ctotal) {
            // Neutrality forces skipped vacancy rows to have zero sum.
            // Every omitted edge sums to Q modulo 6: opposite vertices
            // have equal residues, and Q == 4Q mod 6, so Q is even.
            if(qtotal%2) return false;
            std::array<int,6> residues{};
            Charges q{},targets{};
            int k=0;
            for(int z=0;z<NC;++z) {
                residues[z%6]+=neighbors[z];
                for(int l=0;l<neighbors[z];++l) q[k++]=z;
            }
            for(int r:residues) if(r%2) return false;
            k=0;
            for(int z=0;z<CC;++z)
                for(int l=0;l<counts[z];++l) targets[k++]=6*z;
            for(const auto& sums:local_patterns(q)) if(sums==targets) return true;
            return false;
        }
    }
    return ctx.delta>=threshold(i,j);
}
} // namespace
const SolverDescriptor HNF_31_c{31,N,{{{1,1,0},{0,2,2},{0,0,4}}},solve,BalanceCenter::Cation};
