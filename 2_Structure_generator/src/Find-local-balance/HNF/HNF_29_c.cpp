// CELL 29 (8+8 sites), cation-centered local valence balance.
// Row HNF [1 0 2; 0 1 5; 0 0 8], quotient n3-2*n1-5*n2 mod 8.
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
// M has offsets 0,2,3,7 of weight 1 and 5 of weight 2.
// M^T is a cyclic row permutation of M. Reflection and translation therefore
// preserve the multiset of local sums in both directions.
Charges local_sums(const Charges& q) {
    Charges sums{};
    int Q=0; for(int z:q) Q+=z;
    for(int i=0;i<N;++i)
        sums[i]=Q+q[(i+5)%N]-q[(i+1)%N]-q[(i+4)%N]-q[(i+6)%N];
    std::sort(sums.begin(),sums.end());
    return sums;
}
std::vector<Charges> local_patterns(Charges q) {
    std::vector<Charges> patterns;
    do {
        if(q[1]>q[N-1]) continue;
        patterns.push_back(local_sums(q));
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
            // Kernel: q=(a+t,a+u,a-t,a-u) repeated twice.
            // Every charge count is even; the four reduced charges must
            // form two complementary pairs with sum 2*a.
            int a=1; while(counts[a]==0) ++a;
            for(int z=0;z<NC;++z) {
                if(neighbors[z]%2) return false;
                const int other=2*a-z;
                if(neighbors[z] && (other<0 || other>=NC || neighbors[z]!=neighbors[other])) return false;
            }
            return true;
        } else ++ctx.path_uniform_dpos;
    } else if(classes==1 && ctx.delta>0) ++ctx.path_single_center_vacancy;
    else ++ctx.path_general_mixed;
    if(ctx.delta>=42) return true;
    if(ctx.delta==0) {
        int qtotal=0,ctotal=0;
        for(int z=0;z<NC;++z) qtotal+=z*neighbors[z];
        for(int z=0;z<CC;++z) ctotal+=z*counts[z];
        if(qtotal==ctotal) {
            // Neutrality and D=0 force the skipped vacancy rows to sum to zero.
            // Mod 2: each parity of site index has a constant charge parity.
            // Mod 3: opposite sites (i,i+4) have equal residues.
            // Thus q_i=q_(i+4) mod 6, and the number of odd charges is 0,4,8.
            std::array<int,6> residues{};
            int odd=0;
            Charges q{},targets{};
            int k=0;
            for(int z=0;z<NC;++z) {
                odd+=(z%2)*neighbors[z]; residues[z%6]+=neighbors[z];
                for(int l=0;l<neighbors[z];++l) q[k++]=z;
            }
            if(odd%4) return false;
            for(int v:residues) if(v%2) return false;
            k=0;
            for(int z=0;z<CC;++z)
                for(int l=0;l<counts[z];++l) targets[k++]=6*z;
            do {
                if(q[1]>q[N-1]) continue;
                bool modular=true;
                for(int l=2;l<N;++l) if(q[l]%2!=q[l%2]%2) {modular=false;break;}
                for(int l=0;l<4 && modular;++l) if(q[l]%6!=q[l+4]%6) modular=false;
                if(modular && local_sums(q)==targets) return true;
            } while(std::next_permutation(q.begin()+1,q.end()));
            return false;
        }
    }
    return ctx.delta>=threshold(i,j);
}
} // namespace
const SolverDescriptor HNF_29_c{29,N,{{{1,0,2},{0,1,5},{0,0,8}}},solve,BalanceCenter::Cation};
