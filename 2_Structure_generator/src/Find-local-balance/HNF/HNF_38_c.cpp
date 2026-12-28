// CELL 38 (9+9 sites), cation-centered local valence balance.
// Row HNF [1 0 1; 0 1 3; 0 0 9]. Representatives (0,0,i), i=0..8.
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
constexpr int N=9, NC=4, CC=8;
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
// Each center sees all positions except a consecutive triple in Z/9.
// M and M^T differ only by a row shift, so the sorted sums are identical.
// Rotations and reversals of q preserve the multiset of missing triple sums.
Charges local_sums(const Charges& q) {
    int Q=0; for(int z:q) Q+=z;
    Charges sums{};
    for(int i=0;i<N;++i)
        sums[i]=Q-q[i]-q[(i+1)%N]-q[(i+2)%N];
    std::sort(sums.begin(),sums.end());
    return sums;
}
// All local sums lie in 0..42. Pack nine sorted sums into 54 bits.
using Packed=std::uint64_t;
Packed pack(const Charges& s) {
    Packed v=0; for(int i=0;i<N;++i) v|=Packed(s[i])<<(6*i);
    return v;
}
Charges unpack(Packed p) {
    Charges s{}; for(int i=0;i<N;++i) s[i]=int((p>>(6*i))&63u);
    return s;
}
std::vector<Packed> local_patterns(Charges q) {
    std::vector<Packed> patterns;
    do {
        if(q[1]>q[N-1]) continue;
        patterns.push_back(pack(local_sums(q)));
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
    std::vector<Packed> patterns;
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
        best=std::min(best,minimum_delta(unpack(sums),centers[j]));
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
            // Equal consecutive triple sums force period 3. Each charge
            // multiplicity is divisible by 3; the period has total 3*a.
            int a=1; while(counts[a]==0) ++a;
            int Q=0;
            for(int z=0;z<NC;++z) {
                if(neighbors[z]%3) return false;
                Q+=z*neighbors[z];
            }
            return Q==N*a;
        } else ++ctx.path_uniform_dpos;
    } else if(classes==1 && ctx.delta>0) ++ctx.path_single_center_vacancy;
    else ++ctx.path_general_mixed;
    if(ctx.delta>=42) return true;
    if(ctx.delta==0) {
        int qtotal=0,ctotal=0;
        for(int z=0;z<NC;++z) qtotal+=z*neighbors[z];
        for(int z=0;z<CC;++z) ctotal+=z*counts[z];
        if(qtotal==ctotal) {
            // Neutral D=0: every row, including a vacancy row, is 0 mod 6.
            // Consecutive triple sums differ by q[i+3]-q[i]. Thus each
            // residue mod 6 occurs a multiple of 3 times, and Q is divisible by 3.
            if(qtotal%3) return false;
            std::array<int,6> residues{};
            Charges q{},targets{};
            int k=0;
            for(int z=0;z<NC;++z) {
                residues[z%6]+=neighbors[z];
                for(int l=0;l<neighbors[z];++l) q[k++]=z;
            }
            for(int n:residues) if(n%3) return false;
            k=0;
            for(int z=0;z<CC;++z)
                for(int l=0;l<counts[z];++l) targets[k++]=6*z;
            do {
                if(q[1]>q[N-1]) continue;
                bool modular=true;
                for(int l=3;l<N;++l) if(q[l]%6!=q[l%3]%6) {modular=false;break;}
                if(modular && local_sums(q)==targets) return true;
            } while(std::next_permutation(q.begin()+1,q.end()));
            return false;
        }
    }
    return ctx.delta>=threshold(i,j);
}
} // namespace
const SolverDescriptor HNF_38_c{38,N,{{{1,0,1},{0,1,3},{0,0,9}}},solve,BalanceCenter::Cation};
