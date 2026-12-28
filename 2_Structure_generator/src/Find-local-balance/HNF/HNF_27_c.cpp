// CELL 27 (8+8 sites), cation-centered local valence balance.
// Row HNF [1 0 0; 0 1 2; 0 0 8], quotient n3-2*n2 mod 8.
// Exact minimum tolerance for every charge histogram pair, computed once per requested neighbor histogram.
// The two directions have their own immutable tables; no mutable shared search state.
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
// For the chosen quotient, M has offsets 0,1 of weight 1 and -1,2 of weight 2.
// M^T is a cyclic row permutation of M. Reflection and translation therefore
// preserve the multiset of local sums in both directions.
Charges local_sums(const Charges& q) {
    Charges sums{};
    for(int i=0;i<N;++i)
        sums[i]=q[i]+q[(i+1)%N]+2*(q[(i+N-1)%N]+q[(i+2)%N]);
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
// A lazy immutable threshold row per neighbor histogram. Each row is built
// at most once, even with concurrent requests. Different rows can initialize
// concurrently. No full-table initialization on small input files.
struct ThresholdRow {
    std::once_flag once;
    std::array<std::uint8_t,CH> values{};
};
int threshold(int i,int j) {
    static const auto neighbors=histograms(NC), centers=histograms(CC);
    static std::array<ThresholdRow,NH> rows;
    auto& row=rows[i];
    std::call_once(row.once,[&] {
        const auto patterns=local_patterns(neighbors[i]);
        for(int k=0;k<CH;++k) {
            int best=42;
            for(const auto& sums:patterns) {
                best=std::min(best,minimum_delta(sums,centers[k]));
                if(best==0) break;
            }
            row.values[k]=static_cast<std::uint8_t>(best);
        }
    });
    return row.values[j];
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
            // Kernel is spanned by alternating signs. Solutions are a +/- t.
            int a=1; while(counts[a]==0) ++a;
            if(a<NC && neighbors[a]==N) return true;
            for(int lo=0;lo<NC;++lo) {
                const int hi=2*a-lo;
                if(hi>lo && hi<NC && neighbors[lo]==4 && neighbors[hi]==4) return true;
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
            // Neutrality and D=0 force the skipped vacancy rows to sum to zero.
            // Mod 2: all q have the same parity. Mod 3: q_i=q_(i+2).
            // Thus the even and odd sites each have a fixed residue mod 6.
            std::array<int,6> residues{};
            int parity=-1;
            Charges q{},targets{};
            int k=0;
            for(int z=0;z<NC;++z) if(neighbors[z]) {
                if(parity>=0 && parity!=z%2) return false;
                parity=z%2; residues[z%6]+=neighbors[z];
                for(int l=0;l<neighbors[z];++l) q[k++]=z;
            }
            for(int v:residues) if(v!=0 && v!=4 && v!=8) return false;
            k=0;
            for(int z=0;z<CC;++z)
                for(int l=0;l<counts[z];++l) targets[k++]=6*z;
            do {
                if(q[1]>q[N-1]) continue;
                bool modular=true;
                for(int l=2;l<N;++l) if(q[l]%6!=q[l%2]%6) {modular=false;break;}
                if(modular && local_sums(q)==targets) return true;
            } while(std::next_permutation(q.begin()+1,q.end()));
            return false;
        }
    }
    return ctx.delta>=threshold(i,j);
}
} // namespace
const SolverDescriptor HNF_27_c{27,N,{{{1,0,0},{0,1,2},{0,0,8}}},solve,BalanceCenter::Cation};
