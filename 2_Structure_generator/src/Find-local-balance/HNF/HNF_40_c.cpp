// CELL 40 (9+9 sites), cation-centered local valence balance.
// Row HNF [1 1 2; 0 3 0; 0 0 3]. Representatives (0,u,v), u,v=0..2.
// Exact minimum tolerance for requested histogram pairs; local patterns reused per neighbor histogram.
// Thread-safe lazy pattern generation and atomic threshold publication.
#include "HNF.h"
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <vector>
#include <mutex>
#include <numeric>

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
// Quotient (u,v)=(n2-n1,n3-2*n1) mod 3. Shift centers by (1,0)
// so the double edge is diagonal. Basis (1,0),(1,2) then gives
// s[i,j]=R[i]+C[j], a 3x3 row/column sum problem for both M and M^T.
using Triple=std::array<int,3>;
using Partition=std::array<Triple,3>;
using Packed=std::uint64_t;
Packed pack(const Charges& s) {
    Packed v=0; for(int i=0;i<N;++i) v|=Packed(s[i])<<(6*i);
    return v;
}
Charges unpack(Packed p) {
    Charges s{}; for(int i=0;i<N;++i) s[i]=int((p>>(6*i))&63u);
    return s;
}
// All unordered partitions into triples: 28*10=280 indexed choices.
// Sort the triples and remove duplicates caused by repeated charges.
std::vector<Partition> partitions(const Charges& q) {
    std::vector<Partition> out;
    for(int b=1;b<N;++b) for(int c=b+1;c<N;++c) {
        std::array<int,6> rest{}; int k=0;
        for(int i=1;i<N;++i) if(i!=b && i!=c) rest[k++]=q[i];
        for(int d=1;d<6;++d) for(int e=d+1;e<6;++e) {
            Partition p{{{q[0],q[b],q[c]},{rest[0],rest[d],rest[e]}, {}}};
            k=0;
            for(int i=1;i<6;++i) if(i!=d && i!=e) p[2][k++]=rest[i];
            std::sort(p.begin(),p.end()); out.push_back(p);
        }
    }
    std::sort(out.begin(),out.end()); out.erase(std::unique(out.begin(),out.end()),out.end());
    return out;
}
// Permute rows freely, then use a column permutation to sort the first row.
// At most 280*6*6=10080 arrangements (often much fewer).
// Optional strict filters are applied to row/column totals before forming sums.
// Visitor returns true to stop on the first exact witness.
template<class Visitor>
bool visit_sums(const Charges& q,bool strict,int uniform,Visitor visit) {
    for(auto p:partitions(q)) {
        Triple r{};
        for(int i=0;i<3;++i) r[i]=std::accumulate(p[i].begin(),p[i].end(),0);
        if(uniform>=0 && (r[0]!=uniform || r[1]!=uniform || r[2]!=uniform)) continue;
        if(strict && (r[0]%6!=r[1]%6 || r[0]%6!=r[2]%6)) continue;
        do {
            do {
                Triple c{};
                for(int j=0;j<3;++j) c[j]=p[0][j]+p[1][j]+p[2][j];
                if(uniform>=0 && (c[0]!=uniform || c[1]!=uniform || c[2]!=uniform)) continue;
                if(strict && ((r[0]+c[0])%6 || (r[0]+c[1])%6 || (r[0]+c[2])%6)) continue;
                Charges s{};
                for(int i=0;i<3;++i) for(int j=0;j<3;++j) s[3*i+j]=r[i]+c[j];
                std::sort(s.begin(),s.end());
                if(visit(s)) return true;
            } while(std::next_permutation(p[2].begin(),p[2].end()));
        } while(std::next_permutation(p[1].begin(),p[1].end()));
    }
    return false;
}
std::vector<Packed> local_patterns(const Charges& q) {
    std::vector<Packed> patterns;
    visit_sums(q,false,-1,[&](const Charges& s){patterns.push_back(pack(s));return false;});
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
            int a=1; while(counts[a]==0) ++a;
            // Every row and column must sum to 3*a; this also implies neutrality.
            int total=0,k=0; Charges q{};
            for(int z=0;z<NC;++z) {
                total+=z*neighbors[z];
                for(int l=0;l<neighbors[z];++l) q[k++]=z;
            }
            if(total!=9*a) return false;
            return visit_sums(q,true,3*a,[](const Charges&){return true;});
        } else ++ctx.path_uniform_dpos;
    } else if(classes==1 && ctx.delta>0) ++ctx.path_single_center_vacancy;
    else ++ctx.path_general_mixed;
    if(ctx.delta>=42) return true;
    if(ctx.delta==0) {
        int qtotal=0,ctotal=0;
        for(int z=0;z<NC;++z) qtotal+=z*neighbors[z];
        for(int z=0;z<CC;++z) ctotal+=z*counts[z];
        if(qtotal==ctotal) {
            // Neutrality forces zero local sums at vacancy centers, so all
            // R_i+C_j are multiples of 6. Row sums share a residue modulo 6,
            // column sums share its opposite; hence Q is divisible by 3.
            if(qtotal%3) return false;
            Charges q{},targets{}; int k=0;
            for(int z=0;z<NC;++z)
                for(int l=0;l<neighbors[z];++l) q[k++]=z;
            k=0;
            for(int z=0;z<CC;++z)
                for(int l=0;l<counts[z];++l) targets[k++]=6*z;
            return visit_sums(q,true,-1,[&](const Charges& s){return s==targets;});
        }
    }
    return ctx.delta>=threshold(i,j);
}
} // namespace
const SolverDescriptor HNF_40_c{40,N,{{{1,1,2},{0,3,0},{0,0,3}}},solve,BalanceCenter::Cation};
