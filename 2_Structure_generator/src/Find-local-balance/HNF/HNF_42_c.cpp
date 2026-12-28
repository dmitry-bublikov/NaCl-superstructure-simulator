// CELL 42 (10+10 sites), cation-centered local valence balance.
// Row HNF [1 1 0; 0 2 2; 0 0 5], quotient r=-3*n1+3*n2+2*n3 mod 10.
// Exact fixed-D existence search, strict congruence filters, bounded lazy
// thread-local pattern cache, and the common per-run result cache.
#include "HNF.h"
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <numeric>
#include <vector>

namespace {
constexpr int N=10;
using Charges=std::array<int,N>;
using Packed=std::uint64_t;
template<std::size_t K>
bool expand(const std::array<int,K>& counts,Charges& q) {
    int pos=0;
    for(int z=0;z<static_cast<int>(K);++z) {
        if(counts[z]<0 || counts[z]>N-pos) return false;
        for(int k=0;k<counts[z];++k) q[pos++]=z;
    }
    return pos==N;
}
int total(const Charges& q) {return std::accumulate(q.begin(),q.end(),0);}
// M uses stencil {0,2,4,5,7,8}; M^T is a cyclic row shift of M
// since -stencil=stencil-2. Only the sorted local sums matter.
// Complement of the stencil: {1,3,6,9}.
Charges sums(const Charges& q,int Q) {
    Charges s{};
    for(int i=0;i<N;++i) s[i]=Q-q[(i+1)%N]-q[(i+3)%N]-q[(i+6)%N]-q[(i+9)%N];
    std::sort(s.begin(),s.end()); return s;
}
// Translations place a minimum at position 0. Reflection of positions
// preserves the multiset of local sums because w -> 2-w fixes the stencil.
// Keep the lexicographically smaller of q and its reflection at index 0.
bool reflection_representative(const Charges& q) {
    for(int i=1;i<N/2;++i) {
        if(q[i]!=q[N-i]) return q[i]<q[N-i];
    }
    return true;
}
Packed pack(const Charges& s) {
    Packed v=0;for(int i=0;i<N;++i)v|=Packed(s[i])<<(6*i);return v;
}
// Greedy interval matching, with zero-charge centers ignored. For a fixed D,
// the least remaining eligible sum can be assigned to each occupied center
// in increasing order; both endpoints of the allowed intervals are monotone.
bool matches(Packed p,const Charges& targets,int D) {
    int i=0;
    for(int t:targets) {
        if(t==0) continue;
        while(i<N && int((p>>(6*i))&63u)<t-D) ++i;
        if(i==N || int((p>>(6*i))&63u)>t+D) return false;
        ++i;
    }
    return true;
}
// Retain only the most recently requested neighbor histogram per worker.
// Generate the next permutation only if none of the known patterns matches.
// The maximum number of stored uint64_t elements is 9!, not the total number
// of histograms times the number of patterns. No unbounded global table.
struct PatternCache {
    Charges key{},q{};
    int Q=0;
    bool initialized=false,exhausted=false;
    std::vector<Packed> patterns;
    bool check(const Charges& n,const Charges& targets,int D) {
        if(!initialized || key!=n) {
            key=q=n; Q=total(n); initialized=true; exhausted=false; patterns.clear();
        }
        for(Packed p:patterns) if(matches(p,targets,D)) return true;
        while(!exhausted) {
            bool keep=reflection_representative(q);
            Packed p=keep?pack(sums(q,Q)):0;
            exhausted=!std::next_permutation(q.begin()+1,q.end());
            if(!keep) continue;
            patterns.push_back(p);
            if(matches(p,targets,D)) return true;
        }
        return false;
    }
};
// GF(3): kernel consists of constant vectors. GF(2): independent constant
// values on even and odd sites. Hence, if every sum is divisible by 6,
// all charges have one mod-3 residue and both parity groups are uniform mod-6.
bool strict_neutral(Charges q,const Charges& targets,int Q) {
    std::array<int,6> counts{};
    for(int z:q) {
        if(z%3!=q[0]%3) return false;
        ++counts[z%6];
    }
    for(int n:counts) if(n%5) return false;
    do {
        if(!reflection_representative(q)) continue;
        bool ok=true;
        for(int i=2;i<N;++i) if(q[i]%6!=q[i%2]%6) {ok=false;break;}
        if(ok && sums(q,Q)==targets) return true;
    } while(std::next_permutation(q.begin()+1,q.end()));
    return false;
}
bool solve(const Stoichiometry& c,RunContext& ctx) {
    Charges n{},centers{};
    if(!expand(c.anion,n)||!expand(c.cation,centers)||ctx.delta<0) return false;
    if(centers.back()==0) {++ctx.path_all_center_vacancy;return true;}
    const int D=ctx.delta,Q=total(n);
    if(centers.front()==centers.back()) {
        if(D==0) {
            ++ctx.path_uniform_d0;
            return n.front()==centers.front() && n.back()==centers.front();
        }
        ++ctx.path_uniform_dpos;
    } else if(D>0 && std::all_of(centers.begin(),centers.end(),[&](int z){return z==0||z==centers.back();})) {
        ++ctx.path_single_center_vacancy;
    } else ++ctx.path_general_mixed;
    if(D>=42) return true;
    Charges targets=centers; for(int& z:targets)z*=6;
    if(D==0 && Q==total(centers)) {
        // Neutrality plus nonnegative sums implies vacancy centers have zero sums.
        return strict_neutral(n,targets,Q);
    }
    // Necessary global and local bounds, also valid for nonneutral inputs.
    int occupied=0,targetsum=0;
    const int minimum=std::accumulate(n.begin(),n.begin()+6,0);
    const int maximum=std::accumulate(n.end()-6,n.end(),0);
    for(int t:targets) if(t) {
        ++occupied; targetsum+=t;
        if(t-D>maximum || t+D<minimum) return false;
    }
    if(targetsum-occupied*D>6*Q || targetsum+occupied*D+(N-occupied)*maximum<6*Q) return false;
    bool result=false;
    if(ctx.lookup(c,result))return result;
    ++ctx.solver_calls;
    static thread_local PatternCache cache;
    result=cache.check(n,targets,D);
    ctx.store(c,result);
    return result;
}
} // namespace
const SolverDescriptor HNF_42_c{42,N,{{{1,1,0},{0,2,2},{0,0,5}}},solve,BalanceCenter::Cation};
