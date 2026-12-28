// Specialized cation-centered local-valence-balance filter, CELL 14 (N=5).
// Row HNF: [1 0 0; 0 1 1; 0 0 5], quotient label n3-n2 mod 5.
// Local sums: s[i] = 2*(q[i-1]+q[i]+q[i+1]), cyclic indices.
// D=0 without cation vacancies: exact inverse q[i]=3*(a[i-1]+a[i+1])-sum(a).
// Uniform occupied centers: sharp simultaneous bounds on adjacent pair sums.
// Other cases: at most 12 cycles modulo rotations/reflections; exact greedy matching.
#include "HNF.h"
#include <algorithm>
#include <array>
#include <numeric>

namespace {
constexpr int N=5;
using Charges=std::array<int,N>;
// Every labeled pentagon cycle up to its dihedral group D5, first label 0.
constexpr int CYCLES[12][N]={
    {0,1,2,3,4},{0,1,2,4,3},{0,1,3,2,4},{0,1,3,4,2},
    {0,1,4,2,3},{0,1,4,3,2},{0,2,1,3,4},{0,2,1,4,3},
    {0,2,3,1,4},{0,2,4,1,3},{0,3,1,2,4},{0,3,2,1,4}
};

// Sort local sums, then match the occupied centers in increasing charge order.
// Both interval endpoints are monotone. Skipped sums belong to vacancies.
bool match_occupied(Charges sums, const std::array<int,8>& a, int d) {
    std::sort(sums.begin(),sums.end());
    int i=0;
    for (int z=1;z<8;++z) {
        const int lo=6*z-d, hi=6*z+d;
        for (int n=0;n<a[z];++n) {
            while (i<N && sums[i]<lo) ++i;
            if (i==N || sums[i]>hi) return false;
            ++i;
        }
    }
    return true;
}

bool exact_occupied(const Stoichiometry& c, const Charges& a, int total) {
    // All q[i] must have the same residue modulo 3.
    const int residue=(3-total%3)%3;
    int charge_sum=0;
    for (int q=0;q<4;++q) {
        if (c.anion[q] && q%3!=residue) return false;
        charge_sum+=q*c.anion[q];
    }
    if (charge_sum!=total) return false;
    for (const auto& p:CYCLES) {
        auto remaining=c.anion;
        bool ok=true;
        for (int i=0;i<N;++i) {
            const int q=3*(a[p[(i+N-1)%N]]+a[p[(i+1)%N]])-total;
            if (q<0 || q>3 || remaining[q]==0) { ok=false; break; }
            --remaining[q];
        }
        if (ok) return true;
    }
    return false;
}

bool solve_HNF_14_c(const Stoichiometry& c, RunContext& context) {
    const int d=context.delta;
    Charges q{}, a{};
    int nq=0,na=0,z=0,classes=0;
    for (int ch=0;ch<4;++ch) {
        if (c.anion[ch]<0 || c.anion[ch]>N-nq) return false;
        for (int j=0;j<c.anion[ch];++j) q[nq++]=ch;
    }
    for (int ch=0;ch<8;++ch) {
        if (c.cation[ch]<0 || c.cation[ch]>N-na) return false;
        for (int j=0;j<c.cation[ch];++j) a[na++]=ch;
        if (ch && c.cation[ch]) { z=ch; ++classes; }
    }
    if (nq!=N || na!=N || d<0) return false;
    if (c.cation[0]==N) { ++context.path_all_center_vacancy; return true; }
    const int total=std::accumulate(q.begin(),q.end(),0);
    if (c.cation[z]==N) {
        if (d==0) { ++context.path_uniform_d0; return q.front()==z && q.back()==z; }
        ++context.path_uniform_dpos;
        // Cycle (0,3,2,1,4) simultaneously maximizes min adjacent pair
        // and minimizes max adjacent pair over all cycles of sorted q.
        const int min_pair=std::min(q[0]+q[3],q[1]+q[2]);
        const int max_pair=std::max(q[1]+q[4],q[2]+q[3]);
        return 2*(total-max_pair)>=6*z-d && 2*(total-min_pair)<=6*z+d;
    }
    if (d>0 && classes==1 && c.cation[0]>0) ++context.path_single_center_vacancy;
    else ++context.path_general_mixed;
    if (d==0 && c.cation[0]==0)
        return exact_occupied(c,a,std::accumulate(a.begin(),a.end(),0));
    for (const auto& p:CYCLES) {
        Charges sums{};
        // Each triple is the complement of an adjacent pair in a pentagon.
        for (int i=0;i<N;++i) sums[i]=2*(total-q[p[i]]-q[p[(i+1)%N]]);
        if (match_occupied(sums,c.cation,d)) return true;
    }
    return false;
}
} // namespace
const SolverDescriptor HNF_14_c{14,N,{{{1,0,0},{0,1,1},{0,0,5}}},solve_HNF_14_c,BalanceCenter::Cation};
