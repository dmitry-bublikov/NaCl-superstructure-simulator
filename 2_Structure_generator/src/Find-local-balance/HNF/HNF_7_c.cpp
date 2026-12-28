// Specialized cation-centered local-valence-balance filter, CELL 7 (N=4).
// Row HNF in primitive fcc coordinates: diag(1,1,4).
// With cyclic site labels, each octahedral sum is 3*(q[i]+q[i+1]).
// Opposite-pair partitions exhaust all cyclic arrangements up to D4.
// This module solves existence, not enumeration; no recursion or cache needed.
#include "HNF.h"
#include <algorithm>
#include <array>

namespace {
constexpr int N = 4;
constexpr int PAIRS[3][4] = {{0,1,2,3}, {0,2,1,3}, {0,3,1,2}};

// Four sums are the cross sums between the two opposite pairs.
std::array<int, N> sums_for(const std::array<int,N>& q, const int (&p)[4]) {
    return {{3*(q[p[0]]+q[p[2]]), 3*(q[p[0]]+q[p[3]]),
             3*(q[p[1]]+q[p[2]]), 3*(q[p[1]]+q[p[3]])}};
}

// Occupied centers have ordered intervals [6*a-D,6*a+D]. Match them
// to the smallest still-available eligible sum. Skipped sums are vacancies.
// The equal-width intervals have increasing lower and upper endpoints;
// the greedy matching is exact (exchange argument), including duplicates.
bool match_occupied(std::array<int,N> sums,
                    const std::array<int,CATION_CHARGE_CLASSES>& a, int d) {
    std::sort(sums.begin(),sums.end());
    int i=0;
    for (int z=1; z<CATION_CHARGE_CLASSES; ++z) {
        const int lo=6*z-d, hi=6*z+d;
        for (int n=0; n<a[z]; ++n) {
            while (i<N && sums[i]<lo) ++i;
            if (i==N || sums[i]>hi) return false;
            ++i;
        }
    }
    return true;
}

bool solve_HNF_7_c(const Stoichiometry& c, RunContext& context) {
    const int d=context.delta;
    std::array<int,N> q{};
    int k=0, na=0, occupied_classes=0, z=0;
    for (int charge=0; charge<ANION_CHARGE_CLASSES; ++charge) {
        if (c.anion[charge]<0 || c.anion[charge]>N-k) return false;
        for (int j=0; j<c.anion[charge]; ++j) q[k++]=charge;
    }
    for (int a=0; a<CATION_CHARGE_CLASSES; ++a) {
        if (c.cation[a]<0 || c.cation[a]>N-na) return false;
        na+=c.cation[a];
        if (a && c.cation[a]) { ++occupied_classes; z=a; }
    }
    if (k!=N || na!=N || d<0) return false;
    if (c.cation[0]==N) {
        ++context.path_all_center_vacancy;
        return true;
    }
    if (c.cation[z]==N) {
        if (d==0) {
            ++context.path_uniform_d0;
            // Opposite pairs must have equal charges, with adjacent sum 2*z.
            return q[0]==q[1] && q[2]==q[3] && q[0]+q[2]==2*z;
        }
        ++context.path_uniform_dpos;
        // Pairing (q0,q1)|(q2,q3) as opposite pairs maximizes the minimum
        // edge sum and minimizes the maximum among the three partitions.
        return 3*(q[0]+q[2])>=6*z-d && 3*(q[1]+q[3])<=6*z+d;
    }
    if (d>0 && occupied_classes==1 && c.cation[0]>0)
        ++context.path_single_center_vacancy;
    else
        ++context.path_general_mixed;
    for (const auto& p: PAIRS)
        if (match_occupied(sums_for(q,p),c.cation,d)) return true;
    return false;
}
} // namespace

const SolverDescriptor HNF_7_c{7,N,{{{1,0,0},{0,1,0},{0,0,4}}},solve_HNF_7_c,BalanceCenter::Cation};
